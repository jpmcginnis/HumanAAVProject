"""Streaming splice: old master pseudobulk MINUS Aerts + new SN + new CC.

Uses pyarrow ParquetWriter row-group-at-a-time — never materializes full tables.
- Drops all rows where study_id contains 'aerts' (old T2T Aerts rows)
- Drops all rows where old peak_idx is Aerts-only T2T (not in remap table)
- Remaps surviving non-Aerts peak_idx from old 2.60M to new 1.66M union
- Appends splice-ready SN parquet
- Appends CC parquet (cast string → large_string for schema parity)
- Writes one output parquet: nb_donor_pseudobulk.v13.parquet
"""
import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.compute as pc
import polars as pl
import numpy as np
import time
from pathlib import Path

ROOT = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
OUT  = Path("/private/tmp/claude-501/s/105924368043/scratchpad/aerts_pathalpha_output")

OLD_MASTER = ROOT / "scoring_v2_rescore_2026-12-24/nb_donor_pseudobulk.2026-12-25.parquet"
REMAP      = OUT / "peak_idx_remap_shared.parquet"
NEW_SN     = OUT / "zen-19-aerts-pd-sn_pseudobulk.splice_ready.parquet"
NEW_CC     = OUT / "zen-19-aerts-pd-cc_pseudobulk.parquet"
OUT_PATH   = OUT / "nb_donor_pseudobulk.v13.parquet"

t0 = time.time()
def log(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)

# --- Build numpy remap lookup (old → new peak_idx) ---
log("Loading peak_idx remap...")
remap_df = pl.read_parquet(REMAP).to_pandas()
# Peek old pseudobulk to find true max peak_idx (may not be contiguous from 0)
old_pf = pq.ParquetFile(OLD_MASTER)
log(f"Determining old peak_idx max from master pseudobulk (scanning peak_idx column only)...")
max_old = 0
for rg in range(old_pf.num_row_groups):
    col = old_pf.read_row_group(rg, columns=["peak_idx"]).column("peak_idx").to_numpy()
    if col.size:
        max_old = max(max_old, int(col.max()))
remap_max = int(remap_df["old_peak_idx"].max())
N_OLD = max(max_old, remap_max) + 1
log(f"  max old_peak_idx: master={max_old:,}  remap_table={remap_max:,}  -> array size {N_OLD:,}")
remap = np.full(N_OLD, -1, dtype=np.int32)
remap[remap_df["old_peak_idx"].to_numpy()] = remap_df["new_peak_idx"].to_numpy().astype(np.int32)
n_kept = int((remap >= 0).sum())
log(f"  remap: {N_OLD:,} old peak_idxs slot-array -> {n_kept:,} map to new slots")
log(f"  (dropped: {N_OLD - n_kept:,} slots either Aerts-only T2T or never populated)")

# --- Writer with master schema ---
master_pf = pq.ParquetFile(OLD_MASTER)
schema = master_pf.schema_arrow
log(f"Master schema: {[(f.name, str(f.type)) for f in schema]}")
log(f"Opening writer: {OUT_PATH}")
writer = pq.ParquetWriter(OUT_PATH, schema, compression="zstd")

# --- Pass 1: stream old master row-groups, filter Aerts, remap peak_idx ---
log(f"\n--- Pass 1: streaming old master (dropping Aerts + remapping non-Aerts peak_idx) ---")
n_rg = master_pf.num_row_groups
log(f"  old master row-groups: {n_rg}")
rows_in, rows_out_nonaerts = 0, 0
for rg in range(n_rg):
    batch = master_pf.read_row_group(rg)
    rows_in += batch.num_rows
    # Drop Aerts rows
    study_arr = batch.column("study_id")
    is_aerts = pc.match_substring(study_arr, "aerts")
    batch = batch.filter(pc.invert(is_aerts))
    if batch.num_rows == 0:
        continue
    # Remap peak_idx via numpy lookup
    old_idx = batch.column("peak_idx").to_numpy()
    new_idx = remap[old_idx]
    keep = new_idx >= 0
    if keep.sum() < batch.num_rows:
        batch = batch.filter(pa.array(keep))
        new_idx = new_idx[keep]
    # Replace peak_idx column with remapped values
    col_idx = batch.schema.get_field_index("peak_idx")
    batch = batch.set_column(col_idx, "peak_idx", pa.array(new_idx, type=pa.int32()))
    writer.write_table(batch)
    rows_out_nonaerts += batch.num_rows
    if rg % 50 == 0:
        log(f"  rg {rg+1}/{n_rg}  in={rows_in:,}  out_non_aerts={rows_out_nonaerts:,}")
log(f"  Pass 1 done: {rows_in:,} old rows -> {rows_out_nonaerts:,} non-Aerts rows written")

# --- Pass 2: append new SN ---
log(f"\n--- Pass 2: appending new SN parquet ---")
sn_pf = pq.ParquetFile(NEW_SN)
rows_sn = 0
for rg in range(sn_pf.num_row_groups):
    batch = sn_pf.read_row_group(rg)
    # Schema should already match (splice_ready) — verify
    for f_master, f_sn in zip(schema, batch.schema):
        if str(f_master.type) != str(f_sn.type) and not ("string" in str(f_sn.type) and "string" in str(f_master.type)):
            log(f"  WARN: SN dtype mismatch {f_sn.name}: {f_sn.type} vs master {f_master.type}")
    # Cast to master schema explicitly to normalize string vs large_string
    batch = batch.cast(schema)
    writer.write_table(batch)
    rows_sn += batch.num_rows
    if rg % 10 == 0:
        log(f"  SN rg {rg+1}/{sn_pf.num_row_groups}  rows={rows_sn:,}")
log(f"  Pass 2 done: {rows_sn:,} SN rows written")

# --- Pass 3: append new CC (cast string → large_string) ---
log(f"\n--- Pass 3: appending new CC parquet (string -> large_string cast) ---")
cc_pf = pq.ParquetFile(NEW_CC)
rows_cc = 0
for rg in range(cc_pf.num_row_groups):
    batch = cc_pf.read_row_group(rg)
    batch = batch.cast(schema)
    writer.write_table(batch)
    rows_cc += batch.num_rows
    if rg % 100 == 0:
        log(f"  CC rg {rg+1}/{cc_pf.num_row_groups}  rows={rows_cc:,}")
log(f"  Pass 3 done: {rows_cc:,} CC rows written")

writer.close()

# --- Verification ---
total_expected = rows_out_nonaerts + rows_sn + rows_cc
log(f"\n--- VERIFICATION ---")
new_master_pf = pq.ParquetFile(OUT_PATH)
new_total = new_master_pf.metadata.num_rows
log(f"  Final rows written: {new_total:,}")
log(f"  Expected: {total_expected:,}  (non-Aerts {rows_out_nonaerts:,} + new SN {rows_sn:,} + new CC {rows_cc:,})")
assert new_total == total_expected
log(f"  File size: {OUT_PATH.stat().st_size/1e9:.2f} GB")
log(f"  Row groups: {new_master_pf.num_row_groups}")
log(f"\nDONE in {time.time()-t0:.0f}s -> {OUT_PATH}")
