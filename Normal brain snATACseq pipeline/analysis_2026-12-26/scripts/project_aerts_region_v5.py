"""Path α projection+pseudobulk driver for Aerts PD (SN or CC) — v5.

v5 vs v4c:
  * Accumulator layout TRANSPOSED to (n_tgt, n_groups) C-order.
    Each per-native-col update becomes a contiguous ~2.8 KB write
    (n_groups int32s) instead of a strided 6.6 MB-stride column slice.
    Expected: eliminates the cache-page thrashing that made SN v4c Phase B
    3.3× slower than v4b.
  * --target-split N implemented in Phase B: each split allocates only
    (n_tgt//N, n_groups) accumulators, iterates all CSC columns, but only
    PROCESSES native cols whose target_t falls in [t_start, t_end). Multi-
    mapped exact pass + emit happen within each split. Accumulators are
    freed before the next split starts.
  * Streaming emit via pyarrow.parquet.ParquetWriter. Each split writes its
    own row-group batch; no per-group polars DataFrame list stacking.

Pipeline (same guardrails as v4c):
  (1) label join via h5ad obs.cell_type + donor_id + region mapping
      (sidecar is incomplete for SN's neuronal + immune classes)
  (2) only lifted_clean native cols enter projection
  (3) exact n_cells_access via unique+bincount pass for multi-mapped targets
"""
from __future__ import annotations
import argparse, sys, time, collections
from pathlib import Path
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp
import pyarrow as pa
import pyarrow.parquet as pq
import h5py
import hdf5plugin  # noqa: F401

sys.path.insert(0, str(Path(__file__).resolve().parent))
from phase_C_requantify import _build_max_overlap_projection

ROOT  = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
WORK  = Path("/private/tmp/claude-501/s/105924368043/scratchpad/liftover_32")
OUT   = Path("/private/tmp/claude-501/s/105924368043/scratchpad/aerts_pathalpha_output")
H5AD_DIR = Path("/private/tmp/claude-501/s/105924368043/scratchpad/aerts_h5ads")

MIN_NNZ = 1000
PEAK_CHUNK = 200_000

CELL_TYPE_TO_MAJOR = {
    "SN": {
        "Astro": "Astrocyte", "DopaN": "Dopaminergic", "Endo": "Endothelial",
        "GabaN": "Inhibitory", "GlutaN": "Excitatory", "Micro-PVM": "Microglia",
        "OPC": "OPC", "Oligo": "Oligodendrocyte", "immune": "Immune_other",
    },
    "CC": {
        "Astro": "Astrocyte", "Endo": "Endothelial",
        "L2/3 IT": "Excitatory", "L4 IT": "Excitatory", "L5 ET": "Excitatory",
        "L5 IT A": "Excitatory", "L5 IT B": "Excitatory", "L5/6 NP": "Excitatory",
        "L6 CT": "Excitatory", "L6 IT": "Excitatory", "L6 IT Car3": "Excitatory", "L6b": "Excitatory",
        "immune": "Immune_other", "Lamp5": "Inhibitory", "Pvalb": "Inhibitory",
        "Sncg": "Inhibitory", "Sst": "Inhibitory", "Vip": "Inhibitory",
        "Micro-PVM": "Microglia", "OPC": "OPC", "Oligo": "Oligodendrocyte",
    },
}

def log(msg, t0):
    print(f"[{time.time()-t0:>5.0f}s] {msg}", flush=True)

def _read_obs_cat(h, col):
    node = h[f"obs/{col}"]
    if isinstance(node, h5py.Group):
        cats = node["categories"][:].astype(str)
        codes = node["codes"][:]
        return np.where(codes >= 0, cats[codes], "")
    arr = node[:]
    return arr.astype(str) if arr.dtype.kind in ("O","S") else arr

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--region", required=True, choices=["SN","CC"])
    ap.add_argument("--target-split", type=int, default=1, help="number of target-dim splits (1=single pass)")
    ap.add_argument("--donor-suffix", default=None, help="suffix to append to donor_id (e.g. _SN, _CC)")
    args = ap.parse_args()
    t0 = time.time()
    slug = f"zen-19-aerts-pd-{args.region.lower()}"
    h5ad_path = H5AD_DIR / f"{slug}_unannotated.h5ad"
    OUT.mkdir(exist_ok=True)

    # --- Lift ---
    log(f"Loading native + lifted manifest for {args.region}", t0)
    native = pl.read_parquet(WORK / f"aerts_{args.region}_native_manifest.parquet").to_pandas()
    lifted = pl.read_parquet(WORK / f"aerts_{args.region}_lifted_clean.parquet").to_pandas()
    native["native_col"] = native["native_peak_idx"].str.replace(f"{args.region}_","").astype(int)
    lifted["native_col"] = lifted["native_peak_idx"].str.replace(f"{args.region}_","").astype(int)
    lifted_by_col = lifted.set_index("native_col")[["chrom","start","end"]]
    log(f"  native={len(native):,}  lifted_clean={len(lifted):,}  dropped={len(native)-len(lifted):,}", t0)

    # --- h5ad ---
    log(f"Opening h5ad {h5ad_path}", t0)
    h = h5py.File(h5ad_path, "r")
    enc = dict(h["X"].attrs)
    X_shape = tuple(int(x) for x in enc["shape"])
    n_obs, n_vars = X_shape
    assert enc.get("encoding-type") == "csc_matrix"
    assert n_vars == len(native)
    indptr = h["X/indptr"][:]
    nnz_total = int(indptr[-1])
    log(f"  X: {X_shape}  nnz: {nnz_total:,}", t0)

    # --- Phase A nnz ---
    log(f"Phase A: nnz_per_cell via np.bincount...", t0)
    nnz_per_cell = np.zeros(n_obs, dtype=np.int64)
    POS_CHUNK = 50_000_000
    for a_start in range(0, nnz_total, POS_CHUNK):
        a_end = min(a_start + POS_CHUNK, nnz_total)
        ind_block = h["X/indices"][a_start:a_end]
        nnz_per_cell += np.bincount(ind_block, minlength=n_obs)
        if (a_start // POS_CHUNK) % 5 == 0:
            log(f"  nnz: {a_end:,}/{nnz_total:,}  ({100*a_end/nnz_total:.1f}%)", t0)
    log(f"  median_nnz_per_cell={int(np.median(nnz_per_cell))}  min={nnz_per_cell.min()}  max={nnz_per_cell.max()}", t0)
    keep_cells = nnz_per_cell >= MIN_NNZ
    log(f"  nnz>={MIN_NNZ}: {int(keep_cells.sum()):,}/{n_obs:,}", t0)

    # --- Labels from obs ---
    log(f"Loading obs.cell_type + obs.donor_id...", t0)
    cell_type_arr = _read_obs_cat(h, "cell_type")
    donor_id_arr  = _read_obs_cat(h, "donor_id")
    log(f"  cell_type unique: {sorted(set(cell_type_arr.tolist()))}", t0)
    log(f"  donor_id unique: {len(set(donor_id_arr.tolist()))}", t0)
    mapping = CELL_TYPE_TO_MAJOR[args.region]
    cls_per_cell = np.array([mapping.get(ct) for ct in cell_type_arr], dtype=object)
    labeled = np.array([c is not None for c in cls_per_cell])
    keep_final = keep_cells & labeled
    log(f"  cells kept (nnz+mapped): {int(keep_final.sum()):,}", t0)
    kept_classes = cls_per_cell[keep_final]
    log(f"  kept cells per major_class:", t0)
    for cls, cnt in sorted(collections.Counter(kept_classes.tolist()).items(), key=lambda x:-x[1]):
        log(f"    {cls:<18} cells={cnt:,}", t0)

    # Apply donor-id suffix if asked
    if args.donor_suffix:
        donor_id_arr = np.array([f"{d}{args.donor_suffix}" for d in donor_id_arr], dtype=object)
        log(f"  donor_id suffix applied: '{args.donor_suffix}'  (sample: {donor_id_arr[0]!r})", t0)
    donor_per_cell = donor_id_arr

    # --- Option B ---
    log(f"Building Option B projection...", t0)
    var_df = native[["native_col","chrom","start","end"]].rename(
        columns={"chrom":"t2t_chrom","start":"t2t_start","end":"t2t_end"})
    var_df = var_df.merge(lifted_by_col, left_on="native_col", right_index=True, how="inner").sort_values("native_col").reset_index(drop=True)
    native_col_kept = var_df["native_col"].to_numpy()
    tgt = pl.read_parquet(OUT / "peak_metadata.new.parquet").select(["peak_idx","chrom","start","end"]).to_pandas()
    P = _build_max_overlap_projection(var_df[["chrom","start","end"]].reset_index(drop=True),
                                       tgt[["chrom","start","end"]].reset_index(drop=True))
    log(f"  P nnz={P.nnz:,}  shape={P.shape}", t0)
    assign_by_native_col = np.full(n_vars, -1, dtype=np.int64)
    P_coo = P.tocoo()
    for src_idx_in_lifted, target_t in zip(P_coo.row, P_coo.col):
        assign_by_native_col[native_col_kept[src_idx_in_lifted]] = target_t
    target_counts = np.bincount(assign_by_native_col[assign_by_native_col >= 0], minlength=P.shape[1])
    n_multi = int((target_counts >= 2).sum())
    max_contrib = int(target_counts.max()) if len(target_counts) else 0
    log(f"  targets: 1:1={int((target_counts==1).sum()):,}  >=2={n_multi:,}  unused={int((target_counts==0).sum()):,}  max/tgt={max_contrib}", t0)
    multi_tgt_set = set(np.where(target_counts >= 2)[0].tolist())

    # --- Groups ---
    n_tgt = P.shape[1]
    donor_cls_tuples = list({(d, c) for d, c in zip(donor_per_cell[keep_final], cls_per_cell[keep_final])})
    dc_to_idx = {dc: i for i, dc in enumerate(donor_cls_tuples)}
    n_groups = len(dc_to_idx)
    log(f"  (donor,class) groups: {n_groups}", t0)
    group_idx_per_cell = np.full(n_obs, -1, dtype=np.int32)
    for c in np.where(keep_final)[0]:
        group_idx_per_cell[c] = dc_to_idx[(donor_per_cell[c], cls_per_cell[c])]
    n_cells_total = np.bincount(group_idx_per_cell[keep_final], minlength=n_groups).astype(np.int64)

    # --- Split-wise Phase B + emit (streaming ParquetWriter) ---
    out_path = OUT / f"{slug}_pseudobulk.parquet"
    # Schema matches master nb_donor_pseudobulk.2026-12-25.parquet for splice compatibility
    pq_schema = pa.schema([
        pa.field("donor_id", pa.string()),
        pa.field("major_class", pa.string()),
        pa.field("study_id", pa.string()),
        pa.field("peak_idx", pa.int32()),
        pa.field("n_cells_access", pa.int32()),
        pa.field("n_cells_total", pa.int32()),
        pa.field("fraction_open", pa.float32()),
        pa.field("frag_sum", pa.int64()),
    ])
    writer = pq.ParquetWriter(out_path, pq_schema, compression="zstd")
    total_rows_written = 0

    donor_arr = np.array([d for d, c in donor_cls_tuples], dtype=object)
    cls_arr   = np.array([c for d, c in donor_cls_tuples], dtype=object)

    split_bounds = np.linspace(0, n_tgt, args.target_split + 1, dtype=np.int64)
    log(f"\nRunning {args.target_split} target-dim split(s). Transposed (n_tgt, n_groups) accum layout.", t0)

    for split_i in range(args.target_split):
        t_start = int(split_bounds[split_i])
        t_end   = int(split_bounds[split_i + 1])
        split_n = t_end - t_start
        log(f"\n── Split {split_i+1}/{args.target_split}: targets [{t_start:,}, {t_end:,})  ({split_n:,} targets) ──", t0)
        mem_gb = split_n * n_groups * 4 / 1e9
        log(f"  split accum: ({split_n:,}, {n_groups}) × 4 bytes = {mem_gb:.2f} GB each  (frag+access = {2*mem_gb:.2f} GB)", t0)

        # Transposed layout — contiguous writes per target
        frag_accum   = np.zeros((split_n, n_groups), dtype=np.int32)
        access_accum = np.zeros((split_n, n_groups), dtype=np.int32)
        multi_cell_collector = {int(t): [] for t in multi_tgt_set if t_start <= t < t_end}

        processed_nnz = 0
        for c_start in range(0, n_vars, PEAK_CHUNK):
            c_end = min(c_start + PEAK_CHUNK, n_vars)
            ip_slice = indptr[c_start:c_end+1]
            d_start, d_end = int(ip_slice[0]), int(ip_slice[-1])
            if d_end <= d_start:
                continue
            indices_blk = h["X/indices"][d_start:d_end]
            data_blk    = h["X/data"][d_start:d_end]

            for j_local in range(c_end - c_start):
                j = c_start + j_local
                t = assign_by_native_col[j]
                if t < t_start or t >= t_end:
                    continue
                col_s = int(ip_slice[j_local])   - d_start
                col_e = int(ip_slice[j_local+1]) - d_start
                if col_e <= col_s:
                    continue
                rows_j = indices_blk[col_s:col_e]
                vals_j = data_blk[col_s:col_e]
                gidx = group_idx_per_cell[rows_j]
                keep_mask = gidx >= 0
                if not keep_mask.any():
                    continue
                gidx_k = gidx[keep_mask]
                vals_k = vals_j[keep_mask]
                t_local = t - t_start
                # Contiguous ~n_groups*4 byte writes
                frag_accum[t_local] += np.bincount(gidx_k, weights=vals_k.astype(np.int64), minlength=n_groups).astype(np.int32)
                if int(t) not in multi_tgt_set:
                    access_accum[t_local] += np.bincount(gidx_k, minlength=n_groups).astype(np.int32)
                else:
                    multi_cell_collector[int(t)].append(rows_j[keep_mask])

            processed_nnz += (d_end - d_start)
            log(f"  split {split_i+1} cols {c_end:,}/{n_vars:,}  nnz {processed_nnz:,}/{nnz_total:,} ({100*processed_nnz/nnz_total:.1f}%)", t0)

        # Exact pass for multi-mapped targets in this split
        multi_in_split = [t for t in multi_cell_collector if multi_cell_collector[t]]
        log(f"  exact n_cells_access pass for {len(multi_in_split):,} multi-mapped targets in split...", t0)
        for t in multi_in_split:
            all_cells = np.concatenate(multi_cell_collector[t])
            u = np.unique(all_cells)
            g = group_idx_per_cell[u]
            g = g[g >= 0]
            access_accum[t - t_start] = np.bincount(g, minlength=n_groups).astype(np.int32)

        # Emit this split's rows (iterate target peaks, extract nonzero groups)
        log(f"  emitting split {split_i+1}...", t0)
        split_rows = 0
        # For each target peak in split, find groups with nonzero frag_sum
        # Batch into row groups of ~500k rows for pyarrow
        batch_donor, batch_cls, batch_peak, batch_frag, batch_access, batch_total = [], [], [], [], [], []
        BATCH_SIZE = 500_000
        for t_local in range(split_n):
            frag_row = frag_accum[t_local]  # (n_groups,)
            nz = np.flatnonzero(frag_row)
            if nz.size == 0:
                continue
            access_row = access_accum[t_local]
            tgt_peak = t_start + t_local
            for g_idx in nz:
                batch_donor.append(donor_arr[g_idx])
                batch_cls.append(cls_arr[g_idx])
                batch_peak.append(int(tgt_peak))
                batch_frag.append(int(frag_row[g_idx]))
                batch_access.append(int(access_row[g_idx]))
                batch_total.append(int(n_cells_total[g_idx]))
                if len(batch_donor) >= BATCH_SIZE:
                    _write_batch(writer, pq_schema, batch_donor, batch_cls, batch_peak, batch_frag, batch_access, batch_total, slug)
                    split_rows += len(batch_donor)
                    batch_donor, batch_cls, batch_peak, batch_frag, batch_access, batch_total = [], [], [], [], [], []
        if batch_donor:
            _write_batch(writer, pq_schema, batch_donor, batch_cls, batch_peak, batch_frag, batch_access, batch_total, slug)
            split_rows += len(batch_donor)
        total_rows_written += split_rows
        log(f"  split {split_i+1} emitted {split_rows:,} rows", t0)

        del frag_accum, access_accum, multi_cell_collector
        import gc; gc.collect()

    writer.close()
    log(f"\nTotal rows written: {total_rows_written:,}  -> {out_path}  ({out_path.stat().st_size/1e6:.1f} MB)", t0)

    # Summary (read parquet back for stats)
    log(f"\nSUMMARY ({args.region}):", t0)
    df = pl.read_parquet(out_path)
    by_cls = (
        df.group_by("major_class").agg([
            pl.len().alias("rows"),
            pl.col("donor_id").n_unique().alias("donors"),
            pl.col("frag_sum").cast(pl.Int64).sum().alias("frags"),
        ]).sort("rows", descending=True)
    )
    for row in by_cls.iter_rows(named=True):
        log(f"    {row['major_class']:<18} rows={int(row['rows']):>10,}  donors={row['donors']:>3}  frags={int(row['frags']):>14,}", t0)

    if args.region == "SN":
        da = df.filter(pl.col("major_class")=="Dopaminergic")
        log(f"  Dopaminergic sanity: donors={da.select(pl.col('donor_id').n_unique()).item()}  rows={da.height:,}  frags_i64={da.select(pl.col('frag_sum').cast(pl.Int64).sum()).item():,}", t0)

    log(f"\nDONE in {time.time()-t0:.0f}s", t0)
    h.close()


def _write_batch(writer, schema, donors, classes, peaks, frags, accesses, totals, slug):
    tbl = pa.table({
        "donor_id": pa.array(donors, type=pa.string()),
        "major_class": pa.array(classes, type=pa.string()),
        "study_id": pa.array([slug] * len(donors), type=pa.string()),
        "peak_idx": pa.array(peaks, type=pa.int32()),
        "n_cells_access": pa.array(accesses, type=pa.int32()),
        "n_cells_total": pa.array(totals, type=pa.int32()),
        "fraction_open": pa.array(
            [float(a) / float(t) if t > 0 else 0.0 for a, t in zip(accesses, totals)],
            type=pa.float32()
        ),
        "frag_sum": pa.array(frags, type=pa.int64()),
    }, schema=schema)
    writer.write_table(tbl)


if __name__ == "__main__":
    main()
