"""Build the new non-Aerts union (peak_metadata + BED) by removing the 943k
Aerts-only T2T slots from the original peak_metadata. Re-index 0..M-1."""
import polars as pl
import time
from pathlib import Path

ROOT = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
OUT  = Path("/private/tmp/claude-501/s/105924368043/scratchpad/aerts_pathalpha_output")
OUT.mkdir(exist_ok=True)

PB_IN   = ROOT / "scoring_v2_rescore_2026-12-24/nb_donor_pseudobulk.2026-12-25.parquet"
META_IN = ROOT / "atlas_analysis_outputs_12-18/peak_metadata.2026-12-13.parquet"

t0 = time.time()
def log(m): print(f"[{time.time()-t0:>4.0f}s] {m}", flush=True)

log("Loading peak_metadata...")
meta = pl.read_parquet(META_IN)
log(f"  original rows: {meta.height:,}")

log("Classifying peaks by cohort source from pseudobulk...")
pb = pl.scan_parquet(PB_IN)
peak_src = (
    pb.select(["peak_idx","study_id"]).unique()
    .with_columns(pl.col("study_id").str.contains("aerts").alias("is_aerts"))
    .group_by("peak_idx").agg([
        pl.col("is_aerts").any().alias("has_aerts"),
        (~pl.col("is_aerts")).any().alias("has_non_aerts"),
    ])
    .collect(engine="streaming")
)
meta = meta.join(peak_src, on="peak_idx", how="left").with_columns([
    pl.col("has_aerts").fill_null(False),
    pl.col("has_non_aerts").fill_null(False),
])

n_aerts_only = int((meta["has_aerts"] & ~meta["has_non_aerts"]).sum())
n_non_aerts  = int(meta["has_non_aerts"].sum())
n_peakfree   = int((~meta["has_aerts"] & ~meta["has_non_aerts"]).sum())
log(f"  Aerts-only T2T (to drop):      {n_aerts_only:,}")
log(f"  non-Aerts (keep):              {n_non_aerts:,}")
log(f"  fragment-free in current pb:   {n_peakfree:,}  (will keep — appear in BED but score 0)")

# New union = original MINUS Aerts-only T2T slots
new_meta = (
    meta.filter(~(pl.col("has_aerts") & ~pl.col("has_non_aerts")))
    .select(["peak_idx","peak_id","chrom","start","end","width","peak_type","nearest_gene","dist_to_tss_signed","is_intergenic_distal"])
    .rename({"peak_idx":"old_peak_idx"})
    .sort(["chrom","start","end"])
    .with_row_index("peak_idx")
)
log(f"  new union size: {new_meta.height:,}")

# Write peak_metadata + BED + old→new map
new_meta.write_parquet(OUT / "peak_metadata.new.parquet")
log(f"  wrote peak_metadata.new.parquet")

# BED3 for phase_C
new_meta.select(["chrom","start","end"]).write_csv(
    OUT / "narrow_union_new.bed", separator="\t", include_header=False
)
log(f"  wrote narrow_union_new.bed")

# old → new peak_idx map (shared peaks only; Aerts-only slots are excluded)
remap = new_meta.select(["old_peak_idx","peak_idx"]).rename({"peak_idx":"new_peak_idx"})
remap.write_parquet(OUT / "peak_idx_remap_shared.parquet")
log(f"  wrote peak_idx_remap_shared.parquet ({remap.height:,} entries)")

log(f"\nDONE in {time.time()-t0:.0f}s")
