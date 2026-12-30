"""Post-hoc fix for within_aerts_sn_log2fc on the strict-adult parquet.

My strict rescore (rescore_v13_adult_strict_2026-12-27.py) computed within-SN
log2FC using RAW cpm instead of width-normalized cpm, and didn't filter to
evaluable Aerts-SN donors. This underestimates the within-SN values vs. the
original annotate_da_cohort_bias.py and causes DA bounded log2FC to drop
by ~0.5–1.0 across the board (TH bounded: +2.78 → +2.22; landscape 19k → 3k).

This patch recomputes:
  - within_aerts_sn_log2fc using cpm_wn (width-normalized, matches global scorer)
  - Evaluable-only Aerts-SN donors (n_cells >= 50 per donor × class)
  - Updates log2FC_v2_cpm_bounded = min(global, within_sn)
  - Updates cohort_bias_risk_aerts_sn
  - Writes back to the parquet (overwrites)
"""
import polars as pl
import pandas as pd
import numpy as np
from pathlib import Path
import time

V3 = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26")
PB = V3 / "parquets/nb_donor_pseudobulk_v13_2026-12-26.parquet"
SC = V3 / "parquets/nb_scored_adult_v13_2026-12-26.parquet"

CANON = ["Astrocyte", "Dopaminergic", "Endothelial", "Excitatory",
         "Inhibitory", "Microglia", "OPC", "Oligodendrocyte"]
EVAL_MIN = 50
CPM_PSEUDOCOUNT = 0.1

t0 = time.time()
def log(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)


# --- 1. Aerts-SN evaluable inventory (same as annotate_da_cohort_bias.py) ---
log("Aerts-SN evaluable inventory...")
inv_sn = (pl.scan_parquet(PB)
          .filter(pl.col("study_id") == "zen-19-aerts-pd-sn")
          .group_by(["donor_id", "major_class"])
          .agg(pl.col("n_cells_total").max().alias("n_cells"))
          .filter(pl.col("n_cells") >= EVAL_MIN)
          .collect(engine="streaming"))
log(f"  evaluable SN donor×class: {inv_sn.height}")
n_eval_sn_canon = (inv_sn.filter(pl.col("major_class").is_in(CANON))
                   .group_by("major_class").agg(pl.len().alias("n_eval_sn")))
log("  n_eval_sn per canonical class:")
print(n_eval_sn_canon.sort("n_eval_sn", descending=True).to_pandas().to_string(index=False))


# --- 2. Scan Aerts-SN pseudobulk, filter to evaluable + canonical ---
log("\nScanning Aerts-SN pseudobulk × canonical × evaluable...")
inv_sn_canon = inv_sn.filter(pl.col("major_class").is_in(CANON))
eval_keys = inv_sn_canon.select(["donor_id", "major_class"]).with_columns(pl.lit(1).alias("is_eval"))

pb = (pl.scan_parquet(PB)
      .filter((pl.col("study_id") == "zen-19-aerts-pd-sn") & pl.col("major_class").is_in(CANON))
      .join(eval_keys.lazy(), on=["donor_id", "major_class"], how="inner"))

# donor-class totals for CPM
donor_tot = (pb.group_by(["donor_id", "major_class"])
             .agg(pl.col("frag_sum").sum().alias("donor_class_total_frags"))
             .collect(engine="streaming"))
log(f"  donor-class totals: {donor_tot.height}")

pb2 = (pb.join(donor_tot.lazy(), on=["donor_id", "major_class"], how="inner")
       .with_columns((1_000_000 * pl.col("frag_sum") / pl.col("donor_class_total_frags")).alias("cpm")))

agg_sn = (pb2.group_by(["peak_idx", "major_class"])
          .agg(pl.col("cpm").sum().alias("sum_cpm_sn"))
          .collect(engine="streaming")
          .join(n_eval_sn_canon, on="major_class", how="left")
          .with_columns((pl.col("sum_cpm_sn") / pl.col("n_eval_sn")).alias("mean_cpm_sn")))
log(f"  agg rows: {agg_sn.height:,}")


# --- 3. Attach width_mult + compute cpm_wn_sn ---
log("Attaching width × computing cpm_wn_sn...")
sc_pd = pl.read_parquet(SC).to_pandas()
peak_wm = sc_pd[["peak_idx", "width"]].drop_duplicates("peak_idx").copy()
peak_wm["width_mult"] = np.where(peak_wm["width"] <= 500, 1.0, 500.0 / peak_wm["width"])
peak_wm_pl = pl.from_pandas(peak_wm[["peak_idx", "width_mult"]])
agg_sn = agg_sn.join(peak_wm_pl, on="peak_idx", how="left").with_columns([
    pl.col("width_mult").fill_null(1.0),
    (pl.col("mean_cpm_sn") * pl.col("width_mult")).alias("cpm_wn_sn"),
])


# --- 4. Pivot within-SN 8-class cpm_wn → within_aerts_sn_log2fc for DA ---
log("Pivoting within-SN, computing DA log2FC...")
piv_sn = (agg_sn.to_pandas()
          .pivot_table(index="peak_idx", columns="major_class", values="cpm_wn_sn", fill_value=0.0))
for c in CANON:
    if c not in piv_sn.columns: piv_sn[c] = 0.0
piv_sn = piv_sn[CANON]
log(f"  pivot shape: {piv_sn.shape}")

ci_da = CANON.index("Dopaminergic")
da_tgt_sn = piv_sn.values[:, ci_da]
others_sn = np.delete(piv_sn.values, ci_da, axis=1)
max_other_sn = others_sn.max(axis=1)
within_sn_lfc = np.log2((da_tgt_sn + CPM_PSEUDOCOUNT) / (max_other_sn + CPM_PSEUDOCOUNT))
others_names = [c for c in CANON if c != "Dopaminergic"]
max_other_sn_class = np.array(others_names)[np.argmax(others_sn, axis=1)]

within_df = pd.DataFrame({
    "peak_idx": piv_sn.index.values,
    "within_aerts_sn_log2fc_fixed": within_sn_lfc,
    "within_aerts_sn_max_other_class_fixed": max_other_sn_class,
})
log(f"  within-SN computed for {len(within_df):,} peaks")


# --- 5. Merge onto DA rows, recompute bounded + bias ---
log("Updating parquet DA rows in-place...")
is_da = sc_pd["major_class"] == "Dopaminergic"
log(f"  DA rows: {int(is_da.sum()):,}")

merged = sc_pd[is_da][["peak_idx"]].merge(within_df, on="peak_idx", how="left")
da_idx = sc_pd.index[is_da]
sc_pd.loc[da_idx, "within_aerts_sn_log2fc"] = merged["within_aerts_sn_log2fc_fixed"].values
# For max_other_class: drop and rebuild as pure-string column (None for non-DA rows)
# This avoids mixed-dtype issues when writing to parquet via polars/pyarrow.
sc_pd["within_aerts_sn_max_other_class"] = None  # reset all rows to None
sc_pd["within_aerts_sn_max_other_class"] = sc_pd["within_aerts_sn_max_other_class"].astype("object")
max_other_strings = merged["within_aerts_sn_max_other_class_fixed"].values
# Replace NaN with None so pyarrow treats as null string
clean_strings = [str(s) if isinstance(s, str) else None for s in max_other_strings]
sc_pd.loc[da_idx, "within_aerts_sn_max_other_class"] = clean_strings

# Bounded = min(global, within_sn). NaN → -inf.
within_fill = merged["within_aerts_sn_log2fc_fixed"].fillna(-np.inf).values
global_da = sc_pd.loc[da_idx, "log2FC_v2_cpm"].to_numpy()
sc_pd.loc[da_idx, "log2FC_v2_cpm_bounded"] = np.minimum(global_da, within_fill)
sc_pd.loc[da_idx, "cohort_bias_risk_aerts_sn"] = (within_fill < 1.0)

# Save
log("Writing parquet...")
pl.from_pandas(sc_pd).write_parquet(SC, compression="zstd")
log(f"  overwrote {SC.name} ({SC.stat().st_size/1e6:.1f} MB)")


# --- 6. Sanity: TH, SLC6A3, SLC18A2 bounded values ---
log("\nCanonical DA promoter sanity:")
da_rows = sc_pd[is_da]
for g in ["TH", "SLC6A3", "SLC18A2", "NR4A2", "LMX1A", "LMX1B"]:
    sub = da_rows[(da_rows["nearest_gene"] == g) & (da_rows["dist_to_tss_signed"].abs() <= 2000)]
    if len(sub) == 0:
        log(f"  {g:<10} [no TSS-prox peak]")
        continue
    r = sub.loc[sub["strength_wn_v2"].idxmax()]
    log(f"  {g:<10} det={r['patient_detection_rate']*100:>5.1f}%  global={r['log2FC_v2_cpm']:+.2f}  within-SN={r['within_aerts_sn_log2fc']:+.2f}  bounded={r['log2FC_v2_cpm_bounded']:+.2f}")


# --- 7. DA landscape at log2FC>=1, det>=0.40, distal ---
n_da_select = int(((da_rows["log2FC_v2_cpm_bounded"] >= 1) &
                   (da_rows["patient_detection_rate"] >= 0.40) &
                   (da_rows["peak_type"] == "distal")).sum())
log(f"\nDA selective distal peaks (bounded>=1, det>=40%): {n_da_select:,}")

log(f"\nDONE in {time.time()-t0:.0f}s")
