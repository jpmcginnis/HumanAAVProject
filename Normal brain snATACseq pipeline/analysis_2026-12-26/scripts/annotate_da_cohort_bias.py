"""Post-hoc DA cohort-bias annotation on nb_scored_adult_v13_final.parquet.

Computes `within_aerts_sn_log2fc` per peak using an 8-class Option B denom pool
restricted to Aerts-SN donors only, then:
  - Joins onto Dopaminergic rows as a new column
  - Adds `cohort_bias_risk_aerts_sn` boolean (within_aerts_sn_log2fc < 1.0)
  - Adds `log2FC_v2_cpm_bounded` column = min(global log2FC_v2_cpm, within_aerts_sn_log2fc)
    This is the HEADLINE score for Dopaminergic ranking/gating.
  - Non-DA rows: within_aerts_sn_log2fc NaN, cohort_bias_risk NaN,
    log2FC_v2_cpm_bounded = log2FC_v2_cpm (no change)
  - Writes final-final parquet
  - Prints canonical DA promoter table + new top-20 by bounded score + 5-tier landscape

Only reads Aerts-SN rows of the master pseudobulk (~300M of 1.22B rows) ~5-10 min.
"""
import polars as pl
import pandas as pd
import numpy as np
import time

PB = "/private/tmp/claude-501/s/105924368043/scratchpad/aerts_pathalpha_output/nb_donor_pseudobulk.v13.parquet"
SC = "/private/tmp/claude-501/s/105924368043/scratchpad/aerts_pathalpha_output/nb_scored_adult_v13_final.parquet"
OUT = "/private/tmp/claude-501/s/105924368043/scratchpad/aerts_pathalpha_output/nb_scored_adult_v13_final_annot.parquet"

CANON = ["Astrocyte","Dopaminergic","Endothelial","Excitatory","Inhibitory","Microglia","OPC","Oligodendrocyte"]
EVAL_MIN = 50
CPM_PSEUDOCOUNT = 0.1

t0 = time.time()
def log(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)

# --- 1. Build within-Aerts-SN inventory (evaluable donors only) ---
log("Building Aerts-SN evaluable inventory...")
inv_sn = (
    pl.scan_parquet(PB)
    .filter(pl.col("study_id")=="zen-19-aerts-pd-sn")
    .group_by(["donor_id","major_class"])
    .agg(pl.col("n_cells_total").max().alias("n_cells"))
    .filter(pl.col("n_cells") >= EVAL_MIN)
    .collect(engine="streaming")
)
log(f"  Aerts-SN evaluable donor-class: {inv_sn.height}")

n_eval_sn = inv_sn.group_by("major_class").agg(pl.len().alias("n_eval")).sort("n_eval", descending=True)
log(f"  n_eval per class (Aerts-SN only):")
print(n_eval_sn)

# Canonical classes only
inv_sn_canon = inv_sn.filter(pl.col("major_class").is_in(CANON))
eval_keys = inv_sn_canon.select(["donor_id","major_class"]).with_columns(pl.lit(1).alias("is_eval"))

# --- 2. Aggregate pseudobulk within Aerts-SN ---
log(f"Scanning Aerts-SN pseudobulk for canonical classes...")
pb = (
    pl.scan_parquet(PB)
    .filter((pl.col("study_id")=="zen-19-aerts-pd-sn") & pl.col("major_class").is_in(CANON))
    .join(eval_keys.lazy(), on=["donor_id","major_class"], how="inner")
    .with_columns((pl.col("frag_sum") / pl.col("n_cells_total")).alias("fpc"))
)

# Per-donor total frags for CPM (within Aerts-SN, canonical)
donor_tot = (
    pb.group_by(["donor_id","major_class"])
    .agg(pl.col("frag_sum").sum().alias("donor_class_total_frags"))
    .collect(engine="streaming")
)
log(f"  donor-class totals (SN canonical): {donor_tot.height}")

pb2 = (
    pb.join(donor_tot.lazy(), on=["donor_id","major_class"], how="inner")
    .with_columns((1_000_000 * pl.col("frag_sum") / pl.col("donor_class_total_frags")).alias("cpm"))
)

# Peak × class mean CPM (zero-aware over n_eval_sn)
n_eval_sn_canon = n_eval_sn.filter(pl.col("major_class").is_in(CANON)).rename({"n_eval":"n_eval_sn"})
log(f"  aggregating per (peak, class) within SN...")
agg_sn = (
    pb2.group_by(["peak_idx","major_class"])
    .agg(pl.col("cpm").sum().alias("sum_cpm_sn"))
    .collect(engine="streaming")
    .join(n_eval_sn_canon, on="major_class", how="left")
    .with_columns((pl.col("sum_cpm_sn") / pl.col("n_eval_sn")).alias("mean_cpm_sn"))
)
log(f"  agg rows (Aerts-SN canonical): {agg_sn.height:,}")

# --- 3. Also pull width + width_mult to compute cpm_wn (consistent with global scorer) ---
# Note: global scorer multiplies mean_cpm × width_mult = cpm_wn_v2. We do the same.
log(f"Joining peak width for cpm_wn_sn...")
sc_pd = pl.read_parquet(SC).to_pandas()
# Pull unique (peak_idx, width_mult)
peak_wm = sc_pd[["peak_idx","width"]].drop_duplicates("peak_idx").copy()
peak_wm["width_mult"] = np.where(peak_wm["width"] <= 500, 1.0, 500.0 / peak_wm["width"])
peak_wm_pl = pl.from_pandas(peak_wm[["peak_idx","width_mult"]])
agg_sn = agg_sn.join(peak_wm_pl, on="peak_idx", how="left")
agg_sn = agg_sn.with_columns([
    pl.col("width_mult").fill_null(1.0),
    (pl.col("mean_cpm_sn") * pl.col("width_mult")).alias("cpm_wn_sn"),
])

# --- 4. Pivot within-SN 8-class CPM; compute DA log2FC within SN ---
log(f"Pivoting + computing within_aerts_sn_log2fc for DA peaks...")
piv_sn = (agg_sn.to_pandas()
          .pivot_table(index="peak_idx", columns="major_class", values="cpm_wn_sn", fill_value=0.0))
# Make sure all 8 columns are there (missing classes = all 0)
for c in CANON:
    if c not in piv_sn.columns:
        piv_sn[c] = 0.0
piv_sn = piv_sn[CANON]
log(f"  pivot shape: {piv_sn.shape}")

# For DA: max_other_sn = max over 7 other canonical classes within SN
ci_da = CANON.index("Dopaminergic")
da_tgt_sn = piv_sn.values[:, ci_da]
others_sn = np.delete(piv_sn.values, ci_da, axis=1)
max_other_sn = others_sn.max(axis=1)
within_sn_lfc = np.log2((da_tgt_sn + CPM_PSEUDOCOUNT) / (max_other_sn + CPM_PSEUDOCOUNT))
log(f"  computed within_aerts_sn_log2fc for {len(within_sn_lfc):,} peaks")

# Which other class is max_other_sn for each peak
others_names = [c for c in CANON if c != "Dopaminergic"]
max_other_sn_class = np.array(others_names)[np.argmax(others_sn, axis=1)]

within_df = pd.DataFrame({
    "peak_idx": piv_sn.index.values,
    "within_aerts_sn_log2fc": within_sn_lfc,
    "within_aerts_sn_max_other_class": max_other_sn_class,
    "within_aerts_sn_da_cpm": da_tgt_sn,
    "within_aerts_sn_max_other_cpm": max_other_sn,
})

# --- 5. Join onto DA rows of sc_pd; compute bounded ---
log(f"Joining onto scored parquet DA rows + computing bounded score...")
is_da = sc_pd["major_class"] == "Dopaminergic"
sc_pd["within_aerts_sn_log2fc"] = np.nan
sc_pd["within_aerts_sn_max_other_class"] = None
sc_pd["cohort_bias_risk_aerts_sn"] = pd.NA
sc_pd["log2FC_v2_cpm_bounded"] = sc_pd["log2FC_v2_cpm"]  # default: no change

da_merged = sc_pd[is_da][["peak_idx","log2FC_v2_cpm"]].merge(within_df, on="peak_idx", how="left")
# Index alignment
da_idx = sc_pd.index[is_da]
sc_pd.loc[da_idx, "within_aerts_sn_log2fc"] = da_merged["within_aerts_sn_log2fc"].values
sc_pd.loc[da_idx, "within_aerts_sn_max_other_class"] = da_merged["within_aerts_sn_max_other_class"].values
# Fill NaN within-SN values (peaks with no Aerts-SN access at all) with -inf so min() kills them
within_fill = da_merged["within_aerts_sn_log2fc"].fillna(-np.inf).values
sc_pd.loc[da_idx, "cohort_bias_risk_aerts_sn"] = (within_fill < 1.0)
# Bounded = min(global, within_sn). NaN within-SN -> treat as -inf (drops to -inf; peaks with no SN data get worst score)
global_da = sc_pd.loc[da_idx, "log2FC_v2_cpm"].to_numpy()
sc_pd.loc[da_idx, "log2FC_v2_cpm_bounded"] = np.minimum(global_da, within_fill)

log(f"  DA rows: {int(is_da.sum()):,}  with within-SN data: {within_df.shape[0]:,}")

# --- 6. Save ---
log(f"Saving annotated scored parquet to {OUT}...")
pl.from_pandas(sc_pd).write_parquet(OUT, compression="zstd")
log(f"  saved {sc_pd.shape[0]:,} rows")

# --- 7. Canonical DA promoter check ---
log(f"\n=== Canonical DA promoters (global vs within-SN vs bounded) ===")
da_rows = sc_pd[is_da].copy()
canon_da = ["NR4A2","LMX1A","LMX1B","PITX3","DDC","CALB1","GFRA1","TH","SLC6A3","SLC18A2","ALDH1A1"]
print(f"{'gene':<10} {'det':>6} {'global':>8} {'within-SN':>10} {'bounded':>8} {'max_other_sn':>14}")
for g in canon_da:
    sub = da_rows[(da_rows["nearest_gene"]==g) & (da_rows["dist_to_tss_signed"].abs()<=2000)]
    if len(sub)==0:
        print(f"  {g:<10} [no TSS-prox peak]")
        continue
    i = sub["strength_wn_v2"].idxmax()
    r = sub.loc[i]
    moc = r["within_aerts_sn_max_other_class"] or "n/a"
    print(f"  {g:<10} {r['patient_detection_rate']*100:>5.1f}%  {r['log2FC_v2_cpm']:>+7.2f}  {r['within_aerts_sn_log2fc']:>+9.2f}  {r['log2FC_v2_cpm_bounded']:>+7.2f}  {moc:>13}")

# --- 8. New top-20 DA distal by BOUNDED score ---
log(f"\n=== New top-20 DA distal by bounded score ===")
da_land = da_rows[(da_rows["peak_type"]=="distal") & (da_rows["log2FC_v2_cpm_bounded"]>=1) & (da_rows["patient_detection_rate"]>=0.40)].copy()
top20 = da_land.nlargest(20, "log2FC_v2_cpm_bounded")
print(f"{'gene':<12} {'chrom':>6} {'pos_Mb':>7} {'det':>6} {'global':>8} {'within-SN':>10} {'bounded':>8}")
for _, r in top20.iterrows():
    print(f"  {r['nearest_gene']:<12} {r['chrom']:>6} {r['start']/1e6:>6.2f}  {r['patient_detection_rate']*100:>5.1f}%  {r['log2FC_v2_cpm']:>+7.2f}  {r['within_aerts_sn_log2fc']:>+9.2f}  {r['log2FC_v2_cpm_bounded']:>+7.2f}")

# --- 9. New landscape tiers (BOUNDED) for DA + comparison with GLOBAL for other classes ---
log(f"\n=== Landscape by bounded score (DA uses bounded; others use global) ===")
# For non-DA: use global. For DA: use bounded.
# The landscape metric: log2FC_v2_cpm_bounded (which equals global for non-DA, bounded for DA)
tiers = [(1, 0.40), (1, 0.60), (2, 0.60), (2, 0.80), (3, 0.80)]
for lmin, dmin in tiers:
    log(f"\n  log2FC_bounded>={lmin}, det>={dmin:.2f}, distal:")
    lc = sc_pd[(sc_pd["log2FC_v2_cpm_bounded"]>=lmin) & (sc_pd["patient_detection_rate"]>=dmin) & (sc_pd["peak_type"]=="distal")].groupby("major_class").size().sort_values(ascending=False)
    for cls, n in lc.items():
        print(f"    {cls:<18} {n:>10,}")

# --- 10. DA chr distribution of new top-1000 bounded ---
log(f"\n=== Chr distribution of new top-1000 DA distal (bounded) ===")
top1k_bounded = da_land.nlargest(1000, "log2FC_v2_cpm_bounded")
chrcnt = top1k_bounded["chrom"].value_counts(normalize=True).head(8).round(3)
print(chrcnt)
log(f"\n chr19+chr17 fraction of top-1000 DA (bounded): {(top1k_bounded['chrom'].isin(['chr19','chr17']).mean()*100):.1f}% (was 23.3% under global)")

log(f"\nDONE in {time.time()-t0:.0f}s")
