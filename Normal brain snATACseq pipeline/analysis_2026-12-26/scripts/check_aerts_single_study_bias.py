"""Check whether top Aerts-SN DA 'specific' peaks are a single-study GC/Tn5 bias
or genuine DA biology.

For each of the top-20 DA distal peaks AND the top-200 (chr19/chr17 subset):
  - Compute DA vs other-class CPM within Aerts-SN only (same study, controls GC bias)
  - Compute DA vs same-class in non-Aerts cohorts (cross-study specificity)
  - Rank each peak on 4 axes:
      a) DA specificity vs 8-class pool (global)
      b) DA specificity vs within-Aerts-SN classes
      c) DA signal in Aerts-SN vs non-Aerts cohorts (study effect isolated)
      d) DA-vs-Kamath concordance (within DA, do Kamath + Aerts agree?)

Peaks where (b) < 1 but (a) > 2 are single-study bias (DA looks selective globally
but not within Aerts-SN).
Peaks where (b) > 1 AND (c) is similar across studies are real DA biology.
"""
import polars as pl
import pandas as pd
import numpy as np

PB   = "/private/tmp/claude-501/s/105924368043/scratchpad/aerts_pathalpha_output/nb_donor_pseudobulk.v13.parquet"
META = "/private/tmp/claude-501/s/105924368043/scratchpad/aerts_pathalpha_output/peak_metadata.new.parquet"
SC   = "/private/tmp/claude-501/s/105924368043/scratchpad/aerts_pathalpha_output/nb_scored_adult_v13_final.parquet"

PSEUDO = 0.1
EVAL_MIN = 50

print("Loading scored (Option B, final v13) + finding top-20 DA distal...")
sc = pl.read_parquet(SC).to_pandas()
da_land = sc[(sc["major_class"]=="Dopaminergic")
             & (sc["peak_type"]=="distal")
             & (sc["log2FC_v2_cpm"]>=1)
             & (sc["patient_detection_rate"]>=0.40)]
top20 = da_land.nlargest(20, "strength_wn_v2")[["peak_idx","nearest_gene","chrom","start","end","log2FC_v2_cpm","cpm_wn_v2","patient_detection_rate"]]
top200 = da_land.nlargest(200, "strength_wn_v2")

chr19_17_in_top200 = top200[top200["chrom"].isin(["chr19","chr17"])]
print(f"  top-20 DA peak_idxs: {top20['peak_idx'].tolist()[:5]}... ({len(top20)})")
print(f"  of top-200: chr19/chr17 subset = {len(chr19_17_in_top200)}")
peaks_to_check = sorted(set(top20["peak_idx"].tolist() + chr19_17_in_top200["peak_idx"].tolist()))
print(f"  total peaks to inspect: {len(peaks_to_check)}")

# Inventory for evaluable (donor, class, study) pairs
print("\nLoading pseudobulk filtered to those peaks (no groupby on full 1.2B rows)...")
pb = (
    pl.scan_parquet(PB)
    .filter(pl.col("peak_idx").is_in(peaks_to_check))
    .with_columns([
        (pl.col("frag_sum") / pl.col("n_cells_total")).alias("fpc"),
    ])
    .collect(engine="streaming")
)
print(f"  pseudobulk rows for these peaks: {pb.height:,}")

# Evaluable donor-class pairs (built from full pseudobulk)
print("  loading inventory...")
inv = (
    pl.scan_parquet(PB)
    .group_by(["donor_id","major_class","study_id"])
    .agg(pl.col("n_cells_total").max().alias("n_cells"))
    .collect(engine="streaming")
    .filter(pl.col("n_cells") >= EVAL_MIN)
)
print(f"  evaluable donor-class-study: {inv.height:,}")

pb_ev = pb.join(inv.select(["donor_id","major_class","study_id"]).with_columns(pl.lit(1).alias("is_eval")),
                on=["donor_id","major_class","study_id"], how="inner")

# Compute per-cohort mean fpc per (peak, major_class, is_aerts_sn)
pb_ev = pb_ev.with_columns(
    (pl.col("study_id")=="zen-19-aerts-pd-sn").alias("is_aerts_sn")
)

# Aggregate: for each (peak_idx, major_class, is_aerts_sn), mean fpc over eval donors
# (n_eval_donors is per (class, is_aerts_sn))
n_eval_within = (
    inv.with_columns((pl.col("study_id")=="zen-19-aerts-pd-sn").alias("is_aerts_sn"))
    .group_by(["major_class","is_aerts_sn"])
    .agg(pl.len().alias("n_eval_donors"))
)
print(f"\nn_eval donors per (class, is_aerts_sn):")
print(n_eval_within.filter(pl.col("major_class").is_in(["Dopaminergic","Astrocyte","Oligodendrocyte","Microglia","Inhibitory","Excitatory","OPC","Endothelial"])).sort(["major_class","is_aerts_sn"]))

agg = (
    pb_ev.group_by(["peak_idx","major_class","is_aerts_sn"])
    .agg(pl.col("fpc").sum().alias("sum_fpc"))
    .join(n_eval_within, on=["major_class","is_aerts_sn"], how="left")
    .with_columns((pl.col("sum_fpc") / pl.col("n_eval_donors")).alias("mean_fpc"))
)

# For each peak_to_check, compute:
#   (a) global DA log2FC vs 8-class canonical (already in sc_pd)
#   (b) within-Aerts-SN: DA vs max(other 8-class, is_aerts_sn=True)
#   (c) within-DA: Aerts-SN DA fpc vs non-Aerts-SN DA fpc (Kamath GSE266303)
# Pivot for (b): per peak, by (class, is_aerts_sn)
agg_pd = agg.to_pandas()
# Only 8 canonical classes
CANON = ["Astrocyte","Dopaminergic","Endothelial","Excitatory","Inhibitory","Microglia","Oligodendrocyte","OPC"]
agg_pd = agg_pd[agg_pd["major_class"].isin(CANON)].copy()

# Build lookups
# fpc_sn[(peak_idx, class)] = Aerts-SN mean_fpc
# fpc_other[(peak_idx, class)] = non-Aerts-SN mean_fpc
rows = []
for peak in peaks_to_check:
    # Pull the row from top20 or top200
    row = sc[(sc["major_class"]=="Dopaminergic") & (sc["peak_idx"]==peak)]
    if len(row)==0: continue
    r = row.iloc[0]
    gene = r["nearest_gene"]; chrom = r["chrom"]; pos = r["start"]
    log2fc_global = r["log2FC_v2_cpm"]
    det_global = r["patient_detection_rate"]
    # Per-class values at this peak
    pd_peak = agg_pd[agg_pd["peak_idx"]==peak]
    within_aerts = pd_peak[pd_peak["is_aerts_sn"]==True].set_index("major_class")["mean_fpc"]
    outside_aerts = pd_peak[pd_peak["is_aerts_sn"]==False].set_index("major_class")["mean_fpc"]
    # (b) Within-Aerts DA vs max(within-Aerts other canonicals)
    da_in_sn = within_aerts.get("Dopaminergic", 0.0)
    others_in_sn = within_aerts.reindex([c for c in CANON if c != "Dopaminergic"]).fillna(0.0)
    max_other_in_sn = others_in_sn.max()
    lfc_within_sn = np.log2((da_in_sn + 1e-4) / (max_other_in_sn + 1e-4))
    # (c) DA Aerts-SN vs DA Kamath (non-Aerts-SN study)
    da_outside = outside_aerts.get("Dopaminergic", 0.0)  # mean_fpc over non-Aerts-SN DA donors (~2 Kamath)
    # (d) Max class globally at this peak
    all_classes = pd.concat([within_aerts, outside_aerts])
    rows.append({
        "peak_idx": peak,
        "gene": gene,
        "chrom": chrom,
        "pos_Mb": pos/1e6,
        "det": det_global,
        "l2fc_global_cpm": log2fc_global,
        "da_fpc_sn": da_in_sn,
        "max_other_fpc_within_sn": max_other_in_sn,
        "other_arg_within_sn": others_in_sn.idxmax() if max_other_in_sn > 0 else "none",
        "l2fc_within_aerts_sn_raw": lfc_within_sn,
        "da_fpc_nonSN": da_outside,
        "sn_vs_nonSN_fold": (da_in_sn+1e-4)/(da_outside+1e-4),
    })

out = pd.DataFrame(rows)
out["is_top20"] = out["peak_idx"].isin(top20["peak_idx"].tolist())
out["is_chr19_chr17"] = out["chrom"].isin(["chr19","chr17"])

print("\n=== Top-20 Aerts-SN DA peaks: within-Aerts specificity + SN-vs-nonSN fold ===")
cols_show = ["gene","chrom","pos_Mb","det","l2fc_global_cpm","da_fpc_sn","max_other_fpc_within_sn","other_arg_within_sn","l2fc_within_aerts_sn_raw","da_fpc_nonSN","sn_vs_nonSN_fold"]
top20_show = out[out["is_top20"]].sort_values("l2fc_global_cpm", ascending=False)
with pd.option_context("display.max_columns", None, "display.width", 240):
    print(top20_show[cols_show].round(3).to_string(index=False))

print("\n=== Summary: top-20 peaks where within-Aerts-SN log2FC < 1 (suspected cohort bias) ===")
bias = top20_show[top20_show["l2fc_within_aerts_sn_raw"] < 1]
print(f"  count: {len(bias)}")
if len(bias):
    print(bias[cols_show].round(3).to_string(index=False))

print("\n=== chr19 + chr17 subset of top-200 (JP flagged): mean l2fc_within_aerts_sn ===")
chr_sub = out[out["is_chr19_chr17"]]
print(f"  count: {len(chr_sub)}")
if len(chr_sub):
    bias_chr = chr_sub[chr_sub["l2fc_within_aerts_sn_raw"] < 1]
    real_chr = chr_sub[chr_sub["l2fc_within_aerts_sn_raw"] >= 1]
    print(f"  within-Aerts-SN log2FC < 1 (bias): {len(bias_chr)}")
    print(f"  within-Aerts-SN log2FC >= 1 (real): {len(real_chr)}")
    print(f"  median l2fc_within_sn: {chr_sub['l2fc_within_aerts_sn_raw'].median():.2f}")
    print(f"  median sn_vs_nonSN fold: {chr_sub['sn_vs_nonSN_fold'].median():.2f}")

print("\nDONE")
