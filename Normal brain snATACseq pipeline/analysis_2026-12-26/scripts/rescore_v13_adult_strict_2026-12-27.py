"""v1.3 adult re-score — STRICT stage=='adult' filter patch (2026-12-27).

Fixes the leakage bug in rescore_v13_final.py (2026-12-26): the original script
did not filter donors by stage, so the "adult" scored parquet silently included
5–22 non-adult donors per class (Veiga adolescents, GSE305146 fetal, Hwang
mixed-stage, GSE336954 1 adolescent). This patched version:

  - Loads master_donors.tsv and keeps only donor_id×cohort_slug pairs with
    track=='main', included=='YES', stage=='adult'.
  - Strips Aerts _SN/_CC suffixes to match pseudobulk donor_ids.
  - Builds the inventory only from strict-adult donors × class × n_cells>=50.
  - Scores against the 8-canonical Option B denominator, with bounded DA
    log2FC (unchanged from v13_final.py).

Also carries over the strict-adult donor list AND the log2FC_v2_cpm_bounded
computation (within-Aerts-SN DA bound) — same as the original except with the
leakage removed.

Output: nb_scored_adult_v13_2026-12-26.parquet (OVERWRITES the leaked parquet).
"""
import polars as pl
import numpy as np
import pandas as pd
import time, zlib, re
from pathlib import Path

ROOT = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
V3 = ROOT / "scoring_v3_rescore_2026-12-26"
PB_PATH = V3 / "parquets" / "nb_donor_pseudobulk_v13_2026-12-26.parquet"
META_PATH = V3 / "metadata" / "peak_metadata_v13_2026-12-26.parquet"
MASTER = ROOT / "metadata" / "nb_atlas_master_donors.tsv"
OUT_PATH = V3 / "parquets" / "nb_scored_adult_v13_2026-12-26.parquet"  # overwrite

EVAL_MIN_CELLS = 50
DENOM_N_EVAL_MIN = 25
CANONICAL_CLASSES = {"Astrocyte", "Dopaminergic", "Endothelial", "Excitatory",
                     "Inhibitory", "Microglia", "Oligodendrocyte", "OPC"}
DENOM_EXCLUDE_CLASSES = ["Unclassified", "Neuron_other", "Immune_other"]
CPM_PSEUDOCOUNT = 0.1
RAW_PSEUDOCOUNT = 1e-4
LEAKAGE_FLOOR = 5

t0 = time.time()
def log(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)


# --- STRICT ADULT donor filter ---
log("Loading master donors (strict stage=='adult')...")
m = pd.read_csv(MASTER, sep='\t', dtype=str)
m_adult = m[(m['track'] == 'main') & (m['included'] == 'YES') & (m['stage'] == 'adult')].drop_duplicates(['cohort_slug', 'donor_id'])
adult_pairs = set(zip(m_adult['cohort_slug'], m_adult['donor_id']))
log(f"  adult donor×cohort pairs in master: {len(adult_pairs)}")

# Pseudobulk donor list with cohort
pb_donors = (pl.scan_parquet(PB_PATH).select(['donor_id', 'study_id']).unique().collect().to_pandas())


def canon(r):
    if r['study_id'].startswith('zen-19-aerts-pd-'):
        return re.sub(r'_(SN|CC)$', '', r['donor_id'])
    return r['donor_id']


pb_donors['donor_key'] = pb_donors.apply(canon, axis=1)
pb_donors['is_adult'] = pb_donors.apply(lambda r: (r['study_id'], r['donor_key']) in adult_pairs, axis=1)
strict_adult_donor_ids = set(pb_donors[pb_donors['is_adult']]['donor_id'].tolist())
log(f"  strict-adult donors in pseudobulk: {len(strict_adult_donor_ids)}")
log(f"  dropped (non-adult): {len(pb_donors) - len(strict_adult_donor_ids)}")


# --- Inventory from STRICT ADULT pseudobulk subset ---
log("\nBuilding inventory from strict-adult pseudobulk...")
inv = (
    pl.scan_parquet(PB_PATH)
    .filter(pl.col("donor_id").is_in(list(strict_adult_donor_ids)))
    .group_by(["donor_id", "major_class", "study_id"])
    .agg(pl.col("n_cells_total").max().alias("n_cells"))
    .collect(engine="streaming")
)
log(f"  inventory rows: {inv.height:,}")
eval_donors = inv.filter(pl.col("n_cells") >= EVAL_MIN_CELLS)
log(f"  evaluable (n_cells>={EVAL_MIN_CELLS}): {eval_donors.height:,}")

n_eval_per_class = eval_donors.group_by("major_class").agg(pl.len().alias("n_eval_donors"))
log(f"  n_eval by class:")
with pl.Config(tbl_rows=25):
    print(n_eval_per_class.sort("n_eval_donors", descending=True))

denom_classes = (
    n_eval_per_class
    .filter(pl.col("n_eval_donors") >= DENOM_N_EVAL_MIN)
    .filter(~pl.col("major_class").is_in(DENOM_EXCLUDE_CLASSES))
    .filter(pl.col("major_class").is_in(list(CANONICAL_CLASSES)))
    ["major_class"].to_list()
)
log(f"\nDenom pool (strict-adult Option B, 8-canonical, n_eval>={DENOM_N_EVAL_MIN}):")
log(f"  {sorted(denom_classes)}")


# --- Peak metadata ---
log(f"\nLoading peak_metadata...")
meta = pl.read_parquet(META_PATH).select(["peak_idx", "peak_id", "chrom", "start", "end", "width",
                                          "nearest_gene", "dist_to_tss_signed", "peak_type"])
log(f"  peaks: {meta.height:,}")


# --- Aggregate per-peak × class (strict-adult donors only) ---
log(f"\nAggregating pseudobulk (strict-adult donors)...")
pb = pl.scan_parquet(PB_PATH).filter(pl.col("donor_id").is_in(list(strict_adult_donor_ids)))
eval_keys = eval_donors.select(["donor_id", "major_class", "study_id"]).with_columns(pl.lit(True).alias("is_eval"))
pb = pb.join(eval_keys.lazy(), on=["donor_id", "major_class", "study_id"], how="inner")

donor_tot = (
    pb.group_by(["donor_id", "major_class", "study_id"])
    .agg(pl.col("frag_sum").sum().alias("donor_class_total_frags"))
    .collect(engine="streaming")
)
log(f"  donor-class totals: {donor_tot.height:,}")

pb2 = (
    pb.join(donor_tot.lazy(), on=["donor_id", "major_class", "study_id"], how="inner")
    .with_columns([
        (pl.col("frag_sum") / pl.col("n_cells_total")).alias("fpc"),
        (1_000_000 * pl.col("frag_sum") / pl.col("donor_class_total_frags")).alias("cpm"),
        (pl.col("n_cells_access") > 0).cast(pl.Int32).alias("is_detected"),
    ])
)

agg = (
    pb2.group_by(["peak_idx", "major_class"])
    .agg([
        pl.col("fpc").sum().alias("sum_fpc"),
        pl.col("cpm").sum().alias("sum_cpm"),
        pl.col("is_detected").sum().alias("n_det"),
        pl.col("frag_sum").sum().alias("tot_frag"),
    ])
    .collect(engine="streaming")
)
agg = agg.join(n_eval_per_class, on="major_class", how="left")
agg = agg.with_columns([
    (pl.col("sum_fpc") / pl.col("n_eval_donors")).alias("mean_fpc"),
    (pl.col("sum_cpm") / pl.col("n_eval_donors")).alias("mean_cpm"),
    (pl.col("n_det") / pl.col("n_eval_donors")).alias("patient_detection_rate"),
])
log(f"  agg rows: {agg.height:,}")

sc = agg.join(meta.select(["peak_idx", "width", "chrom", "start", "end", "peak_id",
                           "nearest_gene", "peak_type", "dist_to_tss_signed"]), on="peak_idx", how="left")
sc = sc.with_columns([
    pl.col("width").fill_null(500),
    pl.when(pl.col("width") <= 500).then(1.0).otherwise(500.0 / pl.col("width")).alias("width_mult"),
]).with_columns([
    (pl.col("mean_fpc") * pl.col("width_mult")).alias("strength_wn_v2"),
    (pl.col("mean_cpm") * pl.col("width_mult")).alias("cpm_wn_v2"),
])


# --- log2FC CPM (Option B pool) + raw ---
log(f"\nComputing log2FC: CPM pool={sorted(denom_classes)}, pseudo_cpm={CPM_PSEUDOCOUNT}, pseudo_raw={RAW_PSEUDOCOUNT}")
sc_pd = sc.to_pandas()

piv_cpm = sc_pd[sc_pd["major_class"].isin(denom_classes)].pivot_table(
    index="peak_idx", columns="major_class", values="cpm_wn_v2", fill_value=0.0
)[denom_classes]
piv_arr_cpm = piv_cpm.values
piv_idx = piv_cpm.index.values

piv_raw = sc_pd[sc_pd["major_class"].isin(denom_classes)].pivot_table(
    index="peak_idx", columns="major_class", values="strength_wn_v2", fill_value=0.0
)[denom_classes].reindex(piv_idx).values

log(f"  pivot shape: {piv_arr_cpm.shape}")

log2fc_rows = []
for cls in sc_pd["major_class"].unique():
    if cls in denom_classes:
        ci = denom_classes.index(cls)
        tgt_cpm = piv_arr_cpm[:, ci]
        tgt_raw = piv_raw[:, ci]
        others_cpm = np.delete(piv_arr_cpm, ci, axis=1)
        others_raw = np.delete(piv_raw, ci, axis=1)
    else:
        sub_cpm = sc_pd[sc_pd["major_class"] == cls].set_index("peak_idx")["cpm_wn_v2"]
        sub_raw = sc_pd[sc_pd["major_class"] == cls].set_index("peak_idx")["strength_wn_v2"]
        tgt_cpm = np.array([sub_cpm.get(pk, 0.0) for pk in piv_idx])
        tgt_raw = np.array([sub_raw.get(pk, 0.0) for pk in piv_idx])
        others_cpm = piv_arr_cpm
        others_raw = piv_raw
    max_other_cpm = others_cpm.max(axis=1)
    max_other_raw = others_raw.max(axis=1)
    lfc_cpm = np.log2((tgt_cpm + CPM_PSEUDOCOUNT) / (max_other_cpm + CPM_PSEUDOCOUNT))
    lfc_raw = np.log2((tgt_raw + RAW_PSEUDOCOUNT) / (max_other_raw + RAW_PSEUDOCOUNT))
    for pk, vc, vr in zip(piv_idx, lfc_cpm, lfc_raw):
        log2fc_rows.append((int(pk), cls, float(vc), float(vr)))

lfc_df = pd.DataFrame(log2fc_rows, columns=["peak_idx", "major_class", "log2FC_v2_cpm", "log2FC_v2_raw"])
sc_pd = sc_pd.merge(lfc_df, on=["peak_idx", "major_class"], how="left")


# --- DA bounded log2FC: min(global, within_aerts_sn) ---
log(f"\nComputing within-Aerts-SN DA bound...")
aerts_sn_donors = pb_donors[(pb_donors["study_id"] == "zen-19-aerts-pd-sn") & pb_donors["is_adult"]]["donor_id"].tolist()
log(f"  Aerts-SN adult donors: {len(aerts_sn_donors)}")
# Within-Aerts-SN log2FC: filter pseudobulk to those donors only, recompute DA vs others among same donor pool
pb_sn = (pl.scan_parquet(PB_PATH)
         .filter(pl.col("donor_id").is_in(aerts_sn_donors))
         .collect(engine="streaming").to_pandas())
pb_sn['fpc'] = pb_sn['frag_sum'] / pb_sn['n_cells_total']
# donor_class_total for CPM
sn_tot = pb_sn.groupby(['donor_id', 'major_class'])['frag_sum'].sum().rename('donor_class_total_frags').reset_index()
pb_sn = pb_sn.merge(sn_tot, on=['donor_id', 'major_class'])
pb_sn['cpm'] = 1e6 * pb_sn['frag_sum'] / pb_sn['donor_class_total_frags']
# Evaluable Aerts-SN donors per class
sn_eval = pb_sn.groupby(['donor_id', 'major_class'])['n_cells_total'].max().reset_index()
sn_eval['is_eval'] = sn_eval['n_cells_total'] >= EVAL_MIN_CELLS
sn_n_eval = sn_eval[sn_eval['is_eval']].groupby('major_class').size().rename('sn_n_eval').to_dict()
# Mean CPM per peak×class within Aerts-SN
sn_agg = pb_sn[pb_sn['major_class'].isin(denom_classes)].groupby(['peak_idx', 'major_class'])['cpm'].mean().reset_index()
# Pivot
sn_piv = sn_agg.pivot_table(index='peak_idx', columns='major_class', values='cpm', fill_value=0.0)
for c in denom_classes:
    if c not in sn_piv.columns: sn_piv[c] = 0.0
sn_piv = sn_piv[denom_classes]
# For DA, compute within-SN log2FC
if 'Dopaminergic' in denom_classes:
    ci = denom_classes.index('Dopaminergic')
    tgt = sn_piv.values[:, ci]
    others = np.delete(sn_piv.values, ci, axis=1)
    max_other = others.max(axis=1)
    sn_lfc_da = np.log2((tgt + CPM_PSEUDOCOUNT) / (max_other + CPM_PSEUDOCOUNT))
    sn_max_other_da = max_other
    sn_lfc_df = pd.DataFrame({
        'peak_idx': sn_piv.index.values,
        'within_aerts_sn_log2fc': sn_lfc_da,
        'within_aerts_sn_max_other_class': sn_max_other_da
    })
else:
    sn_lfc_df = pd.DataFrame(columns=['peak_idx', 'within_aerts_sn_log2fc', 'within_aerts_sn_max_other_class'])
log(f"  within-SN DA rows: {len(sn_lfc_df)}")

# Merge back and compute bounded DA (DA rows only)
da_mask = sc_pd['major_class'] == 'Dopaminergic'
if da_mask.any() and len(sn_lfc_df):
    sc_pd = sc_pd.merge(sn_lfc_df, on='peak_idx', how='left')
    sc_pd['log2FC_v2_cpm_bounded'] = np.where(
        da_mask,
        np.minimum(sc_pd['log2FC_v2_cpm'].fillna(0), sc_pd['within_aerts_sn_log2fc'].fillna(np.inf)),
        sc_pd['log2FC_v2_cpm']
    )
    sc_pd['cohort_bias_risk_aerts_sn'] = (da_mask & (sc_pd['within_aerts_sn_log2fc'] < sc_pd['log2FC_v2_cpm'])).astype(bool)
else:
    sc_pd['log2FC_v2_cpm_bounded'] = sc_pd['log2FC_v2_cpm']
    sc_pd['cohort_bias_risk_aerts_sn'] = False
    sc_pd['within_aerts_sn_log2fc'] = np.nan
    sc_pd['within_aerts_sn_max_other_class'] = np.nan


# --- Leakage flag + tie-break ---
n_eval_dict = dict(zip(n_eval_per_class['major_class'].to_list(), n_eval_per_class['n_eval_donors'].to_list()))
sc_pd['single_donor_leakage_risk'] = sc_pd['major_class'].map(lambda c: int(n_eval_dict.get(c, 0)) < LEAKAGE_FLOOR)
risk_cls = [c for c, n in n_eval_dict.items() if n < LEAKAGE_FLOOR]
log(f"  single_donor_leakage_risk classes: {sorted(risk_cls)}")

peak_idx_arr = sc_pd['peak_idx'].to_numpy()
sc_pd['tie_break_hash'] = np.array([zlib.crc32(int(pk).to_bytes(4, 'big')) for pk in peak_idx_arr], dtype=np.uint32)

# Back-compat alias
sc_pd['log2FC_v2'] = sc_pd['log2FC_v2_cpm']
sc_pd['mean_fragments_per_cell'] = sc_pd['mean_fpc']
sc_pd['n_donors_detect'] = sc_pd['n_det']

# --- Save ---
log(f"\nSaving {OUT_PATH}...")
pl.from_pandas(sc_pd).write_parquet(OUT_PATH, compression='zstd')
log(f"  saved {sc_pd.shape[0]:,} rows, {Path(OUT_PATH).stat().st_size/1e6:.1f} MB")

# --- Canonical promoter recovery (adult) ---
def promoter_row(cls, gene):
    sub = sc_pd[(sc_pd["major_class"] == cls) & (sc_pd["nearest_gene"] == gene) & (sc_pd["dist_to_tss_signed"].abs() <= 2000)]
    if len(sub) == 0: return None
    return sub.loc[sub["strength_wn_v2"].idxmax()]


def show(cls, genes):
    log(f"\n--- {cls} canonical promoters (strict adult) ---")
    for g in genes:
        r = promoter_row(cls, g)
        if r is None:
            log(f"  {g:<10} [no TSS-prox peak]")
            continue
        log(f"  {g:<10} det={r['patient_detection_rate']*100:>5.1f}%  l2FC_cpm={r['log2FC_v2_cpm']:+.2f}  l2FC_bounded={r['log2FC_v2_cpm_bounded']:+.2f}  cpm={r['cpm_wn_v2']:.3f}  fpc={r['strength_wn_v2']:.4f}")


show("Microglia",       ["TMEM119", "CX3CR1", "P2RY12", "TREM2", "C1QA", "C1QB", "C1QC", "CSF1R", "HEXB", "TYROBP", "ITGAM"])
show("Oligodendrocyte", ["CLDN11", "MBP", "MOG", "MAG", "CNP", "MAL", "PLP1", "MOBP"])
show("Dopaminergic",    ["TH", "SLC6A3", "SLC18A2", "LMX1A", "LMX1B", "NR4A2"])
show("Endothelial",     ["CDH5", "KDR", "VWF", "PECAM1", "CLDN5"])

# --- Landscape summary ---
log(f"\n--- Landscape counts per class (strict adult) ---")
for lmin, dmin in [(1, 0.40), (1, 0.60), (2, 0.80)]:
    log(f"\n  log2FC>={lmin}, det>={dmin:.2f}, distal:")
    lc = sc_pd[(sc_pd["log2FC_v2_cpm_bounded"] >= lmin) &
               (sc_pd["patient_detection_rate"] >= dmin) &
               (sc_pd["peak_type"] == "distal")].groupby("major_class").size().sort_values(ascending=False)
    for cls, n in lc.items():
        flag = "⚠" if n_eval_dict.get(cls, 0) < LEAKAGE_FLOOR else " "
        log(f"    {flag} {cls:<18} {n:>8,}")

log(f"\nDONE in {time.time()-t0:.0f}s")
