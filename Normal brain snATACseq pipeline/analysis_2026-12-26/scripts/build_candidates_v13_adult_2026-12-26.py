"""v1.3 adult candidates builder (2026-12-26).

Adaptations vs build_candidates_v2_2026-12-25.py:
  - Input: nb_scored_adult_v13.parquet (v1.3, Option B denom, bounded DA, annotated)
  - Gate uses log2FC_v2_cpm_bounded (= log2FC_v2_cpm for non-DA, bounded for DA)
  - Specificity rank recomputed on log2FC_v2_cpm_bounded
  - aav_score recomputed as mean(strength_pct, spec_pct_bounded)
  - Carries new annotation cols: single_donor_leakage_risk, cohort_bias_risk_aerts_sn,
    within_aerts_sn_log2fc, within_aerts_sn_max_other_class
  - Output schema matches 12-25 so build_html_simple sees the same columns.
"""
import polars as pl
import pandas as pd
import numpy as np
from pathlib import Path
import gzip, time

DESKTOP = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
V3 = DESKTOP / "scoring_v3_rescore_2026-12-26"
SCORED = V3 / "parquets" / "nb_scored_adult_v13_2026-12-26.parquet"
PEAK_META = V3 / "metadata" / "peak_metadata_v13_2026-12-26.parquet"
LOCUS = V3 / "metadata" / "peak_locus_gene_lookup.parquet"
BL_DIR = DESKTOP / "metadata" / "blacklist"
REF_CAND = DESKTOP / "for_friend_postmortem_vs_surgical_2026-12-15/nb_candidates_top_per_class.2026-12-13.parquet"
OUT_DIR = V3 / "candidates"
OUT_DIR.mkdir(parents=True, exist_ok=True)

MAX_PER_GENE = 10
TOP_N = 1000
EPS = 1e-6

t0 = time.time()
def p(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)

p("Loading peak_metadata + reference schema...")
pm = pl.read_parquet(PEAK_META).to_pandas()
p(f"  peak_metadata: {len(pm):,}")
ref_cols = pl.read_parquet(REF_CAND).limit(1).columns
p(f"  reference schema: {len(ref_cols)} cols")

p("Loading blacklist...")
def load_blacklist():
    rows = []
    with gzip.open(BL_DIR / "ENCFF356LFX_hg38_blacklist_v2.bed.gz", 'rt') as f:
        for line in f:
            parts = line.strip().split('\t')
            rows.append((parts[0], int(parts[1]), int(parts[2])))
    with open(BL_DIR / "supplemental_hg38_atac_blacklist_2026-12-24.bed") as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            rows.append((parts[0], int(parts[1]), int(parts[2])))
    return pd.DataFrame(rows, columns=['chrom','bl_start','bl_end'])

def blacklist_mask(peaks, bl):
    peaks = peaks.copy()
    peaks['mid'] = (peaks['start'] + peaks['end']) // 2
    keep = np.ones(len(peaks), dtype=bool)
    for chrom, group in bl.groupby('chrom'):
        rows = peaks['chrom'] == chrom
        if not rows.any(): continue
        mids = peaks.loc[rows, 'mid'].values
        hit = np.zeros(len(mids), dtype=bool)
        for _, r in group.iterrows():
            hit |= (mids >= r['bl_start']) & (mids < r['bl_end'])
        keep[rows] = ~hit
    return keep

bl = load_blacklist()
p(f"  blacklist: {len(bl):,} regions")

p("Loading scored adult v1.3...")
a = pl.read_parquet(SCORED).to_pandas()
p(f"  scored rows: {len(a):,}")

# Make sure expected cols are present
for c in ['strength_wn_v2','log2FC_v2_cpm','log2FC_v2_cpm_bounded','log2FC_v2_raw',
          'single_donor_leakage_risk','cohort_bias_risk_aerts_sn','within_aerts_sn_log2fc',
          'within_aerts_sn_max_other_class','tie_break_hash','patient_detection_rate',
          'n_eval_donors','mean_fpc','cpm_wn_v2','width','peak_type','nearest_gene',
          'tot_frag','n_det','sum_fpc']:
    assert c in a.columns, f"missing {c}"
p("  schema OK")

# Recompute strength_pct + spec_pct within class (percentile over nonzero strength)
p("Recomputing per-class percentile ranks...")
def pct_rank(df, col, out):
    # Zero-aware: rank only over rows with col > 0; zeros get 0
    df[out] = 0.0
    def _f(g):
        s = g[col].to_numpy()
        pos = s > 0
        ranks = np.zeros(len(s), dtype=np.float64)
        if pos.any():
            sub = s[pos]
            r = pd.Series(sub).rank(method='average', pct=True).to_numpy()
            ranks[pos] = r
        return pd.Series(ranks, index=g.index)
    df[out] = df.groupby('major_class', group_keys=False).apply(_f)
    return df

a = pct_rank(a, 'strength_wn_v2', 'strength_pct_v2')
# Specificity based on BOUNDED log2FC (uses bounded for DA, global for non-DA)
# Treat NaN bounded as 0 for ranking (peaks DA has no Aerts-SN data for)
a['_lfc_for_rank'] = a['log2FC_v2_cpm_bounded'].fillna(-np.inf)
# For spec_pct, clip to >=0 (negative log2FC → bottom of distribution)
a['_lfc_pos'] = np.where(a['_lfc_for_rank'] > 0, a['_lfc_for_rank'], 0.0)
a = pct_rank(a, '_lfc_pos', 'spec_pct_v2')
a['aav_score_v2'] = (a['strength_pct_v2'] + a['spec_pct_v2']) / 2.0
p("  strength_pct_v2, spec_pct_v2, aav_score_v2 computed from bounded log2FC")

# Gate: distal + bounded log2FC > 0 + det >= 0.40
p("Applying gate (distal + log2FC_bounded > 0 + det >= 0.40)...")
g = a[(a['peak_type']=='distal')
      & (a['log2FC_v2_cpm_bounded'] > 0)
      & (a['patient_detection_rate'] >= 0.40)].copy()
p(f"  post-gate rows: {len(g):,}")

# Blacklist filter
g = g.merge(pm[['peak_idx','chrom','start','end']], on='peak_idx', how='left', suffixes=('','_pm'))
# Make sure chrom/start/end are populated (scored has them already but prefer pm as source of truth)
if 'chrom' not in g.columns:
    g['chrom'] = g['chrom_pm']; g['start'] = g['start_pm']; g['end'] = g['end_pm']
keep = blacklist_mask(g, bl)
p(f"  blacklist blocked: {int((~keep).sum()):,}  kept: {int(keep.sum()):,}")
g = g.loc[keep].copy()

# Attach nearest_gene (from scored or pm)
if 'nearest_gene' not in g.columns:
    g = g.merge(pm[['peak_idx','nearest_gene']], on='peak_idx', how='left')

# Sort by aav_score_v2 desc, with tie_break_hash for determinism (JP's #35 fix)
g = g.sort_values(['major_class','aav_score_v2','tie_break_hash'], ascending=[True,False,True])

# Gene dedup <=10 per (class, gene)
g['_rank_in_gene'] = g.groupby(['major_class','nearest_gene']).cumcount()
annot = g[g['nearest_gene'].notna() & (g['nearest_gene']!='')]
noannot = g[g['nearest_gene'].isna() | (g['nearest_gene']=='')]
annot = annot[annot['_rank_in_gene'] < MAX_PER_GENE]
g = pd.concat([annot, noannot], ignore_index=True)
g = g.sort_values(['major_class','aav_score_v2','tie_break_hash'], ascending=[True,False,True])
p(f"  after gene dedup (<=10 per gene): {len(g):,}")

# Top-1000 per class
top = g.groupby('major_class', as_index=False).head(TOP_N).copy()
p(f"  top-{TOP_N} per class: {len(top):,}")

top = top.drop(columns=['_rank_in_gene'], errors='ignore')

# Populate ref_cols schema (same as v1.2 for HTML compatibility)
top['strength_wn'] = top['strength_wn_v2']
top['log2FC_vs_next_class'] = top['log2FC_v2_cpm_bounded']  # HEADLINE = bounded
top['aav_score'] = top['aav_score_v2']
top['mean_frac'] = top.get('fraction_open', top['patient_detection_rate'])
top['median_frac'] = top['mean_frac']
top['max_frac'] = top['mean_frac']
top['min_frac'] = top['mean_frac']
top['total_cells_access'] = top.get('tot_access', 0)
top['total_cells'] = (top['tot_frag'] / top['mean_fpc'].replace(0, np.nan)).fillna(0).astype(int)
top['total_frags'] = top['tot_frag']
top['n_donors_detected'] = top.get('n_donors_detect', top['n_det'])
top['n_donors'] = top['n_donors_detected']
top['n_studies'] = np.nan
top['n_donors_in_class'] = np.nan
top['off_target_max'] = (top['strength_wn_v2'] / np.power(2, top['log2FC_v2_cpm_bounded'])).fillna(0)
top['specificity_delta'] = top['strength_wn_v2'] - top['off_target_max']
top['specificity_ratio'] = top['strength_wn_v2'] / (top['off_target_max'] + EPS)
top['strength_frags_per_cell_wn'] = top['strength_wn_v2']
top['strength_norm'] = top['strength_pct_v2']
top['sigmoid_log2FC'] = top['spec_pct_v2']
top['F1_primary'] = top['aav_score_v2']
top['log2FC_vs_primary'] = top['log2FC_v2_cpm_bounded']
top['passed_distal'] = True
top['passed_detection'] = True
top['is_candidate'] = True
top['passed_detection_040'] = True
top['is_candidate_v2'] = True
top['spec_pct'] = top['spec_pct_v2']
top['strength_pct'] = top['strength_pct_v2']
top['primary_score'] = top['aav_score_v2']
top['rank'] = top.groupby('major_class')['aav_score_v2'].rank(method='first', ascending=False).astype(int)

# NEW v1.3 columns — pass through
# single_donor_leakage_risk, cohort_bias_risk_aerts_sn, within_aerts_sn_log2fc, within_aerts_sn_max_other_class
# Already present in top; good.

if 'dist_to_gene_body_signed' not in top.columns:
    top['dist_to_gene_body_signed'] = top.get('dist_to_tss_signed', 0)
if 'is_intragenic' not in top.columns:
    top['is_intragenic'] = False

# Pad missing ref cols
for c in ref_cols:
    if c not in top.columns:
        top[c] = np.nan

# Final column order: ref_cols + v1.3 additions
extra_v13 = ["single_donor_leakage_risk","cohort_bias_risk_aerts_sn",
             "within_aerts_sn_log2fc","within_aerts_sn_max_other_class",
             "log2FC_v2_cpm","log2FC_v2_cpm_bounded","log2FC_v2_raw","tie_break_hash"]
final_cols = list(ref_cols) + [c for c in extra_v13 if c in top.columns and c not in ref_cols]
top = top[final_cols]

out_path = OUT_DIR / "nb_candidates_adult.2026-12-26.parquet"
pl.DataFrame(top).write_parquet(out_path, compression="zstd")
p(f"  wrote {out_path.name} ({len(top):,} rows, {out_path.stat().st_size/1e6:.1f} MB)")

# Summary
p(f"\nPer-class summary (bounded scoring):")
for cls, s in top.groupby('major_class'):
    bias_pct = s['cohort_bias_risk_aerts_sn'].astype(float).mean() if cls=='Dopaminergic' else 0
    leak = bool(s['single_donor_leakage_risk'].iloc[0]) if len(s) else False
    marker = " ⚠" if leak else ""
    extra = f"  DA_bias_pct={bias_pct*100:.0f}%" if cls=='Dopaminergic' else ""
    p(f"    {cls:<18}{marker} n={len(s):>4}  det_med={s['patient_detection_rate'].median():.2f}  l2FC_med={s['log2FC_vs_next_class'].median():.2f}  aav_med={s['aav_score'].median():.3f}{extra}")

p(f"\nDONE in {time.time()-t0:.1f}s")
