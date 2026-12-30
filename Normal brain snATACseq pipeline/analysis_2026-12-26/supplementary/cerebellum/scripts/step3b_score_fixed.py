#!/usr/bin/env python3
"""
Step 3b — FIX scale mismatch in step3_score.py.

Bug in step3_score.py:
  gran_peak['mean_fpc'] = sum(fpc_sum_raw across donors) / n_donors
  → this is mean total frags per donor, not mean fragments-per-cell.

Fix (per v1.3 recipe, rescore_v13_adult_strict_2026-12-27.py lines 140-142):
  per-donor fpc = fpc_sum_raw / n_cells_total   # fragments PER CELL
  mean_fpc = sum(per-donor fpc) / n_eval_donors
  per-donor cpm = fpc_sum_raw / donor_total_frags * 1e6  (CPM is pool-level, same as per-cell-CPM)
  mean_cpm = sum(per-donor cpm) / n_eval_donors

Caches main scored_adult locally so we don't re-stream 1.8 GB.
Also verifies quantile parity with main scored_adult BEFORE producing outputs.
"""
import sys, time, os
import numpy as np
import pandas as pd
from pathlib import Path
import fsspec, pyarrow.parquet as pq

HERE = Path('/private/tmp/claude-501/s/105924368043/scratchpad/cerebellum_subclass')
PB_PATH = HERE / 'nb_donor_pseudobulk_cerebellar_subclass_v13_2026-12-29.parquet'
SCORED_URL = "s3://mcginnislab-nb-atlas/parquets/nb_scored_adult_v13_2026-12-26.parquet"
SCORED_LOCAL = HERE / 'nb_scored_adult_v13_2026-12-26.parquet'

CPM_PSEUDOCOUNT = 0.1
POWERED = ['Astrocyte','Dopaminergic','Endothelial','Excitatory','Inhibitory',
           'Microglia','Oligodendrocyte','OPC']

t0 = time.time()
def log(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)

# ---------- 0. cache main scored_adult locally ----------
if not SCORED_LOCAL.exists():
    log(f"caching main scored_adult parquet ({SCORED_URL}) to {SCORED_LOCAL}…")
    import urllib.request
    url_http = "https://mcginnislab-nb-atlas.s3.amazonaws.com/parquets/nb_scored_adult_v13_2026-12-26.parquet"
    urllib.request.urlretrieve(url_http, SCORED_LOCAL)
    log(f"  cached: {SCORED_LOCAL.stat().st_size/1024/1024:.1f} MB")
else:
    log(f"using cached main scored_adult at {SCORED_LOCAL} ({SCORED_LOCAL.stat().st_size/1024/1024:.1f} MB)")

# ---------- 1. load cerebellar pseudobulk ----------
log("loading cerebellar pseudobulk…")
pb = pd.read_parquet(PB_PATH)
log(f"  rows={len(pb):,}")

# Per-donor-per-class total frags (across all peaks for that donor/class)
class_donor_total = pb.groupby(['donor_id','major_class'])['fpc_sum'].sum().reset_index().rename(columns={'fpc_sum':'donor_class_total_frags'})
pb = pb.merge(class_donor_total, on=['donor_id','major_class'], how='left')

# FIX: per-donor fpc-per-cell at peak = fpc_sum / n_cells_total
pb['fpc_per_cell'] = pb['fpc_sum'] / pb['n_cells_total']
# Per-donor CPM = fpc_sum / donor_class_total_frags * 1e6 (pool-level, equals per-cell CPM)
pb['cpm'] = pb['fpc_sum'] / pb['donor_class_total_frags'] * 1e6

# ---------- 2. aggregate per-peak per-class ----------
log("aggregating per-peak per-class means with FIXED normalization…")
MLI_DONORS = {'GSM9558423_H187CBm_feature_bc_matrix','GSM9558425_H390CBm_feature_bc_matrix','GSM9558427_H628CBm_feature_bc_matrix'}

def agg_class(sub_pb, n_donors):
    g = sub_pb.groupby('peak_idx').agg(
        sum_fpc=('fpc_per_cell','sum'),
        sum_cpm=('cpm','sum'),
        n_donors_detect=('fpc_sum', lambda s: (s>0).sum()),
    ).reset_index()
    g['mean_fpc'] = g['sum_fpc'] / n_donors
    g['mean_cpm'] = g['sum_cpm'] / n_donors
    g['patient_detection_rate'] = g['n_donors_detect'] / n_donors
    return g

# Granule: all 10 donors (both cohorts)
gran_pb = pb[pb['major_class']=='Granule']
n_gran_donors = gran_pb['donor_id'].nunique()
gran_peak = agg_class(gran_pb, n_gran_donors)
gran_peak['n_eval_donors'] = n_gran_donors

# MLI_strict: GSE322785 only (3 donors)
mli_pb = pb[(pb['major_class']=='MLI_strict') & (pb['donor_id'].isin(MLI_DONORS))]
n_mli_donors = mli_pb['donor_id'].nunique()
mli_peak = agg_class(mli_pb, n_mli_donors)
mli_peak['n_eval_donors'] = n_mli_donors

log(f"  Granule     n_eval_donors={n_gran_donors}  non-zero peaks={len(gran_peak):,}")
log(f"  MLI_strict  n_eval_donors={n_mli_donors}   non-zero peaks={len(mli_peak):,}")

# ---------- 3. load cached main scored_adult (peak metadata + comparator) ----------
log("reading cached main scored_adult (POWERED classes only)…")
COLS_MAIN = ['peak_idx','major_class','mean_cpm','mean_fpc','width','width_mult',
             'strength_wn_v2','cpm_wn_v2','chrom','start','end','nearest_gene','dist_to_tss_signed','peak_type']
pqf = pq.ParquetFile(SCORED_LOCAL)
main = pqf.read(columns=COLS_MAIN).to_pandas()
log(f"  rows={len(main):,}")

peak_meta = main.drop_duplicates('peak_idx')[['peak_idx','width','chrom','start','end','nearest_gene','dist_to_tss_signed','peak_type']].copy()
peak_meta['width_mult'] = np.where(peak_meta['width']<=500, 1.0, 500.0/peak_meta['width'])

# ---------- 4. quantile parity check BEFORE scoring ----------
log("QUANTILE PARITY CHECK (step3b vs main scored_adult)")
print(f"\n{'metric':<22s} {'class':<18s} {'median':>8s} {'p90':>8s} {'p99':>8s} {'max':>10s}", flush=True)
for col in ['mean_fpc','mean_cpm']:
    for cls in ['Excitatory','Inhibitory','Astrocyte','Microglia']:
        sub = main[main['major_class']==cls][col]
        print(f"  main   {col:<16s} {cls:<18s} {sub.median():>8.4f} {sub.quantile(.9):>8.4f} {sub.quantile(.99):>8.4f} {sub.max():>10.4f}", flush=True)
    # Compare to my cerebellar
    for cls_name, df in [('Granule', gran_peak), ('MLI_strict', mli_peak)]:
        v = df[col]
        print(f"  step3b {col:<16s} {cls_name:<18s} {v.median():>8.4f} {v.quantile(.9):>8.4f} {v.quantile(.99):>8.4f} {v.max():>10.4f}", flush=True)
    print(flush=True)

# ---------- 5. score with corrected normalization ----------
# Use main parquet's precomputed cpm_wn_v2 for comparator pool
log("scoring…")
comp = main[main['major_class'].isin(POWERED)][['peak_idx','major_class','cpm_wn_v2']].copy()
comp_piv = comp.pivot_table(index='peak_idx', columns='major_class', values='cpm_wn_v2', fill_value=0.0)

def score_class(df, cls_name, n_donors, other_target_series, other_target_name):
    t = df.merge(peak_meta, on='peak_idx', how='left')
    t['cpm_wn_v2']      = t['mean_cpm'] * t['width_mult']
    t['strength_wn_v2'] = t['mean_fpc'] * t['width_mult']
    comp_cols = [c for c in POWERED if c in comp_piv.columns]
    sub = comp_piv[comp_cols].reindex(t['peak_idx']).fillna(0.0).copy()
    sub[other_target_name] = other_target_series.reindex(t['peak_idx']).fillna(0.0).values
    t['max_other_cpm_wn'] = sub.max(axis=1).values
    t['max_other_class']  = sub.idxmax(axis=1).values
    t['log2FC_v2_cpm']    = np.log2((t['cpm_wn_v2']+CPM_PSEUDOCOUNT) / (t['max_other_cpm_wn']+CPM_PSEUDOCOUNT))
    t['log2FC_v2']        = t['log2FC_v2_cpm']
    t['pct_strength']     = t['strength_wn_v2'].rank(pct=True) * 100
    t['pct_log2fc']       = t['log2FC_v2'].rank(pct=True) * 100
    t['aav_score_v2']     = (t['pct_strength'] + t['pct_log2fc']) / 2
    t['major_class']      = cls_name
    t['single_donor_leakage_risk'] = n_donors < 5
    return t

# Pre-compute cpm_wn target series for mutual contrast
gran_cpm_wn = (gran_peak.merge(peak_meta[['peak_idx','width_mult']], on='peak_idx', how='left')
               .assign(cpm_wn_v2=lambda d: d['mean_cpm']*d['width_mult'])
               .set_index('peak_idx')['cpm_wn_v2'])
mli_cpm_wn = (mli_peak.merge(peak_meta[['peak_idx','width_mult']], on='peak_idx', how='left')
              .assign(cpm_wn_v2=lambda d: d['mean_cpm']*d['width_mult'])
              .set_index('peak_idx')['cpm_wn_v2'])

gran_scored = score_class(gran_peak, 'Granule',   n_gran_donors, mli_cpm_wn,  'MLI_strict_cereb')
mli_scored  = score_class(mli_peak,  'MLI_strict', n_mli_donors, gran_cpm_wn, 'Granule_cereb')

# ---------- 6. save ----------
out_cols = ['peak_idx','major_class','mean_cpm','mean_fpc','cpm_wn_v2','strength_wn_v2',
            'log2FC_v2_cpm','log2FC_v2','max_other_cpm_wn','max_other_class',
            'patient_detection_rate','n_eval_donors','n_donors_detect',
            'width','width_mult','chrom','start','end','nearest_gene','dist_to_tss_signed',
            'peak_type','pct_strength','pct_log2fc','aav_score_v2','single_donor_leakage_risk']
scored = pd.concat([gran_scored[out_cols], mli_scored[out_cols]], ignore_index=True)
out_pq = HERE / 'nb_scored_cerebellar_subclass_v13_2026-12-29_fixed.parquet'
scored.to_parquet(out_pq, compression='snappy', index=False)
log(f"wrote {out_pq}  rows={len(scored):,}  size={out_pq.stat().st_size/1024/1024:.1f} MB")

# ---------- 7. report ----------
for cls_name, df in [('Granule', gran_scored), ('MLI_strict', mli_scored)]:
    print(f"\n========= {cls_name} =========")
    print(f"  mean_fpc:        median={df['mean_fpc'].median():.4f}  p90={df['mean_fpc'].quantile(.9):.4f}  p99={df['mean_fpc'].quantile(.99):.4f}  max={df['mean_fpc'].max():.4f}")
    print(f"  strength_wn_v2:  median={df['strength_wn_v2'].median():.4f}  p90={df['strength_wn_v2'].quantile(.9):.4f}  p99={df['strength_wn_v2'].quantile(.99):.4f}  max={df['strength_wn_v2'].max():.4f}")
    print(f"  cpm_wn_v2:       median={df['cpm_wn_v2'].median():.4f}  p90={df['cpm_wn_v2'].quantile(.9):.4f}  p99={df['cpm_wn_v2'].quantile(.99):.4f}  max={df['cpm_wn_v2'].max():.4f}")
    distal = df[df['dist_to_tss_signed'].abs() > 2000]
    passing = distal[(distal['patient_detection_rate'] >= 0.4) & (distal['log2FC_v2'] >= 1.0)]
    print(f"  distal peaks: {len(distal):,}   passing det≥0.4 & log2FC≥1: {len(passing):,}")

    print(f"\n  TOP 10 by aav_score_v2 (distal passing):")
    top10 = passing.sort_values('aav_score_v2', ascending=False).head(10)
    for _,r in top10.iterrows():
        print(f"    chr{r['chrom'].replace('chr','')}:{r['start']/1e6:.2f} Mb  {r['nearest_gene']:>12s}  log2FC={r['log2FC_v2']:+.2f}  str={r['strength_wn_v2']:.4f}  det={r['patient_detection_rate']*100:.0f}%  aav={r['aav_score_v2']:.1f}  vs {r['max_other_class']}")

    print(f"\n  CANONICAL MARKER CHECK:")
    if cls_name == 'Granule':
        markers = ['GABRA6','CBLN1','CBLN3','FAT2','NEUROD1']
    else:
        markers = ['KIT','SORCS3','GJD2','GAD1','GAD2','SLC32A1']
    for m in markers:
        sub = df[df['nearest_gene']==m]
        if len(sub)==0:
            print(f"    {m:>10s}: no peak")
            continue
        best = sub.sort_values('log2FC_v2', ascending=False).iloc[0]
        print(f"    {m:>10s}: log2FC={best['log2FC_v2']:+.2f}  str={best['strength_wn_v2']:.4f}  cpm_wn={best['cpm_wn_v2']:.4f}  det={best['patient_detection_rate']*100:.0f}%  vs {best['max_other_class']}  tss={int(best['dist_to_tss_signed'])}bp")

log("done")
