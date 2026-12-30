#!/usr/bin/env python3
"""
Post-reclassification verification: CPM(10k) marker-enrichment table across the
new buckets (Purkinje_strict, MLI_strict, Granule_contaminant, Granule), split by
cohort — and within GSE331288, split by G12/G13/G14/G18 (the "high-Purkinje" four)
vs. G10/G11/G15 (the "low-Purkinje" three).

Uses the cpm_* columns ALREADY computed in *.cerebellum_final_v2.parquet by step1f.
This is a fast per-cell-mean operation; no X reload needed.
"""
import pandas as pd
import numpy as np
from pathlib import Path

HERE = Path('/private/tmp/claude-501/s/105924368043/scratchpad/cerebellum_subclass')

COHORTS = ['geo-GSE322785_v13_labeled.h5ad', 'geo-GSE331288_v13_labeled.h5ad']
BUCKETS = ['Granule', 'Granule_contaminant', 'MLI_strict', 'Purkinje_strict', 'ambiguous_inhib', 'Bergmann glia']
SIG_COLS = ['cpm_purkinje','cpm_mli','cpm_granule','cpm_bergmann']

HIGH_PURK_DONORS = ['G12','G13','G14','G18']   # suspicious high-Purkinje donors
LOW_PURK_DONORS  = ['G10','G11','G15']

def enrichment_table(df, label, split_label):
    print(f'\n--- {label} ---', flush=True)
    gran_m = df['cerebellum_final_v2'] == 'Granule'
    if gran_m.sum() == 0:
        print('  no Granule cells'); return
    gran_mean = {s: df.loc[gran_m, s].mean() for s in SIG_COLS}
    print(f"{'bucket':<22s} {'n':>6s}  {'med_depth':>9s}  {'Purk×':>6s} {'MLI×':>6s} {'Gran×':>6s} {'Berg×':>6s}", flush=True)
    for b in BUCKETS:
        m = df['cerebellum_final_v2'] == b
        if m.sum() == 0:
            continue
        depth_med = int(df.loc[m, 'n_frag_total'].median())
        ratios = {s: df.loc[m, s].mean() / (gran_mean[s]+1e-9) for s in SIG_COLS}
        print(f"{b:<22s} {m.sum():>6,}  {depth_med:>9,}  {ratios['cpm_purkinje']:>6.2f} {ratios['cpm_mli']:>6.2f} {ratios['cpm_granule']:>6.2f} {ratios['cpm_bergmann']:>6.2f}", flush=True)

def main():
    frames = {}
    for h in COHORTS:
        pq = HERE / f'{h.replace(".h5ad","")}.cerebellum_final_v2.parquet'
        frames[h.split('_v13')[0]] = pd.read_parquet(pq)

    # GSE322785 as a whole
    enrichment_table(frames['geo-GSE322785'], 'GSE322785 (deep cohort, median ~300k frags/cell)', 'full')

    # GSE331288 split high vs low
    f331 = frames['geo-GSE331288']
    enrichment_table(f331, 'GSE331288 (shallow cohort, median ~10k frags/cell) ALL donors', 'full')
    f331_hi = f331[f331['donor_id'].astype(str).str.replace(r'_.*','',regex=True).isin(HIGH_PURK_DONORS)]
    f331_lo = f331[f331['donor_id'].astype(str).str.replace(r'_.*','',regex=True).isin(LOW_PURK_DONORS)]
    enrichment_table(f331_hi, 'GSE331288 subset: G12/G13/G14/G18 (high Purkinje_strict rate)', 'high')
    enrichment_table(f331_lo, 'GSE331288 subset: G10/G11/G15 (low Purkinje_strict rate)',       'low')

    # Explain deep-vs-shallow Purkinje numbers
    print('\n\n=== DEEP vs SHALLOW Purkinje interpretation ===', flush=True)
    # Per-cell Purkinje raw-cut distribution WITHIN Purkinje_strict
    for key, df in [('GSE322785', frames['geo-GSE322785']),
                    ('GSE331288 (G12/13/14/18)', f331_hi),
                    ('GSE331288 (G10/11/15)', f331_lo)]:
        ps = df[df['cerebellum_final_v2']=='Purkinje_strict']
        if len(ps) == 0:
            print(f'  {key}: 0 Purkinje_strict cells')
            continue
        # per-cell depth + Purkinje CPM
        depth_med = int(ps['n_frag_total'].median())
        purk_cpm_med = ps['cpm_purkinje'].median()
        purk_cpm_p90 = ps['cpm_purkinje'].quantile(0.9)
        gran_cpm_med = ps['cpm_granule'].median()
        print(f'  {key:<30s} n={len(ps):>4,}  depth_med={depth_med:>9,}  Purk_CPM_med={purk_cpm_med:>7.3f} p90={purk_cpm_p90:>7.3f}  Gran_CPM_med={gran_cpm_med:>7.3f}  P/G={purk_cpm_med/(gran_cpm_med+1e-9):>5.1f}×', flush=True)

    # Fraction of Purkinje_strict cells that have only exactly 3 raw purkinje cuts (sparse-count noise risk)
    print('\n--- Purkinje_strict raw-cut distribution (sparse-count noise check) ---', flush=True)
    print('If many cells have exactly 3 purkinje-signature peaks hit with 1 cut each, the ≥3 cuts gate is just noise at low depth.', flush=True)
    # We saved purk_raw separately in cerebellum_final.parquet (step1d), not v2. Load it:
    for h in COHORTS:
        fp = HERE / f'{h.replace(".h5ad","")}.cerebellum_final.parquet'
        d_old = pd.read_parquet(fp)
        v2 = HERE / f'{h.replace(".h5ad","")}.cerebellum_final_v2.parquet'
        d_new = pd.read_parquet(v2)
        merged = pd.concat([d_new[['cerebellum_final_v2','donor_id']].reset_index(drop=True),
                            d_old[['purk_raw','mli_raw']].reset_index(drop=True)], axis=1)
        print(f'\n{h.split("_v13")[0]}:')
        ps = merged[merged['cerebellum_final_v2']=='Purkinje_strict']
        if len(ps):
            print(f'  purk_raw distribution (SKOR2+CA8+CALB1+ITPR1 only panel from step1d was PCP4+ALDOC+SKOR2+CA8+CALB1, so these ≠ strict panel):')
            print(f'  n_cells={len(ps):,}  med={ps["purk_raw"].median():.0f}  p25={ps["purk_raw"].quantile(.25):.0f}  p75={ps["purk_raw"].quantile(.75):.0f}')
            print(f'  cells with purk_raw ≤ 3: {(ps["purk_raw"]<=3).sum()} / {len(ps)}')
            print(f'  cells with purk_raw ≤ 5: {(ps["purk_raw"]<=5).sum()} / {len(ps)}')

if __name__ == '__main__':
    main()
