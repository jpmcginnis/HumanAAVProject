#!/usr/bin/env python3
"""
Step 1f — depth diagnostic + corrected re-classifier.

Two things:
1. Print median total-fragments and median-fragments-in-peaks per bucket per cohort, to
   verify whether the 2.3–4.9× off-target inflation is explained by Purkinje bucket
   having higher per-cell depth (my per-bucket-median norm was unfair).
2. Re-classify with UNIVERSAL per-cell CPM normalization (every cell → per-10k total
   fragments), using ratio-based signature rule:
      Purkinje  = SKOR2+CA8+CALB1+ITPR1   (drop PCP4, ALDOC)
      MLI       = KIT+SORCS3+NXPH1+PRKCD
      Granule   = GABRA6+CBLN1+CBLN3+NEUROD1
      Bergmann  = GDF10+SLC1A3+TNC
   For cells currently in Siletti "Cerebellar inhibitory" bucket:
      - call Granule_contaminant if Granule norm > 2× max(Purkinje, MLI)
      - call Purkinje if Purkinje norm > 2× max(MLI, Granule) AND Purkinje raw ≥ 3 cuts
      - call MLI if MLI norm > 2× max(Purkinje, Granule) AND MLI raw ≥ 3 cuts
      - else ambiguous
"""
import sys, time
import numpy as np
import pandas as pd
import anndata as ad
from pathlib import Path
from scipy import sparse

HERE = Path('/private/tmp/claude-501/s/105924368043/scratchpad/cerebellum_subclass')
MAX_DIST_TO_TSS = 5000
CPM_TARGET = 10000.0

SIG = {
    'Purkinje': ['SKOR2','CA8','CALB1','ITPR1'],
    'MLI':      ['KIT','SORCS3','NXPH1','PRKCD'],
    'Granule':  ['GABRA6','CBLN1','CBLN3','NEUROD1'],
    'Bergmann': ['GDF10','SLC1A3','TNC'],
}

COHORTS = ['geo-GSE322785_v13_labeled.h5ad', 'geo-GSE331288_v13_labeled.h5ad']

def gene_peak_lookup(A):
    ng = A.var['nearest_gene'].astype(str).values
    dist = np.abs(A.var['dist_to_tss_signed'].astype(float).values)
    prox = dist <= MAX_DIST_TO_TSS
    out = {}
    for g in set(sum(SIG.values(), [])):
        out[g] = np.where((ng == g) & prox)[0]
    return out

def process_cohort(cohort_h5, final_pq):
    print(f'\n========== {cohort_h5.name} ==========', flush=True)
    t0 = time.time()
    A = ad.read_h5ad(cohort_h5, backed='r')
    obs = pd.read_parquet(final_pq).reset_index(drop=True)
    assert len(obs) == A.n_obs

    gp = gene_peak_lookup(A)
    sig_peaks = {sig: np.concatenate([gp[g] for g in genes]) for sig, genes in SIG.items()}
    for sig, peaks in sig_peaks.items():
        print(f'  {sig:10s} total peaks: {len(peaks)}', flush=True)

    # --- 1. depth diagnostic per current bucket (from step1d result) ---
    print('\n--- DEPTH DIAGNOSTIC: median total-fragments per bucket ---', flush=True)
    buckets_of_interest = ['Granule', 'MLI', 'Purkinje']
    # Compute totals for all cells (batched)
    N = A.n_obs
    totals = np.zeros(N, dtype=np.float32)
    BATCH = 2000
    for s in range(0, N, BATCH):
        e = min(s+BATCH, N)
        sub = A[s:e].to_memory()
        X = sub.X
        if not sparse.issparse(X): X = sparse.csr_matrix(X)
        totals[s:e] = np.asarray(X.sum(axis=1)).ravel()
    for b in buckets_of_interest:
        m = (obs['cerebellum_final'] == b).values
        if m.sum() == 0: continue
        print(f'  {b:<10s} n={m.sum():>6,}  median_depth={np.median(totals[m]):>8,.0f}  mean={totals[m].mean():>8,.0f}  p10={np.percentile(totals[m],10):>6,.0f}  p90={np.percentile(totals[m],90):>6,.0f}', flush=True)
    print(f'  depth ratio (Purkinje/Granule): {np.median(totals[obs["cerebellum_final"]=="Purkinje"])/np.median(totals[obs["cerebellum_final"]=="Granule"]):.2f}×', flush=True)
    print(f'  depth ratio (MLI/Granule):      {np.median(totals[obs["cerebellum_final"]=="MLI"])/np.median(totals[obs["cerebellum_final"]=="Granule"]):.2f}×', flush=True)

    # --- 2. universal-CPM normalized signature scores across ALL cells ---
    print('\n--- computing CPM(10k)-normalized signature scores for all cells ---', flush=True)
    sigs = {k: np.zeros(N, dtype=np.float32) for k in SIG}
    raw  = {k: np.zeros(N, dtype=np.float32) for k in SIG}
    for s in range(0, N, BATCH):
        e = min(s+BATCH, N)
        sub = A[s:e].to_memory()
        X = sub.X
        if not sparse.issparse(X): X = sparse.csr_matrix(X)
        for sig, peaks in sig_peaks.items():
            r = np.asarray(X[:, peaks].sum(axis=1)).ravel()
            raw[sig][s:e] = r

    cpm = {k: raw[k] / (totals + 1e-9) * CPM_TARGET for k in SIG}

    # Print normalized means per CURRENT bucket (should now be fair across buckets)
    print('\n--- CPM(10k)-NORMALIZED mean signature score by current bucket ---', flush=True)
    print(f'{"bucket":<10s} {"n":>6s}  {"Purk":>8s} {"MLI":>8s} {"Gran":>8s} {"Berg":>8s}', flush=True)
    for b in buckets_of_interest + ['Bergmann glia']:
        m = (obs['cerebellum_final'] == b).values
        if m.sum() == 0: continue
        print(f'{b:<10s} {m.sum():>6,}  {cpm["Purkinje"][m].mean():>8.3f} {cpm["MLI"][m].mean():>8.3f} {cpm["Granule"][m].mean():>8.3f} {cpm["Bergmann"][m].mean():>8.3f}', flush=True)

    # --- 3. universal ratios (bucket vs cohort-wide Granule-bucket mean as denominator) ---
    gran_mask = obs['cerebellum_final'] == 'Granule'
    print('\n--- CPM ratios: bucket_mean / Granule_bucket_mean (should be ~1 for off-target markers if clean) ---', flush=True)
    for b in buckets_of_interest:
        m = (obs['cerebellum_final'] == b).values
        if m.sum() == 0: continue
        ratios = {sig: cpm[sig][m].mean() / (cpm[sig][gran_mask].mean()+1e-9) for sig in SIG}
        print(f'  {b:<10s}: Purk={ratios["Purkinje"]:>6.2f}× MLI={ratios["MLI"]:>6.2f}× Gran={ratios["Granule"]:>6.2f}× Berg={ratios["Bergmann"]:>6.2f}×', flush=True)

    # --- 4. CORRECTED re-classifier (ratio-based + absolute floor) ---
    print('\n--- CORRECTED classification on cells in Siletti inhibitory bucket (Purkinje_candidate ∪ MLI_candidate labels) ---', flush=True)
    # Siletti-assigned inhibitory bucket (from the cerebellum_siletti parquet, not cerebellum_final)
    sil_pq = HERE / final_pq.name.replace('.cerebellum_final.parquet', '.cerebellum_siletti.parquet')
    sil_obs = pd.read_parquet(sil_pq).reset_index(drop=True)
    sil_inhib = sil_obs['cerebellum_siletti'].isin(['Purkinje_candidate','MLI_candidate']).values

    # For cells in Siletti inhibitory bucket, apply ratio-based rule
    purk_s = cpm['Purkinje']
    mli_s  = cpm['MLI']
    gran_s = cpm['Granule']
    berg_s = cpm['Bergmann']
    purk_r = raw['Purkinje']
    mli_r  = raw['MLI']

    new_label = np.where(sil_inhib, 'ambiguous_inhib', '__keep__').astype(object)
    # Granule contaminant (sitting in inhibitory bucket but with granule signature dominant)
    granule_contam = sil_inhib & (gran_s > 2.0 * np.maximum(purk_s, mli_s))
    new_label[granule_contam] = 'Granule_contaminant'
    # Purkinje call: Purkinje signature > 2× both MLI and Granule, AND has at least 3 raw cuts
    purk_call = sil_inhib & (purk_s > 2.0 * np.maximum(mli_s, gran_s)) & (purk_r >= 3)
    new_label[purk_call] = 'Purkinje_strict'
    # MLI call
    mli_call = sil_inhib & (mli_s > 2.0 * np.maximum(purk_s, gran_s)) & (mli_r >= 3)
    new_label[mli_call] = 'MLI_strict'

    # For non-inhibitory cells, keep the previous cerebellum_final label
    out_label = obs['cerebellum_final'].astype(str).values.copy()
    out_label[sil_inhib] = new_label[sil_inhib]

    n_purk = (out_label == 'Purkinje_strict').sum()
    n_mli  = (out_label == 'MLI_strict').sum()
    n_contam = (out_label == 'Granule_contaminant').sum()
    n_amb  = (out_label == 'ambiguous_inhib').sum()
    print(f'  Siletti inhibitory n={sil_inhib.sum():,}:  → Purkinje_strict={n_purk:,}  MLI_strict={n_mli:,}  Granule_contaminant={n_contam:,}  ambiguous_inhib={n_amb:,}', flush=True)

    # Build final table
    out = obs.copy()
    out['cerebellum_final_v2'] = out_label
    out['cpm_purkinje'] = cpm['Purkinje']
    out['cpm_mli']      = cpm['MLI']
    out['cpm_granule']  = cpm['Granule']
    out['cpm_bergmann'] = cpm['Bergmann']
    out['n_frag_total'] = totals
    pq = HERE / final_pq.name.replace('.cerebellum_final.parquet', '.cerebellum_final_v2.parquet')
    out.to_parquet(pq)

    # Per-donor and crosstab reports
    print(f'\n--- cohort-wide cerebellum_final_v2 counts ---', flush=True)
    vc = pd.Series(out_label).value_counts()
    tot = vc.sum()
    for k,v in vc.items():
        print(f'  {str(k):<25s} {v:>8,}  {v/tot*100:>5.1f}%', flush=True)

    # Per-donor focus on key classes
    print(f'\n--- per-donor Purkinje_strict / MLI_strict / Granule (Siletti) / Granule_contaminant ---', flush=True)
    rows = []
    for d, g in out.groupby('donor_id'):
        cnt = pd.Series(g['cerebellum_final_v2']).value_counts().to_dict()
        rows.append({
            'donor': d, 'total': len(g),
            'Granule_sil':   cnt.get('Granule', 0),
            'Granule_contam':cnt.get('Granule_contaminant', 0),
            'MLI_strict':    cnt.get('MLI_strict', 0),
            'Purkinje_strict':cnt.get('Purkinje_strict', 0),
            'ambig_inhib':   cnt.get('ambiguous_inhib', 0),
            'Bergmann':      cnt.get('Bergmann glia', 0),
        })
    df = pd.DataFrame(rows).sort_values('total', ascending=False)
    df['Purk_pct'] = (df['Purkinje_strict']/df['total']*100).round(2)
    df['MLI_pct']  = (df['MLI_strict']/df['total']*100).round(2)
    df['Contam_pct']=(df['Granule_contam']/df['total']*100).round(2)
    print(df.to_string(index=False), flush=True)

    for thr in [25, 50]:
        print(f'  Purkinje_strict ≥ {thr}: {(df["Purkinje_strict"]>=thr).sum()}/{len(df)}', flush=True)
        print(f'  MLI_strict      ≥ {thr}: {(df["MLI_strict"]>=thr).sum()}/{len(df)}', flush=True)

    print(f'\nelapsed: {time.time()-t0:.0f}s', flush=True)
    return df

if __name__ == '__main__':
    all_dfs = []
    for h in COHORTS:
        final_pq = HERE / f'{h.replace(".h5ad","")}.cerebellum_final.parquet'
        df = process_cohort(HERE / h, final_pq)
        df['cohort'] = h.split('_v13')[0]
        all_dfs.append(df)
    pd.concat(all_dfs, ignore_index=True).to_csv(HERE/'per_donor_final_v2_counts.tsv', sep='\t', index=False)
    print('\nwrote per_donor_final_v2_counts.tsv', flush=True)
