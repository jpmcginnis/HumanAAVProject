#!/usr/bin/env python3
"""
Step 1d — Purkinje vs MLI binary split WITHIN the Siletti-called Cerebellar inhibitory
bucket, using gene-body signal at canonical cerebellar markers.

Rationale: Siletti CBV has no clean Purkinje supercluster (the 10 explicit Purkinje
cells sit in 'Miscellaneous', filtered out by our ≥500-cell threshold). But now that
Siletti cleanly separates Granule (~85% of cells) from Cerebellar inhibitory (~5-30%),
a marker rule *within* the inhibitory bucket is clean — no granule imbalance.

Approach: for every cell that got Siletti-called Purkinje_candidate or MLI_candidate
(i.e., originally in the Cerebellar inhibitory supercluster, cluster_ids 298-307),
sum per-peak signal in TSS±5kb peaks of Purkinje markers vs MLI markers, and
classify binary.
"""
import sys, os, time
import numpy as np
import pandas as pd
import anndata as ad
from pathlib import Path
from scipy import sparse

HERE = Path('/private/tmp/claude-501/s/105924368043/scratchpad/cerebellum_subclass')

MARKERS_PURK = ['CALB1','PCP4','SKOR2','ALDOC','CA8']
MARKERS_MLI  = ['SORCS3','NXPH1','PRKCD','GJD2']

# Inhibitory-bucket labels from the Siletti transfer (both are actually MLI-dominated;
# Purkinje_candidate was cluster 306 which turned out to be MLI, but we keep both as
# "inhibitory bucket" and re-split binary via markers)
INHIB_BUCKETS = {'Purkinje_candidate', 'MLI_candidate'}

MAX_DIST_TO_TSS = 5000

COHORTS = ['geo-GSE322785_v13_labeled.h5ad', 'geo-GSE331288_v13_labeled.h5ad']

def process_cohort(h5_path, siletti_pq):
    print(f'\n========== {h5_path.name} ==========', flush=True)
    t0 = time.time()
    A = ad.read_h5ad(h5_path, backed='r')
    obs = pd.read_parquet(siletti_pq)
    assert len(obs) == A.n_obs, f'row mismatch {len(obs)} vs {A.n_obs}'
    sil = obs['cerebellum_siletti'].astype(str).values

    # Peaks per marker set (TSS±5kb)
    ng = A.var['nearest_gene'].astype(str).values
    dist = np.abs(A.var['dist_to_tss_signed'].astype(float).values)
    prox = dist <= MAX_DIST_TO_TSS
    purk_peaks = np.where(np.isin(ng, MARKERS_PURK) & prox)[0]
    mli_peaks  = np.where(np.isin(ng, MARKERS_MLI)  & prox)[0]
    print(f'Purkinje markers {MARKERS_PURK}: {len(purk_peaks)} peaks (TSS±{MAX_DIST_TO_TSS//1000}kb)', flush=True)
    found_p = pd.Series(ng[purk_peaks]).value_counts().to_dict()
    print(f'  per gene: {found_p}', flush=True)
    print(f'MLI markers {MARKERS_MLI}: {len(mli_peaks)} peaks', flush=True)
    found_m = pd.Series(ng[mli_peaks]).value_counts().to_dict()
    print(f'  per gene: {found_m}', flush=True)

    # Identify cells in the inhibitory bucket
    inhib_mask = pd.Series(sil).isin(INHIB_BUCKETS).values
    inhib_cells = np.where(inhib_mask)[0]
    print(f'\ncells in Siletti inhibitory bucket (Purkinje_candidate ∪ MLI_candidate): {inhib_mask.sum():,}', flush=True)

    # Load those rows, compute per-cell marker signal
    print(f'loading X for {inhib_mask.sum()} inhibitory cells...', flush=True)
    sub = A[inhib_cells, :].to_memory()
    X = sub.X
    if not sparse.issparse(X): X = sparse.csr_matrix(X)

    # Normalize per cell by total signal (so depth differences don't bias)
    totals = np.asarray(X.sum(axis=1)).ravel()
    eps = 1e-9

    purk_raw = np.asarray(X[:, purk_peaks].sum(axis=1)).ravel()
    mli_raw  = np.asarray(X[:, mli_peaks].sum(axis=1)).ravel()

    # Depth-normalized (per 1000 total frags)
    purk_norm = purk_raw / (totals + eps) * 1000.0
    mli_norm  = mli_raw  / (totals + eps) * 1000.0

    print(f'\nSignal distribution within inhibitory bucket:', flush=True)
    print(f'  Purkinje score (per-peak mean, depth-norm):  median={np.median(purk_norm):.3f}  p90={np.percentile(purk_norm,90):.3f}', flush=True)
    print(f'  MLI score:                                     median={np.median(mli_norm):.3f}  p90={np.percentile(mli_norm,90):.3f}', flush=True)

    # Binary rule: Purkinje if its score exceeds MLI score AND exceeds an absolute threshold.
    # Absolute threshold: Purkinje marker peaks must contribute at least 2x their peak count worth of raw signal
    # i.e., require each cell to have ≥5 total raw purkinje-marker cuts
    # AND require purk_norm > mli_norm (clearly biased toward Purkinje)
    min_raw_cuts = 5
    purk_cells = (purk_raw >= min_raw_cuts) & (purk_norm > mli_norm)
    print(f'\nBinary split rule: purk_raw >= {min_raw_cuts} AND purk_norm > mli_norm', flush=True)
    print(f'  → Purkinje: {purk_cells.sum()}  / {inhib_mask.sum()} inhibitory cells', flush=True)
    print(f'  → MLI:      {(~purk_cells).sum()} / {inhib_mask.sum()}', flush=True)

    # Build final refined label: Purkinje / MLI / (Granule / Bergmann / etc. from Siletti)
    refined_final = sil.copy()
    refined_final[inhib_cells[purk_cells]] = 'Purkinje'
    refined_final[inhib_cells[~purk_cells]] = 'MLI'
    # Rename Granule_candidate to Granule for cleaner output
    refined_final = np.where(refined_final == 'Granule_candidate', 'Granule', refined_final)
    refined_final = np.where(refined_final == 'UBC_candidate', 'UBC', refined_final)

    # Save (use positional iloc; obs index may not be 0..N-1)
    out = obs.reset_index(drop=True).copy()
    out['cerebellum_final'] = refined_final
    pr = np.zeros(len(out), dtype=np.int32)
    mr = np.zeros(len(out), dtype=np.int32)
    pn = np.zeros(len(out), dtype=np.float32)
    mn = np.zeros(len(out), dtype=np.float32)
    pr[inhib_cells] = purk_raw
    mr[inhib_cells] = mli_raw
    pn[inhib_cells] = purk_norm
    mn[inhib_cells] = mli_norm
    out['purk_raw']  = pr
    out['mli_raw']   = mr
    out['purk_norm'] = pn
    out['mli_norm']  = mn

    pq_out = HERE / f'{h5_path.stem}.cerebellum_final.parquet'
    out.to_parquet(pq_out)
    print(f'\nwrote {pq_out}', flush=True)

    # Cohort-wide
    print(f'\n--- cohort-wide cerebellum_final counts ---', flush=True)
    vc = out['cerebellum_final'].value_counts()
    tot = vc.sum()
    for k,v in vc.items():
        print(f'  {str(k):<30s} {v:>8,}  {v/tot*100:>5.1f}%', flush=True)

    # Crosstab vs v1.3 major_class
    print(f'\n--- cerebellum_final × v1.3 major_class ---', flush=True)
    xt = pd.crosstab(out['cerebellum_final'], out['major_class'])
    print(xt.to_string(), flush=True)

    # Per-donor counts
    print(f'\n--- per-donor Purkinje / MLI / Granule counts ---', flush=True)
    rows = []
    for d, g in out.groupby('donor_id'):
        cnt = g['cerebellum_final'].value_counts().to_dict()
        rows.append({
            'donor': d,
            'total': len(g),
            'Granule':  cnt.get('Granule', 0),
            'MLI':      cnt.get('MLI', 0),
            'Purkinje': cnt.get('Purkinje', 0),
            'Bergmann': cnt.get('Bergmann glia', 0),
            'Oligo':    cnt.get('Oligodendrocyte', 0),
            'OPC':      cnt.get('Oligodendrocyte precursor', 0),
            'Microglia':cnt.get('Microglia', 0),
        })
    df = pd.DataFrame(rows).sort_values('total', ascending=False)
    df['Purkinje_pct'] = (df['Purkinje']/df['total']*100).round(2)
    df['MLI_pct']      = (df['MLI']/df['total']*100).round(2)
    df['Granule_pct']  = (df['Granule']/df['total']*100).round(1)
    print(df[['donor','total','Granule','Granule_pct','MLI','MLI_pct','Purkinje','Purkinje_pct','Bergmann','Oligo','OPC','Microglia']].to_string(index=False), flush=True)

    # Floors
    for thr in [5, 25, 50, 100]:
        n = (df['Purkinje'] >= thr).sum()
        print(f'  Purkinje n_cells >= {thr}: {n}/{len(df)}', flush=True)
    for thr in [50, 500]:
        n = (df['Granule'] >= thr).sum()
        print(f'  Granule  n_cells >= {thr}: {n}/{len(df)}', flush=True)
    for thr in [25, 50, 100]:
        n = (df['MLI'] >= thr).sum()
        print(f'  MLI      n_cells >= {thr}: {n}/{len(df)}', flush=True)
    print(f'\nelapsed: {time.time()-t0:.0f}s', flush=True)
    return df

if __name__ == '__main__':
    all_rows = []
    for h in COHORTS:
        base = h.replace('.h5ad','')
        pq = HERE / f'{base}.cerebellum_siletti.parquet'
        if not pq.exists():
            print(f'MISSING Siletti parquet: {pq}')
            sys.exit(1)
        df = process_cohort(HERE / h, pq)
        df['cohort'] = h.split('_v13')[0]
        all_rows.append(df)
    out = pd.concat(all_rows, ignore_index=True)
    out.to_csv(HERE/'per_donor_final_counts.tsv', sep='\t', index=False)
    print(f'\n========== COMBINED per-donor ==========', flush=True)
    print(out[['cohort','donor','total','Granule','Granule_pct','MLI','MLI_pct','Purkinje','Purkinje_pct']].to_string(index=False))
    print(f'\nwrote per_donor_final_counts.tsv', flush=True)
