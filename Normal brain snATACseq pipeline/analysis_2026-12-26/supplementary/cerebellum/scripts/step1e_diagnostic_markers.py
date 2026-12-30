#!/usr/bin/env python3
"""
Diagnostic — per-group marker accessibility table for called Granule / MLI / Purkinje.
If Purkinje is real, SKOR2/CA8/ITPR1/CALB1 ↑ and GABRA6/NEUROD1 ↓.
If Purkinje is contaminated, GABRA6 or GDF10 will be elevated or PCP4/ALDOC will be doing all the work.
"""
import sys, time
import numpy as np
import pandas as pd
import anndata as ad
from pathlib import Path
from scipy import sparse

HERE = Path('/private/tmp/claude-501/s/105924368043/scratchpad/cerebellum_subclass')
MAX_DIST_TO_TSS = 5000

PANELS = {
    'Purkinje_strict':   ['SKOR2','CA8','ITPR1','CALB1'],
    'Confounded':        ['PCP4','ALDOC'],
    'Granule':           ['GABRA6','CBLN1','CBLN3','NEUROD1'],
    'MLI':               ['KIT','SORCS3','NXPH1','PRKCD'],
    'Bergmann':          ['GDF10','SLC1A3','TNC'],
}

CALLED_BUCKETS = ['Granule', 'MLI', 'Purkinje']

def gene_peak_lookup(A):
    """Return dict gene_symbol → list of var-row-indices within TSS±5kb."""
    ng = A.var['nearest_gene'].astype(str).values
    dist = np.abs(A.var['dist_to_tss_signed'].astype(float).values)
    prox = dist <= MAX_DIST_TO_TSS
    out = {}
    for g in set(np.concatenate(list(PANELS.values()))):
        idx = np.where((ng == g) & prox)[0]
        out[g] = idx
    return out

def process_cohort(cohort_h5, final_pq):
    print(f'\n========== {cohort_h5.name} ==========', flush=True)
    A = ad.read_h5ad(cohort_h5, backed='r')
    obs = pd.read_parquet(final_pq)
    assert len(obs) == A.n_obs

    gene_peaks = gene_peak_lookup(A)
    print('genes × peaks matched (|TSS|<=5kb):', flush=True)
    for panel, genes in PANELS.items():
        for g in genes:
            print(f'  {panel:18s} {g:>8s} → {len(gene_peaks[g]):>3d} peaks', flush=True)

    # per-bucket, per-gene depth-normalized mean accessibility
    rows = []
    for bucket in CALLED_BUCKETS:
        cell_mask = (obs['cerebellum_final'] == bucket).values
        n_cells = cell_mask.sum()
        if n_cells == 0:
            print(f'\nbucket {bucket}: 0 cells, skip', flush=True)
            continue
        print(f'\nbucket {bucket}: {n_cells:,} cells — loading X...', flush=True)
        # Load those rows
        idx = np.where(cell_mask)[0]
        sub = A[idx, :].to_memory()
        X = sub.X
        if not sparse.issparse(X): X = sparse.csr_matrix(X)
        totals = np.asarray(X.sum(axis=1)).ravel()
        per_cell_depth_median = np.median(totals)
        eps = 1e-9
        for panel_name, genes in PANELS.items():
            for g in genes:
                peaks = gene_peaks[g]
                if len(peaks) == 0:
                    rows.append({'bucket': bucket, 'panel': panel_name, 'gene': g,
                                 'n_peaks': 0, 'mean_raw': np.nan,
                                 'mean_depth_norm': np.nan, 'n_cells': n_cells})
                    continue
                # Raw per-cell signal at this gene's peaks; depth-normalize to per 1000 total frags
                raw = np.asarray(X[:, peaks].sum(axis=1)).ravel()
                # Mean per-peak signal (so different genes with different n_peaks are comparable)
                mean_raw = raw.mean() / len(peaks)
                dep_norm = (raw / (totals + eps) * per_cell_depth_median).mean() / len(peaks)
                rows.append({'bucket': bucket, 'panel': panel_name, 'gene': g,
                             'n_peaks': len(peaks),
                             'mean_raw': round(float(mean_raw), 3),
                             'mean_depth_norm': round(float(dep_norm), 3),
                             'n_cells': n_cells})
    df = pd.DataFrame(rows)

    # Pretty pivot
    print(f'\n--- Mean per-peak RAW accessibility by bucket × gene ---', flush=True)
    piv_raw = df.pivot_table(index=['panel','gene'], columns='bucket', values='mean_raw')
    print(piv_raw.to_string(), flush=True)

    print(f'\n--- Mean per-peak DEPTH-NORMALIZED accessibility by bucket × gene ---', flush=True)
    piv_dn = df.pivot_table(index=['panel','gene'], columns='bucket', values='mean_depth_norm')
    print(piv_dn.to_string(), flush=True)

    # Ratio: Purkinje bucket vs Granule bucket (should be high for Purkinje-strict panel)
    print(f'\n--- RATIOS: Purkinje bucket / Granule bucket (depth-normalized) ---', flush=True)
    if 'Purkinje' in piv_dn.columns and 'Granule' in piv_dn.columns:
        ratios = (piv_dn['Purkinje'] / (piv_dn['Granule'] + 1e-9))
        print(ratios.to_string(), flush=True)
    print(f'\n--- RATIOS: MLI bucket / Granule bucket (depth-normalized) ---', flush=True)
    if 'MLI' in piv_dn.columns and 'Granule' in piv_dn.columns:
        ratios = (piv_dn['MLI'] / (piv_dn['Granule'] + 1e-9))
        print(ratios.to_string(), flush=True)

    return df

if __name__ == '__main__':
    out = []
    for h in ['geo-GSE322785_v13_labeled.h5ad', 'geo-GSE331288_v13_labeled.h5ad']:
        pq = HERE / f'{h.replace(".h5ad","")}.cerebellum_final.parquet'
        df = process_cohort(HERE / h, pq)
        df['cohort'] = h.split('_v13')[0]
        out.append(df)
    pd.concat(out, ignore_index=True).to_csv(HERE/'marker_diagnostic.tsv', sep='\t', index=False)
    print('\nwrote marker_diagnostic.tsv', flush=True)
