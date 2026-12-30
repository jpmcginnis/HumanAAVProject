#!/usr/bin/env python3
"""
Held-out marker check (anti-circularity):
Compute CPM(10k) enrichment of MLI_strict vs Granule using markers that were NOT
in the step1f classifier panels.

Classifier used: MLI {KIT,SORCS3,NXPH1,PRKCD}, Granule {GABRA6,CBLN1,CBLN3,NEUROD1}
Held-out MLI / GABAergic: GAD1, GAD2, SLC32A1, PVALB, GJD2, LYPD6
Held-out Granule: FAT2, RELN, GRIN2C, ZIC1
"""
import time
import numpy as np
import pandas as pd
import anndata as ad
from pathlib import Path
from scipy import sparse

HERE = Path('/private/tmp/claude-501/s/105924368043/scratchpad/cerebellum_subclass')
MAX_DIST_TO_TSS = 5000
CPM_TARGET = 10000.0

HELDOUT = {
    'MLI_heldout':     ['GAD1','GAD2','SLC32A1','PVALB','GJD2','LYPD6'],
    'Granule_heldout': ['FAT2','RELN','GRIN2C','ZIC1'],
}

COHORTS = ['geo-GSE322785_v13_labeled.h5ad', 'geo-GSE331288_v13_labeled.h5ad']
BUCKETS = ['Granule', 'MLI_strict', 'Granule_contaminant', 'ambiguous_inhib']

HIGH_PURK_DONORS = ['G12','G13','G14','G18']
LOW_PURK_DONORS  = ['G10','G11','G15']

def gene_peaks(A, genes):
    ng = A.var['nearest_gene'].astype(str).values
    dist = np.abs(A.var['dist_to_tss_signed'].astype(float).values)
    prox = dist <= MAX_DIST_TO_TSS
    out = {}
    for g in genes:
        out[g] = np.where((ng == g) & prox)[0]
    return out

def enrichment_table_for(df_labels, cpm, totals, panel_scores, cohort_label):
    gran_m = df_labels['cerebellum_final_v2'] == 'Granule'
    if gran_m.sum() == 0: return
    gran_mean = {k: panel_scores[k][gran_m].mean() for k in panel_scores}
    print(f'\n--- {cohort_label} ---', flush=True)
    print(f"{'bucket':<22s} {'n':>6s}  {'med_depth':>9s}  " + '  '.join([f'{k[:10]+"×":>12s}' for k in panel_scores]), flush=True)
    for b in BUCKETS:
        m = (df_labels['cerebellum_final_v2'] == b).values
        if m.sum() == 0: continue
        depth = int(np.median(totals[m]))
        ratios = {k: panel_scores[k][m].mean() / (gran_mean[k]+1e-9) for k in panel_scores}
        print(f"{b:<22s} {m.sum():>6,}  {depth:>9,}  " + '  '.join([f'{ratios[k]:>12.2f}' for k in panel_scores]), flush=True)

def main():
    all_genes = sorted(set(sum(HELDOUT.values(), [])))
    for h in COHORTS:
        print(f'\n========== {h} ==========', flush=True)
        t0 = time.time()
        A = ad.read_h5ad(HERE / h, backed='r')
        labels = pd.read_parquet(HERE / f'{h.replace(".h5ad","")}.cerebellum_final_v2.parquet').reset_index(drop=True)
        print(f'cells: {A.n_obs}', flush=True)

        # Peak indices for each held-out gene + panel
        gp = gene_peaks(A, all_genes)
        panel_peaks = {panel: np.concatenate([gp[g] for g in genes if len(gp[g])>0])
                       for panel, genes in HELDOUT.items()}
        # Also per-gene for granularity
        print('held-out marker peaks (|TSS|≤5kb):', flush=True)
        for g in all_genes:
            print(f'  {g:>10s}: {len(gp[g]):>3d} peaks', flush=True)

        # Compute per-cell sums for each held-out panel
        N = A.n_obs
        totals = np.zeros(N, dtype=np.float32)
        panel_raw = {panel: np.zeros(N, dtype=np.float32) for panel in HELDOUT}
        per_gene_raw = {g: np.zeros(N, dtype=np.float32) for g in all_genes}
        BATCH = 2000
        for s in range(0, N, BATCH):
            e = min(s+BATCH, N)
            sub = A[s:e].to_memory()
            X = sub.X
            if not sparse.issparse(X): X = sparse.csr_matrix(X)
            totals[s:e] = np.asarray(X.sum(axis=1)).ravel()
            for panel, peaks in panel_peaks.items():
                if len(peaks):
                    panel_raw[panel][s:e] = np.asarray(X[:, peaks].sum(axis=1)).ravel()
            for g in all_genes:
                if len(gp[g]):
                    per_gene_raw[g][s:e] = np.asarray(X[:, gp[g]].sum(axis=1)).ravel()

        # CPM(10k) normalize
        cpm_panel = {p: panel_raw[p] / (totals + 1e-9) * CPM_TARGET for p in HELDOUT}

        # Panel-level enrichment tables
        enrichment_table_for(labels, cpm_panel, totals, cpm_panel, h.split('_v13')[0])

        # For GSE331288, also split by high vs low Purkinje donors
        if 'GSE331288' in h:
            labels_short = labels.copy()
            labels_short['donor_tag'] = labels_short['donor_id'].astype(str).str.replace(r'_.*','',regex=True)
            for tag, dlist in [('G12-G18 (high)', HIGH_PURK_DONORS), ('G10-G15 (low)', LOW_PURK_DONORS)]:
                sub_mask = labels_short['donor_tag'].isin(dlist).values
                ls = labels_short[sub_mask].reset_index(drop=True)
                tot = totals[sub_mask]
                cpm_s = {p: cpm_panel[p][sub_mask] for p in cpm_panel}
                enrichment_table_for(ls, cpm_s, tot, cpm_s, f'GSE331288 subset: {tag}')

        # Per-gene detail for MLI_strict vs Granule ratios
        print(f'\n--- per-held-out-gene CPM(10k) ratios: bucket_mean / Granule_bucket_mean ---', flush=True)
        for b in ['MLI_strict','Granule_contaminant']:
            m = (labels['cerebellum_final_v2'] == b).values
            gran_m = (labels['cerebellum_final_v2'] == 'Granule').values
            if m.sum() == 0 or gran_m.sum() == 0: continue
            print(f'\n  bucket: {b} (n={m.sum()})', flush=True)
            for g in all_genes:
                if len(gp[g]) == 0: continue
                cpm_g = per_gene_raw[g] / (totals + 1e-9) * CPM_TARGET
                gran_mean = cpm_g[gran_m].mean() + 1e-9
                ratio = cpm_g[m].mean() / gran_mean
                panel = 'MLI' if g in HELDOUT['MLI_heldout'] else 'Granule'
                print(f'    {panel:<8s} {g:>10s}  ratio={ratio:>8.2f}×', flush=True)

        print(f'\nelapsed: {time.time()-t0:.0f}s', flush=True)

if __name__ == '__main__':
    main()
