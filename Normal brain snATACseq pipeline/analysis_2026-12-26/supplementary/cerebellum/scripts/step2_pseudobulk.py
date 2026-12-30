#!/usr/bin/env python3
"""
Step 2 — per-donor pseudobulk for Granule and MLI_strict (cerebellar sub-classes).

Only aggregates the clean buckets:
  Granule    — the Siletti-called Granule bucket (NOT including Granule_contaminant)
  MLI_strict — ratio-rule-refined MLI population

Schema matches v1.3 main pseudobulk per user spec (raw frag sums + n_cells_total + n_cells_access):
  donor_id : string
  major_class : "Granule" or "MLI_strict"
  peak_idx : int32, 0-based index on 1.66M narrow_union_v13 axis
  fpc_sum : float32, sum of per-cell counts at this peak across all cells of (donor, class)
  n_cells_total : int32, total cells of this class in this donor (constant across peak rows for a given (donor,class))
  n_cells_access : int32, number of those cells with ≥1 fragment at this peak

Writes: nb_donor_pseudobulk_cerebellar_subclass_v13_2026-12-29.parquet
"""
import time
import numpy as np
import pandas as pd
import anndata as ad
from pathlib import Path
from scipy import sparse

HERE = Path('/private/tmp/claude-501/s/105924368043/scratchpad/cerebellum_subclass')
CLASSES = ['Granule', 'MLI_strict']
COHORTS = ['geo-GSE322785_v13_labeled.h5ad', 'geo-GSE331288_v13_labeled.h5ad']

def process_cohort(h5_path, v2_pq):
    print(f'\n========== {h5_path.name} ==========', flush=True)
    t0 = time.time()
    A = ad.read_h5ad(h5_path, backed='r')
    labels = pd.read_parquet(v2_pq).reset_index(drop=True)
    assert len(labels) == A.n_obs

    rows = []
    for cls in CLASSES:
        donors = sorted(labels.loc[labels['cerebellum_final_v2']==cls, 'donor_id'].unique())
        for d in donors:
            cell_mask = ((labels['cerebellum_final_v2']==cls) & (labels['donor_id']==d)).values
            n_cells = int(cell_mask.sum())
            if n_cells == 0: continue
            # Load the cells for this (donor, class) subset
            sub = A[np.where(cell_mask)[0], :].to_memory()
            X = sub.X
            if not sparse.issparse(X): X = sparse.csr_matrix(X)
            fpc = np.asarray(X.sum(axis=0)).ravel().astype(np.float32)
            n_access = np.asarray((X > 0).sum(axis=0)).ravel().astype(np.int32)
            # Only record peaks with ≥1 cut OR all peaks (keep all to maintain 1.66M alignment)
            # Match v1.3 schema which keeps all peak rows per (donor, class)
            nz_mask = fpc > 0
            nnz = int(nz_mask.sum())
            print(f'  {cls:<12s}  donor={d}  n_cells={n_cells:>6,}  n_peaks_with_signal={nnz:>8,}/{A.n_vars}', flush=True)
            # Store only non-zero peaks (sparse storage, massively smaller)
            idx_arr = np.where(nz_mask)[0].astype(np.int32)
            rows.append(pd.DataFrame({
                'donor_id': d,
                'major_class': cls,
                'peak_idx': idx_arr,
                'fpc_sum': fpc[nz_mask],
                'n_cells_total': np.full(nnz, n_cells, dtype=np.int32),
                'n_cells_access': n_access[nz_mask],
            }))
    if not rows:
        print('  no rows produced for this cohort', flush=True)
        return None
    df = pd.concat(rows, ignore_index=True)
    print(f'elapsed: {time.time()-t0:.0f}s   total rows: {len(df):,}', flush=True)
    return df

def main():
    frames = []
    for h in COHORTS:
        v2 = HERE / f'{h.replace(".h5ad","")}.cerebellum_final_v2.parquet'
        df = process_cohort(HERE / h, v2)
        if df is not None:
            df['source_cohort'] = h.split('_v13')[0]
            frames.append(df)
    out = pd.concat(frames, ignore_index=True)
    out_pq = HERE / 'nb_donor_pseudobulk_cerebellar_subclass_v13_2026-12-29.parquet'
    out.to_parquet(out_pq, compression='snappy', index=False)
    print(f'\nwrote {out_pq}', flush=True)
    print(f'size: {out_pq.stat().st_size / 1024 / 1024:.1f} MB', flush=True)

    # Summary
    print('\n--- summary ---', flush=True)
    summ = out.groupby(['source_cohort','donor_id','major_class']).agg(
        n_peaks_signal=('peak_idx','count'),
        n_cells=('n_cells_total','first'),
        total_frags=('fpc_sum','sum'),
    ).reset_index()
    print(summ.to_string(index=False), flush=True)

if __name__ == '__main__':
    main()
