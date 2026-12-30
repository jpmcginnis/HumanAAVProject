#!/usr/bin/env python3
"""
Step 1c — Siletti 2023 cerebellar vermis reference label transfer to our cerebellar snATAC cohorts.

Pipeline:
1. Load Siletti CBV reference h5ad; pick finest cell-type label column
2. Class-balanced subsample so Granule doesn't drown kNN voting
3. Compute gene-activity matrix for our ATAC cells (sum of peak signal within TSS±5kb per gene)
4. Scanpy preprocess reference: normalize_total, log1p, HVG, PCA, neighbors
5. Scanpy ingest: project query through reference PCA, kNN label transfer
6. Report per-donor counts, refined × v1.3 major_class crosstab, evaluable-donor floors
"""
import sys, os, time, json, warnings
warnings.filterwarnings('ignore')
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from pathlib import Path
from scipy import sparse
from collections import Counter

HERE = Path('/private/tmp/claude-501/s/105924368043/scratchpad/cerebellum_subclass')
REF_PATH = HERE / 'siletti_cerebellar_vermis.h5ad'

COHORTS = ['geo-GSE322785_v13_labeled.h5ad', 'geo-GSE331288_v13_labeled.h5ad']
MAX_DIST_TO_TSS = 5000
TARGET_LABEL = None    # auto-pick finest label column
PER_CLASS_CAP = 3000   # subsample so no class exceeds this many cells
N_HVG = 3000
N_PCS = 30
K_NEIGHBORS = 15

def inspect_reference():
    print(f'\n--- loading Siletti reference ---')
    ref = ad.read_h5ad(REF_PATH)
    print(f'ref shape: {ref.shape}')
    print(f'obs cols: {list(ref.obs.columns)}')
    # Siletti var is indexed by Ensembl IDs; remap to gene symbols for matching our atlas's nearest_gene
    if 'feature_name' in ref.var.columns:
        new_names = ref.var['feature_name'].astype(str).values
        ref.var_names = new_names
        ref.var_names_make_unique()
        print(f'remapped var_names to gene symbols (first 5: {list(ref.var_names[:5])})')
    # find candidate label columns
    print('\nobs value_counts for likely label cols:')
    for col in ref.obs.columns:
        lc = col.lower()
        if any(w in lc for w in ['supercluster','cluster','cell_type','subclass','class','label','subcluster']):
            try:
                vc = ref.obs[col].value_counts()
                if 3 <= len(vc) <= 50:
                    print(f'\n  {col} (n_unique={len(vc)}):')
                    print(vc.head(30).to_string())
            except Exception as e:
                print(f'  {col}: err {e}')
    return ref

def pick_label_col(ref):
    """Pick finest-grained column that looks like cell-type labels for cerebellum."""
    priority = ['supercluster_term','cluster_id','subcluster_id','cell_type','subclass','cluster','label']
    for p in priority:
        for col in ref.obs.columns:
            if col.lower() == p:
                vc = ref.obs[col].value_counts()
                if 3 <= len(vc) <= 60:
                    print(f'\npicked label column: {col} (n_unique={len(vc)})')
                    return col
    # fallback: first categorical with 3-30 levels
    for col in ref.obs.columns:
        try:
            vc = ref.obs[col].value_counts()
            if 3 <= len(vc) <= 30 and 'donor' not in col.lower() and 'sample' not in col.lower():
                print(f'fallback label column: {col} (n_unique={len(vc)})')
                return col
        except: continue
    raise RuntimeError('no suitable label column found')

def refine_label_and_subsample(ref, label_col, per_class_cap, min_class_size=500):
    """Drop tiny classes, split Cerebellar inhibitory by cluster_id (306 -> Purkinje), balanced subsample."""
    # 1. Drop classes with fewer than min_class_size cells
    vc = ref.obs[label_col].value_counts()
    keep_classes = vc[vc >= min_class_size].index.tolist()
    print(f'\nclasses >= {min_class_size} cells: {keep_classes}')
    ref = ref[ref.obs[label_col].isin(keep_classes)].copy()

    # 2. Refine Cerebellar inhibitory by cluster_id: 306 (dominant vermis cluster) = Purkinje candidate
    cc = ref.obs[label_col].astype(str).copy()
    inh_mask = cc == 'Cerebellar inhibitory'
    purk_mask = inh_mask & (ref.obs['cluster_id'].astype(int) == 306)
    cc[purk_mask] = 'Purkinje_candidate'
    cc[inh_mask & ~purk_mask] = 'MLI_candidate'
    # Also split Upper rhombic lip: cluster 308 = Unipolar Brush Cell; rest = Granule
    urh_mask = cc == 'Upper rhombic lip'
    ubc_mask = urh_mask & (ref.obs['cluster_id'].astype(int) == 308)
    cc[ubc_mask] = 'UBC_candidate'
    cc[urh_mask & ~ubc_mask] = 'Granule_candidate'
    ref.obs['refined_label'] = cc.values

    print('\nrefined_label counts in reference:')
    print(ref.obs['refined_label'].value_counts().to_string())

    # 3. Balanced subsample
    rng = np.random.default_rng(42)
    keep_idx = []
    for cls, sub in ref.obs.groupby('refined_label'):
        if len(sub) <= per_class_cap:
            keep_idx.extend(sub.index.tolist())
        else:
            keep_idx.extend(rng.choice(sub.index.values, per_class_cap, replace=False).tolist())
    ref_sub = ref[keep_idx].copy()
    print(f'\nbalanced subsample: {ref_sub.n_obs:,} cells')
    print(ref_sub.obs['refined_label'].value_counts().to_string())
    return ref_sub

def build_gene_activity(h5_path, ref_genes):
    """Build a (cells × genes) matrix via sparse matmul X @ M where M is peaks×genes assignment."""
    print(f'\n--- gene-activity for {h5_path.name} ---', flush=True)
    t0 = time.time()
    A = ad.read_h5ad(h5_path, backed='r')
    ng = A.var['nearest_gene'].astype(str).values
    dist = np.abs(A.var['dist_to_tss_signed'].astype(float).values)
    prox = dist <= MAX_DIST_TO_TSS

    genes = list(ref_genes)
    print(f'ref genes: {len(genes)}; target: build cells × {len(genes)} gene activity', flush=True)

    # Build sparse peaks × genes assignment matrix
    # For each proximal peak p with nearest_gene == gene g, set M[p, g_idx] = 1
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    peak_rows, gene_cols = [], []
    prox_idx = np.where(prox)[0]
    for p in prox_idx:
        g = ng[p]
        if g in gene_to_idx:
            peak_rows.append(p)
            gene_cols.append(gene_to_idx[g])
    n_peaks = A.n_vars
    n_genes = len(genes)
    data = np.ones(len(peak_rows), dtype=np.float32)
    M = sparse.csr_matrix((data, (peak_rows, gene_cols)), shape=(n_peaks, n_genes))
    detected_mask = np.asarray(M.sum(axis=0)).ravel() > 0
    detected_genes = [genes[i] for i in np.where(detected_mask)[0]]
    print(f'genes with TSS-proximal peaks: {len(detected_genes)}/{len(genes)}', flush=True)
    print(f'peak→gene assignments: {M.nnz:,}', flush=True)

    # Load X in batches, matmul with M, concatenate
    N = A.n_obs
    activity_rows = []
    BATCH = 2000
    t1 = time.time()
    for s in range(0, N, BATCH):
        e = min(s+BATCH, N)
        sub = A[s:e].to_memory()
        X = sub.X
        if not sparse.issparse(X): X = sparse.csr_matrix(X)
        # X is BATCH × peaks (CSR); M is peaks × genes (CSR); result is BATCH × genes
        batch_act = X @ M
        activity_rows.append(batch_act)
        if (s // BATCH) % 5 == 0:
            print(f'  batch {s//BATCH+1}/{(N+BATCH-1)//BATCH} done ({time.time()-t1:.1f}s)', flush=True)
    activity = sparse.vstack(activity_rows, format='csr')
    print(f'built gene-activity {activity.shape} in {time.time()-t1:.1f}s', flush=True)

    # Restrict to detected genes only
    q = ad.AnnData(X=activity[:, detected_mask],
                   obs=A.obs.copy().reset_index(drop=True),
                   var=pd.DataFrame(index=detected_genes))
    return q

def main():
    t_start = time.time()
    ref = inspect_reference()
    label_col = pick_label_col(ref)
    # normalize + log1p ref RNA
    sc.pp.normalize_total(ref, target_sum=1e4)
    sc.pp.log1p(ref)
    # HVG
    sc.pp.highly_variable_genes(ref, n_top_genes=N_HVG, flavor='seurat')
    ref = ref[:, ref.var['highly_variable']].copy()
    print(f'ref after HVG: {ref.shape}')

    # Filter small classes + refine Cerebellar inhibitory → Purkinje/MLI candidates, then subsample
    ref = refine_label_and_subsample(ref, label_col, PER_CLASS_CAP, min_class_size=500)
    label_col = 'refined_label'

    # PCA + neighbors
    sc.pp.scale(ref, max_value=10)
    sc.tl.pca(ref, n_comps=N_PCS)
    sc.pp.neighbors(ref, n_neighbors=K_NEIGHBORS, n_pcs=N_PCS)
    print(f'ref ready: PCA + neighbors done ({time.time()-t_start:.0f}s elapsed)')

    # For each cohort: build gene-activity matrix over HVG genes, ingest
    all_results = []
    for h in COHORTS:
        q = build_gene_activity(HERE / h, list(ref.var_names))
        # Align var
        common = [g for g in ref.var_names if g in q.var_names]
        q = q[:, common].copy()
        ref_sub = ref[:, common].copy()
        print(f'aligned common genes: {len(common)}')

        # Preprocess query: normalize + log1p + scale
        sc.pp.normalize_total(q, target_sum=1e4)
        sc.pp.log1p(q)
        sc.pp.scale(q, max_value=10)

        # Ingest (projects q through ref PCA, kNN labels)
        sc.tl.ingest(q, ref_sub, obs=[label_col], embedding_method='pca', inplace=True)
        q.obs.rename(columns={label_col: 'cerebellum_siletti'}, inplace=True)

        out_pq = HERE / f'{h.replace(".h5ad","")}.cerebellum_siletti.parquet'
        q.obs.to_parquet(out_pq)
        print(f'wrote {out_pq}')

        # Reports
        print(f'\n--- {h}: cohort-wide refined (Siletti) label counts ---')
        vc = q.obs['cerebellum_siletti'].value_counts()
        tot = vc.sum()
        for k,v in vc.items():
            print(f'  {str(k):<40s} {v:>8,}  {v/tot*100:>5.1f}%')

        print(f'\n--- cerebellum_siletti × v1.3 major_class ---')
        xt = pd.crosstab(q.obs['cerebellum_siletti'], q.obs['major_class'])
        print(xt)

        print(f'\n--- per-donor Siletti label percentages ---')
        tbl = q.obs.groupby(['donor_id','cerebellum_siletti']).size().unstack(fill_value=0)
        tbl['total'] = tbl.sum(axis=1)
        print(tbl.to_string())
        all_results.append((h, tbl))

    # Save combined
    combined = []
    for h, tbl in all_results:
        tbl2 = tbl.reset_index()
        tbl2['cohort'] = h.split('_v13')[0]
        combined.append(tbl2)
    out = pd.concat(combined, ignore_index=True)
    out.to_csv(HERE/'per_donor_siletti_counts.tsv', sep='\t', index=False)
    print(f'\nwrote per_donor_siletti_counts.tsv')
    print(f'\n[total elapsed: {time.time()-t_start:.0f}s]')

if __name__ == '__main__':
    main()
