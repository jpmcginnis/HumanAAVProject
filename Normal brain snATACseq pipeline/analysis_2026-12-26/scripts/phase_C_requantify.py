#!/usr/bin/env python3.11
"""phase_C_requantify.py — project a cohort's cells onto the Design-B
narrow union, applying the nnz≥1000 per-cell pre-filter FIRST.

Default behavior (2026-12-25 fix): Option B max-overlap projection with
GEX strip and width guard — replaces the original binary-replicate mode
which caused systematic broadcast of wide source peaks onto every atlas tile
they overlapped, inflating frag_sum and n_cells_access identically across
adjacent atlas peaks (see [[project-nb-atlas-phase-c-broadcast-fix-2026-12-25]]).

Steps:
  1. Load input h5ad.
  2. Compute per-cell nnz; drop cells with nnz < MIN_NNZ (1000).
  3. Strip Gene Expression / gene-body features from source .var:
       (a) If .var has a feature_type column, keep only entries whose
           feature_type is in ALLOWED_ATAC_TYPES = {'Peaks','Chromatin Accessibility'}.
       (b) Else if --gex-bed is provided, drop source peaks whose
           (chrom,start,end) match any gene body in that BED within ±5 bp.
       (c) If neither (a) nor (b) applies, warn and continue — downstream
           broadcast sweep will catch residual leakage.
  4. Enforce --max-source-width-bp (default 5,000): drop any source peak
     wider than this. Catches residual gene-body features that evade (a)/(b).
  5. Build Option B max-overlap projection matrix P (src × tgt):
       Each source peak maps to EXACTLY ONE atlas tile — the one with the
       largest overlap_bp, breaking ties by closest midpoint distance.
       One `1` per source row, zero elsewhere. No replication.
  6. Project X_new = X_source @ P → cells × union_peaks CSR (Int32).
     With one `1` per source row, X_new preserves Int64 fragment counts
     exactly, and (X_new > 0).sum(axis=0) gives physically correct
     n_cells_access per atlas tile.
  7. Preserve obs, write out.

Legacy / reproducibility: pass --legacy-replicate to restore the pre-2026-12-25
binary-overlap replication behavior that produced the v1.0 Zenodo bundle.

Inputs:
  --slug, --in-h5ad, --union-bed, --out
Options (new 2026-12-25):
  --gex-bed <path>                BED of GENCODE gene bodies for fallback GEX strip
  --max-source-width-bp <int>     Drop source peaks wider than this (default 5000)
  --legacy-replicate              Use the buggy binary-replicate mode (v1.0 reproduction only)
"""
from __future__ import annotations
import argparse
import logging
import re
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

log = logging.getLogger("phase_C")
logging.basicConfig(level=logging.INFO, format='[%(asctime)s] %(message)s', datefmt='%H:%M:%S')

MIN_NNZ = 1000
PEAK_RE = re.compile(r'^(chr[^:]+|GL[^:]+|KI[^:]+|chrMT|chrM):(\d+)-(\d+)$')
KEEP_CHROMS = frozenset([f'chr{i}' for i in list(range(1,23)) + ['X','Y','M']])
ALLOWED_ATAC_TYPES = frozenset({'Peaks', 'Chromatin Accessibility'})
DEFAULT_MAX_SOURCE_WIDTH_BP = 5_000
GENE_BODY_TOL_BP = 5

def _load_union(bed: Path) -> pd.DataFrame:
    u = pd.read_csv(bed, sep='\t', header=None, usecols=[0,1,2], names=['chrom','start','end'])
    u['peak_id'] = u['chrom'] + ':' + u['start'].astype(str) + '-' + u['end'].astype(str)
    u['width'] = u['end'] - u['start']
    return u.reset_index(drop=True)

def _source_var_df(a) -> pd.DataFrame:
    cols = list(a.var.columns)
    chrom_col = next((c for c in cols if c.lower() in ('chrom','chr','chromosome','seqnames')), None)
    start_col = next((c for c in cols if c.lower() in ('start','chromstart')), None)
    end_col   = next((c for c in cols if c.lower() in ('end','stop','chromend')), None)
    if chrom_col and start_col and end_col:
        return pd.DataFrame({
            'chrom': a.var[chrom_col].astype(str).to_numpy(),
            'start': a.var[start_col].astype(int).to_numpy(),
            'end':   a.var[end_col].astype(int).to_numpy(),
        })
    idx = a.var_names.astype(str)
    m = [PEAK_RE.match(s) for s in idx]
    if all(m):
        return pd.DataFrame({
            'chrom': [x.group(1) for x in m],
            'start': [int(x.group(2)) for x in m],
            'end':   [int(x.group(3)) for x in m],
        })
    raise RuntimeError("no chrom/start/end in source .var and var_names unparseable")

def _build_overlap_matrix(src: pd.DataFrame, tgt: pd.DataFrame) -> sp.csr_matrix:
    """LEGACY (pre-2026-12-25) binary-replicate overlap matrix. Produces broadcast:
    one source peak overlapping N target tiles contributes its count to EACH
    of them. Retained only under --legacy-replicate for v1.0 reproducibility."""
    n_src = len(src); n_tgt = len(tgt)
    rows, cols = [], []
    src_by = {c: g.reset_index(drop=False) for c, g in src.groupby('chrom', sort=False)}
    tgt_by = {c: g.reset_index(drop=False) for c, g in tgt.groupby('chrom', sort=False)}
    for chrom, sgrp in src_by.items():
        if chrom not in tgt_by:
            continue
        tgrp = tgt_by[chrom].sort_values('start').reset_index(drop=True)
        sgrp_sorted = sgrp.sort_values('start').reset_index(drop=True)
        t_start = tgrp['start'].to_numpy(); t_end = tgrp['end'].to_numpy()
        t_origidx = tgrp['index'].to_numpy()
        s_start = sgrp_sorted['start'].to_numpy(); s_end = sgrp_sorted['end'].to_numpy()
        s_origidx = sgrp_sorted['index'].to_numpy()
        j = 0
        for i in range(len(sgrp_sorted)):
            while j < len(tgrp) and t_end[j] <= s_start[i]:
                j += 1
            k = j
            while k < len(tgrp) and t_start[k] < s_end[i]:
                if t_end[k] > s_start[i]:
                    rows.append(int(s_origidx[i])); cols.append(int(t_origidx[k]))
                k += 1
    data = np.ones(len(rows), dtype=np.int8)
    return sp.csr_matrix((data, (rows, cols)), shape=(n_src, n_tgt), dtype=np.int8)


def _build_max_overlap_projection(src: pd.DataFrame, tgt: pd.DataFrame) -> sp.csr_matrix:
    """Option B max-overlap projection. Each source peak maps to EXACTLY ONE
    atlas tile — the one with the largest overlap_bp, tie-broken by closest
    midpoint distance. Returns sparse (n_src × n_tgt) matrix with at most
    one `1` per row. No replication across adjacent atlas tiles."""
    n_src = len(src); n_tgt = len(tgt)
    src_to_tgt = np.full(n_src, -1, dtype=np.int64)
    src_by = {c: g.reset_index(drop=False) for c, g in src.groupby('chrom', sort=False)}
    tgt_by = {c: g.reset_index(drop=False) for c, g in tgt.groupby('chrom', sort=False)}
    for chrom, sgrp in src_by.items():
        if chrom not in tgt_by:
            continue
        tgrp = tgt_by[chrom].sort_values('start').reset_index(drop=True)
        sgrp_sorted = sgrp.sort_values('start').reset_index(drop=True)
        t_start = tgrp['start'].to_numpy(); t_end = tgrp['end'].to_numpy()
        t_mid   = (t_start + t_end) / 2.0
        t_origidx = tgrp['index'].to_numpy()
        s_start = sgrp_sorted['start'].to_numpy(); s_end = sgrp_sorted['end'].to_numpy()
        s_mid   = (s_start + s_end) / 2.0
        s_origidx = sgrp_sorted['index'].to_numpy()
        j = 0
        for i in range(len(sgrp_sorted)):
            while j < len(tgrp) and t_end[j] <= s_start[i]:
                j += 1
            best_k = -1
            best_overlap = 0
            best_mid_dist = np.inf
            k = j
            while k < len(tgrp) and t_start[k] < s_end[i]:
                if t_end[k] > s_start[i]:
                    ov = int(min(t_end[k], s_end[i]) - max(t_start[k], s_start[i]))
                    md = abs(t_mid[k] - s_mid[i])
                    if ov > best_overlap or (ov == best_overlap and md < best_mid_dist):
                        best_overlap = ov
                        best_mid_dist = md
                        best_k = k
                k += 1
            if best_k >= 0:
                src_to_tgt[int(s_origidx[i])] = int(t_origidx[best_k])
    rows = np.where(src_to_tgt >= 0)[0]
    cols = src_to_tgt[rows]
    data = np.ones(len(rows), dtype=np.int8)
    return sp.csr_matrix((data, (rows, cols)), shape=(n_src, n_tgt), dtype=np.int8)


def _strip_by_feature_type(var_df: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray, int]:
    """Filter var to rows whose feature_type is in ALLOWED_ATAC_TYPES.
    Returns (filtered_var, keep_mask_against_original, n_stripped) or
    (var_df, all-True mask, -1) if no feature_type column is present."""
    ft_col = next((c for c in var_df.columns if c.lower() in ('feature_type','feat_type','type')), None)
    if ft_col is None:
        return var_df, np.ones(len(var_df), dtype=bool), -1
    ft_vals = var_df[ft_col].astype(str)
    keep = ft_vals.isin(ALLOWED_ATAC_TYPES).to_numpy()
    n_stripped = int((~keep).sum())
    return var_df.loc[keep].reset_index(drop=True), keep, n_stripped


def _strip_by_ensg_ids(var_df: pd.DataFrame, var_names: pd.Index) -> tuple[pd.DataFrame, np.ndarray, int]:
    """Drop any row whose var_name or any string column starts with 'ENSG' — the
    GENCODE/Ensembl prefix uniquely identifies Gene Expression features, so this
    is coordinate-independent and robust to GTF-version coordinate shifts."""
    import re
    ensg_re = re.compile(r'^ENSG\d')
    drop = np.array([bool(ensg_re.match(str(s))) for s in var_names])
    for c in var_df.columns:
        try:
            col_vals = var_df[c].astype(str).to_numpy()
            drop = drop | np.array([bool(ensg_re.match(s)) for s in col_vals])
        except Exception:
            pass
    keep = ~drop
    return var_df.loc[keep].reset_index(drop=True), keep, int(drop.sum())


def _load_gene_bodies(bed: Path) -> dict:
    """Load a BED3 of gene bodies → dict keyed by chrom, value sorted ndarray of (start,end)."""
    gb = pd.read_csv(bed, sep='\t', header=None, usecols=[0,1,2],
                     names=['chrom','start','end'], dtype={'chrom':str,'start':int,'end':int})
    out = {}
    for chrom, g in gb.groupby('chrom', sort=False):
        arr = g[['start','end']].to_numpy()
        arr = arr[np.argsort(arr[:,0])]
        out[chrom] = arr
    return out


def _strip_by_gene_bodies(var_df: pd.DataFrame, gex_bodies: dict,
                          tol: int = GENE_BODY_TOL_BP) -> tuple[pd.DataFrame, np.ndarray, int]:
    """Drop var rows whose START matches a known GEX interval START within ±tol bp.

    CellRanger-arc stores Gene Expression feature intervals in several empirical
    forms — gene body, TSS span, or narrow TSS-anchored window (1 bp to ~800 bp
    wide) — but in all observed cases the source START coincides with an
    annotated gene start, TSS span start, or transcript TSS to the base.

    Empirical check on GSE296943 (Multiome) vs GSE174367 (ATAC-only): source
    START coincides with a GENCODE TSS/gene-start in 10% of GSE296943 rows and
    in 0.02% of GSE174367 rows (46 features). Start-coord matching is 500×
    cleaner than width or coord-overlap tests, catches single-base and narrow
    windows, and only incidentally drops ~0.02% of real ATAC peaks.

    The --gex-bed emitted by build_gencode_gene_bodies_bed.py now contains
    gene bodies + TSS spans + per-transcript TSS points — all of which share
    the gene/transcript start coordinate. Matching START only against any of
    those is the definitive GEX signature.
    """
    starts = var_df['start'].to_numpy()
    chroms = var_df['chrom'].to_numpy()
    drop = np.zeros(len(var_df), dtype=bool)
    for chrom, arr in gex_bodies.items():
        gs = arr[:, 0]
        mask = (chroms == chrom)
        idxs = np.where(mask)[0]
        if idxs.size == 0 or len(gs) == 0:
            continue
        for i in idxs:
            lo = np.searchsorted(gs, starts[i] - tol, side='left')
            hi = np.searchsorted(gs, starts[i] + tol, side='right')
            if lo < hi:
                drop[i] = True
    keep = ~drop
    return var_df.loc[keep].reset_index(drop=True), keep, int(drop.sum())

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--slug', required=True)
    ap.add_argument('--in-h5ad', required=True, type=Path)
    ap.add_argument('--union-bed', required=True, type=Path)
    ap.add_argument('--out', required=True, type=Path)
    ap.add_argument('--gex-bed', type=Path, default=None,
                    help='Optional BED3 of GENCODE gene bodies; drop source peaks '
                         'whose (chrom,start,end) match within ±5 bp. Fallback when '
                         'the source h5ad lost its feature_type column during ingest.')
    ap.add_argument('--max-source-width-bp', type=int, default=DEFAULT_MAX_SOURCE_WIDTH_BP,
                    help=f'Drop source peaks wider than this (default {DEFAULT_MAX_SOURCE_WIDTH_BP}). '
                         'Safety net after feature_type / gene-body strip.')
    ap.add_argument('--min-source-width-bp', type=int, default=50,
                    help='Drop source peaks narrower than this (default 50). Catches '
                         'single-TSS CellRanger-arc GEX intervals which are 0–1 bp wide. '
                         'No real ATAC peak is under ~50 bp (cellranger default is 500 bp).')
    ap.add_argument('--obs-from', type=Path, default=None,
                    help='Optional labeled h5ad whose .obs (pathology_class, sample_source, '
                         'major_class, minor_class, donor_id, …) should be merged onto the input '
                         'h5ad by barcode BEFORE the required_obs check. Use this with the '
                         'pre_annotated/ h5ads from mcginnislab-nb-atlas: they carry the clean '
                         'pre-projection .X but lose the cell-type labels. The post_union_labeled/ '
                         'h5ads carry labels and match by barcode.')
    ap.add_argument('--legacy-replicate', action='store_true',
                    help='Use pre-2026-12-25 binary-overlap replication (BUGGY; '
                         'for v1.0 Zenodo reproduction ONLY). Default: Option B max-overlap.')
    ap.add_argument('--overwrite', action='store_true',
                    help='Allow --out to overwrite an existing file. Default refuses to overwrite '
                         'so a previous production h5ad is preserved until verification confirms '
                         'the new one. Recommended production flow: write to <slug>_v2.h5ad, '
                         'verify broadcast gate passes, then swap in.')
    args = ap.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    if args.out.exists() and not args.overwrite:
        log.error(f"[{args.slug}] --out exists ({args.out}) and --overwrite not set. "
                  f"Write to a suffixed path (e.g. requantified_v2.h5ad) then swap in "
                  f"after verification.")
        return 2

    log.info(f"[{args.slug}] load union: {args.union_bed}")
    union = _load_union(args.union_bed)
    log.info(f"[{args.slug}] union peaks: {len(union):,}")

    log.info(f"[{args.slug}] load source: {args.in_h5ad}")
    a = ad.read_h5ad(args.in_h5ad)
    log.info(f"[{args.slug}] source shape: {a.shape}")

    # Optional obs-merge from a labeled h5ad (e.g. post_union_labeled). Preserves
    # the clean pre-projection .X from --in-h5ad while bringing pathology_class,
    # sample_source, major_class, minor_class, donor_id, etc. onto the obs axis
    # by barcode match. Cells not present in --obs-from are dropped.
    #
    # Memory-safety: the labeled h5ad can be TENS of GB on big cohorts (GSE336954
    # labeled ≈ 403 GB, 4dn-hippocampus labeled ≈ 48 GB). We only need .obs, so
    # read lazily via h5py — never allocate .X. The AnnData backed='r' path also
    # works but can be fragile with legacy obs encodings; h5py + io.read_elem is
    # the safe primitive.
    if args.obs_from is not None:
        log.info(f"[{args.slug}] merging obs from: {args.obs_from}")
        import h5py
        try:
            from anndata.io import read_elem
        except ImportError:
            from anndata._io.specs import read_elem  # fallback for older anndata
        with h5py.File(args.obs_from, 'r') as fh:
            if 'obs' not in fh:
                log.error(f"[{args.slug}] FAIL: --obs-from h5ad has no /obs group")
                return 32
            obs_from_df = read_elem(fh['obs'])
        n_labeled = len(obs_from_df)
        n_input = a.n_obs
        # Normalize barcodes — observed: post_union_labeled appends '|<slug>' to each
        # obs_name, pre_annotated does not. Try direct match, then try stripping a
        # trailing '|…' suffix from the obs_from side.
        a_idx = a.obs_names
        from_idx = obs_from_df.index
        shared = a_idx.intersection(from_idx)
        if len(shared) == 0:
            # Strip trailing '|<anything>' from obs_from side and retry
            import re as _re
            stripped = from_idx.astype(str).str.replace(r'\|[^|]*$', '', regex=True)
            if len(set(stripped)) == len(stripped):  # no collisions after strip
                obs_from_df = obs_from_df.set_axis(stripped)
                from_idx = obs_from_df.index
                shared = a_idx.intersection(from_idx)
                if len(shared) > 0:
                    log.info(f"[{args.slug}] obs-merge: stripped '|<suffix>' from "
                             f"obs_from barcodes to align with input")
        if len(shared) == 0:
            # Also try stripping from the input side (reverse case)
            import re as _re2
            stripped_a = a.obs_names.astype(str).str.replace(r'\|[^|]*$', '', regex=True)
            if len(set(stripped_a)) == len(stripped_a):
                a.obs_names = stripped_a
                a_idx = a.obs_names
                shared = a_idx.intersection(from_idx)
                if len(shared) > 0:
                    log.info(f"[{args.slug}] obs-merge: stripped '|<suffix>' from "
                             f"input barcodes to align with obs_from")
        n_matched = int(len(shared))
        pct = 100.0 * n_matched / max(1, n_input)
        log.info(f"[{args.slug}] obs-merge: n_cells_input={n_input:,}  "
                 f"n_cells_labeled={n_labeled:,}  n_cells_matched={n_matched:,}  "
                 f"({pct:.1f}% of input)")
        if n_matched == 0:
            log.error(f"[{args.slug}] FAIL: 0 barcodes match between --in-h5ad and --obs-from, "
                      f"even after '|<suffix>' normalization. "
                      f"Sample a.obs_names: {list(a.obs_names[:3])}  "
                      f"Sample obs_from.obs_names: {list(obs_from_df.index[:3])}")
            return 31
        if pct < 50.0:
            log.warning(f"[{args.slug}] obs-merge recovers only {pct:.1f}% of input cells — "
                        f"expected >90%. Check barcode formatting between the two h5ads.")
        # Reorder obs_from_df to the same order as the matched cells in `a`
        a = a[shared, :].copy()
        obs_from_sub = obs_from_df.loc[a.obs_names]
        for c in obs_from_sub.columns:
            if c not in a.obs.columns:
                a.obs[c] = obs_from_sub[c].values
        log.info(f"[{args.slug}] obs after merge: shape={a.shape}  cols={list(a.obs.columns)}")

    required_obs = ('pathology_class', 'sample_source')
    missing = [c for c in required_obs if c not in a.obs.columns]
    if missing:
        log.error(
            f"[{args.slug}] FAIL: input h5ad missing required obs columns {missing}. "
            f"Run phase_A2_annotate.sh on this cohort first (merges donor_metadata.tsv), "
            f"or pass --obs-from <labeled.h5ad>. "
            f"Per [[feedback-donor-pathology-source-metadata]], no silent defaults."
        )
        return 30

    # nnz≥1000 per-cell filter (BEFORE anything else)
    X = a.X if sp.issparse(a.X) else sp.csr_matrix(a.X)
    nnz_per_cell = np.asarray((X > 0).sum(axis=1)).ravel()
    keep_cells = nnz_per_cell >= MIN_NNZ
    n_before = a.shape[0]; n_after = int(keep_cells.sum())
    log.info(f"[{args.slug}] nnz≥{MIN_NNZ} filter: kept {n_after:,} of {n_before:,} cells "
             f"({100*n_after/max(1,n_before):.1f}%)")
    if n_after == 0:
        log.error(f"[{args.slug}] zero cells survived nnz filter — likely empty-droplet-only cohort; FAIL")
        return 20
    a = a[keep_cells, :].copy()
    X = X[keep_cells, :]

    # Source var — pull chrom/start/end + full var DF so we can strip by feature_type too
    src = _source_var_df(a)
    src['chrom'] = src['chrom'].astype(str)
    # Carry feature_type from a.var if present, for downstream strip
    for c in a.var.columns:
        if c.lower() in ('feature_type','feat_type','type') and c not in src.columns:
            src[c] = a.var[c].astype(str).to_numpy()
            break

    n_src_in = len(src)
    # (1) Non-standard chrom drop
    src_mask_chrom = src['chrom'].isin(KEEP_CHROMS).to_numpy()
    n_bad_chrom = int((~src_mask_chrom).sum())
    if n_bad_chrom > 0:
        log.info(f"[{args.slug}] dropping {n_bad_chrom:,} non-standard-chrom source peaks")

    # (2) GEX strip cascade: feature_type → ENSG regex → GENCODE gene-body BED.
    # Falls through to the next if the preceding one isn't applicable; width guard
    # in (3) is the final safety net regardless.
    src_c = src.loc[src_mask_chrom].reset_index(drop=True)
    src_ft, ft_keep_mask, n_by_ft = _strip_by_feature_type(src_c)
    n_by_ensg = 0
    ensg_keep_mask = np.ones(len(src_ft), dtype=bool)
    n_by_gb = 0
    gb_keep_mask = np.ones(len(src_ft), dtype=bool)
    if n_by_ft > 0:
        log.info(f"[{args.slug}] GEX strip by feature_type: dropped {n_by_ft:,} non-Peaks features "
                 f"(kept {len(src_ft):,})")
    elif n_by_ft == -1:
        # Try ENSG regex next — coordinate-independent, robust to GTF version drift
        # Need the original var_names aligned to the post-chrom-filter axis
        orig_var_names = a.var_names[src_mask_chrom]
        src_ft2, ensg_keep_mask, n_by_ensg = _strip_by_ensg_ids(src_ft, orig_var_names)
        if n_by_ensg > 0:
            log.info(f"[{args.slug}] GEX strip by ENSG regex: dropped {n_by_ensg:,} Gene Expression "
                     f"features (kept {len(src_ft2):,})")
            src_ft = src_ft2
        elif args.gex_bed is not None:
            log.info(f"[{args.slug}] no feature_type or ENSG IDs; loading GEX gene-body BED: {args.gex_bed}")
            gex_bodies = _load_gene_bodies(args.gex_bed)
            src_ft, gb_keep_mask, n_by_gb = _strip_by_gene_bodies(src_ft, gex_bodies, tol=GENE_BODY_TOL_BP)
            log.info(f"[{args.slug}] GEX strip by gene-body match (±{GENE_BODY_TOL_BP}bp): "
                     f"dropped {n_by_gb:,} rows (kept {len(src_ft):,})")
        else:
            log.warning(f"[{args.slug}] NO feature_type column, NO ENSG IDs, and no --gex-bed given — "
                        f"any Gene Expression rows will pass through. Width guard will catch the widest.")

    # (3) Width guard — drop any source peak outside [min, max] width band.
    # The min cutoff catches CellRanger-arc single-TSS GEX intervals (0–1 bp wide).
    # The max cutoff catches gene-body and multi-TSS GEX intervals (>5 kb).
    widths = (src_ft['end'].to_numpy() - src_ft['start'].to_numpy())
    width_keep = (widths <= args.max_source_width_bp) & (widths >= args.min_source_width_bp)
    n_too_wide = int((widths > args.max_source_width_bp).sum())
    n_too_narrow = int((widths < args.min_source_width_bp).sum())
    n_wide = n_too_wide + n_too_narrow
    if n_wide > 0:
        log.info(f"[{args.slug}] width guard ({args.min_source_width_bp}–{args.max_source_width_bp} bp): "
                 f"dropped {n_wide:,} peaks "
                 f"({n_too_narrow:,} narrower than {args.min_source_width_bp}, "
                 f"{n_too_wide:,} wider than {args.max_source_width_bp}; "
                 f"widest = {int(widths.max()):,} bp, narrowest = {int(widths.min()):,} bp)")
    src_ft = src_ft.loc[width_keep].reset_index(drop=True)

    # Re-align X_src onto surviving source rows. Need the index back into the ORIGINAL a.var axis.
    # Rebuild the keep mask in the ORIGINAL space through every strip step.
    full_keep_mask = np.zeros(n_src_in, dtype=bool)
    orig_positions = np.where(src_mask_chrom)[0]        # after (1) chrom
    orig_positions = orig_positions[ft_keep_mask]       # after (2a) feature_type
    if n_by_ft == -1:
        if n_by_ensg > 0:
            orig_positions = orig_positions[ensg_keep_mask]   # after (2b) ENSG regex
        elif args.gex_bed is not None:
            orig_positions = orig_positions[gb_keep_mask]     # after (2c) GENCODE gene-body
    orig_positions = orig_positions[width_keep]         # after (3) width guard
    full_keep_mask[orig_positions] = True
    X_src = X[:, full_keep_mask].tocsr()
    n_src_out = len(src_ft)
    log.info(f"[{args.slug}] source peaks after strip+width: {n_src_out:,} of {n_src_in:,} "
             f"({100.0*n_src_out/max(1,n_src_in):.1f}%)")
    if n_src_out == 0:
        log.error(f"[{args.slug}] FAIL: zero source peaks survived strip+width guard")
        return 25

    src = src_ft

    # Build projection matrix
    if args.legacy_replicate:
        log.warning(f"[{args.slug}] --legacy-replicate ENABLED (binary-overlap mode; v1.0 reproduction only)")
        log.info(f"[{args.slug}] building legacy binary-overlap matrix: {len(src):,} src × {len(union):,} tgt")
        P = _build_overlap_matrix(src, union)
        proj_mode = 'legacy_binary_replicate'
    else:
        log.info(f"[{args.slug}] building Option B max-overlap projection: {len(src):,} src × {len(union):,} tgt")
        P = _build_max_overlap_projection(src, union)
        proj_mode = 'max_overlap_single_assignment'

    # Determine quantification_mode
    src_with_overlap = int((np.asarray(P.sum(axis=1)).ravel() > 0).sum())
    frac_src_overlap = src_with_overlap / max(1, len(src))
    qmode = 'direct_narrow_atlas' if frac_src_overlap >= 0.99 else 'overlap_projected'
    log.info(f"[{args.slug}] quantification_mode={qmode} projection_mode={proj_mode} "
             f"(src_with_union_overlap={src_with_overlap:,}/{len(src):,}, {100*frac_src_overlap:.2f}%)")

    # Project X_src → X_new via X_new = X_src @ P
    log.info(f"[{args.slug}] projecting X ({X_src.shape}) @ P ({P.shape})")
    X_new = (X_src.astype(np.int32) @ P).tocsr()
    log.info(f"[{args.slug}] X_new shape={X_new.shape}, nnz={X_new.nnz:,}")

    # Assemble output AnnData
    obs = a.obs.copy()
    obs['quantification_mode'] = qmode
    var = pd.DataFrame({
        'chrom': union['chrom'].values,
        'start': union['start'].values,
        'end':   union['end'].values,
        'width': union['width'].values,
    }, index=union['peak_id'].values)
    out = ad.AnnData(X=X_new, obs=obs, var=var)
    out.uns['slug'] = args.slug
    out.uns['union_bed_md5_check_needed'] = str(args.union_bed)
    out.uns['nnz_min_per_cell'] = int(MIN_NNZ)
    out.uns['n_cells_pre_filter'] = int(n_before)
    out.uns['n_cells_post_filter'] = int(n_after)
    out.uns['quantification_mode'] = qmode
    # Source-side strip accounting — exposed so verify_phase_c_broadcast_fix.py
    # can flag cohorts where the GEX strip or width guard barely fired
    out.uns['projection_mode'] = proj_mode
    out.uns['n_src_in'] = int(n_src_in)
    out.uns['n_src_bad_chrom'] = int(n_bad_chrom)
    out.uns['n_src_dropped_by_feature_type'] = int(max(0, n_by_ft))
    out.uns['feature_type_strip_applied'] = bool(n_by_ft >= 0)
    out.uns['n_src_dropped_by_ensg_regex'] = int(n_by_ensg)
    out.uns['ensg_strip_applied'] = bool(n_by_ft < 0 and n_by_ensg > 0)
    out.uns['n_src_dropped_by_gex_bed'] = int(n_by_gb)
    out.uns['gex_bed_strip_applied'] = bool(n_by_ft < 0 and n_by_ensg == 0 and args.gex_bed is not None)
    out.uns['n_src_dropped_by_width_guard'] = int(n_wide)
    out.uns['max_source_width_bp'] = int(args.max_source_width_bp)
    out.uns['n_src_out'] = int(n_src_out)
    out.uns['n_src_with_overlap'] = int(src_with_overlap)
    log.info(f"[{args.slug}] strip summary: in={n_src_in:,} "
             f"bad_chrom={n_bad_chrom:,} ft={max(0,n_by_ft):,} "
             f"ensg={n_by_ensg:,} gex_bed={n_by_gb:,} "
             f"width={n_wide:,} out={n_src_out:,}")

    pc_counts = out.obs['pathology_class'].value_counts().to_dict()
    ss_counts = out.obs['sample_source'].value_counts().to_dict()
    log.info(f"[{args.slug}] pathology_class: {pc_counts}")
    log.info(f"[{args.slug}] sample_source:   {ss_counts}")
    out.uns['pathology_class_counts'] = pc_counts
    out.uns['sample_source_counts'] = ss_counts

    log.info(f"[{args.slug}] writing {args.out}")
    out.write_h5ad(args.out, compression='gzip', compression_opts=4)
    sz_gb = args.out.stat().st_size / 1e9
    log.info(f"[{args.slug}] DONE: {args.out} ({sz_gb:.2f} GB)")
    return 0

if __name__ == '__main__':
    sys.exit(main())
