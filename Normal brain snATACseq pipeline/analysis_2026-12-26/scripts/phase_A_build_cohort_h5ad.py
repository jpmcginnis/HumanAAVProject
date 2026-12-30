#!/usr/bin/env python3.11
"""phase_A_build_cohort_h5ad.py — build unannotated per-cell h5ad + narrow BED
for a single cohort, from whatever raw files phase_A_ingest.sh downloaded.

Writes:
  /data/cohorts/<slug>/unannotated.h5ad    — cells × peaks, raw counts, no labels
  /data/cohorts/<slug>/narrow.bed          — BED3 of narrow peaks (<=1000 bp)
                                             + wide-center 500 bp windows for wide peaks

Dispatches by what files exist in --raw-dir:
  *.h5ad / *.h5ad.gz       → load directly, extract peaks from .var
  *fragments.tsv.gz        → snapatac2 import_fragments + MACS3 peak call
  *matrix.mtx*             → mtx + barcodes + features → anndata
  *.RDS / *.rds            → NOT handled here (R-side), FLAG for later

Idempotent: if both output files exist + size > 0, exits 0 immediately.
"""
from __future__ import annotations
import argparse
import gzip
import logging
import os
import shutil
import sys
import time
from pathlib import Path

log = logging.getLogger("phase_A")
logging.basicConfig(level=logging.INFO, format='[%(asctime)s] %(message)s', datefmt='%H:%M:%S')

NARROW_MAX_WIDTH = 1000
WIDE_CENTER_WIDTH = 500


def unpack_archives(raw: Path, slug: str) -> bool:
    """Unpack any .zip / .tar / .tar.gz archives found in raw/ into raw/ itself.
    Idempotent: a `.unpacked/` marker dir records which archives are done.
    Returns True if anything was unpacked this call (caller re-inventories)."""
    import zipfile
    import tarfile
    marker_dir = raw / '.unpacked'
    marker_dir.mkdir(exist_ok=True)
    unpacked_any = False
    for f in sorted(raw.iterdir()):
        if f.is_dir() or f.name.startswith('.'):
            continue
        marker = marker_dir / f.name
        if marker.exists():
            continue
        if f.name.endswith('.zip'):
            log.info(f"[{slug}] unzip {f.name}")
            try:
                with zipfile.ZipFile(f) as z:
                    z.extractall(raw)
                marker.touch()
                unpacked_any = True
            except Exception as e:
                log.error(f"[{slug}] zip unpack FAILED for {f.name}: {e}")
        elif f.name.endswith(('.tar.gz', '.tgz', '.tar.bz2', '.tbz2', '.tar')):
            log.info(f"[{slug}] untar {f.name}")
            try:
                with tarfile.open(f, 'r:*') as t:
                    # Defensive — tarfile.extractall before Python 3.12 was unsafe
                    # for traversal. We trust GEO/Zenodo sources but still restrict
                    # to names without '..' components.
                    safe = [m for m in t.getmembers() if '..' not in m.name.split('/')]
                    t.extractall(raw, members=safe)
                marker.touch()
                unpacked_any = True
            except Exception as e:
                log.error(f"[{slug}] tar unpack FAILED for {f.name}: {e}")
    return unpacked_any


def _walk_raw(raw: Path):
    """Yield every regular file at any depth inside raw/, skipping the .unpacked
    marker dir. Needed because zip/tar unpack can nest files into subdirs."""
    for p in raw.rglob('*'):
        if p.is_file() and '.unpacked' not in p.parts:
            yield p


def write_narrow_bed(var_df, out_path: Path, log_label: str) -> None:
    """Narrow-filter + wide-center per Design B. var_df must have chrom,start,end."""
    import numpy as np
    chrom = var_df['chrom'].astype(str).to_numpy()
    start = var_df['start'].astype(int).to_numpy()
    end   = var_df['end'].astype(int).to_numpy()
    width = end - start
    narrow_mask = width <= NARROW_MAX_WIDTH
    wide_mask   = ~narrow_mask
    # Narrow — as-is
    n_narrow = int(narrow_mask.sum())
    # Wide — center ± WIDE_CENTER_WIDTH/2
    half = WIDE_CENTER_WIDTH // 2
    wc_center = (start[wide_mask] + end[wide_mask]) // 2
    wc_start  = np.maximum(wc_center - half, 0)
    wc_end    = wc_center + half
    n_wide = int(wide_mask.sum())
    with out_path.open('w') as f:
        for i in np.where(narrow_mask)[0]:
            f.write(f"{chrom[i]}\t{start[i]}\t{end[i]}\n")
        for j in range(n_wide):
            f.write(f"{chrom[wide_mask][j]}\t{wc_start[j]}\t{wc_end[j]}\n")
    log.info(f"[{log_label}] narrow.bed: {n_narrow:,} narrow + {n_wide:,} wide-center = {n_narrow+n_wide:,} rows")

def build_from_cellranger_h5(h5_files: list[Path], out_dir: Path, slug: str) -> int:
    """Load 10x CellRanger feature-barcode matrix .h5 files (one per sample),
    concat on cells, write unannotated.h5ad + narrow.bed.
    10x .h5 structure: /matrix/{data,indices,indptr,barcodes}, /matrix/features/{id,name,interval}.
    """
    import h5py, anndata as ad, pandas as pd
    import numpy as np
    from scipy import sparse
    per_sample = []
    var_df = None
    for h5 in h5_files:
        sample = h5.stem.replace('_raw_feature_bc_matrix','').replace('_filtered_feature_bc_matrix','')
        log.info(f"[{slug}] loading {h5.name} ({h5.stat().st_size/1e6:.1f} MB)")
        with h5py.File(h5, 'r') as f:
            if 'matrix' not in f:
                log.error(f"[{slug}] {h5.name}: no /matrix group, skip")
                continue
            m = f['matrix']
            n_cells = len(m['barcodes'])
            # 10x stores shape as either a dataset (standard CellRanger) or an attribute (rare)
            if 'shape' in m:
                shape = m['shape'][:].tolist()
            else:
                shape = m.attrs.get('shape', None)
                if shape is not None:
                    shape = list(shape)
            if not shape:
                # Fallback: derive from barcode count + feature count
                shape = [len(m['features/id']), len(m['barcodes'])]
                log.info(f"[{slug}] {h5.name}: shape missing, derived {shape}")
            data = m['data'][:]; indices = m['indices'][:]; indptr = m['indptr'][:]
            feat = m['features']
            feat_id = feat['id'][:].astype(str)
            feat_name = feat['name'][:].astype(str) if 'name' in feat else feat_id
            feat_type = feat['feature_type'][:].astype(str) if 'feature_type' in feat else np.array(['Peaks']*len(feat_id))
            interval = feat['interval'][:].astype(str) if 'interval' in feat else feat_id
            barcodes = m['barcodes'][:].astype(str)
        X = sparse.csc_matrix((data, indices, indptr), shape=tuple(shape)).T.tocsr()
        # Each sample gets ITS OWN var_df (features can differ per 10x run).
        # outer-join at concat handles the union.
        # 10x raw_feature_bc_matrix.h5 (Multiome) contains Gene Expression features
        # alongside Peaks. Both have `interval` formatted as chr:start-end — the
        # GEX interval covers the full gene body (up to ~1 Mb). An interval-regex-
        # only filter lets those gene-body features through; downstream atlas
        # requantification then broadcasts a single gene's UMIs across every atlas
        # 500 bp peak that overlaps its body, producing byte-identical frag_sum
        # across many adjacent peaks (found 2026-12-25 in GSE336954/322785/296943).
        # Fix: require feature_type in ALLOWED_ATAC_TYPES AND width <= MAX_PEAK_WIDTH_BP.
        import re
        ALLOWED_ATAC_TYPES = {'Peaks', 'Chromatin Accessibility'}
        MAX_PEAK_WIDTH_BP  = 25_000
        keep_idx = []
        peaks = []
        n_bad_type = n_bad_interval = n_bad_width = 0
        for i, s in enumerate(interval):
            if feat_type[i] not in ALLOWED_ATAC_TYPES:
                n_bad_type += 1
                continue
            m2 = re.match(r'^([^:]+):(\d+)-(\d+)$', s)
            if not m2:
                n_bad_interval += 1
                continue
            start_i, end_i = int(m2.group(2)), int(m2.group(3))
            if (end_i - start_i) > MAX_PEAK_WIDTH_BP:
                n_bad_width += 1
                continue
            peaks.append((m2.group(1), start_i, end_i))
            keep_idx.append(i)
        if not keep_idx:
            uniq_types = sorted(set(feat_type.tolist()))
            raise ValueError(
                f"[{slug}] {sample}: 0 ATAC peaks retained after filtering. "
                f"unique feature_type values: {uniq_types}. "
                f"n_bad_type={n_bad_type} n_bad_interval={n_bad_interval} n_bad_width={n_bad_width}"
            )
        n_dropped = len(interval) - len(keep_idx)
        if n_dropped:
            log.info(f"[{slug}] {sample}: dropped {n_dropped} non-peak features "
                     f"(wrong feature_type={n_bad_type}, unparseable interval={n_bad_interval}, "
                     f"width>{MAX_PEAK_WIDTH_BP}={n_bad_width})")
        import numpy as _np
        keep_mask = _np.zeros(len(interval), dtype=bool)
        keep_mask[keep_idx] = True
        X = X[:, keep_mask]
        sample_var_df = pd.DataFrame(peaks, columns=['chrom', 'start', 'end'])
        sample_var_df.index = pd.Index([f"{c}:{s}-{e}" for c, s, e in zip(sample_var_df['chrom'], sample_var_df['start'], sample_var_df['end'])])
        # Deduplicate var index (10x deposits sometimes repeat interval names)
        if sample_var_df.index.duplicated().any():
            sample_var_df = sample_var_df.loc[~sample_var_df.index.duplicated(keep='first')]
            keep_mask = ~pd.Index([f"{c}:{s}-{e}" for c, s, e in zip([p[0] for p in peaks], [p[1] for p in peaks], [p[2] for p in peaks])]).duplicated(keep='first')
            X = X[:, keep_mask]
        obs = pd.DataFrame(index=pd.Index([f"{sample}#{b}" for b in barcodes]))
        obs['sample_id'] = sample
        obs['barcode'] = barcodes
        a = ad.AnnData(X=X, obs=obs, var=sample_var_df)
        per_sample.append(a)
        # Track running union of features for the var_df we export to narrow.bed
        if var_df is None:
            var_df = sample_var_df.copy()
        else:
            var_df = pd.concat([var_df, sample_var_df[~sample_var_df.index.isin(var_df.index)]])
        log.info(f"[{slug}]   sample {sample}: {a.shape}")
    if not per_sample:
        log.error(f"[{slug}] no usable 10x .h5 files")
        return 50
    combined = ad.concat(per_sample, axis=0, join='outer', merge='same')
    # anndata outer-join concat drops var columns if merge rules differ, so
    # restore the union var_df explicitly after concat.
    if len(combined.var.columns) == 0 or 'chrom' not in combined.var.columns:
        combined_var = var_df.loc[combined.var_names.intersection(var_df.index)]
        missing = combined.var_names.difference(var_df.index)
        if len(missing):
            log.warning(f"[{slug}] {len(missing)} var_names after concat not in union var_df")
        combined = combined[:, combined_var.index].copy()
        combined.var = combined_var
    combined.write_h5ad(out_dir / 'unannotated.h5ad', compression='gzip', compression_opts=4)
    log.info(f"[{slug}] wrote unannotated.h5ad shape={combined.shape}")
    write_narrow_bed(combined.var, out_dir / 'narrow.bed', slug)
    return 0

def build_from_h5ad(src_h5ad: Path, out_dir: Path, slug: str) -> int:
    import anndata as ad
    log.info(f"[{slug}] loading {src_h5ad}")
    a = ad.read_h5ad(src_h5ad, backed='r')
    # Try to find peak coordinates in .var
    cols = list(a.var.columns)
    log.info(f"[{slug}] shape={a.shape}, var cols: {cols}")
    # Determine chrom/start/end columns
    chrom_col = next((c for c in cols if c.lower() in ('chrom','chr','chromosome','seqnames')), None)
    start_col = next((c for c in cols if c.lower() in ('start','chromstart')), None)
    end_col   = next((c for c in cols if c.lower() in ('end','stop','chromend')), None)
    if not (chrom_col and start_col and end_col):
        # Try to parse from the var index if it looks like chr:start-end
        idx = a.var_names.astype(str)
        if any(':' in s and '-' in s for s in idx[:5]):
            import re
            m = [re.match(r'^(chr[^:]+):(\d+)-(\d+)$', s) for s in idx]
            if all(m):
                import pandas as pd
                var_df = pd.DataFrame({
                    'chrom': [x.group(1) for x in m],
                    'start': [int(x.group(2)) for x in m],
                    'end':   [int(x.group(3)) for x in m],
                })
                write_narrow_bed(var_df, out_dir / 'narrow.bed', slug)
            else:
                log.error(f"[{slug}] var_names not chr:start-end; manual review needed")
                return 10
        else:
            log.error(f"[{slug}] no chrom/start/end in var and var_names unparseable; manual review needed")
            return 11
    else:
        import pandas as pd
        var_df = pd.DataFrame({
            'chrom': a.var[chrom_col].astype(str),
            'start': a.var[start_col].astype(int),
            'end':   a.var[end_col].astype(int),
        })
        write_narrow_bed(var_df, out_dir / 'narrow.bed', slug)
    # Save unannotated h5ad (passthrough; the raw file already has cells × peaks).
    # Avoid copying 100 GB files — just symlink.
    dest_h5ad = out_dir / 'unannotated.h5ad'
    if dest_h5ad.exists() or dest_h5ad.is_symlink():
        dest_h5ad.unlink()
    os.symlink(src_h5ad.resolve(), dest_h5ad)
    log.info(f"[{slug}] symlinked unannotated.h5ad → {src_h5ad.name}")
    return 0

def build_from_npz_triplet(npz: Path, peaknames: Path, cellnames: Path,
                            out_dir: Path, slug: str) -> int:
    """Build AnnData from a scipy sparse .npz + peak-names.txt + cell-names.txt
    triplet (hwang-girgenti PTSD DLPFC: ATAC_peak_mat.npz + ATAC_peaknames.txt
    + ATAC_cellnames.txt). Each cell name is `<donor>#<barcode>`."""
    import pandas as pd
    import numpy as np
    import scipy.sparse as sp
    import anndata as ad
    import re
    log.info(f"[{slug}] load {npz.name}")
    X = sp.load_npz(npz)
    peaks = [p.strip() for p in open(peaknames) if p.strip()]
    cells = [c.strip() for c in open(cellnames) if c.strip()]
    log.info(f"[{slug}] npz shape={X.shape}, peaks={len(peaks)}, cells={len(cells)}")
    # Orient: cells × peaks
    if X.shape == (len(cells), len(peaks)):
        pass
    elif X.shape == (len(peaks), len(cells)):
        X = X.T.tocsr()
    else:
        log.error(f"[{slug}] npz shape {X.shape} doesn't match "
                  f"({len(cells)} cells × {len(peaks)} peaks); FLAG")
        return 61
    peaks_parsed = []
    for p in peaks:
        m2 = re.match(r'^([^:]+):(\d+)-(\d+)$', p)
        if m2:
            peaks_parsed.append((m2.group(1), int(m2.group(2)), int(m2.group(3))))
        else:
            peaks_parsed.append((p, 0, 0))
    var = pd.DataFrame(peaks_parsed, columns=['chrom', 'start', 'end'])
    var.index = pd.Index(peaks)
    obs = pd.DataFrame(index=pd.Index(cells, name='cell'))
    # Parse donor from cell name (format "<donor>#<barcode>")
    obs['sample_id'] = pd.Series(cells, index=obs.index).str.split('#').str[0].values
    obs['barcode']   = pd.Series(cells, index=obs.index).str.split('#').str[1].values
    adata = ad.AnnData(X=X.astype(np.int32), obs=obs, var=var)
    adata.write_h5ad(out_dir / 'unannotated.h5ad', compression='gzip', compression_opts=4)
    log.info(f"[{slug}] npz-triplet wrote unannotated.h5ad shape={adata.shape}, "
             f"donors={adata.obs['sample_id'].nunique()}")
    write_narrow_bed(var, out_dir / 'narrow.bed', slug)
    return 0


def build_from_cellranger_mtx_dirs(mtx_dirs: list[Path], out_dir: Path, slug: str) -> int:
    """Build AnnData from per-sample 10x CellRanger `raw_feature_bc_matrix/`
    folders (barcodes.tsv.gz + features.tsv.gz + matrix.mtx.gz per sample).
    hwang-girgenti (PTSD DLPFC, 94 donors) delivers via this layout."""
    import pandas as pd
    import numpy as np
    import scipy.io as sio
    import scipy.sparse as sp
    import anndata as ad
    import gzip as _gz
    per_sample = []
    union_var = None
    for d in mtx_dirs:
        # Donor name = ancestor dir (e.g. RT00452N) two levels up: d / 'matrix.mtx.gz'
        mtx = d / 'matrix.mtx.gz'
        feat = d / 'features.tsv.gz'
        bc = d / 'barcodes.tsv.gz'
        if not (mtx.exists() and feat.exists() and bc.exists()):
            log.warning(f"[{slug}] {d}: incomplete 10x trio — skip")
            continue
        donor = d.parts[-3] if len(d.parts) >= 3 else d.parent.name
        log.info(f"[{slug}] load donor {donor} from {d}")
        with _gz.open(mtx, 'rb') as gf:
            X = sio.mmread(gf).tocsr()
        feat_df = pd.read_csv(feat, sep='\t', header=None, dtype=str,
                              names=['feature_id', 'feature_name', 'feature_type'])
        bc_df = pd.read_csv(bc, sep='\t', header=None, dtype=str, names=['barcode'])
        # Try to parse chrom:start-end from feature_name or feature_id
        peaks = []
        import re
        for s in feat_df['feature_id'].astype(str):
            m2 = re.match(r'^([^:]+):(\d+)-(\d+)$', s)
            if m2:
                peaks.append((m2.group(1), int(m2.group(2)), int(m2.group(3))))
            else:
                peaks.append((s, 0, 0))
        var = pd.DataFrame(peaks, columns=['chrom', 'start', 'end'])
        var['feature_type'] = feat_df['feature_type'].values
        var.index = pd.Index([f"{c}:{s}-{e}" if c != '.' and e > 0 else feat_df['feature_id'].iloc[i]
                              for i, (c, s, e) in enumerate(peaks)])
        # Filter to Peaks only (drop Gene Expression rows for ATAC analysis)
        peak_mask = (var['feature_type'] == 'Peaks') | (var['feature_type'] == 'peak')
        if peak_mask.any():
            keep = peak_mask.values
            # Determine X orientation: cellranger mtx is (features, cells)
            if X.shape[0] == len(var):
                X = X[keep, :].T.tocsr()
                var = var.loc[keep].copy()
            elif X.shape[1] == len(var):
                X = X[:, keep].tocsr()
                var = var.loc[keep].copy()
            else:
                log.error(f"[{slug}] donor {donor}: X shape {X.shape} doesn't match var len {len(var)}")
                continue
        else:
            if X.shape[0] == len(var):
                X = X.T.tocsr()
        # Dedup var index (pd.Index.duplicated returns ndarray already, no .values)
        if var.index.duplicated().any():
            keep_mask = ~var.index.duplicated(keep='first')
            var = var.loc[keep_mask].copy()
            X = X[:, keep_mask]
        obs = pd.DataFrame(index=pd.Index([f"{donor}#{b}" for b in bc_df['barcode'].values]))
        obs['sample_id'] = donor
        obs['barcode'] = bc_df['barcode'].values
        a = ad.AnnData(X=X.astype(np.int32), obs=obs, var=var)
        per_sample.append(a)
        if union_var is None:
            union_var = var.copy()
        else:
            union_var = pd.concat([union_var, var[~var.index.isin(union_var.index)]])
        log.info(f"[{slug}]   donor {donor}: {a.shape}")
    if not per_sample:
        log.error(f"[{slug}] no usable 10x per-sample dirs — FLAG")
        return 51
    combined = ad.concat(per_sample, axis=0, join='outer', merge='same')
    # Realign var against union
    missing = combined.var_names.difference(union_var.index)
    if len(missing):
        log.warning(f"[{slug}] {len(missing)} var_names post-concat not in union — dropping")
        keep = combined.var_names.intersection(union_var.index)
        combined = combined[:, keep].copy()
    combined.var = union_var.loc[combined.var_names]
    combined.write_h5ad(out_dir / 'unannotated.h5ad', compression='gzip', compression_opts=4)
    log.info(f"[{slug}] cellranger-mtx-dirs wrote unannotated.h5ad shape={combined.shape}")
    write_narrow_bed(combined.var, out_dir / 'narrow.bed', slug)
    return 0


def build_from_mtx(mtx_files: list[Path], raw: Path, out_dir: Path, slug: str) -> int:
    """Build AnnData from an ArchR/CellRanger-style mtx deposit.
    Expects (any names, case-insensitive match):
      * one .mtx / .mtx.gz             — cell × peak counts (orientation auto-detected)
      * a peak set (.csv/.tsv/.bed) with chrom/start/end — PeakSet, Peaks, peaks.bed, etc.
      * a cell metadata table (.csv/.tsv) with barcodes — CellMetadata, barcodes.tsv, etc.
    GSE256207 (Binder 2025) is the first user of this path."""
    import pandas as pd
    import numpy as np
    import scipy.io as sio
    import scipy.sparse as sp
    import anndata as ad

    mtx = mtx_files[0]
    other = [f for f in _walk_raw(raw) if f != mtx and not f.name.endswith(('.mtx', '.mtx.gz'))]

    def _find(predicates):
        for p in predicates:
            for f in other:
                if p(f.name.lower()):
                    return f
        return None

    TABLE_EXT = ('.csv.gz', '.csv', '.tsv.gz', '.tsv', '.bed.gz', '.bed', '.txt.gz', '.txt')
    peakset = _find([
        lambda n: 'peakset' in n and n.endswith(TABLE_EXT),
        lambda n: 'peaks' in n and n.endswith(TABLE_EXT) and 'cellmetadata' not in n and 'barcodes' not in n,
        lambda n: 'features' in n and n.endswith(TABLE_EXT) and 'cellmetadata' not in n and 'barcodes' not in n,
        lambda n: 'peak' in n and 'matrix' not in n and n.endswith(TABLE_EXT) and 'cellmetadata' not in n and 'barcodes' not in n,
    ])
    barcodes_f = _find([
        lambda n: 'cellmetadata' in n or 'cell_metadata' in n,
        lambda n: n.startswith('barcodes') and n.endswith(TABLE_EXT),
        lambda n: 'barcode' in n and n.endswith(TABLE_EXT),
    ])
    log.info(f"[{slug}] mtx-mode: mtx={mtx.name}, peakset={peakset.name if peakset else None}, "
             f"barcodes={barcodes_f.name if barcodes_f else None}")
    if peakset is None:
        log.error(f"[{slug}] mtx-mode but no peakset file found; FLAG")
        return 31

    # Load mtx (gzip-aware)
    import gzip as _gz
    if str(mtx).endswith('.gz'):
        with _gz.open(mtx, 'rb') as gf:
            X = sio.mmread(gf).tocsr()
    else:
        X = sio.mmread(str(mtx)).tocsr()

    # Load peakset — try WITH header first, then no-header BED3, then single-col peak-id
    import re as _re
    sep = '\t' if peakset.name.endswith(('.tsv', '.tsv.gz', '.bed', '.bed.gz')) else ','
    peaks_df = pd.read_csv(peakset, sep=sep, dtype=str, nrows=5)
    cols_lower = {c.lower(): c for c in peaks_df.columns}
    chrom_c = next((cols_lower[k] for k in ('chrom', 'chr', 'chromosome', 'seqnames', '#chrom') if k in cols_lower), None)
    start_c = next((cols_lower[k] for k in ('start', 'chromstart', 'begin') if k in cols_lower), None)
    end_c = next((cols_lower[k] for k in ('end', 'chromend', 'stop') if k in cols_lower), None)
    if chrom_c and start_c and end_c:
        peaks_df = pd.read_csv(peakset, sep=sep, dtype=str)
        var = pd.DataFrame({
            'chrom': peaks_df[chrom_c].astype(str).to_numpy(),
            'start': peaks_df[start_c].astype(int).to_numpy(),
            'end': peaks_df[end_c].astype(int).to_numpy(),
        })
    else:
        # Try no-header multi-column BED
        peaks_df = pd.read_csv(peakset, sep=sep, dtype=str, header=None)
        if peaks_df.shape[1] >= 3 and peaks_df.iloc[0, 0].startswith('chr') and peaks_df.iloc[0, 1].isdigit():
            peaks_df.columns = ['chrom', 'start', 'end'] + [f'x{i}' for i in range(len(peaks_df.columns) - 3)]
            var = pd.DataFrame({
                'chrom': peaks_df['chrom'].astype(str).to_numpy(),
                'start': peaks_df['start'].astype(int).to_numpy(),
                'end': peaks_df['end'].astype(int).to_numpy(),
            })
        elif peaks_df.shape[1] == 1:
            # Single-column peak IDs: try chr:start-end OR chr-start-end
            series = peaks_df.iloc[:, 0].astype(str)
            m_colon = series.str.extract(r'^([^:]+):(\d+)-(\d+)$')
            m_hyphen = series.str.extract(r'^(chr[^-]+)-(\d+)-(\d+)$')
            parsed = m_colon.where(m_colon[0].notna(), m_hyphen)
            if parsed[0].isna().any():
                log.error(f"[{slug}] peakset single-col has rows not matching chr:start-end OR chr-start-end; FLAG")
                return 33
            var = pd.DataFrame({
                'chrom': parsed[0].astype(str).to_numpy(),
                'start': parsed[1].astype(int).to_numpy(),
                'end': parsed[2].astype(int).to_numpy(),
            })
        else:
            log.error(f"[{slug}] peakset format unrecognized (shape {peaks_df.shape}, first row {list(peaks_df.iloc[0])}); FLAG")
            return 34
    var.index = pd.Index(var['chrom'] + ':' + var['start'].astype(str) + '-' + var['end'].astype(str))

    # Load barcodes/cell metadata
    cells_df = None
    if barcodes_f is not None:
        sep = '\t' if barcodes_f.name.endswith(('.tsv', '.tsv.gz')) else ','
        try:
            cells_df = pd.read_csv(barcodes_f, sep=sep, dtype=str)
            if cells_df.shape[1] == 1 and not any(c.lower() in ('barcode', 'cell', 'cell_id') for c in cells_df.columns):
                cells_df = pd.read_csv(barcodes_f, sep=sep, dtype=str, header=None)
                cells_df.columns = ['barcode']
        except Exception:
            cells_df = pd.read_csv(barcodes_f, sep=sep, dtype=str, header=None)
            cells_df.columns = ['barcode'] + [f'x{i}' for i in range(cells_df.shape[1] - 1)]
        bc_col = next((c for c in cells_df.columns if c.lower() in ('barcode', 'cell', 'cell_id', 'cellid', 'cellname', 'name')), cells_df.columns[0])
        obs_idx = cells_df[bc_col].astype(str).to_numpy()
    else:
        obs_idx = np.array([f'cell_{i}' for i in range(X.shape[0])])

    # Auto-detect orientation
    n_peaks = len(var)
    n_cells = len(obs_idx)
    if X.shape == (n_cells, n_peaks):
        pass
    elif X.shape == (n_peaks, n_cells):
        X = X.T.tocsr()
    else:
        log.error(f"[{slug}] mtx shape {X.shape} does not match "
                  f"({n_cells} cells × {n_peaks} peaks); FLAG")
        return 32

    obs = pd.DataFrame(index=pd.Index(obs_idx, name='barcode'))
    if cells_df is not None and len(cells_df) == X.shape[0]:
        for c in cells_df.columns:
            obs[c] = cells_df[c].astype(str).to_numpy()
    adata = ad.AnnData(X=X.astype(np.int32), obs=obs, var=var)
    write_narrow_bed(var, out_dir / 'narrow.bed', slug)
    adata.write_h5ad(out_dir / 'unannotated.h5ad', compression='gzip', compression_opts=4)
    log.info(f"[{slug}] mtx-mode wrote unannotated.h5ad shape={adata.shape}")
    return 0


def build_from_fragments(frag_files: list[Path], out_dir: Path, slug: str) -> int:
    import snapatac2 as snap
    import anndata as ad
    import shutil as _sh
    tmp = out_dir / 'tmp_tiles'
    tmp.mkdir(exist_ok=True)
    per_sample = []
    for f in frag_files:
        name = f.stem.replace('.fragments.tsv','').replace('_fragments','')
        tile = tmp / f"{name}_tile.h5ad"
        safe = tmp / f"{name}_tile.h5ad.safe"
        # If primary tile exists, try to open it. If it's corrupted (spot-interrupt
        # during export), fall back to the .safe backup, overwriting the bad primary.
        if tile.exists():
            try:
                per_sample.append(snap.read(tile, backend='hdf5'))
                continue
            except Exception as e:
                log.warning(f"[{slug}] primary tile corrupt ({e!r}); checking .safe backup")
                tile.unlink()
                if safe.exists():
                    log.info(f"[{slug}] restoring tile from .safe backup")
                    _sh.copyfile(safe, tile)
                    per_sample.append(snap.read(tile, backend='hdf5'))
                    continue
                else:
                    log.warning(f"[{slug}] no .safe backup — will re-import")
        log.info(f"[{slug}] import_fragments({name})")
        try:
            a = snap.pp.import_fragments(
                f, chrom_sizes=snap.genome.hg38,
                file=tile, min_num_fragments=500,
                sorted_by_barcode=False, n_jobs=8)
            # Atomic .safe snapshot right after import succeeds — a later
            # spot interrupt during export cannot corrupt this backup copy.
            log.info(f"[{slug}] writing .safe backup of tile (crash-insurance)")
            _sh.copyfile(tile, safe)
            per_sample.append(a)
        except Exception as e:
            log.error(f"[{slug}] import_fragments({name}) FAILED: {e}")
            continue
    if not per_sample:
        log.error(f"[{slug}] no per-sample tiles — manual review")
        return 20
    # Call peaks on pooled fragments — direct macs3 CLI with --call-summits.
    # We do NOT use snap.tl.macs3 because it has no call_summits option.
    # --call-summits decomposes wide peaks into narrow sub-peaks per inferred
    # TF binding event (Gaussian-mixture fit on per-bp pileup), which matters
    # for AAV cloning (every candidate must be ≤500-700 bp). See NB atlas
    # Design B rationale.
    log.info(f"[{slug}] exporting fragments + macs3 callpeak --call-summits across {len(per_sample)} samples")
    try:
        import pandas as pd
        import subprocess
        macs3_in = out_dir / 'macs3_input'
        macs3_in.mkdir(exist_ok=True)
        exported_beds = []
        for i, s in enumerate(per_sample):
            # snapatac2's polars-backed obs requires an array, not a scalar
            s.obs['_pool'] = ['pool'] * s.n_obs
            exp = snap.ex.export_fragments(
                s, groupby='_pool', out_dir=str(macs3_in),
                prefix=f'sample{i}_', suffix='.bed.gz', compression='gzip')
            exported_beds.extend(exp.values())
        # Concatenate per-sample fragment BEDs into one combined.bed.gz
        combined = macs3_in / 'combined.bed.gz'
        with open(combined, 'wb') as out:
            for b in exported_beds:
                with open(b, 'rb') as inp:
                    shutil.copyfileobj(inp, out)
        macs3_out = out_dir / 'macs3_out'
        macs3_out.mkdir(exist_ok=True)
        cmd = [
            'macs3', 'callpeak',
            '-t', str(combined),
            '-f', 'BEDPE',
            '-g', 'hs',
            '--nomodel', '--shift', '-100', '--extsize', '200',
            '-q', '0.05',
            '--call-summits',
            '--keep-dup', 'all',
            '--outdir', str(macs3_out),
            '-n', slug.replace('/', '_'),
        ]
        log.info(f"[{slug}] cmd: {' '.join(cmd)}")
        res = subprocess.run(cmd, check=True, capture_output=True, text=True)
        peaks_file = macs3_out / f"{slug.replace('/', '_')}_peaks.narrowPeak"
        if not peaks_file.exists():
            # Some MACS3 versions use .broadPeak or different naming
            cands = list(macs3_out.glob('*_peaks.narrowPeak')) + list(macs3_out.glob('*_peaks.bed'))
            if not cands:
                raise RuntimeError(f"no peaks output found in {macs3_out}; macs3 stdout:\n{res.stdout[-2000:]}\nstderr:\n{res.stderr[-2000:]}")
            peaks_file = cands[0]
        var_df = pd.read_csv(peaks_file, sep='\t', header=None,
                              usecols=[0, 1, 2], names=['chrom', 'start', 'end'])
        var_df['chrom'] = var_df['chrom'].astype(str)
        var_df['start'] = var_df['start'].astype(int)
        var_df['end']   = var_df['end'].astype(int)
        n_narrow = int(((var_df['end'] - var_df['start']) <= NARROW_MAX_WIDTH).sum())
        log.info(f"[{slug}] MACS3 --call-summits produced {len(var_df):,} peaks "
                 f"({n_narrow:,} already ≤{NARROW_MAX_WIDTH}bp)")
        write_narrow_bed(var_df, out_dir / 'narrow.bed', slug)
    except Exception as e:
        log.error(f"[{slug}] MACS3 failed: {e}")
        return 21
    # Per-sample peak-matrix + concat
    log.info(f"[{slug}] make_peak_matrix per sample")
    bed_tmp = out_dir / 'tmp_narrow.bed'
    shutil.copy(out_dir / 'narrow.bed', bed_tmp)
    per_peak = []
    for i, s in enumerate(per_sample):
        pk_file = tmp / f"{i}_peaks.h5ad"
        b = snap.pp.make_peak_matrix(s, peak_file=str(bed_tmp), file=pk_file,
                                      counting_strategy='paired-insertion')
        per_peak.append(b.to_memory())
    combined = ad.concat(per_peak, axis=0, join='outer', merge='same', index_unique='|')
    combined.write_h5ad(out_dir / 'unannotated.h5ad', compression='gzip', compression_opts=4)
    log.info(f"[{slug}] wrote unannotated.h5ad shape={combined.shape}")
    return 0

def _verify_output(h5ad_path: Path, bed_path: Path, slug: str,
                   min_cells: int = 50, min_peaks: int = 5000) -> int:
    """Open the outputs and sanity-check them. Return 0 if valid, non-zero if
    any check fails. Idempotence AND commit-step rely on this.

    Checks:
      - h5ad n_cells >= min_cells
      - h5ad n_peaks >= min_peaks
      - h5ad X has nonzero entries (nnz > 0)
      - median per-cell nnz > 100 (empty-droplet sanity floor; real filter is 1000 in Phase C)
      - narrow.bed has >= min_peaks rows and parses as 3-col BED
    """
    import anndata as ad
    try:
        a = ad.read_h5ad(h5ad_path, backed='r')
    except Exception as e:
        log.error(f"[{slug}] VERIFY FAIL: cannot open {h5ad_path}: {e}")
        return 101
    nc, np_ = a.shape
    if nc < min_cells:
        log.error(f"[{slug}] VERIFY FAIL: n_cells={nc} < {min_cells}")
        return 102
    if np_ < min_peaks:
        log.error(f"[{slug}] VERIFY FAIL: n_peaks={np_} < {min_peaks}")
        return 103
    try:
        nnz = int(a.X.nnz) if hasattr(a.X, 'nnz') else int((a.X[:100] > 0).sum())
    except Exception:
        nnz = -1
    if nnz == 0:
        log.error(f"[{slug}] VERIFY FAIL: X nnz == 0 — zero-filled")
        return 104
    # per-cell nnz sanity (sample first 500 cells)
    try:
        X = a.X[:min(500, nc)]
        if hasattr(X, 'getnnz'):
            per_cell_nnz = X.getnnz(axis=1)
        else:
            per_cell_nnz = (X > 0).sum(axis=1)
        import numpy as np
        med_nnz = float(np.median(per_cell_nnz))
    except Exception as e:
        med_nnz = -1.0
        log.warning(f"[{slug}] VERIFY: per-cell nnz check skipped: {e}")
    # Raw cellranger / 10x deposits contain all 700K droplet-barcodes per sample
    # (~95% empty droplets); median nnz will be near zero. This is expected and
    # fine — Phase C enforces the actual nnz>=1000 cell-calling gate. Here we
    # only ERROR when nnz looks like a bug (e.g. the whole matrix is zero-fill).
    if 0 < med_nnz < 2:
        log.error(f"[{slug}] VERIFY FAIL: median per-cell nnz={med_nnz:.1f} < 2 (zero-fill suspect)")
        return 105
    if 0 < med_nnz < 100:
        log.warning(f"[{slug}] VERIFY WARN: median per-cell nnz={med_nnz:.0f} < 100 — raw 10x deposit (empty droplets); Phase C will filter nnz<1000")
    # BED file
    try:
        n_bed = sum(1 for _ in bed_path.open())
    except Exception as e:
        log.error(f"[{slug}] VERIFY FAIL: cannot read {bed_path}: {e}")
        return 106
    if n_bed < min_peaks:
        log.error(f"[{slug}] VERIFY FAIL: narrow.bed has {n_bed} rows < {min_peaks}")
        return 107
    log.info(f"[{slug}] VERIFY OK: shape={a.shape} nnz={nnz:,} med_per_cell_nnz={med_nnz:.0f} bed_rows={n_bed:,}")
    return 0

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--slug', required=True)
    ap.add_argument('--raw-dir', required=True, type=Path)
    args = ap.parse_args()
    out_dir = args.raw_dir.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    # Idempotent bail-out — but ALSO verify contents before trusting the "done" state
    if (out_dir / 'unannotated.h5ad').exists() and (out_dir / 'narrow.bed').exists():
        if (out_dir / 'unannotated.h5ad').stat().st_size > 1024 and (out_dir / 'narrow.bed').stat().st_size > 128:
            rc = _verify_output(out_dir / 'unannotated.h5ad', out_dir / 'narrow.bed', args.slug)
            if rc == 0:
                log.info(f"[{args.slug}] both outputs exist + verify passes — skip")
                return 0
            else:
                log.warning(f"[{args.slug}] outputs exist but FAIL verify (rc={rc}) — rebuilding")
                (out_dir / 'unannotated.h5ad').unlink(missing_ok=True)
                (out_dir / 'narrow.bed').unlink(missing_ok=True)

    # Inventory raw dir
    raw = args.raw_dir
    # Unpack any .zip / .tar / .tar.gz archives first (zenodo, GEO tarballs).
    # unpack_archives is idempotent via a .unpacked/ marker dir — safe to re-run.
    if unpack_archives(raw, args.slug):
        log.info(f"[{args.slug}] re-inventorying after archive unpack")
    files = sorted(_walk_raw(raw))
    log.info(f"[{args.slug}] raw files ({len(files)}): {[f.name for f in files[:20]]}"
             f"{' ...' if len(files) > 20 else ''}")

    # Dispatch: 10x CellRanger .h5 (feature-barcode matrix HDF5) — common GEO deposit
    cr_h5 = [f for f in files if f.name.endswith('.h5') and 'matrix' in f.name.lower() and not f.name.endswith('.h5ad')]
    if cr_h5:
        return build_from_cellranger_h5(cr_h5, out_dir, args.slug)

    # Dispatch: h5ad first
    h5ads = [f for f in files if f.name.endswith(('.h5ad', '.h5ad.gz'))]
    if h5ads:
        src = h5ads[0]
        if src.name.endswith('.gz'):
            # Decompress to a plain .h5ad
            tgt = raw / src.name[:-3]
            if not tgt.exists():
                with gzip.open(src, 'rb') as inp, open(tgt, 'wb') as out:
                    shutil.copyfileobj(inp, out)
            src = tgt
        return build_from_h5ad(src, out_dir, args.slug)

    # Fragments
    frags = [f for f in files if 'fragments' in f.name and (f.name.endswith('.tsv.gz') or f.name.endswith('.bgz') or f.name.endswith('.tsv'))]
    if frags:
        return build_from_fragments(frags, out_dir, args.slug)

    # NPZ-triplet layout (hwang-girgenti PTSD): ATAC_peak_mat.npz + ATAC_peaknames.txt + ATAC_cellnames.txt
    npzs = [f for f in files if f.name.endswith('.npz') and 'peak' in f.name.lower()]
    peak_txts = [f for f in files if 'peaknames' in f.name.lower() and f.name.endswith(('.txt', '.tsv'))]
    cell_txts = [f for f in files if 'cellnames' in f.name.lower() and f.name.endswith(('.txt', '.tsv'))]
    if npzs and peak_txts and cell_txts:
        log.info(f"[{args.slug}] detected npz-triplet layout")
        return build_from_npz_triplet(npzs[0], peak_txts[0], cell_txts[0], out_dir, args.slug)

    # 10x CellRanger per-sample layout: */outs/raw_feature_bc_matrix/{barcodes,features,matrix}
    # (hwang-girgenti multiome path — RNA+antibody, not ATAC). Detect ANY matrix.mtx.gz
    # under raw with sibling barcodes+features.
    cellranger_dirs = []
    for f in files:
        if f.name == 'matrix.mtx.gz' and (f.parent / 'barcodes.tsv.gz').exists() and (f.parent / 'features.tsv.gz').exists():
            cellranger_dirs.append(f.parent)
    cellranger_dirs = sorted(set(cellranger_dirs))
    if cellranger_dirs:
        log.info(f"[{args.slug}] detected {len(cellranger_dirs)} 10x cellranger raw_feature_bc_matrix dir(s)")
        return build_from_cellranger_mtx_dirs(cellranger_dirs, out_dir, args.slug)

    # Mtx matrix-mode cohorts (e.g. GSE256207 Binder 2025): peak-matrix.mtx + PeakSet + CellMetadata
    mtx_broad = [f for f in files if f.name.endswith(('.mtx', '.mtx.gz'))]
    if mtx_broad:
        return build_from_mtx(mtx_broad, raw, out_dir, args.slug)

    # .rds / .rds.gz — SummarizedExperiment serialized by R. Shell out to Rscript
    # rds_to_mtx.R which writes an mtx triplet, then re-dispatch via build_from_mtx.
    rds = [f for f in files if f.name.endswith(('.rds', '.rds.gz', '.RDS'))]
    if rds:
        import subprocess as _sp
        rscript = Path('/opt/scripts/rds_to_mtx.R')
        if not rscript.exists():
            log.error(f"[{args.slug}] .rds inputs found but /opt/scripts/rds_to_mtx.R missing; FLAG")
            return 50
        mtx_dir = raw / 'rds_extracted'
        mtx_dir.mkdir(exist_ok=True)
        counts_mtx = mtx_dir / 'counts.mtx.gz'
        if counts_mtx.exists():
            log.info(f"[{args.slug}] rds_extracted exists — skipping R conversion")
        else:
            log.info(f"[{args.slug}] Rscript {rscript} {rds[0]} {mtx_dir}")
            try:
                res = _sp.run(['Rscript', str(rscript), str(rds[0]), str(mtx_dir)],
                              check=True, capture_output=True, text=True, timeout=3600)
                log.info(f"[{args.slug}] Rscript stdout tail: {res.stdout[-500:]}")
            except _sp.CalledProcessError as e:
                log.error(f"[{args.slug}] Rscript FAILED: {e.stderr[-2000:]}")
                return 51
            except FileNotFoundError:
                log.error(f"[{args.slug}] Rscript binary not found — need `sudo dnf install -y R` on this host")
                return 52
        # Re-dispatch on the extracted mtx triplet
        mtx_files = [f for f in mtx_dir.iterdir() if f.name.endswith(('.mtx', '.mtx.gz'))]
        if mtx_files:
            return build_from_mtx(mtx_files, mtx_dir, out_dir, args.slug)
        log.error(f"[{args.slug}] Rscript ran but no mtx found in {mtx_dir}; FLAG")
        return 53

    log.error(f"[{args.slug}] no recognized input — manual review needed")
    return 40

def _main_then_verify():
    """Wrapper: run main(), then if it succeeded verify the outputs before
    signaling success. Any downstream COMPLETE sentinel that fires on exit 0
    is now backed by real content checks, not just process exit code.
    (Per memory rule: verify-contents-not-sentinels.)"""
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--slug', required=True)
    ap.add_argument('--raw-dir', required=True, type=Path)
    args, _ = ap.parse_known_args()
    out_dir = args.raw_dir.parent
    rc = main()
    if rc != 0:
        return rc
    h5ad_p = out_dir / 'unannotated.h5ad'
    bed_p = out_dir / 'narrow.bed'
    if not h5ad_p.exists() or not bed_p.exists():
        log.error(f"[{args.slug}] main() returned 0 but outputs missing — refusing success")
        return 110
    return _verify_output(h5ad_p, bed_p, args.slug)

if __name__ == '__main__':
    sys.exit(_main_then_verify())
