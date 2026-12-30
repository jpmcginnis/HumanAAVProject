#!/usr/bin/env python3.11
"""phase_B_build_union.py — two modes.

Mode `extract_var`: open an annotated h5ad (backed='r'), pull chrom/start/end
from .var (or parse from var_names if they look like chr:start-end), apply the
Design-B narrow+wide-center split (narrow = width ≤ NARROW_MAX_BP as-is;
wide = center ± WIDE_CENTER_BP/2), emit a BED3 for that cohort.

Mode `union`: ingest every *.bed in --source-dir, concatenate, sort, run
bedtools merge, emit:
  --out-bed      narrow_union_v2.1.bed  (BED3, sorted, merged)
  --out-manifest cohort_manifest.tsv    (cohort_slug, n_source_peaks,
                                         n_narrow, n_wide_centered,
                                         contributes_to_union)

Design B constants:
  NARROW_MAX_BP      = 1000   # width ≤ 1000 bp → narrow (as-is)
  WIDE_CENTER_BP     = 500    # width >  1000 bp → center ± 250 bp
"""
from __future__ import annotations
import argparse
import logging
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger("phase_B")
logging.basicConfig(level=logging.INFO, format='[%(asctime)s] %(message)s', datefmt='%H:%M:%S')

NARROW_MAX_BP = 1000
WIDE_CENTER_BP = 500

PEAK_RE = re.compile(r'^(chr[^:]+|GL[^:]+|KI[^:]+|chrMT|chrM):(\d+)-(\d+)$')

def _narrow_wide_split(var_df: pd.DataFrame) -> tuple[pd.DataFrame, int, int]:
    """Apply Design-B narrow+wide-center split to a var-style DataFrame
    (chrom/start/end). Returns (bed_df, n_narrow, n_wide_centered)."""
    chrom = var_df['chrom'].astype(str).to_numpy()
    start = var_df['start'].astype(np.int64).to_numpy()
    end   = var_df['end'].astype(np.int64).to_numpy()
    width = end - start
    narrow_mask = width <= NARROW_MAX_BP
    wide_mask = ~narrow_mask
    n_narrow = int(narrow_mask.sum())
    n_wide = int(wide_mask.sum())
    half = WIDE_CENTER_BP // 2
    wc_start = np.maximum((start[wide_mask] + end[wide_mask]) // 2 - half, 0)
    wc_end   = wc_start + WIDE_CENTER_BP
    out_chrom = np.concatenate([chrom[narrow_mask], chrom[wide_mask]])
    out_start = np.concatenate([start[narrow_mask], wc_start])
    out_end   = np.concatenate([end[narrow_mask],   wc_end])
    return pd.DataFrame({'chrom': out_chrom, 'start': out_start, 'end': out_end}), n_narrow, n_wide

def _var_df_from_h5ad(h5ad_path: Path) -> pd.DataFrame:
    """Return a DataFrame with chrom/start/end from an h5ad's .var. Tries
    column lookup first, falls back to parsing var_names."""
    import anndata as ad
    a = ad.read_h5ad(h5ad_path, backed='r')
    try:
        cols = list(a.var.columns)
        chrom_col = next((c for c in cols if c.lower() in ('chrom','chr','chromosome','seqnames')), None)
        start_col = next((c for c in cols if c.lower() in ('start','chromstart')), None)
        end_col   = next((c for c in cols if c.lower() in ('end','stop','chromend')), None)
        if chrom_col and start_col and end_col:
            df = pd.DataFrame({
                'chrom': a.var[chrom_col].astype(str),
                'start': a.var[start_col].astype(int),
                'end':   a.var[end_col].astype(int),
            })
            return df
        # Fallback: parse var_names
        idx = a.var_names.astype(str)
        m = [PEAK_RE.match(s) for s in idx]
        if all(m):
            return pd.DataFrame({
                'chrom': [x.group(1) for x in m],
                'start': [int(x.group(2)) for x in m],
                'end':   [int(x.group(3)) for x in m],
            })
        raise RuntimeError(f"no chrom/start/end in .var or parseable var_names for {h5ad_path}")
    finally:
        try:
            a.file.close()
        except Exception:
            pass

def extract_var(slug: str, h5ad: Path, out: Path) -> int:
    log.info(f"[{slug}] extracting var from {h5ad.name}")
    var_df = _var_df_from_h5ad(h5ad)
    bed_df, n_narrow, n_wide = _narrow_wide_split(var_df)
    bed_df.to_csv(out, sep='\t', header=False, index=False)
    log.info(f"[{slug}] wrote {len(bed_df):,} rows ({n_narrow:,} narrow + {n_wide:,} wide-centered)")
    return 0

def union(source_dir: Path, out_bed: Path, out_manifest: Path) -> int:
    source_dir = Path(source_dir)
    beds = sorted(source_dir.glob('*.bed'))
    if not beds:
        log.error(f"no .bed files under {source_dir}")
        return 2
    manifest_rows = []
    all_rows = []
    for b in beds:
        slug = b.stem
        try:
            df = pd.read_csv(b, sep='\t', header=None, usecols=[0,1,2],
                             names=['chrom','start','end'])
        except Exception as e:
            log.warning(f"[{slug}] read failed: {e}")
            manifest_rows.append({'cohort_slug': slug, 'n_source_peaks': 0,
                                  'n_narrow': 0, 'n_wide_centered': 0,
                                  'contributes_to_union': False, 'note': f'read-failed: {e}'})
            continue
        # Re-apply the split in case the input bed is a raw var dump (not
        # already split by phase A). For Phase A beds the split was already
        # applied and most peaks fall in the narrow bucket; this is a no-op.
        split_df, n_narrow, n_wide = _narrow_wide_split(df)
        contributes = len(split_df) > 0
        manifest_rows.append({
            'cohort_slug': slug,
            'n_source_peaks': len(df),
            'n_narrow': n_narrow,
            'n_wide_centered': n_wide,
            'contributes_to_union': contributes,
            'note': '',
        })
        all_rows.append(split_df)
        log.info(f"[{slug}] {len(df):,} source → {n_narrow:,} narrow + {n_wide:,} wide-centered")
    if not all_rows:
        log.error("no usable source BEDs")
        return 3
    concat = pd.concat(all_rows, ignore_index=True)
    # Drop any non-standard chromosomes (keep chr1..22, chrX, chrY, chrM; drop alt contigs)
    keep_chroms = set([f'chr{i}' for i in list(range(1,23)) + ['X','Y','M']])
    pre = len(concat)
    concat = concat[concat['chrom'].isin(keep_chroms)].reset_index(drop=True)
    log.info(f"dropped {pre - len(concat):,} non-standard-chrom rows; kept {len(concat):,}")
    # Write unsorted temp, sort+merge via bedtools
    tmp = out_bed.parent / 'tmp_concat.bed'
    out_bed.parent.mkdir(parents=True, exist_ok=True)
    concat.to_csv(tmp, sep='\t', header=False, index=False)
    sorted_tmp = out_bed.parent / 'tmp_sorted.bed'
    subprocess.run(['sort','-k1,1','-k2,2n','-S','4G','-o',str(sorted_tmp), str(tmp)], check=True)
    # bedtools merge; -d 0 to only merge overlapping (not adjacent)
    with open(out_bed, 'w') as f:
        subprocess.run(['bedtools','merge','-i',str(sorted_tmp),'-d','0'], check=True, stdout=f)
    tmp.unlink()
    sorted_tmp.unlink()
    log.info(f"union: {sum(1 for _ in open(out_bed)):,} merged peaks → {out_bed}")
    pd.DataFrame(manifest_rows).to_csv(out_manifest, sep='\t', index=False)
    log.info(f"manifest: {out_manifest}")
    return 0

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', required=True, choices=['extract_var','union'])
    ap.add_argument('--slug'); ap.add_argument('--h5ad', type=Path); ap.add_argument('--out', type=Path)
    ap.add_argument('--source-dir', type=Path)
    ap.add_argument('--out-bed', type=Path); ap.add_argument('--out-manifest', type=Path)
    args = ap.parse_args()
    if args.mode == 'extract_var':
        if not (args.slug and args.h5ad and args.out):
            log.error('extract_var requires --slug --h5ad --out'); return 1
        return extract_var(args.slug, args.h5ad, args.out)
    if args.mode == 'union':
        if not (args.source_dir and args.out_bed and args.out_manifest):
            log.error('union requires --source-dir --out-bed --out-manifest'); return 1
        return union(args.source_dir, args.out_bed, args.out_manifest)
    return 1

if __name__ == '__main__':
    sys.exit(main())
