#!/usr/bin/env python3.11
"""phase_G_integrate.py — concat every Phase C requantified cohort h5ad into
one atlas h5ad with uniform obs columns + build peak_x_study_any_width.

Inputs (per cohort, from Phase C output in each cohort dir):
  /data/cohorts/<slug>/unannotated_requantified.h5ad    — cells × union_peaks
  /data/cohorts/<slug>/narrow.bed                       — per-cohort BED

Or if Phase C writes differently-named outputs, enumerate what's actually there.

Required obs columns in each input h5ad (after Phase A2 annotate + D/E):
  pathology_class, sample_source, major_class_catlas, major_class_cosine,
  sample_id, quantification_mode

Output:
  integrated.h5ad                     — concat of all cohorts, same var axis
  peak_x_study_any_width.parquet      — binary matrix: for each union peak,
                                        which studies CALLED it (regardless of
                                        whether their cells have counts here)
"""
from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

log = logging.getLogger("phase_G")
logging.basicConfig(level=logging.INFO, format='[%(asctime)s] %(message)s', datefmt='%H:%M:%S')

REQUIRED_OBS_COLS = (
    'pathology_class', 'sample_source',
    'major_class_catlas', 'major_class_cosine',
    'sample_id',
)


def _find_cohort_h5ads(cohorts_dir: Path) -> list[Path]:
    hits = []
    for d in sorted(cohorts_dir.iterdir()):
        if not d.is_dir():
            continue
        if d.name.startswith('_'):
            continue  # skip _union etc.
        # Prefer Phase C requantified output if present, else the Phase A unannotated
        req = d / 'unannotated_requantified.h5ad'
        raw = d / 'unannotated.h5ad'
        if req.exists():
            hits.append(req)
        elif raw.exists():
            log.warning(f"{d.name}: using Phase A unannotated.h5ad (no Phase C requant output found)")
            hits.append(raw)
    return hits


def build_peak_x_study(cohorts_dir: Path, union_bed: Path) -> pd.DataFrame:
    """For each union peak, indicate which cohorts CALLED a peak overlapping it
    in their own narrow.bed. Binary matrix: peak_id × study."""
    union = pd.read_csv(union_bed, sep='\t', header=None, usecols=[0,1,2],
                        names=['chrom','start','end'])
    union['peak_id'] = union['chrom'] + ':' + union['start'].astype(str) + '-' + union['end'].astype(str)
    n = len(union)
    data = {'peak_id': union['peak_id'].values}
    for d in sorted(cohorts_dir.iterdir()):
        if not d.is_dir() or d.name.startswith('_'):
            continue
        bed_p = d / 'narrow.bed'
        if not bed_p.exists():
            log.warning(f"{d.name}: no narrow.bed — skipping study column")
            continue
        try:
            cohort_bed = pd.read_csv(bed_p, sep='\t', header=None, usecols=[0,1,2],
                                     names=['chrom','start','end'])
        except Exception as e:
            log.warning(f"{d.name}: failed to read narrow.bed: {e}")
            continue
        # Build set of peak coords for this cohort
        called = set(
            f"{c}:{s}-{e}" for c,s,e in zip(
                cohort_bed['chrom'], cohort_bed['start'], cohort_bed['end']
            )
        )
        in_union = np.array([pid in called for pid in union['peak_id']], dtype=bool)
        data[d.name] = in_union
    return pd.DataFrame(data)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohorts-dir', required=True, type=Path)
    ap.add_argument('--union-bed', required=True, type=Path)
    ap.add_argument('--out-h5ad', required=True, type=Path)
    ap.add_argument('--out-peak-study', required=True, type=Path)
    ap.add_argument('--s3-prefix', default=None,
                    help='S3 prefix for provenance (stored in uns)')
    args = ap.parse_args()

    log.info("=== Phase G: integrate ===")
    hits = _find_cohort_h5ads(args.cohorts_dir)
    if not hits:
        log.error("no per-cohort h5ads found; FAIL")
        return 10
    log.info(f"found {len(hits)} cohort h5ads")

    per_cohort = []
    for p in hits:
        slug = p.parent.name
        log.info(f"load {slug} <- {p}")
        a = ad.read_h5ad(p)
        missing = [c for c in REQUIRED_OBS_COLS if c not in a.obs.columns]
        if missing:
            log.error(f"{slug}: missing required obs cols {missing} — FAIL")
            return 11
        a.obs['atlas_cohort'] = slug
        per_cohort.append(a)

    log.info("concatenating ...")
    integrated = ad.concat(per_cohort, axis=0, join='outer', merge='same',
                           index_unique='|')
    log.info(f"integrated shape: {integrated.shape}")
    integrated.uns['n_cohorts'] = len(hits)
    integrated.uns['version'] = 'v2.1'
    if args.s3_prefix:
        integrated.uns['s3_prefix'] = args.s3_prefix
    integrated.uns['pathology_class_counts'] = (
        integrated.obs['pathology_class'].value_counts().to_dict()
    )
    integrated.uns['sample_source_counts'] = (
        integrated.obs['sample_source'].value_counts().to_dict()
    )

    args.out_h5ad.parent.mkdir(parents=True, exist_ok=True)
    integrated.write_h5ad(args.out_h5ad, compression='gzip', compression_opts=4)
    log.info(f"wrote {args.out_h5ad}")

    log.info("building peak_x_study_any_width ...")
    pxs = build_peak_x_study(args.cohorts_dir, args.union_bed)
    args.out_peak_study.parent.mkdir(parents=True, exist_ok=True)
    pxs.to_parquet(args.out_peak_study, index=False)
    log.info(f"wrote {args.out_peak_study} shape={pxs.shape}")

    return 0


if __name__ == '__main__':
    sys.exit(main())
