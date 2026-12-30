#!/usr/bin/env python3.11
"""phase_E_cosine_transfer.py — cosine-signature label transfer for one cohort.

Builds per-class peak-signature centroids from the 5 reference cohorts (with
leave-one-out when labeling a reference cohort), then L2-normalizes and scores
each cell of the target cohort by cosine similarity. argmax → major_class_cosine.
If max cosine < CONFIDENCE_FLOOR → 'Unclassified'.

Input:  /data/pseudobulk/<slug>_requant.h5ad        (common var axis)
Output: /data/cosine/<slug>_cosine_labeled.h5ad     (writes obs['major_class_cosine'],
                                                     obs['major_class_cosine_confidence'],
                                                     uns['cosine_reference_cohorts'])
Also:   /data/cosine/<slug>_COMPLETE
        s3 upload + sentinel

Signature cache: /data/cosine/_signatures/<ref_key>.npz holds the per-class
L2-normalized centroid matrix so parallel workers don't rebuild.
ref_key = 'all5' (for non-reference cohorts) or 'loo_<ref_slug>' (leave-one-out
for one of the 5 references).
"""
from __future__ import annotations
import argparse
import logging
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

log = logging.getLogger("phase_E")
logging.basicConfig(level=logging.INFO, format='[%(asctime)s %(levelname)s] %(message)s', datefmt='%H:%M:%S')

REFERENCE_COHORTS = [
    "cxg-2-veiga-adolescent",
    "sea-ad",
    "geo-GSE214979",
    "geo-GSE174367",
    "cxg-1-wang-kriegstein",
]

NNZ_MIN = 1000
CONFIDENCE_FLOOR = 0.10

PSEUDOBULK_DIR = Path("/data/pseudobulk")
COSINE_DIR     = Path("/data/cosine")
SIG_CACHE_DIR  = COSINE_DIR / "_signatures"

S3_BUCKET = "jpm-atacseq-archive-2026"
MAPPER_SCRIPT = "/opt/scripts/map_to_major_class.py"

AUTHOR_LABEL_CANDIDATES = [
    "major_class", "cell_type", "celltype", "CellType", "Celltype",
    "cell_type_major", "cell_class", "cellclass", "author_cell_type",
    "cluster_label", "label", "Celltype_major",
]


def today_tag() -> str:
    return time.strftime("%Y-%m-%d", time.gmtime())


def s3_prefix() -> str:
    return f"s3://{S3_BUCKET}/nb_v2.1_rebuild_{today_tag()}"


def s3_cp(local: Path, s3: str) -> None:
    subprocess.run(["aws", "s3", "cp", str(local), s3, "--no-progress"], check=True)


def s3_sentinel_exists(slug: str) -> bool:
    r = subprocess.run(
        ["aws", "s3", "ls", f"{s3_prefix()}/cosine/{slug}_COMPLETE"],
        capture_output=True,
    )
    return r.returncode == 0


def map_labels_to_major_class(raw_labels: list[str]) -> list[str]:
    """Call map_to_major_class.py in a single subprocess."""
    if not raw_labels:
        return []
    p = subprocess.run(
        ["python3.11", MAPPER_SCRIPT],
        input="\n".join(raw_labels),
        capture_output=True, text=True, check=True,
    )
    out = {}
    for line in p.stdout.strip().splitlines():
        if "\t" in line:
            k, v = line.split("\t", 1)
            out[k] = v
    return [out.get(l, "Unclassified") for l in raw_labels]


def find_author_label_col(a: ad.AnnData) -> str | None:
    for c in AUTHOR_LABEL_CANDIDATES:
        if c in a.obs.columns:
            return c
    return None


def extract_reference_signatures(ref_slugs: list[str]) -> tuple[list[str], np.ndarray, dict]:
    """Return (class_names, centroids [C, n_peaks], meta dict).
    Centroids = L2-normalized per-class mean of fraction-open per peak across
    all cells of that class in the reference cohorts. Builds in a streaming
    way to stay under memory budget.
    """
    # First pass: enumerate class vocabulary + accumulator shape
    # We need one big accumulator per class: sum_of_nonzero_per_peak, cell_count.
    n_peaks = None
    class_sums: dict[str, np.ndarray] = {}
    class_counts: dict[str, int] = {}

    for slug in ref_slugs:
        pth = PSEUDOBULK_DIR / f"{slug}_requant.h5ad"
        if not pth.exists():
            log.warning(f"ref {slug}: {pth} missing — skipping")
            continue
        log.info(f"ref {slug}: loading")
        a = ad.read_h5ad(pth)
        if n_peaks is None:
            n_peaks = a.shape[1]
        elif a.shape[1] != n_peaks:
            raise RuntimeError(
                f"ref {slug}: var axis mismatch ({a.shape[1]} vs {n_peaks}) — "
                "phase C requant must have run on the same union"
            )
        label_col = find_author_label_col(a)
        if label_col is None:
            log.warning(f"ref {slug}: no author label column found — skipping")
            continue
        raw = a.obs[label_col].astype(str).tolist()
        major = map_labels_to_major_class(raw)
        a.obs["_major"] = pd.Categorical(major)

        # Apply nnz filter
        X = a.X if sp.issparse(a.X) else sp.csr_matrix(a.X)
        X = X.tocsr()
        nnz_per_cell = np.diff(X.indptr)
        keep = nnz_per_cell >= NNZ_MIN
        n_keep = int(keep.sum())
        log.info(f"ref {slug}: nnz>={NNZ_MIN} kept {n_keep:,}/{a.shape[0]:,}")
        if n_keep == 0:
            continue
        X = X[keep]
        labels = np.array(major)[keep]

        # Per-class fraction-open: for each cell, binarize then sum per peak per class
        X_bool = (X > 0).astype(np.float32)
        uniq = np.unique(labels)
        for cls in uniq:
            if cls == "Unclassified":
                continue
            m = labels == cls
            if m.sum() == 0:
                continue
            frac = np.asarray(X_bool[m].sum(axis=0)).ravel()  # peak sums
            if cls not in class_sums:
                class_sums[cls] = np.zeros(n_peaks, dtype=np.float64)
                class_counts[cls] = 0
            class_sums[cls] += frac
            class_counts[cls] += int(m.sum())
        del X, X_bool, a

    if not class_sums:
        raise RuntimeError("no classes found across reference cohorts — can't build signatures")

    class_names = sorted(class_sums)
    sigs = np.zeros((len(class_names), n_peaks), dtype=np.float32)
    for i, c in enumerate(class_names):
        sigs[i] = (class_sums[c] / max(class_counts[c], 1)).astype(np.float32)

    # L2-normalize per class
    norms = np.linalg.norm(sigs, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    sigs /= norms

    meta = {"ref_slugs": ref_slugs, "class_counts": class_counts, "n_peaks": n_peaks}
    return class_names, sigs, meta


def load_or_build_signatures(ref_key: str, ref_slugs: list[str]) -> tuple[list[str], np.ndarray, dict]:
    SIG_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache = SIG_CACHE_DIR / f"{ref_key}.npz"
    if cache.exists():
        log.info(f"signatures: loading cached {cache}")
        d = np.load(cache, allow_pickle=True)
        return list(d["class_names"]), d["sigs"], dict(d["meta"].item())
    log.info(f"signatures: building {ref_key} from {ref_slugs}")
    class_names, sigs, meta = extract_reference_signatures(ref_slugs)
    np.savez(cache, class_names=np.array(class_names, dtype=object),
             sigs=sigs, meta=np.array(meta, dtype=object))
    log.info(f"signatures: cached → {cache} ({cache.stat().st_size/1e6:.1f} MB)")
    return class_names, sigs, meta


def label_cohort(slug: str, class_names: list[str], sigs: np.ndarray, ref_key: str, ref_slugs: list[str]) -> Path:
    src = PSEUDOBULK_DIR / f"{slug}_requant.h5ad"
    if not src.exists():
        raise FileNotFoundError(f"{src} missing — phase C must complete for {slug}")
    out = COSINE_DIR / f"{slug}_cosine_labeled.h5ad"
    log.info(f"{slug}: loading {src}")
    a = ad.read_h5ad(src)

    X = a.X if sp.issparse(a.X) else sp.csr_matrix(a.X)
    X = X.tocsr()
    nnz_per_cell = np.diff(X.indptr)
    keep = nnz_per_cell >= NNZ_MIN
    log.info(f"{slug}: nnz>={NNZ_MIN} kept {int(keep.sum()):,}/{a.shape[0]:,}")
    a = a[keep].copy()
    X = X[keep]

    # Cosine: normalize each cell's binarized peak vector, then dot with sigs.T
    X_bool = (X > 0).astype(np.float32)
    cell_norms = np.sqrt(np.asarray(X_bool.multiply(X_bool).sum(axis=1)).ravel())
    cell_norms[cell_norms == 0] = 1.0

    # Chunked to control memory: cells × n_classes dense matrix
    n_cells = X_bool.shape[0]
    chunk = 20_000
    cos = np.zeros((n_cells, len(class_names)), dtype=np.float32)
    sigs_T = sigs.T  # peaks × classes
    for i in range(0, n_cells, chunk):
        j = min(i + chunk, n_cells)
        dp = X_bool[i:j] @ sigs_T               # (cells_chunk, classes)
        cos[i:j] = dp / cell_norms[i:j, None]

    best_idx = cos.argmax(axis=1)
    best_val = cos[np.arange(n_cells), best_idx]
    labels = np.array(class_names, dtype=object)[best_idx]
    labels[best_val < CONFIDENCE_FLOOR] = "Unclassified"

    a.obs["major_class_cosine"] = pd.Categorical(labels.astype(str))
    a.obs["major_class_cosine_confidence"] = best_val.astype(np.float32)
    a.uns["cosine_reference_key"] = ref_key
    a.uns["cosine_reference_cohorts"] = ref_slugs
    a.uns["cosine_class_vocabulary"] = list(class_names)
    a.uns["cosine_confidence_floor"] = CONFIDENCE_FLOOR
    a.uns["cosine_nnz_min"] = NNZ_MIN

    out.parent.mkdir(parents=True, exist_ok=True)
    log.info(f"{slug}: writing {out}")
    a.write_h5ad(out, compression="gzip", compression_opts=4)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--slug", required=True, help="cohort slug (must have /data/pseudobulk/<slug>_requant.h5ad)")
    ap.add_argument("--force", action="store_true", help="re-label even if COMPLETE sentinel exists")
    args = ap.parse_args()

    if not args.force:
        sentinel = COSINE_DIR / f"{args.slug}_COMPLETE"
        if sentinel.exists():
            log.info(f"{args.slug}: local COMPLETE sentinel present — skip")
            return 0
        if s3_sentinel_exists(args.slug):
            log.info(f"{args.slug}: S3 COMPLETE sentinel present — skip")
            sentinel.parent.mkdir(parents=True, exist_ok=True)
            sentinel.touch()
            return 0

    # Reference selection: leave-one-out if slug is itself a reference
    if args.slug in REFERENCE_COHORTS:
        ref_slugs = [r for r in REFERENCE_COHORTS if r != args.slug]
        ref_key = f"loo_{args.slug}"
    else:
        ref_slugs = list(REFERENCE_COHORTS)
        ref_key = "all5"

    class_names, sigs, meta = load_or_build_signatures(ref_key, ref_slugs)

    out = label_cohort(args.slug, class_names, sigs, ref_key, ref_slugs)

    # Upload labeled h5ad + sentinel
    prefix = f"{s3_prefix()}/cosine"
    log.info(f"{args.slug}: uploading {out} → {prefix}/")
    s3_cp(out, f"{prefix}/{out.name}")
    sentinel = COSINE_DIR / f"{args.slug}_COMPLETE"
    sentinel.touch()
    s3_cp(sentinel, f"{prefix}/{args.slug}_COMPLETE")
    log.info(f"{args.slug}: DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
