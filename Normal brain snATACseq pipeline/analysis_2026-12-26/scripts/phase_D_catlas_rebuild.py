#!/usr/bin/env python3.11
"""phase_D_catlas_rebuild.py — CATLAS label-transfer rebuild for the NB atlas v2.1.

Fixes the zero-inflation bug: the existing *_catlas_annotated.h5ad files on S3
have labels assigned to empty droplets (nnz<1000), inflating per-donor
denominators 100-1000×. This script rebuilds correctly by applying the
nnz≥1000 pre-filter BEFORE label transfer, using the CATLAS reference
centroids built once from catlas_full_annotated.h5ad.

Pipeline:
  1. Build (or reuse cached) per-major_class centroids from the 42 GB CATLAS
     reference. Centroids = L2-normalized per-class mean peak-signature in the
     union peak space. Cache to /data/catlas/catlas_centroids.parquet.
  2. For each requested cohort:
       a. Read /data/pseudobulk/<slug>_requant.h5ad (post-Phase-C, union-space)
       b. Filter cells to nnz >= 1000
       c. Cosine-similarity against each class centroid
       d. argmax → obs['major_class_catlas'] (or 'Unclassified' if < 0.1)
       e. Store max cosine as obs['major_class_catlas_confidence']
       f. Write /data/catlas/<slug>_catlas_labeled.h5ad
       g. Checkpoint to S3 + COMPLETE sentinel

Usage (single-cohort worker — dispatched in parallel from phase_D_catlas_rebuild.sh):
    python3.11 phase_D_catlas_rebuild.py --slug <cohort> [--union-bed PATH]

One-shot centroid build:
    python3.11 phase_D_catlas_rebuild.py --build-centroids-only
"""
from __future__ import annotations
import argparse
import gc
import hashlib
import logging
import os
import subprocess
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

log = logging.getLogger("phase_D")
logging.basicConfig(level=logging.INFO, format='[%(asctime)s] %(message)s', datefmt='%H:%M:%S')

# ---------------------------------------------------------------------- paths
CATLAS_REF_S3 = "s3://jpm-atacseq-archive-2026/catlas/catlas_full_annotated.h5ad"
CATLAS_REF_LOCAL = Path("/data/catlas/catlas_full_annotated.h5ad")
CENTROIDS_PARQUET = Path("/data/catlas/catlas_centroids.parquet")
UNION_BED_DEFAULT = Path("/data/union/narrow_union.bed")

PSEUDOBULK_DIR = Path("/data/pseudobulk")
OUT_DIR = Path("/data/catlas")
S3_STAGING = os.environ.get(
    "S3_STAGING",
    f"s3://jpm-atacseq-archive-2026/nb_v2.1_rebuild_{time.strftime('%Y-%m-%d')}",
)

# ------------------------------------------------------------- class vocabulary
# Target vocabulary — matches GBM atlas + Layer B. "Unclassified" is the
# confidence-floor fallback; it is NOT a signature target.
TARGET_CLASSES = [
    "Dopaminergic", "Serotonergic", "Noradrenergic", "Cholinergic",
    "Microglia", "T_cell", "B_cell", "Immune_other",
    "OPC", "Oligodendrocyte", "Astrocyte", "Ependymal",
    "Mural", "Endothelial",
    "Inhibitory", "Excitatory",
    "Immature_neuron", "Progenitor", "Neuron_other",
]
CONFIDENCE_FLOOR = 0.1

# ------------------------------------------------- cohort lists (from memory)
# CATLAS-broken (nnz<1k empty droplets labeled) — rebuild required
CATLAS_BROKEN = [
    "4dn-hippocampus",
    "cxg-1-wang-kriegstein",
    "cxg-3-braun-linnarsson",
    "geo-GSE178451",
    "geo-GSE193688",
    "geo-GSE207334",
    "geo-GSE212630",
    "geo-GSE259298",
    "geo-GSE277313",
    "geo-GSE288939",
    "geo-GSE296943_Control1",
    "geo-GSE296943_Control2",
    "geo-GSE322785",
    "geo-GSE325789",
    "geo-GSE330130",
    "geo-GSE336954",
]
# Author-labeled clean cohorts — we also run CATLAS on them as a cross-check
# (author label stays in obs['major_class_author']; catlas call goes in
# obs['major_class_catlas']; disagreement computed in Phase F).
CATLAS_CROSSCHECK = [
    "cxg-2-veiga-adolescent",
    "geo-GSE174367",
    "geo-GSE214979",
    "geo-GSE305146",
    "sea-ad",
    "zen-19-aerts-pd-cc",
    "zen-19-aerts-pd-sn",
]
ALL_COHORTS = CATLAS_BROKEN + CATLAS_CROSSCHECK

# -------------------------------------------------------- per-class remapping
# Called when the CATLAS reference uses other taxonomy names. Delegates to
# /opt/scripts/map_to_major_class.py (already on EC2).
MAP_TO_MAJOR_SCRIPT = Path("/opt/scripts/map_to_major_class.py")


def map_labels_to_major_class(labels: list[str]) -> list[str]:
    """Delegate to /opt/scripts/map_to_major_class.py. The script reads newline-
    separated labels from stdin and writes "<orig>\t<major>" pairs to stdout.
    """
    if not MAP_TO_MAJOR_SCRIPT.exists():
        log.warning(f"{MAP_TO_MAJOR_SCRIPT} not found — passing labels through unchanged")
        return list(labels)
    proc = subprocess.run(
        ["python3.11", str(MAP_TO_MAJOR_SCRIPT)],
        input="\n".join(labels) + "\n",
        text=True, capture_output=True, check=True,
    )
    mapped = {}
    for line in proc.stdout.strip().splitlines():
        if "\t" not in line:
            continue
        orig, major = line.split("\t", 1)
        mapped[orig] = major
    return [mapped.get(lbl, "Unclassified") for lbl in labels]


def _md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_union(union_bed: Path) -> pd.DataFrame:
    """Return the union BED as a DataFrame keyed by 'peak_id' (chr:start-end)."""
    df = pd.read_csv(union_bed, sep="\t", header=None, usecols=[0, 1, 2],
                     names=["chrom", "start", "end"])
    df["peak_id"] = df["chrom"] + ":" + df["start"].astype(str) + "-" + df["end"].astype(str)
    return df


def _ensure_catlas_ref_local() -> Path:
    """Pull CATLAS reference h5ad to /data/catlas/ if not already present."""
    CATLAS_REF_LOCAL.parent.mkdir(parents=True, exist_ok=True)
    if CATLAS_REF_LOCAL.exists() and CATLAS_REF_LOCAL.stat().st_size > 10 * 1024 ** 3:
        log.info(f"catlas reference already local: {CATLAS_REF_LOCAL}")
        return CATLAS_REF_LOCAL
    log.info(f"downloading {CATLAS_REF_S3} → {CATLAS_REF_LOCAL} (42 GB, ~2 min at 500 MB/s)")
    subprocess.run(
        ["aws", "s3", "cp", CATLAS_REF_S3, str(CATLAS_REF_LOCAL), "--no-progress"],
        check=True,
    )
    return CATLAS_REF_LOCAL


# ------------------------------------------------------- centroid construction
def build_centroids(union_bed: Path = UNION_BED_DEFAULT,
                    out_parquet: Path = CENTROIDS_PARQUET) -> pd.DataFrame:
    """Read the CATLAS reference, project cells onto the union peak axis,
    build L2-normalized per-major_class centroid signature, cache to parquet.

    Returns the centroid DataFrame (classes × peaks).
    """
    if out_parquet.exists():
        log.info(f"centroids cache exists at {out_parquet} — loading")
        return pd.read_parquet(out_parquet)

    union = _load_union(union_bed)
    n_peaks = len(union)
    log.info(f"union axis: {n_peaks:,} peaks")

    ref_path = _ensure_catlas_ref_local()
    log.info(f"opening CATLAS reference in backed mode ({ref_path})")
    a = ad.read_h5ad(ref_path, backed="r")
    log.info(f"catlas shape: {a.shape}, obs cols: {list(a.obs.columns)[:12]}")

    # Pick the cluster-label column from obs. Try common names.
    label_col = None
    for cand in ("major_class", "cell_type", "celltype", "cluster", "Cluster",
                 "cell_class", "subclass", "MajorClass"):
        if cand in a.obs.columns:
            label_col = cand
            break
    if label_col is None:
        raise RuntimeError(
            f"no label column in CATLAS obs; present: {list(a.obs.columns)}"
        )
    log.info(f"using CATLAS label column: {label_col}")

    # Map CATLAS labels to our 19-class vocabulary
    raw_labels = a.obs[label_col].astype(str).values
    unique = sorted(set(raw_labels))
    log.info(f"catlas unique labels: {len(unique)} (e.g. {unique[:8]})")
    mapping = dict(zip(unique, map_labels_to_major_class(unique)))
    major = np.array([mapping[l] for l in raw_labels])

    # Build var-remap: CATLAS peak_id → union peak_id (same string) → union row
    cat_var = a.var
    peak_col = None
    for cand in ("peak_id", "name", "Name"):
        if cand in cat_var.columns:
            peak_col = cand; break
    if peak_col:
        cat_peaks = cat_var[peak_col].astype(str).values
    else:
        # Assume var index is peak_id
        cat_peaks = cat_var.index.astype(str).values
    union_lookup = {pid: i for i, pid in enumerate(union["peak_id"].values)}
    src_to_union = np.full(len(cat_peaks), -1, dtype=np.int64)
    n_hit = 0
    for i, p in enumerate(cat_peaks):
        u = union_lookup.get(p, -1)
        if u >= 0:
            src_to_union[i] = u
            n_hit += 1
    log.info(f"catlas→union peak remap: {n_hit:,} / {len(cat_peaks):,} peaks overlap")

    # Per-class signature = mean over cells in class, projected to union axis
    classes_present = [c for c in TARGET_CLASSES if (major == c).any()]
    log.info(f"classes with ≥1 CATLAS cell: {classes_present}")

    centroids = np.zeros((len(classes_present), n_peaks), dtype=np.float32)
    CELL_CHUNK = 20_000  # safe for 256 GB; adjust if tighter

    for ci, c in enumerate(classes_present):
        cell_idx = np.where(major == c)[0]
        log.info(f"  [{c}] {len(cell_idx):,} cells")
        if len(cell_idx) == 0:
            continue
        accum = np.zeros(n_peaks, dtype=np.float64)
        n_cells = 0
        for start in range(0, len(cell_idx), CELL_CHUNK):
            chunk = cell_idx[start:start + CELL_CHUNK]
            # backed .X[chunk, :] returns a sparse row-slice
            X_chunk = a.X[chunk, :]
            if not sparse.issparse(X_chunk):
                X_chunk = sparse.csr_matrix(X_chunk)
            # Binarize (any-fragment)
            X_chunk = (X_chunk > 0).astype(np.float32)
            colsum = np.asarray(X_chunk.sum(axis=0)).ravel()  # per-peak count
            # Remap to union
            for src_j in range(len(src_to_union)):
                u = src_to_union[src_j]
                if u >= 0:
                    accum[u] += colsum[src_j]
            n_cells += X_chunk.shape[0]
        sig = accum / max(n_cells, 1)
        # L2-normalize
        norm = np.linalg.norm(sig)
        if norm > 0:
            sig = sig / norm
        centroids[ci] = sig.astype(np.float32)

    a.file.close()

    out = pd.DataFrame(centroids, index=classes_present, columns=union["peak_id"].values)
    out_parquet.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(out_parquet, compression="zstd")
    log.info(f"wrote centroids {out.shape} → {out_parquet} "
             f"({out_parquet.stat().st_size / 1e6:.1f} MB)")
    return out


# ---------------------------------------------- per-cohort label-transfer step
def label_cohort(slug: str,
                 centroids: pd.DataFrame,
                 centroids_md5: str,
                 pseudobulk_dir: Path = PSEUDOBULK_DIR,
                 out_dir: Path = OUT_DIR,
                 s3_staging: str = S3_STAGING) -> int:
    out_dir.mkdir(parents=True, exist_ok=True)
    out_h5ad = out_dir / f"{slug}_catlas_labeled.h5ad"
    complete_sentinel = out_dir / f"{slug}.COMPLETE"
    s3_sentinel = f"{s3_staging}/catlas/{slug}.COMPLETE"

    # Idempotent: skip if local and S3 both complete
    if complete_sentinel.exists() and out_h5ad.exists():
        chk = subprocess.run(
            ["aws", "s3", "ls", s3_sentinel],
            capture_output=True, text=True,
        )
        if chk.returncode == 0:
            log.info(f"[{slug}] already COMPLETE — skip")
            return 0

    src = pseudobulk_dir / f"{slug}_requant.h5ad"
    if not src.exists():
        log.error(f"[{slug}] missing requantified h5ad at {src} — Phase C not yet done for this cohort")
        return 10

    log.info(f"[{slug}] loading {src} ({src.stat().st_size / 1e9:.2f} GB)")
    a = ad.read_h5ad(src)  # in-memory (~≤10 GB per cohort)
    log.info(f"[{slug}]   shape {a.shape}")

    # nnz≥1000 per-cell filter (THE core fix)
    X = a.X if sparse.issparse(a.X) else sparse.csr_matrix(a.X)
    X_csr = X.tocsr() if not sparse.isspmatrix_csr(X) else X
    nnz = np.diff(X_csr.indptr)
    keep = nnz >= 1000
    n_kept, n_total = int(keep.sum()), len(keep)
    log.info(f"[{slug}]   nnz≥1000 filter: {n_kept:,} / {n_total:,} cells kept "
             f"({100*n_kept/max(n_total,1):.1f}%)")
    if n_kept == 0:
        log.error(f"[{slug}] ZERO cells passed nnz≥1000 — upstream inflation worse than suspected")
        return 11
    a = a[keep].copy()
    X_csr = (a.X.tocsr() if sparse.issparse(a.X) else sparse.csr_matrix(a.X))

    # Align cohort's var to centroid columns
    centroid_peaks = centroids.columns.values
    cohort_peaks = a.var_names.astype(str).values
    if (len(centroid_peaks) == len(cohort_peaks)
            and (centroid_peaks == cohort_peaks).all()):
        aligned_X = X_csr
        log.info(f"[{slug}]   var axis matches centroid axis directly ({len(cohort_peaks):,})")
    else:
        # Reindex via cohort peak → centroid column position
        centroid_lookup = {p: i for i, p in enumerate(centroid_peaks)}
        src_to_dst = np.full(len(cohort_peaks), -1, dtype=np.int64)
        n_match = 0
        for i, p in enumerate(cohort_peaks):
            d = centroid_lookup.get(p, -1)
            if d >= 0:
                src_to_dst[i] = d
                n_match += 1
        log.info(f"[{slug}]   var reindex: {n_match:,} / {len(cohort_peaks):,} peaks match centroid axis")
        X_coo = X_csr.tocoo()
        new_cols = src_to_dst[X_coo.col]
        mask = new_cols >= 0
        aligned_X = sparse.csr_matrix(
            (X_coo.data[mask], (X_coo.row[mask], new_cols[mask])),
            shape=(X_csr.shape[0], len(centroid_peaks)),
            dtype=np.float32,
        )

    # Binarize + L2-normalize per cell for cosine
    bin_X = (aligned_X > 0).astype(np.float32).tocsr()
    row_norms = np.sqrt(np.asarray(bin_X.multiply(bin_X).sum(axis=1)).ravel())
    row_norms[row_norms == 0] = 1.0

    # Cosine = (bin_X @ centroids.T) / (row_norms × centroid_norms)
    # centroid rows are already L2-normalized, so centroid_norms = 1.
    C = centroids.values.astype(np.float32)  # (n_classes, n_peaks)
    # Chunked dot product to control peak RAM
    CELL_CHUNK = 50_000
    n_classes = C.shape[0]
    best_class = np.full(bin_X.shape[0], -1, dtype=np.int32)
    best_score = np.zeros(bin_X.shape[0], dtype=np.float32)
    for s in range(0, bin_X.shape[0], CELL_CHUNK):
        e = min(s + CELL_CHUNK, bin_X.shape[0])
        sims = (bin_X[s:e] @ C.T).toarray() if sparse.issparse(bin_X[s:e]) else (bin_X[s:e] @ C.T)
        sims = sims / row_norms[s:e, None]
        best_class[s:e] = sims.argmax(axis=1).astype(np.int32)
        best_score[s:e] = sims.max(axis=1)
        del sims

    classes_vec = centroids.index.values
    assigned = classes_vec[best_class]
    below_floor = best_score < CONFIDENCE_FLOOR
    assigned = np.where(below_floor, "Unclassified", assigned)

    a.obs["major_class_catlas"] = pd.Categorical(assigned, categories=list(classes_vec) + ["Unclassified"])
    a.obs["major_class_catlas_confidence"] = best_score.astype(np.float32)

    # Provenance in .uns
    a.uns["label_source_catlas_md5"] = centroids_md5
    a.uns["label_source_catlas_classes"] = list(classes_vec)
    a.uns["label_source_catlas_confidence_floor"] = CONFIDENCE_FLOOR
    a.uns["label_source_catlas_nnz_floor"] = 1000
    a.uns["label_source_catlas_rebuild_date"] = time.strftime("%Y-%m-%d")

    # Report label distribution
    dist = pd.Series(assigned).value_counts().head(10)
    log.info(f"[{slug}]   label distribution (top 10):\n{dist.to_string()}")

    a.write_h5ad(out_h5ad, compression="gzip", compression_opts=4)
    size_gb = out_h5ad.stat().st_size / 1e9
    log.info(f"[{slug}]   wrote {out_h5ad} ({size_gb:.2f} GB)")

    # Upload to S3 + sentinel
    s3_h5ad = f"{s3_staging}/catlas/{slug}_catlas_labeled.h5ad"
    subprocess.run(
        ["aws", "s3", "cp", str(out_h5ad), s3_h5ad, "--no-progress"],
        check=True,
    )
    complete_sentinel.touch()
    subprocess.run(
        ["aws", "s3", "cp", str(complete_sentinel), s3_sentinel, "--no-progress"],
        check=True,
    )
    log.info(f"[{slug}] CHECKPOINTED to {s3_h5ad}")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slug", default=None,
                    help="single cohort slug to label (parallelism dispatched externally)")
    ap.add_argument("--build-centroids-only", action="store_true",
                    help="build the centroid parquet and exit")
    ap.add_argument("--union-bed", type=Path, default=UNION_BED_DEFAULT)
    args = ap.parse_args()

    centroids = build_centroids(args.union_bed, CENTROIDS_PARQUET)
    centroids_md5 = _md5(CENTROIDS_PARQUET)
    log.info(f"centroids md5 = {centroids_md5}")

    if args.build_centroids_only:
        log.info("centroid build complete — exiting (--build-centroids-only)")
        return 0

    if args.slug is None:
        log.error("--slug required when not --build-centroids-only")
        return 2
    return label_cohort(args.slug, centroids, centroids_md5)


if __name__ == "__main__":
    sys.exit(main())
