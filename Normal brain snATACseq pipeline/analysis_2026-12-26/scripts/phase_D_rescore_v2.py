#!/usr/bin/env python3
"""phase_D_rescore_v2.py — null-calibrated per-cohort floor + author overlay.

For each of the 29 Phase D v2.2 cohorts:

  1. Load _catlas_labeled.h5ad (backed), align CATLAS centroids to cohort peak axis.
  2. Null calibration (per cohort):
     - Sample up to 15k random cells passing nnz>=1000.
     - Build null centroids by np.random.permutation() of each class vector
       (preserves per-class nnz + value distribution, shuffles peak membership),
       L2-renorm defensively.
     - Score the 15k against null centroids, take max per cell.
     - Cohort floor = 95th percentile of null max cosines (bounded >= 0.01).
  3. Full scoring: stream CSR row-chunks, cosine vs real centroids, argmax.
  4. Apply per-cohort floor -> `catlas_label_v2` (Unclassified below floor).
  5. Overlay `*_author_labels.parquet` if present:
     major_class_overlay = author if (author present AND != "Unclassified")
                           else catlas_label_v2.
  6. Write per-cohort parquet at:
        /data/v2.2_catlas/<slug>_v2_overlay_labels.parquet
     Columns:
        cell_barcode, catlas_label_v2, catlas_conf_v2, catlas_floor_v2,
        major_class_author (if available), major_class_overlay, label_source.
  7. S3 sync each parquet to:
        s3://jpm-atacseq-archive-2026/nb_v2.2_rebuild_2026-11-25/catlas/overlay/

Also writes:
  /data/v2.2_catlas/phase_D_v2_summary.tsv
  /data/v2.2_catlas/METHODS_phase_D_v2.md
and S3-syncs them.

Runtime: serial, ~1-1.5 hr for 29 cohorts.
"""
from __future__ import annotations
import hdf5plugin  # noqa: F401  MUST precede h5py for Blosc2 plugin registration
import argparse
import hashlib
import logging
import os
import subprocess
import sys
import time
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

log = logging.getLogger("phase_D_rescore_v2")
logging.basicConfig(
    level=logging.INFO,
    format="[%(asctime)s] %(message)s",
    datefmt="%H:%M:%S",
)

# -----------------------------------------------------------------------------#
# Constants
# -----------------------------------------------------------------------------#
SCRIPT_VERSION = "phase_D_rescore_v2.py 2026-11-27"
V22_ROOT_S3 = "s3://jpm-atacseq-archive-2026/nb_v2.2_rebuild_2026-11-25"
S3_OVERLAY_PREFIX = f"{V22_ROOT_S3}/catlas/overlay"
OUT_DIR = Path("/data/v2.2_catlas")
CENTROIDS_PATH = OUT_DIR / "catlas_centroids_v2.2.parquet"

MIN_NNZ_PER_CELL = 1000      # feedback-nnz-1k-prefilter-universal
NULL_SAMPLE_N = 15_000
NULL_PCT = 95.0
NULL_FLOOR_MIN = 0.01        # safety floor (don't accept floor < 0.01)
RNG_SEED = 20261127
ROW_CHUNK = 5000

# 29 cohorts, in the order shown by `ls *_catlas_labeled.h5ad`
COHORTS = [
    "4dn-hippocampus",
    "cxg-2-veiga-adolescent-atac",
    "geo-GSE147672", "geo-GSE174367", "geo-GSE178451", "geo-GSE193688",
    "geo-GSE207334", "geo-GSE212630", "geo-GSE214979", "geo-GSE246443",
    "geo-GSE256207", "geo-GSE259298", "geo-GSE266303", "geo-GSE277313",
    "geo-GSE288939", "geo-GSE296139", "geo-GSE296329", "geo-GSE296943",
    "geo-GSE300782", "geo-GSE305146", "geo-GSE322785", "geo-GSE325789",
    "geo-GSE330130", "geo-GSE331288", "geo-GSE336954",
    "hwang-girgenti-ptsd-zen15186498",
    "sea-ad",
    "zen-19-aerts-pd-cc", "zen-19-aerts-pd-sn",
]


# -----------------------------------------------------------------------------#
# Helpers
# -----------------------------------------------------------------------------#
def _md5_file(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def _fsync_file(p: Path) -> None:
    fd = os.open(p, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _s3_cp(local: Path, s3_url: str, timeout: int = 600) -> None:
    cmd = ["aws", "s3", "cp", str(local), s3_url, "--only-show-errors"]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        log.error(f"s3 cp failed: {local} -> {s3_url}\n{r.stderr}")
        raise RuntimeError(f"s3 cp failed: {r.stderr}")


def load_centroids() -> tuple[np.ndarray, np.ndarray, np.ndarray, str]:
    """Returns:
        C       : (n_classes, n_peaks) float32, L2-normed per class (rows).
        classes : (n_classes,) object array of class names.
        peaks   : (n_peaks,) object array of peak coord strings.
        md5     : parquet file md5 for provenance.
    """
    md5 = _md5_file(CENTROIDS_PATH)
    df = pd.read_parquet(CENTROIDS_PATH)
    # File orientation: index = peaks (n=2,709,331), columns = classes (10), per-COLUMN L2=1.
    peaks = np.array(df.index.astype(str))
    classes = np.array(df.columns.astype(str))
    # Transpose to (n_classes, n_peaks) so row = centroid.
    C = df.values.astype(np.float32).T.copy()
    # Verify per-row L2 ~= 1
    norms = np.linalg.norm(C, axis=1)
    if not np.allclose(norms, 1.0, atol=1e-4):
        raise RuntimeError(f"centroid rows not L2-normed: {norms}")
    return C, classes, peaks, md5


def build_src_to_dst(cohort_peaks: np.ndarray, centroid_peaks: np.ndarray) -> np.ndarray:
    """cohort peak index -> centroid peak index (or -1)."""
    if (len(cohort_peaks) == len(centroid_peaks)
            and (cohort_peaks == centroid_peaks).all()):
        return np.arange(len(cohort_peaks), dtype=np.int64)
    lookup = {p: i for i, p in enumerate(centroid_peaks)}
    out = np.full(len(cohort_peaks), -1, dtype=np.int64)
    for i, p in enumerate(cohort_peaks):
        d = lookup.get(p, -1)
        if d >= 0:
            out[i] = d
    return out


def _rows_to_centroid_csr(
    cell_ids: np.ndarray,
    indptr: np.ndarray,
    indices_ds: h5py.Dataset,
    src_to_dst: np.ndarray,
    n_centroid_peaks: int,
) -> tuple[sparse.csr_matrix, np.ndarray]:
    """Read rows `cell_ids` from CSR h5py, remap to centroid axis, dedup per row.

    Returns (csr (n, n_centroid_peaks) binary, nnz_per_row vector).
    """
    n_chunk = len(cell_ids)

    # Contiguous fast-path
    if n_chunk > 1 and cell_ids[-1] - cell_ids[0] + 1 == n_chunk:
        r0, r1 = int(cell_ids[0]), int(cell_ids[-1]) + 1
        sl_start = int(indptr[r0])
        sl_end = int(indptr[r1])
        sl_indices = indices_ds[sl_start:sl_end]
        sl_indptr = indptr[r0:r1 + 1] - indptr[r0]
    else:
        parts_idx = []
        parts_len = [0]
        cum = 0
        for cid in cell_ids:
            lo = int(indptr[cid])
            hi = int(indptr[cid + 1])
            parts_idx.append(indices_ds[lo:hi])
            cum += hi - lo
            parts_len.append(cum)
        sl_indices = (np.concatenate(parts_idx)
                      if parts_idx else np.zeros(0, dtype=indices_ds.dtype))
        sl_indptr = np.array(parts_len, dtype=np.int64)

    dst_all = src_to_dst[sl_indices]  # int64, -1 for misses
    new_parts, new_counts = [], np.empty(n_chunk, dtype=np.int64)
    for i in range(n_chunk):
        r_start = int(sl_indptr[i])
        r_end = int(sl_indptr[i + 1])
        row_dst = dst_all[r_start:r_end]
        row_dst = row_dst[row_dst >= 0]
        if len(row_dst) > 0:
            u = np.unique(row_dst)
            new_parts.append(u)
            new_counts[i] = len(u)
        else:
            new_counts[i] = 0
    if new_parts:
        new_idx = np.concatenate(new_parts).astype(np.int32, copy=False)
    else:
        new_idx = np.zeros(0, dtype=np.int32)
    new_indptr = np.empty(n_chunk + 1, dtype=np.int64)
    new_indptr[0] = 0
    np.cumsum(new_counts, out=new_indptr[1:])

    chunk = sparse.csr_matrix(
        (np.ones(len(new_idx), dtype=np.float32), new_idx, new_indptr),
        shape=(n_chunk, n_centroid_peaks),
    )
    return chunk, new_counts


def _score_chunk(chunk: sparse.csr_matrix, counts: np.ndarray, C_rows: np.ndarray
                 ) -> tuple[np.ndarray, np.ndarray]:
    """chunk (n, n_centroid_peaks) binary; C_rows (n_classes, n_centroid_peaks)
    L2-normed. Returns (argmax_class_idx, max_cosine)."""
    sims = chunk @ C_rows.T                       # (n, n_classes)
    rn = np.sqrt(counts.astype(np.float32))
    rn[rn == 0] = 1.0
    sims = sims / rn[:, None]
    argmax = sims.argmax(axis=1).astype(np.int32)
    maxv = sims.max(axis=1).astype(np.float32)
    return argmax, maxv


# -----------------------------------------------------------------------------#
# Null-floor calibration
# -----------------------------------------------------------------------------#
def compute_null_floor(
    slug: str,
    kept_idx: np.ndarray,
    indptr: np.ndarray,
    indices_ds: h5py.Dataset,
    src_to_dst: np.ndarray,
    C: np.ndarray,
    rng: np.random.Generator,
) -> tuple[float, dict]:
    """Shuffle each class's centroid vector (keeps per-class nnz + value distribution,
    randomizes peak membership), score up to NULL_SAMPLE_N random cells vs the null
    centroids, take the 95th %ile of per-cell max cosines."""
    n_classes, n_peaks = C.shape

    C_null = np.empty_like(C)
    for c in range(n_classes):
        C_null[c] = rng.permutation(C[c])
    rn = np.linalg.norm(C_null, axis=1, keepdims=True)
    rn[rn == 0] = 1.0
    C_null = C_null / rn

    # Sample cells (sorted indices so contiguous reads work where possible)
    n_sample = min(NULL_SAMPLE_N, len(kept_idx))
    pick = rng.choice(len(kept_idx), size=n_sample, replace=False)
    cell_ids = np.sort(kept_idx[pick])

    null_max = np.empty(n_sample, dtype=np.float32)
    offset = 0
    # chunk to limit h5py read size
    sub_chunk = 2000
    for s in range(0, n_sample, sub_chunk):
        e = min(s + sub_chunk, n_sample)
        ids = cell_ids[s:e]
        chunk, counts = _rows_to_centroid_csr(
            ids, indptr, indices_ds, src_to_dst, n_peaks)
        _, mx = _score_chunk(chunk, counts, C_null)
        null_max[offset:offset + len(ids)] = mx
        offset += len(ids)

    floor = float(np.percentile(null_max, NULL_PCT))
    floor = max(floor, NULL_FLOOR_MIN)
    info = dict(
        n_sample=int(n_sample),
        null_mean=float(null_max.mean()),
        null_p50=float(np.percentile(null_max, 50)),
        null_p95=float(np.percentile(null_max, 95)),
        null_p99=float(np.percentile(null_max, 99)),
    )
    log.info(f"[{slug}] null-calibration: p50={info['null_p50']:.4f} "
             f"p95={info['null_p95']:.4f} p99={info['null_p99']:.4f}  "
             f"-> floor={floor:.4f}")
    return floor, info


# -----------------------------------------------------------------------------#
# Core per-cohort routine
# -----------------------------------------------------------------------------#
def process_cohort(slug: str, C: np.ndarray, classes: np.ndarray,
                   centroid_peaks: np.ndarray, centroids_md5: str) -> dict:
    """Returns a summary row dict for the cohort."""
    t0 = time.time()
    h5ad = OUT_DIR / f"{slug}_catlas_labeled.h5ad"
    out_parq = OUT_DIR / f"{slug}_v2_overlay_labels.parquet"
    tmp_parq = out_parq.with_suffix(out_parq.suffix + f".tmp.{os.getpid()}")
    if tmp_parq.exists():
        tmp_parq.unlink()

    if not h5ad.exists():
        log.error(f"[{slug}] missing {h5ad}")
        return dict(slug=slug, status="MISSING_H5AD")

    # Resume if already done + S3-synced
    s3_url = f"{S3_OVERLAY_PREFIX}/{out_parq.name}"
    if out_parq.exists():
        try:
            chk = subprocess.run(
                ["aws", "s3", "ls", s3_url],
                capture_output=True, text=True, timeout=60)
            if chk.returncode == 0:
                log.info(f"[{slug}] parquet + S3 already present — skip")
                # Still read for summary.
                df_existing = pd.read_parquet(out_parq)
                return _summary_from_parquet(slug, df_existing, status="SKIPPED_RESUME")
        except Exception:
            pass

    log.info(f"[{slug}] open {h5ad} ({h5ad.stat().st_size/1e9:.2f} GB)")

    a = ad.read_h5ad(h5ad, backed="r")
    try:
        cohort_peaks = a.var_names.astype(str).values
        obs_names = a.obs_names.astype(str).values
        n_total = int(a.n_obs)
    finally:
        pass  # keep open; close below via a.file.close()

    try:
        f = h5py.File(h5ad, "r")
        X = f["X"]
        enc = X.attrs.get("encoding-type", b"")
        if isinstance(enc, bytes):
            enc = enc.decode()
        if "csr" not in str(enc).lower():
            raise RuntimeError(f"[{slug}] X encoding not CSR ({enc})")

        indptr = X["indptr"][:]
        indices_ds = X["indices"]
        total_nnz = indices_ds.shape[0]
        nnz_per_row = np.diff(indptr)
        keep = nnz_per_row >= MIN_NNZ_PER_CELL
        n_kept = int(keep.sum())
        log.info(f"[{slug}]   shape ({n_total:,}, {len(cohort_peaks):,})  "
                 f"nnz={total_nnz:,}  kept(nnz>={MIN_NNZ_PER_CELL})={n_kept:,}")

        if n_kept == 0:
            log.error(f"[{slug}] zero cells pass nnz>=1000")
            return dict(slug=slug, status="NO_CELLS")

        # align centroids to cohort axis
        src_to_dst = build_src_to_dst(cohort_peaks, centroid_peaks)
        n_match = int((src_to_dst >= 0).sum())
        log.info(f"[{slug}]   src_to_dst: {n_match:,}/{len(cohort_peaks):,} peaks match")
        if n_match == 0:
            log.error(f"[{slug}] zero peak overlap with centroids")
            return dict(slug=slug, status="NO_PEAKS")
        # dedup via per-row np.unique (handles non-injective maps)

        n_classes, n_peaks = C.shape
        kept_idx = np.where(keep)[0]

        rng = np.random.default_rng(RNG_SEED + abs(hash(slug)) % (2**31))

        # ---- null-floor calibration ----
        floor, null_info = compute_null_floor(
            slug, kept_idx, indptr, indices_ds, src_to_dst, C, rng)

        # ---- full streaming score ----
        best_class = np.full(n_total, -1, dtype=np.int32)
        best_score = np.zeros(n_total, dtype=np.float32)

        n_done = 0
        t_score = time.time()
        for s in range(0, len(kept_idx), ROW_CHUNK):
            e = min(s + ROW_CHUNK, len(kept_idx))
            ids = kept_idx[s:e]
            chunk, counts = _rows_to_centroid_csr(
                ids, indptr, indices_ds, src_to_dst, n_peaks)
            argmax, maxv = _score_chunk(chunk, counts, C)
            best_class[ids] = argmax
            best_score[ids] = maxv
            n_done += len(ids)
            if n_done % (ROW_CHUNK * 20) == 0 or n_done == n_kept:
                el = time.time() - t_score
                rate = n_done / max(el, 0.001)
                eta = (n_kept - n_done) / max(rate, 1)
                log.info(f"[{slug}]   scored {n_done:,}/{n_kept:,} "
                         f"({100*n_done/n_kept:.1f}%)  rate={rate:.0f} c/s  eta={eta:.0f}s")

        # labels: apply per-cohort floor
        cat = np.full(n_total, "Unclassified", dtype=object)
        labeled_mask = keep & (best_class >= 0) & (best_score >= floor)
        cat[labeled_mask] = classes[best_class[labeled_mask]]
        n_catlas_labeled = int(labeled_mask.sum())

        log.info(f"[{slug}]   catlas-labeled: {n_catlas_labeled:,}/{n_total:,} "
                 f"(floor={floor:.4f})")

    finally:
        try:
            f.close()
        except Exception:
            pass
        try:
            a.file.close()
        except Exception:
            pass

    # ---- overlay author sidecar if available ----
    author_path = OUT_DIR / f"{slug}_author_labels.parquet"
    has_author = author_path.exists()
    if has_author:
        auth = pd.read_parquet(author_path)
        # Normalise: cell_barcode str, major_class_author str
        if "cell_barcode" not in auth.columns:
            raise RuntimeError(f"[{slug}] author sidecar missing cell_barcode")
        auth["cell_barcode"] = auth["cell_barcode"].astype(str)
        if "major_class_author" not in auth.columns:
            auth["major_class_author"] = "Unclassified"
        auth["major_class_author"] = auth["major_class_author"].fillna("Unclassified").astype(str)

        # Merge on obs_names
        df = pd.DataFrame({
            "cell_barcode": obs_names,
            "catlas_label_v2": cat.astype(str),
            "catlas_conf_v2": best_score.astype(np.float32),
            "catlas_floor_v2": np.float32(floor),
        })
        df = df.merge(auth[["cell_barcode", "major_class_author", "author_provided_label"]],
                      on="cell_barcode", how="left")
        # Honor the author when they actually assessed the cell, even if their
        # assessment was "Unclassified". The previous `!= "Unclassified"` test
        # silently fell back to CATLAS cosine-transfer for cells the author had
        # explicitly marked Unclassified; that violated the methods-doc intent
        # (author takes precedence) and polluted the Inhibitory peak set with
        # oligodendrocyte signal in the Lee amygdala, Adams midbrain, and Wang
        # motor cortex cohorts (MBP super-enhancer cluster).
        # The boolean `author_provided_label` is set upstream in
        # `fold_author_labels.py` and distinguishes an author's explicit call
        # (True, including "Unclassified") from a missing/blank author entry
        # that fold mapped to "Unclassified" (False).
        has_auth = df["author_provided_label"].fillna(False).astype(bool)
        n_overlaid = int(has_auth.sum())
        df["major_class_overlay"] = np.where(
            has_auth,
            df["major_class_author"].astype(str),
            df["catlas_label_v2"].astype(str),
        )
        df["label_source"] = np.where(has_auth, "author", "catlas")
    else:
        n_overlaid = 0
        df = pd.DataFrame({
            "cell_barcode": obs_names,
            "catlas_label_v2": cat.astype(str),
            "catlas_conf_v2": best_score.astype(np.float32),
            "catlas_floor_v2": np.float32(floor),
            "major_class_overlay": cat.astype(str),
            "label_source": "catlas",
        })

    # Final unclassified count (overlay)
    n_final_uncl = int((df["major_class_overlay"] == "Unclassified").sum())

    # ---- write atomic parquet + S3 ----
    df.to_parquet(tmp_parq, index=False)
    _fsync_file(tmp_parq)
    # verify readable + row count
    sanity = pd.read_parquet(tmp_parq, columns=["cell_barcode"])
    if len(sanity) != n_total:
        raise RuntimeError(f"[{slug}] tmp parquet bad row count: "
                           f"{len(sanity)} vs n_total {n_total}")
    os.replace(tmp_parq, out_parq)
    _fsync_file(out_parq)
    log.info(f"[{slug}]   wrote {out_parq} ({out_parq.stat().st_size/1e6:.1f} MB)")

    _s3_cp(out_parq, s3_url, timeout=600)
    log.info(f"[{slug}]   s3 -> {s3_url}")

    # per-class counts across overlay
    per_class = (df["major_class_overlay"].value_counts()
                 .sort_values(ascending=False).to_dict())
    per_class_str = ";".join(f"{k}={v}" for k, v in per_class.items())

    elapsed = time.time() - t0
    log.info(f"[{slug}] DONE in {elapsed:.0f}s")

    return dict(
        slug=slug,
        status="OK",
        n_cells=n_total,
        floor=round(float(floor), 5),
        n_catlas_labeled=n_catlas_labeled,
        n_author_overlaid=n_overlaid,
        n_final_unclassified=n_final_uncl,
        per_class_counts=per_class_str,
        null_p50=round(null_info["null_p50"], 5),
        null_p95=round(null_info["null_p95"], 5),
        null_p99=round(null_info["null_p99"], 5),
        elapsed_s=round(elapsed, 1),
    )


def _summary_from_parquet(slug: str, df: pd.DataFrame, status: str) -> dict:
    n_total = len(df)
    floor = float(df["catlas_floor_v2"].iloc[0]) if "catlas_floor_v2" in df else 0.0
    n_catlas_labeled = int((df["catlas_label_v2"] != "Unclassified").sum())
    if "major_class_author" in df.columns:
        has_auth = (df["major_class_author"].notna()
                    & (df["major_class_author"].astype(str) != "Unclassified"))
        n_overlaid = int(has_auth.sum())
    else:
        n_overlaid = 0
    n_final_uncl = int((df["major_class_overlay"] == "Unclassified").sum())
    per_class = df["major_class_overlay"].value_counts().to_dict()
    per_class_str = ";".join(f"{k}={v}" for k, v in per_class.items())
    return dict(slug=slug, status=status, n_cells=n_total, floor=round(floor, 5),
                n_catlas_labeled=n_catlas_labeled,
                n_author_overlaid=n_overlaid,
                n_final_unclassified=n_final_uncl,
                per_class_counts=per_class_str,
                null_p50=0.0, null_p95=0.0, null_p99=0.0,
                elapsed_s=0.0)


# -----------------------------------------------------------------------------#
# Methods file
# -----------------------------------------------------------------------------#
METHODS_MD = """\
# Phase D v2 — null-calibrated CATLAS + author-sidecar overlay

**Script:** `{script}`
**Centroids MD5:** `{cent_md5}`  (`catlas_centroids_v2.2.parquet`)
**Peak axis:** `narrow_union_v2.2.bed`  (md5 `db7c6edee31437bee6946cfd8185cd3a`)
**Run:** {run_iso}

## Rationale
Phase D v1 applied a fixed cosine floor of 0.1 across cohorts. Per-cohort cosine
distributions vary widely (median 0.03-0.1), making a single floor either too lax
(cortical cohorts) or too strict (SN, striatum). Internal-reference centroids
failed cross-cohort validation (99% Mural on Morabito DLPFC; 73% OPC on zen-sn SN —
different dominators per cohort). We fall back to the stable CATLAS reference and
calibrate the acceptance floor per cohort against a shuffled null.

## Null-calibrated floor
For each cohort:
1. Load the cohort h5ad (CSR), restrict to cells passing the universal nnz>=1000 filter.
2. Sample up to {nsample} cells uniformly at random (seeded per cohort).
3. Build 10 null centroids by randomly permuting each class vector of the CATLAS
   centroid matrix. Permutation preserves per-class non-zero count and the full
   value distribution; it randomises which peaks hold mass. Rows are L2-renormed
   defensively (permutation already preserves norm).
4. Score the sample vs the null centroids (cosine) and compute per-cell max.
5. The cohort floor is the **{pct}th percentile** of these max cosines, with a
   safety lower bound of {floor_min}.
6. Any cell with max real cosine below the cohort floor becomes `Unclassified`.

## Overlay with author sidecars
Where a cohort has author-provided major-class labels
(`<slug>_author_labels.parquet`, columns `cell_barcode, author_raw, major_class_author`),
the final label uses the author label if it is present and not "Unclassified",
otherwise the CATLAS v2 label. The chosen source is recorded per cell in
`label_source` (`author` or `catlas`).

## Outputs (per cohort)
`/data/v2.2_catlas/<slug>_v2_overlay_labels.parquet`

Columns:
- `cell_barcode`
- `catlas_label_v2` — CATLAS argmax with per-cohort null floor applied.
- `catlas_conf_v2` — max cosine against CATLAS centroids.
- `catlas_floor_v2` — the per-cohort floor (constant per cohort).
- `major_class_author` — author-provided class (where available).
- `major_class_overlay` — final label (author if present+not Unclassified, else CATLAS).
- `label_source` — `author` | `catlas`.

Each parquet is S3-synced to
`s3://jpm-atacseq-archive-2026/nb_v2.2_rebuild_2026-11-25/catlas/overlay/`.

## Pros
- Floor calibrated to each cohort's noise ceiling — eliminates the one-dominating-class
  artefact seen with the internal-reference attempt.
- Author labels, when present and informative, take precedence and bring finer-grained
  classes (Noradrenergic, B_cell, etc.) through.
- CATLAS reference is stable across cohorts and independent of our union peak set,
  so a bad cohort cannot drive its own labels.

## Cons / caveats
- CATLAS covers 10 major classes only; rare lineages (DA, 5HT, NE, cholinergic
  interneuron subtypes) are coarse-classed unless the cohort has an author sidecar.
- Null floor assumes shuffled centroids are a valid stand-in for "no signal". This
  is correct in expectation when real centroids share the overall peak-count /
  value distribution with each class centroid; it does not model shared-mass
  structure between classes.
- `Mural` is known-biased on this centroid set (over-called on cortical cohorts);
  author overlay is the mitigation where available.
- Author labels are taken verbatim — they inherit the original study's cell-type
  resolution, which varies.
"""


# -----------------------------------------------------------------------------#
# Main
# -----------------------------------------------------------------------------#
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", help="comma-list of slugs to run; default = all 29")
    ap.add_argument("--dry-run", action="store_true", help="list cohorts and exit")
    args = ap.parse_args()

    if args.only:
        todo = [s.strip() for s in args.only.split(",") if s.strip()]
    else:
        todo = list(COHORTS)

    log.info(f"{SCRIPT_VERSION}")
    log.info(f"cohorts to process: {len(todo)}")

    if args.dry_run:
        for s in todo:
            print(s)
        return 0

    C, classes, centroid_peaks, cent_md5 = load_centroids()
    log.info(f"centroids: {C.shape}  classes={list(classes)}  md5={cent_md5}")

    # Write methods first (trivial, idempotent)
    methods_path = OUT_DIR / "METHODS_phase_D_v2.md"
    methods_path.write_text(METHODS_MD.format(
        script=SCRIPT_VERSION,
        cent_md5=cent_md5,
        run_iso=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        nsample=NULL_SAMPLE_N,
        pct=int(NULL_PCT),
        floor_min=NULL_FLOOR_MIN,
    ))
    _fsync_file(methods_path)
    _s3_cp(methods_path, f"{S3_OVERLAY_PREFIX}/METHODS_phase_D_v2.md", timeout=120)
    log.info(f"wrote + synced {methods_path}")

    rows = []
    t_all = time.time()
    for i, slug in enumerate(todo, 1):
        log.info(f"==== [{i}/{len(todo)}] {slug} ====")
        try:
            row = process_cohort(slug, C, classes, centroid_peaks, cent_md5)
        except Exception as e:
            log.exception(f"[{slug}] FAILED: {e}")
            row = dict(slug=slug, status=f"ERROR:{type(e).__name__}:{e}")
        rows.append(row)
        # write summary after each cohort (checkpoint)
        _write_and_sync_summary(rows)
    log.info(f"ALL DONE in {time.time()-t_all:.0f}s")
    return 0


def _write_and_sync_summary(rows: list[dict]) -> None:
    out = OUT_DIR / "phase_D_v2_summary.tsv"
    tmp = out.with_suffix(out.suffix + f".tmp.{os.getpid()}")
    df = pd.DataFrame(rows)
    cols = ["slug", "status", "n_cells", "floor",
            "n_catlas_labeled", "n_author_overlaid", "n_final_unclassified",
            "null_p50", "null_p95", "null_p99",
            "elapsed_s", "per_class_counts"]
    for c in cols:
        if c not in df.columns:
            df[c] = ""
    df[cols].to_csv(tmp, sep="\t", index=False)
    _fsync_file(tmp)
    os.replace(tmp, out)
    try:
        _s3_cp(out, f"{S3_OVERLAY_PREFIX}/phase_D_v2_summary.tsv", timeout=120)
    except Exception as e:
        log.warning(f"summary s3 cp failed (will retry next cohort): {e}")


if __name__ == "__main__":
    sys.exit(main())
