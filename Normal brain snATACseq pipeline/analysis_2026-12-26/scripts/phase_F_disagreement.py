#!/usr/bin/env python3.11
"""phase_F_disagreement.py — build CATLAS-vs-cosine label disagreement matrix.

Inputs (one pair per cohort):
  /data/catlas/<slug>_catlas_labeled.h5ad   obs['major_class_catlas']
  /data/cosine/<slug>_cosine_labeled.h5ad   obs['major_class_cosine']

Join on cell_id (the obs.index). nnz filter already applied upstream by both
phases so the surviving cell sets should be close to identical; we inner-join
and record n_catlas_only / n_cosine_only / n_matched for provenance.

Outputs:
  /data/scoring/label_disagreement_v2.1.parquet
      long-form (cohort, cell_id, catlas, cosine, catlas_conf, cosine_conf, agree)
  /data/scoring/disagreement_summary.md
      human-readable:
        - per-cohort agreement rate (sorted)
        - per-cohort n_cells, n_catlas_only, n_cosine_only, n_matched
        - atlas-wide pooled confusion matrix (20×20)
        - per-class agreement rate (CATLAS == cosine | CATLAS == X)
        - top 20 sticky disagreements across the atlas
  S3 upload of both.
"""
from __future__ import annotations
import logging
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

log = logging.getLogger("phase_F")
logging.basicConfig(level=logging.INFO, format='[%(asctime)s %(levelname)s] %(message)s', datefmt='%H:%M:%S')

CATLAS_DIR  = Path("/data/catlas")
COSINE_DIR  = Path("/data/cosine")
SCORE_DIR   = Path("/data/scoring")
S3_BUCKET   = "jpm-atacseq-archive-2026"

def today_tag() -> str:
    return time.strftime("%Y-%m-%d", time.gmtime())

def s3_prefix() -> str:
    return f"s3://{S3_BUCKET}/nb_v2.1_rebuild_{today_tag()}"

def s3_cp(local: Path, s3: str) -> None:
    subprocess.run(["aws", "s3", "cp", str(local), s3, "--no-progress"], check=True)

def enumerate_pairs() -> list[str]:
    """Return slugs for which BOTH catlas and cosine labeled h5ads exist."""
    catlas = {p.stem.replace("_catlas_labeled","") for p in CATLAS_DIR.glob("*_catlas_labeled.h5ad")}
    cosine = {p.stem.replace("_cosine_labeled","") for p in COSINE_DIR.glob("*_cosine_labeled.h5ad")}
    pairs = sorted(catlas & cosine)
    missing_c = catlas - cosine
    missing_k = cosine - catlas
    if missing_c:
        log.warning(f"cohorts with CATLAS only (no cosine): {sorted(missing_c)}")
    if missing_k:
        log.warning(f"cohorts with cosine only (no CATLAS): {sorted(missing_k)}")
    return pairs

def load_labels(slug: str) -> pd.DataFrame | None:
    """Return per-cell long-form df: cell_id, catlas, cosine, catlas_conf, cosine_conf."""
    cat_path = CATLAS_DIR / f"{slug}_catlas_labeled.h5ad"
    cos_path = COSINE_DIR / f"{slug}_cosine_labeled.h5ad"
    log.info(f"{slug}: load catlas + cosine obs")
    cat = ad.read_h5ad(cat_path, backed="r")
    cos = ad.read_h5ad(cos_path, backed="r")
    cat_obs = cat.obs[["major_class_catlas", "major_class_catlas_confidence"]].copy()
    cos_obs = cos.obs[["major_class_cosine", "major_class_cosine_confidence"]].copy()
    cat_obs.index.name = "cell_id"
    cos_obs.index.name = "cell_id"
    cat.file.close(); cos.file.close()

    n_cat = len(cat_obs); n_cos = len(cos_obs)
    merged = cat_obs.join(cos_obs, how="inner")
    n_match = len(merged)
    log.info(f"{slug}: n_catlas={n_cat:,} n_cosine={n_cos:,} n_matched={n_match:,} "
             f"catlas_only={n_cat-n_match:,} cosine_only={n_cos-n_match:,}")
    if n_match == 0:
        return None
    df = merged.reset_index().rename(columns={
        "major_class_catlas": "catlas",
        "major_class_catlas_confidence": "catlas_conf",
        "major_class_cosine": "cosine",
        "major_class_cosine_confidence": "cosine_conf",
    })
    df["cohort"] = slug
    df["agree"] = df["catlas"].astype(str) == df["cosine"].astype(str)
    df["_n_catlas"] = n_cat
    df["_n_cosine"] = n_cos
    return df

def main() -> int:
    SCORE_DIR.mkdir(parents=True, exist_ok=True)
    pairs = enumerate_pairs()
    if not pairs:
        log.error("no (catlas, cosine) pairs found — phases D + E must complete first")
        return 2
    log.info(f"pairs to process: {len(pairs)}")

    frames: list[pd.DataFrame] = []
    cohort_meta: list[dict] = []
    for slug in pairs:
        df = load_labels(slug)
        if df is None:
            continue
        cohort_meta.append({
            "cohort": slug,
            "n_catlas": int(df["_n_catlas"].iloc[0]),
            "n_cosine": int(df["_n_cosine"].iloc[0]),
            "n_matched": len(df),
            "n_agree": int(df["agree"].sum()),
            "agree_rate": float(df["agree"].mean()),
        })
        frames.append(df.drop(columns=["_n_catlas", "_n_cosine"]))

    big = pd.concat(frames, axis=0, ignore_index=True)
    out_parquet = SCORE_DIR / "label_disagreement_v2.1.parquet"
    big.to_parquet(out_parquet, index=False)
    log.info(f"wrote {out_parquet} ({len(big):,} rows, {out_parquet.stat().st_size/1e6:.1f} MB)")

    # Markdown summary
    md = SCORE_DIR / "disagreement_summary.md"
    cohort_df = pd.DataFrame(cohort_meta).sort_values("agree_rate", ascending=False)
    conf_mat = pd.crosstab(big["catlas"].astype(str), big["cosine"].astype(str))
    # Per-class agreement when CATLAS == X
    per_class = (
        big.assign(c=big["catlas"].astype(str))
           .groupby("c")["agree"].agg(["count", "mean"])
           .sort_values("count", ascending=False)
    )
    per_class.columns = ["n_cells_catlas_called_this", "agree_rate_when_catlas_called_this"]
    # Sticky disagreements
    sticky = (
        big.loc[~big["agree"]]
           .assign(pair=lambda d: d["catlas"].astype(str) + " → " + d["cosine"].astype(str))
           .groupby("pair").size().sort_values(ascending=False).head(20)
           .rename("n_cells")
    )

    with md.open("w") as f:
        f.write(f"# NB atlas v2.1 — label disagreement summary ({today_tag()})\n\n")
        f.write(f"Source parquet: `label_disagreement_v2.1.parquet` "
                f"({len(big):,} per-cell rows across {cohort_df.shape[0]} cohorts).\n\n")
        f.write("## Per-cohort agreement (CATLAS vs cosine, matched cells)\n\n")
        f.write(cohort_df.to_markdown(index=False, floatfmt=".3f") + "\n\n")
        f.write("## Atlas-wide pooled confusion matrix\n\nRows = CATLAS call, cols = cosine call.\n\n")
        f.write(conf_mat.to_markdown() + "\n\n")
        f.write("## Agreement rate by CATLAS class\n\n")
        f.write(per_class.to_markdown(floatfmt=".3f") + "\n\n")
        f.write("## Top 20 sticky disagreements (CATLAS → cosine, atlas-wide)\n\n")
        f.write(sticky.to_markdown() + "\n")

    log.info(f"wrote {md}")

    # S3 upload
    prefix = f"{s3_prefix()}/scoring"
    s3_cp(out_parquet, f"{prefix}/{out_parquet.name}")
    s3_cp(md, f"{prefix}/{md.name}")
    sentinel = SCORE_DIR / "F_disagreement.DONE"
    sentinel.touch()
    s3_cp(sentinel, f"{prefix}/F_disagreement.DONE")
    log.info("DONE")
    return 0

if __name__ == "__main__":
    sys.exit(main())
