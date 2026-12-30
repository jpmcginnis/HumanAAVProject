#!/usr/bin/env python3
"""nb_v2.1_scoring_designB.py — rebuild NB atlas scoring natively on Design B peak set.

INPUT  : s3://jpm-atacseq-archive-2026/data_processed_nb_integrated/v1.1/nb_atlas_v1.1_integrated.h5ad
         (342 GB, 41,230,212 cells × 2,058,099 narrow_union_B peaks)
OUTPUT : /data/nb_v2.1/nb_atlas_v2.1_scored_designB.parquet
         + donor_pseudobulk/*.parquet intermediates (resumable)

Produces the Design-B-native analog of atlas_v2.0.0/replicability_major_v2.0_scored.parquet.
Same scoring methodology (n_donors, mean_frac, specificity_ratio, aav_score) but computed
on the narrow (≤1kb) Design B peaks instead of the wide pre-Design-B peaks.

RULES (per saved memory):
  - Pre-filter: nnz ≥ 1000 per cell BEFORE any pseudobulk/scoring
  - Collapse to major_class (coarse taxonomy; no sub-classes)
  - Patient counts: RAW across all studies (not per-study normalized) — more donors = more donors

STATUS: READY TO FIRE. Review methodology section below before running.
       Spec written 2026-10-21 but not yet executed.

================================================================
METHODOLOGY (matches v2.0 unless noted; differences flagged *)
================================================================

Cell-type grouping: major_class (16 values in NB atlas: Astrocyte, Microglia, Oligodendrocyte,
                    OPC, Excitatory, Inhibitory, Progenitor, Endothelial, Dopaminergic,
                    Serotonergic, T_cell, Immune_other, Neuron_other, Meninges, Vascular, Unclassified)

Patient = `donor_id` obs column. Raw count — no study normalization.
Study = `study_id` obs column.

Pre-filter:
  * nnz(cell) ≥ 1000 peaks       → drops ~86% of NB barcodes (near-empty from
                                   4DN + GSE322785 permissive calling)

Evaluability gate (per (donor, major_class)):
  n_cells(donor, class) ≥ 100    → class is "evaluable" in this donor

Detection threshold (per (donor, class, peak)):
  fraction_open ≥ 0.01           → peak is "detected" in this (donor, class)
                                   (same as v2.0; defines what counts as per-donor "access")

Metrics per (peak, major_class):

  n_donors      = count of distinct donors where class is evaluable AND peak detected
  n_studies     = count of distinct study_id among those donors
  mean_frac     = mean across evaluable donors of fraction_open                     (fragments-per-cell proxy)
  median_frac   = median across evaluable donors of fraction_open
  max_frac      = max across evaluable donors of fraction_open
  min_frac      = min across evaluable donors of fraction_open
  total_cells_access = sum across donors of cells accessing peak
  total_cells        = sum across donors of total cells of this class

  n_donors_native   = subset where label_source == 'native' (per v2.0 schema)
  n_donors_catlas   = subset where label_source == 'catlas_transfer'

Specificity (per (peak, class)):
  * log2FC_vs_next_class   = log2(mean_frac(this class) / mean_frac(next-highest class))
                             → MATCHES GBM v4 semantics (top-vs-next pairwise log2FC)
                             → NB v2.0 used specificity_ratio (ratio with +epsilon) — same
                                math up to a +eps floor; v2.1 adds a 1e-9 epsilon for safety
  off_target_max = max over OTHER classes of mean_frac (for the same peak)
  specificity_delta = mean_frac(this class) − off_target_max
  specificity_ratio = mean_frac(this class) / (off_target_max + 1e-9)

AAV score (per (peak, class)):
  aav_score = mean_frac × specificity_ratio^2 × (n_donors ≥ 3)
            → same formula as v2.0 for continuity

Distal filter (post-scoring):
  Rows where |distance_to_tss| ≥ 2000 bp are tagged peak_type='distal'
  All rows retained in the parquet; `peak_type` column enables filtering

Peak annotation:
  chrom, start, end, peak_width — from narrow_union_B.bed
  nearest_gene, distance_to_tss, gene_type — bedtools closest against refgene_hg38.bed

* NEW IN v2.1:
  - log2FC_vs_next_class explicit column (matches GBM v4 nomenclature)
  - Pre-filter nnz≥1000 applied natively (vs v2.0 inherited whatever upstream filtering)
  - Peak set is 2.06M narrow_union_B (vs v2.0's 990K wide v1.0.0 peaks)
  - Cells read from Design B h5ad directly (vs v2.0's projection + direct re-quant hybrid)

NOT IN v2.1 (would require external donor metadata):
  - surgical_pos / surgical_total / postmortem_pos / postmortem_total
  - rep_v2_status (concordant_replicable / direct_rescued / etc. — reconciliation of projection vs direct is N/A here since we go direct from h5ad)
  These can be bolted on in a v2.2 pass by joining a donor_metadata.tsv.

================================================================
RUN INSTRUCTIONS
================================================================

Expected compute: 1-2 days on r5.4xlarge ($30-50)
Expected memory : 50-80 GB peak (per-donor-class aggregation + full peak × celltype dense pseudobulk at end)
Expected disk   : 400 GB (h5ad download + intermediate parquets + output)

1. Provision EC2:
   aws ec2 run-instances \\
     --instance-type r5.4xlarge \\
     --image-id ami-0a7d80731ae1b2435  # (ubuntu 22.04 us-east-1; replace if different) \\
     --block-device-mappings 'DeviceName=/dev/sda1,Ebs={VolumeSize=500,VolumeType=gp3,DeleteOnTermination=true}' \\
     --key-name bioinfo-key \\
     --security-groups bioinfo-sg \\
     --tag-specifications 'ResourceType=instance,Tags=[{Key=Name,Value=nb-v2.1-scoring}]'

2. SSH in, install:
   ssh -i ~/atacseq_project/bioinfo-key.pem ubuntu@<ip>
   sudo apt update && sudo apt install -y bedtools awscli
   # miniconda install (if not using Ubuntu AMI w/ conda)
   wget -qO- https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh | bash -b -p /opt/conda
   /opt/conda/bin/pip install anndata==0.10.9 polars==1.17.1 pyarrow==18.0.0 h5py pyfaidx tqdm

3. Download inputs:
   mkdir -p /data/nb_v2.1
   aws s3 cp s3://jpm-atacseq-archive-2026/data_processed_nb_integrated/v1.1/nb_atlas_v1.1_integrated.h5ad /data/nb_v2.1/
   aws s3 cp s3://jpm-atacseq-archive-2026/data_processed_nb_integrated/v1.1/narrow_union_B.bed /data/nb_v2.1/
   # refgene_hg38.bed from GBM atlas:
   aws s3 cp s3://jpm-atacseq-archive-2026/<GBM-ref-path>/refgene_hg38.bed /data/nb_v2.1/
   # (or copy from local Mac via scp if S3 copy missing)

4. Run:
   setsid nohup /opt/conda/bin/python3 nb_v2.1_scoring_designB.py \\
     --h5ad /data/nb_v2.1/nb_atlas_v1.1_integrated.h5ad \\
     --peaks /data/nb_v2.1/narrow_union_B.bed \\
     --refgene /data/nb_v2.1/refgene_hg38.bed \\
     --out /data/nb_v2.1 \\
     > /data/nb_v2.1/run.log 2>&1 < /dev/null &
   disown

5. Monitor q20min (per saved memory). Expect:
   - Phase 1 (nnz filter + cell inventory):       ~15-30 min
   - Phase 2 (per-donor-class pseudobulk, streamed): 8-16 hr
   - Phase 3 (per-peak aggregation + specificity):   2-4 hr
   - Phase 4 (gene annotation + write parquet):      30-60 min

6. Upload + teardown:
   aws s3 cp /data/nb_v2.1/nb_atlas_v2.1_scored_designB.parquet s3://jpm-atacseq-archive-2026/data_processed_nb_integrated/v1.1/
   # Then follow NB teardown pattern (snapshot → archive → terminate)
"""
import argparse
import gc
import os
import sys
import time
from pathlib import Path
from collections import defaultdict

import numpy as np
import polars as pl


# ========================= Config =========================
NNZ_MIN              = 1000      # cell-level pre-filter (universal rule)
EVALUABLE_MIN_CELLS  = 100       # (donor, class) must have ≥ this many cells
DETECTION_MIN_FRAC   = 0.01      # (donor, class, peak) peak "detected" if ≥1% cells access
MIN_DONORS_REP       = 3         # minimum donors for aav_score to activate
CHUNK_SIZE           = 100_000   # cells per streaming chunk
EPSILON              = 1e-9      # safety floor for ratios


def log(msg):
    s = f"[nb_v2.1 {time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(s, flush=True)


# ========================= Phase 1 : filter + inventory =========================
def phase_1_filter_cells(h5ad_path, out_dir):
    """Scan obs + indptr. Filter cells to nnz ≥ 1000. Compute per-(donor, class) cell counts.
    Save kept-cell indices as parquet + per-(donor, class) counts.
    """
    import anndata as ad
    import h5py

    log("Phase 1: nnz filter + evaluability inventory")
    t0 = time.time()

    # Fast indptr read for nnz
    with h5py.File(h5ad_path, "r") as f:
        indptr = f["X/indptr"][:]
    nnz = np.diff(indptr)
    log(f"  n_obs = {len(nnz):,}  mean_nnz = {nnz.mean():.0f}  median = {int(np.median(nnz))}")

    keep = nnz >= NNZ_MIN
    log(f"  keep (nnz ≥ {NNZ_MIN}) = {keep.sum():,} ({100*keep.mean():.1f}%)")

    a = ad.read_h5ad(h5ad_path, backed="r")
    obs = a.obs
    obs_k = obs.loc[keep].copy()
    obs_k["cell_idx"] = np.where(keep)[0]
    log(f"  obs columns: {list(obs.columns)}")

    # (donor × class) cell counts
    dc = obs_k.groupby(["donor_id", "major_class", "study_id"], observed=True).size().reset_index(name="n_cells")
    log(f"  (donor × class × study) groups: {len(dc):,}")

    # Evaluability
    dc["evaluable"] = dc["n_cells"] >= EVALUABLE_MIN_CELLS
    log(f"  evaluable (≥{EVALUABLE_MIN_CELLS} cells) groups: {dc['evaluable'].sum():,}")

    # Save
    pl.from_pandas(dc).write_parquet(out_dir / "donor_class_inventory.parquet")

    # Save kept-cell → donor/class mapping (one row per kept cell)
    cell_map = obs_k[["cell_idx", "donor_id", "major_class", "study_id"]].copy()
    pl.from_pandas(cell_map).write_parquet(out_dir / "kept_cell_map.parquet")
    log(f"  wrote kept_cell_map.parquet ({len(cell_map):,} rows)")

    try: a.file.close()
    except: pass
    log(f"  Phase 1 done in {(time.time()-t0)/60:.1f} min")


# ========================= Phase 2 : per-(donor, class) pseudobulk, streamed =========================
def phase_2_pseudobulk(h5ad_path, out_dir):
    """Stream cells in chunks. For each (donor, class) evaluable group:
       - sum X across its cells → per-peak access_count
       - also record total_cells
       Write one parquet row per (donor × class × peak) with access_count > 0.
    """
    import anndata as ad
    import scipy.sparse as sp

    log("Phase 2: per-donor-class pseudobulk (streaming)")
    t0 = time.time()

    cell_map = pl.read_parquet(out_dir / "kept_cell_map.parquet").to_pandas()
    inventory = pl.read_parquet(out_dir / "donor_class_inventory.parquet").to_pandas()
    evaluable = inventory[inventory["evaluable"]].set_index(["donor_id", "major_class"])

    # (donor, class) → list of kept cell indices
    log("  building donor-class → cell_idx lookup...")
    groups = cell_map.groupby(["donor_id", "major_class"])

    a = ad.read_h5ad(h5ad_path, backed="r")
    n_peaks = a.n_vars

    # For each evaluable (donor, class), accumulate per-peak access counts.
    # We process ONE (donor, class) at a time to keep peak RAM low.
    # Each (donor, class) accumulator = sparse vector of length n_peaks.

    pseudobulk_rows = []  # (donor_id, major_class, study_id, peak_idx, n_cells_access, n_cells_total, fraction_open, label_source_mix)
    done = 0
    total_eval = len(evaluable)

    for (donor, cls), subdf in groups:
        if (donor, cls) not in evaluable.index:
            continue
        idxs = subdf["cell_idx"].values
        study = subdf["study_id"].iloc[0]
        n_total = len(idxs)

        # Read X rows in sorted order (chunked if huge)
        idxs_sorted = np.sort(idxs)
        X = a.X[idxs_sorted.min():idxs_sorted.max()+1]
        if sp.issparse(X):
            # Select the exact rows
            local = idxs_sorted - idxs_sorted.min()
            X_sub = X[local]
            # Binarize (presence/absence) → sum = n_cells accessing each peak
            X_bin = (X_sub > 0).astype(np.int32)
            access = np.asarray(X_bin.sum(axis=0)).flatten()
        else:
            local = idxs_sorted - idxs_sorted.min()
            arr = np.asarray(X)[local]
            access = (arr > 0).astype(np.int32).sum(axis=0)

        # Only store peaks with any access (sparse output)
        nonzero_peaks = np.where(access > 0)[0]
        fracs = access[nonzero_peaks] / n_total
        for pi, nc, fo in zip(nonzero_peaks, access[nonzero_peaks], fracs):
            if fo >= DETECTION_MIN_FRAC:  # record only detected peaks (shrinks file ~100x)
                pseudobulk_rows.append((donor, cls, study, int(pi), int(nc), n_total, float(fo)))

        done += 1
        if done % 50 == 0:
            log(f"    processed {done:,} / {total_eval:,} (donor × class) groups  elapsed={(time.time()-t0)/60:.1f} min")

        # Flush periodically to disk to avoid OOM on very large accumulations
        if len(pseudobulk_rows) > 50_000_000:
            batch_df = pl.DataFrame(
                pseudobulk_rows,
                schema=["donor_id","major_class","study_id","peak_idx","n_cells_access","n_cells_total","fraction_open"],
                orient="row",
            )
            batch_df.write_parquet(out_dir / f"donor_pseudobulk_batch_{done:06d}.parquet")
            log(f"    flushed batch (donor × class × peak rows: {len(pseudobulk_rows):,})")
            pseudobulk_rows = []
            gc.collect()

    # Final flush
    if pseudobulk_rows:
        batch_df = pl.DataFrame(
            pseudobulk_rows,
            schema=["donor_id","major_class","study_id","peak_idx","n_cells_access","n_cells_total","fraction_open"],
            orient="row",
        )
        batch_df.write_parquet(out_dir / f"donor_pseudobulk_batch_final.parquet")

    try: a.file.close()
    except: pass
    log(f"  Phase 2 done in {(time.time()-t0)/60:.1f} min")


# ========================= Phase 3 : per-peak × class aggregation + specificity =========================
def phase_3_aggregate(out_dir):
    """Combine all donor_pseudobulk batches. For each (peak, class) compute:
       n_donors, n_studies, mean_frac, median_frac, max_frac, min_frac,
       total_cells_access, total_cells.
       Then compute cross-class off_target_max, specificity_delta, specificity_ratio,
       log2FC_vs_next_class, aav_score.
    """
    log("Phase 3: aggregate per (peak × class) + specificity")
    t0 = time.time()

    # Load all pseudobulk batches
    batch_files = sorted(out_dir.glob("donor_pseudobulk_batch_*.parquet"))
    log(f"  loading {len(batch_files)} pseudobulk batches...")
    pb = pl.concat([pl.read_parquet(f) for f in batch_files], how="vertical_relaxed")
    log(f"  total rows: {pb.shape[0]:,}")

    # Also join label_source per cell → not easy post-hoc; defer or load from obs.
    # For now, we skip the n_donors_native / n_donors_catlas split (TODO: v2.2).

    # Per (peak × class) aggregation
    log("  aggregating per (peak × class)...")
    agg = pb.group_by(["peak_idx", "major_class"]).agg([
        pl.col("donor_id").n_unique().alias("n_donors"),
        pl.col("study_id").n_unique().alias("n_studies"),
        pl.col("fraction_open").mean().alias("mean_frac"),
        pl.col("fraction_open").median().alias("median_frac"),
        pl.col("fraction_open").max().alias("max_frac"),
        pl.col("fraction_open").min().alias("min_frac"),
        pl.col("n_cells_access").sum().alias("total_cells_access"),
        pl.col("n_cells_total").sum().alias("total_cells"),
    ])
    log(f"  (peak × class) rows: {agg.shape[0]:,}")

    # Off-target: for each (peak, class), max mean_frac over other classes of the same peak
    log("  computing per-peak off_target_max...")
    # Self-join: for each (peak, class), compare to all (peak, other_class)
    sub = agg.select(["peak_idx", "major_class", "mean_frac"]).rename({"major_class": "other_class", "mean_frac": "other_frac"})
    joined = agg.join(sub, on="peak_idx").filter(pl.col("major_class") != pl.col("other_class"))
    off = joined.group_by(["peak_idx", "major_class"]).agg(pl.col("other_frac").max().alias("off_target_max"))
    agg = agg.join(off, on=["peak_idx", "major_class"], how="left").with_columns(
        pl.col("off_target_max").fill_null(0.0)
    )

    # Specificity + aav_score
    agg = agg.with_columns([
        (pl.col("mean_frac") - pl.col("off_target_max")).alias("specificity_delta"),
        (pl.col("mean_frac") / (pl.col("off_target_max") + EPSILON)).alias("specificity_ratio"),
    ]).with_columns(
        (pl.col("specificity_ratio").log(base=2.0)).alias("log2FC_vs_next_class")
    ).with_columns(
        (
            pl.col("mean_frac")
            * (pl.col("specificity_ratio") ** 2)
            * (pl.col("n_donors") >= MIN_DONORS_REP).cast(pl.Float32)
        ).alias("aav_score")
    )

    agg.write_parquet(out_dir / "nb_atlas_v2.1_scored_designB_pre_annot.parquet")
    log(f"  Phase 3 done in {(time.time()-t0)/60:.1f} min")
    return agg


# ========================= Phase 4 : peak annotation (bedtools closest to refgene) =========================
def phase_4_annotate(agg, peaks_bed, refgene_bed, out_dir):
    """Join agg to peak coords; run bedtools closest for nearest_gene + distance; write final parquet."""
    log("Phase 4: peak annotation")
    t0 = time.time()
    import subprocess

    peaks = pl.read_csv(peaks_bed, separator="\t", has_header=False, new_columns=["chrom","start","end"])
    peaks = peaks.with_columns(
        pl.int_range(0, peaks.shape[0]).alias("peak_idx"),
        (pl.col("end") - pl.col("start")).alias("peak_width"),
    ).with_columns(
        (pl.col("chrom") + ":" + pl.col("start").cast(pl.Utf8) + "-" + pl.col("end").cast(pl.Utf8)).alias("peak_id")
    )

    # Run bedtools closest for annotation
    sorted_peaks = peaks.select(["chrom","start","end","peak_idx"]).sort(["chrom","start"])
    sorted_peaks.write_csv(out_dir / "_peaks_sorted.bed", separator="\t", include_header=False)
    sorted_refgene = out_dir / "_refgene_sorted.bed"
    subprocess.run(f"sort -k1,1 -k2,2n {refgene_bed} > {sorted_refgene}", shell=True, check=True)
    closest_tsv = out_dir / "_closest.tsv"
    subprocess.run(
        f"bedtools closest -a {out_dir / '_peaks_sorted.bed'} -b {sorted_refgene} -t first -D a > {closest_tsv}",
        shell=True, check=True
    )

    closest = pl.read_csv(closest_tsv, separator="\t", has_header=False)
    # Columns: chrom, start, end, peak_idx, g_chrom, g_start, g_end, gene_name, ..., distance
    closest = closest.select([
        pl.col("column_4").alias("peak_idx"),
        pl.col("column_8").alias("nearest_gene"),
        pl.col(closest.columns[-1]).alias("distance_to_tss"),
    ])

    peaks = peaks.join(closest, on="peak_idx", how="left")
    peaks = peaks.with_columns(
        pl.when(pl.col("distance_to_tss").abs() >= 2000).then(pl.lit("distal")).otherwise(pl.lit("proximal")).alias("peak_type")
    )

    final = agg.join(peaks, on="peak_idx", how="left")
    OUT = out_dir / "nb_atlas_v2.1_scored_designB.parquet"
    final.write_parquet(OUT)
    log(f"  wrote {OUT}")
    log(f"  shape: {final.shape}")
    log(f"  columns: {final.columns}")
    log(f"  Phase 4 done in {(time.time()-t0)/60:.1f} min")

    # Cleanup
    for f in [out_dir / "_peaks_sorted.bed", sorted_refgene, closest_tsv]:
        try: os.remove(f)
        except: pass


# ========================= Main =========================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--peaks", required=True, help="narrow_union_B.bed")
    ap.add_argument("--refgene", required=True, help="refgene_hg38.bed")
    ap.add_argument("--out", required=True)
    ap.add_argument("--skip-phase", default="", help="comma list: 1,2,3,4")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    skip = set(args.skip_phase.split(",")) if args.skip_phase else set()

    log("====== NB v2.1 Design-B-native scoring start ======")
    log(f"  h5ad: {args.h5ad}")
    log(f"  peaks: {args.peaks}")
    log(f"  refgene: {args.refgene}")
    log(f"  out: {out}")

    t_total = time.time()

    if "1" not in skip:
        phase_1_filter_cells(args.h5ad, out)
    if "2" not in skip:
        phase_2_pseudobulk(args.h5ad, out)
    if "3" not in skip:
        agg = phase_3_aggregate(out)
    else:
        agg = pl.read_parquet(out / "nb_atlas_v2.1_scored_designB_pre_annot.parquet")
    if "4" not in skip:
        phase_4_annotate(agg, args.peaks, args.refgene, out)

    log(f"====== DONE in {(time.time()-t_total)/3600:.1f} hr ======")


if __name__ == "__main__":
    main()
