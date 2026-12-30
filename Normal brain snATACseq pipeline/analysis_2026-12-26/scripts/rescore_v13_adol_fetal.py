"""v1.3 Option B re-score for Adolescent + Fetal stages.

Applies the 8-class canonical denominator (Astrocyte, Dopaminergic, Endothelial,
Excitatory, Inhibitory, Microglia, Oligodendrocyte, OPC) — Immune_other,
Neuron_other, Unclassified excluded symmetrically — to the per-stage donor pools
on the v1.3 1.66M peak axis.

Differences from adult rescore (rescore_v13_final.py):
  - Stage-specific donor filter via master_donors.tsv (stage ∈ {adolescent, fetal})
  - DENOM_N_EVAL_MIN relaxed to 2 (adol/fetal have small evaluable pools)
  - Canonical denom pool = canonical ∩ (classes present with n_eval >= 2)
  - Non-canonical classes (Mural, Immature_neuron, Progenitor, etc.) scored as
    targets but excluded from the denom pool (Option B symmetry)
  - CPM log2FC with pseudocount 0.1 (same as adult)
  - Width-normalized strength + CPM
  - strength_pct_v2, spec_pct_v2 per class
  - aav_score_v2 = arithmetic mean of ranks

Outputs:
  parquets/nb_scored_adolescent_v13_2026-12-26.parquet
  parquets/nb_scored_fetal_v13_2026-12-26.parquet
"""
import polars as pl
import pandas as pd
import numpy as np
import re, time, zlib
from pathlib import Path

ROOT = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26")
PB_PATH = ROOT / "parquets/nb_donor_pseudobulk_v13_2026-12-26.parquet"
META_PATH = Path("/private/tmp/claude-501/s/105924368043/scratchpad/aerts_pathalpha_output/peak_metadata.new.parquet")
MASTER_TSV = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/metadata/nb_atlas_master_donors.tsv")

EVAL_MIN_CELLS = 50
DENOM_N_EVAL_MIN = 2
CANONICAL_CLASSES = {"Astrocyte", "Dopaminergic", "Endothelial", "Excitatory",
                     "Inhibitory", "Microglia", "Oligodendrocyte", "OPC"}
DENOM_EXCLUDE_CLASSES = {"Unclassified", "Neuron_other", "Immune_other"}
CPM_PSEUDOCOUNT = 0.1
RAW_PSEUDOCOUNT = 1e-4
LEAKAGE_FLOOR = 5

t0 = time.time()
def log(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)

# --- Stage mapping ---
log("Loading master donors for stage mapping...")
m = pd.read_csv(MASTER_TSV, sep='\t')
m_main = m[(m['track'] == 'main') & (m['included'] == 'YES')][
    ['cohort_slug', 'donor_id', 'stage']].drop_duplicates(subset=['cohort_slug', 'donor_id'])

# --- Peak metadata ---
log("Loading peak metadata...")
meta = pl.read_parquet(META_PATH).select(
    ["peak_idx", "peak_id", "chrom", "start", "end", "width",
     "nearest_gene", "dist_to_tss_signed", "peak_type"])
log(f"  peaks: {meta.height:,}")

# --- Build per-stage parquets ---
for STAGE in ["adolescent", "fetal"]:
    log(f"\n{'='*60}\n{STAGE.upper()}\n{'='*60}")

    stage_donors = m_main[m_main['stage'] == STAGE][['cohort_slug', 'donor_id']].copy()
    log(f"  stage donors in master: {len(stage_donors)}")

    # Pseudobulk donor list (strip Aerts suffix for match)
    pb_donors = (pl.scan_parquet(PB_PATH)
                 .select(['donor_id', 'study_id']).unique().collect().to_pandas())
    def canon(r):
        if r['study_id'].startswith('zen-19-aerts-pd-'):
            return re.sub(r'_(SN|CC)$', '', r['donor_id'])
        return r['donor_id']
    pb_donors['donor_key'] = pb_donors.apply(canon, axis=1)
    pb_stage = pb_donors.merge(
        stage_donors, left_on=['study_id', 'donor_key'],
        right_on=['cohort_slug', 'donor_id'], how='inner', suffixes=('', '_m'))
    log(f"  pb donors matched to this stage: {len(pb_stage)}")
    keep_donor_ids = set(pb_stage['donor_id'].tolist())

    # --- Inventory for this stage (evaluability) ---
    log("  Building inventory...")
    inv_full = (pl.scan_parquet(PB_PATH)
                .filter(pl.col('donor_id').is_in(list(keep_donor_ids)))
                .group_by(['donor_id', 'major_class', 'study_id'])
                .agg(pl.col('n_cells_total').max().alias('n_cells'))
                .collect(engine='streaming'))
    eval_donors = inv_full.filter(pl.col('n_cells') >= EVAL_MIN_CELLS)
    log(f"  evaluable (donor×class, n_cells>={EVAL_MIN_CELLS}): {eval_donors.height:,}")

    n_eval_per_class = eval_donors.group_by('major_class').agg(
        pl.len().alias('n_eval_donors'))
    log("  n_eval by class:")
    with pl.Config(tbl_rows=30):
        print(n_eval_per_class.sort('n_eval_donors', descending=True))

    # Denom pool: canonical ∩ classes present with n_eval >= 2
    denom_classes = (
        n_eval_per_class
        .filter(pl.col('n_eval_donors') >= DENOM_N_EVAL_MIN)
        .filter(~pl.col('major_class').is_in(list(DENOM_EXCLUDE_CLASSES)))
        .filter(pl.col('major_class').is_in(list(CANONICAL_CLASSES)))
        ['major_class'].to_list()
    )
    log(f"\n  Denom pool (Option B canonical, n_eval>={DENOM_N_EVAL_MIN}): {sorted(denom_classes)}")

    # --- Aggregate pseudobulk per (peak, class) ---
    log("  Aggregating...")
    pb = pl.scan_parquet(PB_PATH).filter(pl.col('donor_id').is_in(list(keep_donor_ids)))
    eval_keys = eval_donors.select(['donor_id', 'major_class', 'study_id']).with_columns(
        pl.lit(True).alias('is_eval'))
    pb = pb.join(eval_keys.lazy(), on=['donor_id', 'major_class', 'study_id'], how='inner')

    donor_tot = (pb.group_by(['donor_id', 'major_class', 'study_id'])
                 .agg(pl.col('frag_sum').sum().alias('donor_class_total_frags'))
                 .collect(engine='streaming'))

    pb2 = (pb.join(donor_tot.lazy(),
                   on=['donor_id', 'major_class', 'study_id'], how='inner')
           .with_columns([
               (pl.col('frag_sum') / pl.col('n_cells_total')).alias('fpc'),
               (1_000_000 * pl.col('frag_sum') / pl.col('donor_class_total_frags')).alias('cpm'),
               (pl.col('n_cells_access') > 0).cast(pl.Int32).alias('is_detected'),
           ]))

    agg = (pb2.group_by(['peak_idx', 'major_class'])
           .agg([
               pl.col('fpc').sum().alias('sum_fpc'),
               pl.col('cpm').sum().alias('sum_cpm'),
               pl.col('is_detected').sum().alias('n_det'),
               pl.col('frag_sum').sum().alias('tot_frag'),
           ])
           .collect(engine='streaming'))
    agg = agg.join(n_eval_per_class, on='major_class', how='left')
    agg = agg.with_columns([
        (pl.col('sum_fpc') / pl.col('n_eval_donors')).alias('mean_fpc'),
        (pl.col('sum_cpm') / pl.col('n_eval_donors')).alias('mean_cpm'),
        (pl.col('n_det') / pl.col('n_eval_donors')).alias('patient_detection_rate'),
    ])
    log(f"  agg rows: {agg.height:,}")

    sc = agg.join(meta.select(['peak_idx', 'width', 'chrom', 'start', 'end',
                               'peak_id', 'nearest_gene', 'peak_type',
                               'dist_to_tss_signed']), on='peak_idx', how='left')
    sc = sc.with_columns([
        pl.col('width').fill_null(500),
        pl.when(pl.col('width') <= 500).then(1.0).otherwise(500.0 / pl.col('width')).alias('width_mult'),
    ]).with_columns([
        (pl.col('mean_fpc') * pl.col('width_mult')).alias('strength_wn_v2'),
        (pl.col('mean_cpm') * pl.col('width_mult')).alias('cpm_wn_v2'),
    ])

    # --- log2FC CPM (Option B pool) ---
    log(f"  Computing log2FC_v2_cpm (pool={len(denom_classes)}, pseudo={CPM_PSEUDOCOUNT})")
    sc_pd = sc.to_pandas()

    piv_cpm = sc_pd[sc_pd['major_class'].isin(denom_classes)].pivot_table(
        index='peak_idx', columns='major_class', values='cpm_wn_v2', fill_value=0.0)[denom_classes]
    piv_arr_cpm = piv_cpm.values
    piv_idx = piv_cpm.index.values

    piv_raw = sc_pd[sc_pd['major_class'].isin(denom_classes)].pivot_table(
        index='peak_idx', columns='major_class', values='strength_wn_v2', fill_value=0.0
    )[denom_classes].reindex(piv_idx).values

    log(f"  pivot: {piv_arr_cpm.shape}")

    log2fc_rows = []
    for cls in sc_pd['major_class'].unique():
        if cls in denom_classes:
            ci = denom_classes.index(cls)
            tgt_cpm = piv_arr_cpm[:, ci]
            tgt_raw = piv_raw[:, ci]
            others_cpm = np.delete(piv_arr_cpm, ci, axis=1)
            others_raw = np.delete(piv_raw, ci, axis=1)
        else:
            sub_cpm = sc_pd[sc_pd['major_class'] == cls].set_index('peak_idx')['cpm_wn_v2']
            sub_raw = sc_pd[sc_pd['major_class'] == cls].set_index('peak_idx')['strength_wn_v2']
            tgt_cpm = np.array([sub_cpm.get(pk, 0.0) for pk in piv_idx])
            tgt_raw = np.array([sub_raw.get(pk, 0.0) for pk in piv_idx])
            others_cpm = piv_arr_cpm
            others_raw = piv_raw
        max_other_cpm = others_cpm.max(axis=1) if others_cpm.shape[1] else np.zeros_like(tgt_cpm)
        max_other_raw = others_raw.max(axis=1) if others_raw.shape[1] else np.zeros_like(tgt_raw)
        lfc_cpm = np.log2((tgt_cpm + CPM_PSEUDOCOUNT) / (max_other_cpm + CPM_PSEUDOCOUNT))
        lfc_raw = np.log2((tgt_raw + RAW_PSEUDOCOUNT) / (max_other_raw + RAW_PSEUDOCOUNT))
        for pk, vc, vr in zip(piv_idx, lfc_cpm, lfc_raw):
            log2fc_rows.append((int(pk), cls, float(vc), float(vr)))

    lfc_df = pd.DataFrame(log2fc_rows, columns=['peak_idx', 'major_class', 'log2FC_v2_cpm', 'log2FC_v2_raw'])
    sc_pd = sc_pd.merge(lfc_df, on=['peak_idx', 'major_class'], how='left')

    # Keep backward-compat log2FC_v2 column (= CPM version, Option B)
    sc_pd['log2FC_v2'] = sc_pd['log2FC_v2_cpm']
    # Also keep mean_fragments_per_cell name for figure-script compat
    sc_pd['mean_fragments_per_cell'] = sc_pd['mean_fpc']

    # --- Single-donor leakage risk flag ---
    n_eval_dict = dict(zip(n_eval_per_class['major_class'].to_list(),
                            n_eval_per_class['n_eval_donors'].to_list()))
    sc_pd['single_donor_leakage_risk'] = sc_pd['major_class'].map(
        lambda c: int(n_eval_dict.get(c, 0)) < LEAKAGE_FLOOR)

    # --- Deterministic tie-break ---
    peak_idx_arr = sc_pd['peak_idx'].to_numpy()
    sc_pd['tie_break_hash'] = np.array(
        [zlib.crc32(int(pk).to_bytes(4, 'big')) for pk in peak_idx_arr], dtype=np.uint32)

    # --- Per-class percentile ranks ---
    log("  Computing per-class percentile ranks...")
    sc_pd['strength_pct_v2'] = sc_pd.groupby('major_class')['strength_wn_v2'].rank(pct=True)
    sc_pd['spec_pct_v2'] = sc_pd.groupby('major_class')['log2FC_v2_cpm'].rank(pct=True)
    sc_pd['aav_score_v2'] = (sc_pd['strength_pct_v2'] + sc_pd['spec_pct_v2']) / 2.0

    # --- Write ---
    out_path = ROOT / f"parquets/nb_scored_{STAGE}_v13_2026-12-26.parquet"
    pl.from_pandas(sc_pd).write_parquet(out_path, compression='zstd')
    log(f"  wrote {out_path.name} ({sc_pd.shape[0]:,} rows, {out_path.stat().st_size/1e6:.1f} MB)")

    # --- Landscape ---
    log(f"\n  Landscape (log2FC_cpm>=1, det>=0.40, distal):")
    for cls in sorted(sc_pd['major_class'].unique()):
        n = len(sc_pd[(sc_pd['major_class'] == cls) &
                     (sc_pd['log2FC_v2_cpm'] >= 1) &
                     (sc_pd['patient_detection_rate'] >= 0.40) &
                     (sc_pd['peak_type'] == 'distal')])
        flag = "⚠" if n_eval_dict.get(cls, 0) < LEAKAGE_FLOOR else " "
        log(f"    {flag} {cls:<18} {n:>8,}")

log(f"\nDONE in {time.time()-t0:.0f}s")
