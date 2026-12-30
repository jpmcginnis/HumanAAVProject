"""Per-cell-type TSV builder for v1.3 (2026-12-26).

Splits the candidate top-1000 parquet into per-class TSVs. Excludes Unclassified +
residual catch-all classes from user-facing TSVs. Uses public naming:
nb_<type>.YYYY-MM-DD.descriptor.tsv.
"""
import polars as pl
from pathlib import Path

ROOT = Path('/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26')
OUT  = ROOT / 'per_cell_type_top1000'
OUT.mkdir(exist_ok=True, parents=True)

DATE = '2026-12-26'
STAGES = {
    'adult':      ROOT / 'candidates/nb_candidates_adult.2026-12-26.parquet',
    'adolescent': ROOT / 'candidates/nb_candidates_adolescent.2026-12-26.parquet',
    'fetal':      ROOT / 'candidates/nb_candidates_fetal.2026-12-26.parquet',
}

# v1.3 adds log2FC_v2_cpm_bounded (= min(global, within_aerts_sn) for DA; = global otherwise)
# and cohort_bias_risk_aerts_sn / single_donor_leakage_risk flags
PUBLIC_COLS = [
    'rank', 'peak_id', 'chrom', 'start', 'end', 'width',
    'nearest_gene', 'locus_gene', 'dist_to_tss_signed',
    'strength_wn_v2',
    'log2FC_v2', 'log2FC_v2_cpm_bounded', 'log2FC_v2_cpm_global',
    'within_aerts_sn_log2fc', 'within_aerts_sn_max_other_class',
    'cohort_bias_risk_aerts_sn', 'single_donor_leakage_risk',
    'patient_detection_rate',
    'strength_pct_v2', 'spec_pct_v2', 'aav_score_v2',
    'n_eval_donors', 'n_donors_detect', 'paper_top3_in_locus',
    'next_class',
]

for stage, path in STAGES.items():
    cand = pl.read_parquet(path)
    if 'peak_id' not in cand.columns:
        cand = cand.with_columns(
            (pl.col('chrom') + ':' + pl.col('start').cast(pl.Utf8) + '-' + pl.col('end').cast(pl.Utf8)).alias('peak_id')
        )
    cols = [c for c in PUBLIC_COLS if c in cand.columns]
    DROP_USER_FACING = ['Unclassified']
    if stage == 'adult':
        DROP_USER_FACING += ['Neuron_other', 'Progenitor']
    cand = cand.filter(~pl.col('major_class').is_in(DROP_USER_FACING))
    classes = sorted(cand['major_class'].unique().to_list())
    print(f"\n{stage}: {len(cand):,} rows, {len(classes)} classes")
    for cls in classes:
        s = cand.filter(pl.col('major_class')==cls).select(cols).sort('rank')
        out = OUT / f"nb_candidates_{stage}.{DATE}.{cls}.tsv"
        s.write_csv(out, separator='\t')
        print(f"  {cls:<18} {s.height:>5} rows → {out.name}")
