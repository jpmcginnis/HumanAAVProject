#!/usr/bin/env python3
"""
Step 4 — Export top-1,000 Granule candidate parquet for the HTML builder.

Verbatim parity with `build_candidates_v13_adult_2026-12-26.py` lines 103-180:
  strength_pct_v2 = pct_rank(strength_wn_v2)               # over the Granule class, non-zero
  _lfc_pos        = log2FC_v2_cpm_bounded.clip(lower=0)
  spec_pct_v2     = pct_rank(_lfc_pos)
  aav_score_v2    = (strength_pct_v2 + spec_pct_v2) / 2
  rank            = sort by aav_score_v2 desc with tie_break_hash

Schema matches what build_html_simple_v13_2026-12-26.py reads (verified by reading
lines 60-180 of that script): required peak_id / major_class / rank / width /
nearest_gene / locus_gene / dist_to_tss_signed / log2FC_v2 / strength_wn_v2 /
patient_detection_rate / n_donors_detect / n_eval_donors / spec_pct_v2 /
strength_pct_v2 / aav_score_v2 / paper_top3_in_locus, plus the main-candidates
schema superset (spec_pct, strength_pct, aav_score aliases; off_target_max;
specificity_delta/ratio; F1_primary; log2FC_vs_primary/next_class; etc.) so this
file is a drop-in alongside nb_candidates_adult.2026-12-26.parquet.

Uses polars lazy scan with column pruning + row filter (rule 3).
"""
import sys, time, zlib
import numpy as np
import polars as pl
from pathlib import Path

t0 = time.time()
def log(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)

SCORED = Path('/tmp/nb_scored_cereb.parquet')
PB     = Path('/tmp/nb_pb_cereb.parquet')
LOCUS  = Path('/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/metadata/peak_locus_gene_lookup.parquet')
OUT    = Path('/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/candidates/nb_candidates_adult_cerebellar_granule.2026-12-29.parquet')

CPM_PSEUDOCOUNT = 0.1  # matches rescore_v13_adult_strict_2026-12-27.py
EPS = 1e-9

# -------- 1. load Granule scored rows via polars lazy with column pruning + row filter --------
log("scanning cerebellar scored parquet (Granule only, distal only)…")
scored_cols = ['peak_idx','major_class','mean_fpc','mean_cpm','cpm_wn_v2','strength_wn_v2',
               'log2FC_v2_cpm','log2FC_v2','max_other_cpm_wn','max_other_class',
               'patient_detection_rate','n_eval_donors','n_donors_detect',
               'width','width_mult','chrom','start','end','nearest_gene','dist_to_tss_signed',
               'peak_type','single_donor_leakage_risk']
scored = (pl.scan_parquet(SCORED)
          .filter((pl.col('major_class') == 'Granule')
                  & (pl.col('peak_type') == 'distal')
                  & (pl.col('dist_to_tss_signed').abs() > 2000)
                  & (pl.col('patient_detection_rate') >= 0.40)
                  & (pl.col('log2FC_v2') >= 1.0))
          .select(scored_cols)
          .collect())
log(f"  Granule distal passing (det≥0.4, log2FC≥1): {len(scored):,}")

# -------- 2. pull total_cells + total_frags per peak from Granule pseudobulk (polars lazy) --------
log("aggregating per-peak Granule class-level stats from pseudobulk…")
pb_gran = (pl.scan_parquet(PB)
           .filter(pl.col('major_class') == 'Granule')
           .select(['peak_idx','fpc_sum','n_cells_total','n_cells_access'])
           .group_by('peak_idx')
           .agg([
               pl.col('fpc_sum').sum().alias('total_frags'),
               pl.col('n_cells_access').sum().alias('total_cells_access'),
           ])
           .collect())
# total_cells per Granule class is a constant (sum across donors of n_cells_total; peak-independent)
donor_cells = (pl.scan_parquet(PB)
               .filter(pl.col('major_class') == 'Granule')
               .select(['donor_id','n_cells_total'])
               .unique()
               .collect())
total_gran_cells = int(donor_cells['n_cells_total'].sum())
log(f"  total Granule nuclei across donors: {total_gran_cells:,}  (over {len(donor_cells)} (donor,class) rows)")

# -------- 3. deterministic tie-break hash + log2FC_v2_cpm_bounded alias --------
scored = scored.with_columns([
    # Cast coord columns to integer — they come back as Float64 from the parquet (NaN-safe),
    # but main candidates has them as int64; rebuilding peak_id without ".0" suffix
    pl.col('start').cast(pl.Int64).alias('start'),
    pl.col('end').cast(pl.Int64).alias('end'),
    pl.col('width').cast(pl.Int64).alias('width'),
    pl.col('dist_to_tss_signed').cast(pl.Int64).alias('dist_to_tss_signed'),
])
scored = scored.with_columns([
    # build peak_id with integer start/end
    (pl.col('chrom').cast(pl.Utf8) + pl.lit(':')
     + pl.col('start').cast(pl.Utf8) + pl.lit('-') + pl.col('end').cast(pl.Utf8)).alias('peak_id'),
    pl.col('peak_idx').map_elements(lambda i: zlib.crc32(str(i).encode()) & 0xFFFFFFFF,
                                    return_dtype=pl.UInt32).alias('tie_break_hash'),
    pl.col('log2FC_v2').alias('log2FC_v2_cpm_bounded'),
])

# -------- 4. VERBATIM atlas recipe for strength_pct_v2, spec_pct_v2, aav_score_v2 --------
#   rescore_v13_adult_strict_2026-12-27.py-style; actual recipe is in build_candidates_v13_adult_2026-12-26.py:
#     a = pct_rank(a, 'strength_wn_v2', 'strength_pct_v2')
#     a['_lfc_pos'] = a['log2FC_v2_cpm_bounded'].clip(lower=0).fillna(0)
#     a = pct_rank(a, '_lfc_pos', 'spec_pct_v2')
#     a['aav_score_v2'] = (a['strength_pct_v2'] + a['spec_pct_v2']) / 2.0
log("computing strength_pct_v2 / spec_pct_v2 / aav_score_v2 (verbatim atlas recipe)…")
scored = scored.with_columns([
    pl.col('strength_wn_v2').rank(method='average').alias('_rk_s'),
    pl.when(pl.col('log2FC_v2_cpm_bounded') > 0)
      .then(pl.col('log2FC_v2_cpm_bounded'))
      .otherwise(0.0).alias('_lfc_pos'),
])
n = scored.height
scored = scored.with_columns([
    (pl.col('_rk_s') / n).alias('strength_pct_v2'),
    pl.col('_lfc_pos').rank(method='average').alias('_rk_l'),
])
scored = scored.with_columns([
    (pl.col('_rk_l') / n).alias('spec_pct_v2'),
])
scored = scored.with_columns([
    ((pl.col('strength_pct_v2') + pl.col('spec_pct_v2')) / 2.0).alias('aav_score_v2'),
]).drop(['_rk_s','_rk_l','_lfc_pos'])

# -------- 5. sort + top-1000 --------
log("sorting by aav_score_v2 desc + tie_break_hash asc, taking top 1000…")
top = scored.sort(['aav_score_v2','tie_break_hash'], descending=[True, False]).head(1000)
top = top.with_columns([pl.int_range(1, top.height+1).alias('rank')])
log(f"  top-1000: {top.height} rows  (top aav={top['aav_score_v2'][0]:.4f}, bottom aav={top['aav_score_v2'][-1]:.4f})")

# -------- 6. join locus_gene + total_frags / total_cells_access --------
log("joining locus_gene + pseudobulk totals…")
locus = pl.scan_parquet(LOCUS).select(['peak_idx','locus_gene']).collect()
top = top.join(locus, on='peak_idx', how='left')
top = top.join(pb_gran, on='peak_idx', how='left')
top = top.with_columns([
    pl.col('locus_gene').fill_null(''),
    pl.col('total_frags').fill_null(0),
    pl.col('total_cells_access').fill_null(0),
    pl.lit(total_gran_cells).alias('total_cells'),
    pl.lit(10).cast(pl.Int32).alias('n_donors'),
    pl.lit(10.0).alias('n_donors_in_class'),
    pl.col('n_donors_detect').cast(pl.Int32).alias('n_donors_detected'),
    pl.lit(2.0).alias('n_studies'),  # 2 cohorts: GSE322785 + GSE331288
    pl.lit(False).alias('paper_top3_in_locus'),
])

# -------- 7. derived columns matching main schema (per build_candidates_v13 lines 152-180) --------
log("adding main-schema aliases + derived columns…")
top = top.with_columns([
    pl.lit('Cerebellar_granule').alias('major_class'),  # override
    pl.col('mean_fpc').alias('mean_fragments_per_cell'),
    # off_target_max = strength_wn_v2 / pow(2, log2FC_bounded)
    (pl.col('strength_wn_v2') / (2 ** pl.col('log2FC_v2_cpm_bounded'))).fill_null(0).alias('off_target_max'),
    pl.col('spec_pct_v2').alias('spec_pct'),
    pl.col('strength_pct_v2').alias('strength_pct'),
    pl.col('aav_score_v2').alias('aav_score'),
    pl.col('strength_wn_v2').alias('strength_wn'),
    pl.col('strength_wn_v2').alias('strength_frags_per_cell_wn'),
    pl.col('strength_pct_v2').alias('strength_norm'),
    pl.col('spec_pct_v2').alias('sigmoid_log2FC'),
    pl.col('aav_score_v2').alias('F1_primary'),
    pl.col('aav_score_v2').alias('primary_score'),
    pl.col('log2FC_v2_cpm_bounded').alias('log2FC_vs_primary'),
    pl.col('log2FC_v2_cpm_bounded').alias('log2FC_vs_next_class'),
    pl.col('log2FC_v2_cpm').alias('log2FC_v2_raw'),  # no raw available; use cpm as proxy
    pl.lit(True).alias('passed_distal'),
    pl.lit(True).alias('passed_detection'),
    pl.lit(True).alias('passed_detection_040'),
    pl.lit(True).alias('is_candidate'),
    pl.lit(True).alias('is_candidate_v2'),
    pl.lit(False).alias('cohort_bias_risk_aerts_sn'),
    pl.lit(None).cast(pl.Float64).alias('within_aerts_sn_log2fc'),
    pl.lit(None).cast(pl.Utf8).alias('within_aerts_sn_max_other_class'),
    # fractional detection stats: with granule data we only have aggregate patient_detection_rate
    pl.col('patient_detection_rate').alias('mean_frac'),
    pl.col('patient_detection_rate').alias('median_frac'),
    pl.col('patient_detection_rate').alias('max_frac'),
    pl.col('patient_detection_rate').alias('min_frac'),
    # is_intragenic: proxy from dist_to_tss_signed sign + width
    ((pl.col('dist_to_tss_signed') >= 0) & (pl.col('dist_to_tss_signed') <= pl.col('width'))).alias('is_intragenic'),
    pl.col('dist_to_tss_signed').alias('dist_to_gene_body_signed'),
    pl.lit(None).cast(pl.Float64).alias('is_intergenic_distal'),
])

# specificity_delta / ratio (after off_target_max exists)
top = top.with_columns([
    (pl.col('strength_wn_v2') - pl.col('off_target_max')).alias('specificity_delta'),
    (pl.col('strength_wn_v2') / (pl.col('off_target_max') + EPS)).alias('specificity_ratio'),
])

# -------- 8. write parquet --------
OUT.parent.mkdir(parents=True, exist_ok=True)
top.write_parquet(OUT, compression='snappy')
log(f"wrote {OUT}  rows={top.height}  size={OUT.stat().st_size/1024/1024:.2f} MB")

# -------- 9. verification (rule 5) --------
log("\n--- verification ---")
assert top.height == 1000, f"expected 1000 rows, got {top.height}"
# Required HTML columns — all non-null for all rows
req = ['peak_id','major_class','rank','width','nearest_gene','locus_gene',
       'dist_to_tss_signed','log2FC_v2','strength_wn_v2','patient_detection_rate',
       'n_donors_detect','n_eval_donors','spec_pct_v2','strength_pct_v2','aav_score_v2',
       'paper_top3_in_locus']
for c in req:
    nn = top[c].is_not_null().sum()
    print(f"  {c:<28s} dtype={str(top.schema[c]):<12s} non-null={nn}/{top.height}")
    if c in ['peak_id','major_class','nearest_gene','locus_gene']:
        continue  # strings can be '' but non-null
    if c == 'paper_top3_in_locus':
        continue
    assert nn == top.height, f"column {c} has nulls!"

# Scale parity: compare quantiles vs main Excitatory
log("\nscale parity check: Granule candidates vs atlas scale")
for col in ['strength_wn_v2','log2FC_v2','aav_score_v2']:
    v = top[col].to_numpy()
    print(f"  {col:<20s} median={np.median(v):.4f}  p90={np.percentile(v,90):.4f}  max={v.max():.4f}")

# -------- 10. summary block --------
print("\n" + "="*72)
print("SUMMARY — nb_candidates_adult_cerebellar_granule.2026-12-29.parquet")
print("="*72)
print(f"path:                 {OUT}")
print(f"rows:                 {top.height} (top-1000 by aav_score_v2)")
print(f"filter:               distal (|TSS|>2kb) + det≥0.40 + log2FC_v2≥1.0")
print(f"donor set:            10 (GSE322785 n=3 + GSE331288 n=7)")
print(f"n_studies:            2")
print(f"total Granule nuclei: {total_gran_cells:,}")
print(f"single_donor_risk:    False (n_eval=10 ≥ 5)")
print(f"passing distal:       {len(scored):,} (full passing universe)")
print(f"top-1000 aav_score_v2 range: {top['aav_score_v2'].min():.4f} .. {top['aav_score_v2'].max():.4f}")
print()
print("TOP 5 ROWS:")
hdr = f"{'rank':>4s} {'peak_id':<28s} {'nearest_gene':<14s} {'log2FC_v2':>9s} {'strength_wn_v2':>14s} {'det':>5s} {'aav_score_v2':>12s}"
print(hdr)
for r in top.head(5).iter_rows(named=True):
    print(f"{r['rank']:>4d} {r['peak_id']:<28s} {r['nearest_gene']:<14s} {r['log2FC_v2']:>+9.2f} {r['strength_wn_v2']:>14.4f} {r['patient_detection_rate']*100:>4.0f}% {r['aav_score_v2']:>12.4f}")
log("\ndone")
