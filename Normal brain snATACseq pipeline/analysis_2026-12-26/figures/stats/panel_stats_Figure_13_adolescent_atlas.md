# Figure 13 — Adolescent atlas (panel stats)

Source script: `build_figure13_adolescent_v13_2026-12-26.py` (Option B rebuild 2026-12-27)
Source parquet: `nb_scored_adolescent_v13_2026-12-26.parquet`
Classes (9): Astrocyte, Endothelial, Excitatory, Inhibitory, Microglia, Mural, OPC, Oligodendrocyte, Unclassified

## Astrocyte  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Astrocyte"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adolescent_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 3889226

This error occurred with the following context stack:
	[1] 'select'
)

## Endothelial  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Endothelial"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adolescent_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 3889226

This error occurred with the following context stack:
	[1] 'select'
)

## Excitatory  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Excitatory"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adolescent_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 3889226

This error occurred with the following context stack:
	[1] 'select'
)

## Inhibitory  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Inhibitory"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adolescent_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 3889226

This error occurred with the following context stack:
	[1] 'select'
)

## Microglia  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Microglia"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adolescent_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 3889226

This error occurred with the following context stack:
	[1] 'select'
)

## Mural  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Mural"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adolescent_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 3889226

This error occurred with the following context stack:
	[1] 'select'
)

## OPC  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "OPC"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adolescent_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 3889226

This error occurred with the following context stack:
	[1] 'select'
)

## Oligodendrocyte  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Oligodendrocyte"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adolescent_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 3889226

This error occurred with the following context stack:
	[1] 'select'
)

## Unclassified  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Unclassified"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adolescent_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 3889226

This error occurred with the following context stack:
	[1] 'select'
)

