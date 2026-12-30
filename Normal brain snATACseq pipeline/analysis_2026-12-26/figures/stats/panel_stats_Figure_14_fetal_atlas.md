# Figure 14 — Fetal atlas (panel stats)

Source script: `build_figure14_fetal_v13_2026-12-26.py` (Option B rebuild 2026-12-27)
Source parquet: `nb_scored_fetal_v13_2026-12-26.parquet`
Classes (8): Astrocyte, Excitatory, Immature_neuron, Inhibitory, Mural, OPC, Progenitor, Unclassified

## Astrocyte  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Astrocyte"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_fetal_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 990513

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
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_fetal_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 990513

This error occurred with the following context stack:
	[1] 'select'
)

## Immature_neuron  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Immature_neuron"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_fetal_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 990513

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
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_fetal_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 990513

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
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_fetal_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 990513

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
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_fetal_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 990513

This error occurred with the following context stack:
	[1] 'select'
)

## Progenitor  — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "sum_fpc", "sum_cpm", "n_det", "tot_frag", "n_eval_donors", "mean_fpc", "mean_cpm", "patient_detection_rate", "width", "chrom", "start", "end", "peak_id", "nearest_gene", "peak_type", "dist_to_tss_signed", "width_mult", "strength_wn_v2", "cpm_wn_v2", "log2FC_v2_cpm", "log2FC_v2_raw", "log2FC_v2", "mean_fragments_per_cell", "single_donor_leakage_risk", "tie_break_hash", "strength_pct_v2", "spec_pct_v2", "aav_score_v2"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Progenitor"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_fetal_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 990513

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
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_fetal_v13_2026-12-26.parquet]
    PROJECT */30 COLUMNS
    ESTIMATED ROWS: 990513

This error occurred with the following context stack:
	[1] 'select'
)

