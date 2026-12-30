# Cerebellar granule supplement (panel stats)

Source scripts: `supplementary/cerebellum/scripts/step1c → step5`
Source parquet: `nb_scored_cerebellar_subclass_v13_2026-12-29.parquet`

## Granule — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "mean_cpm", "mean_fpc", "cpm_wn_v2", "strength_wn_v2", "log2FC_v2_cpm", "log2FC_v2", "max_other_cpm_wn", "max_other_class", "patient_detection_rate", "n_eval_donors", "n_donors_detect", "width", "width_mult", "chrom", "start", "end", "nearest_gene", "dist_to_tss_signed", "peak_type", "pct_strength", "pct_log2fc", "aav_score_v2", "single_donor_leakage_risk"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Granule"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/cerebellum_subclass/nb_scored_cerebellar_subclass_v13_2026-12-29.parquet]
    PROJECT */25 COLUMNS
    ESTIMATED ROWS: 1248564

This error occurred with the following context stack:
	[1] 'select'
)

## MLI_strict_cereb — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "mean_cpm", "mean_fpc", "cpm_wn_v2", "strength_wn_v2", "log2FC_v2_cpm", "log2FC_v2", "max_other_cpm_wn", "max_other_class", "patient_detection_rate", "n_eval_donors", "n_donors_detect", "width", "width_mult", "chrom", "start", "end", "nearest_gene", "dist_to_tss_signed", "peak_type", "pct_strength", "pct_log2fc", "aav_score_v2", "single_donor_leakage_risk"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "MLI_strict_cereb"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/cerebellum_subclass/nb_scored_cerebellar_subclass_v13_2026-12-29.parquet]
    PROJECT */25 COLUMNS
    ESTIMATED ROWS: 1248564

This error occurred with the following context stack:
	[1] 'select'
)

## Purkinje_strict_cereb — skipped (unable to find column "log2FC_v2_cpm_bounded"; valid columns: ["peak_idx", "major_class", "mean_cpm", "mean_fpc", "cpm_wn_v2", "strength_wn_v2", "log2FC_v2_cpm", "log2FC_v2", "max_other_cpm_wn", "max_other_class", "patient_detection_rate", "n_eval_donors", "n_donors_detect", "width", "width_mult", "chrom", "start", "end", "nearest_gene", "dist_to_tss_signed", "peak_type", "pct_strength", "pct_log2fc", "aav_score_v2", "single_donor_leakage_risk"]

Resolved plan until failure:

	---> FAILED HERE RESOLVING 'select' <---
FILTER col("peak_type") == "distal"
FROM
  FILTER col("major_class") == "Purkinje_strict_cereb"
  FROM
    Parquet SCAN [/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/cerebellum_subclass/nb_scored_cerebellar_subclass_v13_2026-12-29.parquet]
    PROJECT */25 COLUMNS
    ESTIMATED ROWS: 1248564

This error occurred with the following context stack:
	[1] 'select'
)

## Top-1000 Granule candidates
- rows: 1000
- median log2FC_v2_cpm_bounded: 3.6655
- median cpm_wn_v2: 7.0306
- median aav_score_v2: 0.9492
