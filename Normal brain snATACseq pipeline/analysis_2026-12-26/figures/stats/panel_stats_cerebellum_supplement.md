# Cerebellar granule supplement (panel stats)

Source scripts: `supplementary/cerebellum/scripts/step1c → step5`
Source parquet: `nb_scored_cerebellar_subclass_v13_2026-12-29.parquet`

log2FC column: `log2FC_v2_cpm` (cerebellar subclass parquet ships unbounded CPM log2FC)

## Granule
- n_eval median/max: 10.0/10  single_donor_leakage=False
- distal peaks scored: 640,242
- reliable / +sel / +strong: 106,206 / 105,720 / 32,899

## MLI_strict_cereb
- n_eval median/max: None/None  single_donor_leakage=None
- distal peaks scored: 0
- reliable / +sel / +strong: 0 / 0 / 0

## Purkinje_strict_cereb
- n_eval median/max: None/None  single_donor_leakage=None
- distal peaks scored: 0
- reliable / +sel / +strong: 0 / 0 / 0

## Top-1000 Granule candidates
- rows: 1000
- median patient_detection_rate: 1.0000
- median log2FC_v2_cpm_bounded: 3.6655
- median log2FC_v2_cpm: 3.6655
- median cpm_wn_v2: 7.0306
- median aav_score_v2: 0.9492
