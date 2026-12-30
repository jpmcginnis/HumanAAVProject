# Saturation suite — v1.3 full (panel stats)

Source script: `nb_saturation_full_v13_2026-12-27.py`
Summary JSON: `nb_saturation_v13_full_summary.json`

- **axis**: v1.3 1,658,725-peak union, strict stage==adult donor pool, Option B log2FC
- **generated**: 2026-12-27
- **n_perms_donor**: 50
- **n_perms_cohort**: 100
- **N_grid**: [5, 10, 15, 20, 30, 50, 75, 100, 150, 200, 250, 300, 350, 400]
- **n_eval_reconciliation**: [{"class": "Astrocyte", "scored_n_eval": 403, "all_ge50": 416, "strict_adult_ge50": 403, "nonadult_delta": 13}, {"class": "B_cell", "scored_n_eval": 4, "all_ge50": 4, "strict_adult_ge50": 4, "nonadult_delta": 0}, {"class": "Cholinergic", "scored_n_eval": 4, "all_ge50": 4, "strict_adult_ge50": 4, "no
- **n_eval_reconciliation_note**: As of the 2026-12-27 strict-adult patch (rescore_v13_adult_strict_2026-12-27.py + fix_within_sn_bound_strict_2026-12-27.py), the adult scored parquet now applies strict `stage == 'adult'` filtering before inventory + aggregation + log2FC + within-Aerts-SN DA bound. scored_n_eval == strict_adult_ge50 across all 20 classes. The earlier leaked rescore (nb_scored_adult_v13 released 2026-12-26 pre-patch) counted 24 non-adult donors (5 Veiga adolescents, 14 GSE305146 fetal, 2 Adams adolescents, 2 Hwang adolescents, 1 GSE336954 adolescent, plus 2 4dn-hippocampus adolescents in Unclassified only); see CHANGELOG §12 for the full table. All saturation runs below use the strict stage=='adult' pool as of this patch; the n_eval_reconciliation entries retained here document the 2026-12-26 pre-patch state for provenance.
- **section1_pan_brain**: {"N80_discovery": {"Astrocyte": 10, "Oligodendrocyte": 10, "OPC": 15, "Microglia": 15, "Excitatory": 10, "Inhibitory": 10, "Endothelial": 30}, "N95_discovery": {"Astrocyte": 50, "Oligodendrocyte": 75, "OPC": 100, "Microglia": 100, "Excitatory": 30, "Inhibitory": 50, "Endothelial": 75}, "N_jaccard40_
- **section3_per_region**: {"cortex": {"n_eval_by_class": {"Astrocyte": 241, "Oligodendrocyte": 240, "OPC": 234, "Microglia": 234, "Excitatory": 238, "Inhibitory": 237, "Endothelial": 55}, "N80_discovery": {"Astrocyte": 10, "Oligodendrocyte": 10, "OPC": 15, "Microglia": 15, "Excitatory": 5, "Inhibitory": 5, "Endothelial": 15}
- **section4_nuclei_targets**: {"Astrocyte": {"n_deep_donors": 37, "median_c80": 159, "median_c95": 483, "iqr_c95": [358, 627], "regional_targets": {"cortex": {"median_proportion": 0.1147, "n_donors": 241, "total_nuclei_target_c95": 4210, "c95_class": 483}, "subcortical": {"median_proportion": 0.1507, "n_donors": 138, "total_nucl
