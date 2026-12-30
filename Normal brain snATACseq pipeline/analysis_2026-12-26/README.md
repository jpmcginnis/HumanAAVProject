# Normal and Near-Normal Human Brain snATAC-seq Enhancer Atlas — v1.3

Release snapshot: **v1.3** (2026-12-26 core + 2026-12-29 cerebellar supplement)

Zenodo concept DOI: **[10.5281/zenodo.25029607](https://doi.org/10.5281/zenodo.25029607)**
Companion GBM atlas DOI: [10.5281/zenodo.23252323](https://doi.org/10.5281/zenodo.23252323)
Interactive browser: <https://data.mcginnislab.org/normal-brain-atlas/top-1000>
Contact: jp.mcginnis@bcm.edu

---

## Atlas at a glance

| Quantity | v1.3 |
|---|---:|
| Independent published studies | **22** |
| Main cohorts | **23** |
| Unique physical donors | **465** |
| Cohort–donor rows | **550** (518 adult, 12 adolescent, 20 fetal) |
| Nuclei (post-QC) | **3,625,928** |
| Union peak axis (GRCh38) | **1,658,725** |
| Cell-type classes — adult | **17** |
| Cell-type classes — adolescent | **8** |
| Cell-type classes — fetal | **7** |
| Supplementary subclass | Adult cerebellar granule neuron |

Peaks are the GRCh38 union after Aerts T2T-CHM13v2.0 → GRCh38 liftover of Dopaminergic SN/CC cohorts.

## This release

```
analysis_2026-12-26/
├── README.md                     (this file)
├── CHANGELOG.md                  v1.2 → v1.3 changelog
├── METHODS.md                    atlas-level methods
├── METHODS_v13_delta.md          v1.3-specific methods addendum
├── scripts/
│   ├── project_aerts_region_v5.py           Aerts PD → v1.3 axis pseudobulk projection
│   ├── rescore_v13_adult_strict_2026-12-27.py   Adult rescore (strict stage=='adult' filter)
│   ├── rescore_v13_adol_fetal.py            Adolescent + fetal rescore
│   ├── nb_saturation_full_v13_2026-12-27.py Unified saturation suite (4 sections)
│   ├── build_candidates_v13_adult_2026-12-26.py     Adult top-1000 candidate ranking
│   ├── build_candidates_v13_stage_2026-12-27.py     Stage-specific candidate ranking
│   ├── build_candidates_v13_combos.py               Per-class combinations
│   ├── build_expansion_v13_adult_2026-12-26.py      Row-expansion JSONs (adult)
│   ├── build_expansion_v13_stage_2026-12-27.py      Row-expansion JSONs (stage)
│   ├── build_figure_per_ct_nb_v13_2026-12-26.py     Per-cell-type figures (adult)
│   ├── build_figure13_adolescent_v13_2026-12-26.py  Figure 13 (adolescent)
│   ├── build_figure14_fetal_v13_2026-12-26.py       Figure 14 (fetal)
│   ├── build_figure_specialty_classes_v13_2026-12-26.py   Rare / specialty classes
│   ├── build_html_simple_v13_2026-12-29.py          Interactive HTML browser
│   ├── build_per_cell_type_tsv_v13_2026-12-26.py    Per-class exported TSVs
│   ├── build_prose_v13_strict_2026-12-27.py         Prose number tables
│   ├── annotate_da_cohort_bias.py                   DA cohort-bias annotation
│   ├── check_aerts_single_study_bias.py             Aerts single-study bias audit
│   ├── fix_saturation_section3_regional_2026-12-27.py
│   ├── fix_within_sn_bound_strict_2026-12-27.py
│   ├── build_new_union.py                           Union peak construction
│   ├── splice_master.py                             Master donor splice utility
│   ├── per_figure_wrappers_2026-12-26/              Per-figure wrappers
│   ├── phase_A_build_cohort_h5ad.py                 Phase A — per-cohort h5ad build
│   ├── phase_B_build_union.py                       Phase B — union peak axis
│   ├── phase_C_requantify.py                        Phase C — requantification
│   ├── phase_D_catlas_rebuild.py                    Phase D — CATLAS rebuild
│   ├── phase_E_cosine_transfer.py                   Phase E — cosine label transfer
│   ├── phase_F_disagreement.py                      Phase F — label disagreement
│   ├── phase_G_integrate.py                         Phase G — integrate
│   ├── nb_label_transfer.py                         Label-transfer driver
│   └── nb_v2.1_scoring_designB.py                   Design B scorer (reference)
├── metadata/
│   ├── nb_atlas_cohorts.tsv       23 cohorts × metadata
│   ├── nb_atlas_master_donors.tsv 550 cohort-donor rows
│   └── nb_atlas_libraries.tsv     per-library metadata
├── supplementary/
│   └── cerebellum/                Adult cerebellar granule subclass (2026-12-29)
│       ├── README.md
│       ├── scripts/               step1c → step5 pipeline
│       ├── per_donor_final_v2_counts.tsv
│       └── marker_diagnostic.tsv
├── reference/
│   └── v13_manuscript_audit.md    Pre-publication audit trail
└── tests/
```

Data parquets (pseudobulk 7.7 GB, scored adult 1.95 GB, scored adolescent 415 MB, scored fetal 103 MB, cerebellar scored 97 MB + pseudobulk 54 MB + candidates 303 KB) are hosted on Zenodo and the public AWS Open Data mirror, not in git.

## Data locations

| Artifact | Location |
|---|---|
| Zenodo deposit (all parquets + metadata) | <https://doi.org/10.5281/zenodo.25029607> |
| Public AWS Open Data mirror | `s3://mcginnislab-nb-atlas/v1.3/` |
| Cerebellar supplement | `s3://mcginnislab-nb-atlas/v1.3/supplementary/cerebellum/` |
| Interactive browser | <https://data.mcginnislab.org/normal-brain-atlas/top-1000> |

## Reproducing v1.3

1. Download the pseudobulk and metadata parquets from Zenodo (see `METHODS.md` for the full file list).
2. Run `rescore_v13_adult_strict_2026-12-27.py` → adult scored parquet.
3. Run `rescore_v13_adol_fetal.py` → adolescent + fetal scored parquets.
4. Run `build_candidates_v13_adult_2026-12-26.py` and `build_candidates_v13_stage_2026-12-27.py` → top-1000 candidate parquets.
5. Run `build_expansion_*` → row-expansion JSONs.
6. Run `build_figure_*` → figures.
7. Run `build_html_simple_v13_2026-12-29.py` → interactive browser.

For the cerebellar granule supplement, see `supplementary/cerebellum/README.md`.

## Non-negotiable release rules (from the engineering practice behind this build)

1. **Verbatim parity first** — any derived output quotes exact lines from the canonical upstream script before deriving.
2. **Edit generators, never compiled outputs.**
3. **Polars-lazy on large parquets** with column pruning + row filtering (no full-table pandas).
4. **Audit scale before interpreting biology** — quantile parity against reference class; validate on held-out markers.
5. **Verify before push** — exact column names, non-zero scores, matching array lengths.
6. **File hygiene** — deliverables carry S3 paths + SHA-256 checksums; multi-GB parquets never land in the repo.

## Citation

If you use this atlas, please cite the Zenodo DOI above and the v1.3 release methods paragraph in `METHODS.md`.
