# Cerebellum sub-class scoring (v1.3 supplementary)

Side-atlas analysis: cerebellar Granule and MLI_strict scoring at the 1,658,725
GRCh38 v1.3 union peak axis, using the 10 adult cerebellar donors in the v1.3
strict-adult pool (GSE322785 n=3, GSE331288 n=7). Never touches the locked v1.3
main files; this is a stand-alone supplementary artifact.

## Donor set
- GSE322785 strictly_normal: H187, H390, H628 (ultra-deep, ~300–800k frags/cell)
- GSE331288 (adult controls + strictly_normal): G10, G11, G12, G13, G14, G15, G18
  (shallow, ~10–45k frags/cell)
- Purkinje: 0/10 donors clear n>=50 strict Purkinje nuclei (consistent with
  ~0.3–0.5% expected recovery in unbiased adult cerebellar snATAC-seq).
  **Not scored.**

## Pipeline (in order)
1. step1c_siletti_ingest.py       — Siletti 2023 CBV snRNA reference label transfer
                                    (subsampled + Granule/Purkinje/MLI cluster
                                    relabel via marker-gene enrichment within
                                    Cerebellar inhibitory supercluster).
2. step1d_purkinje_marker_rule.py — First-pass Purkinje vs MLI binary split
                                    inside the Siletti inhibitory bucket.
3. step1e_diagnostic_markers.py   — Per-bucket CPM marker-accessibility diagnostic
                                    (flagged the per-bucket-median depth bias).
4. step1f_depth_and_refined.py    — Depth-corrected UNIVERSAL CPM(10k) normalization
                                    + ratio-based Purkinje_strict / MLI_strict /
                                    Granule_contaminant reclassifier. The final
                                    cell labels come from here.
5. step1g_verify_strict.py        — Post-reclassification raw-cut distribution
                                    check (exposed GSE331288 Purkinje_strict as
                                    sparse-count noise; dropped from Step 3).
6. step2_pseudobulk.py            — Per-donor-per-class peak-level pseudobulk
                                    aggregation (sparse storage).
7. step2b_heldout_markers.py      — Anti-circularity validation using held-out
                                    MLI markers (GAD1/2, SLC32A1, PVALB, GJD2,
                                    LYPD6) and held-out Granule markers (FAT2,
                                    RELN, GRIN2C, ZIC1). Confirmed GSE322785
                                    MLI_strict as clean (24.5× enrichment); showed
                                    GSE331288 MLI_strict as sparse-count noise
                                    (2.1× enrichment, SLC32A1 flat at 1.2×).
8. step3b_score_fixed.py          — Final scoring with v1.3 recipe parity:
                                    width_mult, strength_wn_v2 = mean_fpc *
                                    width_mult, cpm_wn_v2 = mean_cpm * width_mult,
                                    log2FC_v2 with CPM_PSEUDOCOUNT = 0.1,
                                    aav_score_v2 on 0–1 scale.

## Outputs
- nb_scored_cerebellar_subclass_v13_2026-12-29.parquet (97 MB; 1.25M rows)
    Granule n_eval=10; MLI_strict n_eval=3 (GSE322785-only, single_donor_leakage_risk=True).
    Schema parallels main nb_scored_adult_v13_2026-12-26.parquet.
- nb_donor_pseudobulk_cerebellar_subclass_v13_2026-12-29.parquet (54 MB; 8.65M rows)
    Per-donor-per-class per-peak fpc_sum + n_cells_total + n_cells_access.
- per_donor_final_v2_counts.tsv — per-donor cell counts across all 7 refined classes.
- marker_diagnostic.tsv — step1e diagnostic artifact (full per-gene × bucket × cohort table).

## Comparator pool
Full 10-class Option B POWERED pool (Astrocyte, Dopaminergic, Endothelial,
Excitatory, Inhibitory, Microglia, Oligodendrocyte, OPC) + mutual Granule <-> MLI_strict
contrast. Keeping cortical Inhibitory in the pool deliberately isolates
cerebellum-specific enhancers rather than pan-GABAergic ones.

## Caveats
- Both classes sit BELOW the n=25 atlas-level prioritization floor; they are
  reported as supplementary/exploratory alongside the n=4 rare classes
  (Serotonergic, Noradrenergic, Cholinergic, Immature_neuron).
- MLI_strict has single_donor_leakage_risk=True (n=3 < 5).
- Raw strength_wn_v2 is elevated relative to main v1.3 because GSE322785 has
  ~300–800k fragments/cell (10–80× typical 10x snATAC depth). Within-class
  aav_score_v2 and depth-normalized cpm_wn_v2 are the valid cross-atlas metrics.
- ~34% cohort-level peak-set overlap between GSE322785 and GSE331288 is due to
  native-matrix projection into the v1.3 union, not pure cerebellar biology.

## Peak axis
1,658,725 GRCh38 narrow-union v1.3 peaks (narrow_union_v13_2026-12-26.bed).

## SHA-256 checksums (final deliverables)

Computed 2026-12-29 UTC.

```
f8215a3134b39534b6ee1175ac3c1d9c3df45ed79e6868614a8e68f9deace189  nb_scored_cerebellar_subclass_v13_2026-12-29.parquet
7bd4cb4e72f6f9a3a15d0f564ebe2c27c45952f9046778111c18a53f3f164c16  nb_donor_pseudobulk_cerebellar_subclass_v13_2026-12-29.parquet
31260f2a21a0f3a9e55c5792270a1d9aad8d8012fd78d7e94b100aaddafae9d0  per_donor_final_v2_counts.tsv
bbc68589aa4d0754403343c70e5c595f76db7377bf7871190195333af76e4961  marker_diagnostic.tsv
fd814f52fc487a52fcbd9c5c8aa981b85a6af827ff2873e2e09239fd737c360e  geo-GSE322785_v13_labeled.cerebellum_final_v2.parquet
901c0982920d013a5bba50b3a03f96d032b33e90af867f634972f47b549481b6  geo-GSE331288_v13_labeled.cerebellum_final_v2.parquet
```

## Where each artifact lives

- **Public (AWS Open Data)**  `s3://mcginnislab-nb-atlas/v1.3/supplementary/cerebellum/`
  - `nb_scored_cerebellar_subclass_v13_2026-12-29.parquet`
  - `nb_donor_pseudobulk_cerebellar_subclass_v13_2026-12-29.parquet`
  - `per_donor_final_v2_counts.tsv`
  - `README.md`
- **Private (lab archive)**    `s3://jpm-atacseq-archive-2026/nb-atlas/v1.3/supplementary/cerebellum/`
  - All of the above + `marker_diagnostic.tsv` + per-cohort `*cerebellum_final_v2.parquet` (per-cell refined labels) + `scripts/*.py`
- **Zenodo draft 25642997**     keys `supplementary__cerebellum__*` and `scripts__cerebellum__*`
  (upload in progress; held pending publish gate; 504 gateway timeouts seen on the first attempt and may need retries at a slower rate)
- **Local project folder**      `~/Desktop/Normal cortex snATACseq atlas/cerebellum_subclass/`
  - `scripts/` (8 Python scripts, source of truth)
  - `README.md` (this file)
  - `per_donor_final_v2_counts.tsv`
  - `marker_diagnostic.tsv`
  (parquets intentionally NOT in local folder per rule 6; pull from S3 or Zenodo when needed)

## Reproduction

All reference inputs are on AOD (`s3://mcginnislab-nb-atlas/`):
- Per-cohort labeled h5ads: `per_cohort/geo-GSE322785_v13_labeled.h5ad`, `per_cohort/geo-GSE331288_v13_labeled.h5ad`
- v1.3 peak metadata: `metadata/peak_metadata_v13_2026-12-26.parquet`
- v1.3 narrow union BED: `metadata/narrow_union_v13_2026-12-26.bed`
- Main scored adult parquet (for comparator): `parquets/nb_scored_adult_v13_2026-12-26.parquet`
- Siletti 2023 cerebellar vermis reference h5ad: CellxGene dataset `d8c637a7-1dba-40e1-90f2-ddfdbe03fd3b`

Run scripts in order step1c → step1d → step1e → step1f → step1g → step2 → step2b → step3b.

## Addendum 2026-12-29 (late) — Granule candidates parquet

Added `nb_candidates_adult_cerebellar_granule.2026-12-29.parquet` (top-1000 by
`aav_score_v2`, drop-in for `build_html_simple_v13_*.py`). Built by
`scripts/step4_candidates_granule.py` with verbatim atlas recipe from
`build_candidates_v13_adult_2026-12-26.py` lines 103-110 (CRITICAL: `spec_pct_v2`
uses `log2FC_v2_cpm_bounded.clip(lower=0)` before rank, not raw log2FC rank).

Schema is the main-candidates superset plus explicit `_v2` columns
(`spec_pct_v2`, `strength_pct_v2`, `aav_score_v2`) that the HTML builder reads
via `.get()`. Both deshapedsuffixed aliases (`spec_pct`, `strength_pct`,
`aav_score`) are also present.

SHA-256:
```
c76e141e14d1cb73ebb1987dba1b9e7452d11212a3ad137db63d2a58475bf4df  nb_candidates_adult_cerebellar_granule.2026-12-29.parquet
c490e42549e7d210619965e85336de3e55b4a9b3d7140e00156dd2e3ccb947af  scripts/step4_candidates_granule.py
```

Locations:
- Public AOD    `s3://mcginnislab-nb-atlas/v1.3/supplementary/cerebellum/nb_candidates_adult_cerebellar_granule.2026-12-29.parquet`
- Private S3    `s3://jpm-atacseq-archive-2026/nb-atlas/v1.3/supplementary/cerebellum/nb_candidates_adult_cerebellar_granule.2026-12-29.parquet` (+ `scripts/step4_candidates_granule.py`)
- Zenodo draft  keys `supplementary__cerebellum__nb_candidates_adult_cerebellar_granule.2026-12-29.parquet` and `scripts__cerebellum__step4_candidates_granule.py`

Downstream note: Granule (n=10 donors) belongs in the adult atlas HTML as its
own supplementary tab labeled "Cerebellar granule (n=10)" under the
supplementary/exploratory grouping (below the 25-donor atlas-level
prioritization floor; above the single_donor_leakage_risk n=5 floor).
