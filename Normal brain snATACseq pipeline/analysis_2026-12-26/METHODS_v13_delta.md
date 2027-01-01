# METHODS delta — v1.2 → v1.3 (2026-12-26)

This document covers only what changed between v1.2 (2026-12-25) and v1.3 (2026-12-26). The upstream pipeline (Phases A–F, cohort inclusion, donor manifest, label taxonomy) is unchanged; refer to `METHODS.md` and `METHODS_scoring_v2_2026-12-19.md` for those.

v1.3 responds to four red flags surfaced during the v1.2 external review. Each is listed below with its diagnosis, fix, and the quantitative effect on the top-1000 candidates.

## 1. Aerts PD T2T-CHM13v2.0 coordinate contamination

**Problem.** `zen-19-aerts-pd-sn` and `zen-19-aerts-pd-cc` fragments were aligned to T2T-CHM13v2.0 by the original authors. v1.2 merged those fragments into the GRCh38 pseudobulk as if they were already on GRCh38 coordinates. ~29k peaks in the v1.2 union had chromosome start/end positions past the GRCh38 primary-assembly ends; these were T2T-only slots, and the "Aerts hits" at other loci were off-target by variable offsets.

**Fix.**
1. Re-projected the Aerts fragment sets onto GRCh38 using the UCSC `chm13v2-hg38.over.chain.gz` liftOver, then re-quantified against a fresh union peak set.
2. Rebuilt the peak union from the 21 non-Aerts cohorts (of 23 total `main` cohorts). Dropped 943k T2T-only slots that had no GRCh38 analog.
3. Spliced Aerts (now on GRCh38) and the other cohorts into a single donor pseudobulk on the new union.

Scripts: `project_aerts_region_v5.py`, `build_new_union.py`, `splice_master.py`, `rescore_v13_final.py`. Lift provenance: `aerts_{CC,SN}_{native_manifest,lifted_clean}.parquet`.

**Peak axis.** v1.2 = 2,601,787 peaks (includes 943k Aerts-T2T-only slots). **v1.3 = 1,658,725 peaks.** Peak-index remap table (`peak_idx_remap_old_to_new_v13.parquet`) maps all 1.66M surviving peaks from the v1.2 axis onto the v1.3 axis. The adolescent and fetal full scored parquets are **re-scored from the v1.3 pseudobulk under the Option B canonical denominator** (not remapped; see Section 9); the adult full scored parquet uses the same pseudobulk with the full 8-cell-type canonical pool and the bounded DA log2FC.

## 2. Denominator poisoning fix (Option B 8-class canonical pool)

**Problem.** v1.2 computed `log2FC(target vs rest)` with "rest" = all non-target classes present in the donor's region. This let three residual catch-all buckets — `Immune_other`, `Neuron_other`, `Unclassified` — enter the denominator for every class. They were particularly damaging for Microglia (where `Immune_other` dilutes the myeloid-specific signal) and for several neuronal subclasses.

**Fix (Option B).** The log2FC denominator for every class is restricted to the 8 canonical classes: **Astrocyte, Dopaminergic, Endothelial, Excitatory, Inhibitory, Microglia, OPC, Oligodendrocyte**. `Immune_other`, `Neuron_other`, and `Unclassified` are **excluded from the denominator pool for every class**. They are still scored as targets themselves (against those same 8 canonical classes as their comparator pool), so the parquet still carries rows for them — but they never contaminate another class's log2FC.

**Effect — Microglia canonical markers (bounded by Option B, not by the DA bounded score):**

| gene | class | v1.2 log2FC | v1.3 log2FC |
|---|---|---|---|
| TREM2 | Microglia | +1.18 | **+4.32** |
| TYROBP | Microglia | +1.48 | **+3.95** |
| C1QB | Microglia | +2.12 | **+4.02** |

Pulling `Immune_other` out of the denominator also tightens canonical markers for Oligodendrocyte, OPC, and the neuronal subclasses to a smaller but visible degree.

Option B alone does NOT eliminate the DA housekeeping/olfactory artifacts (DBP, NR1D1, OR1F1, etc.). Those are addressed in Section 3.

## 3. Bounded DA log2FC against cross-cohort batch artifact

**Problem.** Even after fix (2), the DA top-20 still carried housekeeping / olfactory / zinc-finger loci (DBP, NR1D1, OR1F1, etc.). Diagnosis: 35 of 39 evaluable DA donors come from one cohort (Aerts-SN, Sigalova 2026); the remaining 4 are cortical donors from an epilepsy cohort (GSE266303) whose cortical nuclei picked up a dopaminergic argmax under CATLAS reference transfer and cleared the 50-cell evaluability floor per donor — not substantia-nigra DA donors themselves. No non-Aerts cohort actually samples substantia nigra in v1.3. For GC-rich / housekeeping loci, accessibility is elevated across ALL cell types within Aerts-SN donors — not DA-specifically. The global log2FC looks like "DA-specific" because the non-SN cohorts have near-zero accessibility at those loci, while Aerts-SN has signal at every cell type. The apparent global specificity is a cross-study batch artifact (Aerts-SN vs. non-SN studies) compounded by the residual mislabeling in the 4 cortical donors, not intra-cohort DA biology. _Note (2026-12-31 correction): a prior revision of this document attributed the 4 non-Aerts DA donors to Adams/Kim 2024 (GSE193688); the manifest confirms GSE193688 contributes zero DA donors meeting the 50-cell floor, and the 4 donors are from GSE266303._

**Fix (bounded score).** For Dopaminergic only, we compute both:
- `log2FC_v2_cpm_global` — the 8-class Option B score on the whole atlas (CPM-normalized pseudobulk, pseudocount 0.1).
- `log2FC_v2_cpm_within_aerts_sn` — the same score computed using ONLY Aerts-SN donors, against 7 non-DA canonical classes within the SN region.

The ranking score is:

```
log2FC_v2_cpm_bounded = min(log2FC_v2_cpm_global, log2FC_v2_cpm_within_aerts_sn)
```

A peak must be DA-specific both at atlas scale AND when the comparison is restricted to cell types within the same Aerts-SN donors. For the top-1000 DA candidates, **929/1000 rows have `within_aerts_sn_log2fc < global_log2fc`** — meaning the within-SN value is the binding constraint of `min()` for 93% of top candidates, i.e. for 93% of top candidates the bounded (= within-SN) value is what ranks them. The `next_class` label shows `<class> (within-Aerts-SN)` on those rows to indicate which comparator bound the score.

**Effect on DA housekeeping artifacts.** The 16/20 housekeeping/olfactory artifacts in the v1.2 DA top-20 are eliminated. Canonical DA promoters retain their ranks with lower, honest log2FC values (e.g. TH TSS-prox: global +3.31 → bounded +2.78). The chr19 + chr17 fraction of DA top-1000 drops from 23.3% (pre-bounded) to 14.4% (bounded).

The bounded transform is applied to DA only. For all other classes `log2FC_v2 = log2FC_v2_cpm_global`.

## 4. Mural depth asymmetry — n_eval ≥ 25 denominator floor

**Problem.** The 11-donor Mural cohort pool (post-QC) spans a wide per-donor fragment-per-cell range (p10 = 480, p90 = 6,100 — ~13× depth asymmetry). v1.2's `n_eval` = all donors passing the class-presence threshold, which let low-depth Mural donors dominate the per-class fragment count and inflate `strength_wn`.

**Fix.** The log2FC denominator floor is raised from 10 → **25** donors for the 8 canonical classes and all combo classes. Classes with `n_eval_donors < 25` (currently: Mural at n_eval = 15) are reported but their log2FC is treated as exploratory for AAV prioritization.

This is a separate floor from the `single_donor_leakage_risk` flag (Section 6), which specifically flags `n_eval < 5` classes where ranks may reflect single-donor chromatin rather than class-wide biology.

## 5. chr1 top-N bias — deterministic tie-break

**Problem.** When ties existed in the ranking score (common at the ceiling for tiny-donor rare classes), v1.2 used `peak_idx` ascending as the implicit tie-break. `peak_idx` 0 = chr1 start, so chr1 peaks won ties disproportionately.

**Fix.** Secondary sort key is `tie_break_hash = zlib.crc32(peak_idx) uint32` — deterministic, reproducible, independent of genomic coordinate. chr1 enrichment at the top-N tiers of rare classes is eliminated.

## 6. Rare-class single-donor leakage flag

For each class, `n_eval_donors` is the number of post-QC donors contributing ≥ 50 target-class cells per donor (donor × class evaluability gate; unchanged from v1.2). The gate is applied to the strict `stage=='adult'` donor pool (see §12 for details on the 2026-12-27 patch). Classes with `n_eval < 5` are flagged:

```
single_donor_leakage_risk = True when n_eval_donors < 5
```

v1.3 adult classes with `single_donor_leakage_risk = True`: **B_cell, T_cell, Cholinergic, Noradrenergic, Serotonergic, Ependymal, Immature_neuron**. These are shown in the viewer under a persistent banner ("Preliminary — single-donor leakage risk (n_eval < 5 donors). Ranking should be treated as exploratory only; peaks may reflect single-donor chromatin rather than class-wide biology.") Their candidates are kept in the top-1000 for traceability but their ranks are not used for AAV prioritization.

This is a separate threshold from the n_eval ≥ 25 denominator floor in Section 4. The n_eval ≥ 25 floor keeps Mural (n_eval = 12) out of the AAV prioritization pool; the n_eval < 5 leakage flag additionally warns on the 7 rare classes whose rankings may reflect single-donor chromatin.

## 7. Pseudocounts

Raw per-cell `fpc` pseudocount: **1e-6 → 1e-4** (prevents small-donor artifacts dominating the ceiling tier).
CPM-normalized log2FC pseudocount: **0.1** (unchanged from v1.2).

## 8. What is unchanged

- Cohort inclusion, donor manifest, label taxonomy, pseudobulk aggregation
- Peak-calling methodology (MACS3, narrow, width-ceiling 5kb)
- `aav_score_v2` definition: arithmetic mean of `strength_pct` and `spec_pct` percentile ranks (never sigmoid, never harmonic — see `feedback-aav-score-never-sigmoid`)
- `strength_wn_v2` definition: `mean_fragments_per_cell × min(1, 500/width)`
- Combos (`combo_PanNeuronal`, `combo_Myelination`, `combo_PanMacroglia`, `combo_PanMyeloid`, `combo_BrainParench`) use v1.2 aggregation applied to the v1.3 peak axis via the peak_idx remap (141 Aerts-only T2T slots dropped from combos). Combos are NOT rebuilt with v1.3 bounded DA scoring, as the combo classes don't involve DA directly. This caveat is documented in the top-1000 HTML viewer.

## 9. Deliverables

Primary parquets (v1.3 = 2026-12-26; adol/fetal Option B rescore = 2026-12-27):

| artifact | rows | size |
|---|---|---|
| `nb_donor_pseudobulk_v13_2026-12-26.parquet` | 1.22B | 7.2 GB |
| `nb_scored_adult_v13_2026-12-26.parquet` | 16.7M | 1.78 GB |
| `nb_scored_adolescent_v13_2026-12-26.parquet` | 3.89M | 415 MB |
| `nb_scored_fetal_v13_2026-12-26.parquet` | 990k | 103 MB |
| `nb_candidates_adult.2026-12-26.parquet` | 20,000 | — |
| `nb_candidates_adolescent.2026-12-26.parquet` | 8,000 | 1.5 MB |
| `nb_candidates_fetal.2026-12-26.parquet` | 8,000 | 1.5 MB |
| `nb_candidates_adult_combos.2026-12-26.parquet` | 2,529 | — |
| `peak_metadata_v13_2026-12-26.parquet` | 1.66M | 33 MB |
| `narrow_union_v13_2026-12-26.bed` | 1.66M | 38 MB |
| `top-1000.2026-12-26.html` | — | 25 MB |

All deliverables use the same 1,658,725-peak axis (`peak_idx` 0 … 1,658,724). Adolescent and fetal scored parquets are rescored under the same Option B 8-cell-type canonical denominator framework (adolescent uses the 7 canonical cell types present in adolescent; fetal uses the 4 canonical cell types present in fetal: excitatory, inhibitory, astrocyte, OPC), so cross-stage log2FC comparisons are directly comparable.

The Aerts-only standalone lifted pseudobulks (`zen-19-aerts-pd-{cc,sn}_lifted_pseudobulk_2026-12-26.parquet`) are intermediate build artifacts — already spliced into `nb_donor_pseudobulk_v13_2026-12-26.parquet` — and are NOT included in the Zenodo or AWS Open Data release manifest. They remain available on request as reproducibility intermediates.

## 10. Caveats carried forward

- Of the 39 DA-evaluable donors, 35 (90%) come from Aerts-SN (Sigalova 2026) and 4 (10%) are cortical donors from GSE266303 whose cortical nuclei were mislabeled as Dopaminergic under CATLAS reference transfer. No non-Aerts cohort samples substantia nigra in v1.3, so there is no independent cross-cohort DA validation available. The bounded score is a within-cohort honest ceiling against Aerts-SN batch artifact and against cortical-donor contamination of the DA pool, not inter-cohort replication. (Kamath 2022 Nat Neurosci [GSE178265] is a separate SN snRNA-seq cohort and is NOT in v1.3.)
- Mural (n_eval = 12 under strict-adult; was 15 in the leaked rescore), Immune_other (n_eval = 26), and all 7 single-donor-leakage classes (plus Progenitor in parquet) are reported but not used for AAV prioritization.
- No Fetal DA class: fetal cohorts contribute no SN or VTA tissue.

## 11. Strict stage filter (2026-12-27 patch)

The adult scored parquet at the 2026-12-26 release was rebuilt on 2026-12-27 with a strict `stage=='adult'` donor filter applied before inventory, aggregation, and log2FC computation. The original rescore did not apply this filter; see CHANGELOG §12 for the 24-donor list that was removed and the before/after n_eval + landscape tables.

Under strict-adult, 8 cell types carry `single_donor_leakage_risk = True`:
- **7 user-facing rare cell types** (shown in the adult viewer): B_cell, T_cell, Cholinergic, Noradrenergic, Serotonergic, Ependymal, Immature_neuron (dropped from n=6 → n=4)
- **Progenitor** in the parquet only (dropped from n=18 → n=4; not shown in the adult viewer because Progenitor is a fetal-stage cell type with implausible adult representation)

Mural (n=12) remains unflagged but is excluded from AAV prioritization by the n_eval ≥ 25 floor (§4).

## 12. Script provenance

All scripts live in `scoring_v3_rescore_2026-12-26/scripts/`:

- `build_new_union.py` — union rebuild on non-Aerts cohorts
- `project_aerts_region_v5.py` — Aerts chm13v2 → hg38 lift + requant
- `splice_master.py` — merge Aerts (lifted) + others into master pseudobulk
- `rescore_v13_final.py` — Option B denom + bounded DA + n_eval ≥ 25 + tie-break (original 2026-12-26, lacks stage filter)
- `rescore_v13_adult_strict_2026-12-27.py` — adds strict `stage=='adult'` filter (supersedes `rescore_v13_final.py` for the adult parquet; see §12)
- `fix_within_sn_bound_strict_2026-12-27.py` — post-hoc fix for within-Aerts-SN bound (uses `cpm_wn` + evaluable SN donors, matching `annotate_da_cohort_bias.py`)
- `annotate_da_cohort_bias.py` — compute within-Aerts-SN log2FC
- `check_aerts_single_study_bias.py` — pre-/post-bounded audit
- `build_candidates_v13_adult_2026-12-26.py` — top-1000 adult candidate set
- `build_expansion_v13_adult_2026-12-26.py` — expansion JSON for the adult viewer
- `rescore_v13_adol_fetal.py` — Option B rescore for adol + fetal (2026-12-27)
- `build_candidates_v13_stage_2026-12-27.py` — top-1000 adol + fetal candidate sets
- `build_expansion_v13_stage_2026-12-27.py` — expansion JSONs (+ adult `ct_pct` patch)
- `build_html_simple_v13_2026-12-26.py` — HTML viewer build (CANON_SET patch applied)

## 13. AI-authorship statement

See `METHODS.md` §16. No changes between v1.2 and v1.3.
