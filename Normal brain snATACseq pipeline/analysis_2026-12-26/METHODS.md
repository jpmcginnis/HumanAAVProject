# METHODS — Harmonized Human Normal Brain Chromatin Accessibility Atlas v1.2

> **Authoritative v1.3 Methods:** see [`METHODS_v13.md`](METHODS_v13.md) (matches the manuscript). v1.3 changed the peak axis (2.60M → 1.66M peaks after Aerts T2T→GRCh38 liftover), moved Aerts ingest from fragment-mode to matrix-mode, added a bounded dopaminergic score, and tightened the adult denominator floor from n_eval ≥ 10 to n_eval ≥ 25. This v1.2 document is preserved for historical traceability only and contains numbers superseded by v1.3.

**Build date:** 2026-12-25 (scoring v2026-12-25-strength-wn-v2-zero-aware; DENOM_EXCLUDE={Unclassified, Neuron_other}; adult n_eval ≥ 10).
**Target application:** AAV enhancer discovery across human-brain cell types.

**v1.2 differences from v1.1** (full writeup in `NB_ATLAS_CHANGES_AND_LOCATIONS_2026-12-25.md`):

1. **Phase A fix** — `build_from_cellranger_h5` now filters on `feature_type ∈ {Peaks, ATAC}` + 25 kb max-width ceiling. Removes Multiome GEX leakage that previously produced 2 Mb "peaks".
2. **Phase C fix** — Option B single-tile projection (max-overlap area + midpoint tie-break) replaces the binary-overlap matrix that broadcast counts across N atlas tiles. 4-tier GEX strip retained.
3. **Zero-aware aggregation** — `strength_wn_v2 = (Σ_eval_donors (frag_sum / n_cells_total) / n_eval_donors) × min(1, 500 / peak_width_bp)` over EVALUABLE donors only (≥50 cells per donor-class, inner-joined to `donor_class_inventory.evaluable == True` BEFORE group_by). Replaces the previous pooled cell-weighted mean.
4. **Stage-aware denominator floor + residual exclusion** — log2FC `max_other` reference pool restricted to classes with `n_eval_donors ≥ 10` (adult) or `≥ 5` (adolescent/fetal), AND globally excludes residual catch-all buckets `Unclassified` + `Neuron_other`. These contain subtype-unresolved cells from the defined lineages and act as self-comparison if included. Adult denom pool is 10 defined biological classes: Astrocyte, Dopaminergic, Endothelial, Excitatory, Immune_other, Inhibitory, Microglia, Mural, OPC, Oligodendrocyte.
5. **Locus-gene collapse** — `nearest_gene` stripped of `-AS\d+/-IT\d+/-OT\d+` suffixes; LOC/LINC fallback to overlapping protein-coding gene body. Dedup caps: ≤10 peaks per (class, locus_gene) in viewer, ≤3 in paper subset.
6. **Endothelial undersampling note** — 96 adult evaluable donors × median ~80 endothelial nuclei means canonical endothelial enhancers fall below the det ≥ 0.40 gate. Documented atlas-power limitation, not a pipeline bug.

**Canonical marker recovery after v1.2 (adult top-1000)**:
- Oligo: MYRF #1, CDK18 #2, MBP #12, PLP1 #265, MAG #297
- Excitatory: SV2B #93, NEUROD6 #115, GRIN2A #252, SATB2 #507
- Microglia: CX3CR1 #151, CSF1R #255, C3 #256, P2RY12 #431, DOCK8 #932
- Astrocyte: AQP4 #39, SLC1A2 #261, FGFR3 #368
- OPC: MYT1 #1, PDGFRA #8, CSPG4 #350

**User-facing outputs** (TSVs, HTML viewer tabs/expansion):
- Adult exposes 17 classes (Unclassified + Neuron_other hidden; Progenitor hidden as it has no biological meaning in adult tissue; all remain in raw parquets for reproducibility)
- Adolescent + fetal expose all evaluable classes

---

*The remainder of this document is the v1.1 methods (2026-12-19) preserved verbatim for traceability of the pipeline phases A-G, cohort inclusion criteria, peak calling, and label transfer. v1.2 changes are confined to scoring aggregation + log2FC denominator pool; the ingest-to-pseudobulk pipeline is otherwise identical.*

---

## v1.1 methods (preserved below for traceability)

# METHODS — Harmonized Human Normal Brain Chromatin Accessibility Atlas v1.1

**Build date:** 2026-12-19 (scoring v2026-12-19-strength-wn-v2; integration 2026-12-03b; width-fixed peak set 2026-12-03; stage-split scoring 2026-12-16).
**Target application:** AAV enhancer discovery across human-brain cell types.

**Top-line numbers** (adult atlas; frozen; machine-readable copy in `metadata/nb_atlas_facts.tsv`):

| metric | value |
|---|---|
| Integrated cohorts | **21** adult + 5 adolescent + 1 fetal |
| Unique donors (adult) | **433** |
| Post-QC nuclei (adult) | **~3.61M** |
| Post-QC nuclei (adolescent) | 104,114 |
| Post-QC nuclei (fetal, PCW10–20) | 83,912 |
| Union peak set (GRCh38) | **2,601,787** (narrow, width-fixed; CATLAS 544K seed + novel MACS3 peaks) |
| Harmonized cell-type classes (Layer B, adult) | 18 |
| Harmonized cell-type classes (adolescent) | 7 |
| Harmonized cell-type classes (fetal) | 7 |

This document supersedes the 2026-12-07 release methods and all prior drafts. The three earlier methods docs (12-03 pipeline, 12-05 width-fix, 12-07 release) are preserved under `methods_history/` for traceability. Where those drafts and this master disagree, **this master supersedes them** because it reflects the 2026-12-19 v2 scoring switch.

Scripts for every phase live in `scripts/`; see §13 for the script-to-phase map.

---

## 1. Cohort inclusion and exclusion

### 1.1 Inclusion criteria

*Homo sapiens*; postmortem or surgical brain tissue; snATAC-seq or 10x Multiome; publicly redistributable (dbGaP / Synapse DUA-restricted cohorts excluded by default); any human brain region; any donor life stage from fetal through aged.

### 1.2 Pathology policy

- **Excluded**: Alzheimer's disease / ADRD clinical cases; Parkinson's disease donors (except non-disease regions from PD cohorts); clinically demented donors (MMSE ≤ 24, CDR ≥ 1); intermediate or high ADNC (A2–3, B2–3, C2–3); diffuse Lewy body disease; FTLD-Tau, PSP, corticobasal degeneration.
- **Kept with policy**: incidental age-related pathology permitted at ADNC = 0 and Braak ≤ II. Donors with A1 + B2+/C2+, any DLB, or clinically-significant subdural hematoma are dropped.
- **Surgical epilepsy**: ingested in full; non-lesional cortex retained (`fork_pathology_class=control_epilepsy_normal`); lesional cells go to a separate epilepsy sub-atlas (`fork_pathology_class=epilepsy_FCD`) and are filtered out of primary scoring.
- **Pituitary** (4 cohorts, `track=excluded_pituitary`), **spinal cord** (2 cohorts, `track=spinal_cord_lumbar`), **GBM tumor** (1 cohort, `track=excluded_cohort`): peak-only or routed to sub-atlases.

### 1.3 Stage track

As of 2026-12-16, scoring is performed per-stage, independently:

- **Adult track** (`stage=adult`): 433 donors × 21 cohorts × 3.61M nuclei. 18 Layer-B classes.
- **Adolescent track** (`stage=adolescent`): 12 donors × 5 cohorts × 104,114 nuclei. 7 classes (Mural dropped — n = 1 donor).
- **Fetal track** (`stage=fetal`, PCW10–20): 20 donors × 1 cohort (GSE305146 / Herring 2025 cortex) × 83,912 nuclei. 7 classes including Progenitor and Immature_neuron.

Per-donor authoritative record: `metadata/nb_atlas_master_donors.tsv`.

---

## 2. Data sources and modalities

Public deposits come in two forms:

- **Fragment-mode** (per-cell `*.fragments.tsv.gz`): 6 cohorts. De novo MACS3 peak calling with `--call-summits` applied only when author peaks were absent or incomplete.
- **Matrix-mode** (per-cell × per-peak counts): 23 cohorts. The cohort's author-called peak axis was used as-is at ingest.

Raw cohort data archived at `s3://jpm-atacseq-archive-2026/raw_fragments/<cohort_slug>/`. Per-cohort accessions, download URLs, and raw-mode are in `metadata/nb_atlas_cohorts.tsv`.

---

## 3. Narrow union peak set (Design-B, width-fixed)

### 3.1 Design

The atlas peak axis is a hybrid union seeded from the CATLAS 544K cCRE core (Li et al. 2023, *Science*) and extended by per-cohort additions. The hybrid design preserves external interoperability with CATLAS-coordinate analyses while adding under-represented fetal, developmental, and deep-subcortical biology that CATLAS lacks.

The "narrow" constraint caps each peak at ≤ 1,000 bp to preserve AAV cloneability (median shipped peak width 500 bp; max 1,000).

### 3.2 Build

Implemented in `scripts/build_v2.3_fixed.py`. Steps:

1. Load CATLAS 544K seed.
2. For each per-cohort BED in descending `n_cells` order: drop non-standard contigs; dedupe exact triples; bisect-based overlap test against the running union; within-cohort merge of accepted peaks before addition.
3. Write chrom-sorted 3-column BED.

### 3.3 Width audit (Phase C.1, 2026-12-03)

A 2026-12-03 audit replaced 79,395 peaks (2.79%) with widths inconsistent with the summit-weighted narrow definition by `[summit − half, summit + half]`, clipped to chromosome bounds. Row count preserved. See `methods_history/methods_width_fix_2026-12-05.md`.

### 3.4 Build result

| quantity | value |
|---|---|
| CATLAS seed peaks | 544,735 |
| Novel peaks added across cohorts | ~2.06M |
| Final v1.1 peak count | **2,601,787** |

Full peak provenance in `peak_provenance.parquet` (not shipped in this bundle due to size; archived at `s3://.../release/peak_provenance.parquet`).

---

## 4. Phase A — per-cohort peak extraction

Author-called peak BEDs recovered from each cohort using the parser appropriate to its deposit format (10x matrix `features.tsv.gz`, cellranger-arc `.h5`, author-released `.peaks.bed`, or RDS/SummarizedExperiment). Filters: `end > start`; non-standard contigs dropped. For fragment-mode cohorts, author peaks preferred when deposited; de novo MACS3 calling (`--call-summits --keep-dup all --nomodel`) applied only when absent.

Narrow-peak BEDs archived at `s3://.../atlas/v2.2/cohorts/<slug>/<slug>_narrow.bed`.

---

## 5. Phase C — per-cohort requantification against the union

Implemented in `scripts/pipeline/phase_C_requantify.py`. For each cohort:

1. Load pre-Phase-C unannotated h5ad.
2. Compute per-cell `nnz`; **drop cells with `nnz < 1000`** (universal per-cell depth pre-filter, applied before any scoring, pseudobulking, or integration).
3. Build sparse overlap map from source peak axis → target union peaks (overlap-weighted projection; counts preserved).
4. Checkpoint per chunk; concatenate on completion.

Output: per-cohort cell × union-peak sparse CSR h5ad at `s3://.../pseudobulk_v23_requant_2026-12-03b/<slug>/<slug>_v23_requant.h5ad`.

---

## 6. Phase D — cell-type annotation

### 6.1 Phase D1 — CATLAS reference label transfer

Per-cell Layer B class assignment uses binary cosine similarity against per-class centroids derived from the CATLAS adult-brain reference. Reference cells binarized at peak level, L2-normalized, averaged within each Layer B class. Per-cell cosine similarity against all centroids; argmax assigned if cosine exceeds the per-cohort null-calibrated confidence floor (per-cohort floors 0.020–0.025).

Validation: ≥ 93% precision against held-out author labels for Oligodendrocyte, Excitatory, OPC, Astrocyte, Inhibitory, Microglia.

### 6.2 Phase D2 — author label overlay

For cohorts with published per-cell labels, author annotations are ingested as sidecar parquets. For cells with high-confidence author labels in CATLAS-undercovered classes (Dopaminergic, Serotonergic, Noradrenergic, Cholinergic; T/B lymphocytes; developmental; Mural subclasses), the author label takes precedence over the CATLAS argmax. Final `major_class` resolver precedence: author > CATLAS-high-confidence > Unclassified.

### 6.3 Layer B vocabulary

**Adult (18 classes):** Astrocyte · Microglia · Oligodendrocyte · OPC · Excitatory · Inhibitory · Endothelial · Mural · Immature_neuron · **Dopaminergic** · **Serotonergic** · **Noradrenergic** · **Cholinergic** · T_cell · B_cell · Immune_other · Neuron_other · Ependymal.

**Fetal (7 classes):** Excitatory · Inhibitory · Astrocyte · OPC · Progenitor · Immature_neuron · Mural.

**Adolescent (7 classes):** Astrocyte · Endothelial · Excitatory · Inhibitory · Microglia · Oligodendrocyte · OPC.

Neuromodulatory subclasses are kept separate from the generic Neuron class because AAV enhancer design targets these populations distinctly.

---

## 7. Phase F — integration

Implemented in `scripts/pipeline/phase_F_integrate.py`. Two-stage design.

### 7.1 Stage 1 — per-cohort filter (fan-out)

For each integration cohort in parallel: read the per-cohort cell × union-peak h5ad; derive `donor_id` via `obs_donor_id_col` lookup against the manifest (preserving region suffix in the Aerts PD case); apply `track=main AND included=YES`; write per-cohort `_f1_obs.parquet` + `_f1_keep.npy`. `.DONE` sentinel atomic last.

### 7.2 Stage 2 — vstack (serial)

Serial concatenation of per-cohort cell-slices. Obs rows concatenated with cohort-slug suffix on `obs_names` for cell-ID uniqueness. X written chunk-by-chunk via h5py direct slice-copy at the CSR level.

### 7.3 Output

`nb_integrated.2026-12-13.h5ad` at `s3://mcginnislab-nb-atlas/integrated/`:

| field | value |
|---|---|
| On-disk shape | 3,658,123 × 2,843,875 |
| Sparse layout | CSR |
| Non-zero entries | 87.2B |
| Size | 378 GiB |

---

## 8. Phase G — per-(peak, class) scoring (v1 columns; still written)

Implemented in `scripts/build_stage_atlases_adult_adolescent_fullct_12-16.py`. "Design B" is the per-donor-class pseudobulk framework shared with the GBM atlas.

### 8.1 Phase 1 — cell-level filter and evaluability inventory

Reads the integrated h5ad `/obs` with h5py. Applies fork filter. Joins donor IDs. Enumerates `(donor, major_class, study)` groups; retains groups with **≥ 20 cells per group** as `evaluable`. Writes `kept_cell_map.parquet` and `donor_class_inventory.parquet`.

### 8.2 Phase 2 — donor × class pseudobulk aggregation (parallel)

For each evaluable `(donor, major_class)` group, aggregates CSR-level fragment counts over all cells in that group across every peak in the union. Parallelized 16-way by hash-based group partitioning on `r5.16xl` (~13 GB RSS/worker, 512 GB RAM total). Per-partition wall-time ~35 min.

### 8.3 Phase 3 — per-class aggregation

Concatenates the 16 per-partition parquets, groups by `(peak_idx, major_class)`, and computes per-(peak × class) metrics:

| metric | definition |
|---|---|
| `n_donors_detect` | donors in this class with fragment count > 0 at this peak |
| `patient_detection_rate` (PDR) | `n_donors_detect / n_donors_in_class` |
| `fraction_open` | overall fraction of cells in class with ≥1 fragment at peak |
| `mean_fragments_per_cell` | fragments per cell within class (raw) |
| `strength_wn` (v1, deprecated 2026-12-19) | `mean_fragments_per_cell × (500 / peak_width)` |
| `log2FC_vs_next_class` (v1, deprecated) | `log2(strength_wn / max_strength_wn_other)` |
| `aav_score` (v1, deprecated) | sigmoid harmonic mean (kept for provenance only) |

### 8.4 Stage split

On 2026-12-16, scoring was split into adult / adolescent / fetal, each independently pseudobulk'd and scored against only its own evaluable donors. See `methods_history/methods_stage_split_2026-12-16.md` (bundled).

---

## 9. Scoring v2 (2026-12-19) — current canonical formulas

Written to the same scored parquets as new columns alongside the v1 columns. v2 is the canonical set as of 2026-12-19.

### 9.1 `strength_wn_v2`

```
strength_wn_v2 = mean_fragments_per_cell × min(1, 500 / peak_width)
```

**Why:** the atlas peak set combines CATLAS-anchored 500 bp peaks with novel-to-CATLAS MACS3 summit peaks that can be as narrow as 50–100 bp. The v1 formula `mean_frags × (500 / width)` inflated narrow summits (a 70 bp peak with 1 frag/cell reported as strength 7.1, numerically indistinguishable from a 500 bp peak with 7 frags/cell). The v2 formula clamps the width multiplier at 1: peaks ≤ 500 bp use their raw per-cell fragment count directly; peaks > 500 bp are still dampened by `500 / width` to prevent wide merged peaks from accumulating fragments trivially. Audit before the change showed 1,888 adult peaks with v1 `strength_wn ≥ 3`, 95% of them narrow summits at long intronic enhancer domains of neural adhesion/scaffold genes (RBFOX1, CSMD1, KCNIP4, NRXN1, DLG2); 93% had log2FC ≤ 0 — the inflated numbers were not attached to selective peaks.

### 9.2 `log2FC_v2`

```
log2FC_v2 = log2( (strength_wn_v2_target + EPS) / (max_strength_wn_v2_other_class + EPS) )
```

Same ratio formula as v1, computed from v2 strengths. EPS = 1e-6.

### 9.3 `aav_score_v2`

For each cell type, over the pool of peaks with `strength_wn_v2 > 0`:

```
strength_pct_v2 = percentile_rank(strength_wn_v2)
spec_pct_v2     = percentile_rank(log2FC_v2)
aav_score_v2    = (strength_pct_v2 + spec_pct_v2) / 2
```

Arithmetic mean of per-class percentile ranks. **Not sigmoid, not harmonic mean** (those were jettisoned; see §12).

### 9.4 v2 rescoring script

`scripts/rescore_v2_12-19.py` (adult + adolescent) and `scripts/rescore_v2_fetal_12-19.py` (fetal). Both compute v2 columns from the existing scored parquet's `mean_fragments_per_cell`, `peak_width` (merged from `peak_metadata.2026-12-13.parquet`), and `major_class`. In-place column addition — original v1 columns retained for provenance.

Elapsed: ~2 min adult + ~0.3 min adolescent + ~0.1 min fetal on a MacBook.

---

## 10. Candidate selection (top-1000 per cell type)

Implemented in `scripts/build_candidates_v2_2026-12-19.py`.

### 10.1 Candidate gate

Per `(peak × class)`, admitted to the ranking pool iff all:

```
peak_type == "distal"               # |dist_to_tss| ≥ 2 kb
AND log2FC_v2 > 0                   # most-open in this class
AND patient_detection_rate ≥ 0.40   # universal det floor
AND ( mean_fragments_per_cell ≤ 2.0
      OR patient_detection_rate ≥ 0.60 )   # above-ceiling rescue
```

**Universal detection floor** `det ≥ 0.40` (housekeeping-gene-calibrated). At det = 0.40, the NB atlas recovers ~97% of ~80 canonical housekeeping genes across all classes, matching the GBM atlas's recovery at its 0.60 floor.

**Biological-ceiling rule**: each cell deposits at most 2 fragments at any single peak (two alleles), so `mean_fragments_per_cell ≤ 2.0` is a soft biological upper bound. Peaks exceeding 2.0 are retained only if `det ≥ 0.60`.

### 10.2 Ranking

Top-1000 per class selected by `aav_score_v2` descending. Output: `nb_candidates_{stage}_top1000_v2_2026-12-19.parquet`.

The candidate parquet preserves the live HTML schema (same column names as prior candidate files) populated with v2 values:

- `strength_wn` ← `strength_wn_v2`
- `log2FC_vs_next_class` ← `log2FC_v2`
- `log2FC_vs_primary` ← `log2FC_v2`
- `aav_score` ← `aav_score_v2`
- `F1_primary` ← `aav_score_v2`
- `strength_norm` ← `strength_pct_v2` (0–1)
- `sigmoid_log2FC` ← `spec_pct_v2` (0–1; note: no sigmoid, kept name for schema compatibility only)
- `primary_score` ← `aav_score_v2`

### 10.3 Candidate counts

| stage | classes | gate-passing total | top-1000 total |
|---|---|---|---|
| Adult | 18 | ~1.03M | 18,000 |
| Adolescent | 8 | ~377k | 8,000 |
| Fetal | 7 | ~70k | 7,000 |

---

## 11. Expansion data + top-1000 HTML

### 11.1 Expansion JSON

Implemented in `scripts/build_expansion_v2_2026-12-19.py`. For each top-1000 peak, per-cell-type strength array + per-cohort donor-detected / donor-count / mean-frag-per-cell. Strength array uses the v2 formula (`mean_frags × min(1, 500 / width)`).

Output: `expansion_{stage}_v2_2026-12-19.json.gz`.

### 11.2 Top-1000 HTML

Implemented in `scripts/build_html_v2_2026-12-19.py` + `scripts/add_pm_flag_v2_2026-12-19.py` (postmortem-bias annotation layer).

Reads candidate parquets + expansion JSON; injects a `STAGE_DATA` JSON blob into the HTML template (`live_html_template_12-15.html`); patches scoring-footnote text to `scoring_config v2026-12-19-strength-wn-v2`.

Live at `https://data.mcginnislab.org/normal-brain-atlas/top-1000.html` (also preserved dated at `/top-1000.2026-12-19.html`).

---

## 12. Deprecated components (2026-12-19)

### 12.1 Sigmoid harmonic mean

The v1 `aav_score` column in scored parquets was computed as:

```
sig_lfc  = sigmoid(log2FC_vs_next_class)
str_norm = clip( log1p(strength_wn) / per_class_99th_pctile(log1p(strength_wn)), 0, 1 )
aav_score = 2 × sig_lfc × str_norm / (sig_lfc + str_norm + EPS)
```

This formula is **jettisoned**. Downsides:

- sigmoid saturates (a peak at log2FC +2 and one at +10 get almost the same weight)
- treats log2FC = 0 as arbitrarily "50% specific"
- harmonic mean over-penalizes imbalance in ways that aren't biologically motivated
- obscures biological ranking under a non-linear transform

Percentile rank solves scale-matching without a transform, is robust to outliers, and is directly interpretable ("this peak sits at the 95th percentile of strength and 92nd of specificity in this cell type").

### 12.2 Deprecated scripts

Moved to `scripts/pipeline/_deprecated_2026-12-19/`:
- `phase_H_candidate_rank.py` (wrote F1_primary = sigmoid harmonic mean)
- `phase_H_score.sh`
- `phase_J_outputs.py`
- `phase_J_finalize_upload.sh`

Each file carries a DEPRECATED banner at the top. See `_deprecated_2026-12-19/DEPRECATED.md`.

---

## 13. Reproduction

### 13.1 From the v2 scored parquets (minutes)

```bash
# Rebuild candidates + expansion + HTML for all three stages
python scripts/build_candidates_v2_2026-12-19.py           # ~15 s
python scripts/build_expansion_v2_2026-12-19.py            # ~50 s
python scripts/build_html_v2_2026-12-19.py                 # ~3 s
python scripts/add_pm_flag_v2_2026-12-19.py                # ~5 s
```

Requires: `polars`, `pandas`, `scipy`, `numpy`, `pyarrow`. Local disk ~5 GB; peak RAM ~16 GB.

### 13.2 From pseudobulk (hours)

Rebuilding the scored parquets themselves from pseudobulk runs on EC2 `r5.16xl` (512 GB RAM, 16-way parallel). See `scripts/build_stage_atlases_adult_adolescent_fullct_12-16.py`. The pseudobulk parquet is shipped at `parquets/nb_donor_pseudobulk.2026-12-13.parquet` (12.6 GB, 1.88B rows).

Then apply v2 overlay:

```bash
python scripts/rescore_v2_12-19.py          # adult + adolescent
python scripts/rescore_v2_fetal_12-19.py    # fetal
```

### 13.3 From raw fragments (days, EC2 required)

Full end-to-end reproduction from the archived raw fragments requires reading Phases A through G of §4–§8 and running them per-cohort. The full raw archive is `s3://jpm-atacseq-archive-2026/raw_fragments/` (~2 TB).

### 13.4 Archived inputs

| what | S3 path | size |
|---|---|---|
| Raw fragments (per cohort) | `s3://jpm-atacseq-archive-2026/raw_fragments/<slug>/` | 300 MB – 145 GB per cohort |
| Peak union source BEDs | `s3://.../union_rebuild_kit_v2.3/` | ~2 GB |
| Phase C h5ads | `s3://.../pseudobulk_v23_requant_2026-12-03b/` | ~450 GB |
| Integrated h5ad | `s3://mcginnislab-nb-atlas/integrated/nb_integrated.2026-12-13.h5ad` | 378 GB |
| Pseudobulk parquet | `s3://mcginnislab-nb-atlas/parquets/nb_donor_pseudobulk.2026-12-13.parquet` | 12.6 GB |
| Scored parquets (v2) | `s3://mcginnislab-nb-atlas/parquets/` | ~1.8 GB |
| This bundle | shipped on AWS Open Data at `s3://mcginnislab-nb-atlas/` | this folder |

---

## 14. Figures

Per-cell-type atlas figures (Fig 5–11) produced by `scripts/build_figure_per_ct_nb.py` with wrappers in `scripts/per_figure_wrappers/`. Each figure is a 7-panel layout (A–G) summarizing: pan-type replicability curves, candidate-pool tier table, canonical lineage anchor XY, lead-candidate XY, top-7 specificity + strength tables, top-20 balanced table (det ≥ 60%, ≤ 3 per gene, by `aav_score_v2`), and a candidate-shortlist × 12-cell-type dotplot.

Supporting figures: `scripts/conservation_dotplot_12-18.py` (phastCons100way enrichment per class), `scripts/marker_panel_dotplot_12-18.py` (canonical-marker promoter dotplot across 18 adult classes), `scripts/build_figure1_cohorts.py` (cohort × stage × region overview).

Figures ship as PDF + PNG under the Drive `Figures/` folder, dated 2026-12-19.

---

## 15. Version history (methods-level)

| date | change | document |
|---|---|---|
| 2026-12-03 | Width-fix of 79,395 peaks | methods_width_fix_2026-12-05.md |
| 2026-12-07 | v1.0 release (deprecated harmonic mean, switched Phase H to arithmetic percentile ranks within top-1000 only) | METHODS_release_v1.0_2026-12-07.md |
| 2026-12-09 | TSS-annotation refresh | methods_tss_fix_2026-12-09.md |
| 2026-12-16 | Stage split: adult / adolescent / fetal scored independently | (this document §8.4) |
| 2026-12-19 | **strength_wn_v2** (clamp width multiplier at 1); **log2FC_v2** / **aav_score_v2** derived; sigmoid harmonic mean jettisoned atlas-wide | METHODS_scoring_v2_2026-12-19.md |

---

## 16. AI-authorship statement

Code for the data ingestion and analysis pipeline — including peak-set assembly, cell-type annotation audits, per-stage scoring overlays, candidate-ranking refactors, and the top-1000 HTML build — were generated using Claude Code (Opus 4.7). All scientific decisions, inclusion/exclusion policies, scoring-formula choices, and interpretations in this manuscript are the authors', and the authors take full responsibility for the work.
