# CHANGELOG — NB atlas v1.2 → v1.3

Release date: 2026-12-26
Concept DOI (reserved for v1.3): 10.5281/zenodo.25029608 (minted on public push after review)

## Summary

v1.3 fixes four red flags from the v1.2 external review, plus a fifth caught during the 2026-12-27 audit:
1. Aerts PD cohort was on T2T-CHM13v2.0 coordinates, not GRCh38 — lifted, reprojected, union rebuilt (2.60M peaks → **1.66M peaks**).
2. Residual catch-all buckets (`Immune_other` / `Neuron_other` / `Unclassified`) were polluting every class's log2FC denominator — switched to **8-class canonical pool** (Option B). This rescued canonical Microglia, Oligodendrocyte, and OPC markers that were being diluted.
3. 93% of top DA candidates were driven by Aerts-SN vs. non-Aerts cross-study batch artifact, not intra-cohort DA biology — **bounded DA log2FC** = `min(global, within-Aerts-SN)`.
4. chr1 peaks were winning ties at the top — deterministic CRC32-based **tie-break**.
5. **(2026-12-27 patch)** The initial `rescore_v13_final.py` didn't apply a stage filter, so the "adult" scored parquet silently included 26 non-adult donors (5 Veiga adolescents + 14 GSE305146 fetal + 2 Hwang mixed-stage + 2 Adams adolescents + 1 GSE336954 adolescent + 2 4dn-hippocampus adolescents hc77/hc78 — the last pair contributed only Unclassified cells and so did not reach the powered-7 canonical denominators). Re-ran with strict `stage=='adult'` filter (`rescore_v13_adult_strict_2026-12-27.py`) — see §12 below.

Rare-class leakage flag added (`single_donor_leakage_risk` for n_eval < 5). Mural depth asymmetry contained by n_eval ≥ 25 denominator floor. Under strict-adult (§12), **8 classes** are flagged `single_donor_leakage_risk = True`: the 7 user-facing rare classes (B_cell, T_cell, Cholinergic, Noradrenergic, Serotonergic, Ependymal, **Immature_neuron** — the last of these dropped from 6 → 4 evaluable donors after the strict filter) plus **Progenitor** in the parquet (18 → 4 donors; Progenitor is not shown in the adult viewer). The n_eval ≥ 25 floor (Section 4) and n_eval < 5 flag (Section 6) remain separate thresholds.

## Peak axis change

- v1.2: 2,601,787 peaks (includes 943,062 Aerts-T2T-only slots, 29,264 of them past GRCh38 chrom ends)
- **v1.3: 1,658,725 peaks** (21 non-Aerts cohorts' union; Aerts fragments lifted to GRCh38 and remapped onto this union)
- Peak-index remap table: `metadata/peak_idx_remap_old_to_new_v13.parquet`

## Scoring changes

| component | v1.2 | v1.3 |
|---|---|---|
| log2FC denominator | all non-target classes present in donor's region | **8 canonical only** (Astro, DA, Endo, Exc, Inh, MG, OPC, Oligo); Immune_other / Neuron_other / Unclassified excluded from the denominator pool (but still scored as targets themselves against the same 8 canonical) |
| Dopaminergic log2FC | `log2FC_v2_cpm_global` | `log2FC_v2_cpm_bounded = min(global, within_aerts_sn)` |
| n_eval ≥ 25 denominator floor | n/a | Mural (n=12) excluded from AAV prioritization |
| n_eval < 5 leakage flag | n/a | 7 rare classes flagged `single_donor_leakage_risk` |
| tie-break | peak_idx ascending (chr1 bias) | **zlib.crc32(peak_idx) uint32** (deterministic, coordinate-neutral) |
| raw-fpc pseudocount | 1e-6 | **1e-4** |
| CPM log2FC pseudocount | 0.1 | 0.1 (unchanged) |

## Microglia canonical markers (rescued by Option B, not by bounded DA)

| gene | v1.2 log2FC | v1.3 log2FC |
|---|---|---|
| TREM2 | +1.18 | **+4.32** |
| TYROBP | +1.48 | **+3.95** |
| C1QB | +2.12 | **+4.02** |

## Canonical DA promoters (bounded)

| peak | gene | det | log2FC global | within-SN | **bounded** |
|---|---|---|---|---|---|
| chr10:117,240,825 (TSS) | SLC18A2 | 82% | +4.35 | +3.30 | **+3.30** |
| chr11:2.2M | TH | 87% | +3.33 | +2.78 | **+2.78** |
| chr5:1.4M | SLC6A3 | 82% | +3.10 | +2.32 | **+2.32** |
| chr1:165.2M | LMX1A | 80% | +2.48 | +1.59 | **+1.59** |

(v1.2 DA top-20 was 16/20 housekeeping/olfactory artifacts: DBP, NR1D1, OR1F1, etc. All eliminated in v1.3 by the bounded score, not by Option B alone.)

## DA candidate landscape (per actual v1.3 parquet)

| threshold | v1.2 | **v1.3 pre-bounded (global)** | **v1.3 bounded** |
|---|---|---|---|
| DA peaks log2FC ≥ 1 AND det ≥ 0.40 | 583,475 | **165,897** | **18,823** |
| DA peaks log2FC ≥ 2 AND det ≥ 0.80 | 4,112 | **2,275** | **149** |
| DA peaks log2FC ≥ 3 AND det ≥ 0.80 | 892 | **344** | **6** |
| chr19+chr17 fraction of DA top-1000 | 31% | 23.3% | **14.4%** |

> **Scope of the counts above:** All DA rows in the v1.3 scored parquet (`nb_scored_adult_v13_2026-12-26.parquet`), filtered by the threshold stated in each row. No distal (|dist to TSS| ≥ 2 kb) gate, no ENCODE blacklist gate, no MALAT1/NEAT1 removal, no nearest-gene dedup. The `top-1000` candidate pool used in the viewer and figures applies all four gates on top of these, so its counts are strictly smaller.

~93% of top-1000 bounded DA candidates have `within_aerts_sn_log2fc < global_log2fc` — i.e. the within-SN value is the binding constraint of `min()`.

## Microglia n_eval corrected

v1.2 reported n_eval = 447; the correct count for the strict-adult v1.3 pool is **n_eval = 391**. Microglia top-1000 is unchanged quantitatively but the pool size displayed in the viewer and figures is now 391.

## OPC canonical promoter values

(Filled in the v1.3 overview table — see METHODS_v13_delta §8 and the scored parquet `patient_detection_rate` + `strength_wn_v2` columns for PDGFRA, SOX10, OLIG1, OLIG2, CSPG4.)

## Immune_other and Progenitor status

Both are shown in the viewer and are scored as targets in the parquet (log2FC_v2_cpm populated against the 8-canonical comparator pool). Option B removes them from EVERY class's DENOMINATOR, not from the scored parquet itself. In the viewer they appear under the "exploratory" / rare-class caveat because `n_eval_donors` is low (Immune_other n_eval = 26, Progenitor n_eval = 4 (strict adult; was 18 under leaked)).

## Rare-class leakage flag — classes affected

Under strict-adult (§12), `single_donor_leakage_risk = True` for the 7 user-facing rare adult cell types: **B_cell** (n=4), **T_cell** (4), **Cholinergic** (4), **Noradrenergic** (4), **Serotonergic** (4), **Ependymal** (3), **Immature_neuron** (4; dropped from 6 → 4 after the strict-stage filter removed 2 fetal donors). **Progenitor** (n=4; dropped from 18 → 4) is additionally flagged in the parquet but is not shown in the adult viewer. Their candidates remain in the top-1000 for traceability but are not used for AAV prioritization.

## 12. Strict-adult re-score (2026-12-27 patch)

The original `rescore_v13_final.py` (2026-12-26) did not apply a stage filter before counting evaluable donors or aggregating pseudobulk. As a result, 24 non-adult donors leaked into the "adult" scored parquet across most canonical cell types:

- 5 Veiga adolescents (`cxg-2-veiga-adolescent-atac`, ages 6–14) — appeared in every powered canonical class with ≥50 cells
- 14 fetal donors (`geo-GSE305146`, PCW10–20) — concentrated in Excitatory (14) and Inhibitory (11), plus smaller contributions to Astrocyte, OPC, and Mural
- 2 Adams adolescents (`geo-GSE193688`, age 20) — Astrocyte + Microglia + Oligodendrocyte + OPC
- 2 Hwang adolescents (`hwang-girgenti-ptsd-zen15186498`, ages 18–20)
- 1 GSE336954 adolescent (age 18)
- 2 `4dn-hippocampus` adolescents (hc77, hc78, both age 20, Unclassified-only)

The fix (`rescore_v13_adult_strict_2026-12-27.py`) filters the pseudobulk aggregation to strict `stage=='adult'` donors before inventory + aggregation + log2FC computation. The within-Aerts-SN DA bound is recomputed via `fix_within_sn_bound_strict_2026-12-27.py`, matching the original `annotate_da_cohort_bias.py` method (`cpm_wn` + evaluable Aerts-SN donors only); earlier versions of the strict re-score used `cpm` without width-normalization and gave incorrectly deflated within-SN values.

### Strict-adult n_eval per class (what the paper should report)

| Cell type | Scored (leaked) | Strict adult | Δ |
|---|---:|---:|---:|
| Oligodendrocyte | 471 | 461 | −10 |
| Inhibitory | 449 | 430 | −19 |
| OPC | 418 | 407 | −11 |
| Astrocyte | 416 | 403 | −13 |
| Microglia | 401 | 391 | −10 |
| Excitatory | 316 | 294 | −22 (14 fetal) |
| Endothelial | 101 | 96 | −5 (Veiga adol) |
| Dopaminergic | 39 | 39 | 0 |
| Immune_other | 26 | 26 | 0 |
| Progenitor | 18 | **4** ⚠ | −14 (fetal) |
| Mural | 15 | 12 | −3 |
| Immature_neuron | 6 | **4** ⚠ | −2 |

### Strict-adult landscape (log2FC_bounded ≥ 1, det ≥ 40%, distal)

| Cell type | Selective peaks | vs leaked v1.3 |
|---|---:|---:|
| Excitatory | 42,251 | +4,563 |
| Microglia | 30,063 | +102 |
| Dopaminergic (bounded) | 18,823 | −184 |
| Astrocyte | 13,820 | +95 |
| Oligodendrocyte | 13,127 | −128 |
| Endothelial | 7,132 | +873 |
| OPC | 6,476 | +174 |
| Inhibitory | 5,968 | +263 |

Canonical DA promoter sanity: TH bounded +2.78, SLC6A3 bounded +2.32, SLC18A2 bounded +3.30, LMX1A bounded +1.59 — all match the pre-leak v1.3 release values exactly, as expected (DA had 0 leaked non-adult donors).

### Non-canonical scoring caveat

The strict re-score computes log2FC for non-canonical target classes (`Immune_other`, `Neuron_other`, `Mural`, `T_cell`, `B_cell`, etc.) **only over peaks that exist in the 8-canonical × strict-adult pivot** (1,574,714 peaks). The remaining 14,606 peaks observed in strict-adult donors ONLY in non-canonical classes (not in any 8-canonical class) get `log2FC_v2_cpm = NaN` for all non-canonical targets. This is a cosmetic limitation: the 8 powered canonical AAV classes are unaffected, non-canonical cell types aren't used for AAV prioritization, and the NaN rows for non-canonical targets amount to <1% of the peak × class total. A future rescore can use a left join + `max_other = 0` to score these peaks correctly (expected log2FC = log2((target + 0.1) / 0.1), typically high for peaks with any non-canonical signal).

## Adolescent / Fetal stages

**Updated 2026-12-27:** Adolescent and fetal scored parquets are now **re-scored under the Option B canonical denominator on the v1.3 1.66M peak axis** (not just axis-remapped from v1.2). Adult and adolescent now share the full 8-cell-type canonical denominator; fetal uses the 4 canonical cell types present in fetal (excitatory, inhibitory, astrocyte, OPC). Cross-stage log2FC comparisons are directly apples-to-apples.

Script: `scripts/rescore_v13_adol_fetal.py` (2026-12-27). Expansion JSONs + candidate top-1000 parquets + Figures 13–14 rebuilt against the Option B parquets.

Files replaced (2026-12-27):
- `parquets/nb_scored_adolescent_v13_2026-12-26.parquet` (3,889,226 rows, 415 MB) — Option B, 8 canonical denom
- `parquets/nb_scored_fetal_v13_2026-12-26.parquet` (990,513 rows, 103 MB) — Option B, 4 canonical denom (fetal-present subset)
- `candidates/nb_candidates_{adolescent,fetal}.2026-12-26.parquet` — rebuilt
- `expansion/expansion_{adolescent,fetal}_v2_2026-12-26.json.gz` — rebuilt with `ct_pct` arrays matching adult
- `figures/Figure 13 Adolescent atlas 2026-12-27.{pdf,png}`
- `figures/Figure 14 Fetal atlas 2026-12-27.{pdf,png}`

Files deleted from staging:
- `nb_scored_adolescent_v13axis_2026-12-26.parquet` (obsoleted by Option B rescore)
- `nb_scored_fetal_v13axis_2026-12-26.parquet` (obsoleted by Option B rescore)

### Adol/Fetal landscape after Option B (log2FC ≥ 1, det ≥ 40%, distal)

| Cell type | Adol (n_eval) | Adult (n_eval) | Fetal (n_eval) |
|---|---|---|---|
| Excitatory | 19,127 (8) | 42,251 (294) | 3,212 (14) |
| Inhibitory | 3,855 (8) | 5,968 (430) | 708 (11) |
| Astrocyte | 7,696 (10) | 13,820 (403) | 1,360 (3) ⚠ |
| Oligodendrocyte | 7,978 (10) | 13,127 (461) | — |
| Microglia | 13,706 (10) | 30,063 (391) | — |
| OPC | 2,648 (9) | 6,476 (407) | 8,976 (2) ⚠ |
| Endothelial | 10,280 (5) | 7,132 (96) | — |
| Progenitor | — | — | 648 (14) |
| Immature_neuron | — | — | 7,360 (2) ⚠ |

⚠ = `single_donor_leakage_risk` flag set (n_eval < 5).

**Key finding:** The earlier "adolescent > adult" pattern (seen when comparing v1.2 adol-denom counts against v1.3 adult-denom counts) is a denominator-mismatch artifact. Under Option B, adolescent selective-peak pools sit at ~half the adult pool size for every powered canonical cell type except endothelial (which is at n_eval=5 and not separable from small-N noise).

## HTML viewer changes

- Tab order and display labels unchanged from v1.2 (no reorder, no capitalization change)
- `ATLAS_FPC_SCALE = 1.0` (was 2.0); red `+` overflow indicator on bars exceeding 1.0
- **Left panel now shows depth-normalized `% of dominant canonical cell type` (CPM)**; right panel keeps raw width-normalized `frag/cell` (0–1.0). Both scales applied identically to adult, adolescent, and fetal viewers.
- **Expansion panel split: 8 canonical cell types above a dashed divider; non-canonical / low-n_eval classes below** (grey-hatched bars, labeled "Excluded from 8-class log2FC denominator (non-canonical / n < 25)")
- Rare-class warning banner on 7 cell types with n_eval < 5 (B_cell, T_cell, Cholinergic, Noradrenergic, Serotonergic, Ependymal, Immature_neuron) plus Progenitor in the parquet
- Dopaminergic log2FC column shows `log2FC_v2_cpm_bounded`
- `next_class` label reads `<cell type> (within-Aerts-SN)` for the 929/1000 DA rows where within-SN was the binding comparator

## Deliverables (all on the v1.3 peak axis)

See `METHODS_v13_delta_2026-12-26.md` §9. The Aerts-only standalone lifted pseudobulks (`zen-19-aerts-pd-{cc,sn}_lifted_pseudobulk_2026-12-26.parquet`) are intermediate build artifacts already spliced into the master pseudobulk and are not shipped in the public release manifest.

## Combos caveat

Adult combo classes (`combo_PanNeuronal`, `combo_Myelination`, `combo_PanMacroglia`, `combo_PanMyeloid`, `combo_BrainParench`) carry v1.2 scoring forward with peak_idx remapped onto the v1.3 axis (141 Aerts-only T2T slots dropped). Combos are NOT rebuilt with the v1.3 bounded DA scoring because combo definitions don't include DA directly. Flagged in the HTML.

## Scripts in this release

See `METHODS_v13_delta_2026-12-26.md` §11.

## Compute cost

- EC2: none (all compute ran on the local laptop — 16 GB RAM, Apple Silicon)
- Total wall time: ~6 hours
- Peak RAM: ~13 GB (scorer with int32 target-split + streaming splice via pyarrow ParquetWriter)
- Fragments on disk: no change (reused v1.2 h5ads; only Aerts was re-quantified from raw fragments)

## Known gaps

- Adams/Kim 2024 Nat Aging (GSE193688) provides 4 of 39 DA n_eval donors (10%); Aerts-SN (Sigalova 2026) provides 35 (90%). Independent cross-cohort DA validation requires a larger second SN cohort — the v1.3 bounded score is a within-cohort honest ceiling against Aerts-SN batch artifact, not inter-cohort replication. (Note: earlier drafts mis-attributed GSE193688 to Kamath 2022 Nat Neurosci; Kamath 2022 is a separate SN snRNA-seq dataset [GSE178265] that is NOT in v1.3.)
- Mural depth asymmetry contained but not resolved (requires deeper Mural cohort admission for a v1.4+ fix)

## What's next (v1.4+ candidates)

- Admit a larger independent SN cohort (balanced DA inter-cohort replication, relaxes the bounded score)
- Deeper Mural / Endothelial cohort admission for better per-donor depth parity
- Rebuild combo classes against the v1.3 bounded DA score (low priority — combos don't involve DA)
