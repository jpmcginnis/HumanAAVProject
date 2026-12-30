# Figure 1 — Atlas composition (panel stats)

Source script: `analysis_2026-12-26/scripts/build_figure1_cohorts_v13_2026-12-29.py`
File: `Figure 1 cohorts 2026-12-29.pdf` / `.png`
Data: `analysis_2026-12-26/metadata/nb_atlas_master_donors.tsv` filtered to `track == "main"` AND `included == "YES"`
Supersedes: `Figure 1 cohorts 2026-12-08.v-hpacker.*` (pre-v1.3 undocumented build)

## Locked v1.3 numbers plotted

| Quantity | Value |
|---|---:|
| Independent studies | 22 |
| Main cohorts | 23 |
| Unique physical donors | 465 |
| Cohort–donor rows | 550 |
| &nbsp;&nbsp;adult | 518 |
| &nbsp;&nbsp;adolescent | 12 |
| &nbsp;&nbsp;fetal | 20 |
| Nuclei (post-QC) | 3,625,928 |
| GRCh38 union peaks | 1,658,725 |
| Adult cell-type classes | 17 |
| Adolescent cell-type classes | 8 |
| Fetal cell-type classes | 7 |
| Supplementary subclass | Adult cerebellar granule neuron |

## Panel A — Atlas at a glance
Seven hero-stat rows listing the locked numbers above verbatim.

## Panel B — Per-cohort donor counts, stacked by stage
- 23 horizontal bars, one per main cohort (short-slug labels; `geo-` / `zen-19-` / `cxg-2-` / `4dn-` prefixes stripped).
- Stacked by stage colour (adult / adolescent / fetal). Columns-donor rows is the x-axis.
- Top 5 cohorts by donor count: aerts-pd-cc (111), aerts-pd-sn (86), GSE277313 (80), hippocampus (40), GSE256207 (35).
- Fetal is visible on GSE305146 (20) and GSE193688 (one donor); adolescent visible on veiga-adolescent (12) and 1 GSE305146.

## Panel C — Per-region composition (4 regions)
Grouped bars; left axis = donors / cohort–donor rows (integer), right axis = nuclei (SI units).

| region_category | unique donors | cohort–donor rows | nuclei |
|---|---:|---:|---:|
| cortex | 279 | 279 | 1,801,015* |
| subcortical | 219 | 219 | 1,845,084* |
| hippocampus | 42 | 42 | 324,230 |
| cerebellum | 10 | 10 | 71,525 |

*Totals from the shipped master_donors `n_cells` sum per region_category; the four sum to the atlas total 3,625,928 (subcortical includes Aerts SN+CC).

## Panel D — Per-cohort nuclei (log x-axis)
- 23 horizontal bars sorted ascending; log scale 10⁴ to 10⁶.
- Top 5 by nuclei: aerts-pd-cc 1,017,891 · aerts-pd-sn 827,193 · hippocampus 324,230 · GSE336954 268,310 · GSE256207 145,805.
- Smallest: GSE296943 (8,446).

## Reproducibility
```
python "analysis_2026-12-26/scripts/build_figure1_cohorts_v13_2026-12-29.py"
```
The script reads only `metadata/nb_atlas_master_donors.tsv` and `metadata/nb_atlas_cohorts.tsv` from the sibling `metadata/` directory, applies the `track=="main"` + `included=="YES"` filter, and emits PDF + PNG into `figures/`. Runtime: ~3 seconds; no large parquet load required.
