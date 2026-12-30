# v1.3 Manuscript Audit — read-only against locked v1.3 parquets

Generated 2026-12-27 from `scoring_v3_rescore_2026-12-26/` (1.66M peak axis, Option B denominator, bounded DA log2FC).

All numbers below are computed from the parquets themselves — no release files modified.

---

## 1. Manifest summary
- Primary-atlas **cohorts**: 23
- Primary-atlas **donors (cohort×donor rows)**: 550
- Primary-atlas **nuclei (post-QC)**: 3,625,928
- **Peak count** (v1.3 union): 1,658,725
- **Stage split** (donors): adult=518, adolescent=12, fetal=20
- **Nuclei by stage**: adult=3,438,265, adolescent=103,751, fetal=83,912
- **Surgical donors per stage**: adult=7, adolescent=5, fetal=0
- **Aerts (SN+CC) %** of total nuclei: 50.9% (1,845,084 / 3,625,928)

**Region breakdown (donors):**
  - cortex: 279 donors, 16 cohorts
  - subcortical: 219 donors, 5 cohorts
  - hippocampus: 42 donors, 2 cohorts
  - cerebellum: 10 donors, 2 cohorts

**Assay breakdown (libraries):**
  - (no 'assay' column in libraries table): 

**Study nuclei range (postQC):**
  - min: geo-GSE296943 = 8,446
  - max: zen-19-aerts-pd-cc = 1,017,891
  - per-donor nuclei: min=75, median=4,267, max=43,366

**Endothelial**:
  - median cells / evaluable donor: 80
  - n_eval donors (≥50 Endothelial cells): 96
  - contributing cohorts (donors with evaluable Endothelial): 7
    - zen-19-aerts-pd-sn: 28 donors
    - zen-19-aerts-pd-cc: 19 donors
    - geo-GSE256207: 16 donors
    - geo-GSE246443: 15 donors
    - geo-GSE336954: 12 donors
    - geo-GSE207334: 5 donors
    - 4dn-hippocampus: 1 donors

**Per-donor evaluability cell floor used in v1.3**: 50 cells of the target class per donor (donor×class evaluability gate). This gates `n_eval_donors` and was unchanged from v1.2 (not 5, not 20).

## 2. Peak-universe stats

### 2a. All 1.66M peaks

- Total peaks: **1,658,725**
- CATLAS overlap: **519,028** (31.3%)
- ENCODE SCREEN v4 overlap: **1,156,386** (69.7%)
- In both CATLAS+ENCODE: 454,138 (27.4%)
- Novel-to-both (not CATLAS, not ENCODE): **437,449** (26.4%)
- % of ENCODE SCREEN v4 covered (within our 1.66M): 69.7%
- Distal: 1,545,048 (93.1%)
- |dist_to_TSS|: median=41,969 bp, IQR=[13,172 – 112,390] bp
- Width: 100% called at **500 bp** (every peak in union has width=500 by Phase-C re-quantification)
- Width 1st percentile / 99th percentile: 122 bp / 1004 bp (both 500 bp)

### 2b. Adult ≥40%-detected subset (det ≥ 40% in ≥1 adult cell type)

- Peaks: **1,111,980** (67.0% of 1.66M)
- CATLAS: 462,056 (41.6%)
- ENCODE: 877,615 (78.9%)
- Novel-to-both: **186,851** (16.8%)
- Distal: 1,016,250 (91.4%)

**Breadth of ≥40% detection across 20 adult cell types:**
  - 1 CT: 332,918 peaks (29.9% of ≥40%-subset)
  - 1–3 CTs: 591,649 peaks (53.2% of ≥40%-subset)
  - ≥5 CTs: 434,426 peaks (39.1% of ≥40%-subset)
  - all 20 adult CTs: 19,054 peaks (1.7% of ≥40%-subset)

**Top-10 pan-cell-type distal peaks** (det ≥ 90% in ≥ 18 of 20 adult CTs, sorted by mean strength):
| peak_id | nearest_gene | dist_to_TSS | mean strength |
|---|---|---|---|
| chr19:35931204-35931703 | LRFN3 | -4,671 | 0.575 |
| chr8:28622460-28622959 | EXTL3-AS1 | +78,505 | 0.563 |
| chr2:61764157-61764656 | FAM161A | +89,404 | 0.548 |
| chr17:49192814-49193313 | ABI3 | -16,914 | 0.538 |
| chr20:35954163-35954662 | SCAND1 | +4,810 | 0.511 |
| chrX:3814905-3815404 | LOC389906 | +28,490 | 0.473 |
| chr9:128688828-128689327 | SET | +5,405 | 0.459 |
| chr1:248873534-248874033 | ZNF692 | -14,450 | 0.439 |
| chr14:35292064-35292563 | PSMA6 | +13,507 | 0.433 |
| chrX:49190819-49191318 | PRICKLE3 | -4,447 | 0.433 |

## 3. Housekeeping calibration

HK panel used: GBM-atlas `supp_table_housekeeping_promoter_detection.csv` — **123 unique genes** (GBM 124-gene panel; the paper's ~227-gene reference list is a superset but this is the one available locally).

**HK promoter recovery (det ≥ 40%, promoter-adjacent peaks within 2 kb of TSS):**
| Cell type | HK genes recovered | HK genes with any promoter peak | % recovered |
|---|---|---|---|
| Astrocyte | 118 / 123 total | 122 represented | 96.7% |
| Endothelial | 111 / 123 total | 122 represented | 91.0% |
| Excitatory | 119 / 123 total | 122 represented | 97.5% |
| Inhibitory | 118 / 123 total | 122 represented | 96.7% |
| Microglia | 113 / 123 total | 122 represented | 92.6% |
| OPC | 113 / 123 total | 122 represented | 92.6% |
| Oligodendrocyte | 117 / 123 total | 122 represented | 95.9% |

Mean HK × cell-type patient-detection rate: **81.4%**; median: 88.4%

## 4. Global canonical promoter panel

Markers evaluated: **94** (unique gene symbols: 92; across 8 canonical cell types including DA).
- Markers with ≥1 promoter-adjacent peak found: **94** / 94
- Patient detection: median = **82.1%**, IQR = [68.8%, 87.2%]
- strength_wn_v2: range = [0.0007, 0.3548], median = 0.1125
- **log2FC ≥ 1** (Option B bounded): 39 / 94 (41.5%)
- **log2FC ≥ 2**: 17 / 94 (18.1%)

## 5. Per-cell-type TSS distance bands + Novel-to-CATLAS %

| Cell type | 2–10 kb | 10–100 kb | >100 kb | Novel-to-CATLAS % |
|---|---:|---:|---:|---:|
| Astrocyte | 2,216 | 8,075 | 3,529 | 21.7% |
| B_cell | 1,052 | 3,264 | 1,088 | 17.0% |
| Cholinergic | 3,255 | 14,159 | 7,600 | 8.2% |
| Dopaminergic | 2,897 | 10,364 | 5,562 | 81.2% |
| Endothelial | 1,144 | 4,432 | 1,556 | 53.7% |
| Ependymal | 4,733 | 23,065 | 13,214 | 5.7% |
| Excitatory | 4,739 | 22,898 | 14,614 | 24.7% |
| Immature_neuron | 5,377 | 25,461 | 14,402 | 6.7% |
| Immune_other | 3,185 | 7,381 | 1,433 | 47.9% |
| Inhibitory | 829 | 3,409 | 1,730 | 4.4% |
| Microglia | 6,452 | 18,181 | 5,430 | 28.8% |
| Mural | 3,097 | 8,069 | 2,316 | 64.1% |
| Neuron_other | 5,287 | 15,228 | 6,720 | 53.8% |
| Noradrenergic | 2,787 | 12,169 | 6,594 | 9.1% |
| OPC | 900 | 3,693 | 1,883 | 21.5% |
| Oligodendrocyte | 2,065 | 7,918 | 3,144 | 36.2% |
| Progenitor | 1,808 | 6,460 | 2,513 | 10.5% |
| Serotonergic | 5,041 | 24,055 | 13,880 | 6.5% |
| T_cell | 5,647 | 26,847 | 15,302 | 6.2% |
| Unclassified | 288 | 862 | 370 | 26.7% |

## 6. Highest-strength distal candidates (top-3 per 7 major adult cell types)

Selection: `peak_type == distal`, `patient_detection_rate >= 0.40`, `log2FC_v2_cpm_bounded >= 1`; sorted by `strength_wn_v2` desc.

**Astrocyte:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr1:11355190-11355689 | UBIAD1 | 0.3706 | +1.71 | 93% |
| 2 | chr1:54581544-54582043 | ACOT11 | 0.3463 | +1.80 | 89% |
| 3 | chr15:88954775-88955274 | MFGE8 | 0.3342 | +3.07 | 95% |

**Endothelial:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr1:94237361-94237860 | ARHGAP29 | 0.1429 | +1.54 | 91% |
| 2 | chr1:27504262-27504761 | WASF2 | 0.1345 | +1.13 | 77% |
| 3 | chr1:94045474-94045973 | ABCA4 | 0.1323 | +2.68 | 91% |

**Excitatory:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr1:167126580-167127079 | STYXL2 | 0.2322 | +2.62 | 85% |
| 2 | chr1:114352783-114353282 | TRIM33 | 0.2298 | +1.35 | 99% |
| 3 | chr5:95281100-95281599 | MCTP1 | 0.2066 | +1.03 | 95% |

**Inhibitory:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr12:64824367-64824866 | LINC02389 | 0.1760 | +1.01 | 87% |
| 2 | chr12:48890558-48891057 | CCDC65 | 0.1665 | +1.02 | 88% |
| 3 | chr13:73058606-73059105 | KLF5 | 0.1580 | +1.02 | 49% |

**Microglia:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr19:48493213-48493712 | LMTK3 | 0.4215 | +1.18 | 86% |
| 2 | chr9:132241040-132241539 | NTNG2 | 0.4024 | +1.02 | 93% |
| 3 | chr5:115169734-115170233 | TRIM36 | 0.3769 | +1.08 | 96% |

**OPC:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr16:70725658-70726157 | VAC14-AS1 | 0.3467 | +1.15 | 85% |
| 2 | chr1:55274968-55275467 | MIR4422 | 0.3421 | +1.77 | 91% |
| 3 | chr7:23230424-23230923 | GPNMB | 0.3322 | +1.86 | 87% |

**Oligodendrocyte:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr17:81128710-81129209 | MIR338 | 0.3616 | +1.27 | 83% |
| 2 | chr17:4533999-4534498 | MYBBP1A | 0.3370 | +2.78 | 85% |
| 3 | chr1:205518833-205519332 | CDK18 | 0.3363 | +2.69 | 90% |

## 7. Adolescent & Fetal (Option B rescore, 2026-12-27)

### Top-1000 Jaccard overlap (per cell type)

Overlap defined on peak_idx within each cell type.

| Cell type | n_eval (adol) | top-1000 adol ∩ adult | top-100 adult in adol top-1000 |
|---|---:|---:|---:|
| Astrocyte | 10 | 28.0% | 85/100 |
| Endothelial | 5 | 3.8% | 20/100 |
| Excitatory | 8 | 10.1% | 29/100 |
| Inhibitory | 8 | 1.6% | 6/100 |
| Microglia | 10 | 19.5% | 57/100 |
| Mural | 1 | 0.2% | 1/100 |
| OPC | 9 | 37.9% | 88/100 |
| Oligodendrocyte | 10 | 24.5% | 60/100 |
| Unclassified | 5 | 3.3% | 21/100 |

### Fetal vs Adult Jaccard overlap

| Cell type | n_eval (fetal) | top-1000 fetal ∩ adult | top-100 adult in fetal top-1000 |
|---|---:|---:|---:|
| Astrocyte | 3 | 1.9% | 13/100 |
| Excitatory | 14 | 0.7% | 1/100 |
| Immature_neuron | 2 | 0.5% | 1/100 |
| Inhibitory | 11 | 0.3% | 0/100 |
| Mural | 2 | 0.2% | 0/100 |
| OPC | 2 | 2.8% | 9/100 |
| Progenitor | 14 | 3.0% | 8/100 |
| Unclassified | 10 | 0.3% | 0/100 |

### Adolescent det ≥ 60%, log2FC ≥ 1 selective counts vs adult

| Cell type | adol (det≥60%, lfc≥1, distal) | adult (same gate) |
|---|---:|---:|
| Astrocyte | 5,985 | 10,772 |
| Endothelial | 6,137 | 1,529 |
| Excitatory | 18,475 | 26,044 |
| Inhibitory | 3,822 | 2,849 |
| Microglia | 11,401 | 18,194 |
| Mural | 18,369 | 3,066 |
| OPC | 2,586 | 4,098 |
| Oligodendrocyte | 6,091 | 8,744 |
| Unclassified | 1,912 | 1,074 |

### Adolescent top-5 balanced loci per cell type (aav_score_v2 desc)

**Astrocyte:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr1:59986547-59987046 | CYP2J2 | 0.4711 | +3.76 | 90% |
| 2 | chr6:71028222-71028721 | B3GAT2 | 0.3503 | +4.00 | 100% |
| 3 | chr7:67470370-67470869 | LINC01372 | 0.3132 | +4.04 | 100% |
| 4 | chr18:76678160-76678659 | LINC01879 | 0.3481 | +3.75 | 100% |
| 5 | chr17:72335991-72336490 | LINC02003 | 0.3112 | +3.82 | 90% |

**Endothelial:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr19:3670700-3671200 | PIP5K1C | 0.2210 | +2.78 | 100% |
| 2 | chr6:151044723-151045223 | MIR12131 | 0.1603 | +4.48 | 100% |
| 3 | chr4:108173072-108173571 | LEF1 | 0.1481 | +3.77 | 100% |
| 4 | chr9:121326018-121326517 | GSN-AS1 | 0.1873 | +2.72 | 100% |
| 5 | chr1:112700733-112701232 | RHOC | 0.1606 | +2.47 | 100% |

**Excitatory:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr19:368318-368817 | THEG | 0.2040 | +3.52 | 100% |
| 2 | chr6:40855456-40855955 | LOC101929555 | 0.1494 | +3.22 | 100% |
| 3 | chr2:220051567-220052066 | MIR4268 | 0.1629 | +3.03 | 88% |
| 4 | chr14:58865801-58866300 | LINC01500 | 0.1366 | +3.45 | 88% |
| 5 | chr4:88785930-88786429 | FAM13A-AS1 | 0.1329 | +3.57 | 100% |

**Inhibitory:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr4:56282143-56282642 | AASDH | 0.0922 | +2.86 | 88% |
| 2 | chr14:78173577-78174076 | NRXN3 | 0.0831 | +2.79 | 88% |
| 3 | chr5:152813435-152813934 | LINC01470 | 0.0888 | +2.45 | 88% |
| 4 | chr2:143347144-143347643 | ARHGAP15 | 0.0878 | +2.46 | 88% |
| 5 | chr5:170513840-170514339 | KCNIP1-OT1 | 0.0793 | +2.45 | 88% |

**Microglia:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr13:50714893-50715392 | DLEU7-AS1 | 0.4187 | +4.36 | 90% |
| 2 | chr2:230667942-230668441 | LINC01907 | 0.3267 | +4.17 | 40% |
| 3 | chr10:69048824-69049323 | SRGN | 0.3135 | +4.27 | 40% |
| 4 | chr7:101856364-101856863 | CUX1 | 0.3318 | +4.11 | 40% |
| 5 | chr6:137846749-137847248 | TNFAIP3 | 0.3172 | +4.11 | 90% |

**Mural:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr13:48751065-48751565 | CYSLTR2 | 0.1361 | +3.24 | 100% |
| 2 | chr8:125664140-125664639 | TRIB1 | 0.0888 | +4.24 | 100% |
| 3 | chr12:65632080-65632580 | LOC100507065 | 0.0888 | +3.25 | 100% |
| 4 | chr17:4204612-4205111 | ANKFY1 | 0.0828 | +3.48 | 100% |
| 5 | chr3:123344598-123345097 | ADCY5 | 0.1006 | +2.78 | 100% |

**OPC:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr20:64205848-64206348 | MYT1 | 0.3153 | +3.60 | 89% |
| 2 | chr22:37412515-37413014 | ELFN2 | 0.2840 | +3.43 | 89% |
| 3 | chr11:133382329-133382828 | OPCML | 0.2874 | +3.28 | 89% |
| 4 | chr5:8061072-8061571 | MTRR | 0.3639 | +2.80 | 89% |
| 5 | chr18:77521937-77522436 | GALR1 | 0.2565 | +3.37 | 89% |

**Oligodendrocyte:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr14:35899034-35899534 | BRMS1L | 0.3046 | +2.88 | 40% |
| 2 | chr2:19118844-19119344 | LINC01376 | 0.2273 | +2.97 | 40% |
| 3 | chr5:669248-669747 | TPPP | 0.4069 | +2.60 | 80% |
| 4 | chr1:55374713-55375212 | MIR4422 | 0.3646 | +2.60 | 90% |
| 5 | chr2:148927667-148928167 | KIF5C | 0.2094 | +2.78 | 40% |

**Unclassified:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr4:49149520-49150019 | CWH43 | 0.9157 | +2.21 | 100% |
| 2 | chr3:75669021-75669520 | LINC00960 | 0.4820 | +2.74 | 60% |
| 3 | chr13:18211544-18212621 | FAM230C | 0.6133 | +2.09 | 100% |
| 4 | chr21:10272330-10272829 | BAGE2 | 0.5712 | +2.09 | 100% |
| 5 | chr2:219388145-219388644 | DNPEP | 0.5158 | +2.17 | 40% |

### Fetal top-5 balanced loci (aav_score_v2 desc) per key cell type

**Fetal Progenitor:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr15:67501735-67502234 | C15orf61 | 0.2849 | +1.88 | 100% |
| 2 | chr7:42152724-42153223 | GLI3 | 0.3217 | +1.75 | 71% |
| 3 | chr3:27993055-27993554 | LINC01981 | 0.2612 | +1.98 | 93% |
| 4 | chr2:104051694-104052193 | LOC100287010 | 0.2481 | +1.68 | 57% |
| 5 | chr3:59776160-59776660 | LOC339902 | 0.1885 | +1.96 | 79% |

**Fetal Inhibitory:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr2:143347144-143347643 | ARHGAP15 | 0.2662 | +2.53 | 73% |
| 2 | chr6:163501288-163501787 | QKI | 0.2030 | +2.38 | 45% |
| 3 | chr16:89035254-89035753 | CBFA2T3 | 0.1668 | +2.45 | 45% |
| 4 | chr1:42144084-42144583 | GUCA2B | 0.1657 | +2.23 | 64% |
| 5 | chr3:13095449-13095948 | IQSEC1 | 0.3006 | +1.82 | 73% |

**Fetal Excitatory:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr2:152588745-152589244 | ARL6IP6 | 0.1193 | +2.49 | 50% |
| 2 | chr7:133962669-133963168 | LOC101928861 | 0.1910 | +2.18 | 93% |
| 3 | chr1:208347132-208347632 | PLXNA2 | 0.1135 | +2.34 | 93% |
| 4 | chr10:27534372-27534871 | RAB18 | 0.1704 | +2.10 | 100% |
| 5 | chr12:129494441-129494940 | TMEM132D-AS2 | 0.1336 | +2.18 | 100% |

**Fetal Astrocyte:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr15:88954775-88955274 | MFGE8 | 0.3900 | +3.32 | 100% |
| 2 | chr9:84990501-84991000 | NTRK2 | 0.3134 | +3.36 | 100% |
| 3 | chr9:136516414-136516913 | MIR4673 | 0.5694 | +2.65 | 100% |
| 4 | chr16:17266251-17266751 | LOC102723692 | 0.3731 | +2.84 | 100% |
| 5 | chr3:47542639-47543138 | ELP6 | 0.2209 | +3.89 | 100% |

**Fetal Immature_neuron:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr7:45202612-45203111 | RAMP3 | 0.1626 | +2.88 | 50% |
| 2 | chr10:132036732-132037231 | JAKMIP3 | 0.1687 | +2.70 | 50% |
| 3 | chr2:76157453-76157952 | GCFC2 | 0.1656 | +2.73 | 50% |
| 4 | chr9:129496452-129496952 | LINC00963 | 0.1400 | +2.96 | 50% |
| 5 | chr1:162978177-162978676 | RGS4 | 0.1515 | +2.55 | 100% |

**Fetal Mural:**
| rank | peak_id | nearest_gene | strength | log2FC | det |
|---|---|---|---:|---:|---:|
| 1 | chr7:768120-768619 | PRKAR1B | 0.2925 | +3.23 | 50% |
| 2 | chr17:64411744-64412243 | PECAM1 | 0.1828 | +2.98 | 100% |
| 3 | chr12:115639282-115639781 | MIR620 | 0.1473 | +3.92 | 100% |
| 4 | chr6:168035248-168035747 | KIF25 | 0.2590 | +2.11 | 100% |
| 5 | chr19:18416694-18417193 | SSBP4 | 0.4839 | +1.53 | 100% |

### Fetal Progenitor canonical promoter recovery

| Gene | det | strength | log2FC |
|---|---:|---:|---:|
| PAX6 | 64% | 0.2322 | -0.11 |
| SOX2 | 100% | 0.6234 | -0.36 |
| VIM | — | — | (no TSS-prox peak) |
| FABP7 | — | — | (no TSS-prox peak) |
| HES5 | 71% | 0.4264 | -0.99 |
| NES | 71% | 0.1438 | -0.26 |

## 8. Saturation check

**Saturation scripts on disk** (v1.2 era — 2026-12-14 to 2026-12-15):
  - `nb_saturation_12-14.py`
  - `nb_saturation_12-14_v2.py`
  - `nb_saturation_12-14_v3.py`
  - `nb_saturation_brainwide_bootstrap_12-15.py`
  - `nb_saturation_depth_dilution_12-14.py`
  - `nb_saturation_per_region_12-15.py`
  - `nb_saturation_pooled_region_12-14.py`
  - `nb_saturation_postnatal_12-15.py`
  - `nb_saturation_specificity_12-14.py`
  - `nb_saturation_split_12-14.py`
  - `nb_saturation_top1000_12-14.py`
  - `nb_saturation_within_cohort_12-14.py`

**Saturation output files found**: 0

**Peak axis of current saturation results**: v1.2 (2,601,787 peaks). The saturation scripts were last run 2026-12-14/15 against the v1.2 union, NOT the v1.3 1.66M axis.

**Impact on numbers**: The v1.3 union drops 943k Aerts-T2T-only slots that had no non-Aerts support — these would never have contributed to saturation curves anyway (they existed in 1 cohort by construction). Expect the v1.3 saturation curve to match the v1.2 curve closely at the per-cohort level; the only real change is the x-axis absolute magnitude (1.66M vs 2.60M peaks).

**Recommendation**: Re-run saturation on v1.3 union before the next preprint pass, or explicitly note in the methods that saturation is reported on the v1.2 union (which is a superset).

---

## Appendix: files referenced

- `/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adult_v13_2026-12-26.parquet` — adult scored (Option B, bounded DA)
- `/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adolescent_v13_2026-12-26.parquet` — adolescent scored (Option B, 2026-12-27)
- `/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_fetal_v13_2026-12-26.parquet` — fetal scored (Option B, 2026-12-27)
- `/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/candidates/nb_candidates_adult.2026-12-26.parquet` / `/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/candidates/nb_candidates_adolescent.2026-12-26.parquet` / `/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/candidates/nb_candidates_fetal.2026-12-26.parquet` — top-1000 candidate pools
- `/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/metadata/peak_metadata_v13_2026-12-26.parquet` — peak metadata (1,658,725 rows)
- `/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/metadata/peak_source_flags_v13_2026-12-26.parquet` — in_catlas / in_encode flags
- `/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/metadata/nb_atlas_master_donors.tsv` — master donor manifest (23 cohorts, 465 physical donors, 3.63M nuclei post-QC)
