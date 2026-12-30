# Figure 11 — Endothelial cells (panel stats)

Source script: `analysis_2026-12-26/scripts/build_figure_per_ct_nb_v13_2026-12-26.py --ct Endothelial --fig-num 11`
File: `Figure 11 Endothelial cells 2026-12-26.pdf` / `.png`
Source parquet: `nb_scored_adult_v13_2026-12-26.parquet` (adult strict, n_eval>=25 denom)

## Panel A — Replicability curves
- n_eval donors for `Endothelial` (median across peaks): 96.0
- n_eval donors for `Endothelial` (max): 96
- single_donor_leakage_risk: False

## Panel B — Peak pool size (distal, |TSS|>2kb)
- Total distal peaks scored for `Endothelial`: 1,314,054
- Reliable (det >= 0.40, log2FC >= 1.0): 7,132
- +Selective (det >= 0.70, log2FC >= 1.0): 387
- +Strong (det == 1.00, log2FC >= 1.0): 0

## Panel D — Top specificity (top-5 by log2FC_v2_cpm_bounded, distal, det>=0.40)
- `chrX:3145619-3146119`  log2FC=4.66  cpm_wn=5.746  det=0.58  gene=ARSF (+105,386 bp)
- `chr1:182206752-182207251`  log2FC=4.54  cpm_wn=12.825  det=0.70  gene=LINC01344 (+106,810 bp)
- `chr1:214977057-214977556`  log2FC=4.37  cpm_wn=7.996  det=0.59  gene=KCNK2 (-27,986 bp)
- `chr1:47515131-47515631`  log2FC=4.25  cpm_wn=5.260  det=0.48  gene=FOXD2 (+77,088 bp)
- `chr1:228964135-228964635`  log2FC=4.24  cpm_wn=10.870  det=0.73  gene=MIR4454 (+210,166 bp)

## Panel E — Top strength (top-5 by strength_wn_v2, distal, det>=0.40)
- `chr1:94237361-94237860`  strength=0.143  log2FC=1.54  det=0.91  gene=ARHGAP29 (+9,886 bp)
- `chr1:27504262-27504761`  strength=0.135  log2FC=1.13  det=0.77  gene=WASF2 (-14,096 bp)
- `chr1:94045474-94045973`  strength=0.132  log2FC=2.68  det=0.91  gene=ABCA4 (+75,175 bp)
- `chr12:5511840-5512340`  strength=0.131  log2FC=1.37  det=0.69  gene=NTF3 (+79,733 bp)
- `chr10:102782968-102783467`  strength=0.127  log2FC=1.51  det=0.80  gene=WBP1L (+39,021 bp)

## Thresholds used
- Evaluability: n_cells_per_donor >= 50
- Denom pool floor: n_eval_donors >= 25 (adult)
- Scoring recipe: `rescore_v13_adult_strict_2026-12-27.py` — Option B 8-canonical denom, CPM(0.1) log2FC, within-SN-bound for Dopaminergic only, deterministic crc32 tie-break
