# Figure 7 — Astrocytes (panel stats)

Source script: `analysis_2026-12-26/scripts/build_figure_per_ct_nb_v13_2026-12-26.py --ct Astrocyte --fig-num 7`
File: `Figure 7 Astrocytes 2026-12-26.pdf` / `.png`
Source parquet: `nb_scored_adult_v13_2026-12-26.parquet` (adult strict, n_eval>=25 denom)

## Panel A — Replicability curves
- n_eval donors for `Astrocyte` (median across peaks): 403.0
- n_eval donors for `Astrocyte` (max): 403
- single_donor_leakage_risk: False

## Panel B — Peak pool size (distal, |TSS|>2kb)
- Total distal peaks scored for `Astrocyte`: 1,452,953
- Reliable (det >= 0.40, log2FC >= 1.0): 13,820
- +Selective (det >= 0.70, log2FC >= 1.0): 7,630
- +Strong (det == 1.00, log2FC >= 1.0): 0

## Panel D — Top specificity (top-5 by log2FC_v2_cpm_bounded, distal, det>=0.40)
- `chrX:112704116-112704615`  log2FC=4.81  cpm_wn=18.037  det=0.92  gene=LHFPL1 (-24,179 bp)
- `chr1:173539868-173540367`  log2FC=4.59  cpm_wn=20.536  det=0.90  gene=PRDX6 (+62,534 bp)
- `chr1:182129169-182129668`  log2FC=4.49  cpm_wn=20.308  det=0.87  gene=ZNF648 (-67,458 bp)
- `chr18:7095318-7095817`  log2FC=4.42  cpm_wn=16.201  det=0.84  gene=LAMA1 (+21,980 bp)
- `chr3:146300700-146301199`  log2FC=4.34  cpm_wn=16.325  det=0.87  gene=PLSCR4 (-49,522 bp)

## Panel E — Top strength (top-5 by strength_wn_v2, distal, det>=0.40)
- `chr1:11355190-11355689`  strength=0.371  log2FC=1.71  det=0.93  gene=UBIAD1 (+81,993 bp)
- `chr1:54581544-54582043`  strength=0.346  log2FC=1.80  det=0.89  gene=ACOT11 (+33,317 bp)
- `chr15:88954775-88955274`  strength=0.334  log2FC=3.07  det=0.95  gene=MFGE8 (-41,397 bp)
- `chr1:59986547-59987046`  strength=0.325  log2FC=4.05  det=0.90  gene=CYP2J2 (-59,750 bp)
- `chr3:47542639-47543138`  strength=0.314  log2FC=3.36  det=0.93  gene=ELP6 (-28,928 bp)

## Thresholds used
- Evaluability: n_cells_per_donor >= 50
- Denom pool floor: n_eval_donors >= 25 (adult)
- Scoring recipe: `rescore_v13_adult_strict_2026-12-27.py` — Option B 8-canonical denom, CPM(0.1) log2FC, within-SN-bound for Dopaminergic only, deterministic crc32 tie-break
