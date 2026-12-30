# Figure 8 — Oligodendrocytes (panel stats)

Source script: `analysis_2026-12-26/scripts/build_figure_per_ct_nb_v13_2026-12-26.py --ct Oligodendrocyte --fig-num 8`
File: `Figure 8 Oligodendrocytes 2026-12-26.pdf` / `.png`
Source parquet: `nb_scored_adult_v13_2026-12-26.parquet` (adult strict, n_eval>=25 denom)

## Panel A — Replicability curves
- n_eval donors for `Oligodendrocyte` (median across peaks): 461.0
- n_eval donors for `Oligodendrocyte` (max): 461
- single_donor_leakage_risk: False

## Panel B — Peak pool size (distal, |TSS|>2kb)
- Total distal peaks scored for `Oligodendrocyte`: 1,446,287
- Reliable (det >= 0.40, log2FC >= 1.0): 13,127
- +Selective (det >= 0.70, log2FC >= 1.0): 3,829
- +Strong (det == 1.00, log2FC >= 1.0): 0

## Panel D — Top specificity (top-5 by log2FC_v2_cpm_bounded, distal, det>=0.40)
- `chr12:701826-702325`  log2FC=3.88  cpm_wn=25.963  det=0.85  gene=NINJ2 (-38,382 bp)
- `chr2:127118335-127118834`  log2FC=3.83  cpm_wn=26.836  det=0.87  gene=BIN1 (-11,182 bp)
- `chr14:95301008-95301507`  log2FC=3.82  cpm_wn=28.441  det=0.84  gene=CLMN (+18,401 bp)
- `chr12:109626248-109626747`  log2FC=3.76  cpm_wn=44.513  det=0.85  gene=MVK (+52,455 bp)
- `chr19:39078411-39078910`  log2FC=3.70  cpm_wn=20.462  det=0.87  gene=ACP7 (-5,458 bp)

## Panel E — Top strength (top-5 by strength_wn_v2, distal, det>=0.40)
- `chr17:81128710-81129209`  strength=0.362  log2FC=1.27  det=0.83  gene=MIR338 (-2,762 bp)
- `chr17:4533999-4534498`  strength=0.337  log2FC=2.78  det=0.85  gene=MYBBP1A (+20,888 bp)
- `chr1:205518833-205519332`  strength=0.336  log2FC=2.69  det=0.90  gene=CDK18 (+14,165 bp)
- `chr1:25563750-25564249`  strength=0.333  log2FC=1.83  det=0.93  gene=LDLRAP1 (+20,145 bp)
- `chr3:52047269-52047768`  strength=0.326  log2FC=2.00  det=0.90  gene=DUSP7 (+8,803 bp)

## Thresholds used
- Evaluability: n_cells_per_donor >= 50
- Denom pool floor: n_eval_donors >= 25 (adult)
- Scoring recipe: `rescore_v13_adult_strict_2026-12-27.py` — Option B 8-canonical denom, CPM(0.1) log2FC, within-SN-bound for Dopaminergic only, deterministic crc32 tie-break
