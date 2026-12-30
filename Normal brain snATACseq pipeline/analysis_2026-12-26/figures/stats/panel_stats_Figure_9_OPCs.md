# Figure 9 — OPCs (panel stats)

Source script: `analysis_2026-12-26/scripts/build_figure_per_ct_nb_v13_2026-12-26.py --ct OPC --fig-num 9`
File: `Figure 9 OPCs 2026-12-26.pdf` / `.png`
Source parquet: `nb_scored_adult_v13_2026-12-26.parquet` (adult strict, n_eval>=25 denom)

## Panel A — Replicability curves
- n_eval donors for `OPC` (median across peaks): 407.0
- n_eval donors for `OPC` (max): 407
- single_donor_leakage_risk: False

## Panel B — Peak pool size (distal, |TSS|>2kb)
- Total distal peaks scored for `OPC`: 1,423,192
- Reliable (det >= 0.40, log2FC >= 1.0): 6,476
- +Selective (det >= 0.70, log2FC >= 1.0): 2,146
- +Strong (det == 1.00, log2FC >= 1.0): 0

## Panel D — Top specificity (top-5 by log2FC_v2_cpm_bounded, distal, det>=0.40)
- `chr21:40911323-40911822`  log2FC=4.76  cpm_wn=18.088  det=0.72  gene=DSCAM (-64,166 bp)
- `chr9:89224427-89224926`  log2FC=4.58  cpm_wn=19.861  det=0.73  gene=SHC3 (-45,610 bp)
- `chr10:52881378-52881877`  log2FC=4.26  cpm_wn=12.390  det=0.75  gene=MBL2 (-108,595 bp)
- `chr12:80039743-80040242`  log2FC=4.23  cpm_wn=20.099  det=0.78  gene=OTOGL (-59,295 bp)
- `chr6:110720075-110720574`  log2FC=4.22  cpm_wn=10.852  det=0.70  gene=AMD1 (-94,047 bp)

## Panel E — Top strength (top-5 by strength_wn_v2, distal, det>=0.40)
- `chr16:70725658-70726157`  strength=0.347  log2FC=1.15  det=0.85  gene=VAC14-AS1 (-28,938 bp)
- `chr1:55274968-55275467`  strength=0.342  log2FC=1.77  det=0.91  gene=MIR4422 (+49,328 bp)
- `chr7:23230424-23230923`  strength=0.332  log2FC=1.86  det=0.87  gene=GPNMB (-15,852 bp)
- `chr2:130869459-130869958`  strength=0.301  log2FC=1.02  det=0.89  gene=ARHGEF4 (+32,546 bp)
- `chr6:148967607-148968106`  strength=0.293  log2FC=2.03  det=0.84  gene=UST-AS1 (-2,924 bp)

## Thresholds used
- Evaluability: n_cells_per_donor >= 50
- Denom pool floor: n_eval_donors >= 25 (adult)
- Scoring recipe: `rescore_v13_adult_strict_2026-12-27.py` — Option B 8-canonical denom, CPM(0.1) log2FC, within-SN-bound for Dopaminergic only, deterministic crc32 tie-break
