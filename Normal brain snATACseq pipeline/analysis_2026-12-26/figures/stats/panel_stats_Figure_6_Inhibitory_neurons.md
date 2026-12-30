# Figure 6 — Inhibitory neurons (panel stats)

Source script: `analysis_2026-12-26/scripts/build_figure_per_ct_nb_v13_2026-12-26.py --ct Inhibitory --fig-num 6`
File: `Figure 6 Inhibitory neurons 2026-12-26.pdf` / `.png`
Source parquet: `nb_scored_adult_v13_2026-12-26.parquet` (adult strict, n_eval>=25 denom)

## Panel A — Replicability curves
- n_eval donors for `Inhibitory` (median across peaks): 430.0
- n_eval donors for `Inhibitory` (max): 430
- single_donor_leakage_risk: False

## Panel B — Peak pool size (distal, |TSS|>2kb)
- Total distal peaks scored for `Inhibitory`: 1,452,012
- Reliable (det >= 0.40, log2FC >= 1.0): 5,968
- +Selective (det >= 0.70, log2FC >= 1.0): 1,623
- +Strong (det == 1.00, log2FC >= 1.0): 0

## Panel D — Top specificity (top-5 by log2FC_v2_cpm_bounded, distal, det>=0.40)
- `chr15:51927890-51928389`  log2FC=4.24  cpm_wn=6.644  det=0.49  gene=LOC100422556 (-3,771 bp)
- `chr4:170872720-170873219`  log2FC=4.24  cpm_wn=5.348  det=0.56  gene=LINC02382 (-128,986 bp)
- `chr5:175207158-175207657`  log2FC=4.21  cpm_wn=6.427  det=0.41  gene=LINC01951 (-211,428 bp)
- `chr9:100679773-100680272`  log2FC=4.17  cpm_wn=4.426  det=0.41  gene=CAVIN4 (+101,695 bp)
- `chr7:129558045-129558544`  log2FC=4.15  cpm_wn=5.357  det=0.42  gene=NRF1 (-53,176 bp)

## Panel E — Top strength (top-5 by strength_wn_v2, distal, det>=0.40)
- `chr12:64824367-64824866`  strength=0.176  log2FC=1.01  det=0.87  gene=LINC02389 (-58,908 bp)
- `chr12:48890558-48891057`  strength=0.166  log2FC=1.02  det=0.88  gene=CCDC65 (-13,076 bp)
- `chr13:73058606-73059105`  strength=0.158  log2FC=1.02  det=0.49  gene=KLF5 (+3,631 bp)
- `chr11:118953326-118953825`  strength=0.151  log2FC=1.01  det=0.60  gene=UPK2 (-2,473 bp)
- `chr8:1061987-1062487`  strength=0.147  log2FC=1.19  det=0.93  gene=LOC105377777 (-178,762 bp)

## Thresholds used
- Evaluability: n_cells_per_donor >= 50
- Denom pool floor: n_eval_donors >= 25 (adult)
- Scoring recipe: `rescore_v13_adult_strict_2026-12-27.py` — Option B 8-canonical denom, CPM(0.1) log2FC, within-SN-bound for Dopaminergic only, deterministic crc32 tie-break
