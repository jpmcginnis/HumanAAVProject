# Figure 5 — Excitatory neurons (panel stats)

Source script: `analysis_2026-12-26/scripts/build_figure_per_ct_nb_v13_2026-12-26.py --ct Excitatory --fig-num 5`
File: `Figure 5 Excitatory neurons 2026-12-26.pdf` / `.png`
Source parquet: `nb_scored_adult_v13_2026-12-26.parquet` (adult strict, n_eval>=25 denom)

## Panel A — Replicability curves
- n_eval donors for `Excitatory` (median across peaks): 294.0
- n_eval donors for `Excitatory` (max): 294
- single_donor_leakage_risk: False

## Panel B — Peak pool size (distal, |TSS|>2kb)
- Total distal peaks scored for `Excitatory`: 1,453,101
- Reliable (det >= 0.40, log2FC >= 1.0): 42,251
- +Selective (det >= 0.70, log2FC >= 1.0): 19,517
- +Strong (det == 1.00, log2FC >= 1.0): 0

## Panel D — Top specificity (top-5 by log2FC_v2_cpm_bounded, distal, det>=0.40)
- `chr10:107973396-107973896`  log2FC=3.35  cpm_wn=2.546  det=0.46  gene=LINC01435 (+95,397 bp)
- `chr2:36800862-36801361`  log2FC=3.32  cpm_wn=3.443  det=0.66  gene=VIT (+104,173 bp)
- `chr17:64815079-64815579`  log2FC=3.25  cpm_wn=2.543  det=0.72  gene=MIR4315-1 (+6,523 bp)
- `chr18:68210886-68211386`  log2FC=3.24  cpm_wn=1.685  det=0.44  gene=LINC01903 (-396,065 bp)
- `chrX:39500794-39501294`  log2FC=3.22  cpm_wn=1.790  det=0.69  gene=LINC01282 (-109,021 bp)

## Panel E — Top strength (top-5 by strength_wn_v2, distal, det>=0.40)
- `chr1:167126580-167127079`  strength=0.232  log2FC=2.62  det=0.85  gene=STYXL2 (+32,506 bp)
- `chr1:114352783-114353282`  strength=0.230  log2FC=1.35  det=0.99  gene=TRIM33 (+157,921 bp)
- `chr5:95281100-95281599`  strength=0.207  log2FC=1.03  det=0.95  gene=MCTP1 (+2,976 bp)
- `chr9:103037705-103038204`  strength=0.198  log2FC=1.51  det=0.96  gene=CYLC2 (+42,373 bp)
- `chr1:110200455-110200954`  strength=0.198  log2FC=1.59  det=0.83  gene=LINC02586 (+9,033 bp)

## Thresholds used
- Evaluability: n_cells_per_donor >= 50
- Denom pool floor: n_eval_donors >= 25 (adult)
- Scoring recipe: `rescore_v13_adult_strict_2026-12-27.py` — Option B 8-canonical denom, CPM(0.1) log2FC, within-SN-bound for Dopaminergic only, deterministic crc32 tie-break
