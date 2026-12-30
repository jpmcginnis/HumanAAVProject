# Figure 10 — Microglia (panel stats)

Source script: `analysis_2026-12-26/scripts/build_figure_per_ct_nb_v13_2026-12-26.py --ct Microglia --fig-num 10`
File: `Figure 10 Microglia 2026-12-26.pdf` / `.png`
Source parquet: `nb_scored_adult_v13_2026-12-26.parquet` (adult strict, n_eval>=25 denom)

## Panel A — Replicability curves
- n_eval donors for `Microglia` (median across peaks): 391.0
- n_eval donors for `Microglia` (max): 391
- single_donor_leakage_risk: False

## Panel B — Peak pool size (distal, |TSS|>2kb)
- Total distal peaks scored for `Microglia`: 1,422,832
- Reliable (det >= 0.40, log2FC >= 1.0): 30,063
- +Selective (det >= 0.70, log2FC >= 1.0): 7,896
- +Strong (det == 1.00, log2FC >= 1.0): 0

## Panel D — Top specificity (top-5 by log2FC_v2_cpm_bounded, distal, det>=0.40)
- `chrX:66013580-66014079`  log2FC=4.88  cpm_wn=8.202  det=0.70  gene=MIR223 (-4,791 bp)
- `chr1:17141850-17142349`  log2FC=4.65  cpm_wn=6.939  det=0.52  gene=PADI2 (-22,400 bp)
- `chrX:66015223-66015722`  log2FC=4.48  cpm_wn=12.735  det=0.79  gene=MIR223 (-3,148 bp)
- `chr1:161739742-161740241`  log2FC=4.46  cpm_wn=9.024  det=0.76  gene=DUSP12 (-9,545 bp)
- `chr1:12141040-12141539`  log2FC=4.44  cpm_wn=15.950  det=0.79  gene=MIR7846 (-25,404 bp)

## Panel E — Top strength (top-5 by strength_wn_v2, distal, det>=0.40)
- `chr19:48493213-48493712`  strength=0.421  log2FC=1.18  det=0.86  gene=LMTK3 (+19,477 bp)
- `chr9:132241040-132241539`  strength=0.402  log2FC=1.02  det=0.93  gene=NTNG2 (+78,983 bp)
- `chr5:115169734-115170233`  strength=0.377  log2FC=1.08  det=0.96  gene=TRIM36 (+10,313 bp)
- `chr1:26542215-26542715`  strength=0.353  log2FC=2.88  det=0.89  gene=MIR1976 (-11,827 bp)
- `chr1:152048046-152048545`  strength=0.319  log2FC=1.27  det=0.94  gene=S100A11 (-11,043 bp)

## Thresholds used
- Evaluability: n_cells_per_donor >= 50
- Denom pool floor: n_eval_donors >= 25 (adult)
- Scoring recipe: `rescore_v13_adult_strict_2026-12-27.py` — Option B 8-canonical denom, CPM(0.1) log2FC, within-SN-bound for Dopaminergic only, deterministic crc32 tie-break
