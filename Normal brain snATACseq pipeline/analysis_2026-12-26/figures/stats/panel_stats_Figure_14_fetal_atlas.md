# Figure 14 — Fetal atlas (panel stats)

Source script: `build_figure14_fetal_v13_2026-12-26.py` (Option B rebuild 2026-12-27)
Source parquet: `nb_scored_fetal_v13_2026-12-26.parquet`
log2FC column: `log2FC_v2_cpm` (adolescent/fetal use CPM log2FC unbounded; the within-Aerts-SN bound is defined for adult Dopaminergic only)
Classes (8): Astrocyte, Excitatory, Immature_neuron, Inhibitory, Mural, OPC, Progenitor, Unclassified

## Astrocyte
- n_eval median/max: 3.0/3  single_donor_leakage=True
- distal peaks scored: 38,469
- reliable / +sel / +strong: 1,360 / 387 / 387

## Excitatory
- n_eval median/max: 14.0/14  single_donor_leakage=False
- distal peaks scored: 163,439
- reliable / +sel / +strong: 3,212 / 1,444 / 301

## Immature_neuron
- n_eval median/max: 2.0/2  single_donor_leakage=True
- distal peaks scored: 35,812
- reliable / +sel / +strong: 7,360 / 601 / 601

## Inhibitory
- n_eval median/max: 11.0/11  single_donor_leakage=False
- distal peaks scored: 143,474
- reliable / +sel / +strong: 708 / 123 / 4

## Mural
- n_eval median/max: 2.0/2  single_donor_leakage=True
- distal peaks scored: 29,867
- reliable / +sel / +strong: 5,885 / 479 / 479

## OPC
- n_eval median/max: 2.0/2  single_donor_leakage=True
- distal peaks scored: 31,734
- reliable / +sel / +strong: 8,976 / 615 / 615

## Progenitor
- n_eval median/max: 14.0/14  single_donor_leakage=False
- distal peaks scored: 161,470
- reliable / +sel / +strong: 648 / 140 / 10

## Unclassified
- n_eval median/max: 10.0/10  single_donor_leakage=False
- distal peaks scored: 226,019
- reliable / +sel / +strong: 4,100 / 296 / 2

