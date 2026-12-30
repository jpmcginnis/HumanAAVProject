#!/usr/bin/env python3
"""v1.3 combinatorial candidates builder (2026-12-29).

Mirrors build_candidates_v13_adult_2026-12-26.py in style and conventions.

Fixes vs the uncommitted Dec 26 combo builder recovered from session JSONL:
  1. combo_log2FC >= 1 (not > 0)
  2. Pan-Neuronal off-target pool excludes Dopaminergic (and all neuronal subs)
     so pan-neuronal peaks aren't penalized for being open in Dopa
  3. Detection threshold uniformly 0.40 across all 5 combos (not 0.30 for 3-class)
  4. Scoring on CPM scale (cpm_wn_v2) with pseudocount 0.1, matching the
     single-class scorer's log2FC_v2_cpm convention
  5. aav_score_v2 column (mean of zero-aware strength + spec percentile ranks,
     matching build_candidates_v13_adult.py lines 103-111 exactly)
  6. BrainParench dropped, Neurovascular/BBB added
"""
import polars as pl
import pandas as pd
import numpy as np
from pathlib import Path
import time, gzip

# ======== CONSTANTS — match build_candidates_v13_adult.py / rescore_v13_adult_strict ========
DESKTOP = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
V3 = DESKTOP / "scoring_v3_rescore_2026-12-26"
SCORED = V3 / "parquets" / "nb_scored_adult_v13_2026-12-26.parquet"
PEAK_META = V3 / "metadata" / "peak_metadata_v13_2026-12-26.parquet"
LOCUS = V3 / "metadata" / "peak_locus_gene_lookup.parquet"
BL_DIR = DESKTOP / "metadata" / "blacklist"
OUT_DIR = V3 / "candidates"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CPM_PSEUDOCOUNT = 0.1   # matches rescore_v13_adult_strict_2026-12-27.py line 32
DET_MIN         = 0.40  # uniform across all 5 combos (matches build_candidates_v13_adult.py line 117)
LOG2FC_MIN      = 1.0   # stricter than Dec 26 combo's 0.0 — user decision
STR_MIN_SWEEP   = [0.00, 0.02, 0.03, 0.05]   # sanity-check sweep (default lock: 0.00)
MAX_PER_LOCUS   = 10    # matches build_candidates_v13_adult.py MAX_PER_GENE
TOP_N           = 1000

POWERED = ["Astrocyte","Dopaminergic","Endothelial","Excitatory","Immune_other",
           "Inhibitory","Microglia","Mural","OPC","Oligodendrocyte"]   # 10-class Option B

# All neuronal subclasses to EXCLUDE from Pan-Neuronal off-target pool
NEURONAL_SUB = ["Dopaminergic","Immature_neuron","Serotonergic","Noradrenergic",
                "Cholinergic","Neuron_other"]

COMBOS = {
    "combo_PanNeuronal":    {"target":("Excitatory","Inhibitory")},
    "combo_Myelination":    {"target":("Oligodendrocyte","OPC")},
    "combo_PanMacroglia":   {"target":("Astrocyte","Oligodendrocyte","OPC")},
    "combo_PanMyeloid":     {"target":("Microglia","Immune_other")},
    "combo_Neurovasc":      {"target":("Endothelial","Mural")},
}

# ======== ASSERTION BLOCK ========
t0 = time.time()
def p(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)

p("=== ASSERTION BLOCK ===")
assert CPM_PSEUDOCOUNT == 0.1, "CPM_PSEUDOCOUNT must match single-class"
assert DET_MIN == 0.40
assert LOG2FC_MIN == 1.0
assert POWERED == sorted(["Astrocyte","Dopaminergic","Endothelial","Excitatory","Immune_other",
                           "Inhibitory","Microglia","Mural","OPC","Oligodendrocyte"]), "POWERED must be the 10-class Option B pool"
# Pan-Neuronal fix: off-target pool = POWERED minus {Exc, Inh, Dopa}
pn_offtarget = [c for c in POWERED if c not in COMBOS["combo_PanNeuronal"]["target"] and c not in NEURONAL_SUB]
assert "Dopaminergic" not in pn_offtarget, "Pan-Neuronal off-target must exclude Dopa"
for g in COMBOS:
    COMBOS[g]["nontarget"] = [c for c in POWERED if c not in COMBOS[g]["target"]
                                                  and c not in NEURONAL_SUB]
for g, cfg in COMBOS.items():
    p(f"  {g:<22s}  target={cfg['target']}  off={cfg['nontarget']}")
p("assertions passed")

# ======== LOAD DATA ========
p("\n=== LOADING ===")
pm = pl.read_parquet(PEAK_META).to_pandas()
p(f"  peak_metadata: {len(pm):,}")

def load_blacklist():
    rows = []
    with gzip.open(BL_DIR / "ENCFF356LFX_hg38_blacklist_v2.bed.gz", 'rt') as f:
        for line in f:
            parts = line.strip().split('\t')
            rows.append((parts[0], int(parts[1]), int(parts[2])))
    with open(BL_DIR / "supplemental_hg38_atac_blacklist_2026-12-24.bed") as f:
        for line in f:
            if not line.strip() or line.startswith('#'): continue
            parts = line.strip().split('\t')
            rows.append((parts[0], int(parts[1]), int(parts[2])))
    return pd.DataFrame(rows, columns=['chrom','bl_start','bl_end'])

def blacklist_mask(peaks, bl):
    peaks = peaks.copy()
    peaks['mid'] = (peaks['start'] + peaks['end']) // 2
    keep = np.ones(len(peaks), dtype=bool)
    for chrom, group in bl.groupby('chrom'):
        rows = peaks['chrom'] == chrom
        if not rows.any(): continue
        mids = peaks.loc[rows, 'mid'].values
        hit = np.zeros(len(mids), dtype=bool)
        for _, r in group.iterrows():
            hit |= (mids >= r['bl_start']) & (mids < r['bl_end'])
        keep[rows] = ~hit
    return keep

bl = load_blacklist()
p(f"  blacklist: {len(bl):,} regions")

# Load scored_adult, restrict to POWERED + Mural
needed = set(POWERED)
a = pl.read_parquet(SCORED).to_pandas()
p(f"  scored rows: {len(a):,}")

a_d = a[a['peak_type']=='distal'].copy()
p(f"  distal rows: {len(a_d):,}")

# Pivot per needed class (keep only POWERED for pivot)
d = a_d[a_d['major_class'].isin(POWERED)].copy()
strg = d.pivot_table(index='peak_idx', columns='major_class', values='strength_wn_v2', aggfunc='first').fillna(0.0)
cpm  = d.pivot_table(index='peak_idx', columns='major_class', values='cpm_wn_v2', aggfunc='first').fillna(0.0)
det  = d.pivot_table(index='peak_idx', columns='major_class', values='patient_detection_rate', aggfunc='first').fillna(0.0)

# Confirm all POWERED classes present as columns
for c in POWERED:
    assert c in strg.columns, f"missing POWERED class in pivot: {c}"
p(f"  pivot: {len(strg):,} unique distal peaks × {len(POWERED)} classes")

# n_eval per class (constant per class; take first row)
n_eval = {c: int(a[a['major_class']==c]['n_eval_donors'].iloc[0]) for c in POWERED}
p(f"  n_eval per class: {n_eval}")
assert n_eval['Immune_other'] == 26, f"Immune_other n_eval expected 26, got {n_eval['Immune_other']}"

# Peak meta (chrom/start/end/nearest_gene etc.)
peak_meta = pm.drop_duplicates('peak_idx').set_index('peak_idx')
# And locus_gene
locus = pl.read_parquet(LOCUS).to_pandas().drop_duplicates('peak_idx').set_index('peak_idx')

# ======== COMBO COMPUTATION ========

def zero_aware_pct_rank(s):
    """Match build_candidates_v13_adult.py pct_rank: only rank rows > 0; zeros stay 0."""
    r = np.zeros(len(s), dtype=np.float64)
    pos = s > 0
    if pos.any():
        sub = s[pos]
        r[pos] = pd.Series(sub).rank(method='average', pct=True).values
    return pd.Series(r, index=s.index)

all_combos_out = []
summary = {}

for combo_name, cfg in COMBOS.items():
    p(f"\n=== {combo_name} ===")
    T = list(cfg['target'])
    N = cfg['nontarget']

    combo_strength   = strg[T].min(axis=1)                                # for display + strength_pct
    combo_cpm_tgt    = cpm[T].min(axis=1)
    combo_cpm_other  = cpm[N].max(axis=1)
    combo_log2FC     = np.log2((combo_cpm_tgt + CPM_PSEUDOCOUNT) /
                                (combo_cpm_other + CPM_PSEUDOCOUNT))
    combo_det        = det[T].min(axis=1)

    base = pd.DataFrame({
        'peak_idx': combo_strength.index,
        'combo_strength': combo_strength.values,
        'combo_max_other': cpm[N].max(axis=1).values,   # kept on CPM scale for HTML display
        'combo_cpm_target': combo_cpm_tgt.values,
        'combo_cpm_max_other': combo_cpm_other.values,
        'combo_log2FC': combo_log2FC.values,
        'patient_detection_rate': combo_det.values,
    })

    # Join peak meta + locus
    base = base.join(peak_meta[['peak_id','chrom','start','end','nearest_gene','dist_to_tss_signed','width','peak_type']], on='peak_idx')
    base = base.join(locus[['locus_gene']], on='peak_idx', rsuffix='_locus')

    # PARITY FIX: compute pct_rank on ENTIRE pivot (pre-gate), matching
    # build_candidates_v13_adult.py lines 103-111 exactly. The single-class scorer
    # computes aav_score_v2 BEFORE applying the distal+log2FC+det gate, so scores
    # are on the within-class universe. For combos the analogous universe is all
    # distal peaks in the pivot (where the combo is defined).
    base['strength_pct'] = zero_aware_pct_rank(base['combo_strength'])
    log2fc_clipped = base['combo_log2FC'].where(base['combo_log2FC'] > 0, 0.0)
    base['spec_pct'] = zero_aware_pct_rank(log2fc_clipped)
    base['aav_score_v2'] = (base['strength_pct'] + base['spec_pct']) / 2

    # Apply gate: distal (implicit — we pivoted on distal only) + det>=0.40 + log2FC>=1 + STR_MIN sweep
    gate_base = (base['patient_detection_rate'] >= DET_MIN) & (base['combo_log2FC'] >= LOG2FC_MIN)

    # STR_MIN sweep (sanity report)
    sweep_counts = {}
    for sm in STR_MIN_SWEEP:
        gate_sm = gate_base & (base['combo_strength'] >= sm)
        cand = base[gate_sm].copy()
        if len(cand):
            cand = cand[blacklist_mask(cand, bl)]
        sweep_counts[sm] = len(cand)
    p(f"  STR_MIN sweep: " + "  ".join(f"[{sm:.02f}]={sweep_counts[sm]:,}" for sm in STR_MIN_SWEEP))
    summary[combo_name] = {'n_eval_bottleneck': min(n_eval[c] for c in T), 'sweep': sweep_counts}

    # Default lock: STR_MIN = 0 (aav_score_v2 already computed)
    g = base[gate_base].copy()
    g = g[blacklist_mask(g, bl)]
    p(f"  after gate + blacklist (STR_MIN=0.00): {len(g):,}")
    g['major_class'] = combo_name
    g['is_combo'] = True
    g['log2FC_v2'] = g['combo_log2FC']  # column name used by HTML viewer
    g['strength_wn_v2'] = g['combo_strength']

    # Sort by aav_score_v2 desc
    g = g.sort_values(['aav_score_v2'], ascending=False)

    # Locus-gene dedup (≤10 per locus_gene)
    g['_rank_in_locus'] = g.groupby('locus_gene').cumcount()
    with_locus = g[g['locus_gene'].notna() & (g['locus_gene']!='')]
    no_locus   = g[g['locus_gene'].isna() | (g['locus_gene']=='')]
    with_locus = with_locus[with_locus['_rank_in_locus'] < MAX_PER_LOCUS]
    g = pd.concat([with_locus, no_locus], ignore_index=True)
    g = g.sort_values(['aav_score_v2'], ascending=False).reset_index(drop=True)
    g['rank'] = range(1, len(g)+1)
    g = g.head(TOP_N).copy()
    p(f"  post-dedup + top-{TOP_N}: {len(g):,}")

    # Top-5 by aav_score_v2
    p(f"  aav_score_v2 top-5:")
    for _, r in g.head(5).iterrows():
        p(f"    #{int(r['rank'])}  {r['nearest_gene']:<14s}  {r['chrom']}:{r['start']/1e6:.2f}Mb  "
          f"log2FC {r['combo_log2FC']:+.2f}  str {r['combo_strength']:.3f}  "
          f"det {r['patient_detection_rate']*100:.0f}%  aav_v2 {r['aav_score_v2']:.3f}  "
          f"max_other(cpm) {r['combo_cpm_max_other']:.3f}")

    all_combos_out.append(g)

# ======== WRITE OUTPUT ========
p("\n=== WRITING ===")
combined = pd.concat(all_combos_out, ignore_index=True)
out_path = OUT_DIR / "nb_candidates_adult_combos.2026-12-29.parquet"
pl.DataFrame(combined).write_parquet(out_path, compression="zstd")
p(f"  wrote {out_path.name} ({len(combined):,} rows, {out_path.stat().st_size/1e6:.1f} MB)")

# Final summary
p("\n=== FINAL COUNTS ===")
p(f"  Immune_other n_eval = {n_eval['Immune_other']}  (needed >= 25 for powered)")
p(f"  Mural n_eval        = {n_eval['Mural']}  (below 25 → Neurovasc preliminary caveat)")
p("")
p(f"  {'combo':<22s}  {'bottleneck':<12s}  {'STR>=0':<8}  {'STR>=0.02':<10}  {'STR>=0.03':<10}  {'STR>=0.05':<10}")
for g, s in summary.items():
    p(f"  {g:<22s}  n_eval={s['n_eval_bottleneck']:<5d}       {s['sweep'][0.00]:<8,}  {s['sweep'][0.02]:<10,}  {s['sweep'][0.03]:<10,}  {s['sweep'][0.05]:<10,}")

p(f"\nDONE in {time.time()-t0:.1f}s")
