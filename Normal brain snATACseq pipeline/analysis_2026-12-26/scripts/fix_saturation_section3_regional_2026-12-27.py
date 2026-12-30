"""Post-hoc fix for saturation Section 3 (per-region) + Section 4 regional targets.

Problems addressed:
  1. Full suite's region mapper looked for substring "cortex" / "subcortical" /
     "hippocampus" in donor_metadata.tsv `region` column. The Aerts regions are
     literally 'snATAC region=SN' and 'snATAC region=CC', which match neither
     "subcortical" nor "cortex" — so Aerts donors got dropped from every region,
     leaving cortex curves anemic and subcortical empty.
  2. Many non-Aerts cohorts use specific anatomical labels (PFC, DLPFC, BA46,
     caudate_nucleus, central_amygdala, motor_cortex, midbrain, etc.) that
     weren't in the mapper either.

Fix: explicit region-label mapping (below), covering every label present in
donor_metadata.tsv for strict-adult cohorts. Aerts-CC → cortex, Aerts-SN →
subcortical, etc.

Also:
  - Section 4 regional sequencing targets: C95 / median_regional_proportion
    per cell type per region (cortex, subcortical).
  - Update n_eval_reconciliation_note to reflect strict-adult state.
  - Filter Inhibitory balanced top-5 to det>=60% for prose.
"""
import polars as pl
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import json, re, time, csv as _csv

ROOT = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
V3 = ROOT / "scoring_v3_rescore_2026-12-26"
PB = V3 / "parquets/nb_donor_pseudobulk_v13_2026-12-26.parquet"
SC = V3 / "parquets/nb_scored_adult_v13_2026-12-26.parquet"
PM = V3 / "metadata/peak_metadata_v13_2026-12-26.parquet"
MASTER = ROOT / "metadata/nb_atlas_master_donors.tsv"
METADATA = ROOT / "metadata/donor_metadata.tsv"
OUT = V3 / "saturation_v13_2026-12-27"

WELL_POWERED = ["Astrocyte", "Oligodendrocyte", "OPC", "Microglia",
                "Excitatory", "Inhibitory", "Endothelial"]
N_PERMS = 50
N_GRID = [5, 10, 15, 20, 30, 50, 75, 100, 150, 200, 250, 300, 350, 400]
RNG = np.random.default_rng(42)

# Explicit region mapping covering every label in strict-adult donor_metadata
REGION_MAP = {
    # Cortex
    'cortex': 'cortex', 'PFC': 'cortex', 'DLPFC': 'cortex', 'dlpfc': 'cortex',
    'BA46': 'cortex', 'BA9': 'cortex', 'motor_cortex': 'cortex',
    'orbitofrontal_cortex_BA11': 'cortex', 'prefrontal_cortex': 'cortex',
    'middle_frontal_gyrus': 'cortex', 'parietal_lobe': 'cortex',
    'superior_middle_temporal_gyrus': 'cortex', 'cortex_pediatric_epilepsy_surgical': 'cortex',
    'snATAC region=CC': 'cortex',  # Aerts-CC = cingulate cortex
    # Subcortical
    'caudate': 'subcortical', 'caudate_nucleus': 'subcortical',
    'central_amygdala': 'subcortical', 'midbrain': 'subcortical',
    'substantia_nigra': 'subcortical',
    'snATAC region=SN': 'subcortical',  # Aerts-SN = substantia nigra
    # Hippocampus
    'hippocampus': 'hippocampus',
    # Everything else (cerebellum, pituitary, spinal cord, GBM, organoid, 'brain')
    # left unmapped — excluded from per-region analysis
}

t0 = time.time()
def log(m): print(f"[{time.time()-t0:5.1f}s] {m}", flush=True)


# --- Strict adult donor pool with region ---
log("Loading strict-adult donor pool + region mapping...")
m = pd.read_csv(MASTER, sep='\t', dtype=str)
m_adult = m[(m['track']=='main') & (m['included']=='YES') & (m['stage']=='adult')].drop_duplicates(['cohort_slug','donor_id'])
adult_pairs = set(zip(m_adult['cohort_slug'], m_adult['donor_id']))

dmeta = pd.read_csv(METADATA, sep='\t', dtype=str)
donor_region_raw = {}
for _, r in dmeta.iterrows():
    donor_region_raw[(r['cohort_slug'], r['donor_id'])] = (r.get('region') or '').strip()

pb_donors_raw = (pl.scan_parquet(PB).group_by(['donor_id','study_id','major_class'])
                 .agg(pl.col('n_cells_total').max().alias('n_cells'))
                 .collect(engine='streaming').to_pandas())
def canon_donor(r):
    if r['study_id'].startswith('zen-19-aerts-pd-'):
        return re.sub(r'_(SN|CC)$','', r['donor_id'])
    return r['donor_id']
pb_donors_raw['donor_key'] = pb_donors_raw.apply(canon_donor, axis=1)
pb_donors_raw['is_adult'] = pb_donors_raw.apply(
    lambda r: (r['study_id'], r['donor_key']) in adult_pairs, axis=1)
pb_donors_raw['region_raw'] = pb_donors_raw.apply(
    lambda r: donor_region_raw.get((r['study_id'], r['donor_key']), ''), axis=1)
pb_donors_raw['region'] = pb_donors_raw['region_raw'].map(REGION_MAP).fillna('')

# Check mapping coverage
unmapped = pb_donors_raw[pb_donors_raw['is_adult'] & (pb_donors_raw['region']=='') & (pb_donors_raw['n_cells']>=50)]
log(f"Strict-adult donor×class rows with unmapped region (should be ~0 for cortex/subcortical/hc cohorts): {len(unmapped)}")
if len(unmapped):
    unmapped_regions = unmapped['region_raw'].value_counts()
    log(f"Unmapped region values:\n{unmapped_regions}")

# Build strict-adult donor pool per class, with region
adult_donor_pool = {}
for cls in WELL_POWERED:
    sub = pb_donors_raw[(pb_donors_raw['major_class']==cls) & (pb_donors_raw['n_cells']>=50) & pb_donors_raw['is_adult']]
    adult_donor_pool[cls] = sub[['donor_id','study_id','region','n_cells']].reset_index(drop=True)
    by_region = sub['region'].value_counts()
    log(f"  {cls}: n_eval={len(sub)}, by region: {by_region.to_dict()}")


# --- Peak metadata + distal set ---
log("\nLoading distal peak set...")
pm = pl.read_parquet(PM, columns=['peak_idx','peak_type']).to_pandas()
distal_set = set(pm[pm['peak_type']=='distal']['peak_idx'].tolist())
log(f"  distal peaks: {len(distal_set):,}")


# --- Load existing summary.json for merge ---
summary_path = OUT / 'nb_saturation_v13_full_summary.json'
summary = json.loads(summary_path.read_text())
log(f"\nLoaded existing summary.json (keys: {list(summary.keys())})")


# --- Rerun Section 3 ---
log("\nRerunning Section 3 per-region saturation...")
section3_rows = []

for cls in WELL_POWERED:
    t_cls = time.time()
    pool = adult_donor_pool[cls]
    n_eval = len(pool)
    if n_eval == 0: continue
    donor_ids = pool['donor_id'].tolist()
    donor_regions = pool['region'].tolist()

    log(f"\n{cls} (n_eval={n_eval}): building matrix...")
    pb_cls = (pl.scan_parquet(PB)
              .filter(pl.col('major_class') == cls)
              .filter(pl.col('donor_id').is_in(donor_ids))
              .filter(pl.col('n_cells_access') > 0)
              .filter(pl.col('peak_idx').is_in(list(distal_set)))
              .select(['donor_id','peak_idx'])
              .collect(engine='streaming').to_pandas())

    class_peaks_arr = np.unique(pb_cls['peak_idx'].values)
    peak_pos = np.searchsorted(class_peaks_arr, pb_cls['peak_idx'].values)
    donor_cat = pd.Categorical(pb_cls['donor_id'], categories=donor_ids, ordered=False)
    donor_pos = donor_cat.codes
    valid = donor_pos >= 0
    n_peaks = len(class_peaks_arr)
    M = np.zeros((n_eval, n_peaks), dtype=bool)
    M[donor_pos[valid], peak_pos[valid]] = True
    log(f"  matrix: {M.shape} ({M.nbytes/1e6:.0f} MB)")

    for region_label in ['cortex', 'subcortical', 'hippocampus']:
        region_idx = [i for i, r in enumerate(donor_regions) if r == region_label]
        if len(region_idx) < 5:
            log(f"  {region_label}: only {len(region_idx)} donors — skipping")
            continue
        M_region = M[region_idx]
        reg_counts_full = M_region.sum(axis=0)
        reg_full_discovered = int((reg_counts_full >= 1).sum())
        reg_det40 = reg_counts_full >= 0.40 * len(region_idx)
        reg_det60 = reg_counts_full >= 0.60 * len(region_idx)
        n_region = len(region_idx)
        Ns_reg = [n for n in N_GRID if n <= n_region] + ([n_region] if n_region not in N_GRID else [])
        log(f"  {region_label}: {n_region} donors, running B={N_PERMS} × {len(Ns_reg)} N values...")
        for N in Ns_reg:
            if N > n_region: continue
            for b in range(N_PERMS):
                sel = RNG.choice(n_region, size=N, replace=False)
                M_sub = M_region[sel]
                counts = M_sub.sum(axis=0)
                discovered = counts >= 1
                sub40 = counts >= 0.40 * N
                sub60 = counts >= 0.60 * N
                def jpr(sub_mask, ref_mask):
                    inter = int((sub_mask & ref_mask).sum())
                    union = int((sub_mask | ref_mask).sum())
                    return (inter/union if union else 0.0,
                            inter/max(1, int(sub_mask.sum())),
                            inter/max(1, int(ref_mask.sum())))
                d_pct = 100.0 * int(discovered.sum()) / max(1, reg_full_discovered)
                j40, p40, r40 = jpr(sub40, reg_det40)
                j60, p60, r60 = jpr(sub60, reg_det60)
                section3_rows.append({'class': cls, 'region': region_label, 'N': N, 'perm': b,
                                       'n_max_region': n_region, 'discovery_pct': d_pct,
                                       'jaccard40': j40, 'precision40': p40, 'recall40': r40,
                                       'jaccard60': j60, 'precision60': p60, 'recall60': r60})
    del M, pb_cls
    log(f"  {cls} done in {time.time()-t_cls:.1f}s")

s3 = pd.DataFrame(section3_rows)
s3.to_csv(OUT / 'nb_saturation_v13_region_curves.csv', index=False)
log(f"\nWrote region_curves.csv ({len(s3):,} rows)")


# --- Rebuild Section 3 summary ---
def find_N(df, metric, threshold, groupkey='class'):
    out = {}
    for g in df[groupkey].unique():
        sub = df[df[groupkey] == g]
        agg = sub.groupby('N')[metric].mean().sort_index()
        above = agg[agg >= threshold]
        out[g] = int(above.index[0]) if len(above) else int(agg.index[-1])
    return out

section3_summary = {}
for region in ['cortex', 'subcortical', 'hippocampus']:
    reg = s3[s3['region']==region]
    if len(reg)==0: continue
    section3_summary[region] = {
        'n_eval_by_class': {c: int(reg[reg['class']==c]['n_max_region'].iloc[0])
                             for c in reg['class'].unique()},
        'N80_discovery': find_N(reg, 'discovery_pct', 80.0),
        'N95_discovery': find_N(reg, 'discovery_pct', 95.0),
        'N_jaccard40_80': find_N(reg, 'jaccard40', 0.80),
        'N_jaccard40_90': find_N(reg, 'jaccard40', 0.90),
    }
summary['section3_per_region'] = section3_summary


# --- Section 4: regional total-nuclei sequencing targets ---
log("\nComputing regional total-nuclei sequencing targets...")
# median cell-type proportion in cortex and subcortical (strict-adult donors)
# For each donor: proportion = n_cells_class / total_cells_across_all_classes_for_that_donor
total_per_donor = pb_donors_raw[pb_donors_raw['is_adult'] & (pb_donors_raw['n_cells']>=50)].groupby(['donor_id','region'])['n_cells'].sum().rename('total').reset_index()
region_props = {}
for region in ['cortex', 'subcortical']:
    region_props[region] = {}
    region_donors = total_per_donor[total_per_donor['region']==region]['donor_id'].tolist()
    for cls in WELL_POWERED:
        class_cells = pb_donors_raw[(pb_donors_raw['major_class']==cls) &
                                      (pb_donors_raw['donor_id'].isin(region_donors)) &
                                      (pb_donors_raw['n_cells']>=50)]
        if len(class_cells) == 0:
            region_props[region][cls] = {'median_proportion': 0, 'n_donors': 0, 'total_nuclei_target_c95': None}
            continue
        # proportion = class_cells / total for same donor in region
        merged = class_cells.merge(total_per_donor[total_per_donor['region']==region], on='donor_id', how='inner')
        merged['prop'] = merged['n_cells'] / merged['total']
        med_prop = float(merged['prop'].median())
        c95 = summary.get('section4_nuclei_targets', {}).get(cls, {}).get('median_c95')
        region_props[region][cls] = {
            'median_proportion': round(med_prop, 4),
            'n_donors': len(merged),
            'total_nuclei_target_c95': int(round(c95 / med_prop)) if c95 and med_prop > 0 else None,
            'c95_class': c95,
        }

# Merge into summary
for cls in WELL_POWERED:
    if cls not in summary.get('section4_nuclei_targets', {}):
        continue
    summary['section4_nuclei_targets'][cls]['regional_targets'] = {
        'cortex': region_props['cortex'].get(cls, {}),
        'subcortical': region_props['subcortical'].get(cls, {}),
    }


# --- n_eval_reconciliation_note update ---
summary['n_eval_reconciliation_note'] = (
    "As of the 2026-12-27 strict-adult patch (rescore_v13_adult_strict_2026-12-27.py + "
    "fix_within_sn_bound_strict_2026-12-27.py), the adult scored parquet now applies "
    "strict `stage == 'adult'` filtering before inventory + aggregation + log2FC + "
    "within-Aerts-SN DA bound. scored_n_eval == strict_adult_ge50 across all 20 classes. "
    "The earlier leaked rescore (nb_scored_adult_v13 released 2026-12-26 pre-patch) counted "
    "24 non-adult donors (5 Veiga adolescents, 14 GSE305146 fetal, 2 Adams adolescents, "
    "2 Hwang adolescents, 1 GSE336954 adolescent, plus 2 4dn-hippocampus adolescents in "
    "Unclassified only); see CHANGELOG §12 for the full table. All saturation runs below "
    "use the strict stage=='adult' pool as of this patch; the n_eval_reconciliation entries "
    "retained here document the 2026-12-26 pre-patch state for provenance."
)

summary_path.write_text(json.dumps(summary, indent=2, default=str))
log(f"\nWrote updated summary.json")


# --- Inhibitory top-5 balanced at det >= 60% ---
log("\nInhibitory balanced top-5 at det >= 60%:")
ca = pl.read_parquet(V3 / "candidates/nb_candidates_adult.2026-12-26.parquet").to_pandas()
inh = ca[(ca['major_class']=='Inhibitory') & (ca['patient_detection_rate']>=0.60)].sort_values('rank').head(5)
for _, r in inh.iterrows():
    log(f"  {r['nearest_gene']:<12} {r['chrom']}:{float(r['start'])/1e6:.2f}Mb  log2FC={float(r['log2FC_vs_primary']):+.2f}  str={float(r['strength_frags_per_cell_wn']):.3f}  det={float(r['patient_detection_rate'])*100:.0f}%")
# Save for prose patcher
inh_rows = [{'gene': r['nearest_gene'], 'chrom': r['chrom'],
             'start_mb': float(r['start'])/1e6,
             'log2FC': float(r['log2FC_vs_primary']),
             'strength': float(r['strength_frags_per_cell_wn']),
             'det': float(r['patient_detection_rate'])} for _, r in inh.iterrows()]
Path('/tmp/inhibitory_det60_top5.json').write_text(json.dumps(inh_rows, indent=2))


# --- Regenerate figure: full 6-panel with corrected Panel E ---
log("\nRegenerating full 6-panel figure...")
donor_curves = pd.read_csv(OUT / 'nb_saturation_v13_donor_curves.csv')
s1 = donor_curves[donor_curves['section']=='pan_brain_subsample']
s2 = donor_curves[donor_curves['section']=='cohort_rarefaction']
s4 = pd.read_csv(OUT / 'nb_saturation_v13_nuclei_targets.csv')

N_COHORT_ORDERS = 100
PAL = ["#1e3f7a", "#6ba3d6", "#2c7a3b", "#8a8a8a", "#b85450", "#e07b00", "#5c3b7a"]
fig, axes = plt.subplots(2, 3, figsize=(16, 10), dpi=150)

# A: discovery_pct vs N (pan-brain)
ax = axes[0, 0]
for i, cls in enumerate(WELL_POWERED):
    s = s1[s1['class'] == cls].groupby('N')['discovery_pct'].agg(['mean','std']).reset_index()
    ax.plot(s['N'], s['mean'], 'o-', color=PAL[i], label=cls, ms=3, lw=1.5)
    ax.fill_between(s['N'], s['mean']-1.96*s['std']/np.sqrt(N_PERMS),
                   s['mean']+1.96*s['std']/np.sqrt(N_PERMS), color=PAL[i], alpha=0.15)
ax.axhline(80, color='gray', ls=':', lw=0.8); ax.axhline(95, color='gray', ls=':', lw=0.8)
ax.set_xlabel('N donors sampled'); ax.set_ylabel('% full-atlas distal peaks discovered')
ax.set_title('A. Pan-brain discovery (≥1 donor detects)', loc='left')
ax.legend(fontsize=8, frameon=False, ncol=2); ax.set_xscale('log')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# B: Jaccard40 vs N
ax = axes[0, 1]
for i, cls in enumerate(WELL_POWERED):
    s = s1[s1['class'] == cls].groupby('N')['jaccard40'].agg(['mean','std']).reset_index()
    ax.plot(s['N'], s['mean'], 'o-', color=PAL[i], label=cls, ms=3, lw=1.5)
    ax.fill_between(s['N'], s['mean']-1.96*s['std']/np.sqrt(N_PERMS),
                   s['mean']+1.96*s['std']/np.sqrt(N_PERMS), color=PAL[i], alpha=0.15)
ax.axhline(0.80, color='gray', ls=':', lw=0.8); ax.axhline(0.90, color='gray', ls=':', lw=0.8)
ax.set_xlabel('N donors sampled'); ax.set_ylabel('Jaccard vs full-atlas det≥40% distal')
ax.set_title('B. Reproducibility stabilization', loc='left'); ax.set_xscale('log')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# C: top-1000 recall at det>=40%
ax = axes[0, 2]
for i, cls in enumerate(WELL_POWERED):
    s = s1[s1['class'] == cls].groupby('N')['top1000_recall_det40'].agg(['mean','std']).reset_index()
    ax.plot(s['N'], s['mean'], 'o-', color=PAL[i], label=cls, ms=3, lw=1.5)
    ax.fill_between(s['N'], s['mean']-1.96*s['std']/np.sqrt(N_PERMS),
                   s['mean']+1.96*s['std']/np.sqrt(N_PERMS), color=PAL[i], alpha=0.15)
ax.axhline(0.80, color='gray', ls=':', lw=0.8); ax.axhline(0.95, color='gray', ls=':', lw=0.8)
ax.set_xlabel('N donors sampled'); ax.set_ylabel('AAV top-1000 recall (det≥40%)')
ax.set_title('C. Locked v1.3 top-1000 candidate recall', loc='left'); ax.set_xscale('log')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# D: cohort rarefaction
ax = axes[1, 0]
for i, cls in enumerate(WELL_POWERED):
    s_rand = s2[(s2['class']==cls) & (s2['ordering']=='random')].groupby('cohort_step')['jaccard40'].agg(['mean','std']).reset_index()
    s_chr = s2[(s2['class']==cls) & (s2['ordering']=='chronological')].sort_values('cohort_step')
    ax.plot(s_rand['cohort_step'], s_rand['mean'], 'o-', color=PAL[i], ms=3, lw=1.5, label=cls)
    ax.fill_between(s_rand['cohort_step'], s_rand['mean']-1.96*s_rand['std']/np.sqrt(N_COHORT_ORDERS),
                   s_rand['mean']+1.96*s_rand['std']/np.sqrt(N_COHORT_ORDERS), color=PAL[i], alpha=0.15)
    ax.plot(s_chr['cohort_step'], s_chr['jaccard40'], 'k:', lw=1, alpha=0.4)
ax.axhline(0.80, color='gray', ls=':', lw=0.8)
ax.set_xlabel('Cohorts added'); ax.set_ylabel('Jaccard vs full')
ax.set_title('D. Cohort-order rarefaction (random avg solid / chronological dotted)', loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# E: per-region (cortex solid, subcortical dashed) — FIXED
ax = axes[1, 1]
for ri, region in enumerate(['cortex', 'subcortical']):
    for i, cls in enumerate(WELL_POWERED):
        r = s3[(s3['class']==cls) & (s3['region']==region)]
        if len(r) == 0: continue
        g = r.groupby('N')['jaccard40'].mean().reset_index()
        ls = '-' if region == 'cortex' else '--'
        ax.plot(g['N'], g['jaccard40'], ls, color=PAL[i], lw=1.3, alpha=0.9,
                label=f'{cls} / {region}' if ri == 0 else None)
ax.axhline(0.80, color='gray', ls=':', lw=0.8)
ax.set_xlabel('N donors (region)'); ax.set_ylabel('Jaccard vs within-region full')
ax.set_title('E. Per-region stabilization (solid=cortex, dashed=subcortical)', loc='left')
ax.set_xscale('log')
ax.legend(fontsize=7, frameon=False, ncol=2)
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# F: nuclei downsampling C80/C95 + regional sequencing targets overlay
ax = axes[1, 2]
if len(s4) > 0:
    med80 = s4.groupby('class')['c80'].median().reindex(WELL_POWERED)
    med95 = s4.groupby('class')['c95'].median().reindex(WELL_POWERED)
    x = np.arange(len(WELL_POWERED))
    ax.bar(x - 0.2, med80, width=0.4, color='#6ba3d6', label='C80')
    ax.bar(x + 0.2, med95, width=0.4, color='#1e3f7a', label='C95')
    ax.set_xticks(x); ax.set_xticklabels(WELL_POWERED, rotation=45, ha='right', fontsize=8)
    ax.set_ylabel('Nuclei per donor (median across deep donors)')
    ax.set_title('F. Analytical nuclei downsampling (per-donor targets)', loc='left')
    ax.legend(fontsize=9, frameon=False)
    for sp in ('top','right'): ax.spines[sp].set_visible(False)

fig.suptitle('NB atlas v1.3 saturation — 4-section unified suite (strict adult, Option B, 2026-12-27 regional fix)',
             fontsize=12, y=1.0)
plt.tight_layout()
plt.savefig(OUT / 'nb_saturation_v13_full_2026-12-27.png', dpi=200, bbox_inches='tight')
plt.savefig(OUT / 'nb_saturation_v13_full_2026-12-27.pdf', bbox_inches='tight')
log(f"Wrote figure PDF+PNG")

log(f"\nDONE in {time.time()-t0:.0f}s")
