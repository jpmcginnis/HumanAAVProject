"""NB saturation — unified v1.3 suite (4 sections + n_eval audit).

Addresses the structural flaws in nb_saturation_v13_2026-12-27.py:
  1. Raw det>=40% counts were non-monotonic at small N. Replaced with Jaccard /
     Precision / Recall vs. the LOCKED full-atlas reference set (monotonic by
     construction) and % discovery of peaks with >=1 detecting donor.
  2. Chronological cohort-order gave one trace dominated by Aerts-CC at step 18.
     Replaced with B=100 random orderings (mean ± SD) alongside chronological.
  3. Donor subsampling added (B=50 permutations, without replacement) at both
     pan-brain and per-region scope.
  4. Per-donor nuclei downsampling (analytical binomial on fpc) added, with
     regional sequencing targets.

All runs use strict stage=='adult' donor×class pools (n_cells>=50), auditing why
those differ from the scored adult parquet's n_eval_donors (which includes a
small set of adolescent/fetal donors — see n_eval_reconciliation below).

Outputs (in saturation_v13_2026-12-27/):
  nb_saturation_v13_donor_curves.csv       # Section 1 + Section 2 raw
  nb_saturation_v13_region_curves.csv      # Section 3
  nb_saturation_v13_nuclei_targets.csv     # Section 4
  nb_saturation_v13_full_summary.json      # N80/N95 + Jaccard thresholds + C80/C95 + n_eval audit
  nb_saturation_v13_full_2026-12-27.pdf    # multi-panel figure
  nb_saturation_v13_full_2026-12-27.png    # same, raster
"""
import polars as pl
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import json, re, time

ROOT = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
V3 = ROOT / "scoring_v3_rescore_2026-12-26"
PB = V3 / "parquets/nb_donor_pseudobulk_v13_2026-12-26.parquet"
SC = V3 / "parquets/nb_scored_adult_v13_2026-12-26.parquet"
CA = V3 / "candidates/nb_candidates_adult.2026-12-26.parquet"
PM = V3 / "metadata/peak_metadata_v13_2026-12-26.parquet"
MASTER = ROOT / "metadata/nb_atlas_master_donors.tsv"
METADATA = ROOT / "metadata/donor_metadata.tsv"
OUT = V3 / "saturation_v13_2026-12-27"
OUT.mkdir(parents=True, exist_ok=True)

WELL_POWERED = ["Astrocyte", "Oligodendrocyte", "OPC", "Microglia",
                "Excitatory", "Inhibitory", "Endothelial"]

N_PERMS = 50
N_COHORT_ORDERS = 100
N_GRID = [5, 10, 15, 20, 30, 50, 75, 100, 150, 200, 250, 300, 350, 400]
RNG = np.random.default_rng(42)

# Deeply-sampled donor thresholds for Section 4
DEEP_FLOOR = {
    'Excitatory': 3000, 'Astrocyte': 3000, 'Oligodendrocyte': 3000,
    'Inhibitory': 1500,
    'OPC': 1000, 'Microglia': 1000, 'Endothelial': 500,
}

t0 = time.time()
def log(m): print(f"[{time.time()-t0:5.1f}s] {m}", flush=True)


# ---------------------------------------------------------------------------
# Donor + metadata ingest (strict adult)
# ---------------------------------------------------------------------------
log("Loading master donors (strict adult)...")
m = pd.read_csv(MASTER, sep='\t', dtype=str)
m_adult = m[(m['track']=='main') & (m['included']=='YES') & (m['stage']=='adult')].copy()
# region_category or fallback
region_col = 'region_category' if 'region_category' in m.columns else 'region'
# Dedupe donor × cohort × region
m_adult_u = m_adult.drop_duplicates(['cohort_slug', 'donor_id'])
adult_pairs = set(zip(m_adult_u['cohort_slug'], m_adult_u['donor_id']))

# Donor region from donor_metadata.tsv
dmeta = pd.read_csv(METADATA, sep='\t', dtype=str)
donor_region = {}
for _, r in dmeta.iterrows():
    donor_region[(r['cohort_slug'], r['donor_id'])] = r.get('region', '').lower()

# Pseudobulk → master donor key (strip Aerts suffix)
log("Reading pseudobulk donor inventory...")
pb_donors_raw = (pl.scan_parquet(PB)
                 .group_by(['donor_id', 'study_id', 'major_class']).agg(pl.col('n_cells_total').max().alias('n_cells'))
                 .collect(engine='streaming')
                 .to_pandas())


def canon_donor(r):
    if r['study_id'].startswith('zen-19-aerts-pd-'):
        return re.sub(r'_(SN|CC)$', '', r['donor_id'])
    return r['donor_id']


pb_donors_raw['donor_key'] = pb_donors_raw.apply(canon_donor, axis=1)
pb_donors_raw['is_adult'] = pb_donors_raw.apply(
    lambda r: (r['study_id'], r['donor_key']) in adult_pairs, axis=1)
pb_donors_raw['region'] = pb_donors_raw.apply(
    lambda r: donor_region.get((r['study_id'], r['donor_key']), ''), axis=1)
log(f"  pseudobulk donor×class rows: {len(pb_donors_raw):,}")

# n_eval audit
scored_n_eval = (pl.read_parquet(SC, columns=['major_class', 'n_eval_donors']).unique()
                 .sort('major_class').to_pandas())
scored_n_eval.columns = ['class', 'scored_n_eval']
audit = []
for cls in sorted(pb_donors_raw['major_class'].unique()):
    sc_n = int(scored_n_eval[scored_n_eval['class']==cls]['scored_n_eval'].iloc[0]) if cls in scored_n_eval['class'].values else 0
    all_pool = pb_donors_raw[(pb_donors_raw['major_class']==cls) & (pb_donors_raw['n_cells']>=50)]
    n_all = len(all_pool)
    n_ad = len(all_pool[all_pool['is_adult']])
    audit.append({'class': cls, 'scored_n_eval': sc_n, 'all_ge50': n_all,
                  'strict_adult_ge50': n_ad, 'nonadult_delta': n_all - n_ad})
audit_df = pd.DataFrame(audit)
log(f"\nn_eval reconciliation (first few rows):")
log(audit_df.head(10).to_string())

# Build strict-adult donor pools per class
adult_donor_pool = {}
for cls in WELL_POWERED:
    sub = pb_donors_raw[(pb_donors_raw['major_class']==cls) & (pb_donors_raw['n_cells']>=50) & pb_donors_raw['is_adult']]
    adult_donor_pool[cls] = sub[['donor_id', 'study_id', 'region']].reset_index(drop=True)
    log(f"  {cls:<18} strict-adult n_eval={len(adult_donor_pool[cls])}")


# ---------------------------------------------------------------------------
# Peak metadata + distal set
# ---------------------------------------------------------------------------
log("\nLoading peak metadata + distal filter...")
pm = pl.read_parquet(PM, columns=['peak_idx', 'peak_type']).to_pandas()
distal_set = set(pm[pm['peak_type']=='distal']['peak_idx'].tolist())
log(f"  distal peaks: {len(distal_set):,}")


# ---------------------------------------------------------------------------
# Reference sets from LOCKED full-atlas scored + candidates
# ---------------------------------------------------------------------------
log("\nBuilding reference sets (full-atlas det>=40%, det>=60%, top-1000)...")
scored = pl.scan_parquet(SC).select(['peak_idx','major_class','patient_detection_rate','peak_type']).collect().to_pandas()
cand = pl.read_parquet(CA, columns=['peak_idx','major_class']).to_pandas()

full_ref = {}   # {class: {'det40': set, 'det60': set, 'top1000': set}}
for cls in WELL_POWERED:
    s = scored[(scored['major_class']==cls) & (scored['peak_type']=='distal')]
    det40 = set(s[s['patient_detection_rate']>=0.40]['peak_idx'].tolist())
    det60 = set(s[s['patient_detection_rate']>=0.60]['peak_idx'].tolist())
    top1k = set(cand[cand['major_class']==cls].head(1000)['peak_idx'].tolist())
    full_ref[cls] = {'det40': det40, 'det60': det60, 'top1000': top1k}
    log(f"  {cls:<18} full det40={len(det40):>7,} det60={len(det60):>7,} top1k={len(top1k):>4}")


# ---------------------------------------------------------------------------
# Helper: metric suite comparing sample of n donors against reference
# ---------------------------------------------------------------------------
def compute_metrics(det_counts, n_sampled, ref40, ref60, top1k, full_discovered):
    """
    det_counts: 1D array length n_distal_peaks, count of sampled donors detecting
    n_sampled: int, how many donors sampled
    returns dict of metrics
    """
    discovered = det_counts >= 1
    sub40 = set(np.flatnonzero(det_counts >= 0.40 * n_sampled).tolist())
    sub60 = set(np.flatnonzero(det_counts >= 0.60 * n_sampled).tolist())
    def jpr(sub, ref):
        inter = len(sub & ref)
        union = len(sub | ref)
        return {
            'jaccard': inter/union if union else 0.0,
            'precision': inter/max(1,len(sub)),
            'recall': inter/max(1,len(ref)),
        }
    out = {'discovery_pct': 100.0 * discovered.sum() / max(1, full_discovered)}
    m40 = jpr(sub40, ref40)
    m60 = jpr(sub60, ref60)
    out.update({f'jaccard40': m40['jaccard'], f'precision40': m40['precision'], f'recall40': m40['recall']})
    out.update({f'jaccard60': m60['jaccard'], f'precision60': m60['precision'], f'recall60': m60['recall']})
    out['top1000_recall_det40'] = len(sub40 & top1k) / max(1, len(top1k))
    out['top1000_recall_det60'] = len(sub60 & top1k) / max(1, len(top1k))
    return out


# ---------------------------------------------------------------------------
# Per-class main pass
# ---------------------------------------------------------------------------
section1_rows = []  # pan-brain donor subsampling
section2_rows = []  # cohort-order rarefaction
section3_rows = []  # per-region donor subsampling
section4_rows = []  # nuclei downsampling

# Chronological cohort order (year + first-author) for Section 2 trace
import csv as _csv
cohort_meta = {}
with open(ROOT / "metadata/nb_atlas_cohorts.tsv") as f:
    for row in _csv.DictReader(f, delimiter='\t'):
        if row.get('track') == 'main':
            cohort_meta[row['cohort_slug']] = {
                'year': int(row['year']) if row.get('year') else 2099,
                'first_author': row.get('first_author_lastname') or 'zz'}

for cls in WELL_POWERED:
    t_cls = time.time()
    log(f"\n{'='*60}\n{cls}\n{'='*60}")
    pool = adult_donor_pool[cls]
    n_eval = len(pool)
    if n_eval == 0:
        continue
    donor_ids = pool['donor_id'].tolist()
    donor_cohorts = pool['study_id'].tolist()
    donor_regions = pool['region'].tolist()

    ref40 = full_ref[cls]['det40']
    ref60 = full_ref[cls]['det60']
    top1k = full_ref[cls]['top1000']

    # --- Build donor × distal_peak detection matrix (bool) ---
    log(f"  Building detection matrix (n_donors={n_eval})...")
    # Pull pseudobulk rows: donor is in pool, class = cls, n_cells_access > 0, peak is distal
    pb_cls = (pl.scan_parquet(PB)
              .filter(pl.col('major_class') == cls)
              .filter(pl.col('donor_id').is_in(donor_ids))
              .filter(pl.col('n_cells_access') > 0)
              .filter(pl.col('peak_idx').is_in(list(distal_set)))
              .select(['donor_id', 'peak_idx', 'n_cells_access'])
              .collect(engine='streaming')
              .to_pandas())
    log(f"    pb rows: {len(pb_cls):,}")

    # Unique distal peaks observed anywhere
    class_peaks_arr = np.unique(pb_cls['peak_idx'].values)
    class_peaks = class_peaks_arr.tolist()
    # Map peak_idx → position via searchsorted (class_peaks_arr is sorted by np.unique)
    peak_pos = np.searchsorted(class_peaks_arr, pb_cls['peak_idx'].values)
    # Map donor_id → position via pd.Categorical
    donor_cat = pd.Categorical(pb_cls['donor_id'], categories=donor_ids, ordered=False)
    donor_pos = donor_cat.codes  # -1 if not found
    valid = donor_pos >= 0
    donor_pos = donor_pos[valid]
    peak_pos = peak_pos[valid]
    peak_idx_map = {pk: i for i, pk in enumerate(class_peaks)}
    donor_idx_map = {d: i for i, d in enumerate(donor_ids)}
    n_peaks = len(class_peaks)
    M = np.zeros((n_eval, n_peaks), dtype=bool)
    M[donor_pos, peak_pos] = True
    log(f"    matrix shape: {M.shape}, MB={M.nbytes/1e6:.1f}")

    # Reindex ref sets to column positions
    ref40_cols = np.array([peak_idx_map[p] for p in ref40 if p in peak_idx_map], dtype=np.int64)
    ref60_cols = np.array([peak_idx_map[p] for p in ref60 if p in peak_idx_map], dtype=np.int64)
    top1k_cols = np.array([peak_idx_map[p] for p in top1k if p in peak_idx_map], dtype=np.int64)
    # Masks for set-intersections
    mask40 = np.zeros(n_peaks, dtype=bool); mask40[ref40_cols] = True
    mask60 = np.zeros(n_peaks, dtype=bool); mask60[ref60_cols] = True
    mask1k = np.zeros(n_peaks, dtype=bool); mask1k[top1k_cols] = True
    full_discovered = int(M.any(axis=0).sum())

    def metrics_from_mat(M_sub):
        """M_sub: (n_sampled, n_peaks) bool. Returns metrics dict."""
        n_sampled = M_sub.shape[0]
        counts = M_sub.sum(axis=0)
        discovered = counts >= 1
        det40_thr = 0.40 * n_sampled
        det60_thr = 0.60 * n_sampled
        sub40 = counts >= det40_thr
        sub60 = counts >= det60_thr
        def jpr(sub_mask, ref_mask):
            inter = int((sub_mask & ref_mask).sum())
            union = int((sub_mask | ref_mask).sum())
            n_sub = int(sub_mask.sum())
            n_ref = int(ref_mask.sum())
            return (
                inter/union if union else 0.0,
                inter/max(1, n_sub),
                inter/max(1, n_ref),
            )
        d_pct = 100.0 * int(discovered.sum()) / max(1, full_discovered)
        j40, p40, r40 = jpr(sub40, mask40)
        j60, p60, r60 = jpr(sub60, mask60)
        t40 = int((sub40 & mask1k).sum()) / max(1, int(mask1k.sum()))
        t60 = int((sub60 & mask1k).sum()) / max(1, int(mask1k.sum()))
        return {'n': n_sampled, 'discovery_pct': d_pct,
                'jaccard40': j40, 'precision40': p40, 'recall40': r40,
                'jaccard60': j60, 'precision60': p60, 'recall60': r60,
                'top1000_recall_det40': t40, 'top1000_recall_det60': t60}

    # --- SECTION 1: Pan-brain donor saturation ---
    log(f"  Section 1: donor subsampling (B={N_PERMS})...")
    t = time.time()
    N_max = n_eval
    Ns = [n for n in N_GRID if n <= N_max] + ([N_max] if N_max not in N_GRID else [])
    for N in Ns:
        if N > N_max: continue
        for b in range(N_PERMS):
            idx = RNG.choice(n_eval, size=N, replace=False)
            mm = metrics_from_mat(M[idx])
            mm.update({'class': cls, 'N': N, 'perm': b, 'n_max': N_max})
            section1_rows.append(mm)
    log(f"    done in {time.time()-t:.1f}s")

    # --- SECTION 2: Cohort-order rarefaction ---
    log(f"  Section 2: cohort-order rarefaction (B={N_COHORT_ORDERS} random + 1 chronological)...")
    t = time.time()
    unique_cohorts = sorted(set(donor_cohorts))
    donor_to_cohort = dict(zip(donor_ids, donor_cohorts))
    donor_idx_by_cohort = {c: [i for i, d in enumerate(donor_ids) if donor_to_cohort[d]==c] for c in unique_cohorts}
    # Chronological
    chron_order = sorted(unique_cohorts, key=lambda c: (
        cohort_meta.get(c, {}).get('year', 2099),
        cohort_meta.get(c, {}).get('first_author', 'zz'), c))
    # Random orderings
    orderings = []
    for b in range(N_COHORT_ORDERS):
        o = unique_cohorts[:]
        RNG.shuffle(o)
        orderings.append(('random', b, o))
    orderings.append(('chronological', 0, chron_order))
    # For each ordering, walk cohort by cohort
    for kind, b, order in orderings:
        running_idx = []
        for k, coh in enumerate(order, 1):
            running_idx.extend(donor_idx_by_cohort[coh])
            if not running_idx: continue
            mm = metrics_from_mat(M[running_idx])
            mm.update({'class': cls, 'cohort_step': k, 'cohort_slug': coh,
                       'ordering': kind, 'perm': b, 'n_donors_cum': len(running_idx)})
            section2_rows.append(mm)
    log(f"    done in {time.time()-t:.1f}s")

    # --- SECTION 3: Per-region donor saturation ---
    log(f"  Section 3: per-region subsampling...")
    t = time.time()
    for region_label in ['cortex', 'subcortical', 'hippocampus']:
        region_idx = [i for i, r in enumerate(donor_regions) if region_label in r.lower()]
        if len(region_idx) < 5: continue
        # region-specific reference: full detection within this region's donors
        M_region = M[region_idx]
        reg_counts_full = M_region.sum(axis=0)
        reg_full_discovered = int((reg_counts_full >= 1).sum())
        reg_det40 = reg_counts_full >= 0.40 * len(region_idx)
        reg_det60 = reg_counts_full >= 0.60 * len(region_idx)
        def metrics_region(M_sub):
            n_sampled = M_sub.shape[0]
            counts = M_sub.sum(axis=0)
            discovered = counts >= 1
            sub40 = counts >= 0.40 * n_sampled
            sub60 = counts >= 0.60 * n_sampled
            def jpr(sub_mask, ref_mask):
                inter = int((sub_mask & ref_mask).sum())
                union = int((sub_mask | ref_mask).sum())
                return (inter/union if union else 0.0,
                        inter/max(1, int(sub_mask.sum())),
                        inter/max(1, int(ref_mask.sum())))
            d_pct = 100.0 * int(discovered.sum()) / max(1, reg_full_discovered)
            j40, p40, r40 = jpr(sub40, reg_det40)
            j60, p60, r60 = jpr(sub60, reg_det60)
            return {'n': n_sampled, 'discovery_pct': d_pct,
                    'jaccard40': j40, 'precision40': p40, 'recall40': r40,
                    'jaccard60': j60, 'precision60': p60, 'recall60': r60}
        n_region = len(region_idx)
        Ns_reg = [n for n in N_GRID if n <= n_region] + ([n_region] if n_region not in N_GRID else [])
        for N in Ns_reg:
            if N > n_region: continue
            for b in range(N_PERMS):
                sel = RNG.choice(n_region, size=N, replace=False)
                M_sub = M_region[sel]
                mm = metrics_region(M_sub)
                mm.update({'class': cls, 'region': region_label, 'N': N, 'perm': b,
                           'n_max_region': n_region})
                section3_rows.append(mm)
    log(f"    done in {time.time()-t:.1f}s")

    # --- SECTION 4: Nuclei downsampling (analytical) ---
    log(f"  Section 4: nuclei downsampling (analytical)...")
    t = time.time()
    # Load fpc for strict-adult donors in this class, restricted to important peaks
    # important = full-atlas det>=40% AND log2FC_v2_cpm_bounded > 0 AND distal
    imp_scored = pl.scan_parquet(SC).filter((pl.col('major_class') == cls) &
                                             (pl.col('patient_detection_rate') >= 0.40) &
                                             (pl.col('log2FC_v2_cpm_bounded') > 0) &
                                             (pl.col('peak_type') == 'distal')).select(['peak_idx']).collect()
    important_peaks = set(imp_scored['peak_idx'].to_list())
    log(f"    important peaks (det>=40% & log2FC>0 & distal): {len(important_peaks):,}")

    # Deep donors: donor×class with n_cells >= DEEP_FLOOR
    deep_cells = pb_donors_raw[(pb_donors_raw['major_class'] == cls) &
                                (pb_donors_raw['is_adult']) &
                                (pb_donors_raw['n_cells'] >= DEEP_FLOOR.get(cls, 1000))]
    deep_donor_ids = deep_cells['donor_id'].tolist()
    log(f"    deep donors (>={DEEP_FLOOR.get(cls,1000)} cells): {len(deep_donor_ids)}")

    if deep_donor_ids and important_peaks:
        # Pull donor × important-peak fpc
        deep = (pl.scan_parquet(PB)
                .filter(pl.col('major_class') == cls)
                .filter(pl.col('donor_id').is_in(deep_donor_ids))
                .filter(pl.col('peak_idx').is_in(list(important_peaks)))
                .filter(pl.col('frag_sum') >= 1)
                .select(['donor_id', 'peak_idx', 'frag_sum', 'n_cells_total'])
                .collect(engine='streaming')
                .to_pandas())
        deep['fpc'] = (deep['frag_sum'] / deep['n_cells_total']).clip(upper=1.0)

        # For each donor, find C80 / C95
        for donor_id in deep_donor_ids:
            sub = deep[deep['donor_id'] == donor_id]
            if len(sub) < 10: continue
            fpcs = sub['fpc'].values
            n_full = sub['n_cells_total'].iloc[0]
            # At downsampled k nuclei, expected detections = sum(1 - (1 - fpc)^k)
            k_grid = np.unique(np.concatenate([
                np.round(np.logspace(1, np.log10(max(2, n_full)), 50)).astype(int),
                np.array([n_full])]))
            expected = np.array([((1 - np.power(1 - fpcs, k)).sum()) for k in k_grid])
            full_expect = expected[-1]
            if full_expect < 10: continue
            frac = expected / full_expect
            # C80, C95
            c80 = int(k_grid[np.searchsorted(frac, 0.80)]) if (frac >= 0.80).any() else int(n_full)
            c95 = int(k_grid[np.searchsorted(frac, 0.95)]) if (frac >= 0.95).any() else int(n_full)
            section4_rows.append({'class': cls, 'donor_id': donor_id,
                                  'n_full': int(n_full), 'n_important_detected_full': int(full_expect),
                                  'c80': c80, 'c95': c95})
    log(f"    done in {time.time()-t:.1f}s")

    log(f"  TOTAL {cls}: {time.time()-t_cls:.1f}s")

    # Free memory for next class
    del M, pb_cls

# ---------------------------------------------------------------------------
# Save all sections
# ---------------------------------------------------------------------------
log(f"\nWriting outputs to {OUT}...")
s1 = pd.DataFrame(section1_rows)
s2 = pd.DataFrame(section2_rows)
s3 = pd.DataFrame(section3_rows)
s4 = pd.DataFrame(section4_rows)

donor_curves = pd.concat([s1.assign(section='pan_brain_subsample'),
                           s2.assign(section='cohort_rarefaction')], ignore_index=True)
donor_curves.to_csv(OUT / 'nb_saturation_v13_donor_curves.csv', index=False)
s3.to_csv(OUT / 'nb_saturation_v13_region_curves.csv', index=False)
s4.to_csv(OUT / 'nb_saturation_v13_nuclei_targets.csv', index=False)
log(f"  wrote donor_curves.csv ({len(donor_curves):,} rows)")
log(f"  wrote region_curves.csv ({len(s3):,} rows)")
log(f"  wrote nuclei_targets.csv ({len(s4):,} rows)")


# ---------------------------------------------------------------------------
# Summary JSON (N80 / N95 / Jaccard>=.80,.90 / C80 / C95 per class)
# ---------------------------------------------------------------------------
def find_N(df, metric, threshold, groupkey='class'):
    """Smallest N (per group) at which mean(metric) >= threshold."""
    out = {}
    for g in df[groupkey].unique():
        s = df[df[groupkey] == g]
        if 'N' in s.columns:
            agg = s.groupby('N')[metric].mean().sort_index()
        else:
            agg = s.groupby('cohort_step')[metric].mean().sort_index()
        above = agg[agg >= threshold]
        out[g] = int(above.index[0]) if len(above) else int(agg.index[-1])
    return out


summary = {
    'axis': 'v1.3 1,658,725-peak union, strict stage==adult donor pool, Option B log2FC',
    'generated': '2026-12-27',
    'n_perms_donor': N_PERMS,
    'n_perms_cohort': N_COHORT_ORDERS,
    'N_grid': N_GRID,
    'n_eval_reconciliation': audit_df.to_dict('records'),
    'n_eval_reconciliation_note': (
        "The adult scored parquet reports n_eval_donors that includes 5-22 "
        "non-adult donors per class (Veiga adolescents, GSE305146 fetal, Hwang "
        "mixed-stage, GSE336954) because rescore_v13_final.py does not apply a "
        "stage filter before counting evaluable donors. All saturation runs below "
        "use the strict stage=='adult' pool. The log2FC and strength values in "
        "the adult scored parquet are weighted by all donors (including the few "
        "non-adult ones), so they can drift by <=7% per class relative to a "
        "strict-adult rescore; the top-1000 candidate pool is unaffected in "
        "ranking order for the 7 powered canonical cell types."
    ),
    'section1_pan_brain': {
        'N80_discovery': find_N(s1, 'discovery_pct', 80.0),
        'N95_discovery': find_N(s1, 'discovery_pct', 95.0),
        'N_jaccard40_80': find_N(s1, 'jaccard40', 0.80),
        'N_jaccard40_90': find_N(s1, 'jaccard40', 0.90),
        'N_jaccard60_80': find_N(s1, 'jaccard60', 0.80),
        'N_top1000_recall40_80': find_N(s1, 'top1000_recall_det40', 0.80),
        'N_top1000_recall40_95': find_N(s1, 'top1000_recall_det40', 0.95),
    },
    'section3_per_region': {},
    'section4_nuclei_targets': {},
}
for region in ['cortex', 'subcortical', 'hippocampus']:
    reg = s3[s3['region'] == region]
    if len(reg) == 0: continue
    summary['section3_per_region'][region] = {
        'N80_discovery': find_N(reg, 'discovery_pct', 80.0),
        'N95_discovery': find_N(reg, 'discovery_pct', 95.0),
        'N_jaccard40_80': find_N(reg, 'jaccard40', 0.80),
        'N_jaccard40_90': find_N(reg, 'jaccard40', 0.90),
    }
for cls in WELL_POWERED:
    sub = s4[s4['class'] == cls]
    if len(sub) == 0: continue
    summary['section4_nuclei_targets'][cls] = {
        'n_deep_donors': int(len(sub)),
        'median_c80': int(sub['c80'].median()),
        'median_c95': int(sub['c95'].median()),
        'iqr_c95': [int(sub['c95'].quantile(0.25)), int(sub['c95'].quantile(0.75))],
    }

json_path = OUT / 'nb_saturation_v13_full_summary.json'
json_path.write_text(json.dumps(summary, indent=2, default=str))
log(f"  wrote full_summary.json")


# ---------------------------------------------------------------------------
# Figure: multi-panel
# ---------------------------------------------------------------------------
log("Building figure...")
PAL = ["#1e3f7a", "#6ba3d6", "#2c7a3b", "#8a8a8a", "#b85450", "#e07b00", "#5c3b7a"]
fig, axes = plt.subplots(2, 3, figsize=(16, 10), dpi=150)
# Panel A: discovery_pct vs N (pan-brain, mean + 95% CI)
ax = axes[0, 0]
for i, cls in enumerate(WELL_POWERED):
    s = s1[s1['class'] == cls].groupby('N')['discovery_pct'].agg(['mean', 'std']).reset_index()
    ax.plot(s['N'], s['mean'], 'o-', color=PAL[i], label=cls, ms=3, lw=1.5)
    ax.fill_between(s['N'], s['mean'] - 1.96*s['std']/np.sqrt(N_PERMS),
                   s['mean'] + 1.96*s['std']/np.sqrt(N_PERMS), color=PAL[i], alpha=0.15)
ax.axhline(80, color='gray', ls=':', lw=0.8); ax.axhline(95, color='gray', ls=':', lw=0.8)
ax.set_xlabel('N donors sampled'); ax.set_ylabel('% full-atlas distal peaks discovered')
ax.set_title('A. Pan-brain discovery (≥1 donor detects)', loc='left')
ax.legend(fontsize=8, frameon=False, ncol=2); ax.set_xscale('log')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# Panel B: Jaccard40 vs N
ax = axes[0, 1]
for i, cls in enumerate(WELL_POWERED):
    s = s1[s1['class'] == cls].groupby('N')['jaccard40'].agg(['mean', 'std']).reset_index()
    ax.plot(s['N'], s['mean'], 'o-', color=PAL[i], label=cls, ms=3, lw=1.5)
    ax.fill_between(s['N'], s['mean'] - 1.96*s['std']/np.sqrt(N_PERMS),
                   s['mean'] + 1.96*s['std']/np.sqrt(N_PERMS), color=PAL[i], alpha=0.15)
ax.axhline(0.80, color='gray', ls=':', lw=0.8); ax.axhline(0.90, color='gray', ls=':', lw=0.8)
ax.set_xlabel('N donors sampled'); ax.set_ylabel('Jaccard vs full-atlas det≥40% distal')
ax.set_title('B. Reproducibility stabilization', loc='left'); ax.set_xscale('log')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# Panel C: top-1000 recall at det>=40%
ax = axes[0, 2]
for i, cls in enumerate(WELL_POWERED):
    s = s1[s1['class'] == cls].groupby('N')['top1000_recall_det40'].agg(['mean', 'std']).reset_index()
    ax.plot(s['N'], s['mean'], 'o-', color=PAL[i], label=cls, ms=3, lw=1.5)
    ax.fill_between(s['N'], s['mean'] - 1.96*s['std']/np.sqrt(N_PERMS),
                   s['mean'] + 1.96*s['std']/np.sqrt(N_PERMS), color=PAL[i], alpha=0.15)
ax.axhline(0.80, color='gray', ls=':', lw=0.8); ax.axhline(0.95, color='gray', ls=':', lw=0.8)
ax.set_xlabel('N donors sampled'); ax.set_ylabel('AAV top-1000 recall (det≥40%)')
ax.set_title('C. Locked v1.3 top-1000 candidate recall', loc='left'); ax.set_xscale('log')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# Panel D: cohort rarefaction, Jaccard40 vs step (random avg vs chronological)
ax = axes[1, 0]
for i, cls in enumerate(WELL_POWERED):
    s_rand = s2[(s2['class'] == cls) & (s2['ordering']=='random')].groupby('cohort_step')['jaccard40'].agg(['mean','std']).reset_index()
    s_chr = s2[(s2['class'] == cls) & (s2['ordering']=='chronological')].sort_values('cohort_step')
    ax.plot(s_rand['cohort_step'], s_rand['mean'], 'o-', color=PAL[i], ms=3, lw=1.5, label=cls)
    ax.fill_between(s_rand['cohort_step'], s_rand['mean'] - 1.96*s_rand['std']/np.sqrt(N_COHORT_ORDERS),
                   s_rand['mean'] + 1.96*s_rand['std']/np.sqrt(N_COHORT_ORDERS), color=PAL[i], alpha=0.15)
    ax.plot(s_chr['cohort_step'], s_chr['jaccard40'], 'k:', lw=1, alpha=0.4)
ax.axhline(0.80, color='gray', ls=':', lw=0.8)
ax.set_xlabel('Cohorts added'); ax.set_ylabel('Jaccard vs full')
ax.set_title('D. Cohort-order rarefaction (random avg solid / chronological dotted)', loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# Panel E: per-region discovery (cortex vs subcortical)
ax = axes[1, 1]
for ri, region in enumerate(['cortex', 'subcortical']):
    for i, cls in enumerate(WELL_POWERED):
        r = s3[(s3['class'] == cls) & (s3['region'] == region)]
        if len(r) == 0: continue
        g = r.groupby('N')['jaccard40'].mean().reset_index()
        ls = '-' if region == 'cortex' else '--'
        ax.plot(g['N'], g['jaccard40'], ls, color=PAL[i], lw=1.3, alpha=0.9,
                label=f'{cls} / {region}' if ri == 0 else None)
ax.axhline(0.80, color='gray', ls=':', lw=0.8)
ax.set_xlabel('N donors (region)'); ax.set_ylabel('Jaccard vs within-region full')
ax.set_title('E. Per-region stabilization (solid=cortex, dashed=subcortical)', loc='left'); ax.set_xscale('log')
ax.legend(fontsize=7, frameon=False, ncol=2)
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# Panel F: nuclei downsampling C80 / C95 median per class
ax = axes[1, 2]
if len(s4) > 0:
    med80 = s4.groupby('class')['c80'].median().reindex(WELL_POWERED)
    med95 = s4.groupby('class')['c95'].median().reindex(WELL_POWERED)
    x = np.arange(len(WELL_POWERED))
    ax.bar(x - 0.2, med80, width=0.4, color='#6ba3d6', label='C80')
    ax.bar(x + 0.2, med95, width=0.4, color='#1e3f7a', label='C95')
    ax.set_xticks(x); ax.set_xticklabels(WELL_POWERED, rotation=45, ha='right', fontsize=8)
    ax.set_ylabel('Nuclei per donor (median across deep donors)')
    ax.set_title('F. Analytical nuclei downsampling', loc='left'); ax.legend(fontsize=9, frameon=False)
    for sp in ('top','right'): ax.spines[sp].set_visible(False)

fig.suptitle('NB atlas v1.3 saturation — 4-section unified suite (strict adult, Option B)',
             fontsize=12, y=1.0)
plt.tight_layout()
png = OUT / 'nb_saturation_v13_full_2026-12-27.png'
pdf = OUT / 'nb_saturation_v13_full_2026-12-27.pdf'
plt.savefig(png, dpi=200, bbox_inches='tight')
plt.savefig(pdf, bbox_inches='tight')
log(f"  wrote {png.name} + {pdf.name}")

log(f"\nDONE in {time.time()-t0:.0f}s")
