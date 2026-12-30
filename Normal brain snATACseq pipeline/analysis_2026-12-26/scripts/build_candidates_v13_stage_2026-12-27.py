"""v1.3 Option B candidates + expansion JSONs for Adolescent + Fetal.

Inputs:
  parquets/nb_scored_{adolescent,fetal}_v13_2026-12-26.parquet  (Option B rescore)
  metadata/peak_metadata_v13_2026-12-26.parquet                 (shared axis)

Outputs:
  candidates/nb_candidates_{adolescent,fetal}.2026-12-26.parquet  (replaces old)
  expansion/expansion_{adolescent,fetal}_v2_2026-12-27.json.gz
  (keeps 12-26 copies untouched; HTML builder will pick latest)

Mirrors build_candidates_v13_adult_2026-12-26.py logic but without the bounded-DA
branch (adol/fetal have no DA cell type, no Aerts-SN subset). log2FC_v2_cpm is
used directly for specificity.

The candidate parquet keeps the v1.2 output schema so build_html_simple_v13 sees
the same column layout.
"""
import polars as pl
import pandas as pd
import numpy as np
import gzip, json, time
from pathlib import Path

DESKTOP = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
V3 = DESKTOP / "scoring_v3_rescore_2026-12-26"
PEAK_META = V3 / "metadata" / "peak_metadata_v13_2026-12-26.parquet"
BL_DIR = DESKTOP / "metadata" / "blacklist"
REF_CAND = DESKTOP / "for_friend_postmortem_vs_surgical_2026-12-15/nb_candidates_top_per_class.2026-12-13.parquet"
OUT_C = V3 / "candidates"
OUT_E = V3 / "expansion"

MAX_PER_GENE = 10
TOP_N = 1000
EXP_PER_CLASS = 500   # same as adult expansion
EPS = 1e-6

t0 = time.time()
def p(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)


# --- shared: blacklist loader ---
def load_blacklist():
    rows = []
    with gzip.open(BL_DIR / "ENCFF356LFX_hg38_blacklist_v2.bed.gz", 'rt') as f:
        for line in f:
            parts = line.strip().split('\t')
            rows.append((parts[0], int(parts[1]), int(parts[2])))
    with open(BL_DIR / "supplemental_hg38_atac_blacklist_2026-12-24.bed") as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            rows.append((parts[0], int(parts[1]), int(parts[2])))
    return pd.DataFrame(rows, columns=['chrom', 'bl_start', 'bl_end'])


def blacklist_mask(peaks, bl):
    peaks = peaks.copy()
    peaks['mid'] = (peaks['start'] + peaks['end']) // 2
    keep = np.ones(len(peaks), dtype=bool)
    for chrom, group in bl.groupby('chrom'):
        rows = peaks['chrom'] == chrom
        if not rows.any():
            continue
        mids = peaks.loc[rows, 'mid'].values
        hit = np.zeros(len(mids), dtype=bool)
        for _, r in group.iterrows():
            hit |= (mids >= r['bl_start']) & (mids < r['bl_end'])
        keep[rows] = ~hit
    return keep


def pct_rank(df, col, out):
    df[out] = 0.0

    def _f(g):
        s = g[col].to_numpy()
        pos = s > 0
        ranks = np.zeros(len(s), dtype=np.float64)
        if pos.any():
            sub = s[pos]
            r = pd.Series(sub).rank(method='average', pct=True).to_numpy()
            ranks[pos] = r
        return pd.Series(ranks, index=g.index)

    df[out] = df.groupby('major_class', group_keys=False).apply(_f)
    return df


# Load common pieces once
p("Loading peak_metadata + reference schema + blacklist...")
pm = pl.read_parquet(PEAK_META).to_pandas()
p(f"  peak_metadata: {len(pm):,}")
ref_cols = pl.read_parquet(REF_CAND).limit(1).columns
p(f"  reference schema: {len(ref_cols)} cols")
bl = load_blacklist()
p(f"  blacklist: {len(bl):,} regions")


for STAGE in ["adolescent", "fetal"]:
    p(f"\n{'='*60}\n{STAGE.upper()}\n{'='*60}")
    scored_path = V3 / "parquets" / f"nb_scored_{STAGE}_v13_2026-12-26.parquet"
    a = pl.read_parquet(scored_path).to_pandas()
    p(f"  scored rows: {len(a):,}")

    # --- Percentile ranks (log2FC_v2_cpm directly, no bounded) ---
    a = pct_rank(a, 'strength_wn_v2', 'strength_pct_v2')
    a['_lfc_pos'] = np.where(a['log2FC_v2_cpm'] > 0, a['log2FC_v2_cpm'], 0.0)
    a = pct_rank(a, '_lfc_pos', 'spec_pct_v2')
    a['aav_score_v2'] = (a['strength_pct_v2'] + a['spec_pct_v2']) / 2.0
    p("  recomputed strength_pct_v2 / spec_pct_v2 / aav_score_v2")

    # --- Gate: distal + log2FC > 0 + det >= 0.40 ---
    g = a[(a['peak_type'] == 'distal') &
          (a['log2FC_v2_cpm'] > 0) &
          (a['patient_detection_rate'] >= 0.40)].copy()
    p(f"  post-gate rows: {len(g):,}")

    # Attach chrom/start/end from pm if missing
    for col in ['chrom', 'start', 'end']:
        if col not in g.columns:
            g = g.merge(pm[['peak_idx', col]], on='peak_idx', how='left')
    if 'nearest_gene' not in g.columns:
        g = g.merge(pm[['peak_idx', 'nearest_gene']], on='peak_idx', how='left')

    # Blacklist
    keep = blacklist_mask(g, bl)
    p(f"  blacklist blocked: {int((~keep).sum()):,}  kept: {int(keep.sum()):,}")
    g = g.loc[keep].copy()

    # Sort + per-gene dedup (<=10) + top-1000
    g = g.sort_values(['major_class', 'aav_score_v2', 'tie_break_hash'],
                     ascending=[True, False, True])
    g['_rank_in_gene'] = g.groupby(['major_class', 'nearest_gene']).cumcount()
    annot = g[g['nearest_gene'].notna() & (g['nearest_gene'] != '')]
    noannot = g[g['nearest_gene'].isna() | (g['nearest_gene'] == '')]
    annot = annot[annot['_rank_in_gene'] < MAX_PER_GENE]
    g = pd.concat([annot, noannot], ignore_index=True)
    g = g.sort_values(['major_class', 'aav_score_v2', 'tie_break_hash'],
                     ascending=[True, False, True])

    top = g.groupby('major_class', as_index=False).head(TOP_N).copy()
    top = top.drop(columns=['_rank_in_gene'], errors='ignore')
    p(f"  top-{TOP_N} per class: {len(top):,}")

    # Fill v1.2 schema shim
    top['strength_wn'] = top['strength_wn_v2']
    top['log2FC_vs_next_class'] = top['log2FC_v2_cpm']
    top['aav_score'] = top['aav_score_v2']
    top['mean_frac'] = top['patient_detection_rate']
    top['median_frac'] = top['mean_frac']
    top['max_frac'] = top['mean_frac']
    top['min_frac'] = top['mean_frac']
    top['total_cells_access'] = 0
    top['total_cells'] = (top['tot_frag'] / top['mean_fpc'].replace(0, np.nan)).fillna(0).astype(int)
    top['total_frags'] = top['tot_frag']
    top['n_donors_detected'] = top['n_donors_detect'] if 'n_donors_detect' in top.columns else top['n_det']
    top['n_donors'] = top['n_donors_detected']
    top['n_studies'] = np.nan
    top['n_donors_in_class'] = np.nan
    top['off_target_max'] = (top['strength_wn_v2'] / np.power(2, top['log2FC_v2_cpm'])).fillna(0)
    top['specificity_delta'] = top['strength_wn_v2'] - top['off_target_max']
    top['specificity_ratio'] = top['strength_wn_v2'] / (top['off_target_max'] + EPS)
    top['strength_frags_per_cell_wn'] = top['strength_wn_v2']
    top['strength_norm'] = top['strength_pct_v2']
    top['sigmoid_log2FC'] = top['spec_pct_v2']
    top['F1_primary'] = top['aav_score_v2']
    top['log2FC_vs_primary'] = top['log2FC_v2_cpm']
    top['passed_distal'] = True
    top['passed_detection'] = True
    top['is_candidate'] = True
    top['passed_detection_040'] = True
    top['is_candidate_v2'] = True
    top['spec_pct'] = top['spec_pct_v2']
    top['strength_pct'] = top['strength_pct_v2']
    top['primary_score'] = top['aav_score_v2']
    top['rank'] = top.groupby('major_class')['aav_score_v2'].rank(method='first', ascending=False).astype(int)

    # No bounded / Aerts-SN risk for adol/fetal
    for c in ['cohort_bias_risk_aerts_sn', 'within_aerts_sn_log2fc', 'within_aerts_sn_max_other_class',
              'log2FC_v2_cpm_bounded']:
        if c not in top.columns:
            top[c] = np.nan
    if 'dist_to_gene_body_signed' not in top.columns:
        top['dist_to_gene_body_signed'] = top.get('dist_to_tss_signed', 0)
    if 'is_intragenic' not in top.columns:
        top['is_intragenic'] = False

    for c in ref_cols:
        if c not in top.columns:
            top[c] = np.nan
    extra_v13 = ["single_donor_leakage_risk", "cohort_bias_risk_aerts_sn",
                 "within_aerts_sn_log2fc", "within_aerts_sn_max_other_class",
                 "log2FC_v2_cpm", "log2FC_v2_cpm_bounded", "log2FC_v2_raw", "tie_break_hash",
                 "strength_wn_v2", "spec_pct_v2", "strength_pct_v2", "aav_score_v2",
                 "n_donors_detect", "n_eval_donors", "log2FC_v2"]
    final_cols = list(ref_cols) + [c for c in extra_v13 if c in top.columns and c not in ref_cols]
    top = top[final_cols]

    out_path = OUT_C / f"nb_candidates_{STAGE}.2026-12-26.parquet"
    pl.DataFrame(top).write_parquet(out_path, compression="zstd")
    p(f"  wrote {out_path.name} ({len(top):,} rows, {out_path.stat().st_size/1e6:.1f} MB)")

    # --- Expansion JSON (per-class top EXP_PER_CLASS with ct_pct across all CTs) ---
    p(f"\n  Building expansion JSON for {STAGE}...")
    classes = sorted(a['major_class'].unique())
    # For ct_pct: mean_cpm / max(canonical mean_cpm), but we only have mean_fpc here
    # Use mean_fragments_per_cell as the proxy (matches v1.2 adol/fetal expansion scheme)
    key_col = 'mean_fragments_per_cell' if 'mean_fragments_per_cell' in a.columns else 'mean_fpc'
    # Build pivot: peak_idx x class, value = key_col
    piv = a.pivot_table(index='peak_idx', columns='major_class', values=key_col, fill_value=0.0)
    # Max among evaluable classes per peak (across all classes, since stages have few canonical)
    max_per_peak = piv.max(axis=1).replace(0, np.nan)
    pct_mat = (100.0 * piv.div(max_per_peak, axis=0)).fillna(0.0).clip(upper=100.0)

    exp_payload = {}
    for cls in classes:
        sub = top[top['major_class'] == cls].head(EXP_PER_CLASS).copy()
        if len(sub) == 0:
            continue
        rows = []
        for _, r in sub.iterrows():
            pk = int(r['peak_idx'])
            # ct_pct row for this peak
            if pk in pct_mat.index:
                pct_row = pct_mat.loc[pk]
                cts = {c: float(pct_row[c]) for c in pct_row.index}
            else:
                cts = {c: 0.0 for c in classes}
            # strength_wn per class
            strength_row = piv.loc[pk] if pk in piv.index else pd.Series(0.0, index=classes)
            strengths = {c: float(strength_row[c]) for c in classes}
            rows.append({
                "peak_idx": pk,
                "chrom": r['chrom'],
                "start": int(r['start']),
                "end": int(r['end']),
                "nearest_gene": r.get('nearest_gene', '') or '',
                "log2FC": float(r['log2FC_v2_cpm']),
                "strength": float(r['strength_wn_v2']),
                "det": float(r['patient_detection_rate']),
                "aav_score": float(r['aav_score_v2']),
                "rank": int(r['rank']),
                "ct_pct": cts,
                "ct_strength": strengths,
                "single_donor_leakage_risk": bool(r.get('single_donor_leakage_risk', False)),
            })
        exp_payload[cls] = rows
    out_json = OUT_E / f"expansion_{STAGE}_v2_2026-12-27.json.gz"
    with gzip.open(out_json, 'wt') as f:
        json.dump(exp_payload, f)
    p(f"  wrote {out_json.name} ({out_json.stat().st_size/1e6:.1f} MB; {sum(len(v) for v in exp_payload.values())} rows)")

    # Summary
    p(f"\n  Per-class summary ({STAGE}):")
    for cls in classes:
        s = top[top['major_class'] == cls]
        leak = bool(s['single_donor_leakage_risk'].iloc[0]) if len(s) else False
        marker = " ⚠" if leak else ""
        n_eval = int(a[a['major_class'] == cls]['n_eval_donors'].iloc[0]) if len(a[a['major_class'] == cls]) else 0
        p(f"    {cls:<18}{marker} n_eval={n_eval:>3}  top_n={len(s):>4}")

p(f"\nDONE in {time.time()-t0:.1f}s")
