"""v1.3 Option B expansion builders for Adolescent + Fetal (plus ct_pct patcher
for the adult expansion so all three viewers use identical schema).

Mirrors build_expansion_v13_adult_2026-12-26.py but:
  - Reads nb_scored_{adolescent,fetal}_v13_2026-12-26.parquet
  - Filters pseudobulk donors by stage (via master_donors)
  - Also writes a `ct_pct` array per peak-row (% of dominant canonical cell type
    from mean_cpm) so the viewer's left panel works identically to adult.
  - For adult: reads the existing expansion JSON, computes ct_pct from the adult
    scored parquet (mean_cpm / max(canonical mean_cpm)), and writes it back.

Outputs (overwriting dated files):
  expansion_adolescent_v2_2026-12-26.json.gz  (adol, Option B)
  expansion_fetal_v2_2026-12-26.json.gz       (fetal, Option B)
  expansion_adult_v2_2026-12-26.json.gz       (adult, + ct_pct injected)
"""
import polars as pl
import pandas as pd
import numpy as np
import json, gzip, time
from pathlib import Path

DESKTOP = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
V3 = DESKTOP / "scoring_v3_rescore_2026-12-26"
PSEUDOBULK = V3 / "parquets" / "nb_donor_pseudobulk_v13_2026-12-26.parquet"
PEAK_META = V3 / "metadata" / "peak_metadata_v13_2026-12-26.parquet"
MASTER_TSV = DESKTOP / "metadata" / "nb_atlas_master_donors.tsv"
OUT_DIR = V3 / "expansion"

CANONICAL_CLASSES = {"Astrocyte", "Dopaminergic", "Endothelial", "Excitatory",
                     "Inhibitory", "Microglia", "Oligodendrocyte", "OPC"}

t0 = time.time()
def p(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)


def pb_to_master_donor(study_id, donor_id):
    if study_id == 'zen-19-aerts-pd-cc' and donor_id.endswith('_CC'): return donor_id[:-3]
    if study_id == 'zen-19-aerts-pd-sn' and donor_id.endswith('_SN'): return donor_id[:-3]
    return donor_id


p("Loading master donors stage lookup...")
master = pd.read_csv(MASTER_TSV, sep='\t', dtype=str)
master_main = master[(master['track'] == 'main') & (master['included'] == 'YES')]
stage_lookup = dict(zip(zip(master_main['cohort_slug'], master_main['donor_id']),
                        master_main['stage']))

p("Building inventory...")
inv = (pl.scan_parquet(PSEUDOBULK)
       .group_by(["donor_id", "major_class", "study_id"])
       .agg(pl.col("n_cells_total").max().alias("n_cells"))
       .collect(engine="streaming")
       .to_pandas())
inv['evaluable'] = inv['n_cells'] >= 50
inv['_master_did'] = inv.apply(lambda r: pb_to_master_donor(r['study_id'], r['donor_id']), axis=1)
inv['_stage'] = inv.apply(lambda r: stage_lookup.get((r['study_id'], r['_master_did'])), axis=1)

p("Loading peak_metadata...")
pm = pl.read_parquet(PEAK_META).to_pandas()


def build_stage(stage):
    p(f"\n--- {stage} ---")
    scored_path = V3 / "parquets" / f"nb_scored_{stage}_v13_2026-12-26.parquet"
    top_path = V3 / "candidates" / f"nb_candidates_{stage}.2026-12-26.parquet"
    atlas = pl.read_parquet(scored_path).to_pandas()
    top = pl.read_parquet(top_path).to_pandas()
    top = top[top['major_class'] != 'Unclassified']
    p(f"  scored rows: {len(atlas):,}  top: {len(top):,}")

    # Restrict to stage donors
    stage_rows = inv[inv['_stage'] == stage]
    allowed_pairs = set(zip(stage_rows['study_id'], stage_rows['donor_id']))
    stage_cohorts = set(stage_rows['study_id'])
    inv_stage_eval = stage_rows[stage_rows['evaluable']]
    class_cohort_n = inv_stage_eval.groupby(['major_class', 'study_id'])['donor_id'].nunique().to_dict()
    p(f"  stage donors: {len(allowed_pairs)}, cohorts: {len(stage_cohorts)}")

    # Class list = sorted classes present
    classes = sorted(atlas['major_class'].unique().tolist())
    if 'Unclassified' in classes:
        classes.remove('Unclassified')
    exp_ct_list = classes
    p(f"  exp_ct_list: {exp_ct_list}")

    # Per-peak × per-class strength (strength_wn_v2 from scored)
    all_top_peaks = set(top['peak_idx'].astype(int).tolist())
    atlas_sub = atlas[atlas['peak_idx'].isin(all_top_peaks)].copy()
    atlas_sub = atlas_sub[['peak_idx', 'major_class', 'strength_wn_v2', 'mean_cpm']].merge(
        pm[['peak_idx', 'peak_id']], on='peak_idx', how='left')

    # Strength pivot
    pv_str = atlas_sub.pivot_table(index='peak_idx', columns='major_class',
                                    values='strength_wn_v2', fill_value=0.0)
    for c in exp_ct_list:
        if c not in pv_str.columns:
            pv_str[c] = 0.0
    pv_str = pv_str[exp_ct_list]

    # ct_pct: 100 * mean_cpm / max(canonical mean_cpm per peak)
    pv_cpm = atlas_sub.pivot_table(index='peak_idx', columns='major_class',
                                    values='mean_cpm', fill_value=0.0)
    for c in exp_ct_list:
        if c not in pv_cpm.columns:
            pv_cpm[c] = 0.0
    pv_cpm = pv_cpm[exp_ct_list]
    canon_present = [c for c in exp_ct_list if c in CANONICAL_CLASSES]
    if canon_present:
        max_canon = pv_cpm[canon_present].max(axis=1).replace(0, np.nan)
    else:
        max_canon = pv_cpm.max(axis=1).replace(0, np.nan)
    pv_pct = (100.0 * pv_cpm.div(max_canon, axis=0)).fillna(0.0).clip(upper=100.0)

    peak_id_map = atlas_sub.drop_duplicates('peak_idx').set_index('peak_idx')['peak_id'].to_dict()

    # Build per-class expansion data
    expansion_data = {}
    allowed_df = pl.DataFrame({
        'study_id': [pp[0] for pp in allowed_pairs],
        'donor_id': [pp[1] for pp in allowed_pairs]
    }).lazy()
    for cls in classes:
        t_cls = time.time()
        pks = set(top[top['major_class'] == cls]['peak_idx'].astype(int).tolist())
        if not pks:
            continue
        pb = (pl.scan_parquet(PSEUDOBULK)
              .filter(pl.col("major_class") == cls)
              .filter(pl.col("peak_idx").is_in(list(pks)))
              .filter(pl.col("study_id").is_in(list(stage_cohorts)))
              .filter(pl.col("n_cells_access") >= 1)
              .join(allowed_df, on=['study_id', 'donor_id'], how='semi')
              .select(["donor_id", "study_id", "peak_idx", "n_cells_access", "n_cells_total", "frag_sum"])
              .collect(engine="streaming"))
        pb_pd = pb.to_pandas()
        pb_pd['frag_per_cell'] = pb_pd['frag_sum'] / pb_pd['n_cells_total'].replace(0, np.nan)
        cohort_agg = (pb_pd.groupby(['peak_idx', 'study_id'])
                           .agg(d=('donor_id', 'nunique'), s=('frag_per_cell', 'mean'))
                           .reset_index())

        expansion_data[cls] = {}
        for pk_idx in sorted(pks):
            pk_id = peak_id_map.get(pk_idx)
            if not pk_id:
                continue
            ct_arr = pv_str.loc[pk_idx].values.tolist() if pk_idx in pv_str.index else [0.0] * len(exp_ct_list)
            ct_arr = [round(float(v), 4) for v in ct_arr]
            pct_arr = pv_pct.loc[pk_idx].values.tolist() if pk_idx in pv_pct.index else [0.0] * len(exp_ct_list)
            pct_arr = [round(float(v), 1) for v in pct_arr]
            coh = {}
            sub = cohort_agg[cohort_agg['peak_idx'] == pk_idx]
            for _, r in sub.iterrows():
                cohort = r['study_id']
                n_eval = class_cohort_n.get((cls, cohort), 0)
                if n_eval == 0:
                    continue
                coh[cohort] = {
                    "d": int(r['d']),
                    "n": int(n_eval),
                    "s": round(float(r['s']) if pd.notna(r['s']) else 0.0, 4),
                }
            expansion_data[cls][pk_id] = {"ct": ct_arr, "coh": coh, "ct_pct": pct_arr}
        p(f"    {cls}: {len(expansion_data[cls])} peaks, {time.time()-t_cls:.1f}s")

    out_path = OUT_DIR / f"expansion_{stage}_v2_2026-12-26.json.gz"
    with gzip.open(out_path, 'wt') as f:
        json.dump({"exp_ct_list": exp_ct_list, "data": expansion_data}, f, separators=(",", ":"))
    p(f"  wrote {out_path.name} ({out_path.stat().st_size/1e6:.1f} MB)")


# --- Adult: just re-inject ct_pct from scored into existing expansion JSON ---
def patch_adult_ct_pct():
    p(f"\n--- adult ct_pct patch ---")
    exp_path = OUT_DIR / "expansion_adult_v2_2026-12-26.json.gz"
    scored_path = V3 / "parquets" / "nb_scored_adult_v13_2026-12-26.parquet"
    with gzip.open(exp_path) as f:
        exp = json.load(f)
    exp_ct_list = exp['exp_ct_list']
    data = exp['data']
    p(f"  loaded adult expansion: {len(data)} classes")

    # Build mean_cpm pivot restricted to peaks in expansion
    all_peak_ids = set()
    for cls, rows in data.items():
        all_peak_ids.update(rows.keys())
    # peak_id → peak_idx
    pm_map = pm.set_index('peak_id')['peak_idx'].to_dict()
    needed_idx = {pm_map.get(pk) for pk in all_peak_ids if pm_map.get(pk) is not None}
    atlas = pl.read_parquet(scored_path, columns=['peak_idx', 'major_class', 'mean_cpm']).to_pandas()
    atlas = atlas[atlas['peak_idx'].isin(needed_idx)]
    pv_cpm = atlas.pivot_table(index='peak_idx', columns='major_class',
                                values='mean_cpm', fill_value=0.0)
    for c in exp_ct_list:
        if c not in pv_cpm.columns:
            pv_cpm[c] = 0.0
    pv_cpm = pv_cpm[exp_ct_list]
    canon_present = [c for c in exp_ct_list if c in CANONICAL_CLASSES]
    max_canon = pv_cpm[canon_present].max(axis=1).replace(0, np.nan)
    pv_pct = (100.0 * pv_cpm.div(max_canon, axis=0)).fillna(0.0).clip(upper=100.0)

    # Reverse peak_id → peak_idx map from pm
    pid_to_idx = pm_map
    # Inject ct_pct
    n_updated = 0
    for cls, rows in data.items():
        for pk_id, row in rows.items():
            pk_idx = pid_to_idx.get(pk_id)
            if pk_idx is None or pk_idx not in pv_pct.index:
                row['ct_pct'] = [0.0] * len(exp_ct_list)
                continue
            pct_row = pv_pct.loc[pk_idx]
            row['ct_pct'] = [round(float(pct_row[c]), 1) for c in exp_ct_list]
            n_updated += 1
    p(f"  injected ct_pct into {n_updated:,} rows")

    with gzip.open(exp_path, 'wt') as f:
        json.dump({"exp_ct_list": exp_ct_list, "data": data}, f, separators=(",", ":"))
    p(f"  overwrote {exp_path.name} ({exp_path.stat().st_size/1e6:.1f} MB)")


for stage in ["adolescent", "fetal"]:
    build_stage(stage)

patch_adult_ct_pct()

p(f"\nDONE in {time.time()-t0:.1f}s")
