"""v1.3 adult expansion builder (2026-12-26).

Inputs:
  - v1.3 scored adult parquet
  - v1.3 candidates adult parquet
  - v1.3 spliced master pseudobulk
  - v1.3 peak_metadata (1.66M union)
  - master_donors.tsv (stage lookup)

Output:
  - expansion_adult_v2_2026-12-26.json.gz

Schema identical to v1.2 so build_html_simple sees it unchanged.
Inventory rebuilt on-the-fly from v1.3 pseudobulk (handles new Aerts _SN/_CC suffixed donors).
"""
import polars as pl
import pandas as pd
import numpy as np
from pathlib import Path
import json, gzip, time

DESKTOP = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
V3 = DESKTOP / "scoring_v3_rescore_2026-12-26"
SCORED = V3 / "parquets" / "nb_scored_adult_v13_2026-12-26.parquet"
TOP1000 = V3 / "candidates" / "nb_candidates_adult.2026-12-26.parquet"
PSEUDOBULK = V3 / "parquets" / "nb_donor_pseudobulk_v13_2026-12-26.parquet"
PEAK_META = V3 / "metadata" / "peak_metadata_v13_2026-12-26.parquet"
MASTER_TSV = DESKTOP / "metadata" / "nb_atlas_master_donors.tsv"
OUT_DIR = V3 / "expansion"
OUT_DIR.mkdir(parents=True, exist_ok=True)

t0 = time.time()
def p(m): print(f"[{time.time()-t0:>5.0f}s] {m}", flush=True)

def pb_to_master_donor(study_id, donor_id):
    if study_id == 'zen-19-aerts-pd-cc' and donor_id.endswith('_CC'): return donor_id[:-3]
    if study_id == 'zen-19-aerts-pd-sn' and donor_id.endswith('_SN'): return donor_id[:-3]
    return donor_id

p("Loading master donors stage lookup...")
master = pd.read_csv(MASTER_TSV, sep='\t', dtype=str)
master_main = master[(master['track']=='main') & (master['included']=='YES')]
stage_lookup = dict(zip(zip(master_main['cohort_slug'], master_main['donor_id']), master_main['stage']))
p(f"  master_main rows: {len(master_main):,}")

p("Building inventory from v1.3 pseudobulk (on-the-fly)...")
inv = (
    pl.scan_parquet(PSEUDOBULK)
    .group_by(["donor_id","major_class","study_id"])
    .agg(pl.col("n_cells_total").max().alias("n_cells"))
    .collect(engine="streaming")
    .to_pandas()
)
inv['evaluable'] = inv['n_cells'] >= 50
inv['_master_did'] = inv.apply(lambda r: pb_to_master_donor(r['study_id'], r['donor_id']), axis=1)
inv['_stage'] = inv.apply(lambda r: stage_lookup.get((r['study_id'], r['_master_did'])), axis=1)
p(f"  inventory: {len(inv):,}, evaluable: {int(inv['evaluable'].sum()):,}")

p("Loading peak_metadata + scored + top1000...")
pm = pl.read_parquet(PEAK_META).to_pandas()
atlas = pl.read_parquet(SCORED).to_pandas()
top = pl.read_parquet(TOP1000).to_pandas()
# Skip Unclassified in the expansion panel per viewer convention
top = top[top['major_class'] != 'Unclassified']
p(f"  scored rows: {len(atlas):,}, top candidates: {len(top):,}")

# Restrict to adult donors
stage_rows = inv[inv['_stage']=='adult']
allowed_pairs = set(zip(stage_rows['study_id'], stage_rows['donor_id']))
allowed_df_lazy = pl.DataFrame({
    'study_id': [p_[0] for p_ in allowed_pairs],
    'donor_id': [p_[1] for p_ in allowed_pairs]
}).lazy()
stage_cohorts = set(stage_rows['study_id'])
p(f"  allowed donor pairs: {len(allowed_pairs):,}, cohorts: {len(stage_cohorts)}")

inv_stage_eval = stage_rows[stage_rows['evaluable']]
class_cohort_n = inv_stage_eval.groupby(['major_class','study_id'])['donor_id'].nunique().to_dict()

classes = sorted(atlas['major_class'].unique().tolist())
exp_ct_list = sorted(classes)
p(f"  classes ({len(classes)}): {classes}")

class_top = {}
all_top_peaks = set()
for cls in classes:
    s = top[top['major_class']==cls]
    if len(s) == 0: continue
    pks = set(s['peak_idx'].astype(int).tolist())
    class_top[cls] = pks
    all_top_peaks.update(pks)
p(f"  total unique top peaks: {len(all_top_peaks):,}")

# Build per-peak × per-class strength (strength_wn_v2 from scored)
atlas_sub = atlas[atlas['peak_idx'].isin(all_top_peaks)].copy()
atlas_sub = atlas_sub[['peak_idx','major_class','strength_wn_v2']].merge(pm[['peak_idx','peak_id']], on='peak_idx', how='left')
pv = atlas_sub.pivot_table(index='peak_idx', columns='major_class', values='strength_wn_v2', fill_value=0.0)
for c in exp_ct_list:
    if c not in pv.columns: pv[c] = 0.0
pv = pv[exp_ct_list]
peak_id_map = atlas_sub.drop_duplicates('peak_idx').set_index('peak_idx')['peak_id'].to_dict()
p(f"  pivot shape: {pv.shape}")

expansion_data = {}
for cls in classes:
    if cls not in class_top: continue
    t_cls = time.time()
    peaks_for_cls = sorted(class_top[cls])
    pb = (pl.scan_parquet(PSEUDOBULK)
            .filter(pl.col("major_class") == cls)
            .filter(pl.col("peak_idx").is_in(peaks_for_cls))
            .filter(pl.col("study_id").is_in(list(stage_cohorts)))
            .filter(pl.col("n_cells_access") >= 1)
            .join(allowed_df_lazy, on=['study_id','donor_id'], how='semi')
            .select(["donor_id","study_id","peak_idx","n_cells_access","n_cells_total","frag_sum"])
            .collect(engine="streaming"))
    pb_pd = pb.to_pandas()
    pb_pd['frag_per_cell'] = pb_pd['frag_sum'] / pb_pd['n_cells_total'].replace(0, np.nan)
    cohort_agg = (pb_pd.groupby(['peak_idx','study_id'])
                       .agg(d=('donor_id','nunique'), s=('frag_per_cell','mean'))
                       .reset_index())
    expansion_data[cls] = {}
    for pk_idx in peaks_for_cls:
        pk_id = peak_id_map.get(pk_idx)
        if not pk_id: continue
        ct_arr = pv.loc[pk_idx].values.tolist() if pk_idx in pv.index else [0.0]*len(exp_ct_list)
        ct_arr = [round(float(v), 4) for v in ct_arr]
        coh = {}
        sub = cohort_agg[cohort_agg['peak_idx']==pk_idx]
        for _, r in sub.iterrows():
            cohort = r['study_id']
            n_eval = class_cohort_n.get((cls, cohort), 0)
            if n_eval == 0: continue
            coh[cohort] = {
                "d": int(r['d']),
                "n": int(n_eval),
                "s": round(float(r['s']) if pd.notna(r['s']) else 0.0, 4),
            }
        expansion_data[cls][pk_id] = {"ct": ct_arr, "coh": coh}
    p(f"    {cls} done in {time.time()-t_cls:.1f}s  (peaks={len(peaks_for_cls)})")

out_path = OUT_DIR / "expansion_adult_v2_2026-12-26.json.gz"
with gzip.open(out_path, 'wt') as f:
    json.dump({"exp_ct_list": exp_ct_list, "data": expansion_data}, f, separators=(",",":"))
p(f"\nwrote {out_path.name} ({out_path.stat().st_size/1e6:.1f} MB) in {time.time()-t0:.1f}s")
