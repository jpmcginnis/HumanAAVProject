"""Simple HTML builder for v1.3 (2026-12-26):
Start from the rendered 12-24 HTML (which already has the v2 scoring text and layout),
swap STAGE_DATA JSON only, bump v1.1 → v1.2, update date strings.
"""
import re, json, gzip, time
import polars as pl, pandas as pd
from pathlib import Path

DESKTOP = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas")
BASE = DESKTOP / "scoring_v2_rescore_2026-12-25/top-1000.2026-12-25.html"
OUT_DIR = DESKTOP / "scoring_v3_rescore_2026-12-26"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT = OUT_DIR / "top-1000.2026-12-29.html"

RESCORE = DESKTOP / "scoring_v3_rescore_2026-12-26"
STAGES = {
    "adult": {
        "label": "Adult", "donors": 433, "cohorts": 21, "cells": 3_608_400,
        "top1000": RESCORE / "candidates/nb_candidates_adult.2026-12-26.parquet",
        "expansion": RESCORE / "expansion/expansion_adult_v2_2026-12-26.json.gz",
        "ct_list": ["Astrocyte","Endothelial","Excitatory","Inhibitory","Microglia","Oligodendrocyte","OPC",
                    "T_cell","B_cell","Cerebellar_granule","Cholinergic","Dopaminergic","Ependymal","Immature_neuron","Immune_other","Mural","Noradrenergic","Serotonergic",
                    "combo_PanNeuronal","combo_Myelination","combo_PanMacroglia","combo_PanMyeloid","combo_Neurovasc"],
        "combo_top1000": RESCORE / "candidates/nb_candidates_adult_combos.2026-12-29.parquet",
        # Supplementary Cerebellar Granule (n=10 adult donors, 2 cohorts, 40,851 nuclei).
        # Scored against the full 10-class main-atlas comparator pool (including cortical Excitatory),
        # same schema as nb_candidates_adult.*.parquet. Expansion ct/ct_pct pulled from main scored_adult
        # so the per-cell-type panel shows the same peaks' openness across the 20 main adult classes.
        "cerebellar_granule_top1000": RESCORE / "candidates/nb_candidates_adult_cerebellar_granule.2026-12-29.parquet",
    },
    "adolescent": {
        "label": "Adolescent", "donors": 12, "cohorts": 5, "cells": 104_114,
        "top1000": RESCORE / "candidates/nb_candidates_adolescent.2026-12-26.parquet",
        "expansion": RESCORE / "expansion/expansion_adolescent_v2_2026-12-26.json.gz",
        "ct_list": ["Astrocyte","Endothelial","Excitatory","Inhibitory","Microglia","Oligodendrocyte","OPC"],
    },
    "fetal": {
        "label": "Fetal (PCW10-20)", "donors": 20, "cohorts": 1, "cells": 83_912,
        "top1000": RESCORE / "candidates/nb_candidates_fetal.2026-12-26.parquet",
        "expansion": RESCORE / "expansion/expansion_fetal_v2_2026-12-26.json.gz",
        "ct_list": ["Excitatory","Inhibitory","Astrocyte","OPC","Progenitor","Immature_neuron","Mural"],
    },
}

DISPLAY_LABEL = {
    "Astrocyte":"Astrocyte","B_cell":"B cell","Cholinergic":"Cholinergic","Dopaminergic":"Dopaminergic",
    "Endothelial":"Endothelial","Ependymal":"Ependymal","Excitatory":"Excitatory neuron",
    "Immature_neuron":"Immature neuron","Immune_other":"Immune (other)","Inhibitory":"Inhibitory neuron",
    "Microglia":"Microglia","Mural":"Mural","Neuron_other":"Neuron (other)","Noradrenergic":"Noradrenergic",
    "OPC":"OPC","Oligodendrocyte":"Oligodendrocyte","Progenitor":"Progenitor","Serotonergic":"Serotonergic","T_cell":"T cell",
    # Combos (adult only — rendered in italic at the UI)
    "combo_PanNeuronal":"<i>Pan-neuronal (Exc+Inh)</i>",
    "combo_Myelination":"<i>Myelination (Oligo+OPC)</i>",
    "combo_PanMacroglia":"<i>Pan-glia (Astro+Oligo+OPC)</i>",
    "combo_PanMyeloid":"<i>Pan-myeloid (Micro+Immune)</i>",
    "combo_Neurovasc":"<i>Neurovascular/BBB (Endo+Mural)</i>",
    "Cerebellar_granule":"Cerebellar granule",
}
COMBO_CLASSES = ["combo_PanNeuronal","combo_Myelination","combo_PanMacroglia","combo_PanMyeloid","combo_Neurovasc"]
COMBO_GROUPS = {
    "combo_PanNeuronal": ["Excitatory","Inhibitory"],
    "combo_Myelination": ["Oligodendrocyte","OPC"],
    "combo_PanMacroglia": ["Astrocyte","Oligodendrocyte","OPC"],
    "combo_PanMyeloid": ["Microglia","Immune_other"],
    "combo_Neurovasc": ["Endothelial","Mural"],
}
CANONICAL_CLASSES = {"Astrocyte","Dopaminergic","Endothelial","Excitatory",
                     "Inhibitory","Microglia","Oligodendrocyte","OPC"}

def _alias_v2_columns(df):
    """Coalesce (<col>_v2 ← <col>) so every df carries the _v2 names the row formatter expects.
    Prevents pd.concat from injecting NaN on rows that originated in a df missing the _v2 column.
    """
    for base in ("spec_pct", "strength_pct", "aav_score"):
        v2 = f"{base}_v2"
        if base in df.columns and v2 not in df.columns:
            df[v2] = df[base]
        elif base in df.columns and v2 in df.columns:
            df[v2] = df[v2].fillna(df[base])
    # log2FC_v2: fall back to log2FC_v2_cpm when missing (top uses log2FC_v2_cpm directly)
    if "log2FC_v2" not in df.columns and "log2FC_v2_cpm" in df.columns:
        df["log2FC_v2"] = df["log2FC_v2_cpm"]
    # n_donors_detect / n_eval_donors (top uses n_donors_detected / n_donors_in_class)
    if "n_donors_detect" not in df.columns and "n_donors_detected" in df.columns:
        df["n_donors_detect"] = df["n_donors_detected"]
    if "n_eval_donors" not in df.columns and "n_donors_in_class" in df.columns:
        df["n_eval_donors"] = df["n_donors_in_class"]
    # strength_wn_v2 fallback to strength_frags_per_cell_wn
    if "strength_wn_v2" not in df.columns and "strength_frags_per_cell_wn" in df.columns:
        df["strength_wn_v2"] = df["strength_frags_per_cell_wn"]
    # locus_gene fallback to nearest_gene (nb_candidates_adult.parquet doesn't carry locus_gene)
    if "locus_gene" not in df.columns and "nearest_gene" in df.columns:
        df["locus_gene"] = df["nearest_gene"]
    elif "locus_gene" in df.columns and "nearest_gene" in df.columns:
        df["locus_gene"] = df["locus_gene"].fillna(df["nearest_gene"])
    return df


t0 = time.time()
STAGE_DATA = {}
for stage, cfg in STAGES.items():
    print(f"--- {stage} ---", flush=True)
    top = pl.read_parquet(cfg["top1000"]).to_pandas()
    top = top[top["major_class"] != "Unclassified"]
    top = _alias_v2_columns(top)
    # Load + append combo candidates if present
    if "combo_top1000" in cfg and Path(cfg["combo_top1000"]).exists():
        combos_df = pl.read_parquet(cfg["combo_top1000"]).to_pandas()
        combos_df = _alias_v2_columns(combos_df)
        # ASSERTION: new combos must have real non-zero scores (fail loud if upstream regressed)
        for combo_cls in combos_df['major_class'].unique():
            sub = combos_df[combos_df['major_class']==combo_cls]
            for col in ['aav_score_v2','spec_pct_v2','strength_pct_v2']:
                assert (sub[col] > 0).all(), f"regression: {combo_cls} has zero {col} rows"
        # Fill n_det/n_eval defaults for combos (filled later from scored_adult per-class)
        for c in ["n_donors_detect","n_eval_donors","paper_top3_in_locus"]:
            if c not in combos_df.columns: combos_df[c] = 0
        top = pd.concat([top, combos_df], ignore_index=True, sort=False)

    # Overlay real per-class n_eval_donors from scored_adult onto top rows
    # (adult top parquet has n_donors_in_class column but it's all NaN — real value is in scored_adult)
    if stage == "adult":
        sc_ne = pl.scan_parquet(
            str(DESKTOP/"scoring_v3_rescore_2026-12-26/parquets/nb_scored_adult_v13_2026-12-26.parquet")
        ).select(["major_class","n_eval_donors"]).group_by("major_class").agg(pl.col("n_eval_donors").max()).collect().to_pandas()
        n_eval_by_cls_global = dict(zip(sc_ne["major_class"], sc_ne["n_eval_donors"]))
        for cls, ne in n_eval_by_cls_global.items():
            mask = (top["major_class"] == cls) & (top["n_eval_donors"].isna() | (top["n_eval_donors"] == 0))
            if mask.any():
                top.loc[mask, "n_eval_donors"] = int(ne)

    # ------- Supplementary Cerebellar Granule (n=10 adult donors, 2 cohorts, 40,851 nuclei) -------
    # Scored against the full 10-class main-atlas comparator pool, same schema as nb_candidates_adult.
    if "cerebellar_granule_top1000" in cfg and Path(cfg["cerebellar_granule_top1000"]).exists():
        gran_df = pl.read_parquet(str(cfg["cerebellar_granule_top1000"])).to_pandas()
        gran_df = _alias_v2_columns(gran_df)
        # Already top-1000 and filtered by builder; assert expected invariants
        assert (gran_df["major_class"] == "Cerebellar_granule").all(), "unexpected major_class in Granule parquet"
        assert (gran_df["aav_score_v2"] > 0).all(), "Granule has zero aav_score_v2 rows"
        assert (gran_df["strength_pct_v2"] > 0).all(), "Granule has zero strength_pct_v2 rows"
        assert (gran_df["spec_pct_v2"] > 0).all(), "Granule has zero spec_pct_v2 rows"
        assert len(gran_df) == 1000, f"Granule has {len(gran_df)} rows, expected 1000"
        top = pd.concat([top, gran_df], ignore_index=True, sort=False)
        print(f"  Cerebellar_granule        {len(gran_df)} rows (supplementary)", flush=True)
    with gzip.open(cfg["expansion"]) as f:
        exp = json.load(f)
    tabs = {}
    # For combos, pull per-class n_eval, n_det, strength from scored AND inject into expansion
    combo_peak_meta = {}
    if stage == "adult":
        # ------- Add Cerebellar_granule row to expansion bars (adult only) -------
        # Batch lookup: for every peak_id used in any tab expansion entry OR any top-row,
        # pull Granule strength+cpm from the full cerebellar scored parquet.
        CEREB_SCORED = Path("/private/tmp/claude-501/s/233946088691/scratchpad/cerebellum/nb_scored_cerebellar_subclass_v13_2026-12-29.parquet")
        if CEREB_SCORED.exists():
            all_pids = set()
            for cd in exp["data"].values():
                all_pids.update(cd.keys())
            all_pids.update(top["peak_id"].dropna().tolist())
            pm_all = pl.read_parquet(DESKTOP/"scoring_v3_rescore_2026-12-26/metadata/peak_metadata_v13_2026-12-26.parquet").select(["peak_idx","peak_id"]).filter(pl.col("peak_id").is_in(list(all_pids))).to_pandas()
            idx2id_all = dict(zip(pm_all["peak_idx"], pm_all["peak_id"]))
            # Granule strength + cpm per peak
            gran_sc = pl.scan_parquet(str(CEREB_SCORED)).filter(
                (pl.col("major_class")=="Granule") &
                (pl.col("peak_idx").is_in(pm_all["peak_idx"].tolist()))
            ).select(["peak_idx","strength_wn_v2","mean_cpm"]).collect()
            gran_str_by_pid = {idx2id_all.get(r["peak_idx"]): float(r["strength_wn_v2"]) for r in gran_sc.iter_rows(named=True) if idx2id_all.get(r["peak_idx"])}
            gran_cpm_by_pid = {idx2id_all.get(r["peak_idx"]): float(r["mean_cpm"]) for r in gran_sc.iter_rows(named=True) if idx2id_all.get(r["peak_idx"])}
            # Canonical mean_cpm per peak (for ct_pct denominator)
            sc_canon = pl.scan_parquet(
                str(DESKTOP/"scoring_v3_rescore_2026-12-26/parquets/nb_scored_adult_v13_2026-12-26.parquet")
            ).filter(
                (pl.col("peak_type")=="distal") &
                (pl.col("peak_idx").is_in(pm_all["peak_idx"].tolist())) &
                (pl.col("major_class").is_in(list(CANONICAL_CLASSES)))
            ).select(["peak_idx","major_class","mean_cpm"]).collect()
            max_canon_cpm_by_pid = {}
            for r in sc_canon.iter_rows(named=True):
                pid = idx2id_all.get(r["peak_idx"])
                if pid is None: continue
                c = float(r["mean_cpm"])
                if c > max_canon_cpm_by_pid.get(pid, 0.0):
                    max_canon_cpm_by_pid[pid] = c
            # Insert "Cerebellar_granule" alphabetically (by display label) into EXP_CT_LIST
            # Current exp_ct_list is alphabetical by display name, so insert after B_cell ("B cell" < "Cerebellar granule" < "Cholinergic")
            if "Cerebellar_granule" not in exp["exp_ct_list"]:
                insert_idx = exp["exp_ct_list"].index("B_cell") + 1 if "B_cell" in exp["exp_ct_list"] else len(exp["exp_ct_list"])
                exp["exp_ct_list"].insert(insert_idx, "Cerebellar_granule")
            else:
                insert_idx = exp["exp_ct_list"].index("Cerebellar_granule")
            # Insert Granule value into every existing expansion entry's ct and ct_pct arrays at that position
            for cls, cls_data in exp["data"].items():
                for pid, entry in cls_data.items():
                    gs = gran_str_by_pid.get(pid, 0.0)
                    gc = gran_cpm_by_pid.get(pid, 0.0)
                    mc = max_canon_cpm_by_pid.get(pid, 0.0)
                    g_pct = min(100.0, 100.0 * gc / mc) if mc > 0 else 0.0
                    ct_list_new = list(entry.get("ct", []))
                    ct_pct_list_new = list(entry.get("ct_pct", []))
                    ct_list_new.insert(insert_idx, round(gs, 4))
                    ct_pct_list_new.insert(insert_idx, round(g_pct, 1))
                    entry["ct"] = ct_list_new
                    entry["ct_pct"] = ct_pct_list_new

            # ------- Unified denominator rule for non-canonical single-class tabs -------
            # For tabs whose target class is NOT canonical (T_cell, B_cell, Mural, Serotonergic, etc.),
            # use max(tab_class_cpm, max_canonical_cpm) as 100% reference so the tab's own class sits at
            # 100% and canonical background bars show their true tiny percentage.
            # Canonical tabs (Astrocyte, etc.) and combo tabs keep max_canonical unchanged.
            # (Cerebellar_granule tab is handled separately below when its expansion is built.)
            NON_CANONICAL_TABS = [c for c in cfg["ct_list"]
                                  if not c.startswith("combo_") and c not in CANONICAL_CLASSES and c != "Cerebellar_granule"]
            nc_peak_ids = set()
            for tab in NON_CANONICAL_TABS:
                if tab in exp["data"]:
                    nc_peak_ids.update(exp["data"][tab].keys())
            if nc_peak_ids:
                pm_nc = pl.read_parquet(DESKTOP/"scoring_v3_rescore_2026-12-26/metadata/peak_metadata_v13_2026-12-26.parquet").select(["peak_idx","peak_id"]).filter(pl.col("peak_id").is_in(list(nc_peak_ids))).to_pandas()
                idx2id_nc = dict(zip(pm_nc["peak_idx"], pm_nc["peak_id"]))
                sc_nc = pl.scan_parquet(
                    str(DESKTOP/"scoring_v3_rescore_2026-12-26/parquets/nb_scored_adult_v13_2026-12-26.parquet")
                ).filter(
                    (pl.col("peak_type")=="distal") &
                    (pl.col("peak_idx").is_in(pm_nc["peak_idx"].tolist()))
                ).select(["peak_idx","major_class","mean_cpm"]).collect()
                per_peak_all_cpms = {}
                for row in sc_nc.iter_rows(named=True):
                    pid = idx2id_nc.get(row["peak_idx"])
                    if pid:
                        per_peak_all_cpms.setdefault(pid, {})[row["major_class"]] = float(row["mean_cpm"])
                # Seed Cerebellar_granule cpm per peak so it appears in the 21-class ct_pct array
                for pid in nc_peak_ids:
                    if pid in gran_cpm_by_pid:
                        per_peak_all_cpms.setdefault(pid, {})["Cerebellar_granule"] = gran_cpm_by_pid[pid]
                # Rebuild ct_pct for each non-canonical tab entry with unified denominator
                for tab in NON_CANONICAL_TABS:
                    if tab not in exp["data"]: continue
                    for pid, entry in exp["data"][tab].items():
                        cpms = per_peak_all_cpms.get(pid, {})
                        tab_cpm = cpms.get(tab, 0.0)
                        max_canon = max_canon_cpm_by_pid.get(pid, 0.0)
                        denom = max(tab_cpm, max_canon)
                        if denom > 0:
                            entry["ct_pct"] = [round(min(100.0, 100.0 * cpms.get(c, 0.0) / denom), 1) for c in exp["exp_ct_list"]]
                        else:
                            entry["ct_pct"] = [0.0] * len(exp["exp_ct_list"])

        combo_peak_ids = set(top[top["major_class"].str.startswith("combo_")]["peak_id"].tolist())
        if combo_peak_ids:
            sc_scan = pl.scan_parquet(
                str(DESKTOP/"scoring_v3_rescore_2026-12-26/parquets/nb_scored_adult_v13_2026-12-26.parquet")
            ).filter(pl.col("peak_type")=="distal")
            pm = pl.read_parquet(DESKTOP/"scoring_v3_rescore_2026-12-26/metadata/peak_metadata_v13_2026-12-26.parquet").select(["peak_idx","peak_id"])
            combo_peak_idx = pm.filter(pl.col("peak_id").is_in(list(combo_peak_ids))).select(["peak_idx","peak_id"]).to_pandas()
            idx2id = dict(zip(combo_peak_idx["peak_idx"], combo_peak_idx["peak_id"]))
            # PULL BOTH strength_wn_v2 AND mean_cpm so we can emit ct AND ct_pct
            # (ct_pct formula matches build_expansion_v13_stage_2026-12-27.py lines 198-200)
            sc_combo = sc_scan.filter(pl.col("peak_idx").is_in(combo_peak_idx["peak_idx"].tolist())
                ).select(["peak_idx","major_class","n_donors_detect","n_eval_donors","strength_wn_v2","mean_cpm"]).collect()
            # Build per-peak class->strength dict + per-peak class->cpm dict + per-peak n_det + n_eval
            per_peak_strengths = {}  # peak_id → {class: strength}
            per_peak_cpms      = {}  # peak_id → {class: mean_cpm} — for ct_pct computation
            for row in sc_combo.iter_rows(named=True):
                pid = idx2id.get(row["peak_idx"])
                if pid:
                    combo_peak_meta.setdefault(pid, {})[row["major_class"]] = (row["n_donors_detect"], row["n_eval_donors"], row["strength_wn_v2"])
                    per_peak_strengths.setdefault(pid, {})[row["major_class"]] = row["strength_wn_v2"]
                    per_peak_cpms.setdefault(pid, {})[row["major_class"]] = row["mean_cpm"]
            # Seed Granule values into combo lookup (so the Cerebellar_granule row in exp_ct_list isn't 0)
            for pid in combo_peak_ids:
                if pid in gran_str_by_pid:
                    per_peak_strengths.setdefault(pid, {})["Cerebellar_granule"] = gran_str_by_pid[pid]
                    per_peak_cpms.setdefault(pid, {})["Cerebellar_granule"] = gran_cpm_by_pid.get(pid, 0.0)
            # Inject combo expansion entries using the alphabetical exp_ct_list ordering
            ct_order = exp["exp_ct_list"]
            canon_present_in_ct = [c for c in ct_order if c in CANONICAL_CLASSES]
            for combo_cls in [c for c in cfg["ct_list"] if c.startswith("combo_")]:
                group = COMBO_GROUPS.get(combo_cls, [])
                exp["data"].setdefault(combo_cls, {})
                # Pick bottleneck class for per-cohort source
                for pk_id in set(top[top["major_class"]==combo_cls]["peak_id"]):
                    if pk_id not in per_peak_strengths: continue
                    # Build ct array in alphabetical order
                    ct_arr = [round(per_peak_strengths[pk_id].get(c, 0.0), 4) for c in ct_order]
                    # Build ct_pct array: 100 * mean_cpm / max(canonical mean_cpm), clipped to 100, rounded to 1
                    cpms_this_peak = per_peak_cpms.get(pk_id, {})
                    max_canon = max((cpms_this_peak.get(c, 0.0) for c in canon_present_in_ct), default=0.0)
                    if max_canon > 0:
                        ct_pct_arr = [round(min(100.0, 100.0 * cpms_this_peak.get(c, 0.0) / max_canon), 1) for c in ct_order]
                    else:
                        ct_pct_arr = [0.0] * len(ct_order)
                    # Pull per-cohort from the bottleneck class (lowest det)
                    per_cls = combo_peak_meta.get(pk_id, {})
                    bot_cls = min((c for c in group if per_cls.get(c, (0,0))[1] > 0),
                                  key=lambda c: per_cls.get(c, (0, 1))[0] / per_cls.get(c, (0, 1))[1],
                                  default=group[0] if group else None)
                    bot_exp = exp["data"].get(bot_cls, {}).get(pk_id, {}) if bot_cls else {}
                    exp["data"][combo_cls][pk_id] = {"ct": ct_arr, "ct_pct": ct_pct_arr, "coh": bot_exp.get("coh", {})}

        # ------- Cerebellar Granule expansion: pull ct + ct_pct from MAIN scored_adult -------
        # (expected: off-target silence across the 20 adult classes since Granule cells
        # are only in GSE322785 + GSE331288 cerebellar cohorts within main adult pool)
        gran_peak_ids = set(top[top["major_class"] == "Cerebellar_granule"]["peak_id"].tolist())
        if gran_peak_ids:
            gran_pm = pl.read_parquet(DESKTOP/"scoring_v3_rescore_2026-12-26/metadata/peak_metadata_v13_2026-12-26.parquet").select(["peak_idx","peak_id"]).filter(pl.col("peak_id").is_in(list(gran_peak_ids))).to_pandas()
            idx2id_gran = dict(zip(gran_pm["peak_idx"], gran_pm["peak_id"]))
            # Polars lazy scan on main scored_adult for these 1000 peaks only (<3 sec)
            sc_gran = pl.scan_parquet(
                str(DESKTOP/"scoring_v3_rescore_2026-12-26/parquets/nb_scored_adult_v13_2026-12-26.parquet")
            ).filter(
                (pl.col("peak_type")=="distal") &
                (pl.col("peak_idx").is_in(gran_pm["peak_idx"].tolist()))
            ).select(["peak_idx","major_class","strength_wn_v2","mean_cpm"]).collect()
            gran_per_peak_strg, gran_per_peak_cpm = {}, {}
            for row in sc_gran.iter_rows(named=True):
                pid = idx2id_gran.get(row["peak_idx"])
                if pid:
                    gran_per_peak_strg.setdefault(pid, {})[row["major_class"]] = row["strength_wn_v2"]
                    gran_per_peak_cpm.setdefault(pid, {})[row["major_class"]] = row["mean_cpm"]
            # Seed the Cerebellar_granule row with its own strength + cpm from the cerebellar parquet
            for pid in gran_peak_ids:
                if pid in gran_str_by_pid:
                    gran_per_peak_strg.setdefault(pid, {})["Cerebellar_granule"] = gran_str_by_pid[pid]
                    gran_per_peak_cpm.setdefault(pid, {})["Cerebellar_granule"] = gran_cpm_by_pid.get(pid, 0.0)
            exp["data"].setdefault("Cerebellar_granule", {})
            for pk_id in gran_peak_ids:
                strgs = gran_per_peak_strg.get(pk_id, {})
                cpms  = gran_per_peak_cpm.get(pk_id, {})
                ct_arr = [round(strgs.get(c, 0.0), 4) for c in ct_order]
                # For the Granule tab, use Granule's own CPM as the 100% reference
                # (not max_canonical, since Granule-specific peaks would clip and hide the signal)
                gran_cpm_own = cpms.get("Cerebellar_granule", 0.0)
                if gran_cpm_own > 0:
                    ct_pct_arr = [round(min(100.0, 100.0 * cpms.get(c, 0.0) / gran_cpm_own), 1) for c in ct_order]
                else:
                    ct_pct_arr = [0.0] * len(ct_order)
                exp["data"]["Cerebellar_granule"][pk_id] = {"ct": ct_arr, "ct_pct": ct_pct_arr, "coh": {}}
    for cls in cfg["ct_list"]:
        s = top[top["major_class"]==cls].sort_values("rank")
        if len(s)==0: continue
        exp_cls = exp["data"].get(cls, {})
        is_combo = cls.startswith("combo_")
        group = COMBO_GROUPS.get(cls, [])
        n_eval_val = s["n_eval_donors"].max() if "n_eval_donors" in s.columns else 0
        try:
            n_eval = int(n_eval_val) if pd.notna(n_eval_val) else 0
        except (ValueError, TypeError):
            n_eval = 0
        rows = []
        for _, r in s.iterrows():
            pk_id = r["peak_id"]
            if is_combo:
                # Pull combo-specific n_det + n_eval = bottleneck across the target group
                per_class = combo_peak_meta.get(pk_id, {})
                group_meta = [per_class.get(g, (0, 0, 0)) for g in group]
                # bottleneck = min(n_det / n_eval) donor coverage across target classes
                if any(gm[1] > 0 for gm in group_meta):
                    ratios = [(gm[0]/gm[1], gm[0], gm[1], g) for gm, g in zip(group_meta, group) if gm[1] > 0]
                    ratios.sort()  # ascending; first = bottleneck
                    _, n_det, n_eval_row, bot_cls = ratios[0]
                    n_cohorts_tgt = bot_cls
                else:
                    n_det, n_eval_row, n_cohorts_tgt = 0, 0, group[0]
                # Per-cohort data: use the bottleneck target class's expansion (most restrictive)
                pk_exp = exp["data"].get(n_cohorts_tgt, {}).get(pk_id, {})
                if not pk_exp:
                    # fallback: any class's expansion
                    for anycls, d in exp["data"].items():
                        if pk_id in d: pk_exp = d[pk_id]; break
                n_cohorts = len(pk_exp.get("coh", {}))
            else:
                pk_exp = exp_cls.get(pk_id, {})
                n_cohorts = len(pk_exp.get("coh", {}))
                n_det = int(r.get("n_donors_detect", 0)) if pd.notna(r.get("n_donors_detect", 0)) else 0
                n_eval_row = n_eval
            strength_wn = round(float(r["strength_wn_v2"]), 4)
            rows.append({
                "peak_id": pk_id,
                "width": int(r["width"]) if pd.notna(r["width"]) else None,
                "nearest_gene": r.get("nearest_gene","") or "",
                "locus_gene": r.get("locus_gene","") or "",
                "dist_to_tss_signed": int(r["dist_to_tss_signed"]) if pd.notna(r.get("dist_to_tss_signed")) else None,
                "log2FC_vs_primary": round(float(r["log2FC_v2"]), 2),
                "spec_pct": round(float(r.get("spec_pct_v2", 0)), 3),
                "strength_wn": strength_wn,
                "strength_pct": round(float(r.get("strength_pct_v2", 0)), 3),
                "primary_score": round(float(r.get("aav_score_v2", r.get("log2FC_v2", 0))), 3),
                "patient_detection_rate": round(float(r["patient_detection_rate"]), 3),
                "n_det": int(n_det),
                "n_eval": int(n_eval_row),
                "n_cohorts": n_cohorts,
                "paper_top3": bool(r.get("paper_top3_in_locus", False)),
                "is_combo": is_combo,
            })
        tabs[cls] = rows
        print(f"  {cls:<24} {len(rows)} rows{' (combo)' if is_combo else f', n_eval={n_eval}'}")
    # Build n_eval_by_class for powered/preliminary split in expansion panel
    n_eval_by_class = {}
    for cls in cfg["ct_list"]:
        s = top[top["major_class"]==cls]
        if len(s):
            mx = s["n_eval_donors"].max()
            n_eval_by_class[cls] = int(mx) if pd.notna(mx) else 0
    STAGE_DATA[stage] = {
        "label": cfg["label"], "donors": cfg["donors"], "cohorts": cfg["cohorts"], "cells": cfg["cells"],
        "ct_list": cfg["ct_list"], "tabs": tabs,
        "expansion": exp["data"], "exp_ct_list": exp["exp_ct_list"],
        "display_label": DISPLAY_LABEL,
        "n_eval_by_class": n_eval_by_class,
    }
print(f"\n--- Loaded STAGE_DATA in {time.time()-t0:.1f}s ---")

# ------- Hard NaN guard: recurse through STAGE_DATA and report every NaN -------
def find_nans(obj, path=""):
    errs = []
    if isinstance(obj, float) and obj != obj:
        errs.append(path)
    elif isinstance(obj, dict):
        for k, v in obj.items():
            errs.extend(find_nans(v, f"{path}.{k}" if path else str(k)))
            if len(errs) >= 10: break
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            errs.extend(find_nans(v, f"{path}[{i}]"))
            if len(errs) >= 10: break
    return errs

nan_errors = find_nans(STAGE_DATA)
if nan_errors:
    print(f"\n!!! NaN GUARD TRIPPED — first {len(nan_errors)} path(s): !!!")
    for e in nan_errors: print(f"  {e}")
    raise SystemExit(f"NaN in STAGE_DATA — refusing to write broken HTML")

# Belt-and-suspenders: also explicitly check every tab's critical columns
CRITICAL_COLS = ["log2FC_vs_primary","spec_pct","strength_wn","strength_pct","primary_score","patient_detection_rate"]
for stage_key, sd in STAGE_DATA.items():
    for cls, rows in sd["tabs"].items():
        for i, row in enumerate(rows):
            for col in CRITICAL_COLS:
                v = row.get(col)
                assert v is not None and not (isinstance(v, float) and v != v), \
                    f"{stage_key}.{cls}[{i}].{col}={v!r} peak={row.get('peak_id')}"
print(f"NaN guard: zero nulls anywhere in STAGE_DATA (37 tabs, all expansion data, critical cols {CRITICAL_COLS})")

print("Reading 12-24 base HTML...")
html = BASE.read_text()

# Swap the whole STAGE_DATA assignment line with new one
pattern = re.compile(r'const STAGE_DATA = \{.*?\};\n', re.DOTALL)
m = pattern.search(html)
assert m, "STAGE_DATA not found in base HTML"
# allow_nan=False: any residual NaN crashes Python with traceback instead of silently writing bare NaN
new_payload = f"const STAGE_DATA = {json.dumps(STAGE_DATA, separators=(',', ':'), allow_nan=False)};\n"
html = html[:m.start()] + new_payload + html[m.end():]

# Bump version strings + date
# Patch renderExpansion to add (n=N) labels + split powered (n≥10) from preliminary (n<10) + scale left bar to powered-max
OLD_BARS_BLOCK = '''// Per-CT bars (powered n>=10 on top, preliminary n<10 below divider)
  const fpcs = data.ct || [];
  const nEval = STAGE_DATA[currentStage].n_eval_by_class || {};
  const POWERED_FLOOR = (currentStage === 'adult') ? 10 : 5;
  const powered = [], prelim = [];
  for (let i = 0; i < EXP_CT_LIST.length; i++) {
    const ct = EXP_CT_LIST[i];
    // Hidden from user-facing viewer: Progenitor (no biological meaning in adult)
    // and Neuron_other (residual catch-all bucket from a single cohort).
    if (currentStage === 'adult' && (ct === 'Progenitor' || ct === 'Neuron_other')) continue;
    const n = nEval[ct] || 0;
    (n >= POWERED_FLOOR ? powered : prelim).push({ct, v: fpcs[i], n});
  }
  const poweredMax = Math.max(...powered.map(x => x.v), 1e-6);
  function rowBars(x) {
    const isPrelim = x.n < POWERED_FLOOR;
    const w1 = Math.min(100, 100 * x.v / poweredMax).toFixed(1);
    const w2 = Math.min(100, 100 * x.v / ATLAS_FPC_SCALE).toFixed(1);
    const hl = (x.ct === tab_ct) ? 'highlighted' : '';
    const clsLabel = (DISPLAY_LABEL[x.ct] || x.ct) + ` <span class="n-eval" style="color:#888;font-size:10px">(n=${x.n})</span>`;
    const barStyle = isPrelim ? 'background:repeating-linear-gradient(45deg,#aaa,#aaa 3px,#ccc 3px,#ccc 6px);opacity:0.65' : '';
    const vStr = x.v.toFixed(4);
    const leftHtml = `<div class="ct-name ${hl}">${clsLabel}</div><div class="bar-cont"><div class="bar-fill" style="width:${w1}%;${barStyle}"></div></div><div class="num">${vStr}</div>`;
    const rightHtml = `<div class="ct-name ${hl}">${clsLabel}</div><div class="bar-cont"><div class="bar-fill abs-scale" style="width:${w2}%;${barStyle}"></div></div><div class="num">${vStr}</div>`;
    return {leftHtml, rightHtml};
  }
  let leftPow = '', rightPow = '', leftPre = '', rightPre = '';
  for (const x of powered) { const b = rowBars(x); leftPow += b.leftHtml; rightPow += b.rightHtml; }
  for (const x of prelim)  { const b = rowBars(x); leftPre += b.leftHtml; rightPre += b.rightHtml; }
  const prelimHdr = prelim.length ? `<div style="margin:6px 0 3px 0;padding-top:4px;border-top:1px dashed #999;font-size:10.5px;color:#888;font-style:italic">Preliminary (n &lt; ${POWERED_FLOOR} donors) — excluded from log2FC denominator</div>` : '';
  const prelimLeftBlock  = prelim.length ? `${prelimHdr}<div class="ct-bars">${leftPre}</div>` : '';
  const prelimRightBlock = prelim.length ? `${prelimHdr}<div class="ct-bars">${rightPre}</div>` : '';
  const barPair = `<div class="ct-bar-pair">
    <div><h4>Specificity — scaled to powered-class max (n &ge; ${POWERED_FLOOR})</h4><div class="ct-bars">${leftPow}</div>${prelimLeftBlock}</div>
    <div><h4>Absolute strength (frag/cell, wn) — scaled to 2.0</h4><div class="ct-bars">${rightPow}</div>${prelimRightBlock}</div>
  </div>`;'''
NEW_BARS_BLOCK = '''  // Per-CT bars: canonical 8 above divider, non-canonical + rare below
  const fpcs = data.ct || [];
  const pcts = data.ct_pct || [];
  const nEval = STAGE_DATA[currentStage].n_eval_by_class || {};
  const CANON_SET = new Set(["Astrocyte","Dopaminergic","Endothelial","Excitatory","Inhibitory","Microglia","OPC","Oligodendrocyte"]);
  const powered = [], prelim = [];
  for (let i = 0; i < EXP_CT_LIST.length; i++) {
    const ct = EXP_CT_LIST[i];
    if (currentStage === 'adult' && (ct === 'Progenitor' || ct === 'Neuron_other')) continue;
    const n = nEval[ct] || 0;
    (CANON_SET.has(ct) ? powered : prelim).push({ct, v: fpcs[i], pct: pcts[i] || 0, n});
  }
  function rowBars(x) {
    const isNonCanon = !CANON_SET.has(x.ct);
    const w1 = Math.min(100, x.pct).toFixed(1);
    const w2 = Math.min(100, 100 * x.v / ATLAS_FPC_SCALE).toFixed(1);
    const hl = (x.ct === tab_ct) ? 'highlighted' : '';
    const clsLabel = (DISPLAY_LABEL[x.ct] || x.ct) + ` <span class="n-eval" style="color:#888;font-size:10px">(n=${x.n})</span>`;
    const barStyle = isNonCanon ? 'background:repeating-linear-gradient(45deg,#aaa,#aaa 3px,#ccc 3px,#ccc 6px);opacity:0.65' : '';
    const vStr = x.v.toFixed(4);
    const pctStr = x.pct.toFixed(0) + '%';
    const pctOverLeft = x.pct > 100 ? '<span class="overflow" title="exceeds 100% of dominant canonical">+</span>' : '';
    const leftHtml = `<div class="ct-name ${hl}">${clsLabel}</div><div class="bar-cont"><div class="bar-fill" style="width:${w1}%;${barStyle}"></div></div><div class="num">${pctStr}${pctOverLeft}</div>`;
    const isOver = x.v > ATLAS_FPC_SCALE;
    const overflowMark = isOver ? '<span class="overflow" title="exceeds axis scale of 1.0">+</span>' : '';
    const rightHtml = `<div class="ct-name ${hl}">${clsLabel}</div><div class="bar-cont"><div class="bar-fill abs-scale" style="width:${w2}%;${barStyle}"></div></div><div class="num">${vStr}${overflowMark}</div>`;
    return {leftHtml, rightHtml};
  }
  let leftPow = '', rightPow = '', leftPre = '', rightPre = '';
  for (const x of powered) { const b = rowBars(x); leftPow += b.leftHtml; rightPow += b.rightHtml; }
  for (const x of prelim)  { const b = rowBars(x); leftPre += b.leftHtml; rightPre += b.rightHtml; }
  const prelimHdr = prelim.length ? `<div style="margin:6px 0 3px 0;padding-top:4px;border-top:1px dashed #999;font-size:10.5px;color:#888;font-style:italic">Excluded from 8-class log2FC denominator (non-canonical / n &lt; 25)</div>` : '';
  const prelimLeftBlock  = prelim.length ? `${prelimHdr}<div class="ct-bars">${leftPre}</div>` : '';
  const prelimRightBlock = prelim.length ? `${prelimHdr}<div class="ct-bars">${rightPre}</div>` : '';
  const panelNote = `<div class="panel-note" style="font-size:11px;color:#777;font-style:italic;margin:4px 0 6px 0">Left panel shows depth-normalized <b>% of dominant canonical cell type</b> (matching the <code>log2FC</code> ranking); right panel shows raw width-normalized <code>frag/cell</code> (0&ndash;2.0) as a physical openness check.</div>`;
  const barPair = `${panelNote}<div class="ct-bar-pair">
    <div><h4>Specificity — % of dominant cell type (depth-normalized CPM)</h4><div class="ct-bars">${leftPow}</div>${prelimLeftBlock}</div>
    <div><h4>Absolute strength (frag/cell, wn) — scaled to 2.0</h4><div class="ct-bars">${rightPow}</div>${prelimRightBlock}</div>
  </div>`;'''
if OLD_BARS_BLOCK in html:
    html = html.replace(OLD_BARS_BLOCK, NEW_BARS_BLOCK)
    print("  patched OLD_BARS_BLOCK")
else:
    print("  OLD_BARS_BLOCK not found (already patched in base HTML)")
# Remove "Show tiles" dropdown (redundant with build-time ≤10/locus dedup)
OLD_TILES_BLOCK = '''  <span class="group-label" style="margin-left:16px;" title="A locus group is a run of peaks within 500 bp on the same chromosome within a class — likely tiles of one regulatory element split by peak calling.">Show tiles:</span>
  <select id="group-filter" title="All tiles: every peak in the top-1000. One per locus (best): keep only the highest-primary_score peak from each run of contiguous peaks within a class.">
    <option value="all" selected>all tiles</option>
    <option value="best">one per locus (best)</option>
  </select>
'''
NEW_AVOID_BLOCK = '''  <span class="group-label" style="margin-left:16px;" title="Hide rows where the avoided class's bar exceeds 30% of the target class's strength — useful for filtering off-target tolerance.">Avoid:</span>
  <label style="margin-left:4px"><input type="checkbox" id="avoid-endothelial"> Endothelial</label>
  <label style="margin-left:4px"><input type="checkbox" id="avoid-microglia"> Microglia</label>
  <label style="margin-left:4px"><input type="checkbox" id="avoid-opc"> OPC</label>
'''
if OLD_TILES_BLOCK in html:
    html = html.replace(OLD_TILES_BLOCK, NEW_AVOID_BLOCK)
    print("  patched OLD_TILES_BLOCK → Avoid-X checkboxes")
else:
    print("  OLD_TILES_BLOCK not found (already patched in base HTML)")

# Wire up Avoid-X checkboxes: reuse currentGroupFilter slot for compatibility, add new filter logic
# Replace the old is_best filter line with new Avoid-X filter
OLD_FILTER_LINE = "  if (currentGroupFilter === 'best' && r.tile_n > 1 && !r.is_best) return false;"
NEW_FILTER_BLOCK = '''  // Avoid-X off-target filter: hide row if an avoided class's strength > 30% of target
  const AVOID_RATIO = 0.3;
  const avoided = [];
  if (document.getElementById('avoid-endothelial')?.checked) avoided.push('Endothelial');
  if (document.getElementById('avoid-microglia')?.checked) avoided.push('Microglia');
  if (document.getElementById('avoid-opc')?.checked) avoided.push('OPC');
  if (avoided.length) {
    const pkExp = EXPANSION[currentCT] && EXPANSION[currentCT][r.peak_id];
    if (pkExp && pkExp.ct) {
      for (const ac of avoided) {
        const idx = EXP_CT_LIST.indexOf(ac);
        if (idx >= 0 && pkExp.ct[idx] > AVOID_RATIO * r.strength_wn) return false;
      }
    }
  }'''
if OLD_FILTER_LINE in html:
    html = html.replace(OLD_FILTER_LINE, NEW_FILTER_BLOCK)
    print(f"  patched OLD_FILTER_LINE")
else:
    print(f"  OLD_FILTER_LINE not in base HTML (likely already applied)")

# Replace $('#group-filter')... jQuery handler with Avoid-X handlers
OLD_HANDLER = "$('#group-filter').on('change', e => { currentGroupFilter = e.target.value; render(); });"
NEW_HANDLERS = "$('#avoid-endothelial, #avoid-microglia, #avoid-opc').on('change', () => { render(); });"
if OLD_HANDLER in html:
    html = html.replace(OLD_HANDLER, NEW_HANDLERS)
    print(f"  patched OLD_HANDLER")
else:
    print(f"  OLD_HANDLER not in base HTML (likely already applied)")

# Patch buildTabs to force a flex-break before the first combo tab (so combos land on their own row)
OLD_BUILDTABS_BLOCK = '''  const DOMINANT_COUNT = 8;  // Astrocyte, Endothelial, Excitatory, Inhibitory, Microglia, Oligodendrocyte, OPC
  CT_LIST.forEach((ct, i) => {
    const n = TAB_DATA[ct].length;
    const label = DISPLAY_LABEL[ct] || ct;
    tabsEl.append(`<button class="tab-btn" data-ct="${ct}">${label} <span class="n">${n}</span></button>`);
    if (i === DOMINANT_COUNT - 1) {
      tabsEl.append('<div style="flex-basis:100%; height:0"></div>');
    }'''
NEW_BUILDTABS_BLOCK = '''  const DOMINANT_COUNT = 7;  // Astrocyte, Endothelial, Excitatory, Inhibitory, Microglia, Oligodendrocyte, OPC
  let firstCombo = true;
  CT_LIST.forEach((ct, i) => {
    const n = TAB_DATA[ct].length;
    const label = DISPLAY_LABEL[ct] || ct;
    const isCombo = ct.startsWith('combo_');
    if (isCombo && firstCombo) {
      tabsEl.append('<div style="flex-basis:100%; height:0"></div>');
      firstCombo = false;
    }
    tabsEl.append(`<button class="tab-btn" data-ct="${ct}">${label} <span class="n">${n}</span></button>`);
    if (i === DOMINANT_COUNT - 1) {
      tabsEl.append('<div style="flex-basis:100%; height:0"></div>');
    }'''
if OLD_BUILDTABS_BLOCK in html:
    html = html.replace(OLD_BUILDTABS_BLOCK, NEW_BUILDTABS_BLOCK)
    print(f"  patched OLD_BUILDTABS_BLOCK")
else:
    print(f"  OLD_BUILDTABS_BLOCK not in base HTML (likely already applied)")

html = html.replace("NB atlas v1.2", "NB atlas v1.3")
html = html.replace("NB atlas v2.3.0", "NB atlas v1.3")
html = html.replace("2026-12-25 UTC", "2026-12-26 UTC")
html = html.replace("rendered 2026-12-25", "rendered 2026-12-26")
html = html.replace("v2026-12-25", "v2026-12-26")
html = html.replace("nb_scored_*_v2", "nb_scored_*_v2 (zero-aware)")

# v1.3 rare-class banner: add warning note at top of the 7 n_eval<5 tabs
RARE_CLASSES = ["B_cell","T_cell","Cholinergic","Noradrenergic","Serotonergic","Ependymal","Immature_neuron"]
RARE_WARNING_CSS = """
<style>
.rare-class-warning{display:none;padding:8px 12px;margin:8px 0;background:#fff8e1;border-left:4px solid #f0a000;font-size:12px;color:#664;border-radius:3px}
.rare-class-warning.visible{display:block}
.overflow{color:#c0392b;font-weight:700;margin-left:3px;font-size:11px}
</style>
"""
RARE_WARNING_HTML = '<div id="rare-class-warning" class="rare-class-warning">\u26A0 Preliminary — single-donor leakage risk (n_eval &lt; 5 donors). Ranking should be treated as exploratory only; peaks may reflect single-donor chromatin rather than class-wide biology.</div>'
# Inject into head
if "</style>" in html and RARE_WARNING_CSS.strip() not in html:
    html = html.replace("</style>", "</style>\n" + RARE_WARNING_CSS, 1)
# Inject the banner div AFTER the tab bar; search for first class="tab-content" and insert banner before it
if 'class="tab-content"' in html:
    html = html.replace('class="tab-content"', '' + RARE_WARNING_HTML + '\n<div class="tab-content"', 1)
# Inject JS handler: on tab click, toggle visibility based on data-tab-id
JS_HANDLER = """
<script>
(function(){
  const RARE = new Set(["B_cell","T_cell","Cholinergic","Noradrenergic","Serotonergic","Ependymal","Immature_neuron"]);
  function update(){
    const banner = document.getElementById("rare-class-warning");
    if(!banner) return;
    const t = (typeof tab_ct !== "undefined" ? tab_ct : null) || window.__cur_tab;
    if (t && RARE.has(t)) banner.classList.add("visible"); else banner.classList.remove("visible");
  }
  document.addEventListener("click", function(ev){
    const el = ev.target.closest("[data-tab-id], .tab, .ct-tab");
    if(el){ window.__cur_tab = el.getAttribute("data-tab-id") || el.textContent.trim(); setTimeout(update, 50); }
  }, true);
  setTimeout(update, 100);
})();
</script>
"""
if "</body>" in html and "rare-class-warning" in html and JS_HANDLER.strip() not in html:
    html = html.replace("</body>", JS_HANDLER + "</body>", 1)

OUT.write_text(html)
print(f"\nWrote {OUT} ({OUT.stat().st_size/1e6:.1f} MB) in {time.time()-t0:.1f}s")
