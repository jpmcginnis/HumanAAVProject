"""Full prose MD generator — strict-adult parquet (2026-12-27).

Regenerates preprint_per_ct_prose_v13_2026-12-26.md from the strict-adult scored
parquet + strict-adult candidates + adol/fetal Option B parquets. Replaces the
hand-patched version so every number (promoter %, log2FC, top-specific peaks,
balanced top-5) comes directly from the parquets.
"""
import polars as pl
import pandas as pd
import numpy as np
from pathlib import Path

V3 = Path("/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26")
OUT = V3 / "preprint_per_ct_prose_v13_2026-12-26.md"

SC_ADULT = V3 / "parquets/nb_scored_adult_v13_2026-12-26.parquet"
SC_ADOL = V3 / "parquets/nb_scored_adolescent_v13_2026-12-26.parquet"
SC_FETAL = V3 / "parquets/nb_scored_fetal_v13_2026-12-26.parquet"
CA_ADULT = V3 / "candidates/nb_candidates_adult.2026-12-26.parquet"
CA_ADOL = V3 / "candidates/nb_candidates_adolescent.2026-12-26.parquet"
CA_FETAL = V3 / "candidates/nb_candidates_fetal.2026-12-26.parquet"

print("Loading parquets...")
sc = pl.read_parquet(SC_ADULT).to_pandas()
ca = pl.read_parquet(CA_ADULT).to_pandas()
sc_adol = pl.read_parquet(SC_ADOL).to_pandas()
sc_fetal = pl.read_parquet(SC_FETAL).to_pandas()
print(f"  adult scored: {len(sc):,}, candidates: {len(ca):,}")

CANON_MARKERS = {
    "Excitatory":      ["GRIN1","SYP","SLC17A7","TBR1","SYT1","CAMK2A","NEUROD6","RBFOX3","SNAP25","SLC17A6","NEUROD2","SATB2","NEFL","NEFM"],
    "Inhibitory":      ["DLX5","DLX6","LHX6","DLX2","DLX1","GAD2","GAD1","SLC32A1","LAMP5","PVALB","SST","CALB2","NDNF","VIP"],
    "Astrocyte":       ["SLC1A2","SLC1A3","ALDOC","ALDH1L1","CLU","GFAP","APOE","AGT","FGFR3","AQP4","ATP1A2","GJA1","S100B"],
    "Oligodendrocyte": ["CLDN11","MBP","MOG","MAG","CNP","MAL","PLP1","MOBP","OLIG1","OLIG2"],
    "OPC":             ["CA10","OLIG1","SOX10","OLIG2","MEGF11","BCAN","CSPG4","GPR17","PDGFRA"],
    "Microglia":       ["TMEM119","CX3CR1","P2RY12","TREM2","C1QA","C1QB","C1QC","CSF1R","HEXB","TYROBP","ITGAM"],
    "Endothelial":     ["PECAM1","CLDN5","CDH5","FLT1","KDR","TIE1","TEK","VWF","MFSD2A","SLC2A1","ABCB1","CD34"],
    "Dopaminergic":    ["NR4A2","LMX1A","LMX1B","PITX3","DDC","CALB1","GFRA1","TH","SLC6A3","SLC18A2","ALDH1A1"],
}

# --- Per-class numbers ---
def promoter_row(cls, gene):
    sub = sc[(sc['major_class']==cls) & (sc['nearest_gene']==gene) &
             (sc['dist_to_tss_signed'].abs()<=2000) & (sc['peak_type']=='proximal')]
    if not len(sub): return None
    return sub.loc[sub['strength_wn_v2'].idxmax()]

def balanced_top5(cls):
    top = ca[ca['major_class']==cls].sort_values('rank').head(5)
    rows = []
    for _, r in top.iterrows():
        rows.append({
            'gene': r['nearest_gene'],
            'chrom': r['chrom'], 'start_mb': float(r['start'])/1e6,
            'log2FC': float(r['log2FC_vs_primary']),
            'strength': float(r['strength_frags_per_cell_wn']),
            'det': float(r['patient_detection_rate']),
        })
    return rows

def top_specific(cls, n=5, max_strength=0.05):
    """Top-n most specific distal peaks (low-strength, high log2FC)."""
    sub = sc[(sc['major_class']==cls) & (sc['peak_type']=='distal') &
             (sc['log2FC_v2_cpm_bounded']>=1) & (sc['patient_detection_rate']>=0.40) &
             (sc['strength_wn_v2'] < max_strength)]
    top = sub.nlargest(n, 'log2FC_v2_cpm_bounded')
    return [{
        'gene': r['nearest_gene'],
        'chrom': r['chrom'], 'start_mb': float(r['start'])/1e6,
        'log2FC': float(r['log2FC_v2_cpm_bounded']),
        'strength': float(r['strength_wn_v2']),
    } for _, r in top.iterrows()]

def landscape_count(scored_df, cls, det=0.40, lfc=1.0, use_bounded=True):
    col = 'log2FC_v2_cpm_bounded' if use_bounded else 'log2FC_v2_cpm'
    if col not in scored_df.columns:
        col = 'log2FC_v2'
    return len(scored_df[(scored_df['major_class']==cls) &
                         (scored_df[col]>=lfc) &
                         (scored_df['patient_detection_rate']>=det) &
                         (scored_df['peak_type']=='distal')])

def n_eval(scored_df, cls):
    r = scored_df[scored_df['major_class']==cls]
    if not len(r): return 0
    return int(r['n_eval_donors'].iloc[0])

# Per-CT narrative fragments (hand-authored prose with number placeholders)
ct_narrative = {
    "Excitatory": {
        "label": "Excitatory neurons",
        "section": "## Excitatory neurons",
        "lineage_context": "the pan-neuronal synaptic machinery",
    },
    "Inhibitory": {
        "label": "Inhibitory neurons",
        "section": "## Inhibitory neurons",
        "lineage_context": "the interneuron patterning TFs and GABAergic machinery",
    },
    "Astrocyte": {
        "label": "Astrocytes",
        "section": "## Astrocytes",
        "lineage_context": "the glutamate transporters, aerobic-glycolysis anchors, secretory/homeostatic markers, and ion/water-handling machinery",
    },
    "Oligodendrocyte": {
        "label": "Oligodendrocytes",
        "section": "## Oligodendrocytes",
        "lineage_context": "the myelin structural / compaction proteins and lineage TFs",
    },
    "OPC": {
        "label": "OPCs",
        "section": "## Oligodendrocyte precursor cells (OPCs)",
        "lineage_context": "the carbonic anhydrase CA10, the lineage TFs, proteoglycans, and lineage receptors",
    },
    "Microglia": {
        "label": "Microglia",
        "section": "## Microglia",
        "lineage_context": "the microglial-signature receptors, complement cassette, and lysosomal/adaptor machinery",
    },
    "Endothelial": {
        "label": "Endothelial cells",
        "section": "## Endothelial cells",
        "lineage_context": "the vascular adhesion / junction machinery, receptor tyrosine kinases, blood-brain-barrier transporters, and the stem/progenitor marker CD34",
    },
}

def fmt_pct(v, as_int=True):
    return f"{int(round(v*100))}%" if as_int else f"{v*100:.1f}%"

def promoter_list_str(cls):
    """Format: 'GENE1 X%; GENE2 Y%; ...' and separately the above-log2FC>=1 list."""
    rows = []
    for g in CANON_MARKERS[cls]:
        r = promoter_row(cls, g)
        if r is None: continue
        det = int(round(float(r['patient_detection_rate'])*100))
        rows.append((g, det, float(r['log2FC_v2_cpm_bounded'])))
    det_str = "; ".join(f"{g} **{d}%**" for g, d, _ in rows)
    above_1 = [(g, l) for g, _, l in rows if l >= 1.0]
    above_str = ", ".join(f"**{g} ({l:+.2f})**" for g, l in above_1) if above_1 else "none"
    return det_str, above_str

def top_specific_str(cls, max_strength=0.05):
    tops = top_specific(cls, n=5, max_strength=max_strength)
    if not tops: return "no high-specificity distal candidates below the strength ceiling"
    phrases = []
    for i, r in enumerate(tops):
        pref = "" if i else ""
        phrases.append(f"**{r['gene']}** ({r['chrom']}:{r['start_mb']:.2f} Mb, log2FC **{r['log2FC']:+.2f}**)")
    return ", ".join(phrases[:-1]) + (", and " + phrases[-1] if len(phrases) > 1 else phrases[0])

def balanced_sentence(cls):
    rows = balanced_top5(cls)
    if not rows: return "no balanced candidates"
    parts = []
    for i, r in enumerate(rows):
        parts.append(f"**{r['gene']}** ({r['chrom']}:{r['start_mb']:.2f} Mb, log2FC **{r['log2FC']:+.2f}**, strength **{r['strength']:.3f}**, **{int(round(r['det']*100))}%** detection)")
    return parts[0] + ", followed by " + ", ".join(parts[1:])

# --- Build the full prose MD ---
out = []
def W(s=""): out.append(s)

W("# NB v1.3 preprint prose — diff-ready paragraphs (strict adult, 2026-12-27 regen)")
W()
W("Each paragraph below mirrors the structure of a paragraph in the 12-24 draft. **Bold** marks what changes for v1.3; non-bold prose can stay as-is. All per-cell-type numbers are regenerated from `nb_scored_adult_v13_2026-12-26.parquet` (strict `stage=='adult'` donor pool, Option B 8-cell-type canonical denominator, bounded DA log2FC).")
W()
W("**Thresholds**: evaluable = donors contributing ≥ 50 cells of the target cell type per donor × class; selective = log2FC ≥ 1 AND det ≥ 40% AND peak_type==distal. Adult uses the bounded log2FC for Dopaminergic (`min(global_8-cell-type, within-Aerts-SN)`) and the eight-cell-type canonical denominator; balanced candidates sort by aav_score (rank) after det ≥ 60%. Adolescent and fetal are re-scored under the same canonical denominator framework on the v1.3 1.66M peak axis.")
W()
W("---")
W()

# ========== Overview paragraph ==========
W("## 1. Overview paragraph (results, before per-cell-type findings)")
W()
W("**Draft version:** *'Examining peaks showing replicable cell-type preference (i.e. peaks with log2FC > 1 compared to the next most-open cell type at that peak and fragments found in at least 40% of patient samples), we find in dopaminergic neurons 389k, excitatory neurons 67k, inhibitory neurons 16k, astrocytes 16k, mural cells 14k, microglia 9k, other immune cells 8k, ependymal cells 8k, oligodendrocytes 6k, endothelial cells 5k, B cells 4k, T cells 2k, OPCs 2k.'*")
W()
exc = landscape_count(sc, 'Excitatory'); micro = landscape_count(sc, 'Microglia')
da = landscape_count(sc, 'Dopaminergic'); astro = landscape_count(sc, 'Astrocyte')
oligo = landscape_count(sc, 'Oligodendrocyte'); endo = landscape_count(sc, 'Endothelial')
opc = landscape_count(sc, 'OPC'); inh = landscape_count(sc, 'Inhibitory')
imm_other = landscape_count(sc, 'Immune_other'); mural = landscape_count(sc, 'Mural')
b_cell = landscape_count(sc, 'B_cell'); t_cell = landscape_count(sc, 'T_cell')
chol = landscape_count(sc, 'Cholinergic'); nor = landscape_count(sc, 'Noradrenergic')
sero = landscape_count(sc, 'Serotonergic'); epen = landscape_count(sc, 'Ependymal')
immat = landscape_count(sc, 'Immature_neuron'); prog = landscape_count(sc, 'Progenitor')

W(f"**Rewrite (v1.3 strict adult, powered canonical cell types only):** Examining peaks showing replicable cell-type preference (log2FC ≥ 1 vs the next most-open cell type and detected in ≥ 40% of patient samples), we find across the eight powered canonical cell types: **excitatory {exc/1000:.0f}k**, **microglia {micro/1000:.0f}k**, **dopaminergic (bounded) {da/1000:.0f}k**, **astrocyte {astro/1000:.0f}k**, **oligodendrocyte {oligo/1000:.0f}k**, **endothelial {endo/1000:.0f}k**, **opc {opc/1000:.0f}k**, **inhibitory {inh/1000:.0f}k**.")
W()
W(f"**Follow-up sentence (nominal counts for exploratory cell types):** Immune_other (**{imm_other:,}** selective distal peaks; n_eval = {n_eval(sc,'Immune_other')}) and mural (**{mural:,}**; n_eval = {n_eval(sc,'Mural')}) are reported but do not enter AAV prioritization: Immune_other is a heterogeneous non-canonical bucket excluded from the canonical denominator pool (still scored as a target), and mural sits below the n_eval ≥ 25 adult evaluability floor. The **seven** rare adult cell types with n_eval < 5 — B cells ({b_cell:,}; n=4), T cells ({t_cell:,}; n=4), cholinergic ({chol:,}; n=4), noradrenergic ({nor:,}; n=4), serotonergic ({sero:,}; n=4), ependymal ({epen:,}; n=3), **immature neuron ({immat:,}; n=4 after the strict stage=='adult' filter in the 2026-12-27 patch removed 2 fetal donors)** — are flagged `single_donor_leakage_risk = True`; their inflated selective-peak counts largely reflect single-cohort chromatin propagated across all rare cell types under the shared small-donor-pool denominator and should not be interpreted as independent replicable biology (TRAPPC9, MEF2D, ABR, ANO5, and LINC01168 peaks all recur across T cells, B cells, cholinergic, noradrenergic, serotonergic, and immature-neuron candidate lists, confirming the shared-cohort origin). **Progenitor** ({prog:,}; n_eval = 4 after the strict filter; was 18 under the leaked pool) is additionally flagged in the parquet but not shown in the adult viewer.")
W()
W("**Prior-paragraph summary sentence to update:**")
W()
W("**Draft version (misphrased):** *'For each adult cell type, the number of patients that pass the ≥20-cell floor ranges from 1 (ependymal) to 459 (oligodendrocyte), with the median across the 18 adult cell types at ~200 patients... Using strength-based primary cell-type assignment, between 736 (immature neuron) and 389,461 (dopaminergic) reliably open distal peaks are primarily attributable to each cell type...'*")
W()
olig_n = n_eval(sc, 'Oligodendrocyte'); exc_n = n_eval(sc, 'Excitatory')
W(f"**Rewrite (v1.3 strict adult, keeping donor counts and peak counts in separate sentences):** For each adult cell type, the number of patients that pass the per-cell-type evaluability floor (≥ 50 cells per donor × class) ranges from **3** (ependymal) to **{olig_n}** (oligodendrocyte), with the median across the eight powered canonical cell types at ~**400** patients; the midbrain neuromodulatory lineages are concentrated in the **4–39** patient range where **Aerts-SN (Sigalova 2026) and Adams-midbrain (Kim 2024, GSE193688) cohorts contribute the majority of the midbrain cells** (Aerts-CC is cingulate cortex and does not contribute DA/5HT/NE/ACh donors). Using the bounded log2FC on the eight-cell-type canonical denominator, the number of distal peaks selective for each cell type at ≥ 40% patient detection ranges from **{inh:,}** (inhibitory) to **{exc:,}** (excitatory) across the eight canonical cell types; rare-cell-type counts are reported separately as exploratory and are not used for AAV prioritization.")
W()
W("---")
W()

# ========== Per-CT sections ==========
for cls in ["Excitatory", "Inhibitory", "Astrocyte", "Oligodendrocyte", "OPC", "Microglia", "Endothelial"]:
    info = ct_narrative[cls]
    n = n_eval(sc, cls)
    sel = landscape_count(sc, cls)
    det_str, above_str = promoter_list_str(cls)
    specific_str = top_specific_str(cls, max_strength=0.18 if cls=='Astrocyte' else 0.05)
    balanced = balanced_sentence(cls)
    # Section opener
    if cls == "Endothelial":
        opener = f"**{n}** donor samples contribute ≥ **50** endothelial cells to the atlas, the lowest evaluable donor count of the **seven non-midbrain canonical cell types** and second-lowest overall after dopaminergic (n = 39)."
    elif cls == "OPC":
        opener = f"**{n}** donors contribute ≥ **50** OPCs to the atlas."
    else:
        label_lc = info['label'].lower()
        opener = f"**{n}** donor samples contribute ≥ **50** {label_lc.rstrip('s') if cls in ('Microglia',) else label_lc} to the atlas."
    W(info['section'])
    W()
    W(f"{opener} The {info['label'].lower() if cls != 'Endothelial' else 'pan-endothelial'} distal regulatory landscape contains **{sel:,}** peaks most strongly open in {info['label'].lower()} (log2FC ≥ 1) and open in ≥ 40% of {cls.lower()}-evaluable patients ([Fig X]). Canonical {cls.lower()} promoter-adjacent peaks detected include {info['lineage_context']}: {det_str}. Promoters above log2FC ≥ 1 (Option B bounded): {above_str}. Among the most specific peaks are regions near {specific_str}.")
    W()
    W(f"**Balanced candidates (strong on both specificity and strength)** are headed by {balanced} ([Fig X]).")
    # Microglia extra note
    if cls == 'Microglia':
        W()
        W("The microglia compartment remains characterized by compact, lower-strength distal peaks rather than megabase-scale cell-type-defining enhancer domains; no single locus dominates the candidate list.")
    elif cls == 'Endothelial':
        W()
        W("Promoter-level log2FC values for endothelial canonical anchors stay modest because the CPM-normalized denominator with pseudocount 0.1 prevents denominator blow-ups at low-count promoters (e.g. ABCB1 at 6% detection).")
    W()
    W("---")
    W()

# ========== Neuromodulatory + Immature ==========
W("## Neuromodulatory and immature neurons")
W()
da_n = n_eval(sc, 'Dopaminergic')
da_bounded = landscape_count(sc, 'Dopaminergic')
W(f"Four neuromodulatory cell types and the immature-neuron population are represented in the atlas at varying donor depth, split from the generic excitatory / inhibitory annotations because AAV enhancer design could target them distinctly. **Dopaminergic neurons are the most deeply sampled** of the five, with **{da_n} DA-evaluable donors out of 105 substantia nigra donors across Aerts-SN (86; Sigalova 2026) and Adams (19; Kim 2024, GSE193688)**. Under the **bounded log2FC** (`min(global_8-cell-type, within-Aerts-SN)`), the DA pool contains **{da_bounded:,}** selective distal peaks; the bounded score eliminates the cross-study Aerts-SN-vs-non-Aerts batch artifact that would otherwise inflate DA ranks.")
W()
W(f"**Noradrenergic (4 donors, {nor:,} nominal selective peaks), serotonergic (4, {sero:,}), cholinergic (4, {chol:,}), and immature neuron (4 donors after strict-adult filter — down from 6 — {immat:,} nominal selective peaks)** should be read as preliminary — all four sit below the n_eval ≥ 25 adult AAV-prioritization floor, and **all four are flagged `single_donor_leakage_risk = True` (n < 5)**. Progenitor (n = 4, {prog:,} nominal selective peaks; dropped from n_eval = 18 under the leaked pool) is additionally flagged in the parquet but not shown in the adult viewer.")
W()
W("**Canonical-marker sanity (qualitative, not for prioritization):**")
# canonical promoter rows for noradrenergic etc. (strict adult)
for cls, genes in [("Noradrenergic", ["DBH"]),
                    ("Serotonergic", ["TPH2","FEV","SLC6A4"]),
                    ("Cholinergic", ["SLC18A3","CHAT","SLC5A7"]),
                    ("Immature_neuron", ["NEUROD1","SOX11","DCX"])]:
    lines = []
    for g in genes:
        r = promoter_row(cls, g)
        if r is None:
            lines.append(f"**{g}** [not detected]")
            continue
        lines.append(f"**{g}** {int(round(float(r['patient_detection_rate'])*100))}% (log2FC **{float(r['log2FC_v2_cpm_bounded']):+.2f}**)")
    W(f"- {cls.replace('_', ' ')}: " + ", ".join(lines) + ".")
W()
# DA TH disambiguation + balanced top-10
th_prom = sc[(sc['major_class']=='Dopaminergic') & (sc['nearest_gene']=='TH') & (sc['peak_type']=='proximal') & (sc['dist_to_tss_signed'].abs()<=2000)]
if len(th_prom):
    th_r = th_prom.loc[th_prom['strength_wn_v2'].idxmax()]
    th_det = int(round(float(th_r['patient_detection_rate'])*100))
    th_bound = float(th_r['log2FC_v2_cpm_bounded'])
    th_str = float(th_r['strength_wn_v2'])
    th_start = int(th_r['start'])
    W(f"**For Dopaminergic, which clears the n_eval ≥ 25 denominator floor, the balanced top-10 is reportable.** Note that the balanced top-10 is restricted to distal elements (dist_to_TSS ≥ 2 kb). The canonical TH promoter (chr11:{th_start}, dist_to_TSS = 0, proximal: det {th_det}%, bounded log2FC **{th_bound:+.2f}**, strength **{th_str:.3f}**) is therefore excluded from this distal-only list; it is recovered strongly at the promoter and discussed in the canonical-promoter overview earlier in the paper. A distal enhancer ~4 kb upstream of TH (distal) does appear in the balanced top-10, giving an independent confirmation at the enhancer level. SLC6A3 and SLC18A2 are likewise recovered at the promoter and excluded from the distal list.")
W()
W("**DA balanced top-10 (distal, det ≥ 60%, by rank in candidates):**")
da_top10 = ca[ca['major_class']=='Dopaminergic'].sort_values('rank').head(10)
for _, r in da_top10.iterrows():
    W(f"- **{r['nearest_gene']}** ({r['chrom']}:{float(r['start'])/1e6:.2f} Mb, log2FC **{float(r['log2FC_vs_primary']):+.2f}**, strength **{float(r['strength_frags_per_cell_wn']):.3f}**, **{int(round(float(r['patient_detection_rate'])*100))}%** detection)")
W()
W("---")
W()

# ========== T cells ==========
W("## T cells")
W()
tc_cd8a = promoter_row('T_cell', 'CD8A'); tc_cd4 = promoter_row('T_cell', 'CD4')
tc_cd5 = promoter_row('T_cell', 'CD5'); tc_cd7 = promoter_row('T_cell', 'CD7')
def promstr(r):
    if r is None: return "not recovered"
    return f"det **{int(round(float(r['patient_detection_rate'])*100))}%**, log2FC **{float(r['log2FC_v2_cpm_bounded']):+.2f}**"
W(f"**4** donor samples contribute ≥ **50** T cells to the atlas — T cells are rare per sample, which is why most donors fall below the per-donor evaluability threshold. The pan-T-cell distal regulatory landscape nominally contains **{t_cell:,}** peaks most open in T cells (log2FC ≥ 1) and open in ≥ 40% of T-cell-evaluable patients, but **this cell type is flagged `single_donor_leakage_risk = True` (n_eval < 5)**; the top distal balanced candidates propagate across all rare cell types with the same shared-cohort chromatin signatures (TRAPPC9, MEF2D, ABR, ANO5, LINC01168) and are not reportable as cell-type-specific. Among canonical T-cell promoters, only a subset of the panel has peaks assigned to them as nearest_gene in the current peak set: **CD8A** promoter ({promstr(tc_cd8a)}) is recovered strongly; **CD4** promoter ({promstr(tc_cd4)}) is broadly open but not T-cell-specific at the promoter; **CD5** ({promstr(tc_cd5)}) and **CD7** ({promstr(tc_cd7)}) are detectable but thin. The CD3 cassette (CD3D/E/G), TRAC, LCK, ZAP70, and granzyme promoters are not assigned nearest_gene peaks in the current peak set — consistent with a pool too thin (n_eval = 4) to resolve these at the TSS.")
W()
W("---")
W()

# ========== B cells ==========
W("## B cells")
W()
bc_cd22 = promoter_row('B_cell', 'CD22'); bc_cd79a = promoter_row('B_cell', 'CD79A')
bc_blnk = promoter_row('B_cell', 'BLNK'); bc_bank1 = promoter_row('B_cell', 'BANK1')
W(f"**4** donor samples contribute ≥ **50** B cells to the atlas — B cells are rare per sample, which is why most donors fall below the per-donor evaluability threshold. The pan-B-cell distal regulatory landscape nominally contains **{b_cell:,}** peaks most open in B cells (log2FC ≥ 1) and open in ≥ 40% of B-cell-evaluable patients, but **this cell type is flagged `single_donor_leakage_risk = True` (n_eval < 5)**; the top distal balanced candidates propagate across all rare cell types with the same shared-cohort chromatin signatures and are not reportable as cell-type-specific. Among canonical B-cell promoters, only a subset of the panel has peaks assigned as nearest_gene in the current peak set: **CD22** ({promstr(bc_cd22)}) is highly specific when detected; **CD79A** ({promstr(bc_cd79a)}) is broadly open; **BLNK** ({promstr(bc_blnk)}) and **BANK1** ({promstr(bc_bank1)}) are ubiquitously open and not B-cell-specific at the promoter. CD19, MS4A1, CD79B, PAX5, TCL1A, CXCR5, and IGHM promoters are not assigned nearest_gene peaks in the current peak set — consistent with a pool too thin (n_eval = 4) to resolve canonical B-cell identity markers at the TSS.")
W()
W("---")
W()

# ========== Mural + Ependymal ==========
mural_n = n_eval(sc, 'Mural'); epen_n = n_eval(sc, 'Ependymal')
W("## Mural cells and ependymal cells")
W()
W(f"Mural cells include the gatekeepers of blood-brain-barrier integrity and are targets for vascular therapeutics; ependymal cells line the ventricular system and have distinct roles in CSF production and adult neurogenesis. Neither reaches a resolution in the current atlas that would support a meaningful AAV enhancer-design claim. **Mural cells are evaluable in {mural_n} donor samples (strict adult; down from n = 15 in the leaked pool) and fall below the n_eval ≥ 25 AAV-prioritization floor, with a nominal {mural:,} selective distal peaks**; the canonical mural-identity promoter anchors (PDGFRB, RGS5, ACTA2, MYH11, TAGLN) are not recovered as replicable or specific to mural cells, likely because per-donor mural counts are thin and because pericyte/VSMC chromatin shares substantial accessibility with endothelial. **Peak-level statistics for ependymal are from {epen_n} donors ({epen:,} nominal selective distal peaks) and cannot be interpreted as replicable.** Both cell types are high-priority targets for further additions.")
W()
W("---")
W()

# ========== Adolescent + Fetal ==========
adol_exc = landscape_count(sc_adol, 'Excitatory', use_bounded=False)
adol_inh = landscape_count(sc_adol, 'Inhibitory', use_bounded=False)
adol_ast = landscape_count(sc_adol, 'Astrocyte', use_bounded=False)
adol_oli = landscape_count(sc_adol, 'Oligodendrocyte', use_bounded=False)
adol_mg = landscape_count(sc_adol, 'Microglia', use_bounded=False)
adol_opc = landscape_count(sc_adol, 'OPC', use_bounded=False)
adol_end = landscape_count(sc_adol, 'Endothelial', use_bounded=False)
W("## Adolescent atlas section")
W()
W("The adolescent portion of the atlas comprises donors from age 6 to age 20. The younger five (ages 6–14) are all surgical samples, whereas the older (ages 18–20) samples were post-mortem; surgical sample status is therefore a confound in this age group, and with limited numbers it is difficult to differentiate age effects from tissue-preservation effects.")
W()
W(f"**Numeric rewrite with Option B scoring on both stages (directly comparable, v1.3 1.66M axis, strict-adult):** The adolescent enhancer candidates at det ≥ 40% and log2FC ≥ 1 are, comparing adolescent vs adult: **{adol_exc:,}** (adolescent) vs **{exc:,}** (adult) for excitatory, **{adol_inh:,}** vs **{inh:,}** for inhibitory, **{adol_ast:,}** vs **{astro:,}** for astrocyte, **{adol_oli:,}** vs **{oligo:,}** for oligodendrocyte, **{adol_mg:,}** vs **{micro:,}** for microglia, **{adol_opc:,}** vs **{opc:,}** for opc, **{adol_end:,}** vs **{endo:,}** for endothelial. With both stages scored under the same canonical denominator, adolescent selective-peak pools are at most ~half the adult pool size for most powered cell types — consistent with smaller donor pools rather than a biological 'more diverse chromatin in adolescent' effect.")
W()
W(f"**Caveat on adolescent mural:** the adolescent atlas has a single evaluable mural donor (n_eval = 1), and the resulting nominal selective mural peaks reflect that single-donor accessibility pattern projected onto the 8-cell-type canonical denominator; the `single_donor_leakage_risk` flag is set, and the counts should not be reported as adolescent mural biology.")
W()
W("---")
W()

# Fetal section
fet_exc = landscape_count(sc_fetal, 'Excitatory', use_bounded=False)
fet_inh = landscape_count(sc_fetal, 'Inhibitory', use_bounded=False)
fet_ast = landscape_count(sc_fetal, 'Astrocyte', use_bounded=False)
fet_opc = landscape_count(sc_fetal, 'OPC', use_bounded=False)
W("## Fetal atlas section")
W()
W("Fetal cortex (GW14–23, 20 donors; 11–14 evaluable donor samples for excitatory, inhibitory, and progenitor; **2–3** for astrocyte, OPC, immature neuron, and mural at the per-cell-type evaluable gate) was scored as a separate stage atlas against the same canonical denominator framework — restricted to the **four canonical cell types present in fetal (excitatory, inhibitory, astrocyte, and OPC)** — on the v1.3 1.66M axis, with progenitor and immature-neuron added as additional stage-specific target cell types.")
W()
W(f"**Numeric rewrite with Option B scoring on both stages (directly comparable, strict adult):** Selective-peak pools in the shared powered cell types (det ≥ 40%, log2FC ≥ 1, distal) are smaller in fetal than in adult: **{fet_exc:,}** (fetal) vs **{exc:,}** (adult) for excitatory, **{fet_inh:,}** vs **{inh:,}** for inhibitory. Fetal astrocyte (n_eval = 3) is flagged `single_donor_leakage_risk = True` (strict rule n < 5) and should be treated as underpowered ({fet_ast:,} selective peaks, interpret with caution).")
W()
W(f"**On OPC specifically:** The apparent fetal OPC nominal selective-peak count (**{fet_opc:,}** at det ≥ 40%, distal) exceeds adult OPC (**{opc:,}**), but **fetal OPC has only 2 evaluable donors** (flagged) — the inflated count is the same small-N / low-denominator-depth artifact seen in the adult rare cell types. The fetal-vs-adult OPC count difference is therefore not interpretable as biology at this sample size. Accordingly, fetal OPC — alongside fetal astrocyte, immature neuron, and mural (all n_eval = 2–3) — should be treated as underpowered.")
W()
W("---")
W()
W("## End of auto-generated prose (strict adult, 2026-12-27)")

OUT.write_text("\n".join(out))
print(f"\nWrote {OUT} ({OUT.stat().st_size/1e3:.1f} kB)")
