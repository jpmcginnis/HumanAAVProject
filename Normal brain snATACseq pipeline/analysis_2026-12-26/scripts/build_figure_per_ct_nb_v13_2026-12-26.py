"""NB-atlas per-cell-type figure builder.

Adapted from the GBM atlas build_figure_per_ct.py template. Produces a single
multi-panel figure for one adult cell type in the NB atlas:

  A  Pan-<CT> replicability curves (4 stringency tiers, log y)
  B  Peak pool size table (reliable / +selective / +strong, with CATLAS novel)
  C  Canonical lineage anchors — strength × log2FC XY (anchors over background)
  D  Lead candidates — strength × log2FC XY (top-15 spec | strength | balanced)
  E  Top-7 specificity + top-7 strength tables (stacked)
  F  Balanced / lead candidates — top-15 by log2FC × strength
  G  Candidate shortlist × 12 cell types — dotplot

Data sources differ from GBM — the NB scored parquet is TALL (one row per
peak × major_class pair), so we pivot to wide for the dotplot.

Usage:
    python build_figure_per_ct_nb.py --ct Excitatory --fig-num 5
    python build_figure_per_ct_nb.py --ct Microglia --fig-num 10
"""
from __future__ import annotations
import argparse, os, bisect, warnings, datetime
import numpy as np, pandas as pd
import polars as pl
import matplotlib.pyplot as plt
warnings.filterwarnings('ignore', category=RuntimeWarning)
warnings.filterwarnings('ignore', category=FutureWarning)

plt.rcParams.update({
    'font.family':'DejaVu Sans',
    'axes.titlesize': 9.5, 'axes.labelsize': 8,
    'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})

# -------------------------------------------------------------- paths
ATLAS      = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas'
SCORED     = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adult_v13_2026-12-26.parquet'
PEAK_META  = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/metadata/peak_metadata_v13_2026-12-26.parquet'
SRC_FLAGS  = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/metadata/peak_source_flags_v13_2026-12-26.parquet'
DONOR_INV  = '/private/tmp/claude-501/s/391426811268/scratchpad/donor_class_inventory.parquet'
MASTER     = f'{ATLAS}/metadata/nb_atlas_master_donors.tsv'
TODAY = '2026-12-26'
OUT_DIR = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/figures'
os.makedirs(OUT_DIR, exist_ok=True)

# NB adult primary cell types for the dotplot (ordered big-to-small, neurons then glia then vascular)
DOTPLOT_CTS = ['Excitatory','Inhibitory','Dopaminergic','Serotonergic','Noradrenergic',
               'Cholinergic','Astrocyte','Oligodendrocyte','OPC','Microglia',
               'Endothelial','Mural']
CT_DISPLAY = {
    'Excitatory':'Excitatory', 'Inhibitory':'Inhibitory',
    'Dopaminergic':'Dopaminergic','Serotonergic':'Serotonergic',
    'Noradrenergic':'Noradrenergic','Cholinergic':'Cholinergic',
    'Astrocyte':'Astrocytes','Oligodendrocyte':'Oligodendrocytes','OPC':'OPCs',
    'Microglia':'Microglia','Endothelial':'Endothelial','Mural':'Mural',
    'Immature_neuron':'Immature neuron','Ependymal':'Ependymal',
    'T_cell':'T cells','B_cell':'B cells',
}
CT_NOUN = {
    'Excitatory':'excitatory neuron','Inhibitory':'inhibitory neuron',
    'Dopaminergic':'dopaminergic neuron','Serotonergic':'serotonergic neuron',
    'Noradrenergic':'noradrenergic neuron','Cholinergic':'cholinergic neuron',
    'Astrocyte':'astrocyte','Oligodendrocyte':'oligodendrocyte','OPC':'OPC',
    'Microglia':'microglia','Endothelial':'endothelial','Mural':'mural',
}
CT_LABEL = {
    'Excitatory':'Excitatory neurons','Inhibitory':'Inhibitory neurons',
    'Dopaminergic':'Dopaminergic neurons','Serotonergic':'Serotonergic neurons',
    'Noradrenergic':'Noradrenergic neurons','Cholinergic':'Cholinergic neurons',
    'Astrocyte':'Astrocytes','Oligodendrocyte':'Oligodendrocytes','OPC':'OPCs',
    'Microglia':'Microglia','Endothelial':'Endothelial cells','Mural':'Mural cells',
}

CANONICAL_ANCHORS = {
    'Excitatory':      ['RBFOX3','SYP','SYT1','SNAP25','NEFL','NEFM','SLC17A7','GRIN1',
                        'CAMK2A','NEUROD6','NEUROD2','SLC17A6','TBR1','SATB2'],
    'Inhibitory':      ['GAD1','GAD2','SLC32A1','DLX1','DLX2','DLX5','DLX6','LHX6',
                        'PVALB','SST','VIP','CALB2','LAMP5','NDNF'],
    'Astrocyte':       ['GFAP','AQP4','SLC1A2','SLC1A3','ALDH1L1','S100B','GJA1',
                        'ATP1A2','APOE','CLU','AGT','ALDOC','FGFR3'],
    'Oligodendrocyte': ['MBP','MOG','PLP1','MAG','MOBP','CNP','CLDN11','MAL',
                        'OLIG1','OLIG2'],
    'OPC':             ['PDGFRA','CSPG4','SOX10','OLIG2','OLIG1','GPR17','CA10',
                        'BCAN','MEGF11'],
    'Microglia':       ['P2RY12','TMEM119','CX3CR1','CSF1R','C1QA','C1QB','C1QC',
                        'HEXB','TREM2','TYROBP','ITGAM'],
    'Endothelial':     ['PECAM1','CLDN5','VWF','CDH5','FLT1','KDR','TIE1','TEK',
                        'MFSD2A','SLC2A1','CD34','ABCB1'],
    'Dopaminergic':    ['TH','SLC6A3','SLC18A2','DDC','NR4A2','GIRK2','ALDH1A1'],
    'Serotonergic':    ['TPH2','SLC6A4','FEV','DDC','LMX1B'],
    'Noradrenergic':   ['DBH','TH','SLC6A2','PHOX2B','PHOX2A'],
    'Cholinergic':     ['CHAT','SLC5A7','SLC18A3','ACHE'],
    'Mural':           ['PDGFRB','RGS5','ACTA2','MYH11','TAGLN','DES','CSPG4','ANPEP'],
}

# Palette (matches GBM atlas)
CANON_C = '#3a3a3a'
STR_C   = '#2a8a7a'
SPEC_C  = '#c23b22'
BAL_C   = '#1e3f7a'
CURVE_COLORS = {
    'all distal':                      '#1e3f7a',
    'reliably open (strength ≥ 0.05)': '#6ba3d6',
    '+ selective (log2FC ≥ 1)':        '#c23b22',
    '+ strong (strength ≥ 0.1)':       '#e07b00',
}


# -------------------------------------------------------------- helpers
# Dec 24 blacklist: ENCODE hg38 v2 (ENCFF356LFX) + MALAT1/NEAT1 supplemental.
_BLACKLIST_BED = None
def _load_blacklist():
    global _BLACKLIST_BED
    if _BLACKLIST_BED is not None:
        return _BLACKLIST_BED
    import gzip
    bl_dir = f'{ATLAS}/metadata/blacklist'
    rows = []
    with gzip.open(f'{bl_dir}/ENCFF356LFX_hg38_blacklist_v2.bed.gz', 'rt') as f:
        for line in f:
            p = line.strip().split('\t')
            rows.append((p[0], int(p[1]), int(p[2])))
    with open(f'{bl_dir}/supplemental_hg38_atac_blacklist_2026-12-24.bed') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            p = line.strip().split('\t')
            rows.append((p[0], int(p[1]), int(p[2])))
    _BLACKLIST_BED = pd.DataFrame(rows, columns=['chrom','bl_start','bl_end'])
    return _BLACKLIST_BED

def _apply_blacklist(df):
    """Drop rows whose peak midpoint falls inside a blacklisted region."""
    if len(df) == 0:
        return df
    bl = _load_blacklist()
    mid = (df['start'] + df['end']) // 2
    keep = np.ones(len(df), dtype=bool)
    for chrom, grp in df.groupby('chrom'):
        bl_c = bl[bl['chrom'] == chrom]
        if len(bl_c) == 0:
            continue
        starts = bl_c['bl_start'].values
        ends = bl_c['bl_end'].values
        for i, (s, e) in enumerate(zip(starts, ends)):
            hit = (mid >= s) & (mid < e) & (df['chrom'] == chrom)
            keep &= ~hit.values
    return df[keep].copy()

def gene_or_coord(row):
    g = row.get('nearest_gene', None)
    if isinstance(g, str) and g.strip():
        return g
    return f'{row["chrom"]}:{int(row["start"])/1e6:.2f}M'


def _det_to_size(det_frac, base=12, scale=120):
    return base + np.clip((det_frac - 0.6) / 0.4, 0, 1) * scale


def _draw_size_legend(ax, base, scale, loc='lower right', color='#3a3a3a'):
    """Three sample circles at det 60/80/100% to key the dot-size scale."""
    samples = [(0.60, '60%'), (0.80, '80%'), (1.00, '100%')]
    if loc == 'lower right':
        x_anchor, y_anchor, y_step = 0.86, 0.06, 0.07
    elif loc == 'upper right':
        x_anchor, y_anchor, y_step = 0.86, 0.72, 0.07
    elif loc == 'lower left':
        x_anchor, y_anchor, y_step = 0.04, 0.06, 0.07
    else:
        x_anchor, y_anchor, y_step = 0.86, 0.06, 0.07
    ax.text(x_anchor - 0.005, y_anchor + y_step*len(samples) + 0.015,
            'Patient det:', transform=ax.transAxes, fontsize=6.5,
            color='#444', ha='left', va='bottom', weight='bold')
    for i, (d, lab) in enumerate(samples):
        sz = base + np.clip((d - 0.6) / 0.4, 0, 1) * scale
        ax.scatter([x_anchor], [y_anchor + i*y_step],
                   transform=ax.transAxes, s=sz,
                   color=color, edgecolors='white', linewidths=0.6, zorder=5)
        ax.text(x_anchor + 0.045, y_anchor + i*y_step, lab,
                transform=ax.transAxes, fontsize=6.5, color='#333',
                ha='left', va='center')


# -------------------------------------------------------------- main
def build(ct: str, fig_num: str):
    assert ct in CANONICAL_ANCHORS, f'unknown CT: {ct} (add CANONICAL_ANCHORS[{ct}])'
    ct_label = CT_LABEL.get(ct, ct)
    ct_noun  = CT_NOUN.get(ct, ct.lower())

    print(f'\n=== Building NB Fig {fig_num}: {ct_label} ({ct}) ===')

    # -------- Donor contribution ------------------------------------------
    md = pd.read_csv(MASTER, sep='\t')
    adult_main = md[(md['included']=='YES') & (md['track']=='main') & (md['stage']=='adult')]
    adult_pairs = set(zip(adult_main['cohort_slug'].astype(str),
                          adult_main['donor_id'].astype(str)))
    # Aerts expansion (SN/CC)
    adult_ext = set(adult_pairs)
    for sid, did in adult_pairs:
        if sid.startswith('zen-19-aerts'):
            adult_ext.add((sid, f"{did}_SN"))
            adult_ext.add((sid, f"{did}_CC"))
    inv_df = pl.scan_parquet(DONOR_INV).collect().to_pandas()
    inv_adult = inv_df[[(s,d) in adult_ext for s,d in zip(inv_df['study_id'], inv_df['donor_id'])]]
    inv_ct = inv_adult[inv_adult['major_class'] == ct]
    n_eval, n_total = int(inv_ct['evaluable'].sum()), len(inv_ct)
    print(f'  {n_eval} of {n_total} donor samples contribute ≥20 {ct_noun}s')

    # -------- Peak metadata (once) ---------------------------------------
    print('  Loading peak metadata...')
    meta = pl.scan_parquet(PEAK_META).select([
        'peak_idx','chrom','start','end','width','peak_id','nearest_gene',
        'dist_to_tss_signed','peak_type','is_intergenic_distal'
    ]).collect().to_pandas()
    print(f'    {len(meta):,} peaks')

    # -------- CATLAS flags ------------------------------------------------
    src = pl.scan_parquet(SRC_FLAGS).select(['peak_idx','in_catlas']).collect().to_pandas()
    meta = meta.merge(src, on='peak_idx', how='left')
    meta['in_catlas'] = meta['in_catlas'].fillna(False).astype(bool)

    # -------- Scored rows for TARGET cell type ---------------------------
    print(f'  Loading scored rows for {ct}...')
    scored_ct = (pl.scan_parquet(SCORED)
        .filter(pl.col('major_class') == ct)
        .select(['peak_idx','patient_detection_rate','strength_wn_v2',
                 'log2FC_v2_cpm_bounded'])
        .collect().to_pandas())
    print(f'    {len(scored_ct):,} rows for {ct}')
    # v1.3: aav_score_v2 not stored in scored parquet; compute inline as
    # mean of within-class strength-percentile and log2FC-percentile (aav spec)
    _r = scored_ct.copy()
    _r['strength_pct_v2'] = _r['strength_wn_v2'].rank(pct=True).fillna(0.0)
    _r['spec_pct_v2']     = _r['log2FC_v2_cpm_bounded'].rank(pct=True).fillna(0.0)
    _r['aav_score_v2']    = 0.5 * (_r['strength_pct_v2'] + _r['spec_pct_v2'])
    scored_ct = _r
    # v2 columns are canonical for v1.3: strength_wn_v2, log2FC_v2, aav_score_v2
    scored_ct = scored_ct.rename(columns={
        'patient_detection_rate':'det',
        'strength_wn_v2':'strength',
        'log2FC_v2_cpm_bounded':'log2fc',
        'aav_score_v2':'aav_score',
    })
    df = meta.merge(scored_ct, on='peak_idx', how='left')
    df['det']      = df['det'].fillna(0.0)
    df['strength'] = df['strength'].fillna(0.0)
    df['log2fc']   = df['log2fc'].fillna(-999.0)
    df['aav_score']= df['aav_score'].fillna(0.0)

    distal = df[df['peak_type'] == 'distal'].copy()
    print(f'  Distal peaks: {len(distal):,}')

    # ====================================================================
    # Panel A: replicability curves
    # ====================================================================
    thresholds = np.arange(0, 101, 5) / 100.0
    curves_in = {
        'all distal':                      distal,
        'reliably open (strength ≥ 0.05)': distal[distal['strength'] >= 0.05],
        '+ selective (log2FC ≥ 1)':        distal[(distal['strength'] >= 0.05) &
                                                   (distal['log2fc'] >= 1)],
        '+ strong (strength ≥ 0.1)':       distal[(distal['strength'] >= 0.1) &
                                                   (distal['log2fc'] >= 1)],
    }
    PANEL_A = {name: [int((sub['det'] >= t).sum()) for t in thresholds]
               for name, sub in curves_in.items()}
    print(f'  Panel A @ det≥40%: ' +
          ' | '.join(f'{k.split()[-1]}={v[8]:,}' for k, v in PANEL_A.items()))

    # ====================================================================
    # Panel B: 3-tier bar table (det ≥ 40%)
    # ====================================================================
    reliable_40 = distal[distal['det'] >= 0.40]
    sel_40      = reliable_40[reliable_40['log2fc'] >= 1]
    str_40      = sel_40[sel_40['strength'] >= 0.2]
    def nov(d): return int((~d['in_catlas']).sum())
    PANEL_B = [
        ('Reliable\n(det ≥ 40%)',      len(reliable_40), nov(reliable_40)),
        ('+ Selective\n(log2FC ≥ 1)',  len(sel_40),      nov(sel_40)),
        ('+ Strong\n(strength ≥ 0.2)', len(str_40),      nov(str_40)),
    ]
    print(f'  Panel B: {[(l.replace(chr(10)," "), n, v) for l,n,v in PANEL_B]}')

    # ====================================================================
    # Panels C & D: anchors
    # ====================================================================
    # For canonical anchors — single promoter peak per gene, |dTSS| <= 2kb
    df['abs_tss'] = df['dist_to_tss_signed'].abs()
    anchors = []
    for g in CANONICAL_ANCHORS[ct]:
        promo = df[(df['nearest_gene'] == g) & (df['abs_tss'] <= 2000)]
        if len(promo) == 0:
            # fallback: any nearest_gene hit, pick highest strength in CT
            hits = df[df['nearest_gene'] == g]
            if len(hits) == 0: continue
            r = hits.loc[hits['strength'].idxmax()]
        else:
            r = promo.loc[promo['strength'].idxmax()]
        anchors.append({'gene': g, 'det': float(r['det']),
                        'strength': float(r['strength']),
                        'log2fc': float(r['log2fc']),
                        'peak_idx': int(r['peak_idx'])})
    ANCHORS_DF = pd.DataFrame(anchors)

    # ====================================================================
    # Candidate pools — Dec 24 paper convention:
    #   det ≥ 0.40 for spec/strength panels, no strength cap (Dec 24 change),
    #   ENCODE hg38 blacklist + MALAT1/NEAT1 regions excluded (Dec 24 change),
    #   balanced panel keeps the paper display filter: det ≥ 0.60, ≤ 3 per gene.
    # ====================================================================
    pool = distal[distal['det'] >= 0.40].copy()
    pool_sel = pool[pool['log2fc'] >= 1].copy()
    pool_sel = _apply_blacklist(pool_sel)

    # Paper convention: ≤3 peaks per nearest_gene across ALL candidate panels
    # (spec, strength, balanced) — surfaces locus diversity instead of showing
    # the same gene cluster seven times.
    PANEL_MAX_PER_GENE = 3
    top_spec = (pool_sel.sort_values('log2fc', ascending=False)
                        .groupby('nearest_gene', group_keys=False)
                        .head(PANEL_MAX_PER_GENE)
                        .sort_values('log2fc', ascending=False).head(15).copy())
    top_str  = (pool_sel.sort_values('strength', ascending=False)
                        .groupby('nearest_gene', group_keys=False)
                        .head(PANEL_MAX_PER_GENE)
                        .sort_values('strength', ascending=False).head(15).copy())

    # Balanced: figure-display filter — det ≥ 60%, ≤ 3 peaks per nearest_gene, top-20.
    BAL_DET_MIN = 0.60
    BAL_MAX_PER_GENE = 3
    BAL_TOP_N = 20
    bal_pool = pool_sel[pool_sel['det'] >= BAL_DET_MIN].copy()
    bal_pool = bal_pool.sort_values(['aav_score','det'], ascending=[False, False])
    top_bal = (bal_pool.groupby('nearest_gene', group_keys=False)
                       .head(BAL_MAX_PER_GENE)
                       .sort_values(['aav_score','det'], ascending=[False, False])
                       .head(BAL_TOP_N).copy())

    def to_table(df_in):
        rows = []
        for _, r in df_in.iterrows():
            rows.append({
                'Gene':                 gene_or_coord(r),
                'Chrom:Mb':             f'{r["chrom"]}:{(r["start"]+r["end"])/2/1e6:.2f}',
                'bp':                   int(r['end'] - r['start']),
                'Log2FC':               f'{float(r["log2fc"]):.2f}',
                'Strength (frags/cell)':f'{float(r["strength"]):.3f}',
                'Patient Det %':        f'{int(r["det"]*100)}%',
            })
        return pd.DataFrame(rows)
    TABLE_SPEC = to_table(top_spec.head(7))
    TABLE_STR  = to_table(top_str.head(7))
    TABLE_BAL  = to_table(top_bal)   # already top-20 after dedup
    print(f'  Top-spec head: {TABLE_SPEC["Gene"].tolist()}')
    print(f'  Top-str head:  {TABLE_STR["Gene"].tolist()}')
    print(f'  Top-bal head:  {TABLE_BAL["Gene"].tolist()[:5]} ...')

    # ====================================================================
    # Panel G dotplot shortlist: 6 canonical + 3 top-spec + 3 top-strength + 6 balanced
    # Across all 12 adult primary CTs (DOTPLOT_CTS)
    # ====================================================================
    cats_rows = []
    for g in CANONICAL_ANCHORS[ct][:6]:
        a = ANCHORS_DF[ANCHORS_DF['gene'] == g]
        if len(a):
            cats_rows.append(('canonical', g, int(a.iloc[0]['peak_idx'])))
    for _, r in top_spec.head(3).iterrows():
        cats_rows.append(('specificity', gene_or_coord(r), int(r['peak_idx'])))
    for _, r in top_str.head(3).iterrows():
        cats_rows.append(('strength', gene_or_coord(r), int(r['peak_idx'])))
    for _, r in top_bal.head(6).iterrows():
        cats_rows.append(('balanced', gene_or_coord(r), int(r['peak_idx'])))
    short_idx = [idx for _, _, idx in cats_rows]

    # Pull det/strength for these peak_idx across ALL 12 cell types
    dot_rows_scored = (pl.scan_parquet(SCORED)
        .filter(pl.col('peak_idx').is_in(short_idx))
        .filter(pl.col('major_class').is_in(DOTPLOT_CTS))
        .select(['peak_idx','major_class','patient_detection_rate','strength_wn_v2'])
        .collect().to_pandas())
    dot_rows_scored = dot_rows_scored.rename(columns={
        'patient_detection_rate':'det','strength_wn_v2':'strength'})

    # Figure assembly
    row_heights = [4.0, 4.8, 4.2, 2.6]   # row 0 (panel G dotplot) shrunk from 5.0
    GAP = 0.90; TOP_PAD = 0.30; BOT_PAD = 0.60   # extra gap keeps panel G off of E/F
    fig_h = TOP_PAD + BOT_PAD + sum(row_heights) + GAP*(len(row_heights)-1)
    fig_w = 16.0
    print(f'  Figure size: {fig_w} × {fig_h:.1f} in')
    fig = plt.figure(figsize=(fig_w, fig_h))

    y = BOT_PAD; row_bots = []
    for h in row_heights:
        row_bots.append(y); y += h + GAP
    row_bots_fr = [b/fig_h for b in row_bots]
    row_h_fr    = [h/fig_h for h in row_heights]

    LEFT, RIGHT = 0.045, 0.985
    MID_GAP = 0.055
    HALF = (RIGHT - LEFT - MID_GAP) / 2

    def half_row(r):
        return ((LEFT, row_bots_fr[r], HALF, row_h_fr[r]),
                (LEFT+HALF+MID_GAP, row_bots_fr[r], HALF, row_h_fr[r]))
    boxA, boxB = half_row(3)
    boxC = (LEFT, row_bots_fr[2], HALF, row_h_fr[2])
    TAB_X = LEFT + HALF + MID_GAP; TAB_W = HALF
    half_h = row_h_fr[2] / 2
    boxTabSpec = (TAB_X, row_bots_fr[2] + half_h, TAB_W, half_h * 0.88)
    boxTabStr  = (TAB_X, row_bots_fr[2],          TAB_W, half_h * 0.88)
    boxD = (LEFT, row_bots_fr[1], HALF, row_h_fr[1])
    boxE = (LEFT+HALF+MID_GAP, row_bots_fr[1], HALF, row_h_fr[1])
    # Panel G: dotplot shifted slightly left + right strip for stacked legends
    boxF = (LEFT+0.07, row_bots_fr[0], RIGHT-LEFT-0.18, row_h_fr[0])
    LEGEND_X = boxF[0] + boxF[2] + 0.015    # x start of the right-strip legend

    axA = fig.add_axes(boxA); axB = fig.add_axes(boxB)
    axC = fig.add_axes(boxC)
    axD = fig.add_axes(boxD); axE = fig.add_axes(boxE)
    axF = fig.add_axes(boxF)

    # -------------------- Panel A: replicability curves
    xs = thresholds * 100
    for name, ys in PANEL_A.items():
        axA.plot(xs, ys, color=CURVE_COLORS[name], lw=1.6,
                 marker='o', ms=3.5, label=name)
    axA.set_yscale('log'); axA.set_ylim(1, max(1e5, max(PANEL_A['all distal'])*1.5))
    axA.set_xlim(0, 100); axA.set_xticks([0,20,40,60,80,100])
    axA.set_xlabel(f'% of evaluable {ct_noun} patients detecting peak (≥ X)', fontsize=8)
    axA.set_ylabel('n peaks passing threshold (log)', fontsize=8)
    axA.set_title(f'A. Pan-{ct_noun} replicability curves', loc='left', fontsize=9.5, pad=6, fontweight='bold', color='#222')
    axA.legend(loc='lower left', fontsize=7, frameon=False)
    for sp in ('top','right'): axA.spines[sp].set_visible(False)
    axA.grid(False)

    # -------------------- Panel B: tier table
    axB.set_xticks([]); axB.set_yticks([])
    for sp in axB.spines.values(): sp.set_visible(False)
    axB.set_title('B. Candidate pool size by filter tier',
                  loc='left', fontsize=9.5, pad=6, x=0, y=1.02,
                  fontweight='bold', color='#222')
    hdr = ['Tier','n Peaks','In CATLAS','Novel (%)']
    tbl_data = []
    for lab, n, nv in PANEL_B:
        cat_n = n - nv
        pct = 100*nv/max(n,1)
        tbl_data.append([lab, f'{n:,}', f'{cat_n:,}',
                         f'{nv:,} ({pct:.1f}%)'])
    tabB = axB.table(cellText=[hdr]+tbl_data, cellLoc='center',
                     bbox=[0.0, 0.0, 1.0, 0.94],
                     colWidths=[0.38, 0.20, 0.20, 0.22])
    tabB.auto_set_font_size(False); tabB.set_fontsize(12.0)
    for j in range(len(hdr)):
        c = tabB[(0, j)]
        c.set_text_props(color='#222', weight='bold', fontsize=13.0)
        c.set_facecolor('#eeeeee'); c.set_height(c.get_height() * 1.1)
    for i in range(1, len([hdr]+tbl_data)):
        if i % 2 == 0:
            for j in range(len(hdr)): tabB[(i, j)].set_facecolor('#fafafa')
        # Tier cell: multi-line; slightly smaller than numeric cols so both lines fit
        tabB[(i, 0)].set_text_props(color='#222', weight='bold', fontsize=11.0)
        tabB[(i, 0)].set_height(tabB[(i, 0)].get_height() * 1.4)
    # Match the taller row height on other cells in the same row
    for i in range(1, len([hdr]+tbl_data)):
        for j in range(1, len(hdr)):
            tabB[(i, j)].set_height(tabB[(i, 0)].get_height())
    for i in range(len([hdr]+tbl_data)):
        for j in range(len(hdr)):
            tabB[(i, j)].set_edgecolor('#cfcfcf'); tabB[(i, j)].set_linewidth(0.35)

    # -------------------- Panel C: canonical anchors on strength × log2FC
    bg_sz_c = _det_to_size(pool['det'].values, base=4, scale=42)
    axC.scatter(pool['strength'], pool['log2fc'],
                s=bg_sz_c, c='#555', alpha=0.33, linewidths=0, rasterized=True)
    if len(ANCHORS_DF):
        sizes = _det_to_size(ANCHORS_DF['det'].values, base=25, scale=180)
        axC.scatter(ANCHORS_DF['strength'], ANCHORS_DF['log2fc'], s=sizes,
                    color=CANON_C, edgecolors='white', linewidths=0.7, zorder=3)
        for _, r in ANCHORS_DF.iterrows():
            axC.annotate(r['gene'], (r['strength'], r['log2fc']),
                         xytext=(4,3), textcoords='offset points',
                         fontsize=6.6, color=CANON_C, fontstyle='italic',
                         weight='bold', zorder=4)
    axC.axhline(1.0, color='#888', ls=':', lw=0.5)
    ymax = max(pool_sel['log2fc'].max() if len(pool_sel) else 2.0,
               top_spec['log2fc'].max() if len(top_spec) else 2.0,
               ANCHORS_DF['log2fc'].max() if len(ANCHORS_DF) else 2.0) * 1.05
    _xmax = max(pool['strength'].max() if len(pool) else 0,
                ANCHORS_DF['strength'].max() if len(ANCHORS_DF) else 0)
    xlim = 0.5 if _xmax <= 0.5 else (0.75 if _xmax <= 0.75 else 1.0)
    axC.set_xlim(0, xlim); axC.set_ylim(0, ymax)
    axC.set_xlabel(f'strength in {ct_noun}s (frags/cell)', fontsize=8)
    axC.set_ylabel('log2FC vs next-highest cell type', fontsize=8)
    n_above = int((ANCHORS_DF['log2fc'] >= 1).sum()) if len(ANCHORS_DF) else 0
    axC.set_title(f'C. Canonical {ct_label.lower()} anchors '
                  f'({n_above}/{len(ANCHORS_DF)} at log2FC ≥ 1)',
                  loc='left', fontsize=9.5, pad=6, fontweight='bold', color='#222')
    for sp in ('top','right'): axC.spines[sp].set_visible(False)
    axC.grid(False)
    _draw_size_legend(axC, base=25, scale=180, loc='lower right', color=CANON_C)

    # -------------------- Panel D: lead candidates XY
    bg_sz_d = _det_to_size(pool['det'].values, base=4, scale=42)
    axD.scatter(pool['strength'], pool['log2fc'],
                s=bg_sz_d, c='#555', alpha=0.33, linewidths=0, rasterized=True)
    for sub, color, label in [(top_str,  STR_C,  'Top-15 strength'),
                               (top_spec, SPEC_C, 'Top-15 specificity'),
                               (top_bal,  BAL_C,  'Top-15 balanced')]:
        if len(sub) == 0: continue
        sizes = _det_to_size(sub['det'].values, base=22, scale=120)
        axD.scatter(sub['strength'], sub['log2fc'], s=sizes,
                    color=color, edgecolors='white', linewidths=0.6,
                    zorder=3, label=label)
        for _, r in sub.iterrows():
            axD.annotate(gene_or_coord(r), (r['strength'], r['log2fc']),
                         xytext=(3,2), textcoords='offset points',
                         fontsize=6.0, color=color, zorder=4)
    axD.axhline(1.0, color='#888', ls=':', lw=0.5)
    _d_xmax = max(pool['strength'].max() if len(pool) else 0,
                  top_str['strength'].max() if len(top_str) else 0,
                  top_spec['strength'].max() if len(top_spec) else 0,
                  top_bal['strength'].max() if len(top_bal) else 0)
    d_xlim = 0.5 if _d_xmax <= 0.5 else (0.75 if _d_xmax <= 0.75 else 1.0)
    axD.set_xlim(0, d_xlim)
    d_ymax = max(pool_sel['log2fc'].max() if len(pool_sel) else 2.0,
                 top_spec['log2fc'].max() if len(top_spec) else 2.0) * 1.05
    axD.set_ylim(0, d_ymax)
    axD.set_xlabel(f'strength in {ct_noun}s (frags/cell)', fontsize=8)
    axD.set_ylabel('log2FC vs next-highest cell type', fontsize=8)
    axD.set_title(f'E. Lead candidates — {ct_label}  (dot size = patient det)',
                  loc='left', fontsize=9.5, pad=6, fontweight='bold', color='#222')
    axD.legend(loc='upper right', fontsize=7, frameon=False)
    _draw_size_legend(axD, base=22, scale=120, loc='lower right', color=BAL_C)
    for sp in ('top','right'): axD.spines[sp].set_visible(False)
    axD.grid(False)

    # -------------------- Top-7 tables
    def render_table(ax, tbl, subtitle_text, color):
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
        cols = list(tbl.columns)
        data = [cols] + tbl.values.tolist()
        tab = ax.table(cellText=data, cellLoc='center',
                       bbox=[0.0, 0.0, 1.0, 0.86],
                       colWidths=[0.17, 0.19, 0.07, 0.12, 0.22, 0.17])
        tab.auto_set_font_size(False); tab.set_fontsize(7.4)
        for j in range(len(cols)):
            c = tab[(0, j)]
            c.set_text_props(color='#222', weight='bold')
            c.set_facecolor('#eeeeee'); c.set_height(c.get_height() * 1.15)
        for i in range(1, len(data)):
            if i % 2 == 0:
                for j in range(len(cols)): tab[(i, j)].set_facecolor('#fafafa')
            tab[(i, 0)].set_text_props(color=color, style='italic')
        for i in range(len(data)):
            for j in range(len(cols)):
                tab[(i, j)].set_edgecolor('#cfcfcf'); tab[(i, j)].set_linewidth(0.35)
        ax.text(0.01, 0.92, subtitle_text, transform=ax.transAxes,
                color=color, fontsize=8, style='italic')

    inner_spec = fig.add_axes(boxTabSpec)
    inner_str  = fig.add_axes(boxTabStr)
    render_table(inner_spec, TABLE_SPEC, 'Top-7 Specificity (log2FC)',    SPEC_C)
    render_table(inner_str,  TABLE_STR,  'Top-7 Strength (frags/cell)', STR_C)
    fig.text(TAB_X, row_bots_fr[2] + row_h_fr[2] + 0.005,
             f'D. Top Specificity and Strength Peaks — {ct_label}',
             fontsize=9.5, weight='bold', color='#222', ha='left', va='bottom')

    # -------------------- Panel F: Balanced table
    axE.set_xticks([]); axE.set_yticks([])
    for sp in axE.spines.values(): sp.set_visible(False)
    axE.set_title(f'F. Balanced / lead candidates — top {BAL_TOP_N} by aav_score '
                  f'(det ≥ {int(BAL_DET_MIN*100)}%, ≤{BAL_MAX_PER_GENE} peaks per gene)',
                  loc='left', fontsize=9.5, pad=6, x=0, y=1.02,
                  fontweight='bold', color='#222')
    cols = list(TABLE_BAL.columns)
    data = [cols] + TABLE_BAL.values.tolist()
    tabE = axE.table(cellText=data, cellLoc='center',
                     bbox=[0.0, 0.0, 1.0, 0.94],
                     colWidths=[0.14, 0.17, 0.07, 0.11, 0.22, 0.17])
    tabE.auto_set_font_size(False); tabE.set_fontsize(7.4)
    for j in range(len(cols)):
        c = tabE[(0, j)]
        c.set_text_props(color='#222', weight='bold')
        c.set_facecolor('#eeeeee'); c.set_height(c.get_height() * 1.15)
    for i in range(1, len(data)):
        if i % 2 == 0:
            for j in range(len(cols)): tabE[(i, j)].set_facecolor('#fafafa')
        tabE[(i, 0)].set_text_props(color=BAL_C, style='italic')
    for i in range(len(data)):
        for j in range(len(cols)):
            tabE[(i, j)].set_edgecolor('#cfcfcf'); tabE[(i, j)].set_linewidth(0.35)

    # -------------------- Panel G: dotplot
    cats_order = ['canonical','specificity','strength','balanced']
    cat_color = {'canonical':CANON_C,'specificity':SPEC_C,
                 'strength':STR_C,'balanced':BAL_C}
    gene_order = []; cat_of = {}
    peak_of = {}
    for cat_name in cats_order:
        for cat, g, idx in cats_rows:
            if cat == cat_name and g not in gene_order:
                gene_order.append(g); cat_of[g] = cat; peak_of[g] = idx
    cols_disp = [CT_DISPLAY[c] for c in DOTPLOT_CTS]
    ny = len(gene_order); nx = len(DOTPLOT_CTS)
    xs_grid = np.arange(nx); ys_grid = np.arange(ny)[::-1]
    for i, g in enumerate(gene_order):
        y = ys_grid[i]; pidx = peak_of[g]
        for j, cc in enumerate(DOTPLOT_CTS):
            sub = dot_rows_scored[(dot_rows_scored['peak_idx']==pidx) &
                                  (dot_rows_scored['major_class']==cc)]
            if sub.empty: continue
            d = float(sub['det'].iloc[0]); s = float(sub['strength'].iloc[0])
            sz = 8 + 65*d
            axF.scatter(j, y, s=sz, c=s, cmap='Blues',
                        vmin=0, vmax=0.35, edgecolor='#444', linewidths=0.4)
    axF.set_yticks(ys_grid); axF.set_yticklabels(gene_order, fontsize=6.5)
    for lbl, g in zip(axF.get_yticklabels(), gene_order):
        lbl.set_color(cat_color[cat_of[g]])
    axF.set_xticks(np.arange(nx))
    axF.set_xticklabels(cols_disp, rotation=30, ha='right', fontsize=7)
    axF.set_xlim(-0.5, nx-0.5); axF.set_ylim(-0.5, ny-0.5)
    axF.set_title(f'G. Candidate shortlist × {nx} cell types — dot size = patient det | color = frags/cell',
                  loc='left', fontsize=9.5, pad=6, fontweight='bold', color='#222')
    for sp in ('top','right'): axF.spines[sp].set_visible(False)
    axF.grid(False, which='both'); axF.tick_params(axis='both', which='both', length=0)
    # Strength colorbar — tall, anchored high in the right strip
    size_block_h = 0.055                         # compressed size legend block
    cbar_top_pad = 0.015
    cbar_h = row_h_fr[0] - cbar_top_pad - size_block_h - 0.012
    cbar_y = boxF[1] + size_block_h + 0.012
    cbar_ax = fig.add_axes((LEGEND_X, cbar_y, 0.010, cbar_h))
    sm = plt.cm.ScalarMappable(cmap='Blues', norm=plt.Normalize(vmin=0, vmax=0.35))
    cb = fig.colorbar(sm, cax=cbar_ax); cb.ax.tick_params(labelsize=6)
    fig.text(LEGEND_X - 0.002, cbar_y + cbar_h + 0.003,
             'Strength\n(frags/cell)', fontsize=6.5, color='#444',
             ha='left', va='bottom', weight='bold')

    # Dot-size legend — compressed, directly below the colorbar
    samples = [(1.00, '100%'), (0.80, '80%'), (0.60, '60%')]
    fig.text(LEGEND_X - 0.002, boxF[1] + size_block_h - 0.003,
             'Patient det:', fontsize=6.5, color='#444',
             ha='left', va='top', weight='bold')
    size_ax = fig.add_axes((LEGEND_X, boxF[1], 0.06, size_block_h - 0.010))
    size_ax.set_xlim(0, 1); size_ax.set_ylim(0, 1)
    size_ax.set_xticks([]); size_ax.set_yticks([])
    for sp in size_ax.spines.values(): sp.set_visible(False)
    size_ax.patch.set_alpha(0)
    for i, (d, lab) in enumerate(samples):
        y_frac = 1.0 - (i + 0.5) / len(samples)
        sz = 8 + 65 * d
        size_ax.scatter([0.14], [y_frac], s=sz, c='#1e3f7a',
                        edgecolor='#444', linewidths=0.4, zorder=3)
        size_ax.text(0.38, y_frac, lab, fontsize=6.5, color='#333',
                     ha='left', va='center')

    # -------------------- save
    out_pdf = f'{OUT_DIR}/Figure {fig_num} {ct_label} {TODAY}.pdf'
    out_png = f'{OUT_DIR}/Figure {fig_num} {ct_label} {TODAY}.png'
    plt.savefig(out_pdf, dpi=200, bbox_inches=None)
    plt.savefig(out_png, dpi=180, bbox_inches=None)
    plt.close(fig)
    print(f'Saved: {out_pdf}')
    print(f'       {out_png}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ct', required=True, choices=list(CANONICAL_ANCHORS.keys()))
    ap.add_argument('--fig-num', required=True, help="figure number, e.g. '5'")
    args = ap.parse_args()
    build(args.ct, args.fig_num)


if __name__ == '__main__':
    main()
