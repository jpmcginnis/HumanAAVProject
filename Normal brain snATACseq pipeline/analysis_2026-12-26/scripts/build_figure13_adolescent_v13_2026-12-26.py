"""Figure 13 — Adolescent atlas (one page, portrait 8.5 × 11 in).

Layout:
  A. Lead (atlas-level): adult vs adolescent log2FC scatter for the top-balanced
     candidates in adolescent (same peak_idx across stages). Points above the
     y = x diagonal indicate sharper log2FC in adolescent.
  B. Microglia highlight — strength × log2FC + top-5 balanced table
  C. Oligodendrocyte highlight
  D. Excitatory highlight
  E. Candidate shortlist (top-3 balanced per class + 1 canonical anchor per
     class) × 7 adolescent cell types dotplot
"""
from __future__ import annotations
import datetime, gzip, os
import numpy as np, pandas as pd, polars as pl
import matplotlib.pyplot as plt

plt.rcParams.update({
    'font.family': 'DejaVu Sans',
    'axes.titlesize': 9.0, 'axes.labelsize': 7.5,
    'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})

ATLAS = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas'
ADOLESCENT = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adolescent_v13_2026-12-26.parquet'
ADULT = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adult_v13_2026-12-26.parquet'
META = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/metadata/peak_metadata_v13_2026-12-26.parquet'
INV = '/private/tmp/claude-501/s/391426811268/scratchpad/donor_class_inventory.parquet'
MASTER = f'{ATLAS}/metadata/nb_atlas_master_donors.tsv'
TODAY = '2026-12-27'
OUT_DIR = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/figures'
os.makedirs(OUT_DIR, exist_ok=True)

CLASSES = ['Excitatory','Inhibitory','Astrocyte','Oligodendrocyte','OPC','Microglia','Endothelial']
CLASS_COLOR = {
    'Excitatory':'#1e3f7a', 'Inhibitory':'#c23b22',
    'Astrocyte':'#2a8a7a', 'Oligodendrocyte':'#8e3b7a',
    'OPC':'#e07b00', 'Microglia':'#6b5b95', 'Endothelial':'#3a7b3a',
}
CANONICAL = {
    'Microglia':       ['P2RY12','TMEM119','CX3CR1','CSF1R','C1QA','HEXB','TREM2','TYROBP','ITGAM'],
    'Oligodendrocyte': ['MBP','MOG','PLP1','MAG','MOBP','CNP','CLDN11','MAL','OLIG1','OLIG2'],
    'Excitatory':      ['RBFOX3','SYP','SYT1','SNAP25','SLC17A7','GRIN1','CAMK2A','NEUROD6','NEUROD2'],
    'Astrocyte':       ['GFAP','AQP4','SLC1A2','SLC1A3','ALDH1L1','S100B','GJA1','APOE','CLU','FGFR3'],
    'Endothelial':     ['PECAM1','CLDN5','VWF','CDH5','FLT1','KDR'],
    'Inhibitory':      ['GAD1','GAD2','SLC32A1','DLX1','DLX5','DLX6','LHX6','PVALB','SST','VIP'],
    'OPC':             ['PDGFRA','CSPG4','SOX10','OLIG2','OLIG1','MEGF11','BCAN'],
}
HIGHLIGHT = ['Microglia','Oligodendrocyte','Excitatory']
HIGHLIGHT_PANEL = {'Microglia':'B','Oligodendrocyte':'C','Excitatory':'D'}
BAL_C = '#1e3f7a'; CANON_C = '#3a3a3a'


def load_scored(path, ct, meta):
    rows = (pl.scan_parquet(path).filter(pl.col('major_class')==ct)
        .select(['peak_idx','patient_detection_rate','strength_wn_v2','log2FC_v2','aav_score_v2'])
        .collect().to_pandas())
    df = rows.merge(meta, on='peak_idx', how='left')
    return df


# Dec 24 blacklist: ENCODE hg38 v2 (ENCFF356LFX) + MALAT1/NEAT1 supplemental.
_BLACKLIST_BED = None
def _load_blacklist():
    global _BLACKLIST_BED
    if _BLACKLIST_BED is not None:
        return _BLACKLIST_BED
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


def balanced(df, det_min=0.60, max_per_gene=3, top_n=5, strength_cap=None):
    distal = df[df['peak_type']=='distal'].copy()
    distal = _apply_blacklist(distal)
    sel = distal[(distal['log2FC_v2']>=1) & (distal['patient_detection_rate']>=0.40)]
    if strength_cap is not None:
        sel_cap = sel[sel['strength_wn_v2']<=strength_cap].copy()
    else:
        sel_cap = sel.copy()
    pool = sel_cap[sel_cap['patient_detection_rate']>=det_min].copy()
    pool = pool.sort_values(['aav_score_v2','patient_detection_rate'], ascending=[False,False])
    top = (pool.groupby('nearest_gene', group_keys=False).head(max_per_gene)
                .sort_values(['aav_score_v2','patient_detection_rate'], ascending=[False,False])
                .head(top_n))
    return sel_cap, top, len(sel), len(pool)


def canonical_anchor(df, canonical_list):
    sub = df.copy()
    sub['abs_tss'] = sub['dist_to_tss_signed'].abs()
    for g in canonical_list:
        promo = sub[(sub['nearest_gene']==g) & (sub['abs_tss']<=2000)]
        if len(promo):
            best = promo.loc[promo['strength_wn_v2'].idxmax()]
            return dict(gene=g, peak_idx=int(best['peak_idx']),
                        strength=float(best['strength_wn_v2']),
                        log2fc=float(best['log2FC_v2']),
                        det=float(best['patient_detection_rate']))
    return None


def stats_for_class(meta, path, inv_stage, ct):
    df = load_scored(path, ct, meta)
    inv_ct = inv_stage[inv_stage['major_class']==ct]
    n_eval = int(inv_ct['evaluable'].sum())
    sel_cap, bal, n_sel, bal_pool_n = balanced(df)
    anchor = canonical_anchor(df, CANONICAL.get(ct, []))
    return dict(df=df, sel_cap=sel_cap, bal=bal, n_sel=n_sel,
                bal_pool=bal_pool_n, n_eval=n_eval, anchor=anchor)


def main():
    print('Loading meta + inventory…')
    meta = pl.scan_parquet(META).select(['peak_idx','chrom','start','end','nearest_gene','peak_type','dist_to_tss_signed']).collect().to_pandas()
    inv = pl.read_parquet(INV).to_pandas()
    md = pd.read_csv(MASTER, sep='\t')
    md_ado = md[(md['included']=='YES') & (md['track']=='main') & (md['stage']=='adolescent')]
    pairs = set(zip(md_ado['cohort_slug'].astype(str), md_ado['donor_id'].astype(str)))
    inv_stage = inv[[(s,d) in pairs for s,d in zip(inv['study_id'], inv['donor_id'])]]

    per_class = {ct: stats_for_class(meta, ADOLESCENT, inv_stage, ct) for ct in CLASSES}

    # ---- Panel A data: adult vs adolescent log2FC for adolescent top-balanced peaks
    # For each class, take adolescent top-15 balanced peaks (by aav_score), look up
    # adult log2FC_v2 for the SAME peak_idx and SAME class.
    print('Building Panel A (adult vs adolescent sharpening) data…')
    panelA_rows = []
    for ct in CLASSES:
        _, bal15, _, _ = balanced(per_class[ct]['df'], top_n=15)
        if len(bal15) == 0: continue
        pidx_list = bal15['peak_idx'].astype(int).tolist()
        # adult v1.3 uses log2FC_v2_cpm_bounded; alias to log2FC_v2 for downstream
        adult = (pl.scan_parquet(ADULT)
            .filter((pl.col('major_class')==ct) & (pl.col('peak_idx').is_in(pidx_list)))
            .select(['peak_idx', pl.col('log2FC_v2_cpm_bounded').alias('log2FC_v2')])
            .collect().to_pandas().set_index('peak_idx')['log2FC_v2'].to_dict())
        for _, r in bal15.iterrows():
            adult_lfc = adult.get(int(r['peak_idx']), None)
            if adult_lfc is None or pd.isna(adult_lfc): continue
            panelA_rows.append(dict(ct=ct, gene=r['nearest_gene'] or '',
                                     ado_lfc=float(r['log2FC_v2']), adult_lfc=float(adult_lfc)))
    panelA_df = pd.DataFrame(panelA_rows)

    # ---- Panel E dotplot shortlist
    cats_rows = []
    for ct in CLASSES:
        bal3 = per_class[ct]['bal'].head(3)
        for _, r in bal3.iterrows():
            g = r['nearest_gene'] or f"{r['chrom']}:{int(r['start']/1e6)}M"
            cats_rows.append(('balanced', g, int(r['peak_idx']), ct))
        a = per_class[ct]['anchor']
        if a is not None:
            cats_rows.append(('canonical', a['gene'], a['peak_idx'], ct))
    seen = set(); unique_rows = []
    for row in cats_rows:
        key = (row[0], row[1])
        if key in seen: continue
        seen.add(key); unique_rows.append(row)
    short_idx = [p for _,_,p,_ in unique_rows]
    dot = (pl.scan_parquet(ADOLESCENT)
        .filter(pl.col('peak_idx').is_in(short_idx))
        .filter(pl.col('major_class').is_in(CLASSES))
        .select(['peak_idx','major_class','patient_detection_rate','strength_wn_v2'])
        .collect().to_pandas())

    # ---- Figure
    fig_w, fig_h = 8.5, 11.0
    fig = plt.figure(figsize=(fig_w, fig_h))
    print(f'Building {fig_w}×{fig_h} figure…')
    TOP, BOT, LEFT, RIGHT = 0.975, 0.055, 0.065, 0.97

    # Panel A: top of page, full width, ~3 in tall
    A_h_in = 3.0; A_h = A_h_in / fig_h
    A_box = [LEFT, TOP - A_h, RIGHT - LEFT, A_h]
    axA = fig.add_axes(A_box)
    axA.scatter(panelA_df['adult_lfc'], panelA_df['ado_lfc'],
                c=[CLASS_COLOR[c] for c in panelA_df['ct']],
                s=28, alpha=0.8, edgecolors='white', linewidths=0.4, zorder=3)
    # Diagonal y=x
    lo = min(panelA_df['adult_lfc'].min(), panelA_df['ado_lfc'].min()) - 0.5
    hi = max(panelA_df['adult_lfc'].max(), panelA_df['ado_lfc'].max()) + 0.5
    axA.plot([lo, hi], [lo, hi], color='#888', ls='--', lw=0.6, zorder=1)
    # Label only top-2 sharpening per class (biggest ado - adult gap), unique genes
    panelA_df = panelA_df.assign(delta=panelA_df['ado_lfc'] - panelA_df['adult_lfc'])
    label_rows = (panelA_df.sort_values('delta', ascending=False)
                           .drop_duplicates('gene')
                           .groupby('ct', group_keys=False).head(2))
    for _, r in label_rows.iterrows():
        axA.annotate(f"{r['gene']} ({r['ct'][:3]})",
                     (r['adult_lfc'], r['ado_lfc']),
                     xytext=(4, 3), textcoords='offset points',
                     fontsize=5.8, color=CLASS_COLOR[r['ct']])
    axA.set_xlim(lo, hi); axA.set_ylim(lo, hi)
    axA.set_xlabel('log2FC in adult (same peak, same class)', fontsize=8)
    axA.set_ylabel('log2FC in adolescent', fontsize=8)
    axA.set_title('A. Adolescent sharpens log2FC at shared enhancer anchors (points above y=x are sharper in adolescent)',
                  loc='left', fontsize=9.2, fontweight='bold', color='#222', pad=5)
    for sp in ('top','right'): axA.spines[sp].set_visible(False)
    # Legend
    legend_handles = [plt.scatter([],[], s=30, color=CLASS_COLOR[c], edgecolors='white', label=c)
                      for c in CLASSES]
    axA.legend(handles=legend_handles, loc='lower right', fontsize=6.5,
               frameon=True, ncol=2, title='Cell class', title_fontsize=7)

    # Panels B/C/D: 3 class rows below Panel A
    # Dotplot (E) at bottom
    DOT_H = 0.185
    DOT_TOP_GAP = 0.03
    rows_area_top = A_box[1] - 0.025
    rows_area_bot = BOT + DOT_H + DOT_TOP_GAP
    rows_area_h = rows_area_top - rows_area_bot
    n = len(HIGHLIGHT)
    ROW_H = rows_area_h / n
    ROW_GAP_FRAC = 0.22
    ROW_INNER_H = ROW_H * (1 - ROW_GAP_FRAC)
    COL1_W = 0.22      # label + stats
    COL2_W = 0.28      # scatter
    COL3_W = 1.0 - LEFT - (1-RIGHT) - COL1_W - COL2_W - 0.035

    for i, ct in enumerate(HIGHLIGHT):
        row_bot = rows_area_top - (i+1)*ROW_H + ROW_H*ROW_GAP_FRAC/2
        data = per_class[ct]
        color = CLASS_COLOR[ct]

        # Stats column
        axL = fig.add_axes([LEFT, row_bot, COL1_W, ROW_INNER_H])
        axL.axis('off')
        axL.text(0.0, 0.92, f"{HIGHLIGHT_PANEL[ct]}. {ct}", transform=axL.transAxes,
                 fontsize=10.5, color='#222', weight='bold', va='top')
        stats = [
            f"{data['n_eval']} donor samples",
            f"{data['n_sel']:,} selective peaks",
            f"{data['bal_pool']:,} balanced pool (det ≥ 60%)",
        ]
        axL.text(0.0, 0.72, '\n'.join(stats), transform=axL.transAxes,
                 fontsize=7.2, color='#333', va='top', linespacing=1.55)

        # Scatter
        axS = fig.add_axes([LEFT+COL1_W+0.025, row_bot, COL2_W, ROW_INNER_H])
        bg = data['sel_cap']
        axS.scatter(bg['strength_wn_v2'], bg['log2FC_v2'],
                    s=2.5, c='#888', alpha=0.25, linewidths=0, rasterized=True)
        offsets = [(4,3),(4,-6),(-4,6),(-4,-8),(6,10)]
        labeled = set()
        for k, (_, r) in enumerate(data['bal'].iterrows()):
            axS.scatter(r['strength_wn_v2'], r['log2FC_v2'], s=28,
                        color=color, edgecolors='white', linewidths=0.5, zorder=3)
            g = r['nearest_gene'] or ''
            if g and g not in labeled:
                ha = 'left' if offsets[k%5][0] > 0 else 'right'
                axS.annotate(g, (r['strength_wn_v2'], r['log2FC_v2']),
                             xytext=offsets[k%5], textcoords='offset points',
                             fontsize=5.6, color=color, ha=ha, zorder=4)
                labeled.add(g)
        if data['anchor']:
            a = data['anchor']
            axS.scatter(a['strength'], a['log2fc'], s=42,
                        color=CANON_C, edgecolors='white', linewidths=0.6, zorder=5, marker='D')
            lx = 5 if a['strength'] < 1.5 else -5
            ly = -10 if a['log2fc'] > 0.5 else 10
            axS.annotate(a['gene'], (a['strength'], a['log2fc']),
                         xytext=(lx, ly), textcoords='offset points',
                         fontsize=6.0, color=CANON_C, style='italic', weight='bold',
                         ha=('left' if lx>0 else 'right'), zorder=6)
        axS.axhline(1.0, color='#888', ls=':', lw=0.4)
        axS.set_xlim(0, 2.0)
        ymax = max(2.0, (data['bal']['log2FC_v2'].max() if len(data['bal']) else 2.0) * 1.15)
        axS.set_ylim(0, ymax)
        axS.set_xlabel('strength', fontsize=6.3, labelpad=2)
        axS.set_ylabel('log2FC', fontsize=6.3, labelpad=3)
        for sp in ('top','right'): axS.spines[sp].set_visible(False)
        axS.tick_params(axis='both', which='both', length=2, labelsize=5.8)

        # Table
        axT = fig.add_axes([LEFT+COL1_W+0.025+COL2_W+0.02, row_bot, COL3_W, ROW_INNER_H])
        axT.axis('off')
        cols = ['Gene','Chrom:Mb','Log2FC','Strength','Det%']
        trows = []
        for _, r in data['bal'].iterrows():
            trows.append([r['nearest_gene'] or '',
                          f"{r['chrom']}:{(r['start']+r['end'])/2/1e6:.2f}",
                          f"{r['log2FC_v2']:+.2f}", f"{r['strength_wn_v2']:.2f}",
                          f"{int(r['patient_detection_rate']*100)}%"])
        if not trows: trows.append(['—']*5)
        tab = axT.table(cellText=[cols]+trows, cellLoc='center',
                        bbox=[0,0,1,1], colWidths=[0.28,0.24,0.14,0.18,0.16])
        tab.auto_set_font_size(False); tab.set_fontsize(7.0)
        for j in range(len(cols)):
            c = tab[(0,j)]
            c.set_text_props(color='#222', weight='bold'); c.set_facecolor('#eeeeee')
        for ii in range(1, len(trows)+1):
            if ii % 2 == 0:
                for j in range(len(cols)): tab[(ii,j)].set_facecolor('#fafafa')
            tab[(ii,0)].set_text_props(color=color, style='italic')
        for ii in range(len(trows)+1):
            for j in range(len(cols)):
                tab[(ii,j)].set_edgecolor('#cfcfcf'); tab[(ii,j)].set_linewidth(0.35)

    # Dotplot (Panel E, full width)
    dot_y = BOT
    dot_h = DOT_H - 0.03
    axD = fig.add_axes([LEFT+0.11, dot_y, (RIGHT-LEFT)-0.22, dot_h])
    cats_order = ['canonical','balanced']
    cat_color = {'canonical':CANON_C, 'balanced':BAL_C}
    gene_order = []; cat_of = {}; peak_of = {}
    for cat_name in cats_order:
        for cat, g, pidx, src in unique_rows:
            if cat == cat_name and g not in gene_order:
                gene_order.append(g); cat_of[g] = cat; peak_of[g] = pidx
    nx = len(CLASSES); ny = len(gene_order)
    ys_grid = np.arange(ny)[::-1]
    for i, g in enumerate(gene_order):
        y = ys_grid[i]; pidx = peak_of[g]
        for j, cc in enumerate(CLASSES):
            sub = dot[(dot['peak_idx']==pidx) & (dot['major_class']==cc)]
            if sub.empty: continue
            d = float(sub['patient_detection_rate'].iloc[0])
            s = float(sub['strength_wn_v2'].iloc[0])
            sz = 8 + 60*d
            axD.scatter(j, y, s=sz, c=s, cmap='Blues',
                        vmin=0, vmax=0.8, edgecolor='#444', linewidths=0.4)
    axD.set_yticks(ys_grid); axD.set_yticklabels(gene_order, fontsize=6.3)
    for lbl, g in zip(axD.get_yticklabels(), gene_order):
        lbl.set_color(cat_color[cat_of[g]])
    axD.set_xticks(np.arange(nx))
    axD.set_xticklabels(CLASSES, rotation=25, ha='right', fontsize=7)
    axD.set_xlim(-0.5, nx-0.5); axD.set_ylim(-0.5, ny-0.5)
    for sp in ('top','right'): axD.spines[sp].set_visible(False)
    axD.tick_params(axis='both', which='both', length=0)
    fig.text(LEFT, dot_y + dot_h + 0.015,
             'E. Candidate shortlist (top-3 balanced + canonical anchor per class) × 7 adolescent cell types',
             fontsize=9.0, fontweight='bold', color='#222', ha='left', va='bottom')
    # Colorbar
    cbar_x = LEFT + (RIGHT-LEFT) - 0.095
    cbar_ax = fig.add_axes([cbar_x, dot_y + 0.02, 0.010, dot_h - 0.06])
    sm = plt.cm.ScalarMappable(cmap='Blues', norm=plt.Normalize(vmin=0, vmax=0.8))
    cb = fig.colorbar(sm, cax=cbar_ax); cb.ax.tick_params(labelsize=5.8)
    fig.text(cbar_x + 0.028, dot_y + dot_h - 0.008,
             'Strength\n(frags/cell)', fontsize=5.8, color='#444',
             ha='left', va='top', weight='bold')

    out_pdf = f'{OUT_DIR}/Figure 13 Adolescent atlas {TODAY}.pdf'
    out_png = f'{OUT_DIR}/Figure 13 Adolescent atlas {TODAY}.png'
    plt.savefig(out_pdf, dpi=200, bbox_inches=None)
    plt.savefig(out_png, dpi=200, bbox_inches=None)
    plt.close(fig)
    print(f'Saved: {out_pdf}')
    print(f'       {out_png}')


if __name__ == '__main__':
    main()
