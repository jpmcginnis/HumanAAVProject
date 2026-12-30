"""Single-page figure for the five specialty neuronal classes:
Dopaminergic, Noradrenergic, Serotonergic, Cholinergic, Immature neuron.

Layout (portrait 8.5 × 11 in):
  Per class (5 rows × 3 columns):
    A/B/C/D/E.1 — class name + stats banner
    A/B/C/D/E.2 — strength × log2FC scatter with top-5 balanced labeled;
                   any canonical anchor shown in contrasting color
    A/B/C/D/E.3 — top-5 balanced-candidate table
  Bottom (shared, full-width):
    F.          — candidate × class dotplot (top-3 balanced per class +
                   one canonical anchor per class) × 5 classes
"""
from __future__ import annotations
import argparse, datetime, gzip, os
import numpy as np, pandas as pd, polars as pl
import matplotlib.pyplot as plt
from pathlib import Path

plt.rcParams.update({
    'font.family': 'DejaVu Sans',
    'axes.titlesize': 9.0, 'axes.labelsize': 7.5,
    'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})

ATLAS = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas'
SCORED = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/parquets/nb_scored_adult_v13_2026-12-26.parquet'
META = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/metadata/peak_metadata_v13_2026-12-26.parquet'
INV = '/private/tmp/claude-501/s/391426811268/scratchpad/donor_class_inventory.parquet'
MASTER = f'{ATLAS}/metadata/nb_atlas_master_donors.tsv'
TODAY = '2026-12-26'
OUT_DIR = '/Users/jpmcginnis1/Desktop/Normal cortex snATACseq atlas/scoring_v3_rescore_2026-12-26/figures'
os.makedirs(OUT_DIR, exist_ok=True)

CLASSES = ['Dopaminergic','Noradrenergic','Serotonergic','Cholinergic','Immature_neuron']
CLASS_LABEL = {
    'Dopaminergic':'A. Dopaminergic',
    'Noradrenergic':'B. Noradrenergic',
    'Serotonergic':'C. Serotonergic',
    'Cholinergic':'D. Cholinergic',
    'Immature_neuron':'E. Immature neuron',
}
CANONICAL = {
    'Dopaminergic':  ['TH','SLC6A3','SLC18A2','DDC','NR4A2','ALDH1A1'],
    'Noradrenergic': ['PHOX2A','PHOX2B','DBH','SLC6A2','TH'],
    'Serotonergic':  ['TPH2','SLC6A4','FEV','DDC','LMX1B'],
    'Cholinergic':   ['CHAT','SLC5A7','SLC18A3','ACHE'],
    'Immature_neuron':['DCX','NEUROD1','SOX11','DCDC2','DPYSL3'],
}
# Colors
CLASS_COLOR = {
    'Dopaminergic':'#8e3b7a', 'Noradrenergic':'#1e3f7a',
    'Serotonergic':'#c23b22', 'Cholinergic':'#2a8a7a',
    'Immature_neuron':'#e07b00',
}
BAL_C = '#1e3f7a'
CANON_C = '#3a3a3a'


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


def load_balanced(ct, meta, det_min=0.60, max_per_gene=3, top_n=5, strength_cap=None):
    rows = (pl.scan_parquet(SCORED)
        .filter(pl.col('major_class')==ct)
        .select(['peak_idx','patient_detection_rate','strength_wn_v2','log2FC_v2_cpm_bounded'])
        .collect().to_pandas())
    rows['strength_pct_v2'] = rows['strength_wn_v2'].rank(pct=True).fillna(0.0)
    rows['spec_pct_v2']     = rows['log2FC_v2_cpm_bounded'].rank(pct=True).fillna(0.0)
    rows['aav_score_v2']    = 0.5 * (rows['strength_pct_v2'] + rows['spec_pct_v2'])
    df = rows.merge(meta, on='peak_idx', how='left')
    distal = df[df['peak_type']=='distal'].copy()
    distal = _apply_blacklist(distal)
    sel = distal[(distal['log2FC_v2_cpm_bounded']>=1) & (distal['patient_detection_rate']>=0.40)]
    if strength_cap is not None:
        sel_cap = sel[sel['strength_wn_v2']<=strength_cap].copy()
    else:
        sel_cap = sel.copy()
    bal_pool = sel_cap[sel_cap['patient_detection_rate']>=det_min].copy()
    bal_pool = bal_pool.sort_values(['aav_score_v2','patient_detection_rate'], ascending=[False,False])
    bal = (bal_pool.groupby('nearest_gene', group_keys=False).head(max_per_gene)
                    .sort_values(['aav_score_v2','patient_detection_rate'], ascending=[False,False])
                    .head(top_n))
    return sel_cap, bal, len(sel), len(bal_pool)


def canonical_anchor_point(df_all, ct, canonical_list):
    """Return (gene, peak_idx, strength, log2FC, det) for the first canonical anchor
    that has a promoter (|dTSS| <= 2kb) peak in this class, else None."""
    sub = (pl.scan_parquet(SCORED)
        .filter(pl.col('major_class')==ct)
        .select(['peak_idx','patient_detection_rate','strength_wn_v2','log2FC_v2_cpm_bounded'])
        .collect().to_pandas())
    sub = sub.merge(df_all[['peak_idx','nearest_gene','dist_to_tss_signed']], on='peak_idx', how='left')
    sub['abs_tss'] = sub['dist_to_tss_signed'].abs()
    for g in canonical_list:
        promo = sub[(sub['nearest_gene']==g) & (sub['abs_tss']<=2000)]
        if len(promo):
            best = promo.loc[promo['strength_wn_v2'].idxmax()]
            return dict(gene=g, peak_idx=int(best['peak_idx']),
                        strength=float(best['strength_wn_v2']),
                        log2fc=float(best['log2FC_v2_cpm_bounded']),
                        det=float(best['patient_detection_rate']))
    return None


def main():
    print('Loading metadata + inventory...')
    meta = pl.scan_parquet(META).select(['peak_idx','chrom','start','end','nearest_gene','peak_type','dist_to_tss_signed']).collect().to_pandas()
    inv = pl.read_parquet(INV).to_pandas()
    md = pd.read_csv(MASTER, sep='\t')
    adult_main = md[(md['included']=='YES') & (md['track']=='main') & (md['stage']=='adult')]
    ap = set(zip(adult_main['cohort_slug'].astype(str), adult_main['donor_id'].astype(str)))
    ae = set(ap)
    for sid, did in ap:
        if sid.startswith('zen-19-aerts'):
            ae.add((sid, f"{did}_SN")); ae.add((sid, f"{did}_CC"))
    inv_adult = inv[[(s,d) in ae for s,d in zip(inv['study_id'], inv['donor_id'])]]

    # Per-class data
    per_class = {}
    for ct in CLASSES:
        inv_ct = inv_adult[inv_adult['major_class']==ct]
        n_eval = int(inv_ct['evaluable'].sum()); n_total = len(inv_ct)
        sel_cap, bal, n_sel, bal_pool_n = load_balanced(ct, meta)
        anchor = canonical_anchor_point(meta, ct, CANONICAL[ct])
        per_class[ct] = dict(n_eval=n_eval, n_total=n_total, n_sel=n_sel,
                             bal_pool=bal_pool_n, sel_cap=sel_cap, bal=bal, anchor=anchor)
        print(f"  {ct}: {n_eval}/{n_total} donors, {n_sel:,} selective, bal-pool {bal_pool_n:,}")

    # Dotplot shortlist: top-3 balanced per class + 1 canonical anchor per class
    cats_rows = []  # (cat, gene, peak_idx, class_source)
    for ct in CLASSES:
        bal = per_class[ct]['bal']
        for _, r in bal.head(3).iterrows():
            g = r['nearest_gene'] or f"{r['chrom']}:{int(r['start']/1e6)}M"
            cats_rows.append(('balanced', g, int(r['peak_idx']), ct))
        a = per_class[ct]['anchor']
        if a is not None:
            cats_rows.append(('canonical', a['gene'], a['peak_idx'], ct))
    # Dedupe gene within category (keep first)
    seen = set(); unique_rows = []
    for cat, g, pidx, src in cats_rows:
        key = (cat, g)
        if key in seen: continue
        seen.add(key); unique_rows.append((cat, g, pidx, src))
    short_idx = [pidx for _, _, pidx, _ in unique_rows]

    # Pull (det, strength_wn_v2) for these peak_idx × all 5 classes
    dot = (pl.scan_parquet(SCORED)
        .filter(pl.col('peak_idx').is_in(short_idx))
        .filter(pl.col('major_class').is_in(CLASSES))
        .select(['peak_idx','major_class','patient_detection_rate','strength_wn_v2'])
        .collect().to_pandas())

    # --- Figure layout
    fig_w, fig_h = 8.5, 11.0
    fig = plt.figure(figsize=(fig_w, fig_h))
    print(f"\nBuilding {fig_w}×{fig_h} figure...")

    TOP = 0.975; BOT = 0.06
    LEFT = 0.055; RIGHT = 0.97
    DOT_H = 0.22  # fraction of fig_h for dotplot strip (taller — needs room)
    DOT_TOP_GAP = 0.045
    # Rows: per-class area above dotplot
    rows_area_top = TOP
    rows_area_bot = BOT + DOT_H + DOT_TOP_GAP
    rows_area_h = rows_area_top - rows_area_bot
    n = len(CLASSES)
    ROW_H = rows_area_h / n
    ROW_GAP_FRAC = 0.24    # more vertical breathing room between rows
    ROW_INNER_H = ROW_H * (1 - ROW_GAP_FRAC)
    # Per-row horizontal: wider stats so long lines don't overflow into scatter
    COL1_W = 0.235
    COL2_W = 0.28
    COL3_W = 1.0 - LEFT - (1-RIGHT) - COL1_W - COL2_W - 0.03

    for i, ct in enumerate(CLASSES):
        row_bot = rows_area_top - (i+1)*ROW_H + ROW_H*ROW_GAP_FRAC/2
        data = per_class[ct]
        color = CLASS_COLOR[ct]

        # --- Panel label + stats (col 1)
        axL = fig.add_axes([LEFT, row_bot, COL1_W, ROW_INNER_H])
        axL.axis('off')
        axL.text(0.0, 0.92, CLASS_LABEL[ct], transform=axL.transAxes,
                 fontsize=10.5, color='#222', weight='bold', va='top')
        # Short stats — one metric per line, no overrun
        stats = [
            f"{data['n_eval']} donor samples",
            f"{data['n_sel']:,} selective peaks",
            f"{data['bal_pool']:,} balanced pool (det ≥ 60%)",
        ]
        axL.text(0.0, 0.72, '\n'.join(stats), transform=axL.transAxes,
                 fontsize=7.2, color='#333', va='top', linespacing=1.55)

        # --- Scatter (col 2): strength × log2FC with top-5 balanced + canonical
        axS = fig.add_axes([LEFT+COL1_W+0.025, row_bot, COL2_W, ROW_INNER_H])
        bg = data['sel_cap']
        axS.scatter(bg['strength_wn_v2'], bg['log2FC_v2_cpm_bounded'],
                    s=2.5, c='#888', alpha=0.25, linewidths=0, rasterized=True)
        # top-5 balanced — stagger label offsets to avoid stacking
        offsets = [(4, 3), (4, -6), (-4, 6), (-4, -8), (6, 10)]
        for k, (_, r) in enumerate(data['bal'].iterrows()):
            ha = 'left' if offsets[k % 5][0] > 0 else 'right'
            axS.scatter(r['strength_wn_v2'], r['log2FC_v2_cpm_bounded'], s=28,
                        color=color, edgecolors='white', linewidths=0.5, zorder=3)
            axS.annotate(r['nearest_gene'] or '', (r['strength_wn_v2'], r['log2FC_v2_cpm_bounded']),
                         xytext=offsets[k % 5], textcoords='offset points',
                         fontsize=5.6, color=color, zorder=4, ha=ha)
        # canonical anchor — label placement away from plot area
        if data['anchor']:
            a = data['anchor']
            axS.scatter(a['strength'], a['log2fc'], s=42,
                        color=CANON_C, edgecolors='white', linewidths=0.6, zorder=5, marker='D')
            # Choose offset based on position: label up-left if near right/bottom edge
            lx = 5 if a['strength'] < 1.5 else -5
            ly = -10 if a['log2fc'] > 0.5 else 10
            lha = 'left' if lx > 0 else 'right'
            axS.annotate(a['gene'], (a['strength'], a['log2fc']),
                         xytext=(lx, ly), textcoords='offset points',
                         fontsize=6.0, color=CANON_C, style='italic', weight='bold',
                         zorder=6, ha=lha)
        axS.axhline(1.0, color='#888', ls=':', lw=0.4)
        axS.set_xlim(0, 2.0)
        ymax = max(2.0, (data['bal']['log2FC_v2_cpm_bounded'].max() if len(data['bal']) else 2.0) * 1.15)
        axS.set_ylim(0, ymax)
        # Shorter labels + smaller font so they don't collide; bigger labelpad keeps them outside the plot
        axS.set_xlabel('strength', fontsize=6.3, labelpad=2)
        axS.set_ylabel('log2FC', fontsize=6.3, labelpad=3)
        for sp in ('top','right'): axS.spines[sp].set_visible(False)
        axS.grid(False)
        axS.tick_params(axis='both', which='both', length=2, labelsize=5.8)

        # --- Table (col 3): top-5 balanced
        axT = fig.add_axes([LEFT+COL1_W+0.025+COL2_W+0.02, row_bot, COL3_W, ROW_INNER_H])
        axT.axis('off')
        cols = ['Gene','Chrom:Mb','Log2FC','Strength','Det%']
        rows = []
        for _, r in data['bal'].iterrows():
            rows.append([
                r['nearest_gene'] or '',
                f"{r['chrom']}:{(r['start']+r['end'])/2/1e6:.2f}",
                f"{r['log2FC_v2_cpm_bounded']:+.2f}",
                f"{r['strength_wn_v2']:.2f}",
                f"{int(r['patient_detection_rate']*100)}%",
            ])
        if not rows:
            rows.append(['—','—','—','—','—'])
        tab = axT.table(cellText=[cols]+rows, cellLoc='center',
                        bbox=[0,0,1,1], colWidths=[0.28,0.24,0.14,0.18,0.16])
        tab.auto_set_font_size(False); tab.set_fontsize(7.0)
        for j in range(len(cols)):
            c = tab[(0,j)]
            c.set_text_props(color='#222', weight='bold'); c.set_facecolor('#eeeeee')
        for ii in range(1, len(rows)+1):
            if ii % 2 == 0:
                for j in range(len(cols)): tab[(ii,j)].set_facecolor('#fafafa')
            tab[(ii,0)].set_text_props(color=color, style='italic')
        for ii in range(len(rows)+1):
            for j in range(len(cols)):
                tab[(ii,j)].set_edgecolor('#cfcfcf'); tab[(ii,j)].set_linewidth(0.35)

    # --- Dotplot strip (bottom)
    dot_y = BOT
    dot_h = DOT_H - 0.03   # leave room below the F. title at top
    axD = fig.add_axes([LEFT+0.09, dot_y, (RIGHT-LEFT)-0.20, dot_h])
    # Organize rows
    cats_order = ['canonical','balanced']
    cat_color = {'canonical':CANON_C, 'balanced':BAL_C}
    gene_order = []; cat_of = {}; peak_of = {}; src_of = {}
    for cat_name in cats_order:
        for cat, g, pidx, src in unique_rows:
            if cat == cat_name and g not in gene_order:
                gene_order.append(g); cat_of[g] = cat; peak_of[g] = pidx; src_of[g] = src
    class_disp = ['Dopaminergic','Noradrenergic','Serotonergic','Cholinergic','Immature']
    nx = len(CLASSES); ny = len(gene_order)
    xs_grid = np.arange(nx); ys_grid = np.arange(ny)[::-1]
    for i, g in enumerate(gene_order):
        y = ys_grid[i]; pidx = peak_of[g]
        for j, cc in enumerate(CLASSES):
            sub = dot[(dot['peak_idx']==pidx) & (dot['major_class']==cc)]
            if sub.empty: continue
            d = float(sub['patient_detection_rate'].iloc[0])
            s = float(sub['strength_wn_v2'].iloc[0])
            sz = 8 + 60*d
            axD.scatter(j, y, s=sz, c=s, cmap='Blues',
                        vmin=0, vmax=0.5, edgecolor='#444', linewidths=0.4)
    axD.set_yticks(ys_grid); axD.set_yticklabels(gene_order, fontsize=6.5)
    for lbl, g in zip(axD.get_yticklabels(), gene_order):
        lbl.set_color(cat_color[cat_of[g]])
    axD.set_xticks(np.arange(nx))
    axD.set_xticklabels(class_disp, rotation=25, ha='right', fontsize=7)
    axD.set_xlim(-0.5, nx-0.5); axD.set_ylim(-0.5, ny-0.5)
    # F. title: positioned clearly ABOVE the dotplot panel, with its own row
    fig.text(LEFT, dot_y + dot_h + 0.015,
             'F. Candidate shortlist (top-3 balanced + canonical anchor per class) × 5 specialty classes',
             fontsize=9.0, fontweight='bold', color='#222', ha='left', va='bottom')
    for sp in ('top','right'): axD.spines[sp].set_visible(False)
    axD.grid(False); axD.tick_params(axis='both', which='both', length=0)
    # Colorbar — tucked compactly to the right of the dotplot, below the F. title
    cbar_x = LEFT + (RIGHT - LEFT) - 0.095
    cbar_ax = fig.add_axes([cbar_x, dot_y + 0.02, 0.010, dot_h - 0.06])
    sm = plt.cm.ScalarMappable(cmap='Blues', norm=plt.Normalize(vmin=0, vmax=0.5))
    cb = fig.colorbar(sm, cax=cbar_ax); cb.ax.tick_params(labelsize=5.8)
    fig.text(cbar_x + 0.028, dot_y + dot_h - 0.008,
             'Strength\n(frags/cell)', fontsize=5.8, color='#444',
             ha='left', va='top', weight='bold')

    # Save
    out_pdf = f'{OUT_DIR}/Figure 12 Specialty neuronal classes {TODAY}.pdf'
    out_png = f'{OUT_DIR}/Figure 12 Specialty neuronal classes {TODAY}.png'
    plt.savefig(out_pdf, dpi=200, bbox_inches=None)
    plt.savefig(out_png, dpi=200, bbox_inches=None)
    plt.close(fig)
    print(f'Saved: {out_pdf}')
    print(f'       {out_png}')


if __name__ == '__main__':
    main()
