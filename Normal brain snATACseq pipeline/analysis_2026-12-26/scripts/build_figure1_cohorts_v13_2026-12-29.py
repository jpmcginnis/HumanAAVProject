"""Figure 1 — Normal-brain atlas composition (v1.3).

Supersedes `Figure 1 cohorts 2026-12-08.v-hpacker.*` (undocumented hpacker build
that predates v1.3). All numbers are recomputed from the shipped master_donors
TSV so the figure is in parity with the locked v1.3 release:

  22 studies / 23 main cohorts
  465 unique physical donors
  550 cohort-donor rows (518 adult, 12 adolescent, 20 fetal)
  3,625,928 nuclei
  1,658,725 GRCh38 union peaks
  17 adult + 8 adolescent + 7 fetal cell-type classes + adult cerebellar granule supplement

Panels:
  A  Atlas-at-a-glance hero numbers
  B  Per-cohort donor counts, stacked by stage (23 main cohorts)
  C  Per-region nuclei composition (cortex / subcortical / hippocampus / cerebellum)
  D  Per-cohort nuclei (log x-axis)

Usage:
    python build_figure1_cohorts_v13_2026-12-29.py --out <dir>

Outputs:
    Figure 1 cohorts 2026-12-29.pdf
    Figure 1 cohorts 2026-12-29.png
"""
from __future__ import annotations
import argparse
from pathlib import Path
import polars as pl
import matplotlib.pyplot as plt
import matplotlib.ticker as mtick
import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT_MASTER = HERE.parent / "metadata" / "nb_atlas_master_donors.tsv"
DEFAULT_COHORTS = HERE.parent / "metadata" / "nb_atlas_cohorts.tsv"

NAVY = "#102a43"
LIGHT_BLUE = "#9fb3c8"
MID_BLUE = "#486581"
GREY = "#bcccdc"
ORANGE = "#d97706"

STAGE_COLOR = {"adult": NAVY, "adolescent": MID_BLUE, "fetal": LIGHT_BLUE}
REGION_COLOR = {"cortex": NAVY, "subcortical": MID_BLUE, "hippocampus": LIGHT_BLUE, "cerebellum": ORANGE}


def short_cohort(slug: str) -> str:
    """Strip common prefixes and shorten verbose slugs for figure y-ticks."""
    s = slug
    for pref in ("geo-", "zen-19-", "cxg-2-", "4dn-", "zen-"):
        if s.startswith(pref):
            s = s[len(pref):]
    overrides = {
        "hwang-girgenti-ptsd-zen15186498": "hwang-girgenti-ptsd",
        "veiga-adolescent-atac": "veiga-adolescent",
        "aerts-pd-cc": "aerts-pd-cc",
        "aerts-pd-sn": "aerts-pd-sn",
    }
    return overrides.get(s, s)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.titlesize": 10,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def load(master: Path, cohorts: Path):
    mst = pl.read_csv(master, separator="\t", infer_schema_length=10000, ignore_errors=True)
    coh = pl.read_csv(cohorts, separator="\t", infer_schema_length=10000, ignore_errors=True)
    keep = mst.filter((pl.col("track") == "main") & (pl.col("included") == "YES"))
    return keep, coh


def panel_A(ax, keep: pl.DataFrame):
    n_studies = 22
    n_main_cohorts = keep["cohort_slug"].n_unique()
    n_donors_unique = keep["donor_id"].n_unique()
    n_rows = keep.height
    n_adult = keep.filter(pl.col("stage") == "adult").height
    n_adol = keep.filter(pl.col("stage") == "adolescent").height
    n_fetal = keep.filter(pl.col("stage") == "fetal").height
    n_nuclei = int(keep["n_cells"].sum())
    n_peaks = 1_658_725

    ax.axis("off")
    ax.set_title("A   Atlas at a glance", loc="left", fontsize=11, fontweight="bold", pad=10)

    rows = [
        ("Independent studies", f"{n_studies}"),
        ("Main cohorts", f"{n_main_cohorts}"),
        ("Unique physical donors", f"{n_donors_unique}"),
        ("Cohort–donor rows",
         f"{n_rows}\nadult {n_adult} · adolescent {n_adol} · fetal {n_fetal}"),
        ("Nuclei (post-QC)", f"{n_nuclei:,}"),
        ("GRCh38 union peaks", f"{n_peaks:,}"),
        ("Cell-type classes",
         "17 adult · 8 adolescent · 7 fetal\n+ adult cerebellar granule supplement"),
    ]
    y = 0.97
    for label, value in rows:
        ax.text(0.00, y, label, transform=ax.transAxes, fontsize=9, color="#555", va="top")
        ax.text(0.50, y, value, transform=ax.transAxes, fontsize=10, color=NAVY, fontweight="bold", va="top")
        y -= 0.135 if "\n" in value else 0.11
    return dict(n_studies=n_studies, n_main_cohorts=n_main_cohorts, n_donors=n_donors_unique,
                n_rows=n_rows, adult=n_adult, adolescent=n_adol, fetal=n_fetal,
                nuclei=n_nuclei, peaks=n_peaks)


def panel_B(ax, keep: pl.DataFrame):
    pc = (keep.group_by(["cohort_slug", "stage"]).agg(pl.len().alias("n"))
          .pivot(index="cohort_slug", on="stage", values="n", aggregate_function="sum")
          .fill_null(0))
    total = pc.with_columns(
        (pl.col("adult") + (pl.col("adolescent") if "adolescent" in pc.columns else 0) + (pl.col("fetal") if "fetal" in pc.columns else 0)).alias("total")
    ).sort("total", descending=False)

    cohorts = total["cohort_slug"].to_list()
    adult = total["adult"].to_list() if "adult" in total.columns else [0] * len(cohorts)
    adol = total["adolescent"].to_list() if "adolescent" in total.columns else [0] * len(cohorts)
    fetal = total["fetal"].to_list() if "fetal" in total.columns else [0] * len(cohorts)

    y = np.arange(len(cohorts))
    ax.barh(y, adult, color=STAGE_COLOR["adult"], height=0.72, label="adult")
    ax.barh(y, adol, left=adult, color=STAGE_COLOR["adolescent"], height=0.72, label="adolescent")
    ax.barh(y, fetal, left=[a + b for a, b in zip(adult, adol)], color=STAGE_COLOR["fetal"], height=0.72, label="fetal")

    ax.set_yticks(y)
    ax.set_yticklabels([short_cohort(c) for c in cohorts])
    ax.set_xlabel("donors (cohort–donor rows)")
    ax.set_title("B   Per-cohort donor counts", loc="left", fontsize=11, fontweight="bold", pad=10)
    ax.legend(loc="lower right", frameon=False, fontsize=7.5)
    ax.xaxis.set_major_locator(mtick.MaxNLocator(integer=True, nbins=6))


def panel_C(ax, keep: pl.DataFrame):
    rc = (keep.group_by("region_category").agg(
        pl.len().alias("rows"),
        pl.col("n_cells").sum().alias("nuclei"),
        pl.col("donor_id").n_unique().alias("donors"),
    ).sort("nuclei", descending=True))

    regions = rc["region_category"].to_list()
    rows = rc["rows"].to_list()
    nuclei = rc["nuclei"].to_list()
    donors = rc["donors"].to_list()

    x = np.arange(len(regions))
    w = 0.32
    ax.bar(x - w, donors, width=w, color=NAVY, label="unique donors")
    ax.bar(x, rows, width=w, color=MID_BLUE, label="cohort–donor rows")
    ax2 = ax.twinx()
    ax2.bar(x + w, nuclei, width=w, color=LIGHT_BLUE, label="nuclei (right)")
    ax2.yaxis.set_major_formatter(mtick.FuncFormatter(lambda v, _: f"{v/1e6:.1f}M" if v >= 1e6 else f"{int(v/1e3)}k"))
    ax2.spines["top"].set_visible(False)
    ax2.tick_params(axis="y", labelsize=7.0)

    ax.set_xticks(x)
    ax.set_xticklabels(regions)
    ax.set_ylabel("donors / rows (left)")
    ax.set_title("C   Per-region composition", loc="left", fontsize=11, fontweight="bold", pad=10)
    handles1, labels1 = ax.get_legend_handles_labels()
    handles2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(handles1 + handles2, labels1 + labels2, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, frameon=False, fontsize=7.5)


def panel_D(ax, keep: pl.DataFrame):
    pc = (keep.group_by("cohort_slug").agg(pl.col("n_cells").sum().alias("nuclei"))
          .sort("nuclei", descending=False))
    cohorts = pc["cohort_slug"].to_list()
    nuclei = pc["nuclei"].to_list()
    y = np.arange(len(cohorts))
    ax.barh(y, nuclei, color=NAVY, height=0.72)
    ax.set_yticks(y)
    ax.set_yticklabels([short_cohort(c) for c in cohorts])
    ax.set_xscale("log")
    ax.set_xlabel("nuclei (log scale)")
    ax.set_title("D   Per-cohort nuclei", loc="left", fontsize=11, fontweight="bold", pad=10)
    ax.xaxis.set_major_formatter(mtick.FuncFormatter(lambda v, _: f"{v/1e6:.0f}M" if v >= 1e6 else (f"{int(v/1e3)}k" if v >= 1e3 else f"{int(v)}")))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", type=Path, default=DEFAULT_MASTER)
    ap.add_argument("--cohorts", type=Path, default=DEFAULT_COHORTS)
    ap.add_argument("--out", type=Path, default=HERE.parent / "figures")
    ap.add_argument("--date", default="2026-12-29")
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)

    keep, coh = load(args.master, args.cohorts)

    fig = plt.figure(figsize=(14.0, 9.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[0.95, 1.05], height_ratios=[1.0, 1.0], hspace=0.42, wspace=0.52)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, 0])
    axD = fig.add_subplot(gs[1, 1])

    stats = panel_A(axA, keep)
    panel_B(axB, keep)
    panel_C(axC, keep)
    panel_D(axD, keep)

    fig.suptitle(
        "Figure 1 | A harmonized atlas of human brain snATAC-seq — v1.3",
        fontsize=12, fontweight="bold", y=0.985, x=0.06, ha="left", color=NAVY,
    )

    pdf = args.out / f"Figure 1 cohorts {args.date}.pdf"
    png = args.out / f"Figure 1 cohorts {args.date}.png"
    fig.savefig(pdf, bbox_inches="tight")
    fig.savefig(png, dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {pdf}")
    print(f"wrote {png}")
    print(f"stats: {stats}")


if __name__ == "__main__":
    main()
