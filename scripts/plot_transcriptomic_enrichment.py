"""Draw four gene-correlation volcano plots and shared-scale GO bubble plots."""

import argparse
import textwrap

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize

from plot_utils import configure_style, export_figure, read_table

PANELS = [("MAL_QOM", "Tethering"), ("MAL_QOM", "FC gradient"),
          ("FMA", "Tethering"), ("FMA", "FC gradient")]
COLORS = {"positive": "#C62828", "negative": "#2056B3"}


def draw_volcano(ax, data, title, threshold, top):
    """P values are supplied spin-test results; no gene FDR is calculated here."""
    if data.Gene.duplicated().any():
        raise ValueError("Gene identifiers must be unique within each volcano plot.")
    r = data.r.to_numpy(float)
    p = data.p_spin.to_numpy(float)
    if not np.isfinite(np.c_[r, p]).all() or np.any((p <= 0) | (p > 1) | (abs(r) > 1)):
        raise ValueError("Gene correlations must be finite; 0 < p_spin <= 1 and |r| <= 1.")
    selected = p < threshold
    colors = np.where(selected, np.where(r > 0, "#D53535", "#2460B6"), "#B8B8B8")
    ax.scatter(r, -np.log10(p), c=colors, s=1.5, alpha=.65, linewidths=0)
    ax.axhline(-np.log10(threshold), color="0.5", linestyle="--", lw=.5)
    ax.set(xlim=(-.4, .4), ylim=(0, top), title=title,
           xlabel="Correlation coefficient (r)", ylabel=r"$-\log_{10}$(Spin-test P-value)")
    ax.spines[["top", "right"]].set_visible(False)
    # Optional labels come from the caller, rather than an implicit new ranking.
    if "label" in data:
        labels = data[data.label.fillna(False).astype(str).str.lower().isin(["true", "1"])]
        for _, gene in labels.iterrows():
            ax.annotate(gene.Gene, (gene.r, -np.log10(gene.p_spin)),
                        xytext=(0, 4), textcoords="offset points", fontsize=4.5,
                        ha="center", color=COLORS["positive" if gene.r > 0 else "negative"])


def draw_go(ax, data, norm, max_count, top_n):
    rows = []
    for feature in ["Tethering", "FC gradient"]:
        for direction in ["positive", "negative"]:
            group = data[(data.feature == feature) & (data.direction == direction)]
            rows.append(group.sort_values(["q", "Description"]).head(top_n))
    import pandas as pd
    displayed = pd.concat(rows, ignore_index=True)
    if displayed.empty:
        ax.text(.5, .5, "No significant BP terms", transform=ax.transAxes, ha="center")
        ax.set_axis_off()
        return
    y = np.arange(len(displayed))
    ax.scatter(displayed.gene_ratio, y, s=displayed.Count / max_count * 90,
               c=-np.log10(displayed.q), cmap="YlOrRd", norm=norm,
               edgecolors="0.5", linewidths=.4, zorder=3)
    labels = ["\n".join(textwrap.wrap(term, width=35)) for term in displayed.Description]
    ax.set_yticks(y, labels)
    for tick, direction in zip(ax.get_yticklabels(), displayed.direction):
        tick.set_color(COLORS[direction])
        tick.set_fontsize(5.5)
    ax.invert_yaxis()
    ax.set(xlim=(0, .12), xticks=np.arange(0, .121, .02), xlabel="Gene ratio")
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color="0.92", lw=.5)
    ax.spines[["top", "right", "left"]].set_visible(False)
    for feature in displayed.feature.unique():
        positions = np.flatnonzero(displayed.feature.eq(feature))
        ax.text(1.03, np.mean(positions), feature, rotation=90, va="center", fontsize=6,
                transform=ax.get_yaxis_transform())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genes", required=True)
    parser.add_argument("--go", required=True, help="Previously corrected enrichment results")
    parser.add_argument("--output", required=True)
    parser.add_argument("--threshold", type=float, default=.05, help="Unadjusted spin-P threshold")
    parser.add_argument("--top-n", type=int, default=10)
    parser.add_argument("--q-range", type=float, nargs=2, default=[1.3, 7.5])
    args = parser.parse_args()
    genes = read_table(args.genes, ["outcome", "feature", "Gene", "r", "p_spin"])
    go = read_table(args.go, ["outcome", "feature", "direction", "Description", "ontology",
                             "q", "Count", "gene_ratio"])
    if not 0 < args.threshold < 1 or args.top_n < 1 or args.q_range[0] >= args.q_range[1]:
        raise ValueError("Invalid threshold, term count, or color range.")
    if not go.direction.isin(COLORS).all():
        raise ValueError("Enrichment direction must be positive or negative.")
    if not ((go.q > 0) & (go.q <= 1) & (go.Count > 0) &
            (go.gene_ratio >= 0) & (go.gene_ratio <= 1)).all():
        raise ValueError("Invalid enrichment q, Count, or gene_ratio.")
    go = go[(go.ontology == "BP") & (go.q < .05)]
    configure_style()
    fig = plt.figure(figsize=(170 / 25.4, 160 / 25.4))
    ymax = max(6, float(-np.log10(genes.p_spin.min())) * 1.1)
    for i, (outcome, feature) in enumerate(PANELS):
        selected = genes[(genes.outcome == outcome) & (genes.feature == feature)]
        if selected.empty:
            raise ValueError(f"Missing gene data: {outcome}, {feature}.")
        ax = fig.add_axes([.065 + i * .245, .70, .18, .21])
        draw_volcano(ax, selected, feature, args.threshold, ymax)
    norm = Normalize(*args.q_range)
    max_count = max(1, go.Count.max()) if len(go) else 1
    for i, outcome in enumerate(["MAL_QOM", "FMA"]):
        ax = fig.add_axes([.27 + i * .50, .20, .20, .41])
        draw_go(ax, go[go.outcome == outcome], norm, max_count, args.top_n)
    fig.text(.08, .975, "A  MAL-QOM", weight="bold", fontsize=10)
    fig.text(.57, .975, "B  FMA-UE", weight="bold", fontsize=10)
    colorbar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="YlOrRd"),
                           cax=fig.add_axes([.30, .055, .25, .015]), orientation="horizontal")
    colorbar.set_label(r"$-\log_{10}(q)$", fontsize=6)
    legend_ax = fig.add_axes([.66, .045, .28, .05])
    legend_ax.set_axis_off()
    counts = np.unique(np.maximum(1, np.round(np.array([.15, .5, .9]) * max_count)))
    handles = [legend_ax.scatter([], [], s=c / max_count * 90, color="0.8",
                                edgecolors="0.5", linewidths=.4) for c in counts]
    legend_ax.legend(handles, [str(int(c)) for c in counts], title="Gene count",
                     ncol=len(counts), frameon=False, fontsize=5, title_fontsize=6,
                     loc="center", handletextpad=.3, columnspacing=.5)
    export_figure(fig, args.output)


if __name__ == "__main__":
    main()
