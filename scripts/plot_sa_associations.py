"""Plot six regional coefficient maps against sensorimotor-association rank."""

import argparse

import matplotlib.pyplot as plt
import numpy as np

from plot_utils import configure_style, export_figure, read_table

FEATURES = ["Tethering", "FC gradient", "SC gradient"]
OUTCOMES = ["MAL_QOM", "FMA"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coefficients", required=True)
    parser.add_argument("--statistics", required=True, help="Previously calculated r and spin P")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    data = read_table(args.coefficients, ["outcome", "feature", "region", "SA_rank", "beta"])
    stats = read_table(args.statistics, ["outcome", "feature", "r", "p_spin"])
    configure_style()
    fig, axes = plt.subplots(2, 3, figsize=(170 / 25.4, 112 / 25.4))
    for row, outcome in enumerate(OUTCOMES):
        for col, feature in enumerate(FEATURES):
            ax = axes[row, col]
            selected = data[(data.outcome == outcome) & (data.feature == feature)]
            s = stats[(stats.outcome == outcome) & (stats.feature == feature)]
            if len(selected) != 400 or selected.region.nunique() != 400 or len(s) != 1:
                raise ValueError(f"Expected 400 distinct parcels and one statistic: {outcome}, {feature}.")
            x, y = selected.SA_rank.to_numpy(float), selected.beta.to_numpy(float)
            if not np.isfinite(np.c_[x, y]).all():
                raise ValueError("Ranks and coefficients must be finite.")
            reported_r = float(s.r.iloc[0])
            if abs(np.corrcoef(x, y)[0, 1] - reported_r) > .001:
                raise ValueError(f"Reported r does not match supplied coefficients: {outcome}, {feature}.")
            points = ax.scatter(x, y, c=x, cmap="GnBu", vmin=0, vmax=400, s=3, linewidths=0)
            xx = np.array([x.min(), x.max()])
            ax.plot(xx, np.polyval(np.polyfit(x, y, 1), xx), color="#D53535", lw=.8)
            ax.axhline(0, color="0.65", linestyle="--", lw=.4)
            ax.text(.03, .96, f"r = {reported_r:.3f}\nSpin P = {float(s.p_spin.iloc[0]):.4g}",
                    transform=ax.transAxes, va="top", fontsize=6)
            ax.set(title=f"{'MAL-QOM' if row == 0 else 'FMA-UE'} | {feature}",
                   xlabel="S–A axis rank", ylabel="Within-person coefficient (β)")
            ax.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(left=.09, right=.90, bottom=.12, top=.94, wspace=.55, hspace=.60)
    colorbar = fig.colorbar(points, cax=fig.add_axes([.94, .20, .015, .60]))
    colorbar.set_label("S–A rank")
    export_figure(fig, args.output)


if __name__ == "__main__":
    main()
