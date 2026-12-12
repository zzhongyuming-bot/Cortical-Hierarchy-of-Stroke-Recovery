"""Draw longitudinal MAL-QOM and FMA-UE scores and supplied contrasts."""

import argparse

import matplotlib.pyplot as plt
import numpy as np

from plot_utils import configure_style, export_figure, read_table

VISITS = ["A", "B", "C", "D"]
WEEKS = [0, 1, 2, 4]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", required=True)
    parser.add_argument("--contrasts", help="Previously fitted model contrasts; optional")
    parser.add_argument("--output", required=True, help="Output path without extension")
    args = parser.parse_args()
    data = read_table(args.scores, ["participant", "visit", "MAL_QOM", "FMA"])
    if data.duplicated(["participant", "visit"]).any():
        raise ValueError("Each participant must have at most one row per visit.")
    if not data.visit.isin(VISITS).all():
        raise ValueError("Visit must be A, B, C, or D.")
    contrasts = None if args.contrasts is None else read_table(
        args.contrasts, ["outcome", "visit", "p_adjusted"])
    configure_style()
    ids = sorted(data.participant.unique(), key=str)
    colors = plt.get_cmap("tab20c")(np.linspace(0, 1, len(ids)))
    offsets = np.random.default_rng(20261113).uniform(-0.10, 0.10, len(ids))
    fig, axes = plt.subplots(1, 2, figsize=(170 / 25.4, 100 / 25.4))
    for ax, outcome, title, bounds in zip(
            axes, ["MAL_QOM", "FMA"], ["MAL-QOM", "FMA-UE"],
            [(0.5, 5.5), (28, 71)]):
        wide = data.pivot(index="participant", columns="visit", values=outcome)
        wide = wide.reindex(index=ids, columns=VISITS)
        samples = [wide[v].dropna().to_numpy() for v in VISITS]
        for j, values in enumerate(samples):
            if len(values) > 1 and np.ptp(values) > 0:
                violin = ax.violinplot(values, positions=[j], widths=0.55,
                                       showextrema=False)
                for body in violin["bodies"]:
                    body.set_facecolor("#F4A261" if outcome == "MAL_QOM" else "#78ABD0")
                    body.set_alpha(0.22)
        for i, participant in enumerate(ids):
            values = wide.loc[participant].to_numpy(dtype=float)
            x = np.arange(4) + offsets[i]
            ax.plot(x, values, color=colors[i], lw=0.65, alpha=0.7)
            ax.scatter(x, values, color=colors[i], s=9, zorder=3)
        available = [(j, v) for j, v in enumerate(samples) if len(v)]
        ax.boxplot([v for _, v in available], positions=[j for j, _ in available],
                   widths=0.14, showfliers=False, manage_ticks=False,
                   medianprops={"color": "black"}, zorder=4)
        if contrasts is not None:
            rows = contrasts[contrasts.outcome == outcome]
            for j, visit in enumerate(VISITS[1:], 1):
                row = rows[rows.visit == visit]
                if len(row) != 1:
                    raise ValueError(f"Expected one contrast for {outcome}, {visit}.")
                p = float(row.p_adjusted.iloc[0])
                if not 0 <= p <= 1:
                    raise ValueError("Adjusted P must be between zero and one.")
                label = "***" if p < .001 else "**" if p < .01 else "*" if p < .05 else "ns"
                y = (5.05 + j * .13) if outcome == "MAL_QOM" else (66 + j * 1.1)
                ax.plot([0, 0, j, j], [y - .02, y, y, y - .02], color="0.3", lw=.5)
                ax.text(j / 2, y, label, ha="center", va="bottom", fontsize=6)
        ax.set(xticks=range(4), xticklabels=WEEKS, ylim=bounds,
               xlabel="Time after CIMT initiation (weeks)", ylabel=title)
        ax.spines[["top", "right"]].set_visible(False)
        ax.text(2, -.10, "End of CIMT", transform=ax.get_xaxis_transform(),
                ha="center", fontsize=6)
        ax.xaxis.labelpad = 17
    fig.subplots_adjust(left=.08, right=.98, bottom=.20, top=.96, wspace=.30)
    export_figure(fig, args.output)


if __name__ == "__main__":
    main()
