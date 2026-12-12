"""Plot supplied held-out predictions and their reported performance metrics."""

import argparse

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import linregress, t

from plot_utils import configure_style, export_figure, read_table

MODELS = ["Cortical Thickness", "Myelin", "Clinical",
          "FC gradient", "SC gradient", "Tethering"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", required=True)
    parser.add_argument("--metrics", required=True)
    parser.add_argument("--outcome", default="MAL_QOM")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    data = read_table(args.predictions, ["participant", "outcome", "model", "observed", "predicted"])
    metrics = read_table(args.metrics, ["outcome", "model", "r2", "nrmse"])
    data, metrics = data[data.outcome == args.outcome], metrics[metrics.outcome == args.outcome]
    if data.duplicated(["participant", "model"]).any():
        raise ValueError("Expected one held-out prediction per participant per model.")
    configure_style()
    fig, axes = plt.subplots(2, 3, figsize=(170 / 25.4, 118 / 25.4))
    low = min(data.observed.min(), data.predicted.min())
    high = max(data.observed.max(), data.predicted.max())
    padding = .05 * (high - low)
    if not np.isfinite([low, high]).all() or high <= low:
        raise ValueError("Predictions must have a nonzero finite range.")
    participant_sets = []
    for i, (ax, model) in enumerate(zip(axes.flat, MODELS)):
        selected, metric = data[data.model == model], metrics[metrics.model == model]
        if len(selected) < 3 or len(metric) != 1:
            raise ValueError(f"Missing predictions or unique metric row: {model}.")
        participant_sets.append(set(selected.participant))
        x, y = selected.observed.to_numpy(float), selected.predicted.to_numpy(float)
        if not np.isfinite(np.c_[x, y]).all() or np.ptp(x) == 0:
            raise ValueError("Observed and predicted values must be finite with nonconstant observed values.")
        ax.scatter(x, y, s=5, color="#FF0000", linewidths=0)
        fit = linregress(x, y)
        xx = np.linspace(x.min(), x.max(), 150)
        yy = fit.intercept + fit.slope * xx
        residual_sd = np.sqrt(np.sum((y - fit.intercept - fit.slope * x) ** 2) / (len(x) - 2))
        se = residual_sd * np.sqrt(1 / len(x) + (xx - x.mean()) ** 2 / np.sum((x - x.mean()) ** 2))
        delta = t.ppf(.975, len(x) - 2) * se
        ax.fill_between(xx, yy - delta, yy + delta, color="#FF0000", alpha=.3, linewidth=0)
        ax.plot(xx, yy, color="#FF0000", lw=1)
        m = metric.iloc[0]
        # Axes coordinates keep every annotation at the same relative position.
        ax.text(.05, .96, f"R² = {m.r2:.2f}, NRMSE = {m.nrmse:.2f}",
                transform=ax.transAxes, va="top", color="#FF0000", weight="bold", fontsize=6)
        ax.set(title=model, xlim=(low - padding, high + padding),
               ylim=(low - padding, high + padding))
        if i % 3 == 0:
            ax.set_ylabel("Predicted change")
        if i >= 3:
            ax.set_xlabel("Observed change")
    if any(s != participant_sets[0] for s in participant_sets[1:]):
        raise ValueError("All models must contain the same held-out participants.")
    fig.subplots_adjust(left=.10, right=.98, bottom=.12, top=.94, hspace=.35, wspace=.28)
    export_figure(fig, args.output)


if __name__ == "__main__":
    main()
