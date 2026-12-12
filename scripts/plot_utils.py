"""Shared typography, input validation, and publication exports."""

from pathlib import Path
from io import BytesIO

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from PIL import Image


def configure_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 7,
        "axes.titlesize": 8,
        "axes.titleweight": "bold",
        "axes.labelweight": "bold",
        "axes.linewidth": 0.6,
        "xtick.labelsize": 6,
        "ytick.labelsize": 6,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
    })


def read_table(path, columns):
    table = pd.read_csv(path)
    missing = set(columns) - set(table.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    return table


def export_figure(figure, stem):
    """Export a fixed-size white figure without cropping its canvas."""
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    buffer = BytesIO()
    figure.savefig(buffer, format="tiff", dpi=600, facecolor="white")
    buffer.seek(0)
    with Image.open(buffer) as raster:
        raster.convert("RGB").save(stem.with_suffix(".tif"), dpi=(600, 600),
                                   compression="tiff_lzw")
    figure.savefig(stem.with_suffix(".pdf"), facecolor="white")
    figure.savefig(stem.with_suffix(".png"), dpi=180, facecolor="white")
    plt.close(figure)
