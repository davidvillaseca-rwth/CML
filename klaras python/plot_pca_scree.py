"""Show the first 20 PCs and mark the selected reduced dimension.

Run after pca_svd.py. This script reads its saved variance estimates; it does not
refit PCA. The component count is an analyst choice following scree inspection.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def create_scree_plot(folder, mode="centered", retained=None):
    """Draw the variance diagnostic; record the chosen count, without refitting PCA."""
    folder = Path(folder)
    if retained is None:
        # Standalone plots follow the currently exported reduced dataset.
        headers = pd.read_csv(folder / "pca_encounter_scores.csv", nrows=0).columns
        retained = sum(c.startswith("PC") and c[2:].isdigit() for c in headers)
        if retained < 1:
            raise ValueError("No principal component columns found in the scores file.")
    variance = pd.read_csv(folder / "pca_explained_variance.csv")
    x = np.arange(1, len(variance) + 1)
    y = variance["explained_variance_percent"].to_numpy()

    # Display only the first 20 components, with the retained count marked.
    fig, ax = plt.subplots(figsize=(8, 4.8))
    zoom_count = min(20, len(variance))
    ax.plot(x[:zoom_count], y[:zoom_count], color="#3569A5", marker="o",
            markersize=5, linewidth=1.5)
    retained = min(retained, len(variance))
    retained_percent = variance.iloc[retained - 1]["cumulative_variance_percent"]
    ax.axvspan(0.5, retained + 0.2, color="#3569A5", alpha=0.06)
    ax.axvline(retained, color="#389076", linestyle="--", linewidth=1,
               label=f"Retain {retained} PCs: {retained_percent:.1f}% cumulative variance")
    ax.set(title=f"Scree plot: first {zoom_count} principal components",
           xlabel="Principal component", ylim=(0, y.max() * 1.12))
    ax.set_xlim(0.5, zoom_count + 0.5)
    ax.set_xticks(x[:zoom_count])
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E5E5E5", linewidth=0.6)
    ax.spines[["top", "right"]].set_visible(False)

    # Label early contributions to help assess where the decline levels off.
    for pc in range(min(6, zoom_count)):
        ax.annotate(f"{y[pc]:.1f}%", (x[pc], y[pc]),
                         xytext=(5, 7), textcoords="offset points", fontsize=8)
    ax.set_ylabel("Variance explained by each component (%)")
    ax.legend(loc="upper right", frameon=False, fontsize=9)
    fig.tight_layout()
    output = folder / "pca_scree.png"
    fig.savefig(output, dpi=300)

    # These are descriptive values, not proposed cutoffs or significance tests.
    print(variance.head(10)[[
        "component", "explained_variance_percent", "cumulative_variance_percent"
    ]].to_string(index=False))
    print(f"\nSaved: {output}\nRetaining {retained} PCs ({retained_percent:.1f}% variance).")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-show", action="store_true")
    parser.add_argument("--standardize", action="store_true")
    args = parser.parse_args()
    if args.no_show:
        plt.switch_backend("Agg")
    mode = "standardized" if args.standardize else "centered"
    folder = Path(__file__).resolve().parent / "results" / f"pca_{mode}"
    fig = create_scree_plot(folder, mode=mode)
    if not args.no_show:
        plt.show()
    plt.close(fig)


if __name__ == "__main__":
    main()
