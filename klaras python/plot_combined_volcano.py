"""Combine the existing Welch results into one three-panel volcano figure."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-show", action="store_true")
    args = parser.parse_args()
    if args.no_show:
        plt.switch_backend("Agg")

    data_dir = Path(__file__).resolve().parent / "results"
    results = pd.read_csv(data_dir / "welch_gene_comparisons.csv")
    if not results["correction_method"].eq("Benjamini-Hochberg").all():
        raise ValueError("Run welches.py with Benjamini-Hochberg correction first.")
    results = results.loc[
        np.isfinite(results["mean_difference"]) & np.isfinite(results["p_adjusted"])
    ].copy()
    results["minus_log10_p"] = -np.log10(results["p_adjusted"].clip(lower=1e-300))

    order = ["AP_vs_CP", "BC_vs_AP", "BC_vs_CP"]
    fig = plt.figure(figsize=(12, 10))
    grid = fig.add_gridspec(2, 4)
    first_ax = fig.add_subplot(grid[0, :2])
    axes = [
        first_ax,
        fig.add_subplot(grid[0, 2:], sharex=first_ax),
        fig.add_subplot(grid[1, 1:3], sharex=first_ax),
    ]
    xmin, xmax = results["mean_difference"].agg(["min", "max"])
    xpad = max((xmax - xmin) * 0.07, 0.05)
    offsets_by_comparison = {
        "AP_vs_CP": [(5, 8), (5, 8), (-8, 8), (10, -10), (10, -10)],
        "BC_vs_AP": [(5, 8), (5, 8), (5, 8), (-12, 12), (12, -16)],
        "BC_vs_CP": [(5, 8), (-8, 8), (5, 8), (5, -18), (5, -18)],
    }

    for ax, comparison in zip(axes, order):
        table = results.loc[results["comparison"] == comparison]
        if table.empty:
            raise ValueError(f"No finite results for {comparison}.")
        significant = table["p_adjusted"] < 0.05
        lower = significant & (table["mean_difference"] < 0)
        higher = significant & (table["mean_difference"] > 0)

        for mask, color, size, alpha in [
            (~significant, "lightgray", 7, 0.45),
            (lower, "royalblue", 9, 0.65),
            (higher, "firebrick", 9, 0.65),
        ]:
            ax.scatter(table.loc[mask, "mean_difference"],
                       table.loc[mask, "minus_log10_p"], s=size,
                       color=color, alpha=alpha, edgecolors="none")

        ax.axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=0.8)
        ax.axvline(0, color="gray", linestyle=":", linewidth=0.8)
        top = table.loc[significant].nsmallest(5, "p_adjusted")
        for (_, row), offset in zip(top.iterrows(), offsets_by_comparison[comparison]):
            ax.annotate(row["gene"],
                        (row["mean_difference"], row["minus_log10_p"]),
                        xytext=offset, textcoords="offset points", fontsize=7,
                        ha="right" if offset[0] < 0 else "left",
                        arrowprops={"arrowstyle": "-", "color": "gray", "lw": 0.5})

        ax.set_title(comparison.replace("_vs_", " vs "), fontsize=13)
        ax.set_xlim(xmin - xpad, xmax + xpad)
        ax.set_ylim(-0.2, max(table["minus_log10_p"].max() * 1.14, 2))
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=9)
        print(f"{comparison}: {lower.sum()} lower, {higher.sum()} higher")

    handles = [
        Line2D([], [], marker="o", linestyle="none", color="lightgray", label="Not significant"),
        Line2D([], [], marker="o", linestyle="none", color="royalblue", label="Significant, lower"),
        Line2D([], [], marker="o", linestyle="none", color="firebrick", label="Significant, higher"),
        Line2D([], [], linestyle="--", color="black", label="BH-adjusted p = 0.05"),
    ]
    fig.supxlabel("Mean expression difference (comparison − reference)", y=0.075, fontsize=11)
    fig.supylabel("−log₁₀(BH-adjusted p-value)", x=0.005, fontsize=11)
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.035),
               ncol=4, frameon=False, fontsize=9)
    fig.text(0.99, 0.015, "Y-axis ranges differ between panels.",
             ha="right", fontsize=8, color="#555555")
    fig.tight_layout(rect=(0.04, 0.11, 1, 1), w_pad=2, h_pad=2.5)
    output = data_dir / "welch_volcano_combined.png"
    fig.savefig(output, dpi=300, bbox_inches="tight")
    print(f"Saved: {output}")
    if not args.no_show:
        plt.show()
    plt.close(fig)


if __name__ == "__main__":
    main()
