"""Plot gene expression profiles by the progression labels in the Welch summary.

Run: python plot_gene_phase_profiles.py
Use --no-show to save the figure without opening a plot window.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


DATA_DIR = Path(__file__).resolve().parent / "results"
BASELINE_CENTER = True  # False shows the original group mean expression.

PATTERNS = [
    ("Increasing across phases", "Increasing across phases"),
    ("Decreasing across phases", "Decreasing across phases"),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-show", action="store_true")
    args = parser.parse_args()
    if args.no_show:
        plt.switch_backend("Agg")

    source = DATA_DIR / "gene_phase_patterns.csv"
    if not source.exists():
        raise FileNotFoundError(
            f"Missing {source}. Run python gene_phase_progression.py first."
        )
    summary = pd.read_csv(source).set_index("gene")
    if "correction_method" not in summary:
        raise ValueError("Run python gene_phase_progression.py to refresh correction metadata.")
    methods = summary["correction_method"].dropna().unique()
    if len(methods) != 1 or summary["correction_method"].isna().any():
        raise ValueError("Progression table must identify one correction method.")
    correction_method = methods[0]
    mean_columns = ["CP_reference_mean", "AP_mean", "BC_mean"]
    means = summary[mean_columns].astype(float)
    valid = np.isfinite(means).all(axis=1)
    if not valid.all():
        print(f"Excluded {(~valid).sum()} genes with non-finite group means.")
    summary = summary.loc[valid]
    profiles = means.loc[valid].copy()
    profiles.columns = ["CP", "AP", "BC"]
    if profiles.empty:
        raise ValueError("No genes have finite means in all three groups.")

    # CP becomes zero. BC is BC minus CP, not BC minus AP.
    if BASELINE_CENTER:
        profiles = profiles.sub(profiles["CP"], axis=0)

    panels = list(PATTERNS)
    selected = summary["pattern"].isin([pattern for pattern, _ in panels])
    profiles = profiles.loc[selected]
    summary = summary.loc[selected]
    if profiles.empty:
        raise ValueError("No genes have an increasing or decreasing progression pattern.")

    nrows = int(np.ceil(len(panels) / 2))
    fig, axes = plt.subplots(
        nrows, 2, figsize=(14, 6 * nrows), sharex=True, sharey=False,
        squeeze=False,
    )
    x = np.arange(3)
    colors = ["#B44436", "#376AA0", "#9362A7", "#388276",
              "#A5732A", "#6877A3", "#647B45", "#777777"]

    for panel_index, (ax, (pattern, title)) in enumerate(zip(axes.flat, panels)):
        members = profiles.loc[summary["pattern"] == pattern]
        count = len(members)
        color = colors[panel_index % len(colors)]
        ax.axhline(0, color="#BBBBBB", linestyle="--", linewidth=0.8)
        ax.set_xticks(x, ["CP", "AP", "BC"])
        ax.tick_params(labelbottom=True)
        ax.set_xlim(-0.15, 2.15)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E6E6E6", linewidth=0.6)
        ax.spines[["top", "right"]].set_visible(False)

        if count == 0:
            ax.set_ylim(-0.05, 0.05)
            ax.set_title(f"{title}\n0 genes", fontsize=11)
            ax.text(0.5, 0.5, "No genes meet this pattern",
                    transform=ax.transAxes, ha="center", color="#666666")
            continue

        # Fit each panel to its own complete range; no gene values are clipped.
        low, high = members.to_numpy().min(), members.to_numpy().max()
        padding = max((high - low) * 0.06, 0.02)
        ax.set_ylim(low - padding, high + padding)
        ax.set_title(f"{title}\nAll {count:,} genes shown", fontsize=11)

        for gene_index, (gene, row) in enumerate(members.iterrows()):
            line_color = plt.get_cmap("tab10")(gene_index % 10) if count <= 8 else color
            ax.plot(x, row.to_numpy(), color=line_color,
                    alpha=0.75 if count <= 8 else 0.25,
                    linewidth=1.2 if count <= 8 else 0.85,
                    marker="o" if count <= 8 else None,
                    markersize=3, label=gene if count <= 8 else None)

        # Descriptive median across all gene profiles, not a confidence interval.
        ax.plot(x, members.median(axis=0).to_numpy(), color="#172D3E",
                linewidth=2.5, marker="o", markersize=4,
                label="Median across genes")
        if count <= 8:
            ax.legend(fontsize=8, loc="best", frameon=False)
        print(f"{pattern}: all {count} gene lines shown; y limits {ax.get_ylim()}")

    for ax in list(axes.flat)[len(panels):]:
        ax.set_visible(False)

    fig.suptitle("Gene expression patterns across CP, AP and BC", fontsize=15)
    ylabel = (
        "Mean expression relative to CP"
        if BASELINE_CENTER else "Mean expression (original supplied scale)"
    )
    fig.supylabel(ylabel, fontsize=11)
    fig.text(
        0.5, 0.025,
        "Thin lines: all individual genes. Dark line: median. Each panel has its own linear y-axis scale.\n"
        f"Both adjacent Welch tests: {correction_method}-adjusted p < 0.05. "
        "Cross-sectional group means.",
        ha="center", fontsize=9,
    )
    fig.tight_layout(rect=(0.035, 0.12, 1, 0.94), h_pad=2)
    output = DATA_DIR / "gene_phase_expression_profiles.png"
    fig.savefig(output, dpi=300)
    print(f"\nSaved: {output}")
    if not args.no_show:
        plt.show()
    plt.close(fig)


if __name__ == "__main__":
    main()
