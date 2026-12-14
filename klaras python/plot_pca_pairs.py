"""Plot all unique pairs of the retained PCs, colored by sample group.

Run after pca_svd.py. Use --progression-only to show only CP, AP and BC;
CD34+ and BC_rem are hidden by default. Use --include-reference-groups to show
them again. Display filters do not refit PCA or change its axes.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


def create_pair_plot(folder, progression_only=False, include_reference_groups=False):
    """Visualize saved scores without fitting PCA again or changing its axes."""
    # 1. Read the reduced coordinates already calculated by full-SVD PCA.
    folder = Path(folder)
    scores = pd.read_csv(folder / "pca_encounter_scores.csv", dtype={"patient_id": str})
    fitted_count = len(scores)
    variance = pd.read_csv(folder / "pca_explained_variance.csv").set_index("component")
    pcs = sorted((c for c in scores.columns if c.startswith("PC") and c[2:].isdigit()),
                 key=lambda c: int(c[2:]))
    count = len(pcs)
    if count < 2:
        raise ValueError("At least two retained PCs are needed for pairwise plots.")
    pair_count = count * (count - 1) // 2
    if not np.isfinite(scores[pcs].to_numpy()).all():
        raise ValueError("PC coordinates must all be finite.")

    # 2. Use stage labels only to color points; no PCA is refitted in this script.
    palette = {"CP": "#3569A5", "AP": "#C88A20", "BC": "#B44343",
               "Imatinib": "#389076", "BC_rem": "#8963A5", "CD34+": "#777777"}
    if not include_reference_groups:
        scores = scores.loc[~scores["phase_combined"].isin(["CD34+", "BC_rem"])].copy()
    if progression_only:
        scores = scores.loc[scores["phase_combined"].isin(["CP", "AP", "BC"])].copy()
    if scores.empty:
        raise ValueError("No encounters remain for plotting.")
    groups = [g for g in palette if scores["phase_combined"].eq(g).any()]
    unknown = set(scores["phase_combined"].dropna()) - set(palette)
    if unknown:
        raise ValueError(f"Add colors for unrecognized groups: {sorted(unknown)}")

    # 3. Give each PC the same limits wherever it appears. Keep every observation.
    limits = {}
    for pc in pcs:
        low, high = scores[pc].min(), scores[pc].max()
        padding = max((high - low) * 0.08, 0.1)
        limits[pc] = (low - padding, high + padding)

    # 4. A lower-triangle matrix shows each PC pair once rather than twice.
    #    Diagonal cells identify PCs and their explained variance.
    fig, axes = plt.subplots(count, count, figsize=(3 * count, 2.8 * count), squeeze=False)
    panel_count = 0
    for row, pc_y in enumerate(pcs):
        for column, pc_x in enumerate(pcs):
            ax = axes[row, column]
            if column > row:
                ax.set_visible(False)
                continue
            if column == row:
                ax.set_axis_off()
                percent = variance.at[pc_x, "explained_variance_percent"]
                ax.text(0.5, 0.5, f"{pc_x}\n{percent:.1f}% variance",
                        transform=ax.transAxes, ha="center", va="center",
                        fontsize=12, color="#233B50", fontweight="bold")
                continue
            for group in groups:
                members = scores.loc[scores["phase_combined"] == group]
                ax.scatter(members[pc_x], members[pc_y], color=palette[group],
                           s=24, alpha=0.8, edgecolors="white", linewidths=0.35)
            ax.set_xlim(limits[pc_x])
            ax.set_ylim(limits[pc_y])
            ax.axhline(0, color="#E5E5E5", linewidth=0.6, zorder=0)
            ax.axvline(0, color="#E5E5E5", linewidth=0.6, zorder=0)
            ax.spines[["top", "right"]].set_visible(False)
            ax.tick_params(labelsize=8, labelbottom=row == count - 1, labelleft=column == 0)
            if row == count - 1:
                ax.set_xlabel(pc_x, fontsize=11)
            if column == 0:
                ax.set_ylabel(pc_y, fontsize=11)
            panel_count += 1

    # 5. Share one legend across all panels. Other groups are labeled explicitly;
    #    treatment or control labels are not assumed to be disease stages.
    handles = [Line2D([], [], marker="o", linestyle="none", color=palette[g],
                      label=f"{g} (n={scores.phase_combined.eq(g).sum()})", markersize=8)
               for g in groups]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.93, 0.84),
               ncol=2, frameon=False, fontsize=11, title="Progression stage / sample group",
               title_fontsize=12)
    retained = variance.loc[pcs, "explained_variance_percent"].sum()
    fig.text(0.72, 0.69, f"{len(scores)} encounters shown ({fitted_count} fitted)\n"
             f"{pair_count} unique PC pairs\n"
             f"{count} PCs retain {retained:.1f}% variance",
             ha="center", va="top", fontsize=11, color="#555555")
    fig.suptitle(f"{count}-PC expression profiles by progression stage", fontsize=16)
    fig.tight_layout(rect=(0.02, 0.02, 0.99, 0.96), h_pad=0.7, w_pad=0.7)
    suffix = "_progression_only" if progression_only else ""
    output = folder / f"pca_pairwise_{count}pcs{suffix}.png"
    fig.savefig(output, dpi=300)
    print(f"Plotted {panel_count} PC pairs, each with all {len(scores)} encounters.")
    print(scores["phase_combined"].value_counts().to_string())
    print(f"Saved: {output}")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-show", action="store_true")
    parser.add_argument("--standardize", action="store_true")
    parser.add_argument("--progression-only", action="store_true")
    parser.add_argument("--include-reference-groups", action="store_true",
                        help="Also display CD34+ and BC_rem in the existing PCA axes.")
    args = parser.parse_args()
    if args.no_show:
        plt.switch_backend("Agg")
    mode = "standardized" if args.standardize else "centered"
    folder = Path(__file__).resolve().parent / "results" / f"pca_{mode}"
    fig = create_pair_plot(folder, progression_only=args.progression_only,
                           include_reference_groups=args.include_reference_groups)
    if not args.no_show:
        plt.show()
    plt.close(fig)


if __name__ == "__main__":
    main()
