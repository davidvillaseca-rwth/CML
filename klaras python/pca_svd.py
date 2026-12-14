"""Annotated workflow: expression data -> full SVD -> scree -> four PCs -> plots.

Run: python pca_svd.py
Save without opening a window: python pca_svd.py --no-show
Optional scaling comparison: python pca_svd.py --standardize --no-show

Research question: which broad expression patterns distinguish encounters?

Reasoning behind the workflow:
1. Use the complete cleaned matrix; retain all quality-filtered genes.
2. Keep identifiers and disease labels separate from numeric measurements.
3. Center genes and fit full-SVD PCA to see the entire variance spectrum.
4. Inspect the first-20-PC scree plot. We chose FOUR PCs after reviewing its early bend;
   this is a documented analyst decision, not an automatic significance test.
5. Retain the four scores per encounter and save their gene weights.
6. Plot all six pairs, coloring by stage only AFTER PCA has been fitted.

The four-PC choice refers to the centered analysis. --standardize is a separate
sensitivity analysis using the same count for comparison, not a new elbow choice.
PCA explores expression differences; it does not test disease progression.
Separation can reflect biology, cell composition or technical differences.
"""

# STEP 1: Import the tools used for data handling, PCA and plotting.
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from plot_pca_scree import create_scree_plot
from plot_pca_pairs import create_pair_plot

RETAINED_COMPONENTS = 4  # Chosen after reviewing the scree plot and pairwise views.

def main():
    # STEP 2: Read optional command-line settings.
    # --standardize gives each gene unit variance before PCA. The default retains
    # differences in gene variance, so highly variable genes have more influence.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-show", action="store_true")
    parser.add_argument("--standardize", action="store_true")
    parser.add_argument("--include-reference-groups", action="store_true",
                        help="Display CD34+ and BC_rem; these remain in the fit either way.")
    args = parser.parse_args()
    if args.no_show:
        plt.switch_backend("Agg")

    # STEP 3: Locate the input relative to the script, rather than the terminal.
    # This supports both the original project folder and 'klaras python' in Git.
    script_dir = Path(__file__).resolve().parent
    data_dir = script_dir / "data"
    if not data_dir.exists():
        data_dir = script_dir.parent / "data"
    input_path = data_dir / "cml_data_clean.csv"
    mode = "standardized" if args.standardize else "centered"
    output_dir = script_dir / "results" / f"pca_{mode}"
    output_dir.mkdir(parents=True, exist_ok=True)

    # STEP 4: Load the cleaned, KNN-imputed measurements.
    # PCA needs a complete numeric matrix. We do not impute or log-transform again.
    # Keep identifiers as text so they cannot accidentally become gene features.
    print("[1/5] Read cleaned measurements and separate identifiers/stage labels.")
    df = pd.read_csv(input_path, dtype={"patient_id": str, "phase": str})
    metadata = df[["patient_id", "phase"]].copy()
    metadata["phase_combined"] = metadata["phase"].replace({"AP_cyto": "AP"})

    # STEP 5: Separate measurements from labels.
    # Rows are encounters; columns are genes. Disease labels never enter the fit.
    # All retained genes are considered, not just genes significant in Welch tests.
    X = df.drop(columns=["patient_id", "phase", "phase_combined"], errors="ignore")
    X = X.apply(pd.to_numeric, errors="raise")
    if not np.isfinite(X.to_numpy()).all():
        raise ValueError("The cleaned gene matrix contains missing or infinite values.")
    if len(X) <= RETAINED_COMPONENTS or X.shape[1] < RETAINED_COMPONENTS:
        raise ValueError(f"{RETAINED_COMPONENTS} PCs require at least {RETAINED_COMPONENTS + 1} encounters and {RETAINED_COMPONENTS} genes.")

    # A constant gene contains no variation for PCA to summarize.
    varying = X.var(ddof=1) > 0
    excluded = X.columns[~varying]
    X = X.loc[:, varying]
    if X.shape[1] < RETAINED_COMPONENTS:
        raise ValueError(f"Fewer than {RETAINED_COMPONENTS} genes vary across encounters.")

    # STEP 6: Choose whether to standardize.
    # PCA itself subtracts each gene's mean automatically. No manual centering is
    # needed. StandardScaler additionally divides by each gene's standard deviation.
    # Scaling does not make distributions normal. Whitening is disabled below.
    # No extra log transform is applied: the supplied expression scale is retained.
    # We fit on all 117 encounters, including treatment/control groups. Their labels
    # do not enter the PCA calculation, and no genes are selected using these labels.
    X_input = StandardScaler().fit_transform(X) if args.standardize else X.to_numpy()

    # STEP 7: Fit PCA using the exact full SVD solver.
    # Mathematically: X_centered = U @ diag(singular_values) @ V.T.
    # Patient coordinates ('scores') = X_centered @ V = U @ diag(singular_values).
    # At most n_encounters - 1 components can carry variance after centering.
    # Calculate the full spectrum for the scree diagnostic, then retain only the
    # first four coordinates for downstream work. This gives the same first four
    # PCs as PCA(n_components=4, svd_solver="full"). No labels guide the fitted axes.
    print("[2/5] Fit full-SVD PCA to the gene matrix, without disease labels.")
    component_count = min(len(X) - 1, X.shape[1])
    pca = PCA(n_components=component_count, svd_solver="full", whiten=False)
    coordinates = pca.fit_transform(X_input)
    pc_names = [f"PC{i + 1}" for i in range(component_count)]

    # STEP 8: Save variance explained by every component, BEFORE reducing dimensions.
    # explained_variance = singular_value**2 / (n_encounters - 1).
    # The ratio divides that amount by total variance across the input genes.
    variance = pd.DataFrame({
        "component": pc_names,
        "singular_value": pca.singular_values_,
        "explained_variance": pca.explained_variance_,
        "explained_variance_percent": 100 * pca.explained_variance_ratio_,
        "cumulative_variance_percent": 100 * pca.explained_variance_ratio_.cumsum(),
    })
    variance.to_csv(output_dir / "pca_explained_variance.csv", index=False)

    # STEP 9: Inspect the scree diagnostic, then apply our documented four-PC choice.
    # The full spectrum is diagnostic only. Four PCs retain about 43.0% of variance
    # here, so approximately 57.0% is outside the reduced representation. A scree
    # elbow is subjective; four is a working dimensionality, not a claim that the
    # discarded components are all noise. We did not tune it for visible stage separation.
    print(f"[3/5] Plot the first 20 PCs; mark the selected {RETAINED_COMPONENTS}-PC cutoff.")
    scree_fig = create_scree_plot(output_dir, mode=mode, retained=RETAINED_COMPONENTS)

    # STEP 10: Build the reduced dataset: exactly four numeric features per encounter.
    # Metadata is reattached for identification/plotting, not as extra PCA features.
    # These coordinates are not probabilities, p-values or gene-expression levels.
    print(f"[4/5] Export PC1-PC{RETAINED_COMPONENTS}, retained variance and gene weights.")
    scores = pd.concat(
        [metadata.reset_index(drop=True),
         pd.DataFrame(coordinates[:, :RETAINED_COMPONENTS],
                      columns=pc_names[:RETAINED_COMPONENTS])],
        axis=1,
    )
    scores.to_csv(output_dir / "pca_encounter_scores.csv", index=False)
    variance.head(RETAINED_COMPONENTS).to_csv(
        output_dir / "pca_retained_variance.csv", index=False
    )

    # STEP 11: Save gene weights for the four retained components.
    # components_.T is V: each column contains a PC's unit-length gene weights.
    # A large absolute weight means stronger influence on that component.
    # These weights are often called loadings; they are not correlations or p-values.
    # A PC's sign can flip without changing the relationships between encounters.
    weight_count = RETAINED_COMPONENTS
    weights = pd.DataFrame(
        pca.components_[:weight_count].T,
        index=X.columns,
        columns=pc_names[:weight_count],
    )
    weights.index.name = "gene"
    weights.to_csv(output_dir / f"pca_gene_weights_first_{RETAINED_COMPONENTS}.csv")
    top_genes = []
    for pc in pc_names[:3]:
        top = weights[pc].abs().nlargest(10).index
        top_genes.append(pd.DataFrame({
            "component": pc, "gene": top,
            "signed_weight": weights.loc[top, pc].to_numpy(),
            "absolute_weight": weights.loc[top, pc].abs().to_numpy(),
        }))
    pd.concat(top_genes, ignore_index=True).to_csv(
        output_dir / "pca_top_genes_first_3.csv", index=False
    )

    # STEP 12: Compare all six unique pairs of the four retained PCs.
    # The diagonal gives variance explained, rather than a redundant PC-vs-itself
    # scatterplot. Color is added AFTER fitting. These are exploratory views, not
    # formal tests of group separation or evidence of within-patient trajectories.
    print(f"[5/5] Plot the {RETAINED_COMPONENTS}-PC pairs, colored by progression stage/sample group.")
    pairs_fig = create_pair_plot(output_dir, include_reference_groups=args.include_reference_groups)

    # STEP 13: Keep an overview of two selected pairs and variance diagnostics.
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    palette = {"CP": "#3569A5", "AP": "#C88A20", "BC": "#B44343",
               "Imatinib": "#389076", "BC_rem": "#8963A5", "CD34+": "#777777"}
    groups = list(palette)
    groups += sorted(set(metadata["phase_combined"].dropna()) - set(groups))
    # Display filtering is separate from fitting: all encounters remain in PCA.
    if not args.include_reference_groups:
        groups = [g for g in groups if g not in ["CD34+", "BC_rem"]]
    displayed_count = int(metadata["phase_combined"].isin(groups).sum())
    legend_handles = []
    legend_labels = []
    for plot_number, (ax, pc_x, pc_y) in enumerate(
        [(axes[0, 0], 0, 1), (axes[0, 1], 0, 2)]
    ):
        for group in groups:
            mask = metadata["phase_combined"].eq(group).to_numpy()
            if not mask.any():
                continue
            artist = ax.scatter(coordinates[mask, pc_x], coordinates[mask, pc_y],
                                s=38, color=palette.get(group, "#222222"),
                                alpha=0.8, edgecolors="white", linewidths=0.4)
            if plot_number == 0:
                legend_handles.append(artist)
                legend_labels.append(f"{group} (n={mask.sum()})")
        ax.set_xlabel(f"PC{pc_x + 1} ({variance.iloc[pc_x]['explained_variance_percent']:.1f}%)")
        ax.set_ylabel(f"PC{pc_y + 1} ({variance.iloc[pc_y]['explained_variance_percent']:.1f}%)")
        ax.set_title(f"Encounter profiles: PC{pc_x + 1} vs PC{pc_y + 1}")
        ax.axhline(0, color="#DDDDDD", linewidth=0.7, zorder=0)
        ax.axvline(0, color="#DDDDDD", linewidth=0.7, zorder=0)

    # The scree plot shows individual contributions; the cumulative plot shows
    # how much information is retained when multiple components are used.
    show_count = min(20, component_count)
    axes[1, 0].bar(np.arange(1, show_count + 1),
                   variance["explained_variance_percent"].iloc[:show_count], color="#3569A5")
    axes[1, 0].set(title=f"Scree plot: first {show_count} components",
                   xlabel="Principal component", ylabel="Variance explained (%)")
    axes[1, 0].set_xticks(np.arange(1, show_count + 1, 2))
    axes[1, 1].plot(np.arange(1, component_count + 1),
                    variance["cumulative_variance_percent"], color="#389076", linewidth=2)
    axes[1, 1].set(title="Cumulative explained variance", xlabel="Number of components",
                   ylabel="Cumulative variance explained (%)", ylim=(0, 102))
    for target in [80, 90]:
        axes[1, 1].axhline(target, color="#BBBBBB", linestyle="--", linewidth=0.8)
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle(f"PCA using full SVD: {len(X)} encounters fitted, {displayed_count} shown ({mode})", fontsize=14)
    fig.legend(legend_handles, legend_labels, loc="lower center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0.075, 1, 0.95))
    fig.savefig(output_dir / "pca_overview.png", dpi=300)

    # STEP 14: Record input statistics and summarize the chosen representation.
    # For later classification, imputation/scaling/PCA must instead be fitted only
    # on training folds. These full-dataset plots are for descriptive exploration.
    preprocessing = pd.DataFrame({"gene": X.columns, "input_mean": X.mean(),
                                  "input_sample_sd": X.std(ddof=1)})
    preprocessing.to_csv(output_dir / "pca_input_gene_statistics.csv", index=False)
    print(f"Input: {input_path}\nShape: {X.shape}; constant genes excluded: {len(excluded)}")
    print(f"Full SVD; standardized: {args.standardize}; labels excluded from fit.")
    print(variance.head(5).to_string(index=False))
    print(f"PC1 + PC2 explain {variance.iloc[1]['cumulative_variance_percent']:.1f}% of variance.")
    retained_percent = variance.iloc[RETAINED_COMPONENTS - 1]["cumulative_variance_percent"]
    print(f"Retaining {RETAINED_COMPONENTS} PCs for downstream analysis: {retained_percent:.1f}% variance.")
    for target in [80, 90]:
        needed = np.searchsorted(variance["cumulative_variance_percent"].to_numpy(), target) + 1
        print(f"Components needed for {target}% variance: {needed}")
    print(f"Outputs: {output_dir}")
    if not args.no_show:
        plt.show()
    plt.close(fig)
    plt.close(scree_fig)
    plt.close(pairs_fig)


if __name__ == "__main__":
    main()
