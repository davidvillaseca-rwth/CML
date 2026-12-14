import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt

DATA_DIR = Path(__file__).resolve().parents[1] / "data"
OUTPUT_DIR = Path(__file__).resolve().parent / "results"
OUTPUT_DIR.mkdir(exist_ok=True)
parser = argparse.ArgumentParser(description="Welch tests with Benjamini-Hochberg correction.")
parser.add_argument("--no-show", action="store_true", help="Save plots without opening windows.")
args = parser.parse_args()
if args.no_show:
    plt.switch_backend("Agg")

# Retained encounters and genes
clean = pd.read_csv(
    DATA_DIR / "cml_data_clean.csv",
    dtype={"patient_id": str}
)
clean = clean.rename(columns={"unknown_gene_26": "UNANNOTATED_COLUMN_27"}).copy()
clean["phase_combined"] = clean["phase"].replace({"AP_cyto": "AP"})

# Original measurements, before imputation
raw = pd.read_csv(
    DATA_DIR / "cml_data.csv",
    dtype={"patient_id": str}
)

raw = raw.rename(
    columns={"Unnamed: 26": "UNANNOTATED_COLUMN_27"}
)

raw = raw[raw["patient_id"].isin(clean["patient_id"])].copy()
raw["phase_combined"] = raw["phase"].replace({"AP_cyto": "AP"})

genes = clean.columns.drop(
    ["patient_id", "phase", "phase_combined"]
)

# Each comparison is interpreted as second group minus first group
comparisons = [
    ("CP", "AP"),
    ("CP", "BC"),
    ("AP", "BC"),
]

tables = []

for reference, comparison in comparisons:
    a = raw.loc[raw["phase_combined"] == reference, genes]
    b = raw.loc[raw["phase_combined"] == comparison, genes]

    # One Welch test per gene; skip missing measurements
    test = ttest_ind(
        b.to_numpy(),
        a.to_numpy(),
        axis=0,
        equal_var=False,
        nan_policy="omit",
        alternative="two-sided"
    )

    table = pd.DataFrame({
        "gene": genes,
        "comparison": f"{comparison}_vs_{reference}",
        "n_reference": a.count().to_numpy(),
        "n_comparison": b.count().to_numpy(),
        "mean_reference": a.mean().to_numpy(),
        "mean_comparison": b.mean().to_numpy(),
        "mean_difference": (b.mean() - a.mean()).to_numpy(),
        "t_statistic": test.statistic,
        "p_value": test.pvalue,
    })

    # Require at least three observed measurements in both groups
    enough_data = (
        (table["n_reference"] >= 3)
        & (table["n_comparison"] >= 3)
    )
    table.loc[~enough_data, "p_value"] = np.nan

    tables.append(table)

results = pd.concat(tables, ignore_index=True)

# Benjamini-Hochberg correction jointly across all genes and comparisons
valid = np.isfinite(results["p_value"])
results["p_adjusted"] = np.nan

results.loc[valid, "p_adjusted"] = multipletests(
    results.loc[valid, "p_value"],
    method="fdr_bh"
)[1]

results["correction_method"] = "Benjamini-Hochberg"
results["significant"] = results["p_adjusted"] < 0.05
results = results.sort_values("p_adjusted")

output_path = OUTPUT_DIR / "welch_gene_comparisons.csv"
results.to_csv(output_path, index=False)

print(results.head(20).to_string(index=False))
print("\nSignificant genes per comparison:")
print(results.groupby("comparison")["significant"].sum())
print(f"\nResults saved to: {output_path}")

# Save results before opening plot windows, which wait until closed.
for comparison, table in results.groupby("comparison"):
    table = table.copy()

    # Keep valid results; avoid taking log10(0)
    table = table[
        np.isfinite(table["mean_difference"])
        & np.isfinite(table["p_adjusted"])
    ].copy()

    table["minus_log10_p"] = -np.log10(
        table["p_adjusted"].clip(lower=1e-300)
    )

    significant = table["p_adjusted"] < 0.05
    higher = significant & (table["mean_difference"] > 0)
    lower = significant & (table["mean_difference"] < 0)

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.scatter(
        table.loc[~significant, "mean_difference"],
        table.loc[~significant, "minus_log10_p"],
        color="lightgray", s=12, alpha=0.5,
        label="Not significant"
    )

    ax.scatter(
        table.loc[lower, "mean_difference"],
        table.loc[lower, "minus_log10_p"],
        color="royalblue", s=18, alpha=0.7,
        label=f"Significant, lower ({lower.sum()})"
    )

    ax.scatter(
        table.loc[higher, "mean_difference"],
        table.loc[higher, "minus_log10_p"],
        color="firebrick", s=18, alpha=0.7,
        label=f"Significant, higher ({higher.sum()})"
    )

    # Benjamini-Hochberg-adjusted significance threshold (FDR 5%)
    ax.axhline(
        -np.log10(0.05),
        color="black", linestyle="--", linewidth=1
    )
    ax.axvline(0, color="gray", linestyle=":", linewidth=1)

    # Label the five most significant genes
    top_genes = table.loc[significant].nsmallest(5, "p_adjusted")

    label_offsets = [(5, 8), (5, 8), (5, 8), (-12, 12), (12, -16)]
    for label_index, (_, row) in enumerate(top_genes.iterrows()):
        offset = label_offsets[label_index]
        ax.annotate(
            row["gene"],
            (row["mean_difference"], row["minus_log10_p"]),
            xytext=offset,
            textcoords="offset points",
            ha="right" if offset[0] < 0 else "left",
            fontsize=8,
            arrowprops={"arrowstyle": "-", "color": "gray", "lw": 0.5}
        )

    ax.set_xlabel("Mean expression difference (comparison − reference)")
    ax.set_ylabel("−log₁₀(Benjamini–Hochberg-adjusted p-value)")
    ax.set_title(comparison.replace("_vs_", " vs "))
    ax.legend(fontsize=9, loc="upper right")

    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / f"welch_volcano_{comparison}.png", dpi=300)
    if not args.no_show:
        plt.show()
    plt.close(fig)
