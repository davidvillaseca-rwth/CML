"""Arrange Welch results in CP -> AP -> BC order without rerunning tests."""

from pathlib import Path

import numpy as np
import pandas as pd


DATA_DIR = Path(__file__).resolve().parent / "results"
results = pd.read_csv(DATA_DIR / "welch_gene_comparisons.csv")
methods = results["correction_method"].dropna().unique()
if len(methods) != 1 or results["correction_method"].isna().any():
    raise ValueError("Welch results must identify one multiple-testing correction method.")
correction_method = methods[0]

effects = results.pivot(index="gene", columns="comparison", values="mean_difference")
p_values = results.pivot(index="gene", columns="comparison", values="p_adjusted")
reference_means = results.pivot(index="gene", columns="comparison", values="mean_reference")
comparison_means = results.pivot(index="gene", columns="comparison", values="mean_comparison")
reference_n = results.pivot(index="gene", columns="comparison", values="n_reference")
comparison_n = results.pivot(index="gene", columns="comparison", values="n_comparison")

# The first three numeric columns follow the requested progression:
# CP reference, change from CP to AP, then change from AP to BC.
summary = pd.DataFrame({
    "CP_reference_mean": reference_means["AP_vs_CP"],
    "AP_vs_CP_change": effects["AP_vs_CP"],
    "BC_vs_AP_change": effects["BC_vs_AP"],
    "AP_mean": comparison_means["AP_vs_CP"],
    "BC_mean": comparison_means["BC_vs_AP"],
    "AP_vs_CP_p_adjusted": p_values["AP_vs_CP"],
    "BC_vs_AP_p_adjusted": p_values["BC_vs_AP"],
    "BC_vs_CP_change": effects["BC_vs_CP"],
    "BC_vs_CP_p_adjusted": p_values["BC_vs_CP"],
    "n_CP": reference_n["AP_vs_CP"],
    "n_AP": comparison_n["AP_vs_CP"],
    "n_BC": comparison_n["BC_vs_AP"],
})

early = summary["AP_vs_CP_p_adjusted"] < 0.05
late = summary["BC_vs_AP_p_adjusted"] < 0.05
overall = summary["BC_vs_CP_p_adjusted"] < 0.05
early_change = summary["AP_vs_CP_change"]
late_change = summary["BC_vs_AP_change"]

summary["AP_vs_CP_significant"] = early
summary["BC_vs_AP_significant"] = late
summary["BC_vs_CP_significant"] = overall
summary["correction_method"] = correction_method
summary["pattern"] = np.select(
    [
        early & late & (early_change > 0) & (late_change > 0),
        early & late & (early_change < 0) & (late_change < 0),
        early & late & (early_change > 0) & (late_change < 0),
        early & late & (early_change < 0) & (late_change > 0),
        early & ~late,
        ~early & late,
        ~early & ~late & overall,
    ],
    [
        "Increasing across phases",
        "Decreasing across phases",
        "AP peak",
        "AP dip",
        "Significant CP-AP difference only among adjacent phases",
        "Significant AP-BC difference only among adjacent phases",
        "Significant CP-BC difference only",
    ],
    default="No significant difference",
)
untested = ~np.isfinite(p_values[["AP_vs_CP", "BC_vs_AP", "BC_vs_CP"]]).all(axis=1)
summary.loc[untested, "pattern"] = "Incomplete tests; inspect available comparisons"
summary.index.name = "gene"

# Differences must reconstruct the group means on the supplied scale.
assert np.allclose(
    summary["CP_reference_mean"] + summary["AP_vs_CP_change"],
    summary["AP_mean"], equal_nan=True,
)
assert np.allclose(
    summary["AP_mean"] + summary["BC_vs_AP_change"],
    summary["BC_mean"], equal_nan=True,
)

output = DATA_DIR / "gene_phase_patterns.csv"
summary.to_csv(output)
summary.loc[early & late].to_csv(DATA_DIR / "genes_significant_in_both_steps.csv")

print(summary.iloc[:10, :5].to_string())
print("\nPattern counts:")
print(summary["pattern"].value_counts())
print(f"\nSaved: {output}")
