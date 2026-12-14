import argparse
from pathlib import Path

import pandas as pd

import numpy as np
import matplotlib.pyplot as plt

parser = argparse.ArgumentParser(description="Within-stage gene variance boxplot.")
parser.add_argument("--no-show", action="store_true")
args = parser.parse_args()
if args.no_show:
    plt.switch_backend("Agg")

DATA_DIR = Path(__file__).resolve().parents[1] / "data"
OUTPUT_DIR = Path(__file__).resolve().parent / "results"
OUTPUT_DIR.mkdir(exist_ok=True)

#VARIANCE CALC

df = pd.read_csv(DATA_DIR / "cml_data_clean.csv").copy()
df["phase_combined"] = df["phase"].replace({"AP_cyto": "AP"})

# Exclude identifiers and group labels from the gene measurements
metadata_cols = ["patient_id", "phase", "phase_combined"]
gene_cols = df.columns.drop(metadata_cols)

# Rows = genes; columns = groups
gene_variance = (
    df.groupby("phase_combined")[gene_cols]
      .var(ddof=1)
      .T
)

gene_variance.index.name = "gene"

# Save the results
gene_variance.to_csv(OUTPUT_DIR / "gene_variance_by_group.csv")


#BOXPLOT GENE VARIANCE
# Start with the three disease progression groups
groups = ["CP", "AP", "BC", "Imatinib"]

# Logarithmic axes require positive values
values = [
    gene_variance[group]
    .replace([np.inf, -np.inf], np.nan)
    .dropna()
    .loc[lambda x: x > 0]
    .to_numpy()
    for group in groups
]

fig, ax = plt.subplots(figsize=(7, 5))

ax.boxplot(values, showfliers=False)
ax.set_xticks(range(1, len(groups) + 1))
ax.set_xticklabels(groups)
ax.set_yscale("log")

ax.set_xlabel("Progression Stage")
ax.set_ylabel("Within-group gene variance (log scale)")
ax.set_title("Distribution of gene variances by Progression Stage")

fig.tight_layout()
fig.savefig(OUTPUT_DIR / "gene_variance_boxplot.png", dpi=300)
if not args.no_show:
    plt.show()
plt.close(fig)
