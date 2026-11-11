import pandas as pd
import numpy as np
from scipy.stats import pearsonr
file_path = "all_euk_viral_cgs.tsv"
df = pd.read_csv(file_path, sep='\t')
if "Genome Composition" not in df.columns or "G+C Content" not in df.columns:
    raise ValueError("Missing required column: 'Genome Composition' or 'G+C Content'")
df["G+C Content"] = pd.to_numeric(df["G+C Content"], errors='coerce')
df = df.dropna(subset=["G+C Content"])
numeric_cols = df.select_dtypes(include=[np.number]).columns.tolist()
numeric_cols = [col for col in numeric_cols if col != "G+C Content"]
grouped = df.groupby("Genome Composition")
results = {}
for name, group in grouped:
    group_results = {}
    for col in numeric_cols:
        valid = group[["G+C Content", col]].dropna()
        if len(valid) >= 2:
            corr, pval = pearsonr(valid["G+C Content"], valid[col])
            group_results[col] = {"correlation": corr, "p-value": pval}
        else:
            group_results[col] = {"correlation": np.nan, "p-value": np.nan}
    results[name] = group_results
output_rows = []
for genome_comp, correlations in results.items():
    for col, stats in correlations.items():
        output_rows.append({
            "Genome Composition": genome_comp,
            "Column": col,
            "Correlation with G+C Content": stats["correlation"],
            "P-value": stats["p-value"]
        })
output_df = pd.DataFrame(output_rows)
output_df.to_csv("euk_viral_gc_content_correlations_by_composition.csv", index=False)