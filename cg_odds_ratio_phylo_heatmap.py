import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt

# # Load TSV
# df = pd.read_csv("phage_sim_cgs.tsv", sep="\t")
# print("Loaded")
#
# # Ensure correct column names
# # Replace if needed
# genomes = df["Genome"]
# values = df["CpG Odds Ratio"].values
#
# # Create pairwise matrix
# # Option 1: ratio (diagonal = 1)
# matrix = values[:, None] / values[None, :]
#
# # Option 2: percent difference (symmetric, diagonal = 0)
# # matrix = np.abs(values[:, None] - values[None, :]) / ((values[:, None] + values[None, :]) / 2)

# Convert to DataFrame
# heatmap_df = pd.DataFrame(matrix, index=genomes, columns=genomes)
# heatmap_df.to_csv("pairwise_cpg_comparison.tsv", sep="\t")
# print("Pairwise comparison done")

dt = pd.read_csv("pairwise_cpg_comparison.tsv", sep="\t")
# Plot heatmap
plt.figure(figsize=(10, 8))
sns.heatmap(dt, cmap="viridis")

plt.title("Pairwise CpG Odds Ratio Comparison")
plt.xticks(rotation=90)
plt.yticks(rotation=0)

plt.tight_layout()
plt.show()