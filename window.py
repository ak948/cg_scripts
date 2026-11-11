import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

df = pd.read_csv("JG024_cg.tsv", sep="\t")

# Compute binary presence
df["Stimulating"] = df["Number of Immune Stimulating CpGs"].diff().fillna(df["Number of Immune Stimulating CpGs"])
df["Stimulating"] = df["Stimulating"].apply(lambda x: 1 if x == 1 else 0)

df["Suppressing"] = df["Number of Suppressing CpGs"].diff().fillna(df["Number of Suppressing CpGs"])
df["Suppressing"] = df["Suppressing"].apply(lambda x: 1 if x == 1 else 0)

# Sliding window
window_size = 1000
max_pos = df["Genome Location"].max()
bins = np.arange(0, max_pos + window_size, window_size)

df["Stim_bin"] = pd.cut(df["Genome Location"], bins, labels=bins[:-1])
df["Supp_bin"] = pd.cut(df["Genome Location"], bins, labels=bins[:-1])

stim_density = df.groupby("Stim_bin")["Stimulating"].sum()
supp_density = df.groupby("Supp_bin")["Suppressing"].sum()

plt.figure(figsize=(14, 5))
plt.plot(stim_density.index.astype(int), stim_density.values, label="Stimulating Motif Density", color="green")
plt.plot(supp_density.index.astype(int), supp_density.values, label="Suppressing Motif Density", color="red")
plt.xlabel("Genome Position")
plt.ylabel("Number of motifs per 5000 bp")
plt.title("Motif Density Across Genome (Sliding Window)")
plt.legend()
plt.tight_layout()
plt.savefig("JG024_cg_1000bp_window.svg", format="svg")
plt.show()

