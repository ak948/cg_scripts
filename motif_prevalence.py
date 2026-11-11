import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

# Load table
df = pd.read_csv("AKEP_004_cg.tsv", sep="\t")

# -----------------------------
# Original cumulative count plot
# -----------------------------
plt.figure(figsize=(12, 6))

plt.plot(df["Genome Location"], df["Number of CpGs"], label="CpG Count", linewidth=2)
plt.plot(df["Genome Location"], df["Number of Immune Stimulating CpGs"], label="Stimulating Motifs", linewidth=2)
plt.plot(df["Genome Location"], df["Number of Suppressing CpGs"], label="Suppressing Motifs", linewidth=2)

plt.xlabel("Genome Position")
plt.ylabel("Cumulative Count")
plt.title("Distribution of CpG and Immunomodulatory Motifs Across Genome")
plt.legend()
plt.tight_layout()
plt.savefig("AKEP_004_cg_prevalence.svg", format="svg")
plt.show()


# -----------------------------
# New binary presence/absence plot
# -----------------------------
# Compute binary columns based on cumulative counts
df["Stimulating"] = df["Number of Immune Stimulating CpGs"].diff().fillna(df["Number of Immune Stimulating CpGs"])
df["Stimulating"] = df["Stimulating"].apply(lambda x: 1 if x == 1 else 0)

df["Suppressing"] = df["Number of Suppressing CpGs"].diff().fillna(df["Number of Suppressing CpGs"])
df["Suppressing"] = df["Suppressing"].apply(lambda x: 1 if x == 1 else 0)

plt.figure(figsize=(12, 4))

plt.scatter(df["Genome Location"], df["Stimulating"], s=0.01, alpha=0.7, label="Stimulating Motif (1/0)")
plt.scatter(df["Genome Location"], df["Suppressing"], s=0.01, alpha=0.7, label="Suppressing Motif (1/0)")

plt.xlabel("Genome Position")
plt.ylabel("Motif Presence (1 = yes, 0 = no)")
plt.title("Binary Presence of Stimulating and Suppressing CpG Motifs Across Genome")
plt.yticks([0, 1])
plt.legend()
plt.tight_layout()
plt.savefig("AKEP_004_cg_binary.svg", format="svg")
plt.show()

plt.figure(figsize=(14,3))
plt.stem(df.loc[df["Stimulating"]==1, "Genome Location"], np.ones(sum(df["Stimulating"]==1)), linefmt='g-', markerfmt=' ', basefmt=' ')
plt.stem(df.loc[df["Suppressing"]==1, "Genome Location"], np.ones(sum(df["Suppressing"]==1))*1.1, linefmt='r-', markerfmt=' ', basefmt=' ')
plt.xlabel("Genome Position")
plt.yticks([])
plt.title("Motif Positions (Stimulating=green, Suppressing=red)")
plt.savefig("AKEP_004_cg_stem.svg", format="svg")
plt.show()