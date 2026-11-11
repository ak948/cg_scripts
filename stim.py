import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import argparse
from scipy.stats import pearsonr


# Argument parser
parser = argparse.ArgumentParser(description="Multiplot of phage and eukaryotic viruses by genome composition.")
parser.add_argument("--phage", required=True, help="TSV file containing phage data")
parser.add_argument("--euk", required=True, help="TSV file containing eukaryotic virus data")
parser.add_argument("--x-axis", required=True, help="Column name for x-axis")
parser.add_argument("--y-axis", required=True, help="Column name for y-axis")
args = parser.parse_args()

# Load data
phage_df = pd.read_csv(args.phage, sep="\t")
euk_df = pd.read_csv(args.euk, sep="\t")

# Add virus type column
phage_df["Virus Type"] = "Phage"
euk_df["Virus Type"] = "Eukaryotic Virus"

# Combine datasets
df = pd.concat([phage_df, euk_df], ignore_index=True)

# Plot specs
plot_specs = [
    ("Phage", "ssDNA"),
    ("Phage", "dsDNA"),
    ("Eukaryotic Virus", "ssDNA"),
    ("Eukaryotic Virus", "dsDNA"),
    ("Eukaryotic Virus", "ssRNA"),
    ("Eukaryotic Virus", "dsRNA"),
]

# Define colors
palette = {
    ("Phage", "ssDNA"): "C8",
    ("Phage", "dsDNA"): "C4",
    ("Eukaryotic Virus", "ssDNA"): "C3",
    ("Eukaryotic Virus", "dsDNA"): "C1",
    ("Eukaryotic Virus", "ssRNA"): "C0",
    ("Eukaryotic Virus", "dsRNA"): "C2",
}

# Set theme
sns.set_theme()
fontsize = 9

# Bigger figure for clarity
fig, axes = plt.subplots(nrows=3, ncols=2, figsize=(16, 18), sharex=False, sharey=False)
axes_flat = axes.flatten()

# Plot each genome group
for i, (virus_type, genome) in enumerate(plot_specs):
    ax = axes_flat[i]
    sub_df = df[(df["Virus Type"] == virus_type) & (df["Genome Composition"] == genome)]

    if not sub_df.empty:
        # Scatter plot
        sns.regplot(
            data=sub_df,
            x=args.x_axis,
            y=args.y_axis,
            ax=ax,
            scatter=True,
            fit_reg=True,
            scatter_kws={"s": 10, "alpha": 0.6, "color": palette[(virus_type, genome)]},
            line_kws={"color": palette[(virus_type, genome)],"linestyle": "--", "linewidth": 1}
        )

        # Pearson correlation
        x_vals = sub_df[args.x_axis]
        y_vals = sub_df[args.y_axis]

        # Check for sufficient data and non-NaN
        if len(x_vals) > 1 and x_vals.notna().all() and y_vals.notna().all():
            r, p = pearsonr(x_vals, y_vals)
            r_text = f"p = {r:.3f}"
        else:
            r_text = "p = NA"


        # Add correlation text in upper left corner
        ax.text(
            0.05, 0.95,
            r_text,
            transform=ax.transAxes,
            fontsize=fontsize,
            verticalalignment='top',
            horizontalalignment='left'
        )

        ax.set_title(f"{virus_type} | {genome}", fontsize=fontsize + 1)
    else:
        ax.set_title(f"No data: {virus_type} | {genome}", fontsize=fontsize + 1, color="red")

    ax.set_xlabel(args.x_axis, fontsize=fontsize)
    ax.set_ylabel(args.y_axis, fontsize=fontsize)
    ax.tick_params(labelsize=fontsize - 1)
    ax.set_ylim(bottom=-0, top=15)
    ax.set_xlim(left=0)

# Custom legend
legend_elements = [
    Line2D([0], [0], marker='o', color='w', label=f"{virus_type}: {genome}",
           markerfacecolor=palette[(virus_type, genome)], markersize=6)
    for (virus_type, genome) in plot_specs
]

# Add legend outside
fig.legend(
    handles=legend_elements,
    loc='center right',
    fontsize=fontsize,
    title="Genome Composition",
    title_fontsize=fontsize
)

# Adjust layout
plt.subplots_adjust(
    left=0.07,
    right=0.85,  # Leave space for legend
    top=0.95,
    bottom=0.06,
    hspace=0.45,  # Vertical spacing
    wspace=0.35   # Horizontal spacing
)


plt.show()
