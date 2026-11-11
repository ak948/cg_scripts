import csv
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import pearsonr
import argparse
from argparse import ArgumentParser
import statsmodels.api as sm
from matplotlib.lines import Line2D

# Set up argument parser
parser = argparse.ArgumentParser()
parser.add_argument("file", help="Input file(s)")
parser.add_argument("--phage", help="If using phage genomes", action="store_true")
parser.add_argument("--dnaeukaryoticvirus", help="If using DNA eukaryotic virus genomes", action="store_true")
parser.add_argument("--rnaeukaryoticvirus", help="If using RNA eukaryotic virus genomes", action="store_true")
parser.add_argument("--y-axis1", required=True, help="First Value to use for y-axis")
parser.add_argument("--y-axis2", required=True, help="Second Value to use for y-axis")
parser.add_argument("--y-axis3", required=True, help="Third Value to use for y-axis")
parser.add_argument("--x-axis1", required=True, help="First Value to use for x-axis")
parser.add_argument("--x-axis2", required=True, help="Second Value to use for x-axis")
args = parser.parse_args()

# Load data
df = pd.read_csv(f"{args.file}", sep="\t")
sns.set_theme()

# Font size
fontsize = 8

# Axes
x_axes = [args.x_axis1, args.x_axis2]
y_axes = [args.y_axis1, args.y_axis2, args.y_axis3]

# Determine compositions and labels
if args.phage:
    compositions = ["dsDNA", "ssDNA"]
    palette = {"ssDNA": "C8", "dsDNA": "C4"}
    virus_label = "Phage"
elif args.dnaeukaryoticvirus:
    compositions = ["dsDNA", "ssDNA"]
    palette = {"dsDNA": "C1", "ssDNA": "C3"}
    virus_label = "Eukaryotic Virus"
elif args.rnaeukaryoticvirus:
    compositions = ["dsRNA", "ssRNA"]
    palette = {"dsRNA": "C2", "ssRNA": "C0"}
    virus_label = "Eukaryotic Virus"
else:
    raise ValueError("Please specify --phage, --dnaeukaryoticvirus, or --rnaeukaryoticvirus")

# Set up figure: 6 rows × 2 columns
fig, axes = plt.subplots(nrows=6, ncols=2, figsize=(12, 28), sharex=False, sharey=False)

yaxis_max_values = {}
for y in y_axes:
    max_value = df[y].max()
    yaxis_max_values[y] = max_value

# Plot layout: one column per genome composition
for col_idx, comp in enumerate(compositions):  # col 0: first comp, col 1: second comp
    comp_df = df[df["Genome Composition"] == comp]
    plot_row = 0  # row index in column

    for x in x_axes:
        for y in y_axes:
            ax = axes[plot_row][col_idx]
            sns.scatterplot(
                data=comp_df,
                x=x,
                y=y,
                ax=ax,
                s=10,
                alpha=0.5,
                color=palette[comp],
                label=comp if plot_row == 0 else "",  # Label only once per column
            )
            ax.set_title(f"{comp} | X: {x}, Y: {y}", fontsize=fontsize)
            ax.set_xlabel(x, fontsize=fontsize)
            ax.set_ylabel(y, fontsize=fontsize)
            ax.tick_params(labelsize=fontsize)
            ax.set_ylim(bottom=0, top=yaxis_max_values[y])
            plot_row += 1

# Add global legend in upper right
legend_elements = [
    Line2D([0], [0], marker='o', color='w', label=f"{virus_label}: {key}",
           markerfacecolor=color, markersize=6)
    for key, color in palette.items()
]
fig.legend(handles=legend_elements, loc='upper right', fontsize=fontsize, title="Genome Composition")

# Adjust layout to reduce overlap
plt.subplots_adjust(hspace=0.8, wspace=0.4, top=0.96, right=0.85)

plt.show()
