import csv
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import pearsonr
import argparse
from argparse import ArgumentParser
import statsmodels.api as sm

parser = argparse.ArgumentParser()

parser.add_argument("file", help="Input file(s)")

group = parser.add_mutually_exclusive_group()
group.add_argument("--phage", help="If using phage genomes", action="store_true")
group.add_argument("--eukaryoticvirus", help="If using eukaryotic virus genome", action="store_true")

parser.add_argument("--DinucOdds", help="Produce Violin plot of Dinucleotide Odds Ratios", action="store_true")
parser.add_argument("--CodonOdds", help="Produce Violin plot of RSCUs", action="store_true")
parser.add_argument("--CGCodonOdds", help="Produce Violin plot of RSCUs for codons containing CG", action="store_true")
parser.add_argument("--CpGvGC", help="Produce Scatter plot of CpG Odds Ratios against G+C Content", action="store_true")
parser.add_argument("--TpAvGC", help="Produce Scatter plot of TpA Odds Ratios against G+C Content", action="store_true")
parser.add_argument("--GpCvGC", help="Produce Scatter plot of GpC Odds Ratios against G+C Content", action="store_true")
parser.add_argument("--genomecompsplit", help="Split plots based on Genome Composition", action="store_true")
parser.add_argument("--Violin", help="Violin Chart for comparing phage and Eukaryotic Viruses", action="store_true")
parser.add_argument("--yaxis", help="Column to use for y-axis data", required=False)
args = parser.parse_args()

if args.phage:
    palette = {"ssDNA": "C8", "dsDNA": "C4"}
elif args.eukaryoticvirus:
    palette = {"dsDNA": "C1", "ssDNA": "C3",
               "dsRNA": "C2", "ssRNA": "C0"}

if args.DinucOdds:
    df = pd.read_csv(f"{args.file}", sep="\t")
    df_melted = df.melt(id_vars=['Genome Composition'],value_vars=['CpG Odds Ratio', 'ApT Odds Ratio', 'TpA Odds Ratio', 'GpC Odds Ratio',
                                    'ApA Odds Ratio', 'TpT Odds Ratio', 'ApC Odds Ratio',  'GpT Odds Ratio',
                                    'ApG Odds Ratio', 'CpT Odds Ratio', 'CpA Odds Ratio', 'TpG Odds Ratio',
                                    'CpC Odds Ratio', 'GpG Odds Ratio', 'GpA Odds Ratio', 'TpC Odds Ratio'],
                        var_name='Dinucleotide', value_name='Odds Ratio')
    df_melted['Dinucleotide'] = df_melted['Dinucleotide'].str.replace(' Odds Ratio', '')
    plt.figure(figsize=[15,9])
    sns.set_style("whitegrid")
    with sns.color_palette("bright"):
        if args.genomecompsplit:
            if args.phage:
                sns.violinplot(data=df_melted, x='Dinucleotide', y='Odds Ratio', hue='Genome Composition', palette=palette)
            elif args.eukaryoticvirus:
                sns.violinplot(data=df_melted, x='Dinucleotide', y='Odds Ratio', hue='Genome Composition', palette=palette)
        else:
            if args.phage:
                sns.violinplot(data=df_melted, x='Dinucleotide', y='Odds Ratio', palette=palette)
            elif args.eukaryoticvirus:
                sns.violinplot(data=df_melted, x='Dinucleotide', y='Odds Ratio', palette=palette)
    plt.axhline(y=1.0, color='black', linewidth=1, linestyle='-', label="y=1.0")  # Solid line at y=1.0
    plt.axhline(y=0.75, color='red', linewidth=1, linestyle='--', label="y=0.75")  # Dashed line at y=0.75
    plt.axhline(y=1.25, color='blue', linewidth=1, linestyle='--', label="y=1.25")  # Dashed line at y=1.25
    plt.ylim(bottom=0)
    plt.show()

if args.GpCvGC:
    equations_text = ""
    pearsons = ""
    df = pd.read_csv(f"{args.file}", sep="\t")

    for i, group in enumerate(df["Genome Composition"].unique()):
        group_data = df[df["Genome Composition"] == group]

        # Fit a regression model for the current group
        X = group_data["G+C Content"]
        y = group_data["CpA Odds Ratio"]
        X = sm.add_constant(X)  # Add constant for intercept
        model = sm.OLS(y, X).fit()  # Ordinary Least Squares regression

        # Get the equation of the line and R-squared value
        slope, intercept = model.params[1], model.params[0]
        r_squared = model.rsquared
        equation = f"{group}: y = {slope:.3f}x + {intercept:.3f}, R² = {r_squared:.3f}"
        print(f"GpC: {equation}")
        equations_text += equation + "\n"

        pear, _ = pearsonr(group_data["G+C Content"], group_data["CpA Odds Ratio"])
        pearsons += f'{group}: p: %.3f' % pear + "\n"

    plt.figure(figsize=[10, 6])
    sns.set_theme()
    with sns.color_palette("bright"):
        if args.genomecompsplit:
            if args.phage:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="CpA Odds Ratio", hue="Genome Composition", scatter_kws={"s": 3, "alpha":0.3},
                    line_kws={"ls": "--"}, palette=palette)
            elif args.eukaryoticvirus:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="CpA Odds Ratio", hue="Genome Composition", scatter_kws={"s": 3, "alpha": 0.3},
                    line_kws={"ls": "--"}, palette=palette)
        else:
            if args.phage:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="CpA Odds Ratio", scatter_kws={"s": 3, "alpha":0.3},
                    line_kws={"ls": "--"}, palette=palette)
            elif args.eukaryoticvirus:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="CpA Odds Ratio", scatter_kws={"s": 3, "alpha": 0.3},
                    line_kws={"ls": "--"}, palette=palette)
    plt.text(0.98, 0.98, pearsons, transform=plt.gca().transAxes, fontsize=10, verticalalignment='top',
             horizontalalignment='right', bbox=dict(facecolor='none', edgecolor='none', alpha=0.7))
    #plt.ylim(bottom=-0)
    #plt.ylim(top=2.2)
    plt.show()

if args.CpGvGC:
    equations_text = ""
    pearsons = ""
    df = pd.read_csv(f"{args.file}", sep="\t")

    for i, group in enumerate(df["Genome Composition"].unique()):
        group_data = df[df["Genome Composition"] == group]

        # Fit a regression model for the current group
        X = group_data["G+C Content"]
        y = group_data["CpG Odds Ratio"]
        X = sm.add_constant(X)  # Add constant for intercept
        model = sm.OLS(y, X).fit()  # Ordinary Least Squares regression

        # Get the equation of the line and R-squared value
        slope, intercept = model.params[1], model.params[0]
        r_squared = model.rsquared
        equation = f"{group}: y = {slope:.3f}x + {intercept:.3f}, R² = {r_squared:.3f}"
        print(f"CpG: {equation}")
        equations_text += equation + "\n"

        pear, _ = pearsonr(group_data["G+C Content"], group_data["CpG Odds Ratio"])
        pearsons += f'{group}: p: %.3f' % pear + "\n"

    #plt.figure(figsize=[10, 6])
    sns.set_theme()
    with sns.color_palette("bright"):
        if args.genomecompsplit:
            if args.phage:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="CpG Odds Ratio", hue="Genome Composition", scatter_kws={"s": 3, "alpha":0.3},
                    line_kws={"ls": "--"}, palette=palette)
            elif args.eukaryoticvirus:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="CpG Odds Ratio", hue="Genome Composition", scatter_kws={"s": 3, "alpha": 0.3},
                    line_kws={"ls": "--"}, palette=palette)
        else:
            if args.phage:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="CpG Odds Ratio", scatter_kws={"s": 3, "alpha":0.3},
                    line_kws={"ls": "--"}, palette=palette)
            elif args.eukaryoticvirus:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="CpG Odds Ratio", scatter_kws={"s": 3, "alpha": 0.3},
                    line_kws={"ls": "--"}, palette=palette)
    plt.text(0.98, 0.98, pearsons, transform=plt.gca().transAxes, fontsize=10, verticalalignment='top',
             horizontalalignment='right', bbox=dict(facecolor='none', edgecolor='none', alpha=0.7))
    plt.ylim(bottom=-0)
    plt.ylim(top=2.2)
    plt.show()

if args.TpAvGC:
    equations_text = ""
    pearsons = ""
    df = pd.read_csv(f"{args.file}", sep="\t")

    for i, group in enumerate(df["Genome Composition"].unique()):
        group_data = df[df["Genome Composition"] == group]

        # Fit a regression model for the current group
        X = group_data["G+C Content"]
        y = group_data["TpA Odds Ratio"]
        X = sm.add_constant(X)  # Add constant for intercept
        model = sm.OLS(y, X).fit()  # Ordinary Least Squares regression

        # Get the equation of the line and R-squared value
        slope, intercept = model.params[1], model.params[0]
        r_squared = model.rsquared
        equation = f"{group}: y = {slope:.3f}x + {intercept:.3f}, R² = {r_squared:.3f}"
        print(f"TpA: {equation}")
        equations_text += equation + "\n"

        pear, _ = pearsonr(group_data["G+C Content"], group_data["TpA Odds Ratio"])
        pearsons += f'{group}: p: %.3f' % pear + "\n"

    #plt.figure(figsize=[10, 6])
    sns.set_theme()
    with sns.color_palette("bright"):
        if args.genomecompsplit:
            if args.phage:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="TpA Odds Ratio", hue="Genome Composition", scatter_kws={"s": 3, "alpha":0.3},
                    line_kws={"ls": "--"}, palette=palette
                )
            elif args.eukaryoticvirus:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="TpA Odds Ratio", hue="Genome Composition", scatter_kws={"s": 3, "alpha": 0.3},
                    line_kws={"ls": "--"}, palette=palette
                )
        else:
            if args.phage:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="TpA Odds Ratio", scatter_kws={"s": 3, "alpha":0.3},
                    line_kws={"ls": "--"}, palette=palette
                )
            elif args.eukaryoticvirus:
                sns.lmplot(
                    data=df,
                    x="G+C Content", y="TpA Odds Ratio", scatter_kws={"s": 3, "alpha": 0.3},
                    line_kws={"ls": "--"}, palette=palette)
    plt.text(0.98, 0.98, pearsons, transform=plt.gca().transAxes, fontsize=10, verticalalignment='top',
             horizontalalignment='right', bbox=dict(facecolor='none', edgecolor='none', alpha=0.7))
    plt.ylim(bottom=-0)
    plt.ylim(top=2.2)
    plt.show()

if args.CodonOdds:  # Adjust this to the correct flag you're using
    df = pd.read_csv(f"{args.file}", sep="\t")

    # Select only columns that match "Codon {codon} RSCU"
    codon_rscu_columns = [col for col in df.columns if col.startswith("Codon ") and col.endswith(" RSCU")]

    # Melt the dataframe for plotting
    df_melted = df.melt(id_vars=['Genome Composition'], value_vars=codon_rscu_columns,
                        var_name='Codon', value_name='RSCU')

    # Clean up the 'Codon' column name (remove "Codon " prefix and " RSCU" suffix)
    df_melted['Codon'] = df_melted['Codon'].str.extract(r'Codon (\w{3}) RSCU')

    # Plotting
    plt.figure(figsize=[20, 10])
    sns.set_style("whitegrid")
    with sns.color_palette("bright"):
        if args.genomecompsplit:
            if args.phage:
                sns.violinplot(data=df_melted, x='Codon', y='RSCU', hue='Genome Composition', palette=palette)
            elif args.eukaryoticvirus:
                sns.violinplot(data=df_melted, x='Codon', y='RSCU', hue='Genome Composition',
                               palette=palette)
        else:
            if args.phage:
                sns.violinplot(data=df_melted, x='Codon', y='RSCU', palette=palette)
            elif args.eukaryoticvirus:
                sns.violinplot(data=df_melted, x='Codon', y='RSCU',
                               palette=palette)

    # Reference lines
    plt.axhline(y=1.0, color='black', linewidth=1, linestyle='-')
    plt.axhline(y=0.75, color='red', linewidth=1, linestyle='--')
    plt.axhline(y=1.25, color='blue', linewidth=1, linestyle='--')

    plt.xticks(rotation=90)
    plt.tight_layout()
    plt.show()

if args.CGCodonOdds:
    df = pd.read_csv(f"{args.file}", sep="\t")

    # Select only columns matching "Codon XXX RSCU"
    codon_rscu_columns = [col for col in df.columns if col.startswith("Codon ") and col.endswith(" RSCU")]

    # Melt the DataFrame
    df_melted = df.melt(id_vars=['Genome Composition'], value_vars=codon_rscu_columns, var_name='Codon', value_name='RSCU')

    # Extract codon triplet (e.g., "ACG" from "Codon ACG RSCU")
    df_melted['Codon'] = df_melted['Codon'].str.extract(r'Codon (\w{3}) RSCU')

    # Filter to include only codons that contain the substring "CG"
    df_melted = df_melted[df_melted['Codon'].str.contains("CG")]

    # Plotting
    plt.figure(figsize=[10, 6])
    sns.set_style("whitegrid")
    with sns.color_palette("bright"):
        if args.genomecompsplit:
            if args.phage:
                sns.violinplot(data=df_melted, x='Codon', y='RSCU', hue='Genome Composition', palette=palette)
            elif args.eukaryoticvirus:
                sns.violinplot(data=df_melted, x='Codon', y='RSCU', hue='Genome Composition', palette=palette)
        else:
            if args.phage:
                sns.violinplot(data=df_melted, x='Codon', y='RSCU', palette="bright")
            elif args.eukaryoticvirus:
                sns.violinplot(data=df_melted, x='Codon', y='RSCU', palette="bright")

    # Reference lines
    plt.axhline(y=1.0, color='black', linewidth=1, linestyle='-')
    plt.axhline(y=0.75, color='red', linewidth=1, linestyle='--')
    plt.axhline(y=1.25, color='blue', linewidth=1, linestyle='--')

    plt.title("RSCU for Codons Containing CG")
    plt.xticks(rotation=45)
    plt.tight_layout()
    plt.show()

if args.Violin:
    df = pd.read_csv(f"{args.file}", sep="\t", low_memory=False)
    plt.figure(figsize=[15,9])

    palette = {"ssDNA Phage": "C8", "dsDNA Phage": "C4", "dsDNA Eukaryotic Virus": "C1", "ssDNA Eukaryotic Virus": "C3",
                    "dsRNA Eukaryotic Virus": "C2", "ssRNA Eukaryotic Virus": "C0"}

    sns.set_style("whitegrid")
    with sns.color_palette("bright"):
        sns.violinplot(data=df, x='Genome Composition', y=args.yaxis, palette=palette)
        #plt.yscale('log')
        plt.ylim(bottom=-0)
        #plt.ylim(top=16)
        plt.show()