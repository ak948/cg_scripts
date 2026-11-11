import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt



if args.CodonOdds:  # Adjust this to the correct flag you're using
    df = pd.read_csv(f"{args.file}", sep="\t")

    # Automatically select all columns that start with "Codon "
    codon_columns = [col for col in df.columns if col.startswith("Codon ")]

    # Melt the dataframe for seaborn plotting
    df_melted = df.melt(id_vars=['Genome Composition'], value_vars=codon_columns,
                        var_name='Codon', value_name='Odds Ratio')

    # Optional: remove "Codon " prefix from the column names for display
    df_melted['Codon'] = df_melted['Codon'].str.replace('Codon ', '', regex=False)

    # Plotting
    plt.figure(figsize=[20, 10])
    sns.set_style("whitegrid")
    with sns.color_palette("bright"):
        if args.phage:
            sns.violinplot(data=df_melted, x='Codon', y='Odds Ratio', hue='Genome Composition', palette=["C4", "C8"])
        elif args.eukaryoticvirus:
            sns.violinplot(data=df_melted, x='Codon', y='Odds Ratio', hue='Genome Composition',
                           palette=["C0", "C1", "C2", "C3"])

    # Reference lines
    plt.axhline(y=1.0, color='black', linewidth=1, linestyle='-')
    plt.axhline(y=0.75, color='red', linewidth=1, linestyle='--')
    plt.axhline(y=1.25, color='blue', linewidth=1, linestyle='--')

    plt.xticks(rotation=90)  # Rotate x-axis labels for readability
    plt.tight_layout()
    plt.show()
