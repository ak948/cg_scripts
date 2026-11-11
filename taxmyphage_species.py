import pandas as pd
import networkx as nx
import numpy as np

# Load the upper triangular similarity matrix
df = pd.read_csv("top_right_matrix.tsv", sep="\t", index_col=0)

# Convert strings to float, if necessary
df = df.apply(pd.to_numeric)

# Symmetrize the matrix: fill lower triangle with upper triangle values
df_sym = df.copy()
for i in range(len(df)):
    for j in range(i):
        df_sym.iat[i, j] = df_sym.iat[j, i]

# Function to build similarity clusters
def get_similarity_clusters(similarity_df, threshold):
    G = nx.Graph()
    genomes = similarity_df.index.tolist()
    G.add_nodes_from(genomes)

    for i, g1 in enumerate(genomes):
        for j in range(i + 1, len(genomes)):
            g2 = genomes[j]
            if similarity_df.loc[g1, g2] >= threshold:
                G.add_edge(g1, g2)

    clusters = list(nx.connected_components(G))
    return clusters

# Get clusters
species_clusters = get_similarity_clusters(df_sym, 95)
genus_clusters = get_similarity_clusters(df_sym, 70)

# Map genomes to cluster numbers
genome_to_species = {}
for i, cluster in enumerate(species_clusters, 1):
    for genome in cluster:
        genome_to_species[genome] = i

genome_to_genus = {}
for i, cluster in enumerate(genus_clusters, 1):
    for genome in cluster:
        genome_to_genus[genome] = i

# Create final DataFrame
output_df = pd.DataFrame({
    "Genome": df_sym.index
})
output_df["Species_Number"] = output_df["Genome"].map(genome_to_species)
output_df["Genus_Number"] = output_df["Genome"].map(genome_to_genus)

# Save to TSV
output_df.to_csv("genome_clusters.tsv", sep="\t", index=False)

print("✅ Symmetrized and clustered. Results saved to 'genome_clusters.tsv'")
