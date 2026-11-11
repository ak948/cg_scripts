import os
import csv
import pandas as pd
import numpy as np

with open('overall_dna_phage_genus_cgs.tsv', 'wt') as out_file:
    tsv_writer = csv.writer(out_file, delimiter='\t')
    tsv_writer.writerow(['Genus', 'Average Genomes Length', 'Average Odds Ratio', 'Average CG %',
                         'Average Immune Stimulating CpG %', 'Average Suppressing CpG %',
                         'Average Immune Stimulating CpG:Suppressing CpG', 'Average % of CpGs that are Stimulating'])

df = pd.read_csv('overall_dna_phage_rep_cgs.tsv', sep='\t')
unique_genera = df['Genus'].unique()
unique_genera = sorted(unique_genera)  # Sort unique values for consistent column order

for genus in unique_genera:
    genus_genome_length = []
    genus_odds_ratio = []
    genus_cg_percent = []
    genus_immune_stimulating_cg_percent = []
    genus_suppressing_cg_percent = []
    genus_stimulating_to_suppressing_ratio = []
    genus_percent_of_cgs_that_are_stimulating = []
    with open('overall_dna_phage_rep_cgs.tsv', 'r') as file:
        reader = csv.DictReader(file, delimiter='\t')
        for row in reader:
            if row['Genus'] == genus:
                genome_length = row['Genome Length']
                odds_ratio = row['Odds Ratio']
                cg_percent = row['CG %']
                immune_stimulating_cg_percent = row['Immune Stimulating CG %']
                suppressing_cg_percent = row['Immune Suppressing CG %']
                stimulating_to_suppressing_ratio = row['Stimulating CpG:Suppressing CpG']
                percent_of_cgs_that_are_stimulating = row['% of CpGs that are Stimulating']
                genus_genome_length.append(int(genome_length))
                genus_odds_ratio.append(float(odds_ratio))
                genus_cg_percent.append(float(cg_percent))
                genus_immune_stimulating_cg_percent.append(float(immune_stimulating_cg_percent))
                genus_suppressing_cg_percent.append(float(suppressing_cg_percent))
                genus_stimulating_to_suppressing_ratio.append(float(stimulating_to_suppressing_ratio))
                genus_percent_of_cgs_that_are_stimulating.append(float(percent_of_cgs_that_are_stimulating))

    genus_genome_lengths = np.array(genus_genome_length)
    genus_odds_ratios = np.array(genus_odds_ratio)
    genus_cg_percents = np.array(genus_cg_percent)
    genus_immune_stimulating_cg_percents = np.array(genus_immune_stimulating_cg_percent)
    genus_suppressing_cg_percents = np.array(genus_suppressing_cg_percent)
    genus_stimulating_to_suppressing_ratios = np.array(genus_stimulating_to_suppressing_ratio)
    genus_percents_of_cgs_that_are_stimulating = np.array(genus_percent_of_cgs_that_are_stimulating)
    mean_genus_genome_length = np.mean(genus_genome_lengths)
    mean_genus_odds_ratio = np.mean(genus_odds_ratios)
    mean_genus_cg_percent = np.mean(genus_cg_percents)
    mean_genus_immune_stimulating_cg_percent = np.mean(genus_immune_stimulating_cg_percents)
    mean_genus_suppressing_cg_percent = np.mean(genus_suppressing_cg_percents)
    mean_genus_stimulating_to_suppressing_ratio = np.mean(genus_stimulating_to_suppressing_ratios)
    mean_genus_percent_of_cgs_that_are_stimulating = np.mean(genus_percents_of_cgs_that_are_stimulating)

    with open('overall_dna_phage_genus_cgs.tsv', 'a') as out_file:
        tsv_writer = csv.writer(out_file, delimiter='\t')
        tsv_writer.writerow([f'{genus}', f'{mean_genus_genome_length}', f'{mean_genus_odds_ratio}',
                             f'{mean_genus_cg_percent}', f'{mean_genus_immune_stimulating_cg_percent}',
                             f'{mean_genus_suppressing_cg_percent}',
                             f'{mean_genus_stimulating_to_suppressing_ratio}',
                             f'{mean_genus_percent_of_cgs_that_are_stimulating}'])
