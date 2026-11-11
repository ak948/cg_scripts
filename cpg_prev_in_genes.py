import subprocess
import csv
import pandas as pd
from Bio import SeqIO
import argparse
import shutil
from argparse import ArgumentParser
import os
from collections import defaultdict
all_genes = defaultdict(list)


parser = argparse.ArgumentParser()
parser.add_argument("file", help="Input file(s)", nargs='+')
parser.add_argument("strands", help="Single-stranded or double-stranded virus, single or double",
                    choices=('single', 'double'))
parser.add_argument("--output", help="Name of Output File (Required)", required=True)
parser.add_argument("--phrogs", help="Location of PHROGS database", required=True)
args = parser.parse_args()


for file in args.file:
    genome_name = os.path.basename(file).split('.')[0]

    if not os.path.isfile(f'{args.output}'):
        with open(f'{args.output}', 'wt') as out_file:
            tsv_writer = csv.writer(out_file, delimiter='\t')
            tsv_writer.writerow(['Gene Annotation', 'Number of Copies','Average CpG Frequency',
                                 'Average Ratio of CpGs in Gene:CpGs in Genome', 'Min CpG Frequency',
                                 'Min Ratio of CpGs in Gene:CpGs in Genome', 'Max CpG Frequency',
                                 'Max Ratio of CpGs in Gene:CpGs in Genome', 'Average Stimulating CpG Frequency',
                                 'Average Ratio of Stimulating CpGs in Gene:Stimulating CpGs in Genome',
                                 'Min Stimulating CpG Frequency',
                                 'Min Ratio of Stimulating CpGs in Gene:Stimulating CpGs in Genome',
                                 'Max Stimulating CpG Frequency',
                                 'Max Ratio of Stimulating CpGs in Gene:Stimulating CpGs in Genome',
                                 'Average Suppressing CpG Frequency',
                                 'Average Ratio of Suppressing CpGs in Gene:Suppressing CpGs in Genome',
                                 'Min Suppressing CpG Frequency',
                                 'Min Ratio of Suppressing CpGs in Gene:Suppressing CpGs in Genome',
                                 'Max Suppressing CpG Frequency',
                                 'Max Ratio of Suppressing CpGs in Gene:Suppressing CpGs in Genome',
                                 'Average % of CpGs that are Stimulating',
                                 'Average Ratio of % Stim CpGs in Gene:% Stim CpGs in Genome',
                                 'Min % of CpGs that are Stimulating',
                                 'Min Ratio of % Stim CpGs in Gene:% Stim CpGs in Genome',
                                 'Max % of CpGs that are Stimulating',
                                 'Max Ratio of % Stim CpGs in Gene:% Stim CpGs in Genome', 'Average CpG Odds Ratio',
                                 'Average Ratio of CpG Odds Ratio in Gene:CpG Odds Ratio in Genome', 'Min CpG Odds Ratio',
                                 'Min Ratio of CpG Odds Ratio in Gene:CpG Odds Ratio in Genome', 'Max CpG Odds Ratio',
                                 'Max Ratio of CpG Odds Ratio in Gene:CpG Odds Ratio in Genome'])

    dt = pd.read_csv(f'motifs.tsv', sep='\t')
    stimulating_motifs = dt['Immune Stimulating']
    suppressing_motifs = dt['Immune Suppressing']

    # Annotate genome, for each gene get annotation and start and end position
    subprocess.run(f'prokka --outdir {genome_name} --prefix {genome_name} --hmms {args.phrogs} {file}', shell=True)
    genes = []
    for seq_record in SeqIO.parse(f"{genome_name}/{genome_name}.gbk", "genbank"):
        total_gene_number = 0
        gene_annotation = ""
        gene_start = 0
        gene_end = 0
        cgs_in_gene = 0
        stim_cgs_in_gene = 0
        supp_cgs_in_gene = 0
        for feature in seq_record.features:
            if feature.type == "CDS" or feature.type == "tRNA":
                genes.append({
                    "annotation": feature.qualifiers.get("product", ["unknown"])[0],
                    "start" : int(feature.location.start) + 1,
                    "end" : int(feature.location.end),
                    "cgs" : 0,
                    "cg_frequency" :0,
                    "cg_ratio" :0,
                    "stimulating_cgs": 0,
                    "stim_cgs_frequency" :0,
                    "stim_cgs_ratio" :0,
                    "suppressing_cgs": 0,
                    "supp_cgs_frequency" :0,
                    "supp_cgs_ratio" :0,
                    "number_of_cs": 0,
                    "number_of_gs":0,
                    "cg_percent_stim":0,
                    "cg_percent_stim_ratio":0,
                    "cg_odds_ratio":0,
                    "cg_odds_ratio_ratio":0
                })

                total_gene_number += 1
        total_gene_number = len(genes)
    # Run CpG script, for each CpG, record what number gene it is in based on base it is at and genes start and end positions
    cg_number = 0
    stimulating_cg_number = 0
    suppressing_cg_number = 0
    base_1 = None
    base_2 = None
    base_3 = None
    base_4 = None
    base_5 = None
    base_6 = None
    location_1 = None
    location_2 = None
    location_3 = None
    location_4 = None
    location_5 = None
    location_6 = None
    c_number = 0
    g_number = 0
    genome_length = 0
    previous_contig_length = 0
    gene_number = 0
    with open(f'{genome_name}_gene_cgs.tsv', 'wt') as out_file:
        tsv_writer = csv.writer(out_file, delimiter='\t')
        tsv_writer.writerow(
            ['Gene Number', 'Annotation', 'Number of CpGs', 'CpG Frequency', 'CpGs/Overall Genome CpGs',
             'Number of Stimulating CpGs', 'Stimulating CpG Frequency', 'Stimulating CpGs/Overall Genome Stimulating CpGs',
             'Number of Suppressing CpGs', 'Suppressing CpG Frequency', 'Suppressing CpGs/Overall Genome Suppressing CpGs',
             '% of CpGs that are Stimulating', '% Stim CpGs/Overall Genome % Stim CpGs', 'CpG Odds Ratio',
             'CpG Odds Ratio/Overall Genome CpG Odds Ratio'])

    genes_exhausted = False
    for seq_record in SeqIO.parse(f'{file}', 'fasta'):
        if gene_number >= len(genes):
            genes_exhausted = True
            break
        gene_end_location = genes[gene_number]["end"]
        genome_length += len(seq_record.seq)
        for index, letter in enumerate(seq_record.seq):
            current_location = index + previous_contig_length
            while current_location > gene_end_location:
                gene_number += 1

                if gene_number >= len(genes):
                    genes_exhausted = True
                    break

                gene_end_location = genes[gene_number]["end"]
                if genes_exhausted:
                    break
            if base_1 is None:
                base_1 = letter
                location_1 = index + previous_contig_length
                if location_1 > gene_end_location - 2:
                    gene_number += 1
                    if gene_number >= len(genes):
                        genes_exhausted = True
                        break

                    gene_end_location = genes[gene_number]["end"]
                if base_1 == "C":
                    c_number += 1
                    genes[gene_number]["number_of_cs"] += 1
                elif base_1 == "G":
                    g_number += 1
                    genes[gene_number]["number_of_gs"] += 1
            elif base_2 is None:
                base_2 = letter
                location_2 = index + previous_contig_length
                if location_2 > gene_end_location - 1:
                    gene_number += 1
                    if gene_number >= len(genes):
                        genes_exhausted = True
                        break

                    gene_end_location = genes[gene_number]["end"]
                if base_2 == "C":
                    c_number += 1
                    genes[gene_number]["number_of_cs"] += 1
                elif base_2 == "G":
                    g_number += 1
                    genes[gene_number]["number_of_gs"] += 1
            elif base_3 is None:
                base_3 = letter
                location_3 = index + previous_contig_length
                if location_3 > gene_end_location:
                    gene_number += 1

                    if gene_number >= len(genes):
                        genes_exhausted = True
                        break

                    gene_end_location = genes[gene_number]["end"]
                if base_3 == "C":
                    c_number += 1
                    genes[gene_number]["number_of_cs"] += 1
                elif base_3 == "G":
                    g_number += 1
                    genes[gene_number]["number_of_gs"] += 1
            elif base_4 is None:
                base_4 = letter
                location_4 = index + previous_contig_length
                if location_3 > gene_end_location:
                    gene_number += 1

                    if gene_number >= len(genes):
                        genes_exhausted = True
                        break

                    gene_end_location = genes[gene_number]["end"]
                if base_4 == "C":
                    c_number += 1
                    genes[gene_number]["number_of_cs"] += 1
                elif base_4 == "G":
                    g_number += 1
                    genes[gene_number]["number_of_gs"] += 1
            elif base_5 is None:
                base_5 = letter
                location_5 = index + previous_contig_length
                if location_3 > gene_end_location:
                    gene_number += 1

                    if gene_number >= len(genes):
                        genes_exhausted = True
                        break

                    gene_end_location = genes[gene_number]["end"]
                if base_5 == "C":
                    c_number += 1
                    genes[gene_number]["number_of_cs"] += 1
                elif base_5 == "G":
                    g_number += 1
                    genes[gene_number]["number_of_gs"] += 1
            elif base_6 is None:
                base_6 = letter
                location_6 = index + previous_contig_length
                if location_3 > gene_end_location:
                    gene_number += 1

                    if gene_number >= len(genes):
                        genes_exhausted = True
                        break

                    gene_end_location = genes[gene_number]["end"]
                if base_6 == "C":
                    c_number += 1
                    genes[gene_number]["number_of_cs"] += 1
                elif base_6 == "G":
                    g_number += 1
                    genes[gene_number]["number_of_gs"] += 1


                motif = base_1 + base_2 + base_3 + base_4 + base_5 + base_6
                if base_3 == 'C' and base_4 == 'G':
                    cg_number += 1
                    genes[gene_number]["cgs"] += 1
                    if motif in stimulating_motifs.values:
                        stimulating_cg_number += 1
                        genes[gene_number]["stimulating_cgs"] += 1
                    elif motif in suppressing_motifs.values:
                        suppressing_cg_number += 1
                        genes[gene_number]["suppressing_cgs"] += 1
            else:
                base_1 = base_2
                base_2 = base_3
                base_3 = base_4
                base_4 = base_5
                base_5 = base_6
                base_6 = letter
                location_1 = location_2
                location_2 = location_3
                location_3 = location_4
                location_4 = location_5
                location_5 = location_6
                location_6 = index + previous_contig_length
                if location_3 > gene_end_location:
                    gene_number += 1

                    if gene_number >= len(genes):
                        genes_exhausted = True
                        break

                    gene_end_location = genes[gene_number]["end"]
                if base_3 == 'C':
                    c_number += 1
                    genes[gene_number]["number_of_cs"] += 1
                elif base_3 == 'G':
                    g_number += 1
                    genes[gene_number]["number_of_gs"] += 1

                motif = base_1 + base_2 + base_3 + base_4 + base_5 + base_6
                if base_3 == 'C' and base_4 == 'G':
                    cg_number += 1
                    genes[gene_number]["cgs"] += 1
                    if motif in stimulating_motifs.values:
                        stimulating_cg_number += 1
                        genes[gene_number]["stimulating_cgs"] += 1
                    elif motif in suppressing_motifs.values:
                        suppressing_cg_number += 1
                        genes[gene_number]["suppressing_cgs"] += 1

            stimulating_cg_percent = 100 * (stimulating_cg_number / genome_length)
            suppressing_cg_percent = 100 * (suppressing_cg_number / genome_length)
            overall_cg_percent = 100 * (cg_number / genome_length)
            c_frequency = c_number / genome_length
            g_frequency = g_number / genome_length
            if cg_number == 0:
                stim_percent = 0
            else:
                stim_percent = (stimulating_cg_number / cg_number) * 100
            g_and_c_content = (g_number + c_number) / genome_length
            if args.strands == 'single':
                cg_percent = (cg_number / genome_length) * 100
                cg_odds_ratio = (cg_number / genome_length) / ((c_number / genome_length) * (g_number / genome_length))
            else:
                cg_frequency = cg_number / genome_length
                cg_percent = cg_frequency * 100
                if not (g_frequency + c_frequency) == 0:
                    cg_odds_ratio = (2 * (cg_frequency + cg_frequency)) / (
                            (c_frequency + g_frequency) * (c_frequency + g_frequency))
                else:
                    cg_odds_ratio = 0

            if genes_exhausted:
                break
        previous_contig_length = genome_length

        # Save the info for each gene in the genome
        with open(f'{genome_name}_gene_cgs.tsv', 'a') as out_file:
            tsv_writer = csv.writer(out_file, delimiter='\t')
            for gene_number in range(len(genes)):
                gene_cg_freq = genes[gene_number]["cgs"] / (genes[gene_number]["end"] - genes[gene_number]["start"])
                if cg_number == 0:
                    gene_cg_ratio = 0
                else:
                    gene_cg_ratio = genes[gene_number]["cgs"] / cg_number
                gene_length = genes[gene_number]["end"] - genes[gene_number]["start"]
                gene_stim_cg_freq = genes[gene_number]["stimulating_cgs"] / gene_length
                if stimulating_cg_number == 0:
                    gene_stim_cg_ratio = 0
                else:
                    gene_stim_cg_ratio = genes[gene_number]["stimulating_cgs"] / stimulating_cg_number
                gene_supp_cg_freq = genes[gene_number]["suppressing_cgs"] / gene_length
                if suppressing_cg_number == 0:
                    gene_supp_cg_ratio = 0
                else:
                    gene_supp_cg_ratio = genes[gene_number]["suppressing_cgs"] / suppressing_cg_number
                if genes[gene_number]["cgs"] == 0:
                    gene_percent_stim = 0
                else:
                    gene_percent_stim = (genes[gene_number]["stimulating_cgs"] / genes[gene_number]["cgs"]) * 100
                if stim_percent == 0:
                    gene_percent_stim_ratio =0
                else:
                    gene_percent_stim_ratio = gene_percent_stim / stim_percent

                if args.strands == 'single':
                    gene_cg_odds_ratio = (genes[gene_number]["cgs"] / gene_length) / ((genes[gene_number]["number_of_cs"] / gene_length) * (genes[gene_number]["number_of_gs"] / gene_length))
                else:
                    gene_cg_frequency = genes[gene_number]["cgs"] / gene_length
                    gene_c_frequency = genes[gene_number]["number_of_cs"] / gene_length
                    gene_g_frequency = genes[gene_number]["number_of_gs"] / gene_length
                    if not (genes[gene_number]["number_of_cs"] + genes[gene_number]["number_of_gs"]) == 0:
                        gene_cg_odds_ratio = (2 * (gene_cg_frequency + gene_cg_frequency)) / (
                            (gene_c_frequency + gene_g_frequency) * (gene_c_frequency + gene_g_frequency))
                    else:
                        cg_odds_ratio = 0
                if cg_odds_ratio == 0:
                    gene_odds_ratio_ratio = 0
                else:
                    gene_odds_ratio_ratio = gene_cg_odds_ratio / cg_odds_ratio
                gene_annotation = genes [gene_number]["annotation"]

                genes[gene_number]["cg_frequency"] = gene_cg_freq
                genes[gene_number]["cg_ratio"] = gene_cg_ratio
                genes[gene_number]["stim_cgs_frequency"] = gene_stim_cg_freq
                genes[gene_number]["stim_cgs_ratio"] = gene_stim_cg_ratio
                genes[gene_number]["supp_cgs_frequency"] = gene_supp_cg_freq
                genes[gene_number]["supp_cgs_ratio"] = gene_supp_cg_ratio
                genes[gene_number]["cg_percent_stim"] = gene_percent_stim
                genes[gene_number]["cg_percent_stim_ratio"] = gene_percent_stim_ratio
                genes[gene_number]["cg_odds_ratio"] = gene_cg_odds_ratio
                genes[gene_number]["cg_odds_ratio_ratio"] = gene_odds_ratio_ratio


                all_genes[gene_annotation].append(genes[gene_number])
                tsv_writer.writerow(
                    [gene_number, genes[gene_number]["annotation"], genes[gene_number]["cgs"], gene_cg_freq,
                     gene_cg_ratio, genes[gene_number]["stimulating_cgs"], gene_stim_cg_freq,
                     gene_stim_cg_ratio, genes[gene_number]["suppressing_cgs"], gene_supp_cg_freq,
                     gene_supp_cg_ratio, gene_percent_stim, gene_percent_stim_ratio, gene_cg_odds_ratio,
                     gene_odds_ratio_ratio])

    shutil.rmtree(genome_name)
# Produce tsv summarising results for each gene type
with open(f'{args.output}', 'a') as out_file:
    tsv_writer = csv.writer(out_file, delimiter='\t')

    for gene_type, gene_list in all_genes.items():
        count = len(gene_list)
        if count == 0:
            continue

        cg_freqs = [g["cg_frequency"] for g in gene_list]
        cg_ratios = [g["cg_ratio"] for g in gene_list]

        stim_freqs = [g["stim_cgs_frequency"] for g in gene_list]
        stim_ratios = [g["stim_cgs_ratio"] for g in gene_list]

        supp_freqs = [g["supp_cgs_frequency"] for g in gene_list]
        supp_ratios = [g["supp_cgs_ratio"] for g in gene_list]

        percent_stim = [g["cg_percent_stim"] for g in gene_list]
        percent_stim_ratios = [g["cg_percent_stim_ratio"] for g in gene_list]

        odds_ratios = [g["cg_odds_ratio"] for g in gene_list]
        odds_ratio_ratios = [g["cg_odds_ratio_ratio"] for g in gene_list]

        tsv_writer.writerow([
            gene_type,
            count,

            average(cg_freqs), min(cg_freqs), max(cg_freqs),
            average(cg_ratios), min(cg_ratios), max(cg_ratios),

            average(stim_freqs), min(stim_freqs), max(stim_freqs),
            average(stim_ratios), min(stim_ratios), max(stim_ratios),

            average(supp_freqs), min(supp_freqs), max(supp_freqs),
            average(supp_ratios), min(supp_ratios), max(supp_ratios),

            average(percent_stim), min(percent_stim), max(percent_stim),
            average(percent_stim_ratios), min(percent_stim_ratios), max(percent_stim_ratios),

            average(odds_ratios), min(odds_ratios), max(odds_ratios),
            average(odds_ratio_ratios), min(odds_ratio_ratios), max(odds_ratio_ratios)
        ])


