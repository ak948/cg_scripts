import csv
import os
from Bio import SeqIO
import pandas as pd

with open(f'overall_ssdna_phage_rep_cgs.tsv', 'wt') as out_file:
    tsv_writer = csv.writer(out_file, delimiter='\t')
    tsv_writer.writerow(['Genome', 'Genome Length', 'Odds Ratio', 'Number of As', 'Number of Ts', 'Number of Gs',
                         'Number of Cs', 'Number of ATs', 'AT %', 'Number of TAs', 'TA %',
                         'Number of GCs', 'GC %', 'Number of CGs', 'CG %', 'Number of Immune Stimulating CGs',
                         'Immune Stimulating CG %',
                         'Number of Immune Suppressing CGs', 'Immune Suppressing CG %',
                         'Stimulating CpG:Suppressing Cpg', '% of CpGs that are Stimulating'])

with open(f'overall_dsdna_phage_rep_cgs.tsv', 'wt') as out_file:
    tsv_writer = csv.writer(out_file, delimiter='\t')
    tsv_writer.writerow(['Genome', 'Genome Length', 'Odds Ratio', 'Number of As', 'Number of Ts', 'Number of Gs',
                         'Number of Cs', 'Number of ATs', 'AT %', 'Number of TAs', 'TA %',
                         'Number of GCs', 'GC %', 'Number of CGs', 'CG %', 'Number of Immune Stimulating CGs',
                         'Immune Stimulating CG %',
                         'Number of Immune Suppressing CGs', 'Immune Suppressing CG %',
                         'Stimulating CpG:Suppressing Cpg', '% of CpGs that are Stimulating'])

with open(f'overall_ssrna_phage_rep_cgs.tsv', 'wt') as out_file:
    tsv_writer = csv.writer(out_file, delimiter='\t')
    tsv_writer.writerow(['Genome', 'Genome Length', 'Odds Ratio', 'Number of As', 'Number of Ts', 'Number of Gs',
                         'Number of Cs', 'Number of ATs', 'AT %', 'Number of TAs', 'TA %',
                         'Number of GCs', 'GC %', 'Number of CGs', 'CG %', 'Number of Immune Stimulating CGs',
                         'Immune Stimulating CG %',
                         'Number of Immune Suppressing CGs', 'Immune Suppressing CG %',
                         'Stimulating CpG:Suppressing Cpg', '% of CpGs that are Stimulating'])

with open(f'overall_dsrna_phage_rep_cgs.tsv', 'wt') as out_file:
    tsv_writer = csv.writer(out_file, delimiter='\t')
    tsv_writer.writerow(['Genome', 'Genome Length', 'Odds Ratio', 'Number of As', 'Number of Ts', 'Number of Gs',
                         'Number of Cs', 'Number of ATs', 'AT %', 'Number of TAs', 'TA %',
                         'Number of GCs', 'GC %', 'Number of CGs', 'CG %', 'Number of Immune Stimulating CGs',
                         'Immune Stimulating CG %',
                         'Number of Immune Suppressing CGs', 'Immune Suppressing CG %',
                         'Stimulating CpG:Suppressing Cpg', '% of CpGs that are Stimulating'])

row_num = 0
dsdna_row_num = 0
ssdna_row_num = 0
dsrna_row_num = 0
ssrna_row_num = 0
with open('overall_phage_rep_cgs.tsv', 'r') as file:
    reader = csv.DictReader(file, delimiter='\t')
    for row in reader:
        id = row['Genome']
        with open('cluster_reps.tsv', 'r') as second_file:
            second_reader = csv.DictReader(second_file, delimiter='\t')
            for second_row in second_reader:
                if id == second_row['Accession']:
                    if second_row['Genome composition'] == 'dsDNA':
                        dg = pd.read_csv('overall_phage_rep_cgs.tsv', sep='\t')
                        dt = pd.read_csv('overall_dsdna_phage_rep_cgs.tsv', sep='\t')
                        dt.loc[dsdna_row_num] = dg.loc[row_num]
                        dt.to_csv('overall_dsdna_phage_rep_cgs.tsv', sep='\t', index=False)
                        dsdna_row_num += 1
                    elif second_row['Genome composition'] == 'dsRNA':
                        dg = pd.read_csv('overall_phage_rep_cgs.tsv', sep='\t')
                        dt = pd.read_csv('overall_dsrna_phage_rep_cgs.tsv', sep='\t')
                        dt.loc[dsrna_row_num] = dg.loc[row_num]
                        dt.to_csv('overall_dsrna_phage_rep_cgs.tsv', sep='\t', index=False)
                        dsrna_row_num += 1
                    elif second_row['Genome composition'] == 'ssRNA':
                        dg = pd.read_csv('overall_phage_rep_cgs.tsv', sep='\t')
                        dt = pd.read_csv('overall_ssrna_phage_rep_cgs.tsv', sep='\t')
                        dt.loc[ssrna_row_num] = dg.loc[row_num]
                        dt.to_csv('overall_ssrna_phage_rep_cgs.tsv', sep='\t', index=False)
                        ssrna_row_num += 1
                    elif second_row['Genome composition'] == 'ssDNA':
                        dg = pd.read_csv('overall_phage_rep_cgs.tsv', sep='\t')
                        dt = pd.read_csv('overall_ssdna_phage_rep_cgs.tsv', sep='\t')
                        dt.loc[ssdna_row_num] = dg.loc[row_num]
                        dt.to_csv('overall_ssdna_phage_rep_cgs.tsv', sep='\t', index=False)
                        ssdna_row_num += 1
        row_num += 1

