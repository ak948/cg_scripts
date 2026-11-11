import csv
import pandas as pd
from Bio.Seq import Seq
from Bio import SeqIO
from Bio.Seq import MutableSeq
import argparse
from argparse import ArgumentParser
import os
import glob

parser = argparse.ArgumentParser()

parser.add_argument("file", help="Input file(s)", nargs='+')
parser.add_argument("--output", help="Name of Output File (Required)", required=True)
parser.add_argument("--skip_individual_tables",
                    help="Should tables containing breakdowns of CpGs across the genome be made for each individual genome",
                    action="store_true")
args = parser.parse_args()

# Make all 3 bases and locations empty, fill in one at a time, once all filled, record 3 bases and final location (Use dict to add to count for specific codon), clear all 3 again

codon_list = pd.read_csv('codon_list.tsv', sep='\t')
from collections import defaultdict
aa_to_codons = defaultdict(list)
for _, row in codon_list.iterrows():
    aa_to_codons[row['Amino Acid']].append(row['Codon'])


for file in args.file:
    # prefix = file.split('.')[0]

    if not os.path.isfile(f'{args.output}'):
        with open(f'{args.output}', 'wt') as out_file:
            tsv_writer = csv.writer(out_file, delimiter='\t')
            header = (['Genome', 'Genome Length', 'Codon Counts', 'A Count', 'C Count', 'G Count', 'T Count'])
            header.extend([f"Codon {codon}" for codon in codon_list['Codon']])
            header.extend([f"Codon {codon} RSCU" for codon in codon_list['Codon']])
            tsv_writer.writerow(header)

    for seq_record in SeqIO.parse(f'{file}', 'fasta'):
        base_1 = ''
        base_2 = ''
        base_3 = ''
        codon_start = []
        codon_number = 0
        codon_counts = {}
        for codon in codon_list['Codon']:
            codon_counts[codon] = 0
        a_number = 0
        c_number = 0
        g_number = 0
        t_number = 0

        prefix = seq_record.id
        if args.skip_individual_tables is False:
            with open(f'{prefix}_rscu.tsv', 'wt') as out_file:
                tsv_writer = csv.writer(out_file, delimiter='\t')
                tsv_writer.writerow(
                    ['Codon Number', 'Codon', 'Codon Count', 'Codon Start', 'Genome', 'A Count', 'C Count', 'G Count', 'T Count'])

        genome_length = len(seq_record.seq)
        for index, letter in enumerate(seq_record.seq):
            if base_1 == '':
                base_1 = letter
                codon_start = index
                if base_1 == 'A' or base_1 == 'a':
                    a_number += 1
                elif base_1 == 'C' or base_1 == 'c':
                    c_number += 1
                elif base_1 == 'G' or base_1 == 'g':
                    g_number += 1
                elif base_1 == 'T' or base_1 == 't':
                    t_number += 1

            elif base_2 == '':
                base_2 = letter
                if base_2 == 'A' or base_2 == 'a':
                    a_number += 1
                elif base_2 == 'C' or base_2 == 'c':
                    c_number += 1
                elif base_2 == 'G' or base_2 == 'g':
                    g_number += 1
                elif base_2 == 'T' or base_2 == 't':
                    t_number += 1
            elif base_3 == '':
                base_3 = letter
                codon = base_1 + base_2 + base_3
                codon_number += 1
                if base_1.upper() == 'A' or base_1.upper() == 'C' or base_1.upper() == 'G' or base_1.upper() == 'T':
                    if base_2.upper() == 'A' or base_2.upper() == 'C' or base_2.upper() == 'G' or base_2.upper() == 'T':
                        if base_3.upper() == 'A' or base_3.upper() == 'C' or base_3.upper() == 'G' or base_3.upper() == 'T':
                            codon_counts[codon] += 1
                if base_3 == 'A' or base_3 == 'a':
                    a_number += 1
                elif base_3 == 'C' or base_3 == 'c':
                    c_number += 1
                elif base_3 == 'G' or base_3 == 'g':
                    g_number += 1
                elif base_3 == 'T' or base_3 == 't':
                    t_number += 1

                if base_1.upper() == 'A' or base_1.upper() == 'C' or base_1.upper() == 'G' or base_1.upper() == 'T':
                    if base_2.upper() == 'A' or base_2.upper() == 'C' or base_2.upper() == 'G' or base_2.upper() == 'T':
                        if base_3.upper() == 'A' or base_3.upper() == 'C' or base_3.upper() == 'G' or base_3.upper() == 'T':
                            if args.skip_individual_tables is False:
                                with open(f'{prefix}_rscu.tsv', 'a') as out_file:
                                    tsv_writer = csv.writer(out_file, delimiter='\t')
                                    tsv_writer.writerow([f'{codon_number}', f'{codon}', codon_counts[codon] , f'{codon_start}', f'{prefix}', f'{a_number}', f'{c_number}', f'{g_number}', f'{t_number}'])

                base_1 = ''
                base_2 = ''
                base_3 = ''
                codon_start = []

        codon_rscu = {}
        for aa, codons in aa_to_codons.items():
            total = sum([codon_counts.get(codon, 0) for codon in codons])
            n = len(codons)
            for codon in codons:
                observed = codon_counts.get(codon, 0)
                expected = total / n if n > 0 else 1  # avoid divide by zero
                codon_rscu[codon] = round(observed / expected, 3) if expected != 0 else 0.0

        with open(f'{args.output}', 'a') as out_file:
            tsv_writer = csv.writer(out_file, delimiter='\t')
            output_row = ([f'{prefix}', f'{genome_length}', f'{codon_number}', f'{a_number}', f'{c_number}', f'{g_number}', f'{t_number}'])
            output_row.extend([f'{codon_counts[codon_name]}' for codon_name in codon_list['Codon']])
            output_row.extend([f'{codon_rscu[codon_name]}' for codon_name in codon_list['Codon']])
            tsv_writer.writerow(output_row)
