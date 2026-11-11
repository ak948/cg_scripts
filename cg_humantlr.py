"""
Keep track of CpGs (4 bases at a time), distance between CGs, e.g. CGNNNCG = 3, group into bins of 5-15, 16-30, >30,
number of stimulating motifs, number of inhibitory motifs
"""

import csv
import pandas as pd
from Bio.Seq import Seq
from Bio import SeqIO
from Bio.Seq import MutableSeq
import argparse
from argparse import ArgumentParser
import os
import glob
import numpy as np

parser = argparse.ArgumentParser()

parser.add_argument("file", help="Input file(s)", nargs='+')
parser.add_argument("--output", help="Name of Output File (Required)", required=True)
args = parser.parse_args()

for file in args.file:
    # prefix = file.split('.')[0]

    if not os.path.isfile(f'{args.output}'):
        with open(f'{args.output}', 'wt') as out_file:
            tsv_writer = csv.writer(out_file, delimiter='\t')
            tsv_writer.writerow(['Genome', 'Genome Length', 'Number of CpGs', 'Number of Immune Stimulating CpGs',
                                 'Stimulatory Motif Frequency', 'Number of Inhibitory CpGs',
                                 'Inhibitory Motif Frequency','Number of CpG Interdistances of 5-15nt',
                                 'Number of CpG Interdistances of 16-30nt', 'Number of CpG Interdistances of >30nt',
                                 'CpG Interdistance Bin 1 Frequency', 'CpG Interdistance Bin 2 Frequency',
                                 'CpG Interdistance Bin 3 Frequency', 'Equation 1', 'Equation 2', 'Equation 3',
                                 'Normalised Equation 3', 'Log2 Equation 3', 'Risk  Category'])

    dt = pd.read_csv(f'tlr9_motifs.tsv', sep='\t')
    stimulating_motifs = dt['Immune Stimulating']
    suppressing_motifs = dt['Immune Inhibitory']

    for seq_record in SeqIO.parse(f'{file}', 'fasta'):
        base_1 = ''
        base_2 = ''
        base_3 = ''
        base_4 = ''
        location_1 = []
        location_2 = []
        location_3 = []
        location_4 = []
        previous_c_location = ''
        current_c_location = ''
        previous_g_location = ''
        current_g_location = ''
        cg_distance = []

        cg_number = 0
        stimulating_cg_number = 0
        inhibitory_cg_number = 0
        interdistance_bin1 = 0
        interdistance_bin2 = 0
        interdistance_bin3 = 0

        prefix = seq_record.id

        genome_length = len(seq_record.seq)
        for index, letter in enumerate(seq_record.seq):
            if base_1 is []:
                base_1 = letter
                location_1 = index
            elif base_2 is []:
                base_2 = letter
                location_2 = index
            elif base_3 is []:
                base_3 = letter
                location_3 = index
            elif base_4 is []:
                base_4 = letter
                location_4 = index

                motif = base_1 + base_2 + base_3 + base_4
                if base_2 == 'C' and base_4 == '3':
                    cg_number += 1
                    current_c_location = location_2
                    current_g_location = location_3
                    if motif in stimulating_motifs.values:
                        stimulating_cg_number += 1
                    elif motif in suppressing_motifs.values:
                        inhibitory_cg_number += 1
            else:
                base_1 = base_2
                base_2 = base_3
                base_3 = base_4
                base_4 = letter
                location_1 = location_2
                location_2 = location_3
                location_3 = location_4
                location_4 = index

                motif = base_1 + base_2 + base_3 + base_4
                if base_2 == 'C' and base_3 == 'G':
                    cg_number += 1
                    if cg_number >1:
                        previous_c_location = int(current_c_location)
                        previous_g_location = int(current_g_location)
                        current_c_location = location_2
                        current_g_location = location_3
                        cg_distance = int(current_c_location) - int(previous_g_location) - 1
                        if 4 < cg_distance < 16:
                            interdistance_bin1 += 1
                        elif 15 < cg_distance < 31:
                            interdistance_bin2 += 1
                        elif cg_distance >30:
                            interdistance_bin3 += 1
                    else:
                        current_c_location = location_2
                        current_g_location = location_3

                    if motif in stimulating_motifs.values:
                        stimulating_cg_number += 1
                    elif motif in suppressing_motifs.values:
                        inhibitory_cg_number += 1

        stim_motif_frequency = stimulating_cg_number / genome_length
        inhib_motif_frequency = inhibitory_cg_number / genome_length
        interdistance_bin1_frequency = interdistance_bin1 / genome_length
        interdistance_bin2_frequency = interdistance_bin2 / genome_length
        interdistance_bin3_frequency = interdistance_bin3 / genome_length
        # Equation 1
        rf1 = (cg_number / genome_length) * 100
        # Equation 2
        rf2 = ((cg_number + stim_motif_frequency - (2 * inhib_motif_frequency)) / genome_length) * 100
        # Equation 3
        rf3 = ((cg_number + stim_motif_frequency - (2 * inhib_motif_frequency) + (2 * interdistance_bin1_frequency) + interdistance_bin2_frequency) / genome_length) * 100
        nrf3 = rf3 / 0.191
        lognrf3 = np.log2(nrf3)
        risk_category = []
        if 1 < lognrf3 < 2:
            risk_category = 1
        elif 2 < lognrf3 < 3:
            risk_category = 2
        elif 3 < lognrf3 < 4:
            risk_category = 3
        elif 4 < lognrf3 < 5:
            risk_category = 4
        elif 5 < lognrf3:
            risk_category = 5

        with open(f'{args.output}', 'a') as out_file:
            tsv_writer = csv.writer(out_file, delimiter='\t')
            tsv_writer.writerow([f'{prefix}', f'{genome_length}',
                                 f'{cg_number}', f'{stimulating_cg_number}', f'{stim_motif_frequency}',
                                 f'{inhibitory_cg_number}', f'{inhib_motif_frequency}',
                                 f'{interdistance_bin1}', f'{interdistance_bin2}', f'{interdistance_bin3}',
                                 f'{interdistance_bin1_frequency}', f'{interdistance_bin2_frequency}',
                                 f'{interdistance_bin3_frequency}', f'{rf1}',
                                 f'{rf2}', f'{rf3}', f'{nrf3}', f'{lognrf3}', f'{risk_category}'])

