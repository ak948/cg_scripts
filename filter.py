import csv
import os
from Bio import SeqIO
import pandas as pd

df = pd.read_csv('ssrna_euk_sequences.tsv', sep='\t')
accession_ids = df["Accession"]

genome_number = 0
with open("ssrna_euk_sequences.fasta", "w") as out_handle:
    for seq_record in SeqIO.parse('ssrna_euk_viral_sequences.fasta', 'fasta'):
        genome = seq_record.id.split('.')[0]
        if genome in accession_ids.values:
            out_handle.write(seq_record.format("fasta"))
            #SeqIO.write(seq_record, "rep_euk_sequences.fasta", "fasta")


