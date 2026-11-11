import subprocess
import csv
import os
import argparse
import pandas as pd
import re

output_file = "genome_snp_results.tsv"
if not os.path.isfile(output_file):
    with open(output_file, "w") as out:
        out.write(
            "Genome Name\tSpecies Rep\tANI to Species Rep\tAlignedBases_percent\tBreakpoints\tRelocations\tTranslocations\tInversions\tInsertions\tTandemIns\tTotalSNPs\tTotalIndels\n")

with open('genome_list.tsv', 'r') as file:
    reader = csv.DictReader(file, delimiter='\t')
    for row in reader:
        phage_name = row['Phage Name']
        species_rep = row['Species Rep']
        with open('similarities.tsv') as sim_file:
            simreader = csv.DictReader(sim_file, delimiter='\t')
            for simrow in simreader:
                if phage_name == simrow['A'] or phage_name == simrow['B']:
                    if species_rep == simrow['A'] or species_rep == simrow['B']:
                        ani_sim = simrow['sim']

        subprocess.run(f'dnadiff {species_rep}.fna {phage_name}.fna', shell=True)
        report_file = "out.report"

        # Initialize variables
        AlignedBases_percent = None
        Breakpoints = Relocations = Translocations = Inversions = None
        Insertions = TandemIns = TotalSNPs = TotalIndels = None

        # Patterns for each item
        patterns = {
            "AlignedBases_percent": r"AlignedBases\s+[\d\(\)\.\%]+\s+[\d]+\(([\d\.]+)%\)",
            "Breakpoints": r"Breakpoints\s+\d+\s+(\d+)",
            "Relocations": r"Relocations\s+\d+\s+(\d+)",
            "Translocations": r"Translocations\s+\d+\s+(\d+)",
            "Inversions": r"Inversions\s+\d+\s+(\d+)",
            "Insertions": r"Insertions\s+\d+\s+(\d+)",
            "TandemIns": r"TandemIns\s+\d+\s+(\d+)",
            "TotalSNPs": r"TotalSNPs\s+\d+\s+(\d+)",
            "TotalIndels": r"TotalIndels\s+\d+\s+(\d+)"
        }

        # Read the report file
        with open(report_file) as f:
            text = f.read()

        # Extract values
        for var, pattern in patterns.items():
            match = re.search(pattern, text)
            if match:
                value = match.group(1)
                if var == "AlignedBases_percent":
                    AlignedBases_percent = float(value)
                else:
                    globals()[var] = int(value)

        subprocess.run('rm out.*', shell=True)
        with open(output_file, "a") as out:
            out.write(
                f"{phage_name}\t{species_rep}\t{ani_sim}\t{AlignedBases_percent}\t{Breakpoints}\t{Relocations}\t{Translocations}\t{Inversions}\t{Insertions}\t{TandemIns}\t{TotalSNPs}\t{TotalIndels}\n")
