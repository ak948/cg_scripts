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
parser.add_argument("strands", help="Single-stranded or double-stranded virus, single or double", choices=('single', 'double'))
parser.add_argument("--output", help="Name of Output File (Required)", required=True)
parser.add_argument("--skip_individual_tables", help="Should tables containing breakdowns of CpGs across the genome be made for each individual genome", action="store_true")
args = parser.parse_args()

for file in args.file:
    # prefix = file.split('.')[0]


    if not os.path.isfile(f'{args.output}'):
        with open(f'{args.output}', 'wt') as out_file:
            tsv_writer = csv.writer(out_file, delimiter='\t')
            tsv_writer.writerow(['Genome', 'Genome Length', 'Number of CpGs', 'CpG %', 'CpG Odds Ratio',
                                 'Number of Immune Stimulating CpGs', 'Immune Stimulating CpG %',
                                 'Number of Suppressing CpGs', 'Suppressing CpG %', '% of CpGs that are Stimulating',
                                 'Number of As', 'A %','Number of Ts', 'T %', 'Number of Gs', 'G %','Number of Cs',
                                 'C %', 'Number of ApTs', 'ApT %', 'ApT Odds Ratio', 'Number of TpAs', 'TpA %',
                                 'TpA Odds Ratio','Number of GpCs', 'GpC %', 'GpC Odds Ratio', 'Number of ApAs',
                                 'ApA %', 'ApA Odds Ratio', 'Number of TpTs', 'TpT %', 'TpT Odds Ratio',
                                 'Number of ApCs', 'ApC %', 'ApC Odds Ratio', 'Number of GpTs', 'GpT %',
                                 'GpT Odds Ratio', 'Number of ApGs', 'ApG %', 'ApG Odds Ratio', 'Number of CpTs',
                                 'CpT %', 'CpT Odds Ratio', 'Number of CpAs', 'CpA %', 'CpA Odds Ratio',
                                 'Number of TpGs', 'TpG %', 'TpG Odds Ratio', 'Number of CpCs', 'CpC %',
                                 'CpC Odds Ratio', 'Number of GpGs', 'GpG %', 'GpG Odds Ratio', 'Number of GpAs',
                                 'GpA %', 'GpA Odds Ratio', 'Number of TpCs', 'TpC %', 'TpC Odds Ratio'])

    dt = pd.read_csv(f'motifs.tsv', sep='\t')
    stimulating_motifs = dt['Immune Stimulating']
    suppressing_motifs = dt['Immune Suppressing']

    for seq_record in SeqIO.parse(f'{file}', 'fasta'):
        base_1 = ''
        base_2 = ''
        base_3 = ''
        base_4 = ''
        base_5 = ''
        base_6 = ''
        location_1 = []
        location_2 = []
        location_3 = []
        location_4 = []
        location_5 = []
        location_6 = []

        cg_number = 0
        stimulating_cg_number = 0
        suppressing_cg_number = 0
        gc_number = 0
        at_number = 0
        ta_number = 0
        aa_number = 0
        tt_number = 0
        ac_number = 0
        gt_number = 0
        ag_number = 0
        ct_number = 0
        ca_number = 0
        tg_number = 0
        cc_number = 0
        gg_number = 0
        ga_number = 0
        tc_number = 0
        g_number = 0
        c_number = 0
        t_number = 0
        a_number = 0
        prefix = seq_record.id
        if args.skip_individual_tables is False:
            with open(f'{prefix}_cg.tsv', 'wt') as out_file:
                tsv_writer = csv.writer(out_file, delimiter='\t')
                tsv_writer.writerow(
                    ['CG Number', 'Genome', 'Motif', 'Genome Location', 'Number of CpGs', 'CpG %', 'CpG Odds Ratio',
                     'Number of Immune Stimulating CpGs', 'Immune Stimulating CpG %', 'Number of Suppressing CpGs',
                     'Suppressing CpG %', '% of CpGs that are Stimulating', 'Number of As', 'A %','Number of Ts', 'T %',
                     'Number of Gs', 'G %','Number of Cs', 'C %', 'Number of ApTs', 'ApT %', 'ApT Odds Ratio',
                     'Number of TpAs', 'TpA %', 'TpA Odds Ratio','Number of GpCs', 'GpC %', 'GpC Odds Ratio',
                     'Number of ApAs', 'ApA %', 'ApA Odds Ratio', 'Number of TpTs', 'TpT %', 'TpT Odds Ratio',
                     'Number of ApCs', 'ApC %', 'ApC Odds Ratio', 'Number of GpTs', 'GpT %', 'GpT Odds Ratio',
                     'Number of ApGs', 'ApG %', 'ApG Odds Ratio', 'Number of CpTs', 'CpT %', 'CpT Odds Ratio',
                     'Number of CpAs', 'CpA %', 'CpA Odds Ratio', 'Number of TpGs', 'TpG %', 'TpG Odds Ratio',
                     'Number of CpCs', 'CpC %', 'CpC Odds Ratio', 'Number of GpGs', 'GpG %', 'GpG Odds Ratio',
                     'Number of GpAs', 'GpA %', 'GpA Odds Ratio', 'Number of TpCs', 'TpC %', 'TpC Odds Ratio'])


        genome_length = len(seq_record.seq)
        for index, letter in enumerate(seq_record.seq):
            if base_1 is []:
                base_1 = letter
                location_1 = index
                if base_1 == 'A':
                    a_number +=1
                elif base_1 == 'C':
                    c_number +=1
                elif base_1 == 'G':
                    g_number +=1
                elif base_1 == 'T':
                    t_number +=1
            elif base_2 is []:
                base_2 = letter
                location_2 = index
                if base_2 == 'A':
                    a_number +=1
                elif base_2 == 'C':
                    c_number +=1
                elif base_2 == 'G':
                    g_number +=1
                elif base_2 == 'T':
                    t_number +=1
            elif base_3 is []:
                base_3 = letter
                location_3 = index
            elif base_4 is []:
                base_4 = letter
                location_4 = index
            elif base_5 is []:
                base_5 = letter
                location_5 = index
            elif base_6 is []:
                base_6 = letter
                location_6 = index
                if base_3 == 'A':
                    a_number += 1
                elif base_3 == 'C':
                    c_number += 1
                elif base_3 == 'G':
                    g_number += 1
                elif base_3 == 'T':
                    t_number += 1

                motif = base_1 + base_2 + base_3 + base_4 + base_5 + base_6
                if base_3 == 'G' and base_4 == 'C':
                    gc_number += 1
                elif base_3 == 'A' and base_4 == 'T':
                    at_number += 1
                elif base_3 == 'T' and base_4 == 'A':
                    ta_number += 1
                elif base_3 == 'A' and base_4 == 'A':
                    aa_number += 1
                elif base_3 == 'T' and base_4 == 'T':
                    tt_number += 1
                elif base_3 == 'A' and base_4 == 'C':
                    ac_number += 1
                elif base_3 == 'G' and base_4 == 'T':
                    gt_number += 1
                elif base_3 == 'A' and base_4 == 'G':
                    ag_number += 1
                elif base_3 == 'C' and base_4 == 'T':
                    ct_number += 1
                elif base_3 == 'C' and base_4 == 'A':
                    ca_number += 1
                elif base_3 == 'T' and base_4 == 'G':
                    tg_number += 1
                elif base_3 == 'C' and base_4 == 'C':
                    cc_number += 1
                elif base_3 == 'G' and base_4 == 'G':
                    gg_number += 1
                elif base_3 == 'G' and base_4 == 'A':
                    ga_number += 1
                elif base_3 == 'T' and base_4 == 'C':
                    tc_number += 1
                elif base_3 == 'C' and base_4 == 'G':
                    cg_number += 1
                    if motif in stimulating_motifs.values:
                        stimulating_cg_number += 1
                        length = location_3
                        stimulating_cg_percent = 100 * (stimulating_cg_number / location_3)
                        suppressing_cg_percent = 100 * (suppressing_cg_number / location_3)
                        overall_cg_percent = 100 * (cg_number / location_3)
                        stim_percent = (stimulating_cg_number / cg_number) * 100
                        if args.strands == 'single':
                            at_percent = (at_number / length) * 100
                            ta_percent = (ta_number / length) * 100
                            gc_percent = (gc_number / length) * 100
                            cg_percent = (cg_number / length) * 100
                            aa_percent = (aa_number / length) * 100
                            ac_percent = (ac_number / length) * 100
                            ag_percent = (ag_number / length) * 100
                            ca_percent = (ca_number / length) * 100
                            cc_percent = (cc_number / length) * 100
                            ga_percent = (ga_number / length) * 100
                            a_percent = (a_number / length) * 100
                            t_percent = (t_number / length) * 100
                            g_percent = (g_number / length) * 100
                            c_percent = (c_number / length) * 100
                            tt_percent = (tt_number / length) * 100
                            gt_percent = (gt_number / length) * 100
                            ct_percent = (ct_number / length) * 100
                            tg_percent = (tg_number / length) * 100
                            gg_percent = (gg_number / length) * 100
                            tc_percent = (tc_number / length) * 100
                            if not a_number ==0 and not t_number ==0:
                                at_odds_ratio = (at_number / length) / ((a_number / length) * (t_number / length))
                            else:
                                at_odds_ratio = 0
                            if not a_number == 0 and not t_number == 0:
                                ta_odds_ratio = (ta_number / length) / ((a_number / length) * (t_number / length))
                            else:
                                ta_odds_ratio = 0
                            if not g_number == 0 and not c_number == 0:
                                gc_odds_ratio = (gc_number / length) / ((g_number / length) * (c_number / length))
                                cg_odds_ratio = (cg_number / length) / ((c_number / length) * (g_number / length))
                            else:
                                cg_odds_ratio = 0
                                gc_odds_ratio = 0
                            if not a_number == 0:
                                aa_odds_ratio = (aa_number / length) / ((a_number / length) * (a_number / length))
                            else:
                                aa_odds_ratio = 0
                            if not a_number == 0 and not c_number == 0:
                                ac_odds_ratio = (ac_number / length) / ((a_number / length) * (c_number / length))
                                ca_odds_ratio = (ca_number / length) / ((c_number / length) * (a_number / length))
                            else:
                                ac_odds_ratio = 0
                                ca_odds_ratio = 0
                            if not a_number == 0 and not g_number == 0:
                                ag_odds_ratio = (ag_number / length) / ((a_number / length) * (g_number / length))
                                ga_odds_ratio = (ga_number / length) / ((g_number / length) * (a_number / length))
                            else:
                                ag_odds_ratio = 0
                                ga_odds_ratio = 0
                            if not c_number == 0:
                                cc_odds_ratio = (cc_number / length) / ((c_number / length) * (c_number / length))
                            else:
                                cc_odds_ratio = 0
                            if not t_number == 0:
                                tt_odds_ratio = (tt_number / length) / ((t_number / length) * (t_number / length))
                            else:
                                tt_odds_ratio = 0
                            if not g_number == 0 and not t_number == 0:
                                gt_odds_ratio = (gt_number / length) / ((g_number / length) * (t_number / length))
                                tg_odds_ratio = (tg_number / length) / ((t_number / length) * (g_number / length))
                            else:
                                tg_odds_ratio = 0
                                gt_odds_ratio = 0
                            if not c_number == 0 and not t_number == 0:
                                ct_odds_ratio = (ct_number / length) / ((c_number / length) * (t_number / length))
                                tc_odds_ratio = (tc_number / length) / ((t_number / length) * (c_number / length))
                            else:
                                ct_odds_ratio = 0
                                tc_odds_ratio = 0
                            if not g_number == 0:
                                gg_odds_ratio = (gg_number / length) / ((g_number / length) * (g_number / length))
                            else:
                                gg_odds_ratio = 0

                        else:
                            at_frequency = at_number / length
                            ta_frequency = ta_number / length
                            gc_frequency = gc_number / length
                            cg_frequency = cg_number / length
                            aa_frequency = aa_number / length
                            ac_frequency = ac_number / length
                            ag_frequency = ag_number / length
                            ca_frequency = ca_number / length
                            cc_frequency = cc_number / length
                            ga_frequency = ga_number / length
                            a_frequency = a_number / length
                            t_frequency = t_number / length
                            g_frequency = g_number / length
                            c_frequency = c_number / length
                            tt_frequency = tt_number / length
                            gt_frequency = gt_number / length
                            ct_frequency = ct_number / length
                            tg_frequency = tg_number / length
                            gg_frequency = gg_number / length
                            tc_frequency = tc_number / length
                            at_percent = at_frequency * 100
                            ta_percent = ta_frequency * 100
                            gc_percent = gc_frequency * 100
                            cg_percent = cg_frequency * 100
                            aa_percent = aa_frequency * 100
                            ac_percent = ac_frequency * 100
                            ag_percent = ag_frequency * 100
                            ca_percent = ca_frequency * 100
                            cc_percent = cc_frequency * 100
                            ga_percent = ga_frequency * 100
                            a_percent = a_frequency * 100
                            t_percent = t_frequency * 100
                            g_percent = g_frequency * 100
                            c_percent = c_frequency * 100
                            tt_percent = tt_frequency * 100
                            gt_percent = gt_frequency * 100
                            ct_percent = ct_frequency * 100
                            tg_percent = tg_frequency * 100
                            gg_percent = gg_frequency * 100
                            tc_percent = tc_frequency * 100
                            if not (a_frequency + t_frequency) == 0:
                                at_odds_ratio = (2 * (at_frequency + at_frequency)) / (
                                            (a_frequency + t_frequency) * (a_frequency + t_frequency))
                                ta_odds_ratio = (2 * (ta_frequency + ta_frequency)) / (
                                            (t_frequency + a_frequency) * (t_frequency + a_frequency))
                            else:
                                at_odds_ratio = 0
                                ta_odds_ratio = 0
                            if not (g_frequency + c_frequency) == 0:
                                gc_odds_ratio = (2 * (gc_frequency + gc_frequency)) / (
                                            (c_frequency + g_frequency) * (c_frequency + g_frequency))
                                cg_odds_ratio = (2 * (cg_frequency + cg_frequency)) / (
                                            (c_frequency + g_frequency) * (c_frequency + g_frequency))
                            else:
                                cg_odds_ratio = 0
                                gc_odds_ratio = 0
                            if not a_number == 0 and not t_number == 0:
                                aa_odds_ratio = (2 * (aa_frequency + tt_frequency)) / (
                                            (a_frequency + a_frequency) * (t_frequency + t_frequency))
                            else:
                                aa_odds_ratio = 0
                            if not (a_frequency + c_frequency) == 0 and not (g_frequency + t_frequency) == 0:
                                ac_odds_ratio = (2 * (ac_frequency + gt_frequency)) / (
                                            (a_frequency + c_frequency) * (t_frequency + g_frequency))
                                ca_odds_ratio = (2 * (ca_frequency + tg_frequency)) / (
                                        (c_frequency + a_frequency) * (t_frequency + g_frequency))
                            else:
                                ac_odds_ratio = 0
                                ca_odds_ratio = 0
                            if not (g_frequency + a_frequency) == 0 and not (t_frequency + c_frequency) == 0:
                                ag_odds_ratio = (2 * (ag_frequency + ct_frequency)) / (
                                            (a_frequency + g_frequency) * (c_frequency + t_frequency))
                                ga_odds_ratio = (2 * (ga_frequency + tc_frequency)) / (
                                        (g_frequency + a_frequency) * (c_frequency + t_frequency))
                            else:
                                ag_odds_ratio = 0
                                ga_odds_ratio = 0
                            if not c_number == 0 and not g_number == 0:
                                cc_odds_ratio = (2 * (cc_frequency + gg_frequency)) / (
                                            (c_frequency + c_frequency) * (g_frequency + g_frequency))
                            else:
                                cc_odds_ratio = 0
                            if not t_number == 0 and not a_number == 0:
                                tt_odds_ratio = (2 * (aa_frequency + tt_frequency)) / (
                                            (a_frequency + a_frequency) * (t_frequency + t_frequency))
                            else:
                                tt_odds_ratio = 0
                            if not (a_frequency + c_frequency) == 0 and not (g_frequency + t_frequency) == 0:
                                gt_odds_ratio = (2 * (ac_frequency + gt_frequency)) / (
                                            (a_frequency + c_frequency) * (t_frequency + g_frequency))
                                tg_odds_ratio = (2 * (ca_frequency + tg_frequency)) / (
                                        (c_frequency + a_frequency) * (t_frequency + g_frequency))
                            else:
                                gt_odds_ratio = 0
                                tg_odds_ratio = 0
                            if not (g_frequency + a_frequency) == 0 and not (t_frequency + c_frequency) == 0:
                                ct_odds_ratio = (2 * (ag_frequency + ct_frequency)) / (
                                            (a_frequency + g_frequency) * (c_frequency + t_frequency))
                                tc_odds_ratio = (2 * (ga_frequency + tc_frequency)) / (
                                        (g_frequency + a_frequency) * (c_frequency + t_frequency))
                            else:
                                ct_odds_ratio = 0
                                tc_odds_ratio = 0
                            if not g_number == 0 and not c_number == 0:
                                gg_odds_ratio = (2 * (cc_frequency + gg_frequency)) / (
                                            (c_frequency + c_frequency) * (g_frequency + g_frequency))
                            else:
                                gg_odds_ratio = 0


                        if args.skip_individual_tables is False:
                            with open(f'{prefix}_cg.tsv', 'a') as out_file:
                                tsv_writer = csv.writer(out_file, delimiter='\t')
                                tsv_writer.writerow([f'{cg_number}', f'{prefix}', f'{motif}', f'{location_3}',
                                                     f'{cg_number}', f'{cg_percent}', f'{cg_odds_ratio}',
                                                     f'{stimulating_cg_number}', f'{stimulating_cg_percent}',
                                                     f'{suppressing_cg_number}', f'{suppressing_cg_percent}',
                                                     f'{stim_percent}', f'{a_number}', f'{a_percent}', f'{t_number}',
                                                     f'{t_percent}', f'{g_number}', f'{g_percent}', f'{c_number}',
                                                     f'{c_percent}', f'{at_number}', f'{at_percent}',
                                                     f'{at_odds_ratio}', f'{ta_number}', f'{ta_percent}',
                                                     f'{ta_odds_ratio}', f'{gc_number}', f'{gc_percent}',
                                                     f'{gc_odds_ratio}', f'{aa_number}', f'{aa_percent}',
                                                     f'{aa_odds_ratio}', f'{tt_number}', f'{tt_percent}',
                                                     f'{tt_odds_ratio}', f'{ac_number}', f'{ac_percent}',
                                                     f'{ac_odds_ratio}', f'{gt_number}', f'{gt_percent}',
                                                     f'{gt_odds_ratio}', f'{ag_number}', f'{ag_percent}',
                                                     f'{ag_odds_ratio}', f'{ct_number}', f'{ct_percent}',
                                                     f'{ct_odds_ratio}', f'{ca_number}', f'{ca_percent}',
                                                     f'{ca_odds_ratio}', f'{tg_number}', f'{tg_percent}',
                                                     f'{tg_odds_ratio}', f'{cc_number}', f'{cc_percent}',
                                                     f'{cc_odds_ratio}', f'{gg_number}', f'{gg_percent}',
                                                     f'{gg_odds_ratio}', f'{ga_number}', f'{ga_percent}',
                                                     f'{ga_odds_ratio}', f'{tc_number}', f'{tc_percent}',
                                                     f'{tc_odds_ratio}'])


                    elif motif in suppressing_motifs.values:
                        suppressing_cg_number += 1
                        length = location_3
                        stimulating_cg_percent = 100 * (stimulating_cg_number / location_3)
                        suppressing_cg_percent = 100 * (suppressing_cg_number / location_3)
                        overall_cg_percent = 100 * (cg_number / location_3)
                        stim_percent = (stimulating_cg_number / cg_number) * 100
                        if args.strands == 'single':
                            at_percent = (at_number / length) * 100
                            ta_percent = (ta_number / length) * 100
                            gc_percent = (gc_number / length) * 100
                            cg_percent = (cg_number / length) * 100
                            aa_percent = (aa_number / length) * 100
                            ac_percent = (ac_number / length) * 100
                            ag_percent = (ag_number / length) * 100
                            ca_percent = (ca_number / length) * 100
                            cc_percent = (cc_number / length) * 100
                            ga_percent = (ga_number / length) * 100
                            a_percent = (a_number / length) * 100
                            t_percent = (t_number / length) * 100
                            g_percent = (g_number / length) * 100
                            c_percent = (c_number / length) * 100
                            tt_percent = (tt_number / length) * 100
                            gt_percent = (gt_number / length) * 100
                            ct_percent = (ct_number / length) * 100
                            tg_percent = (tg_number / length) * 100
                            gg_percent = (gg_number / length) * 100
                            tc_percent = (tc_number / length) * 100
                            if not a_number == 0 and not t_number == 0:
                                at_odds_ratio = (at_number / length) / ((a_number / length) * (t_number / length))
                            else:
                                at_odds_ratio = 0
                            if not a_number == 0 and not t_number == 0:
                                ta_odds_ratio = (ta_number / length) / ((a_number / length) * (t_number / length))
                            else:
                                ta_odds_ratio = 0
                            if not g_number == 0 and not c_number == 0:
                                gc_odds_ratio = (gc_number / length) / ((g_number / length) * (c_number / length))
                                cg_odds_ratio = (cg_number / length) / ((c_number / length) * (g_number / length))
                            else:
                                cg_odds_ratio = 0
                                gc_odds_ratio = 0
                            if not a_number == 0:
                                aa_odds_ratio = (aa_number / length) / ((a_number / length) * (a_number / length))
                            else:
                                aa_odds_ratio = 0
                            if not a_number == 0 and not c_number == 0:
                                ac_odds_ratio = (ac_number / length) / ((a_number / length) * (c_number / length))
                                ca_odds_ratio = (ca_number / length) / ((c_number / length) * (a_number / length))
                            else:
                                ac_odds_ratio = 0
                                ca_odds_ratio = 0
                            if not a_number == 0 and not g_number == 0:
                                ag_odds_ratio = (ag_number / length) / ((a_number / length) * (g_number / length))
                                ga_odds_ratio = (ga_number / length) / ((g_number / length) * (a_number / length))
                            else:
                                ag_odds_ratio = 0
                                ga_odds_ratio = 0
                            if not c_number == 0:
                                cc_odds_ratio = (cc_number / length) / ((c_number / length) * (c_number / length))
                            else:
                                cc_odds_ratio = 0
                            if not t_number == 0:
                                tt_odds_ratio = (tt_number / length) / ((t_number / length) * (t_number / length))
                            else:
                                tt_odds_ratio = 0
                            if not g_number == 0 and not t_number == 0:
                                gt_odds_ratio = (gt_number / length) / ((g_number / length) * (t_number / length))
                                tg_odds_ratio = (tg_number / length) / ((t_number / length) * (g_number / length))
                            else:
                                tg_odds_ratio = 0
                                gt_odds_ratio = 0
                            if not c_number == 0 and not t_number == 0:
                                ct_odds_ratio = (ct_number / length) / ((c_number / length) * (t_number / length))
                                tc_odds_ratio = (tc_number / length) / ((t_number / length) * (c_number / length))
                            else:
                                ct_odds_ratio = 0
                                tc_odds_ratio = 0
                            if not g_number == 0:
                                gg_odds_ratio = (gg_number / length) / ((g_number / length) * (g_number / length))
                            else:
                                gg_odds_ratio = 0
                        else:
                            at_frequency = at_number / length
                            ta_frequency = ta_number / length
                            gc_frequency = gc_number / length
                            cg_frequency = cg_number / length
                            aa_frequency = aa_number / length
                            ac_frequency = ac_number / length
                            ag_frequency = ag_number / length
                            ca_frequency = ca_number / length
                            cc_frequency = cc_number / length
                            ga_frequency = ga_number / length
                            a_frequency = a_number / length
                            t_frequency = t_number / length
                            g_frequency = g_number / length
                            c_frequency = c_number / length
                            tt_frequency = tt_number / length
                            gt_frequency = gt_number / length
                            ct_frequency = ct_number / length
                            tg_frequency = tg_number / length
                            gg_frequency = gg_number / length
                            tc_frequency = tc_number / length
                            at_percent = at_frequency * 100
                            ta_percent = ta_frequency * 100
                            gc_percent = gc_frequency * 100
                            cg_percent = cg_frequency * 100
                            aa_percent = aa_frequency * 100
                            ac_percent = ac_frequency * 100
                            ag_percent = ag_frequency * 100
                            ca_percent = ca_frequency * 100
                            cc_percent = cc_frequency * 100
                            ga_percent = ga_frequency * 100
                            a_percent = a_frequency * 100
                            t_percent = t_frequency * 100
                            g_percent = g_frequency * 100
                            c_percent = c_frequency * 100
                            tt_percent = tt_frequency * 100
                            gt_percent = gt_frequency * 100
                            ct_percent = ct_frequency * 100
                            tg_percent = tg_frequency * 100
                            gg_percent = gg_frequency * 100
                            tc_percent = tc_frequency * 100
                            if not (a_frequency + t_frequency) == 0:
                                at_odds_ratio = (2 * (at_frequency + at_frequency)) / (
                                        (a_frequency + t_frequency) * (a_frequency + t_frequency))
                                ta_odds_ratio = (2 * (ta_frequency + ta_frequency)) / (
                                        (t_frequency + a_frequency) * (t_frequency + a_frequency))
                            else:
                                at_odds_ratio = 0
                                ta_odds_ratio = 0
                            if not (g_frequency + c_frequency) == 0:
                                gc_odds_ratio = (2 * (gc_frequency + gc_frequency)) / (
                                        (c_frequency + g_frequency) * (c_frequency + g_frequency))
                                cg_odds_ratio = (2 * (cg_frequency + cg_frequency)) / (
                                        (c_frequency + g_frequency) * (c_frequency + g_frequency))
                            else:
                                cg_odds_ratio = 0
                                gc_odds_ratio = 0
                            if not a_number == 0 and not t_number == 0:
                                aa_odds_ratio = (2 * (aa_frequency + tt_frequency)) / (
                                        (a_frequency + a_frequency) * (t_frequency + t_frequency))
                            else:
                                aa_odds_ratio = 0
                            if not (a_frequency + c_frequency) == 0 and not (g_frequency + t_frequency) == 0:
                                ac_odds_ratio = (2 * (ac_frequency + gt_frequency)) / (
                                        (a_frequency + c_frequency) * (t_frequency + g_frequency))
                                ca_odds_ratio = (2 * (ca_frequency + tg_frequency)) / (
                                        (c_frequency + a_frequency) * (t_frequency + g_frequency))
                            else:
                                ac_odds_ratio = 0
                                ca_odds_ratio = 0
                            if not (g_frequency + a_frequency) == 0 and not (t_frequency + c_frequency) == 0:
                                ag_odds_ratio = (2 * (ag_frequency + ct_frequency)) / (
                                        (a_frequency + g_frequency) * (c_frequency + t_frequency))
                                ga_odds_ratio = (2 * (ga_frequency + tc_frequency)) / (
                                        (g_frequency + a_frequency) * (c_frequency + t_frequency))
                            else:
                                ag_odds_ratio = 0
                                ga_odds_ratio = 0
                            if not c_number == 0 and not g_number == 0:
                                cc_odds_ratio = (2 * (cc_frequency + gg_frequency)) / (
                                        (c_frequency + c_frequency) * (g_frequency + g_frequency))
                            else:
                                cc_odds_ratio = 0
                            if not t_number == 0 and not a_number == 0:
                                tt_odds_ratio = (2 * (aa_frequency + tt_frequency)) / (
                                        (a_frequency + a_frequency) * (t_frequency + t_frequency))
                            else:
                                tt_odds_ratio = 0
                            if not (a_frequency + c_frequency) == 0 and not (g_frequency + t_frequency) == 0:
                                gt_odds_ratio = (2 * (ac_frequency + gt_frequency)) / (
                                        (a_frequency + c_frequency) * (t_frequency + g_frequency))
                                tg_odds_ratio = (2 * (ca_frequency + tg_frequency)) / (
                                        (c_frequency + a_frequency) * (t_frequency + g_frequency))
                            else:
                                gt_odds_ratio = 0
                                tg_odds_ratio = 0
                            if not (g_frequency + a_frequency) == 0 and not (t_frequency + c_frequency) == 0:
                                ct_odds_ratio = (2 * (ag_frequency + ct_frequency)) / (
                                        (a_frequency + g_frequency) * (c_frequency + t_frequency))
                                tc_odds_ratio = (2 * (ga_frequency + tc_frequency)) / (
                                        (g_frequency + a_frequency) * (c_frequency + t_frequency))
                            else:
                                ct_odds_ratio = 0
                                tc_odds_ratio = 0
                            if not g_number == 0 and not c_number == 0:
                                gg_odds_ratio = (2 * (cc_frequency + gg_frequency)) / (
                                        (c_frequency + c_frequency) * (g_frequency + g_frequency))
                            else:
                                gg_odds_ratio = 0

                        if args.skip_individual_tables is False:
                            with open(f'{prefix}_cg.tsv', 'a') as out_file:
                                tsv_writer = csv.writer(out_file, delimiter='\t')
                                tsv_writer.writerow([f'{cg_number}', f'{prefix}', f'{motif}', f'{location_3}',
                                                     f'{cg_number}', f'{cg_percent}', f'{cg_odds_ratio}',
                                                     f'{stimulating_cg_number}', f'{stimulating_cg_percent}',
                                                     f'{suppressing_cg_number}', f'{suppressing_cg_percent}',
                                                     f'{stim_percent}', f'{a_number}', f'{a_percent}', f'{t_number}',
                                                     f'{t_percent}', f'{g_number}', f'{g_percent}', f'{c_number}',
                                                     f'{c_percent}', f'{at_number}', f'{at_percent}',
                                                     f'{at_odds_ratio}', f'{ta_number}', f'{ta_percent}',
                                                     f'{ta_odds_ratio}', f'{gc_number}', f'{gc_percent}',
                                                     f'{gc_odds_ratio}', f'{aa_number}', f'{aa_percent}',
                                                     f'{aa_odds_ratio}', f'{tt_number}', f'{tt_percent}',
                                                     f'{tt_odds_ratio}', f'{ac_number}', f'{ac_percent}',
                                                     f'{ac_odds_ratio}', f'{gt_number}', f'{gt_percent}',
                                                     f'{gt_odds_ratio}', f'{ag_number}', f'{ag_percent}',
                                                     f'{ag_odds_ratio}', f'{ct_number}', f'{ct_percent}',
                                                     f'{ct_odds_ratio}', f'{ca_number}', f'{ca_percent}',
                                                     f'{ca_odds_ratio}', f'{tg_number}', f'{tg_percent}',
                                                     f'{tg_odds_ratio}', f'{cc_number}', f'{cc_percent}',
                                                     f'{cc_odds_ratio}', f'{gg_number}', f'{gg_percent}',
                                                     f'{gg_odds_ratio}', f'{ga_number}', f'{ga_percent}',
                                                     f'{ga_odds_ratio}', f'{tc_number}', f'{tc_percent}',
                                                     f'{tc_odds_ratio}'])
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
                location_6 = index
                if base_3 == 'A':
                    a_number +=1
                elif base_3 == 'C':
                    c_number +=1
                elif base_3 == 'G':
                    g_number +=1
                elif base_3 == 'T':
                    t_number +=1

                motif = base_1 + base_2 + base_3 + base_4 + base_5 + base_6
                if base_3 == 'G' and base_4 == 'C':
                    gc_number +=1
                elif base_3 == 'A' and base_4 == 'T':
                    at_number +=1
                elif base_3 == 'T' and base_4 == 'A':
                    ta_number +=1
                elif base_3 == 'A' and base_4 == 'A':
                    aa_number +=1
                elif base_3 == 'T' and base_4 == 'T':
                    tt_number += 1
                elif base_3 == 'A' and base_4 == 'C':
                    ac_number += 1
                elif base_3 == 'G' and base_4 == 'T':
                    gt_number += 1
                elif base_3 == 'A' and base_4 == 'G':
                    ag_number += 1
                elif base_3 == 'C' and base_4 == 'T':
                    ct_number += 1
                elif base_3 == 'C' and base_4 == 'A':
                    ca_number += 1
                elif base_3 == 'T' and base_4 == 'G':
                    tg_number += 1
                elif base_3 == 'C' and base_4 == 'C':
                    cc_number += 1
                elif base_3 == 'G' and base_4 == 'G':
                    gg_number += 1
                elif base_3 == 'G' and base_4 == 'A':
                    ga_number += 1
                elif base_3 == 'T' and base_4 == 'C':
                    tc_number += 1
                elif base_3 == 'C' and base_4 == 'G':
                    cg_number += 1
                    if motif in stimulating_motifs.values:
                        stimulating_cg_number += 1
                        length = location_3
                        stimulating_cg_percent = 100 * (stimulating_cg_number / location_3)
                        suppressing_cg_percent = 100 * (suppressing_cg_number / location_3)
                        overall_cg_percent = 100 * (cg_number / location_3)
                        stim_percent = (stimulating_cg_number / cg_number) * 100
                        if args.strands == 'single':
                            at_percent = (at_number / length) * 100
                            ta_percent = (ta_number / length) * 100
                            gc_percent = (gc_number / length) * 100
                            cg_percent = (cg_number / length) * 100
                            aa_percent = (aa_number / length) * 100
                            ac_percent = (ac_number / length) * 100
                            ag_percent = (ag_number / length) * 100
                            ca_percent = (ca_number / length) * 100
                            cc_percent = (cc_number / length) * 100
                            ga_percent = (ga_number / length) * 100
                            a_percent = (a_number / length) * 100
                            t_percent = (t_number / length) * 100
                            g_percent = (g_number / length) * 100
                            c_percent = (c_number / length) * 100
                            tt_percent = (tt_number / length) * 100
                            gt_percent = (gt_number / length) * 100
                            ct_percent = (ct_number / length) * 100
                            tg_percent = (tg_number / length) * 100
                            gg_percent = (gg_number / length) * 100
                            tc_percent = (tc_number / length) * 100
                            if not a_number == 0 and not t_number == 0:
                                at_odds_ratio = (at_number / length) / ((a_number / length) * (t_number / length))
                            else:
                                at_odds_ratio = 0
                            if not a_number == 0 and not t_number == 0:
                                ta_odds_ratio = (ta_number / length) / ((a_number / length) * (t_number / length))
                            else:
                                ta_odds_ratio = 0
                            if not g_number == 0 and not c_number == 0:
                                gc_odds_ratio = (gc_number / length) / ((g_number / length) * (c_number / length))
                                cg_odds_ratio = (cg_number / length) / ((c_number / length) * (g_number / length))
                            else:
                                cg_odds_ratio = 0
                                gc_odds_ratio = 0
                            if not a_number == 0:
                                aa_odds_ratio = (aa_number / length) / ((a_number / length) * (a_number / length))
                            else:
                                aa_odds_ratio = 0
                            if not a_number == 0 and not c_number == 0:
                                ac_odds_ratio = (ac_number / length) / ((a_number / length) * (c_number / length))
                                ca_odds_ratio = (ca_number / length) / ((c_number / length) * (a_number / length))
                            else:
                                ac_odds_ratio = 0
                                ca_odds_ratio = 0
                            if not a_number == 0 and not g_number == 0:
                                ag_odds_ratio = (ag_number / length) / ((a_number / length) * (g_number / length))
                                ga_odds_ratio = (ga_number / length) / ((g_number / length) * (a_number / length))
                            else:
                                ag_odds_ratio = 0
                                ga_odds_ratio = 0
                            if not c_number == 0:
                                cc_odds_ratio = (cc_number / length) / ((c_number / length) * (c_number / length))
                            else:
                                cc_odds_ratio = 0
                            if not t_number == 0:
                                tt_odds_ratio = (tt_number / length) / ((t_number / length) * (t_number / length))
                            else:
                                tt_odds_ratio = 0
                            if not g_number == 0 and not t_number == 0:
                                gt_odds_ratio = (gt_number / length) / ((g_number / length) * (t_number / length))
                                tg_odds_ratio = (tg_number / length) / ((t_number / length) * (g_number / length))
                            else:
                                tg_odds_ratio = 0
                                gt_odds_ratio = 0
                            if not c_number == 0 and not t_number == 0:
                                ct_odds_ratio = (ct_number / length) / ((c_number / length) * (t_number / length))
                                tc_odds_ratio = (tc_number / length) / ((t_number / length) * (c_number / length))
                            else:
                                ct_odds_ratio = 0
                                tc_odds_ratio = 0
                            if not g_number == 0:
                                gg_odds_ratio = (gg_number / length) / ((g_number / length) * (g_number / length))
                            else:
                                gg_odds_ratio = 0
                        else:
                            at_frequency = at_number / length 
                            ta_frequency = ta_number / length 
                            gc_frequency = gc_number / length 
                            cg_frequency = cg_number / length 
                            aa_frequency = aa_number / length 
                            ac_frequency = ac_number / length 
                            ag_frequency = ag_number / length 
                            ca_frequency = ca_number / length 
                            cc_frequency = cc_number / length 
                            ga_frequency = ga_number / length 
                            a_frequency = a_number / length 
                            t_frequency = t_number / length 
                            g_frequency = g_number / length 
                            c_frequency = c_number / length 
                            tt_frequency = tt_number / length 
                            gt_frequency = gt_number / length 
                            ct_frequency = ct_number / length 
                            tg_frequency = tg_number / length 
                            gg_frequency = gg_number / length 
                            tc_frequency = tc_number / length 
                            at_percent = at_frequency * 100
                            ta_percent = ta_frequency * 100
                            gc_percent = gc_frequency * 100
                            cg_percent = cg_frequency * 100
                            aa_percent = aa_frequency * 100
                            ac_percent = ac_frequency * 100
                            ag_percent = ag_frequency * 100
                            ca_percent = ca_frequency * 100
                            cc_percent = cc_frequency * 100
                            ga_percent = ga_frequency * 100
                            a_percent = a_frequency * 100
                            t_percent = t_frequency * 100
                            g_percent = g_frequency * 100
                            c_percent = c_frequency * 100
                            tt_percent = tt_frequency * 100
                            gt_percent = gt_frequency * 100
                            ct_percent = ct_frequency * 100
                            tg_percent = tg_frequency * 100
                            gg_percent = gg_frequency * 100
                            tc_percent = tc_frequency * 100
                            if not (a_frequency + t_frequency) == 0:
                                at_odds_ratio = (2 * (at_frequency + at_frequency)) / (
                                        (a_frequency + t_frequency) * (a_frequency + t_frequency))
                                ta_odds_ratio = (2 * (ta_frequency + ta_frequency)) / (
                                        (t_frequency + a_frequency) * (t_frequency + a_frequency))
                            else:
                                at_odds_ratio = 0
                                ta_odds_ratio = 0
                            if not (g_frequency + c_frequency) == 0:
                                gc_odds_ratio = (2 * (gc_frequency + gc_frequency)) / (
                                        (c_frequency + g_frequency) * (c_frequency + g_frequency))
                                cg_odds_ratio = (2 * (cg_frequency + cg_frequency)) / (
                                        (c_frequency + g_frequency) * (c_frequency + g_frequency))
                            else:
                                cg_odds_ratio = 0
                                gc_odds_ratio = 0
                            if not a_number == 0 and not t_number == 0:
                                aa_odds_ratio = (2 * (aa_frequency + tt_frequency)) / (
                                        (a_frequency + a_frequency) * (t_frequency + t_frequency))
                            else:
                                aa_odds_ratio = 0
                            if not (a_frequency + c_frequency) == 0 and not (g_frequency + t_frequency) == 0:
                                ac_odds_ratio = (2 * (ac_frequency + gt_frequency)) / (
                                        (a_frequency + c_frequency) * (t_frequency + g_frequency))
                                ca_odds_ratio = (2 * (ca_frequency + tg_frequency)) / (
                                        (c_frequency + a_frequency) * (t_frequency + g_frequency))
                            else:
                                ac_odds_ratio = 0
                                ca_odds_ratio = 0
                            if not (g_frequency + a_frequency) == 0 and not (t_frequency + c_frequency) == 0:
                                ag_odds_ratio = (2 * (ag_frequency + ct_frequency)) / (
                                        (a_frequency + g_frequency) * (c_frequency + t_frequency))
                                ga_odds_ratio = (2 * (ga_frequency + tc_frequency)) / (
                                        (g_frequency + a_frequency) * (c_frequency + t_frequency))
                            else:
                                ag_odds_ratio = 0
                                ga_odds_ratio = 0
                            if not c_number == 0 and not g_number == 0:
                                cc_odds_ratio = (2 * (cc_frequency + gg_frequency)) / (
                                        (c_frequency + c_frequency) * (g_frequency + g_frequency))
                            else:
                                cc_odds_ratio = 0
                            if not t_number == 0 and not a_number == 0:
                                tt_odds_ratio = (2 * (aa_frequency + tt_frequency)) / (
                                        (a_frequency + a_frequency) * (t_frequency + t_frequency))
                            else:
                                tt_odds_ratio = 0
                            if not (a_frequency + c_frequency) == 0 and not (g_frequency + t_frequency) == 0:
                                gt_odds_ratio = (2 * (ac_frequency + gt_frequency)) / (
                                        (a_frequency + c_frequency) * (t_frequency + g_frequency))
                                tg_odds_ratio = (2 * (ca_frequency + tg_frequency)) / (
                                        (c_frequency + a_frequency) * (t_frequency + g_frequency))
                            else:
                                gt_odds_ratio = 0
                                tg_odds_ratio = 0
                            if not (g_frequency + a_frequency) == 0 and not (t_frequency + c_frequency) == 0:
                                ct_odds_ratio = (2 * (ag_frequency + ct_frequency)) / (
                                        (a_frequency + g_frequency) * (c_frequency + t_frequency))
                                tc_odds_ratio = (2 * (ga_frequency + tc_frequency)) / (
                                        (g_frequency + a_frequency) * (c_frequency + t_frequency))
                            else:
                                ct_odds_ratio = 0
                                tc_odds_ratio = 0
                            if not g_number == 0 and not c_number == 0:
                                gg_odds_ratio = (2 * (cc_frequency + gg_frequency)) / (
                                        (c_frequency + c_frequency) * (g_frequency + g_frequency))
                            else:
                                gg_odds_ratio = 0
                            
                        if args.skip_individual_tables is False:
                            with open(f'{prefix}_cg.tsv', 'a') as out_file:
                                tsv_writer = csv.writer(out_file, delimiter='\t')
                                tsv_writer.writerow([f'{cg_number}', f'{prefix}', f'{motif}', f'{location_3}',
                                                     f'{cg_number}', f'{cg_percent}', f'{cg_odds_ratio}',
                                                     f'{stimulating_cg_number}', f'{stimulating_cg_percent}',
                                                     f'{suppressing_cg_number}', f'{suppressing_cg_percent}',
                                                     f'{stim_percent}', f'{a_number}', f'{a_percent}', f'{t_number}',
                                                     f'{t_percent}', f'{g_number}', f'{g_percent}', f'{c_number}',
                                                     f'{c_percent}', f'{at_number}', f'{at_percent}',
                                                     f'{at_odds_ratio}', f'{ta_number}', f'{ta_percent}',
                                                     f'{ta_odds_ratio}', f'{gc_number}', f'{gc_percent}',
                                                     f'{gc_odds_ratio}', f'{aa_number}', f'{aa_percent}',
                                                     f'{aa_odds_ratio}', f'{tt_number}', f'{tt_percent}',
                                                     f'{tt_odds_ratio}', f'{ac_number}', f'{ac_percent}',
                                                     f'{ac_odds_ratio}', f'{gt_number}', f'{gt_percent}',
                                                     f'{gt_odds_ratio}', f'{ag_number}', f'{ag_percent}',
                                                     f'{ag_odds_ratio}', f'{ct_number}', f'{ct_percent}',
                                                     f'{ct_odds_ratio}', f'{ca_number}', f'{ca_percent}',
                                                     f'{ca_odds_ratio}', f'{tg_number}', f'{tg_percent}',
                                                     f'{tg_odds_ratio}', f'{cc_number}', f'{cc_percent}',
                                                     f'{cc_odds_ratio}', f'{gg_number}', f'{gg_percent}',
                                                     f'{gg_odds_ratio}', f'{ga_number}', f'{ga_percent}',
                                                     f'{ga_odds_ratio}', f'{tc_number}', f'{tc_percent}',
                                                     f'{tc_odds_ratio}'])


                    elif motif in suppressing_motifs.values:
                        suppressing_cg_number += 1
                        length = location_3
                        stimulating_cg_percent = 100 * (stimulating_cg_number / location_3)
                        suppressing_cg_percent = 100 * (suppressing_cg_number / location_3)
                        overall_cg_percent = 100 * (cg_number / location_3)
                        stim_percent = (stimulating_cg_number / cg_number) * 100
                        if args.strands == 'single':
                            at_percent = (at_number / length) * 100
                            ta_percent = (ta_number / length) * 100
                            gc_percent = (gc_number / length) * 100
                            cg_percent = (cg_number / length) * 100
                            aa_percent = (aa_number / length) * 100
                            ac_percent = (ac_number / length) * 100
                            ag_percent = (ag_number / length) * 100
                            ca_percent = (ca_number / length) * 100
                            cc_percent = (cc_number / length) * 100
                            ga_percent = (ga_number / length) * 100
                            a_percent = (a_number / length) * 100
                            t_percent = (t_number / length) * 100
                            g_percent = (g_number / length) * 100
                            c_percent = (c_number / length) * 100
                            tt_percent = (tt_number / length) * 100
                            gt_percent = (gt_number / length) * 100
                            ct_percent = (ct_number / length) * 100
                            tg_percent = (tg_number / length) * 100
                            gg_percent = (gg_number / length) * 100
                            tc_percent = (tc_number / length) * 100
                            if not a_number == 0 and not t_number == 0:
                                at_odds_ratio = (at_number / length) / ((a_number / length) * (t_number / length))
                            else:
                                at_odds_ratio = 0
                            if not a_number == 0 and not t_number == 0:
                                ta_odds_ratio = (ta_number / length) / ((a_number / length) * (t_number / length))
                            else:
                                ta_odds_ratio = 0
                            if not g_number == 0 and not c_number == 0:
                                gc_odds_ratio = (gc_number / length) / ((g_number / length) * (c_number / length))
                                cg_odds_ratio = (cg_number / length) / ((c_number / length) * (g_number / length))
                            else:
                                cg_odds_ratio = 0
                                gc_odds_ratio = 0
                            if not a_number == 0:
                                aa_odds_ratio = (aa_number / length) / ((a_number / length) * (a_number / length))
                            else:
                                aa_odds_ratio = 0
                            if not a_number == 0 and not c_number == 0:
                                ac_odds_ratio = (ac_number / length) / ((a_number / length) * (c_number / length))
                                ca_odds_ratio = (ca_number / length) / ((c_number / length) * (a_number / length))
                            else:
                                ac_odds_ratio = 0
                                ca_odds_ratio = 0
                            if not a_number == 0 and not g_number == 0:
                                ag_odds_ratio = (ag_number / length) / ((a_number / length) * (g_number / length))
                                ga_odds_ratio = (ga_number / length) / ((g_number / length) * (a_number / length))
                            else:
                                ag_odds_ratio = 0
                                ga_odds_ratio = 0
                            if not c_number == 0:
                                cc_odds_ratio = (cc_number / length) / ((c_number / length) * (c_number / length))
                            else:
                                cc_odds_ratio = 0
                            if not t_number == 0:
                                tt_odds_ratio = (tt_number / length) / ((t_number / length) * (t_number / length))
                            else:
                                tt_odds_ratio = 0
                            if not g_number == 0 and not t_number == 0:
                                gt_odds_ratio = (gt_number / length) / ((g_number / length) * (t_number / length))
                                tg_odds_ratio = (tg_number / length) / ((t_number / length) * (g_number / length))
                            else:
                                tg_odds_ratio = 0
                                gt_odds_ratio = 0
                            if not c_number == 0 and not t_number == 0:
                                ct_odds_ratio = (ct_number / length) / ((c_number / length) * (t_number / length))
                                tc_odds_ratio = (tc_number / length) / ((t_number / length) * (c_number / length))
                            else:
                                ct_odds_ratio = 0
                                tc_odds_ratio = 0
                            if not g_number == 0:
                                gg_odds_ratio = (gg_number / length) / ((g_number / length) * (g_number / length))
                            else:
                                gg_odds_ratio = 0
                        else:
                            at_frequency = at_number / length
                            ta_frequency = ta_number / length
                            gc_frequency = gc_number / length
                            cg_frequency = cg_number / length
                            aa_frequency = aa_number / length
                            ac_frequency = ac_number / length
                            ag_frequency = ag_number / length
                            ca_frequency = ca_number / length
                            cc_frequency = cc_number / length
                            ga_frequency = ga_number / length
                            a_frequency = a_number / length
                            t_frequency = t_number / length
                            g_frequency = g_number / length
                            c_frequency = c_number / length
                            tt_frequency = tt_number / length
                            gt_frequency = gt_number / length
                            ct_frequency = ct_number / length
                            tg_frequency = tg_number / length
                            gg_frequency = gg_number / length
                            tc_frequency = tc_number / length
                            at_percent = at_frequency * 100
                            ta_percent = ta_frequency * 100
                            gc_percent = gc_frequency * 100
                            cg_percent = cg_frequency * 100
                            aa_percent = aa_frequency * 100
                            ac_percent = ac_frequency * 100
                            ag_percent = ag_frequency * 100
                            ca_percent = ca_frequency * 100
                            cc_percent = cc_frequency * 100
                            ga_percent = ga_frequency * 100
                            a_percent = a_frequency * 100
                            t_percent = t_frequency * 100
                            g_percent = g_frequency * 100
                            c_percent = c_frequency * 100
                            tt_percent = tt_frequency * 100
                            gt_percent = gt_frequency * 100
                            ct_percent = ct_frequency * 100
                            tg_percent = tg_frequency * 100
                            gg_percent = gg_frequency * 100
                            tc_percent = tc_frequency * 100
                            if not (a_frequency + t_frequency) == 0:
                                at_odds_ratio = (2 * (at_frequency + at_frequency)) / (
                                        (a_frequency + t_frequency) * (a_frequency + t_frequency))
                                ta_odds_ratio = (2 * (ta_frequency + ta_frequency)) / (
                                        (t_frequency + a_frequency) * (t_frequency + a_frequency))
                            else:
                                at_odds_ratio = 0
                                ta_odds_ratio = 0
                            if not (g_frequency + c_frequency) == 0:
                                gc_odds_ratio = (2 * (gc_frequency + gc_frequency)) / (
                                        (c_frequency + g_frequency) * (c_frequency + g_frequency))
                                cg_odds_ratio = (2 * (cg_frequency + cg_frequency)) / (
                                        (c_frequency + g_frequency) * (c_frequency + g_frequency))
                            else:
                                cg_odds_ratio = 0
                                gc_odds_ratio = 0
                            if not a_number == 0 and not t_number == 0:
                                aa_odds_ratio = (2 * (aa_frequency + tt_frequency)) / (
                                        (a_frequency + a_frequency) * (t_frequency + t_frequency))
                            else:
                                aa_odds_ratio = 0
                            if not (a_frequency + c_frequency) == 0 and not (g_frequency + t_frequency) == 0:
                                ac_odds_ratio = (2 * (ac_frequency + gt_frequency)) / (
                                        (a_frequency + c_frequency) * (t_frequency + g_frequency))
                                ca_odds_ratio = (2 * (ca_frequency + tg_frequency)) / (
                                        (c_frequency + a_frequency) * (t_frequency + g_frequency))
                            else:
                                ac_odds_ratio = 0
                                ca_odds_ratio = 0
                            if not (g_frequency + a_frequency) == 0 and not (t_frequency + c_frequency) == 0:
                                ag_odds_ratio = (2 * (ag_frequency + ct_frequency)) / (
                                        (a_frequency + g_frequency) * (c_frequency + t_frequency))
                                ga_odds_ratio = (2 * (ga_frequency + tc_frequency)) / (
                                        (g_frequency + a_frequency) * (c_frequency + t_frequency))
                            else:
                                ag_odds_ratio = 0
                                ga_odds_ratio = 0
                            if not c_number == 0 and not g_number == 0:
                                cc_odds_ratio = (2 * (cc_frequency + gg_frequency)) / (
                                        (c_frequency + c_frequency) * (g_frequency + g_frequency))
                            else:
                                cc_odds_ratio = 0
                            if not t_number == 0 and not a_number == 0:
                                tt_odds_ratio = (2 * (aa_frequency + tt_frequency)) / (
                                        (a_frequency + a_frequency) * (t_frequency + t_frequency))
                            else:
                                tt_odds_ratio = 0
                            if not (a_frequency + c_frequency) == 0 and not (g_frequency + t_frequency) == 0:
                                gt_odds_ratio = (2 * (ac_frequency + gt_frequency)) / (
                                        (a_frequency + c_frequency) * (t_frequency + g_frequency))
                                tg_odds_ratio = (2 * (ca_frequency + tg_frequency)) / (
                                        (c_frequency + a_frequency) * (t_frequency + g_frequency))
                            else:
                                gt_odds_ratio = 0
                                tg_odds_ratio = 0
                            if not (g_frequency + a_frequency) == 0 and not (t_frequency + c_frequency) == 0:
                                ct_odds_ratio = (2 * (ag_frequency + ct_frequency)) / (
                                        (a_frequency + g_frequency) * (c_frequency + t_frequency))
                                tc_odds_ratio = (2 * (ga_frequency + tc_frequency)) / (
                                        (g_frequency + a_frequency) * (c_frequency + t_frequency))
                            else:
                                ct_odds_ratio = 0
                                tc_odds_ratio = 0
                            if not g_number == 0 and not c_number == 0:
                                gg_odds_ratio = (2 * (cc_frequency + gg_frequency)) / (
                                        (c_frequency + c_frequency) * (g_frequency + g_frequency))
                            else:
                                gg_odds_ratio = 0

                        if args.skip_individual_tables is False:
                            with open(f'{prefix}_cg.tsv', 'a') as out_file:
                                tsv_writer = csv.writer(out_file, delimiter='\t')
                                tsv_writer.writerow([f'{cg_number}', f'{prefix}', f'{motif}', f'{location_3}',
                                                     f'{cg_number}', f'{cg_percent}', f'{cg_odds_ratio}',
                                                     f'{stimulating_cg_number}', f'{stimulating_cg_percent}',
                                                     f'{suppressing_cg_number}', f'{suppressing_cg_percent}',
                                                     f'{stim_percent}', f'{a_number}', f'{a_percent}', f'{t_number}',
                                                     f'{t_percent}', f'{g_number}', f'{g_percent}', f'{c_number}',
                                                     f'{c_percent}', f'{at_number}', f'{at_percent}',
                                                     f'{at_odds_ratio}', f'{ta_number}', f'{ta_percent}',
                                                     f'{ta_odds_ratio}', f'{gc_number}', f'{gc_percent}',
                                                     f'{gc_odds_ratio}', f'{aa_number}', f'{aa_percent}',
                                                     f'{aa_odds_ratio}', f'{tt_number}', f'{tt_percent}',
                                                     f'{tt_odds_ratio}', f'{ac_number}', f'{ac_percent}',
                                                     f'{ac_odds_ratio}', f'{gt_number}', f'{gt_percent}',
                                                     f'{gt_odds_ratio}', f'{ag_number}', f'{ag_percent}',
                                                     f'{ag_odds_ratio}', f'{ct_number}', f'{ct_percent}',
                                                     f'{ct_odds_ratio}', f'{ca_number}', f'{ca_percent}',
                                                     f'{ca_odds_ratio}', f'{tg_number}', f'{tg_percent}',
                                                     f'{tg_odds_ratio}', f'{cc_number}', f'{cc_percent}',
                                                     f'{cc_odds_ratio}', f'{gg_number}', f'{gg_percent}',
                                                     f'{gg_odds_ratio}', f'{ga_number}', f'{ga_percent}',
                                                     f'{ga_odds_ratio}', f'{tc_number}', f'{tc_percent}',
                                                     f'{tc_odds_ratio}'])

        stimulating_cg_percent = 100 * (stimulating_cg_number / genome_length)
        suppressing_cg_percent = 100 * (suppressing_cg_number / genome_length)
        overall_cg_percent = 100 * (cg_number / genome_length)
        stim_percent = (stimulating_cg_number / cg_number) * 100
        if args.strands == 'single':
            at_percent = (at_number / genome_length) * 100
            ta_percent = (ta_number / genome_length) * 100
            gc_percent = (gc_number / genome_length) * 100
            cg_percent = (cg_number / genome_length) * 100
            aa_percent = (aa_number / genome_length) * 100
            ac_percent = (ac_number / genome_length) * 100
            ag_percent = (ag_number / genome_length) * 100
            ca_percent = (ca_number / genome_length) * 100
            cc_percent = (cc_number / genome_length) * 100
            ga_percent = (ga_number / genome_length) * 100
            a_percent = (a_number / genome_length) * 100
            t_percent = (t_number / genome_length) * 100
            g_percent = (g_number / genome_length) * 100
            c_percent = (c_number / genome_length) * 100
            tt_percent = (tt_number / genome_length) * 100
            gt_percent = (gt_number / genome_length) * 100
            ct_percent = (ct_number / genome_length) * 100
            tg_percent = (tg_number / genome_length) * 100
            gg_percent = (gg_number / genome_length) * 100
            tc_percent = (tc_number / genome_length) * 100
            at_odds_ratio = (at_number / genome_length) / ((a_number / genome_length) * (t_number / genome_length))
            ta_odds_ratio = (ta_number / genome_length) / ((a_number / genome_length) * (t_number / genome_length))
            gc_odds_ratio = (gc_number / genome_length) / ((g_number / genome_length) * (c_number / genome_length))
            cg_odds_ratio = (cg_number / genome_length) / ((c_number / genome_length) * (g_number / genome_length))
            aa_odds_ratio = (aa_number / genome_length) / ((a_number / genome_length) * (a_number / genome_length))
            ac_odds_ratio = (ac_number / genome_length) / ((a_number / genome_length) * (c_number / genome_length))
            ag_odds_ratio = (ag_number / genome_length) / ((a_number / genome_length) * (g_number / genome_length))
            ca_odds_ratio = (ca_number / genome_length) / ((c_number / genome_length) * (a_number / genome_length))
            cc_odds_ratio = (cc_number / genome_length) / ((c_number / genome_length) * (c_number / genome_length))
            ga_odds_ratio = (ga_number / genome_length) / ((g_number / genome_length) * (a_number / genome_length))
            tt_odds_ratio = (tt_number / genome_length) / ((t_number / genome_length) * (t_number / genome_length))
            gt_odds_ratio = (gt_number / genome_length) / ((g_number / genome_length) * (t_number / genome_length))
            ct_odds_ratio = (ct_number / genome_length) / ((c_number / genome_length) * (t_number / genome_length))
            tg_odds_ratio = (tg_number / genome_length) / ((t_number / genome_length) * (g_number / genome_length))
            gg_odds_ratio = (gg_number / genome_length) / ((g_number / genome_length) * (g_number / genome_length))
            tc_odds_ratio = (tc_number / genome_length) / ((t_number / genome_length) * (c_number / genome_length))
        else:
            at_frequency = at_number / genome_length
            ta_frequency = ta_number / genome_length
            gc_frequency = gc_number / genome_length
            cg_frequency = cg_number / genome_length
            aa_frequency = aa_number / genome_length
            ac_frequency = ac_number / genome_length
            ag_frequency = ag_number / genome_length
            ca_frequency = ca_number / genome_length
            cc_frequency = cc_number / genome_length
            ga_frequency = ga_number / genome_length
            a_frequency = a_number / genome_length
            t_frequency = t_number / genome_length
            g_frequency = g_number / genome_length
            c_frequency = c_number / genome_length
            tt_frequency = tt_number / genome_length
            gt_frequency = gt_number / genome_length
            ct_frequency = ct_number / genome_length
            tg_frequency = tg_number / genome_length
            gg_frequency = gg_number / genome_length
            tc_frequency = tc_number / genome_length
            at_percent = at_frequency * 100
            ta_percent = ta_frequency * 100
            gc_percent = gc_frequency * 100
            cg_percent = cg_frequency * 100
            aa_percent = aa_frequency * 100
            ac_percent = ac_frequency * 100
            ag_percent = ag_frequency * 100
            ca_percent = ca_frequency * 100
            cc_percent = cc_frequency * 100
            ga_percent = ga_frequency * 100
            a_percent = a_frequency * 100
            t_percent = t_frequency * 100
            g_percent = g_frequency * 100
            c_percent = c_frequency * 100
            tt_percent = tt_frequency * 100
            gt_percent = gt_frequency * 100
            ct_percent = ct_frequency * 100
            tg_percent = tg_frequency * 100
            gg_percent = gg_frequency * 100
            tc_percent = tc_frequency * 100
            if not (a_frequency + t_frequency) == 0:
                at_odds_ratio = (2 * (at_frequency + at_frequency)) / (
                        (a_frequency + t_frequency) * (a_frequency + t_frequency))
                ta_odds_ratio = (2 * (ta_frequency + ta_frequency)) / (
                        (t_frequency + a_frequency) * (t_frequency + a_frequency))
            else:
                at_odds_ratio = 0
                ta_odds_ratio = 0
            if not (g_frequency + c_frequency) == 0:
                gc_odds_ratio = (2 * (gc_frequency + gc_frequency)) / (
                        (c_frequency + g_frequency) * (c_frequency + g_frequency))
                cg_odds_ratio = (2 * (cg_frequency + cg_frequency)) / (
                        (c_frequency + g_frequency) * (c_frequency + g_frequency))
            else:
                cg_odds_ratio = 0
                gc_odds_ratio = 0
            if not a_number == 0 and not t_number == 0:
                aa_odds_ratio = (2 * (aa_frequency + tt_frequency)) / (
                        (a_frequency + a_frequency) * (t_frequency + t_frequency))
            else:
                aa_odds_ratio = 0
            if not (a_frequency + c_frequency) == 0 and not (g_frequency + t_frequency) == 0:
                ac_odds_ratio = (2 * (ac_frequency + gt_frequency)) / (
                        (a_frequency + c_frequency) * (t_frequency + g_frequency))
                ca_odds_ratio = (2 * (ca_frequency + tg_frequency)) / (
                        (c_frequency + a_frequency) * (t_frequency + g_frequency))
            else:
                ac_odds_ratio = 0
                ca_odds_ratio = 0
            if not (g_frequency + a_frequency) == 0 and not (t_frequency + c_frequency) == 0:
                ag_odds_ratio = (2 * (ag_frequency + ct_frequency)) / (
                        (a_frequency + g_frequency) * (c_frequency + t_frequency))
                ga_odds_ratio = (2 * (ga_frequency + tc_frequency)) / (
                        (g_frequency + a_frequency) * (c_frequency + t_frequency))
            else:
                ag_odds_ratio = 0
                ga_odds_ratio = 0
            if not c_number == 0 and not g_number == 0:
                cc_odds_ratio = (2 * (cc_frequency + gg_frequency)) / (
                        (c_frequency + c_frequency) * (g_frequency + g_frequency))
            else:
                cc_odds_ratio = 0
            if not t_number == 0 and not a_number == 0:
                tt_odds_ratio = (2 * (aa_frequency + tt_frequency)) / (
                        (a_frequency + a_frequency) * (t_frequency + t_frequency))
            else:
                tt_odds_ratio = 0
            if not (a_frequency + c_frequency) == 0 and not (g_frequency + t_frequency) == 0:
                gt_odds_ratio = (2 * (ac_frequency + gt_frequency)) / (
                        (a_frequency + c_frequency) * (t_frequency + g_frequency))
                tg_odds_ratio = (2 * (ca_frequency + tg_frequency)) / (
                        (c_frequency + a_frequency) * (t_frequency + g_frequency))
            else:
                gt_odds_ratio = 0
                tg_odds_ratio = 0
            if not (g_frequency + a_frequency) == 0 and not (t_frequency + c_frequency) == 0:
                ct_odds_ratio = (2 * (ag_frequency + ct_frequency)) / (
                        (a_frequency + g_frequency) * (c_frequency + t_frequency))
                tc_odds_ratio = (2 * (ga_frequency + tc_frequency)) / (
                        (g_frequency + a_frequency) * (c_frequency + t_frequency))
            else:
                ct_odds_ratio = 0
                tc_odds_ratio = 0
            if not g_number == 0 and not c_number == 0:
                gg_odds_ratio = (2 * (cc_frequency + gg_frequency)) / (
                        (c_frequency + c_frequency) * (g_frequency + g_frequency))
            else:
                gg_odds_ratio = 0


        with open(f'{args.output}', 'a') as out_file:
            tsv_writer = csv.writer(out_file, delimiter='\t')
            tsv_writer.writerow([f'{prefix}', f'{genome_length}',
                                 f'{cg_number}', f'{cg_percent}', f'{cg_odds_ratio}',
                                 f'{stimulating_cg_number}', f'{stimulating_cg_percent}',
                                 f'{suppressing_cg_number}', f'{suppressing_cg_percent}',
                                 f'{stim_percent}', f'{a_number}', f'{a_percent}', f'{t_number}',
                                 f'{t_percent}', f'{g_number}', f'{g_percent}', f'{c_number}',
                                 f'{c_percent}', f'{at_number}', f'{at_percent}',
                                 f'{at_odds_ratio}', f'{ta_number}', f'{ta_percent}',
                                 f'{ta_odds_ratio}', f'{gc_number}', f'{gc_percent}',
                                 f'{gc_odds_ratio}', f'{aa_number}', f'{aa_percent}',
                                 f'{aa_odds_ratio}', f'{tt_number}', f'{tt_percent}',
                                 f'{tt_odds_ratio}', f'{ac_number}', f'{ac_percent}',
                                 f'{ac_odds_ratio}', f'{gt_number}', f'{gt_percent}',
                                 f'{gt_odds_ratio}', f'{ag_number}', f'{ag_percent}',
                                 f'{ag_odds_ratio}', f'{ct_number}', f'{ct_percent}',
                                 f'{ct_odds_ratio}', f'{ca_number}', f'{ca_percent}',
                                 f'{ca_odds_ratio}', f'{tg_number}', f'{tg_percent}',
                                 f'{tg_odds_ratio}', f'{cc_number}', f'{cc_percent}',
                                 f'{cc_odds_ratio}', f'{gg_number}', f'{gg_percent}',
                                 f'{gg_odds_ratio}', f'{ga_number}', f'{ga_percent}',
                                 f'{ga_odds_ratio}', f'{tc_number}', f'{tc_percent}',
                                 f'{tc_odds_ratio}'])

