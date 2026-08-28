#!/usr/bin/env python3

import os
import re
import pandas as pd

if os.path.exists("Binning") == False:
	os.mkdir("Binning")

QC_PATH = 'QC'
FQ_PATH = 'fastq'
BIN_PATH = 'Binning/binning_quick_check'
ALL_BIN_PATH = 'Binning/bins_all'
files = os.listdir(QC_PATH)


if os.path.exists(ALL_BIN_PATH) == False:
    os.mkdir(ALL_BIN_PATH)
if os.path.exists(QC_PATH) == False:
    os.mkdir(QC_PATH)
if os.path.exists(BIN_PATH) == False:
    os.mkdir(BIN_PATH)

## run fastqc
stats_output_df = pd.DataFrame()
run_files = ''
for i in files:
    ns1 = os.path.join(QC_PATH, i, i + '_1.fastq')
    ns2 = os.path.join(QC_PATH, i, i + '_2.fastq')

    ## Select the number of files
    out_i = i.split('-')[0]
    out_root = os.path.join(BIN_PATH, out_i)
    if os.path.exists(out_root) == False:
        os.mkdir(out_root)

    # Parse the bins stats
    output_refined = os.path.join(out_root, 'reassembled')
    stats_path = os.path.join(output_refined, 'reassembled_bins.stats')
    print(stats_path)
    if os.path.exists(stats_path):
        df_tmp = pd.read_csv(stats_path, sep='\t')
        df_tmp.bin = out_i + '_' + df_tmp['bin']

        stats_output_df = stats_output_df.append(df_tmp)

    # Copy bins into
    refined_bin_path = os.path.join(output_refined, 'reassembled_bins')
    if os.path.exists(refined_bin_path) == False:
        continue
    bins_lst = os.listdir(refined_bin_path)
    for b in bins_lst:
        source = os.path.join(refined_bin_path, b)
        target = os.path.join(ALL_BIN_PATH, out_i + '_' + b)
        os.system('cp {} {}'.format(source, target))
print(stats_output_df)
stats_output_df.sort_values(by=['contamination'], \
    inplace=True, ascending=True)
stats_output_df.sort_values(['completeness', 'N50'], \
    inplace=True, ascending=False)
stats_output_df.reset_index(inplace=True, drop=True)
stats_output_df = stats_output_df.round(2)
stats_output_df.set_index('bin', drop=True, inplace=True)

tax = pd.read_csv('bins_tax/bin_taxonomy.tab', sep='\t', index_col=0, header=None)
tax_idx = tax.index.tolist()
tax_idx = [x.split('.fa')[0] for x in tax_idx]
tax.index = tax_idx
tax.columns = ['tax_annotation']

stats_output_df = pd.concat([stats_output_df, tax], axis=1)
new_cols = ['tax_annotation', 'completeness', 'contamination', 'GC', 'lineage', 'N50', 'size']
stats_output_df = stats_output_df[new_cols]

tax_names = stats_output_df['tax_annotation']
tax_names = [x.split(';')[-1] for x in tax_names]
stats_output_df['tax_annotation'] = tax_names
print(stats_output_df)


stats_output_df.to_csv('bin_sum.csv', index=True)
