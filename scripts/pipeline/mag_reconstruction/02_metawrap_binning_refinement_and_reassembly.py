import os
import re

if os.path.exists('Binning') == False:
	os.mkdir('Binning')

QC_PATH = 'QC'
BIN_PATH = 'Binning/binning_quick_check'
files = os.listdir(QC_PATH)

if os.path.exists(QC_PATH) == False:
	os.mkdir(QC_PATH)
if os.path.exists(BIN_PATH) == False:
	os.mkdir(BIN_PATH)

## run fastqc
run_files = ''
for i in files:
	ns1 = os.path.join(QC_PATH, i, i + '_1.fastq')
	ns2 = os.path.join(QC_PATH, i, i + '_2.fastq')

	out_i = i.split('-')[0]
	out_root = os.path.join(BIN_PATH, out_i)
	if os.path.exists(out_root) == False:
		os.mkdir(out_root)

	output_lst = []
	for bin_tool in ['metabat2', 'concoct', 'maxbin2']:
		out = os.path.join(out_root, bin_tool)
		cmd = 'metaWRAP binning -a \
		Assembly/{}/final_assembly.fasta -o {} -t 16 -m 30 --{}\
		{} {}'.format(i, out, bin_tool, ns1, ns2)
		os.system(cmd)
		output_lst.append(out)
	output_refined = os.path.join(out_root, 'refined')
	out1, out2, out3 = output_lst
	out1 = os.path.join(out1, 'metabat2_bins')
	out2 = os.path.join(out2, 'concoct_bins')
	out3 = os.path.join(out3, 'maxbin2_bins')
	cmd = 'metaWRAP bin_refinement --quick -t 16 -m 50 -o {} -A {} -B {} -C {}'.format(output_refined, \
		out1, out2, out3)
	os.system(cmd)

	# bin reassemble
	refined_bins = os.path.join(output_refined, 'metawrap_70_10_bins')
	output_reassembled = os.path.join(out_root, 'reassembled')
	cmd = 'metaWRAP reassemble_bins -t 16 -m 50 -b {} -o {} -1 {} -2 {}'.format(
		refined_bins, output_reassembled, ns1, ns2
	)
	os.system(cmd)
