import shutil
import os
import re
import pandas as pd
import numpy as np
from kraken2_command_line_arguments import gen_args

class tax_profiler():
    def __init__(self, confidence):
        self.confidence = confidence
        self.qc_path = '/path/to/metagenomics_pipelines/QC'
        self.k2_path = '/path/to/metagenomics_pipelines/kraken2_reads_{}'.format(confidence)
        self.samples = os.listdir(self.qc_path)
        self.output_path = self.k2_path
        self.db_path = ''

        if os.path.exists(self.qc_path) == False:
            os.mkdir(self.qc_path)
        if os.path.exists(self.k2_path) == False:
            os.mkdir(self.k2_path)

    def rm_mk(self, path):
        if os.path.exists(path):
            shutil.rmtree(path)
        os.mkdir(path)
        return

    def run_kraken(self):
      for i in self.samples:
        ns1 = os.path.join(self.qc_path, i, i+'_1.fastq')
        ns2 = os.path.join(self.qc_path, i, i+'_2.fastq')
        sample_path = os.path.join(self.output_path, i)
        report_i = os.path.join(sample_path, 'kraken2.report')
        std_output_i = os.path.join(sample_path, 'tax_profile_no_human.tsv')
        if os.path.exists(report_i) == True:
            print('{} has been done'.format(i))
            continue
        else:
            print('No {}'.format(i))
            self.rm_mk(sample_path)
        report_i = os.path.join(sample_path, 'kraken2.report')
        cmd = 'kraken2 --db /path/to/metagenomics/db/k2 \
            --threads 64 --report {} --confidence {} --paired {} {} >/dev/null'\
                .format(report_i, self.confidence, ns1, ns2)
        print(cmd)
        os.system(cmd)
      return

    def rm_human(self,inp, outp):
        lines = open(inp, 'r').readlines()
        for i in range(len(lines)):
            if lines[i].endswith('Homo sapiens\n'):
                lines[i] = lines[i].replace('\tS\t', '\tU\t')
        output = open(outp, 'w')
        output.writelines(lines)
        output.close()
        return

    def sum_table(self):
        output_table = pd.DataFrame()
        output_table2 = pd.DataFrame()
        for i in self.samples:
            out_i = i
            sample_path = os.path.join(self.k2_path, out_i)

            report_i = os.path.join(sample_path, 'kraken2.report')
            new_report_i = os.path.join(sample_path, 'kraken2_no_human.report')
            new_tax_profile = os.path.join(self.k2_path, out_i, 'tax_profile_no_human.tsv')

            ## Remove human read from the K2 report
            self.rm_human(report_i, new_report_i)
            db_path='/path/to/metagenomics/db/k2'
            ## Bracken
            cmd = 'bracken -d {} -i {} -o {} \
                -r 150'.format(db_path, new_report_i, new_tax_profile)
            os.system(cmd)

            df = pd.read_csv(new_tax_profile, sep='\t', index_col=0)
            df = df['kraken_assigned_reads']
            df.name = out_i

            df2 = pd.read_csv(new_tax_profile, sep='\t', index_col=0)
            df2 = df2['new_est_reads']
            df2.name = out_i

            output_table = pd.concat([output_table, df], axis=1)
            output_table2 = pd.concat([output_table2, df2], axis=1)

        output_table.replace(np.nan, 0, inplace=True)
        output_path = os.path.join(self.output_path, 'table_reads_confidence_{}.csv'.format(self.confidence))
        output_table.to_csv(output_path)

        output_table2.replace(np.nan, 0, inplace=True)
        output_path2 = os.path.join(self.output_path, 'table_reads_confidence_{}_raw_reads.csv'.format(self.confidence))
        output_table2.to_csv(output_path2)
        return

if __name__ == '__main__':
    args = gen_args()

    tax_profiler = tax_profiler(args.confidence)
    tax_profiler.run_kraken()
    tax_profiler.sum_table()
