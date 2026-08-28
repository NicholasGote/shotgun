import os
import re
import pandas as pd
import numpy as np
import shutil
import argparse

def gen_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--confidence', '-c', required=True)
    args = parser.parse_args()
    return args

class  tax_profiler():
    def __init__(self, confidence):
        self.qc_path = 'QC'
        self.fq_path = 'fastq'
        self.assembly_path = 'Assembly'
        self.output_path = 'kraken2_contigs_confidence_{}'.format(confidence)
        self.samples = os.listdir(self.assembly_path)
        self.confidence = confidence
        self.db_name = 'Kraken2_new'

        if os.path.exists(self.qc_path) == False:
            os.mkdir(self.qc_path)
        if os.path.exists(self.output_path) == False:
            os.mkdir(self.output_path)

    def rm_mk(self, path):
        if os.path.exists(path):
            shutil.rmtree(path)
        os.mkdir(path)
        return

## run fastqc
    def run_kraken(self):
      for i in self.samples:
        print('Processing {} Kraken2'.format(i))

        contigs = os.path.join(self.assembly_path, i, 'final_assembly.fasta')

        sample_path = os.path.join(self.output_path, i)
        report_i = os.path.join(sample_path, 'kraken2.report')
        std_output_i = os.path.join(sample_path, 'kraken2.out')
        if os.path.exists(report_i) and os.path.exists(std_output_i):
            continue
        else:
            self.rm_mk(sample_path)

        cmd = 'kraken2 --db /data/ref_db/ref/{} \
            --threads 16 --use-names --report {} --output {} --confidence {} {}'\
                .format(self.db_name, report_i, std_output_i, self.confidence, contigs)
        os.system(cmd)
      return

    def run_remap(self):
        for i in self.samples:
            print('Processing {} bwa'.format(i))

            contigs = os.path.join(self.assembly_path, i, 'final_assembly.fasta')
            os.system('bwa index {}'.format(contigs))

            bwa_out_path = os.path.join(self.assembly_path, i, 'bwa')
            r1 = os.path.join(self.qc_path, i, i+'_1.fastq')
            r2 = os.path.join(self.qc_path, i, i+'_2.fastq')
            sam_out = os.path.join(bwa_out_path, 'bwa.sam')
            coverage_out = os.path.join(bwa_out_path, 'coverage.txt')

            if os.path.exists(coverage_out):
                continue
            else:
                self.rm_mk(bwa_output_path)
            # bwa process
            os.system('bwa mem -t 32 {} {} {} -o {}'.\
                format(contigs, r1, r2, sam_out))
            os.system('pileup.sh in={} out={}'.format(sam_out, coverage_out))
        return

    def cal_abund(self):
        output = pd.DataFrame()
        for i in self.samples:

            wd = os.path.join(self.output_path, i)
            k2_out = os.path.join(wd, 'kraken2.out')
            try:
                k2_df = self.filter(k2_out)
            except:
                continue
            k2_df.index = k2_df[1]
            k2_df.drop(columns=[0,1], inplace=True)

            depth_path = os.path.join(self.assembly_path, i, 'bwa', 'coverage.txt')
            depth_df = pd.read_csv(depth_path, sep='\t', index_col=0)
            depth_df = depth_df['Avg_fold']

            df = pd.concat([k2_df, depth_df], axis=1)
            df.columns = ['Species', i]
            df.dropna(inplace=True)
            df = df.groupby('Species').sum()

            ser = df[i]
            output = pd.concat([output, df], axis=1)

        output.fillna(0., inplace=True)
        output.to_csv(os.path.join(self.output_path, 'table_contigs_confidence_{}.csv'.format(self.confidence)))
        return

    def filter(self, inp):
        df = pd.read_csv(inp, sep='\t', header=None)
        df = df[~df[2].str.startswith('Homo sapiens')]
        df = df[~df[2].str.startswith('cellular organisms')]
        df = df[~df[2].str.startswith('root')]
        df = df[~df[2].str.startswith('unclassified')]
        df = df[df[0] == 'C']
        df = df[[0,1,2]]
        df[2] = [x.split('(')[0] for x in df[2]]

        for i in df.index:
            ser = df.loc[i]
            if len(ser[2].strip().split(' ')) == 1:
                df.drop(index=i, inplace=True)

        lst = [x.split(' ') for x in df[2]]
        lst = [' '.join([x[0], x[1]]) for x in lst]
        df[2] = lst

        return df

    def draw_heatmap(self, input_path):
        df = pd.read_csv(input_path, index_col=0)
        df = df[df.index.str.startswith('Neisseria')]
        #df = df.apply(np.sum, axis=1)
        df = df.loc['Neisseria gonorrhoeae']
        df = df[df!=0]
        print(df)

        return



if __name__ == '__main__':
    args = gen_args()

    tax_pro = tax_profiler(confidence = args.confidence)
    tax_pro.run_kraken()
    #tax_pro.run_remap()
    tax_pro.cal_abund()
    tax_pro.draw_heatmap('output_tables/contigs_species_k2.csv')