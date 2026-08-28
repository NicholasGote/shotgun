import os
import pandas as pd
import glob

HQ_BINS_PATH = 'Bins_HQ'
os.system(f'mkdir {HQ_BINS_PATH}')

sum_df = pd.read_csv('./output_tables/bin_sum.csv',index_col=0)
sum_df.completeness = round(sum_df.completeness,0)
sum_df.contamination = round(sum_df.contamination,0)
sum_df = sum_df[(sum_df.completeness >= 90) & (sum_df.contamination <= 5)]
hq_bins = ['./Bins_all'+'/'+x+'.fa' for x in sum_df.index.tolist()]
for path in hq_bins:
	name = path.split('/')[-1]
	output_path = os.path.join(HQ_BINS_PATH,name)

	os.system(f'cp {path} {output_path}')
