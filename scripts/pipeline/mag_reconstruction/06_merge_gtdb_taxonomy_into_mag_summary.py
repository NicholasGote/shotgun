# %%
import pandas as pd

sum_df = pd.read_csv('./output_tables/bin_sum.csv',index_col=0)
tax_df = pd.read_csv('./Bins_all_tax_gtdbtk/gtdbtk.bac120.summary.tsv',sep='\t',index_col=0)

sum_df.sort_index(inplace=True)
tax_df.sort_index(inplace=True)

assert sum_df.index.tolist() == tax_df.index.tolist()

tax_df.classification = [x.split('s__')[-1] if x.split('s__')[-1] != '' else x.split('g__')[-1] for x in tax_df.classification]
sum_df['gtdbtk_tax'] = tax_df.classification
sum_df['fastani_ani'] = tax_df.fastani_ani
sum_df.sort_values(['completeness'],inplace=True, ascending=False)
sum_df.to_csv('./output_tables/bin_sum_tax.csv')
print(tax_df)
print(sum_df)