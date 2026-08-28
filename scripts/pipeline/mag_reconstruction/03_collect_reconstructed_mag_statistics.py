import os
import pandas as pd

class Bins():
	def __init__(self) -> None:
		self.meta = pd.read_csv('./inputs_adv_ana/JCVI_Metadata_CapeTown_shipment2_FTD_results.csv',index_col=0)
		self.bins_folder = './bins/bins_all_plus_JCVI/'
		self.bins_ann = './inputs_adv_ana/ani_sum.csv'
		self.out_path = './Singe_genome_analysis'
		os.system('mkdir {}'.format(self.out_path))
		self.ann = pd.read_csv(self.bins_ann, index_col=0)

	def gen_species(self, s='Haemophilus influenzae'):
		## Define output
		tax = s.split(' ')
		tax = '_'.join(tax)
		output_path = os.path.join(self.out_path, tax)
		os.system('mkdir {}'.format(output_path))
		output_data_path = os.path.join(output_path, 'data')
		os.system('mkdir {}'.format(output_data_path))
		output_config_path = os.path.join(output_path, 'config.csv')
		##
		ann = self.ann
		ann = ann[(ann.Completeness > 85) & \
			(ann.Contamination < 5) \
				& (ann.ANI_annotation==s)]
		ann = ann[['ANI_annotation', 'Strain']]
		print(ann)

		output_df = pd.DataFrame(columns=['Species', 'Strain', 'Input', 'File 1'])

		sel_genomes = ann.index
		for n, i in enumerate(sel_genomes):
			genome_path = os.path.join(self.bins_folder, i+'.fa')
			os.system('cp {} {}'.format(genome_path, output_data_path))

			row = [s.split(' ')[-1], i.split('_')[0], 'contigs', i+'.fa']
			output_df.loc[n] = row

		## build config
		output_df.to_csv(output_config_path, index=False)
		print(output_df)

		return

if __name__ == '__main__':
	b = Bins()
	b.gen_species()
