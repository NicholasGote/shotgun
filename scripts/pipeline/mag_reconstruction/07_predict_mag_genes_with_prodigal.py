# %%
import glob
import os

PATHS = glob.glob('Bins_HQ/*')

OUTPUT_PATH = 'HQ_genes'
if os.path.exists(OUTPUT_PATH) == False:
	os.mkdir(OUTPUT_PATH)
print(PATHS)
for path in PATHS:
	name = path.split('/')[-1].split('.fa')[0]
	out = os.path.join(OUTPUT_PATH, name)

	cmd = f'prodigal -i {path} -o {out}.genes -a {out}.faa'
	print(cmd)
	os.system(cmd)
