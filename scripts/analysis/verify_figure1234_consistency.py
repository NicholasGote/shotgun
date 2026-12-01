#!/usr/bin/env python3
"""Independently compare Figure 1/3 exports with the final species matrix."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--project-root', type=Path, default=Path.cwd())
args = parser.parse_args()
root = args.project_root
out = root / 'results_LRTI136/final_manuscript_figures'
x = pd.read_csv(root / 'data/interim/table_reads_confidence_0.5_relab_filtered.csv', index_col=0)
m = pd.read_csv(root / 'results_LRTI136/metadata/analysis_metadata_LRTI136.csv', index_col=0)
m.index = m.index.astype(str)
assert len(m) == 136 and m.index.is_unique and x.columns.is_unique
assert set(x.columns) == set(m.index)
assert np.isfinite(x.to_numpy()).all() and (x >= 0).all().all()
np.testing.assert_allclose(x.sum(), 1, atol=1e-10)
for panel, name in [('1a', 'top_abundant_species'), ('1b', 'top_prevalent_species')]:
    d = pd.read_csv(out / f'Figure_{panel}_LRTI136_{name}_data.csv')
    assert len(d) == 30 and d.species.is_unique
    v = x.loc[d.species]
    np.testing.assert_allclose(d.mean_percent, v.mean(axis=1) * 100)
    np.testing.assert_allclose(d.prevalence_percent, (v >= .001).mean(axis=1) * 100)
    np.testing.assert_array_equal(d.detected_samples, (v >= .001).sum(axis=1))
    print(panel, 'abundance and prevalence match source matrix')
m['Age_group'] = pd.cut(m.age_at_spec_coll_days, [0, 180, 365, np.inf], right=False,
                         labels=['0-6M', '7-12M', '>12M'])
for panel, group, name in [('3a', 'Age_group', 'age'), ('3b', 'Hospitalization', 'hospitalization')]:
    d = pd.read_csv(out / f'Figure_{panel}_LRTI136_species_composition_by_{name}_data.tsv', sep='\t')
    for g, part in d.groupby('group_value'):
        avg = x.loc[:, m.index[m[group] == g]].mean(axis=1) * 100
        shown = part.loc[part.species_plot != 'Others', 'species_plot']
        assert len(shown) == 10
        assert set(shown) == set(avg.nlargest(10).index)
        for row in part.itertuples():
            expected = avg.drop(shown).sum() if row.species_plot == 'Others' else avg[row.species_plot]
            np.testing.assert_allclose(row.mean_percent, expected, atol=1e-9)
        np.testing.assert_allclose(part.mean_percent.sum(), 100)
        print(panel, g, 'all segments match; Others =', round(avg.drop(shown).sum(), 6))
for name, term in [('hospitalization_adjusted_for_age', 'Hospitalization'),
                   ('age_group_adjusted_for_hospitalization', 'Age_group')]:
    d = pd.read_csv(root / f'results_LRTI136/species/diversity/permanova_{name}.tsv', sep='\t', index_col=0)
    assert term in d.index and 'Model' not in d.index
    print('Marginal PERMANOVA:', term, 'P =', d.loc[term, 'Pr(>F)'])
print('PASS: Figure 1/3 numerical exports and Figure 4 term-level output structure.')
