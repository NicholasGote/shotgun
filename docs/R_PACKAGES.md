# R package installation

In the existing manuscript conda environment:

```bash
conda install -c conda-forge -c bioconda \
  r-data.table r-ggplot2 r-dplyr r-tidyr r-stringr r-forcats r-tibble r-readr \
  r-ggrepel r-vegan r-circlize bioconductor-complexheatmap bioconductor-maaslin2 \
  pandas numpy matplotlib seaborn biopython -y
```

The figure script uses portable `sans` fonts and PDF output without Dingbats,
which avoids the cluster `invalid font type` error.
