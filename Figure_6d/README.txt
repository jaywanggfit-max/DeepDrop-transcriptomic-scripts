Figure 6d | Cross-strain principal component analysis

Inputs
The four data/*_gene_counts.tsv tables contain gene-level counts by sample. data/orthogroup_gene_members.csv gives the 634-OG feature set and its gene mapping; data/sample_metadata.csv identifies the 61 samples. The script aggregates counts by OG, applies TMM normalization and calculates principal components from log-CPM values. data/reference_pca_scores.csv provides the reference axis orientations and coordinates for checking the calculated scores.

Run with R
Extract the entire ZIP. Keep plot.R and data/ together.
Tested with R 4.6.0. To install the dependencies in R, run

  install.packages(c("ggplot2", "ragg", "svglite"))
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("edgeR")

In the R console, run the following line and select plot.R from the extracted folder.

  source(file.choose(), chdir = TRUE, encoding = "UTF-8")

From a terminal opened in the same folder, run

  Rscript --vanilla plot.R

The figure is written to output/Figure_6d.pdf. The same directory contains
the other figure formats and the tables produced by the script.

Original code and data
https://github.com/jaywanggfit-max/DeepDrop-transcriptomic-scripts

MIT License

Copyright (c) 2026 jaywanggfit-max

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
