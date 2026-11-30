Supplementary Figure 18 | Principal component analysis by strain

Requirements
------------
Tested with R 4.6.0. Install the required packages in R if needed:

  install.packages(c("ggplot2", "dplyr", "tidyr", "patchwork", "svglite", "ragg"))
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("edgeR")

Run the figure
--------------
Extract the ZIP in full. In RGui, enter the following command and select
plot.R in the extracted figure folder:

  source(file.choose(), encoding = "UTF-8")

Alternatively, open a terminal in the directory containing plot.R and run:

  Rscript --vanilla plot.R

Inputs and outputs
------------------
data/counts_long_for_pca.csv contains orthogroup-level counts by strain and
sample. data/sample_info.csv provides strain and culture-condition labels.
The script filters low-expression orthogroups, normalizes counts using TMM,
and recomputes PCA for each strain using log2(CPM + 1). The two reference
tables in data/ check the recomputed sample scores and axis percentages.
Results include output/Figure_S18.pdf, the PNG and SVG versions, sample
scores and the percentage of variance explained.

Source
------
DeepDrop manuscript figure scripts and accompanying data.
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
