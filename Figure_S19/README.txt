Supplementary Figure 19 | Orthogroup expression heatmap

Requirements
------------
Tested with R 4.6.0. Install the required packages in R if needed:

  install.packages(c("circlize", "ragg", "svglite"))

For the count-based run only:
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
The default run plots the archived Z-scores in data/heatmap_matrix.csv.
To rebuild the matrix from the four gene count tables, run this command
from the directory containing plot.R:

  Rscript --vanilla plot.R --from-counts

This option calls rebuild_matrix.R, which uses the counts and gene-to-OG
mapping in data/counts/. Within each strain it sums gene counts by OG,
filters low-expression OGs, applies TMM and computes log2(CPM + 1).
Each OG is standardized across 61 samples; all 99,308 Z-scores are checked
against the archived matrix.

The 1,628 displayed OGs were differentially expressed in at least one
strain in the 55 MPa droplet versus 55 MPa bulk comparison or the 55 MPa
versus 0.1 MPa droplet comparison. data/row_metadata.csv records the
differential-expression evidence and annotations for this selection.
data/sample_annotation.csv identifies samples and conditions. The two
display-order tables preserve the manuscript positions; OG positions were
recovered by matching archived colour profiles to the expression matrix.
The four OG blocks contain 532, 348, 309 and 439 OGs. Each row is a sample
and each column is an OG. The sample tree is recalculated for each strain.

Results include output/Figure_S19.pdf, Figure_S19.svg and
Figure_S19_preview.png. The count-based run also writes the reconstructed
matrix and validation tables to output/.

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
