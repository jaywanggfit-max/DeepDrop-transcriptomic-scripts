Supplementary Figure 22 | GO biological process enrichment in two droplet contrasts

Inputs
data/go_enrichment.csv contains the precomputed GeneRatio, number of distinct
orthogroups (OGs) per GO biological process, adjusted P value and term labels
for 15 terms in each of two contrasts. Columns geneID, term_size,
input_OG_number, universe_OG_number and pvalue come from the GO worksheet of
the study source-data workbook (data.xlsx). The script checks the unique OG
members, GeneRatio and one-sided hypergeometric P values. The complete set of
tested GO terms is needed to recompute the supplied adjusted P values.

Terms are ordered by decreasing GeneRatio, then increasing adjusted P value
and GO ID. In plotted_values.csv, display_rank is the plotted order in each
panel; plot_rank is the rank in the input table.

Run with R (tested with R 4.6.0)
Extract the complete figure folder. Install the dependencies once in R:
    install.packages(c("ggplot2", "patchwork", "scales", "svglite", "ragg"))

In a terminal opened in the figure folder:
    Rscript --vanilla plot.R

In Windows RGui, run the following and select this figure's plot.R:
    source(file.choose(), chdir = TRUE, encoding = "UTF-8")

Outputs
The figures/ folder contains Figure_S22.pdf, Figure_S22.svg and
Figure_S22.png, plus sessionInfo.txt and plotted_values.csv.

Source
DeepDrop transcriptomic scripts by jaywanggfit-max
https://github.com/jaywanggfit-max/DeepDrop-transcriptomic-scripts
This figure bundle includes the manuscript-specific plotting revisions.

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
