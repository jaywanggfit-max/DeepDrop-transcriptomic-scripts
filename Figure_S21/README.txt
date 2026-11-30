Supplementary Figure 21 | KEGG enrichment in two droplet comparisons

Requirements
------------
Tested with R 4.6.0. Install the required packages in R if needed:

  install.packages(c("ggplot2", "dplyr", "patchwork", "scales", "svglite", "ragg"))

Run the figure
--------------
Extract the ZIP in full. In RGui, enter the following command and select
plot.R in the extracted figure folder:

  source(file.choose(), encoding = "UTF-8")

Alternatively, open a terminal in the directory containing plot.R and run:

  Rscript --vanilla plot.R

Inputs and outputs
------------------
data/kegg_dotplot_latest_raw.tsv contains the previously calculated KEGG
enrichment results for both contrasts. Each row gives the pathway, its
member OG IDs, Count, GeneRatio, and raw and adjusted P values. Each OG is
counted once per pathway within a contrast. The script plots 15 terms per
contrast and verifies Count against the number of distinct member OG IDs.
The horizontal position maps GeneRatio, dot size maps Count, and the colour
scale spans the observed -log10(adjusted P) range within each panel.
Results include output/Figure_S21.pdf, the PNG and SVG versions, and the
plotted table. The enrichment statistics are taken from the supplied TSV.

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
