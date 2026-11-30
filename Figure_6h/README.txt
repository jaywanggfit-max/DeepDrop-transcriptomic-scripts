Figure 6h | KEGG pathway enrichment in Psychrobacter

Inputs
data/enrichment_results.csv contains all 15 supplied pathway results for Psychrobacter. The script ranks the pathways by decreasing GeneRatio and plots the first seven. Ties are resolved by increasing raw P value, then pathway ID. Adjusted P values come from the supplied enrichment results.

data/manuscript_terms.csv lists the seven pathways in the reference manuscript panel. Only the post-plot comparison reads this table.

Dot area shows the orthogroup count. Dot fill shows -log10(BH-adjusted P) on a continuous blue-to-red gradient interpolated in CIELAB by ggplot2. The colour scale starts at zero and ends at the smallest integer greater than or equal to the maximum score across all 15 supplied pathways for this strain. The key has a tick at each integer. Only the endpoints and the integer nearest the midpoint (rounded up) are labelled. Both endpoints appear on the horizontal colour key, with higher scores (red) on the left and zero (blue) on the right. The dots and colour key use the same scale and opacity (0.92). The input and output tables retain the full adjusted P values.

Run with R
Extract the entire ZIP. Keep plot.R and data/ together.
Tested with R 4.6.0. To install the dependencies in R, run

  install.packages(c("ggplot2", "ragg", "scales", "svglite"))

In the R console, run the following line and select plot.R from the extracted folder.

  source(file.choose(), chdir = TRUE, encoding = "UTF-8")

From a terminal opened in the same folder, run

  Rscript --vanilla plot.R

The figure is written to output/Figure_6h.pdf. The same directory contains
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
