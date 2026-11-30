Figure 6j | Shared orthogroup responses by strain and functional module

Inputs
data/source_data.tsv contains the plotted response matrix for 55 MPa droplets versus 55 MPa bulk culture. data/shared_OG_scope_from_strict_extended.tsv defines the shared orthogroups; data/strict_extended_module_strain_event_source_data.tsv contains the strain-level module assignments used to check which OGs enter the figure.

Run with R
Extract the entire ZIP. Keep plot.R and data/ together.
Tested with R 4.6.0. To install the dependencies in R, run

  install.packages(c("dplyr", "ggplot2", "patchwork", "scales", "svglite"))

In the R console, run the following line and select plot.R from the extracted folder.

  source(file.choose(), chdir = TRUE, encoding = "UTF-8")

From a terminal opened in the same folder, run

  Rscript --vanilla plot.R

The figure is written to results/Figure_6j.pdf. The same directory contains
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
