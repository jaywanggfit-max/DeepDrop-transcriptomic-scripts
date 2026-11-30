Supplementary Figure 26 | Flagellar structural orthogroups in droplets at 55 MPa versus 0.1 MPa

Inputs
data/source_data.tsv contains the flagellar response matrix for 22 orthogroups
(OGs) in four strains for 55 MPa droplets versus 0.1 MPa droplets. It includes
OG labels, expression status, log2 fold change, raw P value and FDR.

Display scales
The plotting script uses R grid graphics. Filled circle area reflects
minus log10 of the raw P value. Colour reflects log2 fold
change, saturated at -5 and +5. Dashed circles mark present, non-DE
orthogroups and crosses mark absence. Symbol radii are in millimetres.

Run with R (tested with R 4.6.0)
Extract the complete figure folder. Install the dependencies once in R:
    install.packages(c("scales", "svglite", "ragg"))

In a terminal opened in the figure folder:
    Rscript --vanilla plot.R

In Windows RGui, run the following and select this figure's plot.R:
    source(file.choose(), chdir = TRUE, encoding = "UTF-8")

Outputs
The figures/ folder contains Figure_S26.pdf, Figure_S26.svg and
Figure_S26.png, plus sessionInfo.txt and plotted_values.csv and cell_status_counts.csv.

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
