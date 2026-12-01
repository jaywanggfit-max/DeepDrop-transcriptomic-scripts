Supplementary Figure 23 | Orthogroup-level differential expression

Run with R (tested with R 4.6.0)
--------------------------------
Extract the complete figure folder. Install the plotting dependencies once:

    install.packages(c("ggplot2", "patchwork", "scales", "stringr",
                       "svglite", "systemfonts"))

Install Helvetica Regular, Bold and Oblique for the SVG, and Arial for
label positioning. From the figure folder, run:

    Rscript --vanilla plot.R

This writes figures/Figure_S23.svg (183 x 161 mm). For a PNG preview,
install ragg and run Rscript --vanilla plot.R --preview. In Windows RGui,
select a script with source(file.choose(), chdir = TRUE, encoding = "UTF-8").

Rebuild the plotting tables
---------------------------
    Rscript --vanilla prepare_data.R
    Rscript --vanilla plot.R

prepare_data.R uses inputs/volcano_statistics.csv, the orthogroup
annotations in data/, and the label anchors in inputs/. It regenerates
data/module_assignments.csv, data/volcano_points.csv and
data/selected_labels.csv.

Panels and labels
-----------------
Panel a compares droplet and bulk cultures at 55 MPa. Panels b and c
compare 55 and 0.1 MPa in droplet and bulk cultures, respectively.
Coloured points belong to one of the six highlighted modules and meet
both FDR < 0.05 and absolute log2 fold change > 1. Other points are grey.

Within a strain, comparison and eligible module, the label marks the
largest absolute log2 fold change. Ties are resolved by lower FDR and
then orthogroup ID. In panel a, labels are drawn from upregulated records
for membrane maintenance, ROS removal, proteostasis and osmoregulation,
and downregulated records for flagellar assembly and aerobic respiration.
Both directions are eligible in panels b and c.

Source
------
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
