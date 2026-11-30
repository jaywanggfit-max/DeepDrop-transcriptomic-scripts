Supplementary Figure 23 | Orthogroup-level differential expression

Native SVG export of the Helvetica figure (183 x 161 mm). Tested with R 4.6.0.

Run in R
--------
Extract the entire Figure_S23 folder, preserving its directory structure.
Install the plotting and data preparation dependencies once in R.

    install.packages(c("ggplot2", "patchwork", "scales", "stringr",
                       "svglite", "systemfonts"))

The SVG uses Helvetica Regular, Bold and Oblique. Install all three faces
before plotting. The layout calculations use Arial for text-width estimates.

In Windows RGui, run the following line and select plot.R in the extracted
folder. The script reads the supplied plotting tables and writes
figures/Figure_S23.svg.

    source(file.choose(), chdir = TRUE, encoding = "UTF-8")

To rebuild the three derived tables from the supplied statistics and
annotations, use the same command to select prepare_data.R first, then
repeat it and select plot.R. Alternatively, in a terminal opened in the
Figure_S23 folder, run

    Rscript --vanilla prepare_data.R
    Rscript --vanilla plot.R

To also draw the figure as a PNG, install ragg in R.

    install.packages("ragg")

Then run in the terminal

    Rscript --vanilla plot.R --preview

The preview is written to figures/Figure_S23-preview.png.

Data and scripts
----------------
inputs/volcano_statistics.csv holds the original figure-level edgeR results
for 18,288 strain-orthogroup-contrast records, including log2 fold change
and FDR. The reconstruction starts with these test results.
data/orthogroup_annotations.tsv holds the annotation fields for 2,362
orthogroups. classify.R uses these fields and the Fig. 6i rules to assign
functional modules.
inputs/selected_label_positions.csv contains historical anchors used to
reconstruct the axis limits. inputs/display_name_overrides.csv records the
strain-specific reason for labelling OG0001722 by its orthogroup ID.
prepare_data.R regenerates data/module_assignments.csv, data/volcano_points.csv
and data/selected_labels.csv. It preserves the supplied log2 fold changes
and FDR values. position_labels.R computes text positions. plot.R writes the SVG directly
with svglite, using Helvetica text and native clipping at the panel edges.

Panels and labels
-----------------
Panel a compares droplets with bulk culture at 55 MPa. Panels b and c compare
55 MPa with 0.1 MPa in droplets and bulk culture, respectively. Each panel
contains 6,096 tested records across the four strains. Colour highlights
differentially expressed records (FDR < 0.05 and absolute log2 fold change
> 1) assigned to membrane maintenance, ROS removal, flagellar assembly,
proteostasis, osmoregulation or aerobic respiration. All other records appear
in grey, including translation/ribosome. Panels a, b and c contain 180, 173
and 145 highlighted points, and 21, 23 and 23 text labels, respectively.

Labels are selected within each strain, comparison and highlighted module.
Panel a uses upregulated records for membrane maintenance, ROS removal,
proteostasis and osmoregulation, and downregulated records for flagellar
assembly and aerobic respiration. Panels b and c use either direction.
Within each eligible group, the largest absolute log2 fold change is chosen,
with ties resolved by lower FDR and then orthogroup ID.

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
