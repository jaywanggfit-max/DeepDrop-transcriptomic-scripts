Supplementary Figure 20 | Cross-strain overlap of differentially expressed orthogroups

Requirements
------------
Tested with R 4.6.0. Install the required packages in R if needed:

  install.packages(c("VennDiagram", "svglite", "ragg"))

Run the figure
--------------
Extract the ZIP in full. In RGui, enter the following command and select
plot.R in the extracted figure folder:

  source(file.choose(), encoding = "UTF-8")

Alternatively, open a terminal in the directory containing plot.R and run:

  Rscript --vanilla plot.R

Inputs and outputs
------------------
data/og_membership.csv records membership and direction of differential
expression for each orthogroup in the 55 MPa versus 0.1 MPa droplet
comparison. The script calculates strain and intersection counts from
membership and checks them against data/strain_totals.csv and
data/total_intersections.csv. VennDiagram draws the four-set Venn panel;
its 15 regions show exclusive orthogroup counts.

The script writes the full figure (Figure_S20) and a separate Venn panel
(Figure_S20_Venn) in PDF, SVG and PNG formats to output/, along with the
numerical checks.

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
