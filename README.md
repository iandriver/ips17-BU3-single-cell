## Rebuilt viewer preview

A lightweight Shiny viewer is available in `viewer/app.R` on
`codex/bu3-shiny-viewer`. It preserves the saved 145-cell trajectory and expression;
legacy Monocle is not loaded at runtime.

[Open the separate Connect Cloud preview](https://01a23c64-8e5f-c196-1c63-8d0e8456c795.share.connect.posit.cloud/)

The hosted preview was tested on December 3, 2026. The original app URL remains
unchanged; this is a separate review deployment.
See [launch, export and validation](docs/VIEWER.md) and
[preview deployment and original-app preservation](docs/DEPLOY.md).

The analysis instructions below are retained for the published analysis. Launch the
viewer using the guide above; rerunning the analysis is unnecessary for viewing it.

# Single Cell data for "Prospective isolation and single cell profiling of NKX2-1+/CD47+ human lung progenitors derived from pluripotent stem cells"
------
The data and associated scripts that were used to create the single cell figures
in the paper "Prospective isolation and single cell profiling of NKX2-1+/CD47+
human lung progenitors derived from pluripotent stem cells"

Interactive version of the monocle data can be found here: https://iandriver.shinyapps.io/ips17-bu3_single_cell_data/

Instructions
-----
Clone or download this repository and move working directory there:

```bash
    git clone https://github.com/iandriver/ips17-BU3-single-cell.git
    cd ips17-BU3-single-cell
```
or if working in RStudio:
```R
    setwd('path_to/ips17-BU3-single-cell')
```
Then run the script "monocle2_ips17_BU3.R".

```bash
    Rscript monocle2_ips17_BU3.R
```
or run in in RStudio.

This will rerun the analysis, but the pseudotime ordering is non-dimensional, so the resulting monocle object may be reversed. Rerun these two commands to flip the trajectory until it is correct:

```R
    ips17_BU3_data <- reduceDimension(ips17_BU3_data, max_components=3)
    ips17_BU3_data <- orderCells(ips17_BU3_data, reverse=TRUE)
```
Or simply load the existing monocle CellDataSet:

```R
    ips17_BU3_data <- readRDS('kmeans2_new_allgene200.RDS')
```
This can then be used for any plotting or analysis.
Simple interactive plotting of this data can also be found here: https://iandriver.shinyapps.io/ips17-bu3_single_cell_data/
