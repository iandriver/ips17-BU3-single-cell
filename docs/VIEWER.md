# Reproducible viewer

The original analysis scripts and saved objects are unchanged. The viewer reads only
`viewer/data/bu3.rds`, a base-R export of the public `kmeans2_new_allgene200.RDS`.
It does not run Monocle, dimension reduction, cell ordering, normalization or fitting.
The app contains no private reference or original deployment archive.

## Launch

Use R 4.6.0. From the repository root:

```r
install.packages('renv', repos='https://cloud.r-project.org') # tested with renv 1.3.1
renv::restore(project='viewer', prompt=FALSE)
.libPaths(c(renv::paths$library(project='viewer'), .libPaths()))
shiny::runApp('viewer')
```

The primary file for hosting is `viewer/app.R`. The runtime lockfile is
`viewer/renv.lock` (Shiny 1.15.0 and all 30 transitive dependencies, R 4.6.0).
Only `viewer/` is needed for deployment. No credentials or network data downloads
are required at runtime. `viewer/data/cells.tsv` is an inspectable public export.

## Re-export and validate

Use R 4.6.0 with Matrix 1.7-5. The exporter asserts both versions and the source
SHA-256 before extracting serialized attributes. The old igraph layout is decoded
only for this exact source hash, then reduced to an ordinary edge table. Neither
Monocle nor Biobase is required. The serving process needs neither Matrix nor igraph.

```sh
Rscript scripts/export_data.R
Rscript scripts/validate_export.R
# Optional local private reference, kept OUTSIDE the checkout:
Rscript scripts/validate_export.R /absolute/private/path/reference.tsv
Rscript tests/viewer.R # after activating the locked library
```

The exporter preserves all 12,837 × 145 expression values, reducedDimS coordinates,
reducedDimK graph positions and 144 saved edges. It converts metadata factors to
strings without changing labels. Pseudotime is copied as a double without reversal.
The target is the 145-cell Monocle cohort, not the 153-cell earlier heatmap.

Expression points match `plot_genes_in_pseudotime(..., relative_expr=FALSE)` in
the paper script: round the stored expression and floor values at 1, then plot on a
logarithmic axis. The viewer intentionally shows points without fitted curves.
The original plotting scripts also fit a negative-binomial spline through Monocle;
those fitted expectations are not claimed to be reproduced here. Gene search is
case-insensitive and server-side; the selector returns only existing gene symbols.
Pseudotime is not chronological time, and CellType is the saved annotation.

## Validation on 2026-11-28

- Exact public-object equality for every expression value, both cell coordinates,
  and pseudotime; connected stored graph with 145 nodes and 144 edges.
- Private archived cell table: all 145 SampleIDs, states and origins agree after
  joining by SampleID. 80 BU3 / 65 ips17; states 1–7: 24, 8, 10, 57, 21, 13, 12.
  Maximum pseudotime difference: 4.9737991503207013e-14 (tolerance 1e-12).
- `shiny::testServer` exercised the actual server: both plot outputs, six metadata
  choices, all six Figure 6 genes, lowercase matching, invalid/empty selection,
  and recovery. The test was repeated using a fresh lockfile-restored library.
- Chrome at `http://127.0.0.1:3839/`: fresh process launch and restart rendered both
  plots. Typing `cd47` returned CD47 and changed the expression panel. An unmatched
  query cleared expression and showed the validation message. Reload recovered.
- Visual comparison with [Figure 6E–F](https://www.jci.org/articles/view/89950/figure/6):
  the left-to-right trajectory, upward right branch and downward right branch agree.
  NKX2-1, CD47, SOX9, NFIB, FGB and APOA2 scatter distributions qualitatively agree.
  This is not a pixel-level or fitted-curve parity claim.

Local R was 4.6.0 on macOS arm64. CRAN's binary Shiny reported it was built under
R 4.6.1; installation, fresh restore and the tests passed. Linux/Connect Cloud
installation and initial hosted startup were subsequently verified on December 3
(see below). The original public BU3 app also loaded and rendered its
trajectory, NKX2-1 state jitter and pseudotime plots; orientation agreed. Its complete
UI, fitted curves and other genes were not exhaustively compared.

## Original bundle preservation (2026-12-03)

The dashboard identified application 150795 and the exact original BU3 URL. The
downloaded archive was inspected without running its code, then preserved with
owner-only permissions outside Git. Its app.R loads kmeans2_new_allgene200.RDS;
that object's SHA-256 exactly matches the public source pinned by the exporter.
The archive contains the original deployment dependencies (R 3.3.2, Monocle 2.2.0,
Shiny 1.0.0). These legacy dependencies are not used by the rebuilt viewer.

The original app calls the default relative-expression pseudotime view. This
viewer follows the paper script's explicit absolute-expression setting instead.
Together with omitted fitted curves and the original app's additional jitter
plot, this is a documented difference from the original UI, not full app parity.

## Hosted verification (2026-12-03)

[Separate preview](https://01a23c64-8e5f-c196-1c63-8d0e8456c795.share.connect.posit.cloud/)
from commit `d8ee471bd13cd25cb59fcd64fe7120568cd2df13` passed these browser checks:

- Both plots rendered on first hosted startup and after closing/reopening the
  standalone page. The build log confirms a fresh R worker reached listening
  state in approximately one second. A forced container suspension/resume was
  not tested.
- All six paper genes rendered via lowercase symbol search: NKX2-1, CD47, SOX9,
  NFIB, FGB and APOA2.
- All six metadata selections updated coloring; the Cell type legend and both
  plots visibly changed. An unmatched query cleared expression and showed a
  validation message; selecting nkx2-1 recovered the plot.
- Clicking a trajectory point displayed ips17_C27, state 1, pseudotime 0.45452,
  ips17 origin, High NKX2-1 Cells and Non_mitotic.
- The public entry point returned HTTP 200 without authentication.
- Connect Cloud history confirms R 4.6.0, Shiny 1.15.0 and all 31 locked packages,
  with the expected /cloud/project/viewer working directory. Build logs showed
  successful startup without errors.

The preview remains separate from the original URL. Fitted curves and full
original-UI parity are still not claimed.
