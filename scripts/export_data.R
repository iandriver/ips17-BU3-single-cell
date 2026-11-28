# Serialization-only extraction. Run from the repository root in R 4.6.0 / Matrix 1.7-5.
# No CellDataSet class registration, Monocle algorithms, or graph inference is used.
stopifnot(getRversion() == '4.6.0', packageVersion('Matrix') == package_version('1.7-5'))
library(Matrix)
source_file <- 'kmeans2_new_allgene200.RDS'
expected <- 'f7f0f3fe86dc32d8d4819c783dc4227713dcfd02143796d5ac208f93331753f6'
actual <- strsplit(system2('shasum', c('-a', '256', source_file), stdout=TRUE), ' ')[[1]][1]
stopifnot(identical(actual, expected))
x <- readRDS(source_file)
cells <- attr(attr(x, 'phenoData'), 'data')
cells[] <- lapply(cells, function(z) if (is.factor(z)) as.character(z) else z)
expression <- as.matrix(attr(x, 'assayData')$exprs)
coords <- attr(x, 'reducedDimS')
nodes <- attr(x, 'reducedDimK')
# This SHA-pinned file contains the old 10-element igraph serialization:
# elements 3/4 are zero-based edge endpoints; 9[[3]]$name holds vertex names.
graph <- unclass(attr(x, 'minSpanningTree'))
stopifnot(length(graph) == 10L, graph[[1]] == 145, identical(graph[[2]], FALSE))
ids <- graph[[9]][[3]]$name
stopifnot(identical(colnames(nodes), ids), length(graph[[3]]) == 144,
          length(graph[[4]]) == 144, all(c(graph[[3]], graph[[4]]) %in% 0:144))
a <- graph[[3]] + 1L; b <- graph[[4]] + 1L
edges <- data.frame(source=ids[a], target=ids[b], x=nodes[1,a], y=nodes[2,a],
                    xend=nodes[1,b], yend=nodes[2,b])
stopifnot(nrow(cells) == 145, identical(cells$SampleID, rownames(cells)),
          identical(colnames(expression), cells$SampleID),
          identical(colnames(coords), cells$SampleID),
          identical(as.integer(table(cells$State)), c(24L,8L,10L,57L,21L,13L,12L)),
          identical(as.integer(table(cells$CellOrigin)), c(80L,65L)),
          all(is.finite(expression)), all(expression >= 0))
cells$x <- as.numeric(coords[1,]); cells$y <- as.numeric(coords[2,])
# Plain base-R objects only; serving never loads Matrix or legacy classes.
bundle <- list(schema_version=1L, cells=cells, edges=edges, expression=expression,
               lower_detection_limit=attr(x,'lowerDetectionLimit'),
               provenance=list(source=source_file, sha256=expected, R='4.6.0', Matrix='1.7-5'))
saveRDS(bundle, 'viewer/data/bu3.rds', version=3, compress='xz')
write.table(cells, 'viewer/data/cells.tsv', sep='\t', quote=TRUE, row.names=FALSE)
cat('Exported', nrow(cells), 'cells,', nrow(expression), 'genes,', nrow(edges), 'stored graph edges\n')
