# Run from root. Optional private reference path is never copied into viewer/.
args <- commandArgs(trailingOnly=TRUE)
library(Matrix)
x <- readRDS('kmeans2_new_allgene200.RDS'); d <- readRDS('viewer/data/bu3.rds')
p <- attr(attr(x,'phenoData'),'data')
stopifnot(identical(d$expression,as.matrix(attr(x,'assayData')$exprs)),
          identical(d$cells$Pseudotime,p$Pseudotime),
          identical(d$cells$x,as.numeric(attr(x,'reducedDimS')[1,])),
          identical(d$cells$y,as.numeric(attr(x,'reducedDimS')[2,])))
cat('PASS: all expression values, cell coordinates and pseudotimes equal the public saved object exactly.\n')
stopifnot(identical(as.integer(table(d$cells$State)),c(24L,8L,10L,57L,21L,13L,12L)),
          identical(as.integer(table(d$cells$CellOrigin)),c(80L,65L)))
# Independent connectivity check: the stored 144 edges must span all 145 nodes.
seen <- d$edges$source[1]
repeat {
  more <- unique(c(seen,d$edges$target[d$edges$source %in% seen],d$edges$source[d$edges$target %in% seen]))
  if(length(more)==length(seen)) break
  seen <- more
}
stopifnot(length(seen)==145, nrow(d$edges)==144,
          all(c(d$edges$source,d$edges$target) %in% d$cells$SampleID))
cat('PASS: target cohort counts; stored graph is a connected 145-node tree.\n')
if(length(args)) {
  ref <- read.delim(args[1],row.names=1,check.names=FALSE)
  stopifnot(nrow(ref)==145,!anyDuplicated(ref$SampleID),setequal(ref$SampleID,d$cells$SampleID))
  ref <- ref[match(d$cells$SampleID,ref$SampleID),]
  delta <- max(abs(ref$Pseudotime-d$cells$Pseudotime))
  stopifnot(identical(as.character(ref$State),as.character(d$cells$State)),
            identical(as.character(ref$CellOrigin),as.character(d$cells$CellOrigin)),delta < 1e-12)
  cat(sprintf('PASS: private archived reference: 145/145 SampleIDs, states and origins match; max pseudotime difference %.17g (tolerance 1e-12).\n',delta))
} else cat('NOT CHECKED: private archived reference (supply its local path).\n')
