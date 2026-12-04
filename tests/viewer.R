# Run from repository root with the locked Shiny library available.
setwd('viewer')
source('R/viewer.R')
d <- load_viewer_data()
stopifnot(identical(resolve_gene(' nkx2-1 ',rownames(d$expression)),'NKX2-1'),
          is.null(resolve_gene('not-a-real-gene',rownames(d$expression))),
          is.null(resolve_gene('',rownames(d$expression))),
          all(gene_values(d,'NKX2-1')>=1))
for(field in color_fields) stopifnot(length(color_values(d$cells,field)$points)==145)
# Exercise the real app server, including rendering and validation failures.
app <- source('app.R',local=TRUE)$value
shiny::testServer(server, {
  session$setInputs(color='State',gene='nkx2-1')
  stopifnot(identical(gene(),'NKX2-1'),!is.null(output$trajectory),!is.null(output$expression))
  for(g in c('CD47','SOX9','NFIB','FGB','APOA2')) {
    session$setInputs(gene=g)
    stopifnot(!is.null(output$expression))
  }
  for(f in color_fields) { session$setInputs(color=f); stopifnot(!is.null(output$trajectory)) }
  session$setInputs(gene='bad_gene')
  err <- tryCatch({output$expression; NULL},error=function(e)e)
  stopifnot(inherits(err,'shiny.silent.error'))
  session$setInputs(gene='')
  stopifnot(is.null(gene()))
  session$setInputs(gene='NKX2-1',color='State')
  stopifnot(!is.null(output$expression))
})
cat('PASS: real app server renders both plots, all metadata and six paper genes; lower-case, missing and invalid genes handled.\n')
