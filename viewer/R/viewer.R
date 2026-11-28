load_viewer_data <- function(path='data/bu3.rds') {
  d <- readRDS(path)
  if (!identical(d$schema_version, 1L) || nrow(d$cells) != 145L ||
      !identical(colnames(d$expression), d$cells$SampleID) ||
      anyDuplicated(rownames(d$expression)) || any(!is.finite(d$expression)))
    stop('Viewer data is invalid. Restore the validated export.')
  d
}
color_fields <- c('State', 'Pseudotime', 'Nkx_group', 'CellOrigin', 'Mitosis_Group', 'CellType')
state_colors <- c('#F8766D','#C49A00','#53B400','#00C094','#00B6EB','#A58AFF','#FB61D7')
color_values <- function(cells, field) {
  stopifnot(field %in% color_fields)
  z <- cells[[field]]
  if (field == 'Pseudotime') {
    pal <- grDevices::colorRampPalette(c('#5634A8','#16A085','#E5C849'))(100)
    ix <- 1L + floor(99*(z-min(z))/diff(range(z)))
    list(points=pal[ix], labels=format(signif(seq(min(z),max(z),length.out=5),3)),
         colors=pal[round(seq(1,100,length.out=5))])
  } else {
    lev <- sort(unique(as.character(z)))
    pal <- if(field=='State') state_colors else grDevices::hcl.colors(length(lev),'Dark 3')
    list(points=pal[match(z,lev)], labels=lev, colors=pal)
  }
}
resolve_gene <- function(query, genes) {
  if(length(query)!=1L || is.na(query) || !nzchar(trimws(query))) return(NULL)
  hit <- which(toupper(genes) == toupper(trimws(query)))
  if(length(hit)==1L) genes[hit] else NULL
}
gene_values <- function(d, gene) pmax(round(d$expression[gene,]), d$lower_detection_limit)
plot_trajectory <- function(d, field='State') {
  c <- d$cells; co <- color_values(c,field); e <- d$edges
  graphics::par(mar=c(4,4,2,1))
  graphics::plot(c$x,c$y,type='n',xlab='Component 1',ylab='Component 2',main='Saved Monocle trajectory')
  graphics::segments(e$x,e$y,e$xend,e$yend,col='#495057',lwd=1.3)
  graphics::points(c$x,c$y,pch=19,col=co$points,cex=1.1)
  graphics::legend('topleft',legend=co$labels,col=co$colors,pch=19,bty='n',cex=.8)
}
plot_expression <- function(d, gene, field='State') {
  c <- d$cells; co <- color_values(c,field); v <- gene_values(d,gene)
  graphics::par(mar=c(4,4,2,1))
  graphics::plot(c$Pseudotime,v,log='y',pch=19,col=co$points,cex=1.1,
                 xlab='Pseudotime (saved ordering)',ylab='Absolute expression (log scale)',
                 main=gene,ylim=range(c(1,v)))
}
