library(shiny)
source('R/viewer.R', local=TRUE)
d <- load_viewer_data()
genes <- sort(rownames(d$expression))
ui <- fluidPage(
  tags$head(tags$style(HTML('
    body {background:#f5f7fa;color:#243447;font-family:system-ui,sans-serif;}
    .container-fluid {max-width:1500px;margin:auto;padding:24px;}
    .well {background:white;border:1px solid #dbe3eb;border-radius:12px;}
    h1 {font-size:30px;font-weight:700;} h3 {font-size:21px;}
    .shiny-plot-output {background:white;border-radius:12px;}
    .note {color:#536577;line-height:1.6;} a {color:#126b8e;}
  '))),
  titlePanel('Human lung progenitors · single-cell viewer'),
  p(class='note','145 cells · 80 BU3 / 65 ips17 · 12,837 genes. Explore the saved analysis from Hawkins et al., JCI (2017).'),
  sidebarLayout(
    sidebarPanel(width=3,
      selectInput('color','Color cells by',choices=setNames(color_fields,
        c('Monocle state','Pseudotime','NKX2-1 group','Genetic background','Mitosis group','Cell type'))),
      selectizeInput('gene','Find a gene',choices=NULL,selected=NULL,
        options=list(placeholder='Type a gene, e.g. nkx2-1',create=FALSE,maxOptions=100)),
      helpText('Gene search ignores case. Select a matching gene to update expression.'),
      uiOutput('gene_status'),
      hr(),
      p(class='note','Coordinates, states and pseudotime come directly from the saved 145-cell object. Pseudotime is an inferred ordering, not elapsed time.'),
      p(class='note','Expression points follow the paper script: rounded stored expression, floor of 1, logarithmic axis. No new trend is fitted.'),
      a('Paper · Figure 6',href='https://www.jci.org/articles/view/89950/figure/6',target='_blank',rel='noopener'),br(),
      a('Public source and reproducibility',href='https://github.com/iandriver/ips17-BU3-single-cell',target='_blank',rel='noopener')
    ),
    mainPanel(width=9,
      fluidRow(column(6,h3('Trajectory'),plotOutput('trajectory',height='460px',click='cell_click')),
               column(6,h3('Expression by pseudotime'),plotOutput('expression',height='460px'))),
      p(class='note','Click a trajectory point to inspect its metadata. Both plots include all 145 cells.'),
      tableOutput('selected_cell')
    )
  )
)
server <- function(input,output,session) {
  updateSelectizeInput(session,'gene',choices=genes,selected='NKX2-1',server=TRUE)
  gene <- reactive(resolve_gene(input$gene,genes))
  field <- reactive({ req(input$color %in% color_fields); input$color })
  output$gene_status <- renderUI({
    g <- gene()
    if(is.null(g)) p(role='status','Choose a gene from the search results.')
    else p(role='status',paste(g,'·',sum(d$expression[g,]>0),'of 145 cells with stored expression > 0'))
  })
  output$trajectory <- renderPlot(plot_trajectory(d,field()),res=110,
    alt='Saved Monocle trajectory of 145 cells, colored by the selected metadata.')
  output$expression <- renderPlot({
    validate(need(!is.null(gene()),'Choose a valid gene from the search results.'))
    plot_expression(d,gene(),field())
  },res=110,alt=reactive(paste('Expression by saved pseudotime for',gene())))
  output$selected_cell <- renderTable({
    req(input$cell_click)
    nearPoints(d$cells,input$cell_click,xvar='x',yvar='y',maxpoints=1,
               threshold=20)[,c('SampleID','State','Pseudotime','CellOrigin','Nkx_group','Mitosis_Group')]
  },digits=5)
}
shinyApp(ui,server)
