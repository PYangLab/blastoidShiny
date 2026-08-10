# Blastoid benchmarking app - Shiny UI and server. Run with shiny::runApp('app_v3.R').

library(shiny)
library(shinyjs)
library(shinycssloaders)
library(ggplot2)
library(ggpubr)
library(grid)
library(gridExtra)
source("helper.R")

ui <- fluidPage(
  useShinyjs(),
  titlePanel("Evaluation of human blastoids to model early human development"),
  tags$style(
    "
    .img-container { 
      width: 100%; 
      height: auto; 
      margin: 0 auto; 
      display: block;
    }
    .img-container img { 
      max-width: 200%;
      height: auto;
    }
    .fixed-bottom {
        position: fixed;
        bottom: 0;
        width: 100%;
        background-color: white;
        border-top: 1px solid #ddd;
        padding: 10px;
        z-index: 0;
      }
    "
    ),
  sidebarLayout(
    sidebarPanel(
      p("Please upload a SingleCellExperiment object with `major_label` and `minor_label` in metadata."),
                 fileInput("BROWSE", "Please upload the file"),
                 checkboxInput("checkbox", "Use example for illustration"),
                 actionButton("perform_analysis", label = "RUN ANALYSIS"),
      p("Please run the analysis before go to results tabs"),
      ),
    mainPanel(
      tabsetPanel(type = "tabs",
                  tabPanel("Overview", 
                           fluidRow(
                             column(2),
                             column(8,img(src = "framework.jpeg", width="100%" ))
                             
                           ),
                           fluidRow(
                             column(12, p("
                                         Recent generation of stem cell-derived blastoids that recapitulate the architecture and cellular constitution of the human blastocyst offers an experimental model for the elucidation of the biology of early human development. To evaluate the fidelity of the blastoids for modelling human blastocysts, we first established a reference map of cell identity and lineage differentiation of the human blastocysts through the integration and curation of single-cell transcriptome data of ex vivo blastocysts profiled at a range of developmental timepoints in culture. We next use this reference map to assess the coverage and the authenticity of cell lineages and the progression of lineage differentiation of various blastoid models generated with different cellular sources and protocols. This reference map generated from this study enables the benchmarking of blastoids that may guide the optimization of the protocol for the generation of high-fidelity blastoid models that faithfully recapitulate the natural human blastocyst. 
"))
                           )
                  ),
                  
                  tabPanel("Cell confidence", 
                           p("Proportion of high confidence cells"),
                           fluidRow(
                             column(12,plotOutput("High_confidence"))
                           )),
                  tabPanel("Lineage composition", 
                           p("Lineage contribution"),
                           fluidRow(
                             column(12, plotOutput("Lineage_contribution"))
                           )),
                  tabPanel("Between-lineage structure", 
                           p("Similarity analysis of lineage-tolineage structure"),
                           fluidRow(
                             column(12, plotOutput("Similarity"))
                             )),
                  tabPanel("Non-human primate embryos comparison",
                           p("Similarity against non-human primate embryos"),
                           plotOutput("Primate", width = "100%")
                           ),
                  tabPanel("Overall Result",
                           p("Benchmark of blastoid protocols"),
                           fluidRow(
                             column(12, plotOutput("Overall"))
                           ))
                  ),
      
      
      
      
    )),
  div(
    class = "fixed-bottom",
    fluidRow(
      column(
        width = 12,
        HTML(paste0("We welcome any feedback and suggestions! Please contact us at ",
                    "<a href='mailto:h.huang@sydney.edu.au'>h.huang@sydney.edu.au</a>",
                    " or ",
                    "<a href='mailto:slong@cmri.org.au'>slong@cmri.org.au.</a>",
                    "<br>",
                    "If you would like to read more about our work, please refer to our ",
                    "<a href='http://www.google.com'>paper</a>.")))
    ))
)

server <- function(input, output, session){
  
  
  input_data <- reactive({
    if (input$checkbox){
      blastoid_subset
      
    } else if (!is.null(input$BROWSE)) {
      readRDS(input$BROWSE$datapath)
    } else {
      NULL
    }
  })
  
  
  
  
  data <- reactiveValues(cepoRes_minor = NULL, cepoRes_major = NULL, proptoplot_minor = NULL, proptoplot_major = NULL, dftoplot_cepo_minor = NULL, dftoplot_cepo_major = NULL, lineage2lineage = NULL)

  observeEvent(input$perform_analysis, {
    if(!is.null(input_data())) {
      showModal(modalDialog(title="The program is working hard!"))
      tmp_res <- tryCatch(prep_sce(input_data()), error = function(e) e)
      removeModal()
      if (inherits(tmp_res, "error")) {
        data$cepoRes_minor <- NULL
        data$cepoRes_major <- NULL
        data$proptoplot_minor <- NULL
        data$proptoplot_major <- NULL
        data$dftoplot_cepo_minor <- NULL
        data$dftoplot_cepo_major <- NULL
        data$lineage2lineage <- NULL
        showModal(modalDialog(title = "Could not analyse that file",
                              conditionMessage(tmp_res), easyClose = TRUE))
        return(invisible(NULL))
      }
      data$cepoRes_minor <- tmp_res[["cepoRes_minor"]]
      data$cepoRes_major <- tmp_res[["cepoRes_major"]]
      data$proptoplot_minor <- tmp_res[["proptoplot_minor"]]
      data$proptoplot_major <- tmp_res[["proptoplot_major"]]
      data$dftoplot_cepo_minor <- tmp_res[["dftoplot_cepo_minor"]]
      data$dftoplot_cepo_major <- tmp_res[["dftoplot_cepo_major"]]
      data$lineage2lineage <- tmp_res[["lineage2lineage"]]
      showModal(modalDialog(title="The program has finished its job! Please navigate to the results tabs!"))
    } else {
      showModal(modalDialog(title="Please upload a SingleCellExperiment file or use our example file :)"))
      }
  })
  
  output$High_confidence <- renderPlot({
    req(data$proptoplot_major)
    p1 <- data$proptoplot_major %>% mutate(
      dataset = dplyr::recode(
        as.character(dataset),
        "GSE150578-LW60" = "GSE150578-Day9"
      ),
      dataset = factor(
        dataset,
        levels = c("GSE150578-Day9" , "GSE171820-Day4", "GSE177689-96h", "GSE158971-Day6",   "Query")
      )
    ) %>% ggplot(aes(x = dataset, fill = class)) + labs(fill = "High confidence") +
      geom_bar(position = "fill") + 
      scale_fill_manual(values = c("#D0CFCF","#757780")) + theme_classic() + 
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) 
    p2 <- data$proptoplot_major %>%mutate(
      dataset = dplyr::recode(
        as.character(dataset),
        "GSE150578-LW60" = "GSE150578-Day9"
      ),
      dataset = factor(
        dataset,
        levels = c("GSE150578-Day9" , "GSE171820-Day4", "GSE177689-96h", "GSE158971-Day6",   "Query")
      )
    ) %>%
      filter(lineage != "unknown") %>%
      ggplot(aes(x = dataset, fill = class)) +  labs(fill = "High confidence") +
      geom_bar(position = "fill") + 
      scale_fill_manual(values = c("#D0CFCF","#757780")) +
      facet_wrap(~lineage, ncol = 3) + theme_classic() + 
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) 
    p3 <- ggarrange(p1,p2, common.legend = TRUE)
    p3
  })
  
  
  
  output$Lineage_contribution <- renderPlot({
    req(data$proptoplot_major, data$proptoplot_minor)
    celltype_col = c(RColorBrewer::brewer.pal(12, name = "Paired"),"red")
    time_col = RColorBrewer::brewer.pal(11, "Spectral")
    query_col = c("#DFFF00", "#FFBF00", "#FF7F50", "#DE3163", "#9FE2BF", "#40E0D0", "#6495ED", "#CCCCFF", "red")
    
    p0 = data$proptoplot_major %>% mutate(
      dataset = dplyr::recode(
        as.character(dataset),
        "GSE150578-LW60" = "GSE150578-Day9"
      ),
      dataset = factor(
        dataset,
        levels = c("GSE150578-Day9" , "GSE171820-Day4", "GSE177689-96h", "GSE158971-Day6",   "Query")
      )
    ) %>% 
      filter(lineage != "unknown") %>% filter(class == "TRUE") %>% 
      ggplot(aes(x = dataset, fill = lineage)) + 
      geom_bar(position = "fill") + 
      scale_fill_manual(values = celltype_col) + 
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) 
    
    minor_plot_data <- data$proptoplot_minor %>%
      filter(
        !is.na(lineage),
        lineage != "unassigned_NA"
      ) %>%
      mutate(
        lineage = as.character(lineage),
        
        # Remove the final _E<number> component
        major_lineage = sub(
          "_E[0-9.]+$",
          "",
          lineage
        ),
        
        # Extract the numeric developmental time point
        timepoint = as.numeric(
          sub("^.*_E", "", lineage)
        )
      )
    
    lineage_order <- minor_plot_data %>%
      distinct(lineage, major_lineage, timepoint) %>%
      arrange(major_lineage, timepoint) %>%
      pull(lineage)
    
    p1 = minor_plot_data %>% mutate(
      dataset = dplyr::recode(
        as.character(dataset),
        "GSE150578-LW60" = "GSE150578-Day9"
      ),
      dataset = factor(
        dataset,
        levels = c("GSE150578-Day9" , "GSE171820-Day4", "GSE177689-96h", "GSE158971-Day6",   "Query")
      )
    ) %>%
      mutate(
        lineage = factor(
          lineage,
          levels = lineage_order
        )
      ) %>%
      filter(lineage != "unassigned_NA") %>%
      ggplot(aes(x = dataset, fill = lineage)) + 
      geom_bar(position = "fill") + 
      scale_fill_manual(values = celltype_col) + 
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) 
    
    p3 <- ggarrange(p0,p1)
    p3
  })
  
  
  output$Similarity <- renderPlot({
    req(data$lineage2lineage)

    df <- data$lineage2lineage %>%
      filter(coi == TRUE) %>%
      mutate(is_query = query_dataset == "Query")
    df <- df %>% mutate(
      query_dataset = dplyr::recode(
          as.character(query_dataset),
          "GSE150578-HTDM" = "GSE150578-Day9",
          "GSE158971-EPSC" = "GSE158971-Day6",
          "GSE171820-N2B" = "GSE171820-Day4",
          "GSE177689-PALLY" = "GSE177689-96h"
         ),
      query_dataset = factor(
        query_dataset,
          levels = c("GSE150578-Day9" , "GSE171820-Day4", "GSE177689-96h", "GSE158971-Day6",   "Query")
        )
      ) 

    pal <- c("FALSE" = "grey60", "TRUE" = "#D7301F")
    lab <- c("FALSE" = "Reference", "TRUE" = "Your query")

    df$query_dataset <- factor(df$query_dataset,
      levels = c("GSE150578-Day9" , "GSE171820-Day4", "GSE177689-96h", "GSE158971-Day6",   "Query"))

    p0 <- ggplot(df, aes(x = query_dataset, y = cor)) +
      geom_violin(aes(fill = is_query), alpha = 0.25, show.legend = FALSE) +
      geom_jitter(aes(colour = is_query), width = 0.15, size = 2) +
      scale_fill_manual(values = pal) +
      scale_colour_manual(values = pal, labels = lab, name = NULL) +
      labs(x = NULL, y = "lineage-to-lineage correlation", title = "All lineages") +
      coord_cartesian(ylim = c(0, 1)) +
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "top")

    p1 <- ggplot(df, aes(x = query_dataset, y = cor)) +
      geom_jitter(aes(colour = is_query), width = 0.12, size = 2, show.legend = FALSE) +
      scale_colour_manual(values = pal) +
      facet_wrap(~cty_major, ncol = 3) +
      labs(x = NULL, y = NULL, title = "By lineage") +
      theme_classic() +
      coord_cartesian(ylim = c(0, 1)) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))

    ggarrange(p0, p1, widths = c(1, 1.4))
  })

  output$Primate <- renderPlot({
    req(data$cepoRes_major)
    cepoResSpecies = cepoRes
    
    n_genes_npn = 500
    topGenes_npn = Reduce(intersect, lapply(cepoResSpecies, function(x) {
      tmp = unlist(lapply(1:ncol(x$stats), function(y) {
        names(sort(x$stats[,y], decreasing = TRUE))[1:n_genes_npn]
      }))
      return(unique(tmp))
    }))
    length(topGenes_npn)
    
    n_genes = 10000
    topGenes = Reduce(intersect, lapply(data$cepoRes_major, function(x) {
      tmp = unlist(lapply(1:ncol(x$stats), function(y) {
        names(sort(x$stats[,y], decreasing = TRUE))[1:n_genes]
      }))
      return(unique(tmp))
    }))
    length(topGenes)
    
    o = intersect(topGenes, topGenes_npn)
    length(o)
    
    cepoMat_invitro = do.call(cbind, lapply(data$cepoRes_major, function(x) x$stats[o,]))
    x = cepoMat_invitro
    colnames(x) = gsub("Early.blastocyst", "Early blastocyst", colnames(x))
    #colnames(x) = gsub("Primitive.Endoderm", "Primitive Endoderm", colnames(x))
    
    speciesMat = do.call(cbind, lapply(cepoResSpecies, function(x) {
      x$stats[o,]
    }))
    
    combinedMat = cbind(x[o,], speciesMat[o,])
    colnames(combinedMat) = gsub("2) Cynomolgous.X2..|2) Marmoset in vivo.X2..", "npn.", colnames(combinedMat))
    colnames(combinedMat) = gsub("Marmoset.in.vivo", "Marmoset", colnames(combinedMat))
    colnames(combinedMat) = sub('GSE150578-LW60.GSE150578.LW60', 'GSE150578-Day9', colnames(combinedMat))
    colnames(combinedMat) = sub('GSE158971-Day6.GSE158971.Day6', 'GSE158971-Day6', colnames(combinedMat))
    colnames(combinedMat) = sub('GSE171820-Day4.GSE171820.Day4', 'GSE171820-Day4', colnames(combinedMat))
    colnames(combinedMat) = sub('GSE177689-96h.GSE177689.96h', 'GSE177689-96h', colnames(combinedMat))
    
    corMat = cor(as.matrix(combinedMat), method = "spearman")
    colnames(corMat) = rownames(corMat) = colnames(combinedMat)
    
    corMat2 = corMat[!grepl("npn", rownames(corMat)),grepl("npn", rownames(corMat))]
    corMat2 = reshape2::melt(corMat2)
    corMat2$Var1 = as.character(corMat2$Var1)
    corMat2$dataset = sapply(strsplit(corMat2$Var1, "[.]"), "[[", 1)
    
    corMat2$dataset <- ifelse(
      grepl("__", corMat2$Var1),
      sapply(strsplit(corMat2$Var1, "[__]"), "[[", 1),
      sapply(strsplit(corMat2$Var1, "[.]"), "[[", 1)
    )
    
    corMat2$celltype = ifelse(
      grepl("__", corMat2$Var1),
      sub(".*__",'',corMat2$Var1),
      sub(".*\\.",'',corMat2$Var1)
    )
    corMat2$Var2 = gsub("npn.", "", corMat2$Var2)
    
    corMat2$species = sapply(strsplit(corMat2$Var2, "_"), "[[", 1)
    corMat2$celltype_species = sapply(strsplit(corMat2$Var2, "_"), "[[", 2)
    corMat2$celltype_species[corMat2$celltype_species == "Epi"] = "Epiblast"
    corMat2$celltype_species[corMat2$celltype_species == "Tb"] = "Trophectoderm"
    corMat2$celltype_species[corMat2$celltype_species == "Hyp"] = "Hypoblast"
    
    corMat2$celltype2 = sapply(strsplit(corMat2$celltype, "_"), "[[", 1)
    
    dftoplot = corMat2
    dftoplot$type = dftoplot$celltype_species == dftoplot$celltype2
    
    
    corrplot(corMat, 
                 method = 'circle', 
                 order = 'hclust', 
                 hclust.method = 'ward.D2', 
                 type = 'lower', diag = FALSE,
                 col = COL1('Greys', 100))
    
  }, height = 600, width=600)
  
  
  
  
  output$Overall <- renderPlot({
    req(data$proptoplot_major, data$proptoplot_minor, data$dftoplot_cepo_major,
        data$dftoplot_cepo_minor, data$lineage2lineage, data$cepoRes_major)
    p <- benchmark_function(data$proptoplot_major, data$proptoplot_minor, data$dftoplot_cepo_major, data$dftoplot_cepo_minor, data$lineage2lineage, data$cepoRes_major)
    p
  }, height = 500, width = 800)

  
}

shinyApp(ui, server)
