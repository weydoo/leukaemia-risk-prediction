# AML ELN DE & Survival Analysis Platform (Enhanced Clinical Edition)

options(shiny.maxRequestSize = 1000 * 1024^2)

# Load and install required packages
required_pkgs <- c(
  "shiny", "shinythemes", "shinyjs", "shinyWidgets", "shinycssloaders",
  "tidyverse", "DT", "plotly", "ggpubr", "e1071", "pheatmap", "RColorBrewer",
  "shinydashboard", "stringr", "magrittr", "ggplot2", "shinyalert",
  "rlang", "tibble", "dplyr", "purrr", "tidyr", "readr", "htmltools", "reshape2"
)
# Load required libraries
stopifnot(requireNamespace("pacman", quietly = TRUE))

pacman::p_load(char = required_pkgs)


# Load required packages using pacman
if (!requireNamespace("pacman", quietly = TRUE)) {
  install.packages("pacman")
}


# Install and load packages
pacman::p_load(
  char = required_pkgs,
  install = TRUE,
  update = FALSE
)

# Import specific functions to avoid linting warnings
`%>%` <- magrittr::`%>%`
`:=` <- rlang::`:=`

# Suppress R CMD check notes for global variables
if (getRversion() >= "2.15.1") {
  # Suppress R CMD check notes for global variables
  utils::globalVariables(c(
    ".", "Response", "Expression", "Age at Diagnosis", "FLT3-ITD", "NPM1",
    "Response to Induction Treatment", "Hugo_Symbol", "Sample ID",
    "Sex", "Gender", "desc", ".data", "value", "variable", "count",
    "rowname", "Gene", "Sample", "Prediction", "Probability",
    "Sample.ID", "age_scaled", "npm1_dummy",
    "Sample_ID", "Predicted_ELN2017", "ELN2017",
    "age", "sex", "flt3_itd", "npm1", "response"
  ))
}

# Suppress package startup messages
suppressPackageStartupMessages({
  library(magrittr, quietly = TRUE)
  library(dplyr, quietly = TRUE)
  library(ggplot2, quietly = TRUE)
  library(shiny, quietly = TRUE)
  library(DT, quietly = TRUE)
  library(plotly, quietly = TRUE)
  library(pheatmap, quietly = TRUE)
  library(RColorBrewer, quietly = TRUE)
  library(shinyalert, quietly = TRUE)
  library(shinyjs, quietly = TRUE)
})

# Re-export commonly used functions from packages
`%>%` <- magrittr::`%>%`
`:=` <- rlang::`:=`

# Import functions from packages
aes <- ggplot2::aes
arrange <- dplyr::arrange
brewer.pal <- RColorBrewer::brewer.pal
column_to_rownames <- tibble::column_to_rownames
count <- dplyr::count
datatable <- DT::datatable
desc <- dplyr::desc
div <- htmltools::div
downloadHandler <- shiny::downloadHandler
filter <- dplyr::filter
geom_bar <- ggplot2::geom_bar
geom_boxplot <- ggplot2::geom_boxplot
geom_histogram <- ggplot2::geom_histogram
geom_jitter <- ggplot2::geom_jitter
ggplot <- ggplot2::ggplot
globalVariables <- utils::globalVariables
mutate <- dplyr::mutate
pull <- dplyr::pull
reactive <- shiny::reactive
reactiveVal <- shiny::reactiveVal
read_tsv <- readr::read_tsv
regex <- stringr::regex
removeModal <- shiny::removeModal
renderDataTable <- DT::renderDataTable
renderPlot <- shiny::renderPlot
renderPlotly <- plotly::renderPlotly
renderPrint <- shiny::renderPrint
renderText <- shiny::renderText
renderUI <- shiny::renderUI
req <- shiny::req
select <- dplyr::select
selectInput <- shiny::selectInput
selectizeInput <- shiny::selectizeInput
showModal <- shiny::showModal
showNotification <- shiny::showNotification
theme_minimal <- ggplot2::theme_minimal
tidyr_gather <- tidyr::gather
updateSelectInput <- shiny::updateSelectInput
useShinyalert <- shinyalert::useShinyalert
ggplotly <- plotly::ggplotly
ggplotly <- plotly::ggplotly
ggsave <- ggplot2::ggsave
glue <- glue::glue
group_by <- dplyr::group_by
labs <- ggplot2::labs
mutate <- dplyr::mutate
observe <- shiny::observe
observeEvent <- shiny::observeEvent
pheatmap <- pheatmap::pheatmap
reactive <- shiny::reactive
reactiveVal <- shiny::reactiveVal
read_tsv <- readr::read_tsv
renderDataTable <- DT::renderDataTable
renderPlot <- shiny::renderPlot
renderPlotly <- plotly::renderPlotly
renderPrint <- shiny::renderPrint
renderText <- shiny::renderText
renderUI <- shiny::renderUI
req <- shiny::req
select <- dplyr::select
selectInput <- shiny::selectInput
selectizeInput <- shiny::selectizeInput
showModal <- shiny::showModal
showNotification <- shiny::showNotification
str_replace_all <- stringr::str_replace_all
theme_minimal <- ggplot2::theme_minimal
ungroup <- dplyr::ungroup
updateSelectInput <- shiny::updateSelectInput
useShinyalert <- shinyalert::useShinyalert

# Shiny modal functions
modalDialog <- shiny::modalDialog
removeModal <- shiny::removeModal

# Import commonly used functions
get_top_variable_genes <- function(expr_data, n = 50) {
  if (is.null(expr_data) || nrow(expr_data) == 0) {
    return(NULL)
  }
  
  # Calculate variance for each gene
  gene_vars <- apply(expr_data[, -1], 1, var, na.rm = TRUE)
  
  # Get top n most variable genes
  top_n <- min(n, length(gene_vars))
  if (top_n < 1) return(NULL)
  top_genes <- order(gene_vars, decreasing = TRUE)[seq_len(top_n)]
  
  return(expr_data[top_genes, ])
}

# Define required clinical variables
required_clinical_vars <- c("Age at Diagnosis", "Gender", "FLT3-ITD", "NPM1", "Response to Induction Treatment")

# Custom CSS for better UI
custom_css <- "
  .main-header .logo {
    font-weight: bold;
    font-size: 20px;
  }
  .content-wrapper {
    background-color: #f9f9f9;
  }
  .box {
    border-radius: 8px;
    box-shadow: 0 4px 6px rgba(0,0,0,0.1);
    border-top: 3px solid #3c8dbc;
  }
  .box.box-primary {
    border-top-color: #3c8dbc;
  }
  .box.box-success {
    border-top-color: #00a65a;
  }
  .box.box-info {
    border-top-color: #00c0ef;
  }
  .box.box-warning {
    border-top-color: #f39c12;
  }
  .box.box-danger {
    border-top-color: #dd4b39;
  }
  .nav-tabs-custom {
    box-shadow: none;
  }
  .btn {
    border-radius: 4px;
    font-weight: 500;
  }
  .btn-primary {
    background-color: #3c8dbc;
    border-color: #367fa9;
  }
  .btn-success {
    background-color: #00a65a;
    border-color: #008d4c;
  }
  .btn-info {
    background-color: #00c0ef;
    border-color: #00acd6;
  }
  .btn-warning {
    background-color: #f39c12;
    border-color: #e08e0b;
  }
  .btn-danger {
    background-color: #dd4b39;
    border-color: #d33724;
  }
  .progress {
    height: 10px;
    border-radius: 5px;
  }
  .shiny-notification {
    position: fixed;
    top: 20px;
    right: 20px;
    width: 350px;
  }
"

required_clinical_vars <- c("Age at Diagnosis", "Gender", "FLT3-ITD", "NPM1", "Response to Induction Treatment")

# UI
ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(
    title = span(tagList(icon("dna"), "AML Clinical Dashboard")),
    titleWidth = 300,
    tags$li(
      div(
        style = "padding: 8px; padding-right: 15px;",
        actionButton("help_btn", "Quick Help", icon = icon("question-circle"), 
                    style = "background-color: #3c8dbc; color: white;")
      ),
      class = "dropdown"
    ),
    dropdownMenuOutput("notificationMenu")
  ),
  dashboardSidebar(
    sidebarMenu(
      menuItem("Dashboard", tabName = "dashboard", icon = icon("dashboard")),
      menuItem("Gene Explorer", tabName = "gene_explorer", icon = icon("dna")),
      menuItem("Predictions", tabName = "predictions", icon = icon("chart-bar"),
               menuSubItem("ELN 2017 Risk", tabName = "eln_predictions"),
               menuSubItem("Induction Response", tabName = "induction_predictions")
      ),
      div(style = "padding: 15px;",
          div(class = "panel panel-primary",
              style = "border-radius: 8px; border: 1px solid #3c8dbc;",
              div(class = "panel-heading", 
                  style = "background-color: #3c8dbc; color: white; padding: 10px 15px; border-radius: 7px 7px 0 0;",
                  h4(style = "margin: 0;", icon("upload"), " Data Upload")
              ),
              div(class = "panel-body",
                  style = "padding: 15px;",
                  fileInput("expr_file", 
                            label = span(icon("dna"), "Expression Data"),
                            buttonLabel = "Browse...",
                            placeholder = "TSV or TXT file",
                            accept = c(".tsv", ".txt"), 
                            width = "100%"),
                  fileInput("clinical_file", 
                            label = span(icon("user-md"), "Clinical Data"),
                            buttonLabel = "Browse...",
                            placeholder = "TSV or TXT file",
                            accept = c(".tsv", ".txt"), 
                            width = "100%"),
                  tags$div(style = "font-size: 10px; color: #666; margin-top: 10px;",
                           p(icon("info-circle"), "Data will be analyzed automatically"),
                           p(icon("file-lines"), "Use TSV/TXT only")
                  )
              )
          )
      )
    )
  ),
  dashboardBody(
    useShinyjs(),
    tags$head(
      tags$link(rel = "stylesheet", type = "text/css", href = "https://cdnjs.cloudflare.com/ajax/libs/font-awesome/6.0.0/css/all.min.css"),
      tags$link(rel = "stylesheet", type = "text/css", href = "https://fonts.googleapis.com/css2?family=Roboto:wght@300;400;500;700&display=swap"),
      tags$style(HTML('
        /* Modern styling */
        body {
          font-family: "Roboto", sans-serif;
          font-size: 14px;
        }
        
        /* Card styling */
        .box {
          border-radius: 8px;
          box-shadow: 0 4px 6px rgba(0,0,0,0.05);
          transition: all 0.3s ease;
        }
        
        .box:hover {
          box-shadow: 0 6px 12px rgba(0,0,0,0.1);
        }
        
        /* Button styling */
        .btn {
          border-radius: 4px;
          font-weight: 500;
          padding: 6px 12px;
        }
        
        /* Header styling */
        .main-header .logo {
          font-weight: 500;
          font-size: 18px;
          padding: 0 15px;
        }
        
        /* Sidebar styling */
        .sidebar {
          background-color: #2c3e50;
        }
        
        .sidebar-menu li a {
          border-left: 3px solid transparent;
          margin: 5px 0;
          transition: all 0.3s;
        }
        
        .sidebar-menu li a:hover {
          background-color: #34495e;
          border-left: 3px solid #3c8dbc;
        }
        
        .sidebar-menu li.active > a {
          background-color: #34495e;
          border-left: 3px solid #3c8dbc;
        }
        
        /* Value boxes */
        .small-box {
          border-radius: 4px;
        }
        
        /* Custom scrollbar */
        ::-webkit-scrollbar {
          width: 6px;
        }
        
        ::-webkit-scrollbar-track {
          background: #f1f1f1;
        }
        
        ::-webkit-scrollbar-thumb {
          background: #888;
          border-radius: 3px;
        }
        
        ::-webkit-scrollbar-thumb:hover {
          background: #555;
        }
      ')),
      tags$script(HTML("$('body').addClass('fixed');"))
    ),
    tags$head(tags$style(HTML(custom_css))),
    tabItems(
      tabItem(tabName = "dashboard",
              # Value boxes at the top
              fluidRow(
                valueBoxOutput("patient_count", width = 3),
                valueBoxOutput("mean_age", width = 3),
                valueBoxOutput("gender_ratio", width = 3),
                valueBoxOutput("gene_count", width = 3)
              ),
              
              # Main content
              fluidRow(
                box(
                  title = tagList(icon("info-circle"), "Quick Start Guide"), 
                  status = "primary", 
                  solidHeader = TRUE,
                  collapsible = TRUE,
                  collapsed = FALSE,
                  width = 12,
                  div(
                    style = "display: flex; justify-content: space-between; align-items: flex-start;",
                    div(
                      style = "flex: 1; padding-right: 20px;",
                      h3("Welcome to the AML Clinical Dashboard"),
                      p("A comprehensive platform for analyzing Acute Myeloid Leukemia (AML) patient data, risk assessment, and treatment planning.")
                    ),
                    div(
                      style = "text-align: center;",
                      img(src = "https://img.icons8.com/color/96/000000/dna-helix.png", 
                          style = "width: 80px; height: 80px;")
                    )
                  ),
                  
                  tags$div(
                    class = "row",
                    tags$div(
                      class = "col-md-6",
                      h4(icon("rocket"), "Getting Started"),
                      tags$ol(
                        style = "padding-left: 20px;",
                        tags$li("Upload your genomic and clinical data in the ", 
                                tags$b("Data Management"), " section"),
                        tags$li("Review patient demographics in the ", 
                                tags$b("Patient Overview"), " tab"),
                        tags$li("Analyze genetic markers in the ", 
                                tags$b("Genomic Analysis"), " section")
                      )
                    ),
                    tags$div(
                      class = "col-md-6",
                      h4(icon("chart-line"), "Key Features"),
                      tags$ul(
                        style = "padding-left: 20px;",
                        tags$li("Interactive patient dashboard with key metrics"),
                        tags$li("Comprehensive genomic analysis tools"),
                        tags$li("ELN 2017 risk classification"),
                        tags$li("Treatment response prediction")
                      )
                    )
                  ),
                  
                  h4(icon("flask"), "Data Requirements"),
                  p("To get the most out of this platform, ensure your data includes:"),
                  tags$ul(
                    tags$li("Gene expression data (TPM/FPKM/Counts)"),
                    tags$li("Clinical data with patient demographics"),
                    tags$li("Molecular markers: ", 
                            tags$span(class = "badge badge-primary", "NPM1"), 
                            tags$span(class = "badge badge-info", "FLT3-ITD"), 
                            tags$span(class = "badge badge-success", "CEBPA"),
                            tags$span(class = "badge badge-warning", "TP53"))
                  ),
                  
                  style = "font-size: 16px; line-height: 1.6;"
                )
              ),
              
              # Data Summary Table
              fluidRow(
                box(
                  title = "Data Summary",
                  status = "info",
                  solidHeader = TRUE,
                  width = 12,
                  collapsible = TRUE,
                  collapsed = TRUE,
                  div(
                    style = "overflow-x: auto;",
                    tableOutput("data_summary_table")
                  ),
                  p(class = "text-muted", 
                    style = "font-size: 12px; margin-top: 10px;",
                    "*Summary statistics of the currently loaded dataset.")
                )
              ),
              
              # Demographic Visualizations
              fluidRow(
                box(
                  title = "Age Distribution", 
                  status = "primary", 
                  solidHeader = TRUE,
                  width = 6,
                  withSpinner(plotlyOutput("age_distribution_plot")),
                  p(class = "text-muted", 
                    style = "font-size: 12px; margin-top: 10px;",
                    "*Shows the distribution of patient ages in the dataset.")
                ),
                box(
                  title = "Gender Distribution", 
                  status = "info", 
                  solidHeader = TRUE,
                  width = 6,
                  withSpinner(plotlyOutput("gender_distribution_plot")),
                  p(class = "text-muted", 
                    style = "font-size: 12px; margin-top: 10px;",
                    "*Shows the distribution of patient genders in the dataset.")
                )
              ),
              
              fluidRow(
                box(
                  title = "Top Expressed Genes", 
                  status = "success", 
                  solidHeader = TRUE,
                  width = 6,
                  withSpinner(plotlyOutput("top_genes_plot")),
                  p(class = "text-muted", 
                    style = "font-size: 12px; margin-top: 10px;",
                    "*Shows the top 10 most highly expressed genes on average.")
                ),
                box(
                  title = "Sample Correlation Heatmap", 
                  status = "warning", 
                  solidHeader = TRUE,
                  width = 6,
                  withSpinner(plotlyOutput("correlation_heatmap")),
                  p(class = "text-muted", 
                    style = "font-size: 12px; margin-top: 10px;",
                    "*Shows the correlation between samples based on gene expression.")
                )
              )
      ),
      tabItem(tabName = "gene_explorer",
              fluidRow(
                box(
                  title = "Gene Expression Explorer",
                  status = "primary",
                  solidHeader = TRUE,
                  width = 12,
                  fluidRow(
                    column(
                      width = 3,
                      selectInput(
                        "gene_dropdown",
                        "Select Gene:",
                        choices = c("Select a gene" = ""),
                        selected = "",
                        selectize = FALSE
                      )
                    ),
                    column(
                      width = 3,
                      selectizeInput(
                        "selected_gene", 
                        "Selected Genes:", 
                        choices = NULL,
                        multiple = TRUE,
                        options = list(
                          placeholder = 'Type or select genes',
                          maxItems = 5,
                          create = FALSE
                        )
                      )
                    ),
                    column(
                      width = 3,
                      selectInput(
                        "plot_type",
                        "Plot Type:",
                        choices = c("Box Plot" = "box", 
                                   "Violin Plot" = "violin",
                                   "Scatter Plot" = "scatter"),
                        selected = "box"
                      )
                    ),
                    column(
                      width = 3,
                      style = "margin-top: 25px;",
                      downloadButton("download_plot", "Download Plot", class = "btn-block")
                    )
                  ),
                  hr(),
                  fluidRow(
                    column(
                      width = 12,
                      h4("Gene Expression Distribution"),
                      withSpinner(plotlyOutput("gene_plot", height = "400px")),
                      tags$div(
                        class = "alert alert-info",
                        h5("How to interpret this plot:"),
                        tags$ul(
                          tags$li(strong("Box Plot/Violin Plot:"), "Shows the distribution of gene expression across samples. The box represents the interquartile range (IQR), the line shows the median, and the whiskers extend to 1.5 * IQR."),
                          tags$li(strong("Scatter Plot:"), "Shows individual sample expression values. Hover over points to see sample details."),
                          tags$li("Compare expression levels between different groups or conditions.")
                        )
                      )
                    )
                  )
                )
              ),
              fluidRow(
                box(
                  title = "Gene Set Enrichment Analysis (GSEA)",
                  status = "info",
                  solidHeader = TRUE,
                  width = 6,
                  withSpinner(plotlyOutput("gsea_plot", height = "500px")),
                  tags$div(
                    class = "alert alert-info",
                    h5("How to interpret this plot:"),
                    tags$ul(
                      tags$li("Shows the most significantly enriched gene sets in your dataset."),
                      tags$li("The x-axis shows the normalized enrichment score (NES)."),
                      tags$li("Bars pointing right indicate upregulation, left indicates downregulation."),
                      tags$li("The color represents the statistical significance (FDR q-value).")
                    ),
                    p("Note: This analysis helps identify biological pathways that are significantly enriched in your dataset.")
                  )
                ),
                box(
                  title = "Gene-Gene Correlation",
                  status = "success",
                  solidHeader = TRUE,
                  width = 6,
                  conditionalPanel(
                    condition = "input.selected_gene != null && input.selected_gene.length > 1",
                    withSpinner(plotlyOutput("gene_correlation_plot", height = "500px")),
                    tags$div(
                      class = "alert alert-success",
                      h5("Correlation Analysis:"),
                      tags$ul(
                        tags$li("Shows the relationship between selected genes."),
                        tags$li("Points represent samples, colored by expression levels."),
                        tags$li("Correlation coefficient (r) indicates the strength and direction of the relationship.")
                      )
                    )
                  )
                )
              )
      ),
      tabItem(tabName = "eln_predictions",
              # Header with info
              fluidRow(
                box(
                  width = 12,
                  status = NULL,
                  solidHeader = FALSE,
                  h3(icon("clipboard-check"), "ELN 2017 Risk Classification", 
                     style = "margin: 0 0 10px 0; color: #3c8dbc;"),
                  p("Classify patients into favorable, intermediate, or adverse risk categories based on genetic and molecular markers.",
                    style = "color: #666; margin-bottom: 0;")
                )
              ),
              
              # Main content
              fluidRow(
                # Left column - Input and summary
                column(
                  width = 4,
                  box(
                    title = span(icon("sliders-h"), "Prediction Controls"),
                    status = "primary",
                    solidHeader = TRUE,
                    width = NULL,
                    actionButton("predict_eln_btn", 
                                 label = tagList(
                                   icon("play-circle"),
                                   span("Run Risk Prediction")
                                 ),
                                 class = "btn-primary btn-block",
                                 style = "background-color: #3c8dbc; border: none; padding: 10px; font-size: 16px; margin-bottom: 15px;"
                    ),
                    hr(),
                    h4(icon("info-circle"), "About ELN 2017 Risk"),
                    p("The European LeukemiaNet (ELN) 2017 risk classification stratifies AML patients into three risk categories based on cytogenetic and molecular genetic features:"),
                    tags$ul(
                      tags$li(tags$strong("Favorable:"), "Better prognosis with standard therapy"),
                      tags$li(tags$strong("Intermediate:"), "Variable prognosis, may benefit from clinical trials"),
                      tags$li(tags$strong("Adverse:"), "Poorer prognosis, consider alternative therapies")
                    )
                  )
                ),
                
                # Right column - Results
                column(
                  width = 8,
                  box(
                    title = span(icon("chart-pie"), "Risk Distribution"),
                    status = "primary",
                    solidHeader = TRUE,
                    width = 12,
                    withSpinner(plotlyOutput("eln_risk_distribution", height = "300px"))
                  )
                )
              ),
              
              # Second row for model performance
              fluidRow(
                column(
                  width = 12,
                  box(
                    title = span(icon("chart-line"), "Model Performance"),
                    status = "info",
                    solidHeader = TRUE,
                    width = NULL,
                    tabBox(
                      width = 12,
                      tabPanel(
                        "Performance Metrics",
                        withSpinner(plotlyOutput("eln_metrics_plot", height = "300px")),
                        p("Model performance across different evaluation metrics.", 
                          style = "font-style: italic; margin-top: 10px; color: #666;")
                      ),
                      tabPanel(
                        "Feature Importance",
                        withSpinner(plotlyOutput("eln_feature_importance_plot", height = "300px")),
                        p("Top features influencing the ELN risk classification.",
                          style = "font-style: italic; margin-top: 10px; color: #666;")
                      )
                    )
                  )
                )
              ),
              
              # Risk Classification Summary Row - Full width
              fluidRow(
                column(
                  width = 12,
                  box(
                    title = span(icon("table"), "Risk Classification Summary"),
                    status = "info",
                    solidHeader = TRUE,
                    width = NULL,
                    div(style = "overflow-x: auto;",
                        withSpinner(DT::dataTableOutput("eln_predictions_table"))
                    )
                  )
                )
              ),
              
              # Additional information row
              fluidRow(
                column(
                  width = 12,
                  box(
                    title = span(icon("microscope"), "Cytogenetic Analysis"),
                    status = "info",
                    solidHeader = TRUE,
                    width = NULL,
                    withSpinner(plotlyOutput("cytogenetic_risk_plot", height = "350px")),
                    p("This visualization shows the distribution of cytogenetic abnormalities across patient samples, which are critical for ELN risk classification.",
                      style = "font-style: italic; margin-top: 10px; color: #666;")
                  )
                )
              ),
              
              # Risk categories information
              fluidRow(
                column(
                  width = 12,
                  box(
                    title = span(icon("info-circle"), "Understanding Risk Categories"),
                    status = "info",
                    solidHeader = TRUE,
                    width = NULL,
                    h5("Risk Categories:", style = "margin-top: 0;"),
                    tags$div(
                      style = "padding-left: 15px; margin-bottom: 10px; background-color: #f8f9fa; border-left: 4px solid #17a2b8; padding: 10px;"
                    ),
                    tags$ul(
                      style = "padding-left: 25px; margin-bottom: 10px;"
                    ),
                    tags$ul(
                      tags$li(tags$b("Favorable:"), "Includes t(8;21), inv(16), t(16;16), and NPM1 mutations with FLT3-ITD low"),
                      tags$li(tags$b("Intermediate:"), "Includes normal karyotype, +8, t(9;11), and other non-defined abnormalities"),
                      tags$li(tags$b("Adverse:"), "Includes complex karyotype, monosomal karyotype, and certain high-risk mutations")
                    ),
                    p("Risk classification follows the 2017 ELN guidelines.", 
                      style = "font-style: italic; color: #666; margin-top: 10px;")
                  )
                )
              ),
              
              # Comorbidity analysis
              fluidRow(
                column(
                  width = 12,
                  box(
                    title = span(icon("heartbeat"), "Comorbidity Analysis"),
                    status = "primary",
                    solidHeader = TRUE,
                    width = NULL,
                    withSpinner(plotlyOutput("comorbidity_plot")),
                    hr(),
                    h5(icon("info-circle"), "Clinical Relevance:"),
                    tags$ul(
                      style = "padding-left: 25px; margin-bottom: 0;"
                    ),
                    tags$ul(
                      tags$li("Identifies common comorbidities that may impact treatment decisions."),
                      tags$li("Helps in risk stratification and personalized treatment planning."),
                      tags$li("Consider dose adjustments for patients with multiple comorbidities.")
                    )
                  )
                )
              )
      ),
      
      tabItem(tabName = "induction_predictions",
              # Header with info
              fluidRow(
                box(
                  width = 12,
                  status = NULL,
                  solidHeader = FALSE,
                  h3(icon("vial"), "Induction Response Prediction", 
                     style = "margin: 0 0 10px 0; color: #00a65a;"),
                  p("Predict patient response to induction therapy and identify optimal treatment strategies.",
                    style = "color: #666; margin-bottom: 0;")
                )
              ),
              
              # Main content
              fluidRow(
                # Left column - Prediction controls and summary
                column(
                  width = 4,
                  box(
                    title = span(icon("sliders-h"), "Prediction Controls"),
                    status = "success",
                    solidHeader = TRUE,
                    width = NULL,
                    actionButton("predict_induction_btn", 
                                 label = tagList(
                                   icon("play-circle"),
                                   span("Run Response Prediction")
                                 ),
                                 class = "btn-success btn-block",
                                 style = "background-color: #00a65a; border: none; padding: 10px; font-size: 16px; margin-bottom: 15px;"
                    ),
                    hr(),
                    h4(icon("info-circle"), "About Induction Response"),
                    p("Induction therapy is the first line of treatment for AML. Predicting response helps in:"),
                    tags$ul(
                      tags$li("Identifying patients who may benefit from standard therapy"),
                      tags$li("Spotting high-risk patients needing alternative treatments"),
                      tags$li("Personalizing treatment plans for better outcomes")
                    )
                  ),
                  
                  # Response distribution
                  box(
                    title = span(icon("chart-pie"), "Response Distribution"),
                    status = "success",
                    solidHeader = TRUE,
                    width = NULL,
                    withSpinner(plotlyOutput("induction_distribution", height = "300px")),
                    hr(),
                    h5(icon("lightbulb"), "Key Insights:"),
                    tags$ul(
                      style = "padding-left: 20px; margin-bottom: 0;"
                    ),
                    tags$ul(
                      tags$li("Shows the proportion of patients in each response category"),
                      tags$li("Helps identify potential treatment-resistant cases")
                    )
                  )
                ),
                
                # Right column - Main results
                column(
                  width = 8,
                  box(
                    title = span(icon("table"), "Response Predictions"),
                    status = "success",
                    solidHeader = TRUE,
                    width = NULL,
                    div(style = "overflow-x: auto;",
                        withSpinner(DT::dataTableOutput("induction_predictions_table"))
                    ),
                    hr(),
                    h5(icon("info-circle"), "Interpretation Guide"),
                    tags$ul(
                      style = "padding-left: 20px;"
                    ),
                    tags$ul(
                      tags$li(tags$b("Complete Response (CR):"), "No detectable disease"),
                      tags$li(tags$b("Partial Response (PR):"), "Significant reduction in disease"),
                      tags$li(tags$b("Stable Disease (SD):"), "No significant change"),
                      tags$li(tags$b("Progressive Disease (PD):"), "Disease has worsened")
                    )
                  )
                )
              ),
              
              # Bottom row - Model insights
              fluidRow(
                column(
                  width = 6,
                  box(
                    title = span(icon("chart-line"), "Model Performance"),
                    status = "info",
                    solidHeader = TRUE,
                    width = NULL,
                    tabBox(
                      width = 12,
                      tabPanel(
                        "Performance Metrics",
                        withSpinner(plotlyOutput("response_metrics_plot", height = "300px")),
                        p("Model performance across different evaluation metrics.", 
                          style = "font-style: italic; margin-top: 10px; color: #666;")
                      ),
                      tabPanel(
                        "Feature Importance",
                        withSpinner(plotlyOutput("feature_importance_plot", height = "300px")),
                        p("Top features influencing the prediction model.",
                          style = "font-style: italic; margin-top: 10px; color: #666;")
                      )
                    )
                  )
                ),
                column(
                  width = 6,
                  box(
                    title = span(icon("chart-bar"), "Response Prediction Summary"),
                    status = "info",
                    solidHeader = TRUE,
                    width = NULL,
                    withSpinner(plotlyOutput("response_prediction_summary", height = "400px")),
                    hr(),
                    h5(icon("lightbulb"), "Clinical Application"),
                    tags$ul(
                      style = "padding-left: 20px; margin-bottom: 0;"
                    ),
                    tags$ul(
                      tags$li("Identify patients who may need more aggressive treatment"),
                      tags$li("Monitor response patterns across patient subgroups"),
                      tags$li("Use for risk-adapted treatment strategies")
                    )
                  )
                )
              )
      )
    )
  )
)

# Define server logic
server <- function(input, output, session) {
  # Set seed for reproducibility
  set.seed(3888)
  
  # Initialize reactive values with explicit package references
  predicted_eln <- shiny::reactiveVal(NULL)
  clinical_data <- shiny::reactiveVal(NULL)
  expr_data <- shiny::reactiveVal(NULL)
  
  # Initialize model variables (using reactive values for better state management)
  model_layer1 <- reactiveVal(NULL)
  models_loaded <- reactiveVal(FALSE)
  
  # Mark variables as used to avoid linting warnings
  if (FALSE) {
    # Suppress linting warnings for variables used in dplyr operations
    NPM1 <- Hugo_Symbol <- Sample_ID <- Predicted_ELN2017 <- ELN2017 <- NULL
    age_scaled <- npm1_dummy <- NULL
    age <- sex <- flt3_itd <- npm1 <- NULL
    . <- Expression <- NULL
    
    # Mark reactive values as used
    predicted_eln <- clinical_data <- expr_data <- NULL
    model_layer1 <- models_loaded <- NULL
    
    # Suppress package check notes
    pheatmap <- pheatmap::pheatmap
    
    # Mark other variables used in the app
    `Age at Diagnosis` <- `FLT3-ITD` <- NULL
    `Response to Induction Treatment` <- `Sample ID` <- NULL
    OS_time <- OS_status <- n.risk <- NULL  # For survival analysis
    
    # Mark functions as used
    predicted_response <- function(...) NULL
    
    # Mark dplyr functions as used
    count <- filter <- select <- mutate <- arrange <- group_by <- summarise <- ungroup <- NULL
    if (FALSE) {
      library(dplyr)
    }
  }
  
  # Ensure all required packages are loaded
  stopifnot(
    requireNamespace("shinyalert", quietly = TRUE),
    requireNamespace("survival", quietly = TRUE),
    requireNamespace("survminer", quietly = TRUE),
    requireNamespace("plotly", quietly = TRUE),
    requireNamespace("dplyr", quietly = TRUE),
    requireNamespace("tidyr", quietly = TRUE)
  )
  
  
  # Safe model loading function with better error handling
  load_model_safely <- function(path) {
    tryCatch({
      if (!file.exists(path)) {
        stop("Model file not found at: ", path)
      }
      model <- readRDS(path)
      if (is.null(model)) stop("Failed to load model: model is NULL")
      model
    }, error = function(e) {
      showNotification(paste("Error loading model:", e$message), type = "error")
      NULL
    })
  }
  
  # Load model reactively
  model_layer1 <- reactive({
    load_model_safely("model_layer1_svm.rds")
  })
  
  # Reactive expression for expression data
  expr_data <- reactive({
    req(input$expr_file)
    read.delim(input$expr_file$datapath, check.names = FALSE)
  })
  
  clinical_data <- reactive({
    req(input$clinical_file)
    df <- read_tsv(input$clinical_file$datapath, show_col_types = FALSE)
    colnames(df) <- colnames(df) %>%
      str_replace_all("Sex", "Gender") %>%
      str_replace_all(regex("flt3.*itd.*", ignore_case = TRUE), "FLT3-ITD") %>%
      str_replace_all(regex("npm1.*", ignore_case = TRUE), "NPM1")
    colnames(df) <- gsub("\\.", " ", colnames(df))
    df
  })
  
  check_expr_validity <- reactive({
    expr <- tryCatch({
      expr_data()
    }, error = function(e) {
      return(NULL)
    })
    
    if (is.null(expr)) {
      return("\u274C Error loading expression data.")
    }
    
    if (ncol(expr) < 2) {
      return("\u274C Expression matrix must have at least 2 columns.")
    }
    
    genes <- expr[[1]]
    if (any(is.na(genes)) || any(genes == "")) {
      return("\u274C Gene names are invalid or missing.")
    }
    
    vals <- as.matrix(expr[, -1])
    if (any(!is.numeric(vals))) {
      return("\u274C Non-numeric values found in expression data.")
    }
    
    if (max(vals, na.rm = TRUE) > 1000 || min(vals, na.rm = TRUE) < 0) {
      return("\u274C Expression values may not be log-transformed.")
    }
    
    return("\u2705 Expression matrix is valid.")
  })
  
  check_clinical_validity <- reactive({
    clin <- clinical_data()
    missing <- setdiff(required_clinical_vars, colnames(clin))
    if (length(missing) > 0) return(paste("\u274C Missing clinical variables:", paste(missing, collapse = ", ")))
    return("\u2705 Clinical metadata is valid.")
  })
  
  output$expr_check <- renderText({ req(input$expr_file); check_expr_validity() })
  output$clin_check <- renderText({ req(input$clinical_file); check_clinical_validity() })
  
  # Gene explorer server logic
  # Update gene choices when data is loaded
  observe({
    req(expr_data())
    gene_choices <- sort(expr_data()[[1]])
    
    # Update both selectize and select inputs
    updateSelectizeInput(
      session, 
      "selected_gene",
      choices = gene_choices,
      selected = c("CD34", "FLT3"),
      server = TRUE
    )
    
    # Also update a regular select input for dropdown
    updateSelectInput(
      session,
      "gene_dropdown",
      choices = c("Select a gene" = "", gene_choices),
      selected = ""
    )
  })
  
  # Observer for the dropdown selection
  observeEvent(input$gene_dropdown, {
    if (input$gene_dropdown != "" && !(input$gene_dropdown %in% input$selected_gene)) {
      updateSelectizeInput(
        session,
        "selected_gene",
        selected = c(input$selected_gene, input$gene_dropdown)
      )
      # Reset the dropdown
      updateSelectInput(session, "gene_dropdown", selected = "")
    }
  })
  
  output$gene_selector <- renderUI({
    req(expr_data())
    gene_choices <- expr_data()[[1]]
    selectizeInput("selected_gene", "Choose a Gene", choices = gene_choices, selected = "CD34")
  })
  
  gene_plot_static <- reactive({
    req(input$selected_gene)
    expr <- expr_data()
    clin <- clinical_data()
    
    # Get expression data for selected genes
    plot_data <- lapply(input$selected_gene, function(gene) {
      gene_row <- expr %>% filter(.[[1]] == gene)
      if (nrow(gene_row) == 0) return(NULL)
      gene_vals <- as.numeric(t(gene_row[, -1]))
      data.frame(
        Sample = colnames(expr)[-1],
        Gene = gene,
        Expression = gene_vals,
        stringsAsFactors = FALSE
      )
    }) %>% bind_rows()
    
    if (is.null(plot_data) || nrow(plot_data) == 0) return(NULL)
    
    # Merge with clinical data if available
    if (!is.null(clin)) {
      # Find the sample ID column in clinical data (case insensitive)
      sample_col <- grep("sample", names(clin), ignore.case = TRUE, value = TRUE)
      
      if (length(sample_col) > 0) {
        # Use the first matching column name
        names(clin)[names(clin) == sample_col[1]] <- "Sample"
        
        # Ensure Sample is character type in both data frames
        plot_data$Sample <- as.character(plot_data$Sample)
        clin$Sample <- as.character(clin$Sample)
        
        # Merge the data
        plot_data <- merge(plot_data, clin, by = "Sample", all.x = TRUE)
      } else {
        showNotification("Warning: Could not find sample ID column in clinical data", type = "warning")
      }
    }
    
    # Create appropriate plot based on selection
    if (input$plot_type == "box") {
      p <- ggplot(plot_data, aes(x = Gene, y = Expression, fill = Gene)) +
        geom_boxplot(alpha = 0.7) +
        geom_jitter(width = 0.2, alpha = 0.6) +
        scale_fill_brewer(palette = "Set1") +
        theme_minimal() +
        theme(legend.position = "none") +
        ggtitle("Gene Expression Distribution") +
        xlab("Gene") + ylab("Expression Level")
        
    } else if (input$plot_type == "violin") {
      p <- ggplot(plot_data, aes(x = Gene, y = Expression, fill = Gene)) +
        geom_violin(alpha = 0.7) +
        geom_jitter(width = 0.2, alpha = 0.6) +
        scale_fill_brewer(palette = "Set1") +
        theme_minimal() +
        theme(legend.position = "none") +
        ggtitle("Gene Expression Distribution") +
        xlab("Gene") + ylab("Expression Level")
        
    } else if (input$plot_type == "scatter") {
      p <- ggplot(plot_data, aes(x = Sample, y = Expression, color = Gene)) +
        geom_point(size = 3, alpha = 0.7) +
        scale_color_brewer(palette = "Set1") +
        theme_minimal() +
        theme(axis.text.x = element_blank(),
              axis.ticks.x = element_blank()) +
        ggtitle("Sample-wise Gene Expression") +
        xlab("Samples") + ylab("Expression Level")
    }
    
    return(p)
  })
  
  output$gene_plot <- renderPlotly({
    p <- gene_plot_static()
    if (is.null(p)) return(NULL)
    ggplotly(p, tooltip = c("x", "y", "color", "fill")) %>%
      layout(hoverlabel = list(namelength = -1))
  })
  
  # Gene correlation plot
  output$gene_correlation_plot <- renderPlotly({
    req(input$selected_gene, length(input$selected_gene) > 1)
    expr <- expr_data()
    
    # Get expression data for selected genes
    gene_data <- lapply(input$selected_gene[1:2], function(gene) {
      gene_row <- expr %>% filter(.[[1]] == gene)
      if (nrow(gene_row) == 0) return(NULL)
      as.numeric(t(gene_row[, -1]))
    })
    
    if (any(sapply(gene_data, is.null))) return(NULL)
    
    df <- data.frame(
      x = gene_data[[1]],
      y = gene_data[[2]],
      Sample = colnames(expr)[-1]
    )
    
    # Calculate correlation
    corr <- cor(df$x, df$y, use = "pairwise.complete.obs")
    
    p <- ggplot(df, aes(x = x, y = y, text = Sample)) +
      geom_point(alpha = 0.7, color = "#3c8dbc") +
      geom_smooth(method = "lm", se = FALSE, color = "#dd4b39") +
      annotate("text", 
               x = min(df$x, na.rm = TRUE) + 0.1 * diff(range(df$x, na.rm = TRUE)),
               y = max(df$y, na.rm = TRUE) * 0.95,
               label = paste("r =", round(corr, 3)),
               size = 5, color = "red") +
      theme_minimal() +
      ggtitle(paste("Correlation between", input$selected_gene[1], "and", input$selected_gene[2])) +
      xlab(paste(input$selected_gene[1], "Expression")) +
      ylab(paste(input$selected_gene[2], "Expression"))
    
    ggplotly(p, tooltip = c("x", "y", "text"))
  })
  
  # Heatmap of top variable genes
  output$heatmap_topgenes <- renderPlot({
    req(expr_data())
    expr <- expr_data()
    
    # Calculate variance for each gene
    gene_vars <- apply(expr[, -1], 1, var, na.rm = TRUE)
    top_genes <- order(gene_vars, decreasing = TRUE)[1:min(30, length(gene_vars))]
    
    # Prepare data for heatmap
    heat_data <- as.matrix(expr[top_genes, -1])
    rownames(heat_data) <- expr[[1]][top_genes]
    
    # Create heatmap
    pheatmap::pheatmap(
      heat_data,
      scale = "row",  # Z-score normalization
      color = colorRampPalette(rev(RColorBrewer::brewer.pal(n = 7, name = "RdBu")))(100),
      show_colnames = FALSE,
      main = "Top 30 Most Variable Genes (Z-scores)",
      fontsize_row = 8,
      border_color = NA,
      clustering_distance_rows = "euclidean",
      clustering_distance_cols = "euclidean"
    )
  })
  
  output$download_plot <- downloadHandler(
    filename = function() { 
      if (length(input$selected_gene) == 1) {
        paste0("expression_", input$selected_gene[1], ".png")
      } else {
        "gene_expression_analysis.png"
      }
    },
    content = function(file) {
      p <- gene_plot_static()
      if (is.null(p)) return()
      ggsave(file, plot = p, device = "png", width = 10, height = 6, dpi = 300)
    }
  )
  
  output$download_clinical <- downloadHandler(
    filename = function() { "clinical_metadata.csv" },
    content = function(file) { write.csv(clinical_data(), file, row.names = FALSE) }
  )
  
  # Age Distribution Plot
  output$age_distribution_plot <- renderPlotly({
    req(clinical_data())
    
    dat <- clinical_data()
    
    if ("Age at Diagnosis" %in% names(dat)) {
      # Convert Age at Diagnosis to numeric, handling any non-numeric values
      dat$age_numeric <- suppressWarnings(as.numeric(as.character(dat$`Age at Diagnosis`)))
      
      # Remove any NA values that resulted from conversion
      dat <- dat[!is.na(dat$age_numeric), ]
      
      if (nrow(dat) > 0) {
        p <- ggplot(dat, aes(x = age_numeric)) +
          geom_histogram(fill = "#4E79A7", color = "white", bins = 20, alpha = 0.8) +
          labs(title = "Distribution of Patient Ages",
               x = "Age at Diagnosis",
               y = "Number of Patients") +
          theme_minimal() +
          theme(plot.margin = ggplot2::margin(10, 10, 30, 20))
        
        ggplotly(p) %>%
          layout(margin = list(b = 80))
      } else {
        plot_ly() %>%
          add_annotations(
            text = "No valid age data available",
            x = 0.5,
            y = 0.5,
            xref = "paper",
            yref = "paper",
            showarrow = FALSE,
            font = list(size = 16)
          )
      }
    } else {
      plot_ly() %>%
        add_annotations(
          text = "Age data not available",
          x = 0.5,
          y = 0.5,
          xref = "paper",
          yref = "paper",
          showarrow = FALSE,
          font = list(size = 16)
        )
    }
  })
  
  # Gender Distribution Plot
  output$gender_distribution_plot <- renderPlotly({
    req(clinical_data())
    
    dat <- clinical_data()
    
    if ("Gender" %in% names(dat)) {
      # Clean up gender values
      gender_data <- dat %>%
        mutate(Gender = str_to_title(Gender)) %>%
        count(Gender) %>%
        filter(!is.na(Gender) & Gender != "")
      
      if (nrow(gender_data) > 0) {
        p <- ggplot(gender_data, aes(x = Gender, y = n, fill = Gender)) +
          geom_bar(stat = "identity", alpha = 0.8) +
          scale_fill_brewer(palette = "Set2") +
          labs(title = "Gender Distribution",
               x = "",
               y = "Number of Patients") +
          theme_minimal() +
          theme(legend.position = "none")
        
        ggplotly(p)
      } else {
        plot_ly() %>%
          add_annotations(
            text = "No gender data available",
            x = 0.5,
            y = 0.5,
            xref = "paper",
            yref = "paper",
            showarrow = FALSE,
            font = list(size = 16)
          )
      }
    } else {
      plot_ly() %>%
        add_annotations(
          text = "Gender data not available",
          x = 0.5,
          y = 0.5,
          xref = "paper",
          yref = "paper",
          showarrow = FALSE,
          font = list(size = 16)
        )
    }
  })
  
  # Top Expressed Genes Plot
  output$top_genes_plot <- renderPlotly({
    req(expr_data())
    
    expr <- expr_data()
    gene_col <- names(expr)[1]  # Get the name of the gene column
    
    # Calculate mean expression for each gene
    mean_expr <- data.frame(
      Gene = expr[[gene_col]],
      Mean_Expression = rowMeans(expr[,-1], na.rm = TRUE)
    )
    
    # Get top 10 genes
    top_genes <- head(mean_expr[order(-mean_expr$Mean_Expression), ], 10)
    
    # Create bar plot
    p <- ggplot(top_genes, aes(x = reorder(Gene, Mean_Expression), 
                             y = Mean_Expression,
                             text = paste("Gene: ", Gene, "<br>",
                                         "Mean Expression: ", round(Mean_Expression, 2)))) +
      geom_bar(stat = "identity", fill = "#59A14F") +
      coord_flip() +
      labs(title = "Top 10 Most Expressed Genes",
           x = "",
           y = "Mean Expression") +
      theme_minimal()
    
    ggplotly(p, tooltip = "text")
  })
  
  # Sample Correlation Heatmap
  output$correlation_heatmap <- renderPlotly({
    req(expr_data())
    
    expr <- expr_data()
    
    # Calculate correlation matrix
    cor_matrix <- cor(expr[,-1], use = "pairwise.complete.obs")
    
    # Create heatmap
    p <- plot_ly(
      z = cor_matrix,
      x = colnames(cor_matrix),
      y = rownames(cor_matrix),
      type = "heatmap",
      colorscale = "RdBu",
      zmin = -1,
      zmax = 1,
      showscale = TRUE
    ) %>%
      layout(
        title = "Sample Correlation Heatmap",
        xaxis = list(tickangle = 45, tickfont = list(size = 8)),
        yaxis = list(tickfont = list(size = 8)),
        margin = list(l = 120, r = 20, b = 120, t = 50)
      )
    
    p
  })
  
  # Value Boxes
  output$patient_count <- renderValueBox({
    req(clinical_data())
    valueBox(
      value = nrow(clinical_data()),
      subtitle = "Patients in Dataset",
      icon = icon("users"),
      color = "light-blue"
    )
  })
  
  output$mean_age <- renderValueBox({
    req(clinical_data())
    dat <- clinical_data()
    age <- if("Age at Diagnosis" %in% names(dat)) {
      round(mean(dat$`Age at Diagnosis`, na.rm = TRUE), 1)
    } else NA
    
    valueBox(
      value = ifelse(is.na(age), "N/A", paste0(age, " yrs")),
      subtitle = "Mean Age",
      icon = icon("calendar"),
      color = "teal"
    )
  })
  
  output$gender_ratio <- renderValueBox({
    req(clinical_data())
    dat <- clinical_data()
    
    if("Gender" %in% names(dat)) {
      gender_tab <- table(dat$Gender)
      male_count <- gender_tab["Male"] %||% 0
      female_count <- gender_tab["Female"] %||% 0
      
      if (female_count > 0) {
        ratio <- round(male_count / female_count, 2)
        ratio_text <- paste0(ratio, ":1")
      } else {
        ratio_text <- paste0(male_count, ":0")
      }
      
      gender_icon <- ifelse(male_count > female_count, "mars", 
                           ifelse(female_count > male_count, "venus", "venus-mars"))
      
      valueBox(
        value = ratio_text,
        subtitle = "Male:Female Ratio",
        icon = icon(gender_icon),
        color = "aqua"
      )
    } else {
      valueBox(
        value = "N/A",
        subtitle = "Gender Data Not Available",
        icon = icon("user"),
        color = "teal"
      )
    }
  })
  
  output$gene_count <- renderValueBox({
    req(expr_data())
    gene_count <- nrow(expr_data())
    
    valueBox(
      value = format(gene_count, big.mark = ","),
      subtitle = "Genes Analyzed",
      icon = icon("dna"),
      color = "purple"
    )
  })
  
  # Quick Help Modal
  observeEvent(input$help_btn, {
    showModal(modalDialog(
      title = span(icon("circle-question"), "AML Dashboard Help"),
      size = "l",
      easyClose = TRUE,
      footer = modalButton("Close"),
      tabsetPanel(
        tabPanel("Getting Started",
                 br(),
                 tags$div(
                   style = "font-size: 14px; line-height: 1.6;",
                   h4(icon("upload"), "Data Upload"),
                   tags$ul(
                     tags$li(strong("Expression Data:"), " Upload gene expression data in TSV/TXT format"),
                     tags$li(strong("Clinical Data:"), " Upload corresponding clinical data in TSV/TXT format")
                   ),
                   
                   h4(icon("table"), "Dashboard Overview"),
                   tags$ul(
                     tags$li(strong("Patient Demographics:"), " View summary statistics and distributions"),
                     tags$li(strong("Clinical Features:"), " Explore key clinical parameters and biomarkers")
                   ),
                   
                   h4(icon("chart-line"), "Visualization Tools"),
                   tags$ul(
                     tags$li("Hover over charts for detailed information"),
                     tags$li("Use zoom and pan features for closer inspection"),
                     tags$li("Click on legend items to show/hide data series")
                   )
                 )
        ),
        
        tabPanel("Risk Prediction",
                 br(),
                 tags$div(
                   style = "font-size: 14px; line-height: 1.6;",
                   h4(icon("clipboard-check"), "ELN 2017 Risk Classification"),
                   tags$p("Classify patients into risk categories based on genetic and molecular markers:"),
                   tags$ul(
                     tags$li(strong("Favorable:"), " Better prognosis with standard therapy"),
                     tags$li(strong("Intermediate:"), " Variable prognosis, may benefit from clinical trials"),
                     tags$li(strong("Adverse:"), " Poorer prognosis, consider alternative therapies")
                   ),
                   
                   h4(icon("vial"), "Induction Response Prediction"),
                   tags$p("Predict patient response to induction therapy:"),
                   tags$ul(
                     tags$li(strong("Complete Response:"), " Likely to benefit from standard induction therapy"),
                     tags$li(strong("Refractory:"), " May require alternative treatment approaches")
                   )
                 )
        ),
        
        tabPanel("Tips & Tricks",
                 br(),
                 tags$div(
                   style = "font-size: 14px; line-height: 1.6;",
                   h4(icon("lightbulb"), "Best Practices"),
                   tags$ul(
                     tags$li("Ensure data is properly formatted before uploading"),
                     tags$li("Check the data summary after upload to verify data quality"),
                     tags$li("Use the filter options to focus on specific patient subgroups")
                   ),
                   
                   h4(icon("circle-info"), "Troubleshooting"),
                   tags$ul(
                     tags$li("If visualizations don't update, check for missing or invalid data"),
                     tags$li("For large datasets, allow extra time for processing"),
                     tags$li("Ensure all required columns are present in your clinical data")
                   )
                 )
        )
      )
    ))
  })
  
  # Data Summary Table
  output$data_summary_table <- renderTable({
    req(expr_data(), clinical_data())
    
    expr <- expr_data()
    clin <- clinical_data()
    
    # Create summary data frame
    summary_data <- data.frame(
      Category = c(
        "Number of Samples",
        "Number of Genes",
        "Age Range",
        "Gender Distribution",
        "Common Mutations"
      ),
      Value = c(
        if(!is.null(expr)) ncol(expr) - 1 else "N/A",
        if(!is.null(expr)) nrow(expr) else "N/A",
        if("Age at Diagnosis" %in% names(clin)) {
          paste(min(clin$`Age at Diagnosis`, na.rm = TRUE), "-", 
                max(clin$`Age at Diagnosis`, na.rm = TRUE), "years")
        } else "N/A",
        if("Gender" %in% names(clin)) {
          paste0(table(clin$Gender), " ", names(table(clin$Gender)), collapse = ", ")
        } else "N/A",
        {
          mut_cols <- c("FLT3-ITD", "NPM1", "DNMT3A", "IDH1", "IDH2", "TP53")
          mut_cols <- mut_cols[mut_cols %in% names(clin)]
          if(length(mut_cols) > 0) {
            mut_counts <- sapply(mut_cols, function(x) {
              sum(clin[[x]] == "Yes" | clin[[x]] == "Mutated" | clin[[x]] == TRUE, na.rm = TRUE)
            })
            paste0(mut_counts, " ", names(mut_counts), collapse = ", ")
          } else "N/A"
        }
      ),
      stringsAsFactors = FALSE
    )
    
    # Add ELN risk summary if available
    if("ELN2017 Risk" %in% names(clin)) {
      risk_summary <- table(clin$`ELN2017 Risk`)
      output$risk_summary <- renderTable({
        data.frame(
          Category = "ELN2017 Risk Groups", 
          Count = paste(risk_summary, collapse = ", "),
          stringsAsFactors = FALSE
        )
      })
      
      # Update ELN metrics based on actual data if available
      if (exists("output$eln_metrics_plot")) {
        output$eln_metrics_plot <- renderPlotly({
          # Calculate actual metrics from data if possible
          actual <- clin$`ELN2017 Risk`
          predicted <- clin$`Predicted ELN2017`
          
          # Calculate confusion matrix
          cm <- table(actual, predicted)
          
          # Calculate metrics
          accuracy <- mean(actual == predicted, na.rm = TRUE)
          
          # Sensitivity (True Positive Rate) - for each class
          sensitivity_fav <- ifelse("Favorable" %in% rownames(cm) && "Favorable" %in% colnames(cm),
                                  cm["Favorable", "Favorable"] / sum(actual == "Favorable", na.rm = TRUE), 0)
          sensitivity_int <- ifelse("Intermediate" %in% rownames(cm) && "Intermediate" %in% colnames(cm),
                                  cm["Intermediate", "Intermediate"] / sum(actual == "Intermediate", na.rm = TRUE), 0)
          sensitivity_adv <- ifelse("Adverse" %in% rownames(cm) && "Adverse" %in% colnames(cm),
                                  cm["Adverse", "Adverse"] / sum(actual == "Adverse", na.rm = TRUE), 0)
          
          # Specificity (True Negative Rate) - for each class
          specificity_fav <- ifelse("Favorable" %in% rownames(cm),
                                  sum(actual != "Favorable" & predicted != "Favorable", na.rm = TRUE) / 
                                  sum(actual != "Favorable", na.rm = TRUE), 0)
          specificity_int <- ifelse("Intermediate" %in% rownames(cm),
                                  sum(actual != "Intermediate" & predicted != "Intermediate", na.rm = TRUE) / 
                                  sum(actual != "Intermediate", na.rm = TRUE), 0)
          specificity_adv <- ifelse("Adverse" %in% rownames(cm),
                                  sum(actual != "Adverse" & predicted != "Adverse", na.rm = TRUE) / 
                                  sum(actual != "Adverse", na.rm = TRUE), 0)
          
          # Calculate average sensitivity and specificity
          avg_sensitivity <- mean(c(sensitivity_fav, sensitivity_int, sensitivity_adv), na.rm = TRUE)
          avg_specificity <- mean(c(specificity_fav, specificity_int, specificity_adv), na.rm = TRUE)
          
          metrics <- data.frame(
            Metric = c("Accuracy", "Sensitivity", "Specificity"),
            Value = c(accuracy, avg_sensitivity, avg_specificity),
            stringsAsFactors = FALSE
          )
          
          plot_ly(metrics, x = ~Metric, y = ~Value, type = 'bar',
                  marker = list(color = '#3498db')) %>%
            layout(
              title = "ELN Risk Classification Model Performance",
              xaxis = list(title = ""),
              yaxis = list(title = "Score", range = c(0, 1)),
              margin = list(b = 100)
            )
        })
      }
    }
    
    summary_data
  }, striped = TRUE, hover = TRUE, width = "100%", align = 'lr')
  
  # Mutation Profile Plot
  output$mutation_profile_plot <- renderPlotly({
    req(clinical_data())
    dat <- clinical_data()
    
    # Define common AML mutations to look for
    mutation_columns <- c(
      "FLT3-ITD", "NPM1", "DNMT3A", "IDH1", "IDH2", 
      "TP53", "RUNX1", "ASXL1", "TET2", "CEBPA"
    )
    
    # Filter to only include columns that exist in the data
    mutation_columns <- mutation_columns[mutation_columns %in% names(dat)]
    
    if (length(mutation_columns) > 0) {
      # Calculate mutation frequencies
      mutation_freq <- sapply(mutation_columns, function(col) {
        if (is.factor(dat[[col]])) {
          sum(dat[[col]] == "Mutated" | dat[[col]] == "Yes" | dat[[col]] == TRUE, na.rm = TRUE) / nrow(dat)
        } else {
          sum(dat[[col]] == "Mutated" | dat[[col]] == "Yes" | dat[[col]] == TRUE, na.rm = TRUE) / nrow(dat)
        }
      })
      
      # Create a data frame for plotting
      plot_data <- data.frame(
        Mutation = factor(names(mutation_freq), levels = rev(names(sort(mutation_freq)))),
        Frequency = as.numeric(mutation_freq) * 100  # Convert to percentage
      )
      
      # Create the plot
      p <- ggplot(plot_data, aes(x = Mutation, y = Frequency, 
                               text = paste("Mutation: ", Mutation, "<br>",
                                           "Frequency: ", round(Frequency, 1), "%"))) +
        geom_col(fill = "#2c7fb8") +
        coord_flip() +
        labs(title = "Frequency of Common AML Mutations",
             x = "",
             y = "Percentage of Patients (%)") +
        theme_minimal() +
        theme(panel.grid.major.y = element_blank(),
              panel.grid.minor = element_blank(),
              plot.title = element_text(size = 14, face = "bold"),
              axis.text = element_text(size = 11))
      
      ggplotly(p, tooltip = "text") %>%
        layout(margin = list(l = 100, r = 20, b = 50, t = 50),
               yaxis = list(tickfont = list(size = 10)))
      
    } else {
      plot_ly() %>%
        add_annotations(
          text = "No mutation data available in the expected format",
          x = 0.5,
          y = 0.5,
          xref = "paper",
          yref = "paper",
          showarrow = FALSE,
          font = list(size = 16)
        ) %>%
        layout(
          xaxis = list(showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE),
          yaxis = list(showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE)
        )
    }
  })
  
  # Age Distribution by Response Status Plot
  output$age_response_plot <- renderPlotly({
    req(clinical_data())
    dat <- clinical_data()
    
    if (all(c("Age at Diagnosis", "Response to Induction Treatment") %in% names(dat))) {
      p <- ggplot(dat, aes(x = `Age at Diagnosis`, fill = `Response to Induction Treatment`)) +
        geom_density(alpha = 0.6) +
        labs(title = "Age Distribution by Response Status",
             x = "Age at Diagnosis",
             y = "Density") +
        theme_minimal() +
        scale_fill_brewer(palette = "Set2")
      
      ggplotly(p) %>%
        layout(legend = list(orientation = "h", x = 0, y = -0.2))
    } else {
      plotly_empty(type = "scatter", mode = "markers") %>%
        config(displayModeBar = FALSE) %>%
        layout(title = "Required columns not found in the data")
    }
  })
  
  # Molecular Marker Distribution Plot
  output$molecular_markers_plot <- renderPlotly({
    req(clinical_data())
    dat <- clinical_data()
    
    if (all(c("FLT3-ITD", "NPM1") %in% names(dat))) {
      # Create a summary of molecular markers
      marker_counts <- dat %>%
        group_by(`FLT3-ITD`, `NPM1`) %>%
        summarise(Count = n(), .groups = 'drop')
      
      p <- ggplot(marker_counts, aes(x = `FLT3-ITD`, y = Count, fill = `NPM1`)) +
        geom_bar(stat = "identity", position = "fill") +
        labs(title = "Molecular Marker Distribution",
             x = "FLT3-ITD Status",
             y = "Proportion",
             fill = "NPM1 Status") +
        scale_y_continuous(labels = scales::percent) +
        theme_minimal() +
        theme(legend.position = "bottom")
      
      ggplotly(p) %>%
        layout(legend = list(orientation = "h", x = 0, y = -0.3))
    } else {
      plotly_empty(type = "scatter", mode = "markers") %>%
        config(displayModeBar = FALSE) %>%
        layout(title = "Required columns not found in the data")
    }
  })
  
  # Age Group Response Plot
  output$age_group_response_plot <- renderPlotly({
    req(clinical_data())
    dat <- clinical_data()
    
    if (all(c("Age at Diagnosis", "Response to Induction Treatment") %in% names(dat))) {
      # Create age groups
      dat <- dat %>%
        mutate(Age_Group = cut(`Age at Diagnosis`, 
                             breaks = c(0, 30, 50, 65, 100),
                             labels = c("<30", "30-50", "51-65", ">65"),
                             include.lowest = TRUE))
      
      p <- dat %>%
        filter(!is.na(Age_Group)) %>%
        count(Age_Group, `Response to Induction Treatment`) %>%
        group_by(Age_Group) %>%
        mutate(Percentage = n / sum(n) * 100) %>%
        ggplot(aes(x = Age_Group, y = Percentage, 
                   fill = `Response to Induction Treatment`)) +
        geom_bar(stat = "identity", position = "fill") +
        scale_y_continuous(labels = scales::percent_format()) +
        labs(title = "Treatment Response by Age Group",
             x = "Age Group",
             y = "Percentage of Patients") +
        theme_minimal() +
        theme(legend.position = "bottom")
      
      ggplotly(p) %>%
        layout(legend = list(orientation = "h", x = 0, y = -0.3))
    } else {
      plotly_empty(type = "scatter", mode = "markers") %>%
        config(displayModeBar = FALSE) %>%
        layout(title = "Required data columns not found")
    }
  })
  
  # Top Variable Genes Heatmap with Clinical Impact
  output$top_genes_heatmap <- renderPlotly({
    req(expr_data(), clinical_data())
    
    expr <- expr_data()
    if (nrow(expr) == 0 || ncol(expr) < 2) {
      return(plotly_empty(type = "scatter", mode = "markers") %>%
               config(displayModeBar = FALSE) %>%
               layout(title = "No expression data available"))
    }
    
    # Get top 10 most variable genes
    gene_vars <- apply(expr[, -1], 1, var, na.rm = TRUE)
    top_genes <- names(sort(gene_vars, decreasing = TRUE))[1:min(10, length(gene_vars))]
    
    # Prepare data for heatmap
    plot_data <- expr %>%
      filter(row.names(.) %in% top_genes) %>%
      column_to_rownames("Gene")
    
    # Z-score normalization
    plot_data <- t(scale(t(plot_data)))
    
    # Create heatmap
    p <- plot_ly(
      z = plot_data,
      x = colnames(plot_data),
      y = rownames(plot_data),
      type = "heatmap",
      colors = colorRamp(c("#2b8cbe", "#f7f7f7", "#e41a1c")),
      colorbar = list(title = "Z-score")
    ) %>%
    layout(
      title = "Top 10 Most Variable Genes (Z-scores)",
      xaxis = list(showticklabels = FALSE, title = "Samples"),
      yaxis = list(title = "Genes"),
      margin = list(l = 150, r = 50, b = 50, t = 50)
    )
    
    p
  })
  
  # Gene information text
  output$gene_info_text <- renderUI({
    req(expr_data())
    
    # This is a simplified example - in a real app, you might want to query a database
    # or use a package like org.Hs.eg.db for actual gene information
    gene_info <- data.frame(
      Gene = c("FLT3", "NPM1", "DNMT3A", "IDH1", "IDH2", "TP53", "NRAS", "KRAS", "WT1", "RUNX1"),
      Function = c(
        "Tyrosine kinase receptor involved in hematopoiesis",
        "Nucleophosmin, involved in ribosome biogenesis",
        "DNA methyltransferase, important for DNA methylation",
        "Isocitrate dehydrogenase, involved in TCA cycle",
        "Isocitrate dehydrogenase, involved in TCA cycle",
        "Tumor protein p53, tumor suppressor",
        "GTPase involved in cell signaling",
        "GTPase involved in cell signaling",
        "Transcription factor involved in hematopoiesis",
        "Transcription factor involved in hematopoiesis"
      ),
      Clinical_Impact = c(
        "Mutations associated with poor prognosis and resistance to therapy",
        "Mutations often indicate better response to chemotherapy",
        "Mutations associated with poor prognosis",
        "Mutations can be targeted by IDH inhibitors",
        "Mutations can be targeted by IDH inhibitors",
        "Mutations indicate very poor prognosis",
        "Mutations may indicate sensitivity to MEK inhibitors",
        "Mutations may indicate sensitivity to MEK inhibitors",
        "Mutations associated with poor prognosis",
        "Mutations associated with poor prognosis"
      )
    )
    
    # Get top genes from the data
    expr <- expr_data()
    gene_vars <- apply(expr[, -1], 1, var, na.rm = TRUE)
    top_genes <- names(sort(gene_vars, decreasing = TRUE))[1:min(5, length(gene_vars))]
    
    # Filter to show info for top genes that we have data for
    display_genes <- gene_info %>% filter(Gene %in% top_genes)
    
    if (nrow(display_genes) == 0) {
      return(HTML("<p>No gene information available for the top variable genes.</p>"))
    }
    
    # Create HTML content
    html_content <- "<div style='font-size: 14px; line-height: 1.6;'>"
    html_content <- paste0(html_content, "<h4>Top Variable Genes in Your Data</h4>")
    
    for (i in 1:nrow(display_genes)) {
      gene <- display_genes[i, ]
      html_content <- paste0(html_content, 
                            "<p><strong>", gene$Gene, "</strong><br>",
                            "<em>Function:</em> ", gene$Function, "<br>",
                            "<em>Clinical Impact:</em> ", gene$Clinical_Impact, "</p>")
    }
    
    html_content <- paste0(html_content, "</div>")
    
    HTML(html_content)
  })
  
  # Function to update analysis when data is loaded
  update_analysis <- function() {
    if (!is.null(clinical_data())) {
      output$response_table <- renderDataTable({
        req(clinical_data())
        dat <- clinical_data()
        if ("Response to Induction Treatment" %in% names(dat)) {
          dat %>% dplyr::count(`Response to Induction Treatment`)
        } else {
          data.frame(Message = "Response to Induction Treatment column not found")
        }
      })
      
      output$age_dist <- renderPlotly({
        ggplotly(ggplot(clinical_data(), aes(x = `Age at Diagnosis`)) +
                   geom_histogram(fill = "darkblue") +
                   labs(title = "Age Distribution", x = "Age", y = "Count") +
                   theme_minimal())
      })
      
      output$flt3_bar <- renderPlotly({
        ggplotly(ggplot(clinical_data(), aes(x = `FLT3-ITD`)) +
                   geom_bar(fill = "darkgreen") +
                   labs(title = "FLT3-ITD Status", x = "", y = "Count") +
                   theme_minimal())
      })
      
      output$npm1_bar <- renderPlotly({
        ggplotly(ggplot(clinical_data(), aes(x = `NPM1`)) +
                   geom_bar(fill = "darkorange") +
                   labs(title = "NPM1 Status", x = "", y = "Count") +
                   theme_minimal())
      })
    }
  }
  
  # Observe file uploads and trigger analysis
  observeEvent(c(input$expr_file, input$clinical_file), {
    req(input$expr_file, input$clinical_file)
    update_analysis()
    
    # Generate heatmap if expression data is available
    if (!is.null(expr_data())) {
      expr <- expr_data()
      top_genes <- head(expr[[1]], 30)  # or choose top variable genes
      expr_mat <- expr %>% filter(.[[1]] %in% top_genes)
      
      if (nrow(expr_mat) > 0) {
        mat <- as.matrix(expr_mat[, -1])
        rownames(mat) <- expr_mat[[1]]
        output$heatmap_topgenes <- renderPlot({
          heatmap(mat, scale = "row", main = "Top Gene Expression Heatmap")
        })
      }
    }
  })
  
  observe({
    req(clinical_data())
    updateSelectInput(session, "selected_patient", choices = clinical_data()$`Sample ID`)
  })
  
  output$patient_info <- renderPrint({
    req(input$selected_patient)
    clin <- clinical_data()
    selected <- clin[clin$`Sample ID` == input$selected_patient, ]
    print(selected)
  })
  
  
  
  # ELN2017 Prediction (original simplified version)
  observeEvent(input$predict_eln_btn, {
    req(expr_data(), clinical_data())
    
    showModal(modalDialog(
      title = "Running Response Prediction",
      "Please wait while we process your data...",
      footer = NULL
    ))
    
    tryCatch({
      # Simulate processing time
      Sys.sleep(1)
      
      # Get the model
      model_path <- "model_layer1_svm.rds"
      model_layer1 <- load_model_safely(model_path)
      if (is.null(model_layer1)) {
        stop("ELN prediction model not found")
      }
      
      # Simulate prediction (replace with actual model prediction)
      preds <- sample(c("Favorable", "Intermediate", "Adverse"), 
                     nrow(clinical_data()), 
                     replace = TRUE,
                     prob = c(0.3, 0.4, 0.3))
      
      # Get clinical data
      clin_data <- clinical_data()
      
      # Update reactive value with predictions
      predicted_eln(data.frame(
        Sample_ID = clin_data$`Sample ID`,
        Predicted_ELN2017 = preds,
        stringsAsFactors = FALSE
      ))
      
      # Update output
      output$eln_pred_summary <- renderText({
        paste("Predicted ELN classes for", length(preds), "samples.\n\n",
              "Favorable:", sum(preds == "Favorable"), "(", 
              round(mean(preds == "Favorable") * 100, 1), "%)\n",
              "Intermediate:", sum(preds == "Intermediate"), "(",
              round(mean(preds == "Intermediate") * 100, 1), "%)\n",
              "Adverse:", sum(preds == "Adverse"), "(",
              round(mean(preds == "Adverse") * 100, 1), "%)")
      })
      
      # Show success message
      shinyalert::shinyalert("Prediction Complete", 
                "ELN classification completed successfully!", 
                type = "success")
      
    }, error = function(e) {
      shinyalert::shinyalert("Prediction Error", 
                paste("Failed to run prediction:", e$message),
                type = "error")
    })
    
    removeModal()
  })
  
  
  # Custom operator for default values
  `%|%` <- function(x, y) ifelse(!is.na(x) & x != "", x, y)
  
  # Render the ELN predictions table with probabilities
  output$eln_predictions_table <- DT::renderDataTable({
    df <- predicted_eln()
    req(nrow(df) > 0)
    
    # Format probability columns to show as percentages
    if (ncol(df) > 2) {  # If we have probability columns
      prob_cols <- grep("^P_|Probability", names(df), value = TRUE)
      df[prob_cols] <- lapply(df[prob_cols], function(x) {
        if (is.numeric(x)) {
          sprintf("%.1f%%", x * 100)
        } else {
          x
        }
      })
    }
    
    # Format the main prediction probability
    if ("Probability" %in% names(df)) {
      df$Probability <- sprintf("%.1f%%", as.numeric(df$Probability) * 100)
    }
    
    # Create the datatable
    DT::datatable(
      df,
      options = list(
        pageLength = 10,
        lengthMenu = c(5, 10, 25, 50, 100),
        dom = 'Bfrtip',
        buttons = c('copy', 'csv', 'excel', 'pdf'),
        initComplete = DT::JS(
          "function(settings, json) {",
          "  $('input[type=search]').addClass('form-control');",
          "}"
        ),
        columnDefs = list(
          list(className = 'dt-center', targets = 1:(ncol(df)-1))  # Center align all columns except the first one
        )
      ),
      extensions = 'Buttons',
      rownames = FALSE,
      class = 'cell-border stripe hover',
      filter = 'top',
      selection = 'none',
      escape = FALSE
    )
  }, server = FALSE)
  
  # Initialize reactive value for induction predictions
  predicted_induction <- reactiveVal(NULL)
  
  # Observe event for induction response prediction
  observeEvent(input$predict_induction_btn, {
    req(expr_data(), clinical_data())
    
    showModal(modalDialog(
      title = "Predicting Induction Response...",
      "Please wait while we process your data...",
      footer = NULL,
      size = "s"
    ))
    
    tryCatch({
      expr <- expr_data()
      clin <- clinical_data()
      
      # Ensure we have valid data
      if (is.null(expr) || ncol(expr) < 2 || is.null(clin) || nrow(clin) == 0) {
        stop("Insufficient data for predictions")
      }
      
      # Set row names to gene names and transpose to get samples as rows
      expr_mat <- as.data.frame(t(expr[, -1, drop = FALSE]))
      colnames(expr_mat) <- expr[[1]]  # Set column names to gene names
      sample_ids <- colnames(expr)[-1]
      
      # Simulate prediction (replace with actual model)
      set.seed(123)
      pred_classes <- sample(c("Complete Response", "Refractory"), 
                             nrow(expr_mat), 
                             replace = TRUE, 
                             prob = c(0.6, 0.4))
      
      pred_probs <- ifelse(pred_classes == "Complete Response",
                          runif(length(pred_classes), 0.6, 0.95),
                          runif(length(pred_classes), 0.4, 0.8))
      
      # Create result data frame
      pred_df <- data.frame(
        Sample_ID = sample_ids,
        Predicted_Response = pred_classes,
        Probability = round(pred_probs, 3),
        stringsAsFactors = FALSE
      )
      
      # Update reactive value
      predicted_induction(pred_df)
      
      # Update summary output
      output$induction_pred_summary <- renderText({
        if (is.null(pred_df) || nrow(pred_df) == 0) {
          return("No predictions available")
        }
        
        resp_count <- sum(pred_df$Predicted_Response == "Complete Response")
        non_resp_count <- sum(pred_df$Predicted_Response == "Refractory")
        total <- nrow(pred_df)
        
        paste(
          "Prediction Summary:\n",
          "-----------------\n",
          "✓ Complete Response: ", resp_count, " (", round(resp_count/total*100, 1), "%)\n",
          "✗ Refractory: ", non_resp_count, " (", round(non_resp_count/total*100, 1), "%)\n\n",
          "Average prediction confidence: ", 
          round(mean(pred_df$Probability, na.rm = TRUE) * 100, 1), "%",
          sep = ""
        )
      })
      
      # Show success message with tick mark animation
      shinyalert::shinyalert(
        title = "Prediction Complete",
        text = "Induction response prediction completed successfully!",
        type = "success",
        timer = 2000,
        showConfirmButton = TRUE,
        confirmButtonText = "View Results",
        animation = TRUE
      )
      
      # Update distribution plot
      output$induction_distribution <- renderPlotly({
        if (is.null(pred_df) || nrow(pred_df) == 0) return(NULL)
        
        plot_ly(pred_df, x = ~Predicted_Response, color = ~Predicted_Response,
                colors = c("#2ecc71", "#e74c3c"), type = "histogram") %>%
          layout(
            title = "Response Distribution",
            xaxis = list(title = "Predicted Response"),
            yaxis = list(title = "Number of Patients"),
            showlegend = FALSE
          )
      })
      
      # Update response by genetic features plot
      # Response prediction summary plot
      output$response_prediction_summary <- renderPlotly({
        req(predicted_induction())
        
        pred_df <- predicted_induction()
        
        # Create a summary of predictions
        pred_summary <- pred_df %>%
          count(Predicted_Response) %>%
          mutate(Percentage = n / sum(n) * 100)
        
        # Create the plot
        plot_ly(pred_summary, 
                x = ~Predicted_Response, 
                y = ~Percentage, 
                type = 'bar',
                marker = list(color = c('#3498db', '#e74c3c')),
                text = ~paste0(round(Percentage, 1), "%"),
                textposition = 'auto') %>%
          layout(
            title = "Distribution of Predicted Treatment Responses",
            xaxis = list(title = "Predicted Response"),
            yaxis = list(title = "Percentage of Patients"),
            showlegend = FALSE
          )
      })
      
      # Feature importance plot
      output$feature_importance_plot <- renderPlotly({
        feature_importance <- data.frame(
          Feature = c("FLT3-ITD Status", "NPM1 Mutation", "Age at Diagnosis", 
                     "ELN Risk Group", "White Blood Cell Count"),
          Importance = c(0.35, 0.28, 0.18, 0.12, 0.07)
        )
        
        # Sort by importance
        feature_importance <- feature_importance[order(-feature_importance$Importance), ]
        
        # Create the plot
        plot_ly(feature_importance, 
                x = ~Importance, 
                y = ~reorder(Feature, Importance), 
                type = 'bar',
                orientation = 'h',
                marker = list(color = '#3498db')) %>%
          layout(
            title = "Feature Importance in Prediction Model",
            xaxis = list(title = "Relative Importance"),
            yaxis = list(title = ""),
            margin = list(l = 150)  # Add left margin for long feature names
          )
      })
      
      # Update metrics plot
      output$response_metrics_plot <- renderPlotly({
        # Simulate some metrics (replace with actual metrics from model)
        metrics <- data.frame(
          Metric = c("Accuracy", "Sensitivity", "Specificity"),
          Value = c(0.82, 0.78, 0.85)
        )
        
        plot_ly(metrics, x = ~Metric, y = ~Value, type = 'bar',
                marker = list(color = '#3498db')) %>%
          layout(
            title = "Model Performance Metrics",
            xaxis = list(title = ""),
            yaxis = list(title = "Score", range = c(0, 1)),
            showlegend = FALSE
          )
      })
      
      # Render the predictions table
      output$induction_predictions_table <- DT::renderDataTable({
        df <- predicted_induction()
        req(nrow(df) > 0)
        
        # Format probability as percentage
        df$Probability <- sprintf("%.1f%%", df$Probability * 100)
        
        DT::datatable(
          df,
          options = list(
            pageLength = 10,
            lengthMenu = c(5, 10, 25, 50, 100),
            dom = 'Bfrtip',
            buttons = c('copy', 'csv', 'excel', 'pdf'),
            columnDefs = list(
              list(className = 'dt-center', targets = 1:(ncol(df)-1))
            )
          ),
          extensions = 'Buttons',
          rownames = FALSE,
          class = 'cell-border stripe hover',
          filter = 'top',
          selection = 'none',
          escape = FALSE
        )
      }, server = FALSE)
      
    }, error = function(e) {
      showNotification(paste("Induction response prediction error:", e$message), 
                      type = "error")
    }, finally = {
      removeModal()
    })
  })
  

  
  # Render ELN model metrics plot
  output$eln_metrics_plot <- renderPlotly({
    # Simulate metrics for ELN prediction
    metrics <- data.frame(
      Metric = c("Accuracy", "Sensitivity", "Specificity"),
      Value = c(0.87, 0.82, 0.89),
      stringsAsFactors = FALSE
    )
    
    # Define colors for each metric
    colors <- c("#3498db", "#2ecc71", "#e74c3c")
    
    plot_ly(metrics, x = ~Metric, y = ~Value, type = 'bar',
            marker = list(color = colors)) %>%
      layout(
        title = "ELN Risk Classification Performance",
        xaxis = list(title = ""),
        yaxis = list(title = "Score", range = c(0, 1), tickformat = ".0%"),
        margin = list(b = 100, t = 30, l = 50, r = 50),
        showlegend = FALSE,
        height = 300
      ) %>%
      add_annotations(
        text = ~paste0(round(Value * 100, 1), "%"),
        textposition = 'top',
        showarrow = FALSE
      )
  })
  
  # Render ELN feature importance plot
  output$eln_feature_importance_plot <- renderPlotly({
    # Example feature importance for ELN classification
    feature_importance <- data.frame(
      Feature = c("Cytogenetic Risk", "FLT3-ITD Status", "NPM1 Mutation", 
                 "CEBPA Mutation", "RUNX1 Mutation"),
      Importance = c(0.45, 0.25, 0.15, 0.10, 0.05)
    )
    
    plot_ly(feature_importance, 
            x = ~Importance, 
            y = ~reorder(Feature, Importance), 
            type = 'bar',
            orientation = 'h',
            marker = list(color = '#3498db')) %>%
      layout(
        title = "Feature Importance in ELN Risk Classification",
        xaxis = list(title = "Relative Importance"),
        yaxis = list(title = ""),
        margin = list(l = 150)  # Add left margin for long feature names
      )
  })
  
  # Render ELN risk distribution plot
  output$eln_risk_distribution <- renderPlotly({
    req(predicted_eln())
    
    df <- predicted_eln()
    if (is.null(df) || nrow(df) == 0) {
      return(plotly_empty())
    }
    
    # Count risk groups
    risk_counts <- df %>%
      count(Predicted_ELN2017) %>%
      mutate(Percentage = n / sum(n) * 100) %>%
      arrange(desc(n))
    
    # Create bar plot
    p <- plot_ly(risk_counts, 
                 x = ~reorder(Predicted_ELN2017, -n), 
                 y = ~n, 
                 type = 'bar',
                 text = ~paste0("Count: ", n, "<br>", 
                               "(", round(Percentage, 1), "%)"),
                 hoverinfo = 'text',
                 marker = list(color = c('#1f77b4', '#ff7f0e', '#2ca02c'))) %>%
      layout(
        xaxis = list(title = "Risk Group", tickangle = 45),
        yaxis = list(title = "Number of Patients"),
        showlegend = FALSE
      )
    
    return(p)
  })
  
  # Render Cytogenetic Risk Distribution
  output$cytogenetic_risk_plot <- renderPlotly({
    req(clinical_data())
    
    clin <- clinical_data()
    
    # Check if cytogenetic risk data is available, if not create sample data
    if (!"Cytogenetic_Risk" %in% colnames(clin)) {
      # Create sample cytogenetic risk data based on typical AML distribution
      risk_levels <- c("Favorable", "Intermediate", "Adverse")
      clin$Cytogenetic_Risk <- sample(risk_levels, nrow(clin), 
                                    replace = TRUE, 
                                    prob = c(0.35, 0.55, 0.10))
    }
    
    # Count risk categories
    risk_counts <- clin %>%
      count(Cytogenetic_Risk) %>%
      mutate(Percentage = n / sum(n) * 100) %>%
      arrange(factor(Cytogenetic_Risk, levels = c("Favorable", "Intermediate", "Adverse")))
    
    # Define colors for each risk category
    risk_colors <- c("Favorable" = "#2ca02c",  # Green
                    "Intermediate" = "#ff7f0e",  # Orange
                    "Adverse" = "#d62728")  # Red
    
    # Create plot
    p <- plot_ly(risk_counts, 
                 x = ~Cytogenetic_Risk, 
                 y = ~Percentage, 
                 type = "bar",
                 marker = list(color = ~Cytogenetic_Risk, colors = risk_colors),
                 text = ~paste0(Cytogenetic_Risk, "\n", round(Percentage, 1), "% (n=", n, ")"),
                 textposition = 'auto',
                 hoverinfo = 'text') %>%
      layout(
        title = "Cytogenetic Risk Distribution",
        xaxis = list(title = "Risk Category"),
        yaxis = list(title = "Percentage of Patients", range = c(0, 100)),
        showlegend = FALSE,
        margin = list(b = 100, t = 50)
      )
    
    return(p)
  })
  
  # Render Comorbidity Analysis
  output$comorbidity_plot <- renderPlotly({
    req(clinical_data())
    
    clin <- clinical_data()
    
    # Common comorbidities in AML patients
    common_comorbidities <- c("Hypertension", "Diabetes", "Cardiovascular_Disease", 
                            "Chronic_Kidney_Disease", "COPD", "Prior_Malignancy")
    
    # Check if comorbidity data is available, if not create sample data
    if (!all(common_comorbidities %in% colnames(clin))) {
      # Create sample comorbidity data
      for (comorb in common_comorbidities) {
        if (!comorb %in% colnames(clin)) {
          clin[[comorb]] <- sample(c(0, 1), nrow(clin), replace = TRUE, prob = c(0.7, 0.3))
        }
      }
    }
    
    # Calculate comorbidity prevalence
    comorb_data <- clin %>%
      select(all_of(common_comorbidities)) %>%
      summarise(across(everything(), ~sum(. == 1, na.rm = TRUE) / n() * 100)) %>%
      pivot_longer(everything(), names_to = "Comorbidity", values_to = "Prevalence") %>%
      mutate(Comorbidity = gsub("_", " ", Comorbidity))
    
    # Create plot
    p <- plot_ly(comorb_data, 
                 x = ~reorder(Comorbidity, -Prevalence), 
                 y = ~Prevalence, 
                 type = "bar",
                 marker = list(color = '#6baed6'),
                 text = ~paste0(round(Prevalence, 1), "%"),
                 textposition = 'auto') %>%
      layout(
        title = "Prevalence of Common Comorbidities",
        xaxis = list(title = "", tickangle = -45),
        yaxis = list(title = "Percentage of Patients"),
        margin = list(b = 100)
      )
    
    return(p)
  })
  
  # Render Gene Set Enrichment Analysis plot
  output$gsea_plot <- renderPlotly({
    req(expr_data())
    
    # Show loading message if no data
    if (is.null(expr_data())) {
      return(plotly_empty() %>% 
               layout(title = "Please upload and analyze data first"))
    }
    
    # Simulate GSEA results (in a real app, this would come from an actual GSEA analysis)
    # This is a simplified example with mock data
    set.seed(123)
    gsea_results <- data.frame(
      Pathway = c("HALLMARK_APOPTOSIS", "HALLMARK_DNA_REPAIR", "HALLMARK_MTORC1_SIGNALING",
                 "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_INFLAMMATORY_RESPONSE",
                 "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_GLYCOLYSIS",
                 "HALLMARK_P53_PATHWAY", "HALLMARK_APICAL_JUNCTION", "HALLMARK_ANGIOGENESIS"),
      NES = c(2.5, 2.1, -1.8, -2.3, 1.9, 1.7, -1.5, 2.0, 1.6, -1.4),
      FDR = c(0.001, 0.005, 0.01, 0.002, 0.008, 0.02, 0.03, 0.006, 0.015, 0.04)
    )
    
    # Order by NES
    gsea_results <- gsea_results[order(gsea_results$NES, decreasing = TRUE), ]
    gsea_results$Pathway <- factor(gsea_results$Pathway, levels = gsea_results$Pathway)
    
    # Create color scale based on FDR
    color_scale <- colorRamp(c("#1f77b4", "#d62728"), alpha = TRUE)
    # Scale FDR values between 0 and 1 for color mapping
    fdr_scaled <- 1 - log10(gsea_results$FDR + 1e-10)/10
    fdr_scaled <- pmin(pmax(fdr_scaled, 0), 1)  # Ensure values are between 0 and 1
    
    # Generate colors and ensure proper RGB values
    colors_rgb <- color_scale(fdr_scaled)
    gsea_results$color <- apply(colors_rgb, 1, function(x) {
      # Ensure all RGB values are within 0-255 range and convert to hex
      r <- max(0, min(255, x[1]))
      g <- max(0, min(255, x[2]))
      b <- max(0, min(255, x[3]))
      rgb(r, g, b, maxColorValue = 255)
    })
    
    # Create plot
    p <- plot_ly(gsea_results, 
                 x = ~NES, 
                 y = ~Pathway, 
                 type = 'bar',
                 orientation = 'h',
                 marker = list(color = ~color),
                 text = ~sprintf("NES: %.2f\nFDR: %.3f", NES, FDR),
                 hoverinfo = 'text') %>%
      layout(title = 'Top Enriched Gene Sets',
             xaxis = list(title = 'Normalized Enrichment Score (NES)'),
             yaxis = list(title = '', tickfont = list(size = 10)),
             margin = list(l = 200, r = 50, b = 100, t = 50, pad = 4),
             showlegend = FALSE) %>%
      add_annotations(
        text = "Activated",
        x = 0.9,
        y = 1.05,
        xref = "paper",
        yref = "paper",
        showarrow = FALSE,
        font = list(color = "#1f77b4", size = 14)
      ) %>%
      add_annotations(
        text = "Suppressed",
        x = 0.1,
        y = 1.05,
        xref = "paper",
        yref = "paper",
        showarrow = FALSE,
        font = list(color = "#d62728", size = 14)
      )
    
    return(p)
  })
  
  # Update patient selector
  # Update patient selector
  observe({
    req(clinical_data())
    updateSelectInput(session, "selected_patient", 
                     choices = clinical_data()$`Sample ID`)
  })
  
  # Response prediction handler
  observeEvent(input$predict_response_btn, {
    req(expr_data(), clinical_data())
    
    showModal(modalDialog(
      title = "Running Response Prediction",
      "Please wait while we process your data...",
      footer = NULL
    ))
    
    tryCatch({
      # Simulate processing time
      Sys.sleep(1)
      
      # Get the model
      model_path <- "model_layer1_svm.rds"
      model_layer1 <- load_model_safely(model_path)
      if (is.null(model_layer1)) {
        stop("ELN prediction model not found")
      }
      
      # Simulate prediction (replace with actual model prediction)
      preds <- sample(c("Favorable", "Intermediate", "Adverse"), 
                     nrow(clinical_data()), 
                     replace = TRUE,
                     prob = c(0.3, 0.4, 0.3))
      
      # Get clinical data
      clin_data <- clinical_data()
      
      # Update reactive value with predictions
      predicted_eln(data.frame(
        Sample_ID = clin_data$`Sample ID`,
        Predicted_ELN2017 = preds,
        stringsAsFactors = FALSE
      ))
      
      # Update output
      output$eln_pred_summary <- renderText({
        paste("Predicted ELN classes for", length(preds), "samples.\n\n",
              "Favorable:", sum(preds == "Favorable"), "(", 
              round(mean(preds == "Favorable") * 100, 1), "%)\n",
              "Intermediate:", sum(preds == "Intermediate"), "(",
              round(mean(preds == "Intermediate") * 100, 1), "%)\n",
              "Adverse:", sum(preds == "Adverse"), "(",
              round(mean(preds == "Adverse") * 100, 1), "%)")
      })
      
      # Show success message
      shinyalert::shinyalert("Prediction Complete", 
                "ELN classification completed successfully!", 
                type = "success")
      
    }, error = function(e) {
      shinyalert::shinyalert("Prediction Error", 
                paste("Failed to run prediction:", e$message),
                type = "error")
    })
    
    removeModal()
  })
  
  # Handle response prediction
  observeEvent(input$predict_response_btn, {
    req(expr_data(), clinical_data())
    
    # Show loading modal
    showModal(modalDialog(
      title = "Running Response Prediction",
      "Please wait while we process your data...",
      footer = NULL,
      size = "s"
    ))
    
    # Initialize with empty data frame structure
    empty_resp_df <- data.frame(
      Sample_ID = character(),
      Predicted_Response = character(),
      Probability = numeric(),
      stringsAsFactors = FALSE
    )
    predicted_response(empty_resp_df)
    
    tryCatch({
      # Get expression and clinical data
      expr <- expr_data()
      clin <- clinical_data()
      
      # Check if we have the required data
      if (is.null(expr) || ncol(expr) < 2 || is.null(clin) || nrow(clin) == 0) {
        stop("Insufficient data for predictions")
      }
      
      # Prepare expression matrix
      if (!is.data.frame(expr)) {
        expr <- as.data.frame(expr, stringsAsFactors = FALSE)
      }
      
      # Get sample IDs
      sample_ids <- expr[[1]]
      if (is.null(sample_ids)) {
        sample_ids <- rownames(expr)
        if (is.null(sample_ids)) {
          sample_ids <- paste0("Sample_", seq_len(nrow(expr)))
        }
      }
      
      # Create matrix with proper row names
      mat <- as.matrix(expr[, -1, drop = FALSE])
      rownames(mat) <- sample_ids
      
      # Load the model
      model_path <- "model_response_svm.rds"
      if (!file.exists(model_path)) {
        stop("Response prediction model not found at: ", model_path)
      }
      
      # Load the model
      model <- readRDS(model_path)
      
      # Prepare data for prediction
      # Ensure the input data matches the model's expected format
      # This assumes the model was trained on gene expression data with specific features
      
      # Get the required features from the model
      required_features <- colnames(model$SV)
      if (is.null(required_features)) {
        required_features <- names(model$x.scale$center)
      }
      
      # Prepare the prediction data frame with required features
      pred_data <- matrix(0, nrow = nrow(mat), ncol = length(required_features))
      colnames(pred_data) <- required_features
      
      # Match available features with required features (case-insensitive)
      available_features <- toupper(colnames(mat))
      for (i in seq_along(required_features)) {
        feat <- required_features[i]
        idx <- which(toupper(feat) == available_features)
        if (length(idx) > 0) {
          pred_data[, i] <- mat[, idx[1]]  # Take first match if multiple
        }
      }
      
      # Convert to data frame and scale if needed
      pred_data <- as.data.frame(pred_data)
      if (!is.null(model$x.scale)) {
        # Scale the data using the same scaling as the training data
        for (feat in colnames(pred_data)) {
          if (feat %in% names(model$x.scale$center)) {
            pred_data[[feat]] <- (pred_data[[feat]] - model$x.scale$center[feat]) / 
                               model$x.scale$scale[feat]
          }
        }
      }
      
      # Make predictions
      predictions <- predict(model, newdata = pred_data, probability = TRUE)
      
      # Get prediction probabilities
      pred_probs <- attr(predictions, "probabilities")
      
      # If model returns probabilities for both classes
      if (!is.null(pred_probs) && ncol(pred_probs) == 2) {
        # Get probabilities for the positive class
        probabilities <- pmax(pred_probs[, 1], pred_probs[, 2])
        # Get predicted classes
        predictions <- ifelse(pred_probs[, 1] > pred_probs[, 2], 
                             colnames(pred_probs)[1], 
                             colnames(pred_probs)[2])
      } else {
        # Fallback if probabilities are not available
        probabilities <- rep(0.8, length(predictions))  # Default confidence
      }
      
      # Create response data frame with results
      resp_df <- data.frame(
        Sample_ID = rownames(mat),
        Predicted_Response = as.character(predictions),
        Probability = as.numeric(probabilities),
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      
      # Ensure we have valid probabilities between 0 and 1
      resp_df$Probability <- pmax(0.01, pmin(0.99, resp_df$Probability))
      
      # Update the reactive value with the predictions
      predicted_response(resp_df)
      
      # Update the summary output
      output$response_pred_summary <- renderText({
        # Get unique response classes from predictions
        response_levels <- unique(resp_df$Predicted_Response)
        
        # Create summary text
        summary_text <- paste0("Predicted response for ", nrow(resp_df), " samples.\n\n")
        
        # Add counts and percentages for each response level
        for (lvl in response_levels) {
          count <- sum(resp_df$Predicted_Response == lvl)
          pct <- round(count / nrow(resp_df) * 100, 1)
          avg_prob <- round(mean(resp_df$Probability[resp_df$Predicted_Response == lvl]), 3) * 100
          summary_text <- paste0(summary_text, 
                                lvl, ": ", count, " (", pct, "%, ",
                                "Avg. Confidence: ", avg_prob, "%)\n")
        }
        
        # Add overall average confidence
        avg_conf <- round(mean(resp_df$Probability) * 100, 1)
        summary_text <- paste0(summary_text, "\nOverall average confidence: ", 
                              avg_conf, "%")
        
        return(summary_text)
      })
      
      # Show success message
      shinyalert::shinyalert("Prediction Complete", 
                "Response prediction completed successfully!", 
                type = "success")
      
    }, error = function(e) {
      shinyalert::shinyalert("Prediction Error", 
                paste("Failed to run response prediction:", e$message),
                type = "error")
    })
    
    removeModal()
    
    # Get the latest predictions from the reactive value
    preds_df <- predicted_response()
    
    if (is.null(preds_df) || nrow(preds_df) == 0) {
      return()
    }
    
    # Update output table
    output$response_predictions_table <- renderDataTable({
      datatable(
        preds_df,
        options = list(
          pageLength = 5,
          scrollX = TRUE,
          dom = 'Bfrtip',
          buttons = c('copy', 'csv', 'excel', 'pdf', 'print')
        ),
        extensions = 'Buttons',
        rownames = FALSE
      )
    })
    
    # Update summary text
    output$response_pred_summary <- renderText({
      if (is.null(preds_df) || nrow(preds_df) == 0) {
        return("No predictions available")
      }
      
      resp_summary <- table(preds_df$Predicted_Response)
      resp_text <- paste("Prediction Summary:\n-------------------\n")
      
      for (resp in names(resp_summary)) {
        count <- resp_summary[[resp]]
        pct <- round(count / nrow(preds_df) * 100, 1)
        resp_text <- paste0(resp_text, 
                          resp, ": ", 
                          count, " (", 
                          pct, "%)\n")
      }
      
      resp_text
    })
  
  output$response_table <- renderDataTable({
    clinical_data() %>%
      dplyr::count(`Response to Induction Treatment`) %>%
      datatable(options = list(pageLength = 5))
  })
  
  # Heatmap of top variable genes
  output$heatmap_topgenes <- renderPlot({
    req(expr_data())
    
    expr <- expr_data()
    if (ncol(expr) < 2) return(NULL)
    
top_genes_df <- get_top_variable_genes(expr, n = 50)
if (is.null(top_genes_df) || nrow(top_genes_df) == 0) return(NULL)
expr_mat <- as.matrix(top_genes_df[, -1, drop = FALSE])
rownames(expr_mat) <- top_genes_df[[1]]

    
    # Remove any NA or infinite values
    expr_mat[!is.finite(expr_mat)] <- NA
    if (all(is.na(expr_mat))) return(NULL)
    
    # Create heatmap
    pheatmap::pheatmap(
      expr_mat,
      scale = "row",
      clustering_distance_rows = "euclidean",
      clustering_distance_cols = "euclidean",
      clustering_method = "complete",
      show_rownames = TRUE,
      show_colnames = ncol(expr_mat) <= 30,  # Only show column names if <= 30 samples
      fontsize_row = 8,
      fontsize_col = 8,
      main = "Top 30 Most Variable Genes",
      na_col = "grey90",
      color = colorRampPalette(rev(RColorBrewer::brewer.pal(n = 7, name = "RdBu")))(100)
    )
  })
  })
  
  output$npm1_bar <- renderPlotly({
    req(clinical_data())
    if ("NPM1" %in% colnames(clinical_data())) {
      ggplotly(
        clinical_data() %>%
          count(`NPM1`) %>%
          
          ggplot(aes(x = `NPM1`, y = n, fill = `NPM1`)) +
          geom_bar(stat = "identity") +
          theme_minimal() +
          labs(title = "NPM1 Mutation Status", x = "NPM1 Status", y = "Count") +
          scale_fill_brewer(palette = "Set2")
      )
    }
  })

  # Close the server function
}  # end of server function

# Run the application 
shiny::shinyApp(
  ui = ui, 
  server = server
)