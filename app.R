# Load required packages
library(shiny)
library(ggplot2)
library(mclust)
library(umap)
library(NMF)

# Load the TB dataset
TBnanostring <- readRDS("TBnanostring.rds")
# Separate gene expression data from TB status
gene_data <- TBnanostring[, names(TBnanostring) != "TB_Status"]
gene_matrix <- as.matrix(gene_data)

# Perform PCA
pca_result <- prcomp(gene_matrix,
                     center = TRUE,
                     scale. = FALSE)

# Perform UMAP
set.seed(123)

umap_config <- umap::umap.defaults
umap_config$n_neighbors <- 15
umap_config$min_dist <- 0.1
umap_config$n_components <- 2
umap_config$metric <- "euclidean"

umap_result <- umap::umap(gene_matrix,
                          config = umap_config)

umap_data <- as.data.frame(umap_result$layout)
colnames(umap_data) <- c("UMAP1", "UMAP2")

# Prepare non-negative data for NMF
nmf_data <- sweep(gene_matrix, 2,
                  apply(gene_matrix, 2, min), "-")

# Perform NMF
set.seed(123)

nmf_result <- nmf(nmf_data, rank = 2,
                  nrun = 10, seed = 123)

W <- basis(nmf_result)
# Reuse dimension reduction results from Questions 1-3
pca_2 <- as.matrix(pca_result$x[, 1:2])

umap_2 <- as.matrix(
  umap_data[, c("UMAP1", "UMAP2")]
)

nmf_2 <- as.matrix(W)

# Name the reduced dimensions
colnames(pca_2) <- c("PC1", "PC2")
colnames(umap_2) <- c("UMAP1", "UMAP2")
colnames(nmf_2) <- c("NMF1", "NMF2")

# Store the three dimension reduction results
reduced_data <- list(
  PCA = pca_2,
  UMAP = umap_2,
  NMF = nmf_2
)

# Store TB status
tb_status <- TBnanostring$TB_Status

# User interface
ui <- fluidPage(
  
  titlePanel("TB NanoString: Dimension Reduction and K-means"),
  
  sidebarLayout(
    
    sidebarPanel(
      
      selectInput(
        "method",
        "Dimension reduction method",
        choices = c("PCA", "UMAP", "NMF"),
        selected = "PCA"
      ),
      
      numericInput(
        "clusters",
        "Cluster count",
        value = 2,
        min = 1,
        max = 9
      )
    ),
    
    mainPanel(
      
      plotOutput("plot1", height = "400px"),
      
      h4("Clusters vs. TB Status"),
      
      tableOutput("clusterTable"),
      
      h4("Adjusted Rand Index"),
      
      textOutput("ari")
    )
  )
)

# Server
server <- function(input, output, session) {
  
  # Select the dimension reduction method
  selectedData <- reactive({
    reduced_data[[input$method]]
  })
  
  # Perform k-means clustering
  clusters <- reactive({
    
    req(input$clusters)
    req(input$clusters >= 1, input$clusters <= 9)
    req(input$clusters == floor(input$clusters))
    
    set.seed(123)
    
    kmeans(
      selectedData(),
      centers = input$clusters,
      nstart = 25
    )
  })
  
  # Generate the scatterplot
  output$plot1 <- renderPlot({
    
    plot_data <- data.frame(
      Dimension1 = selectedData()[, 1],
      Dimension2 = selectedData()[, 2],
      Cluster = factor(clusters()$cluster),
      TB_Status = factor(tb_status)
    )
    
    center_data <- data.frame(
      Dimension1 = clusters()$centers[, 1],
      Dimension2 = clusters()$centers[, 2]
    )
    
    ggplot(
      plot_data,
      aes(x = Dimension1, y = Dimension2)
    ) +
      geom_point(
        aes(color = Cluster, shape = TB_Status),
        size = 3,
        alpha = 0.8
      ) +
      geom_point(
        data = center_data,
        shape = 4,
        size = 6,
        stroke = 2,
        color = "black"
      ) +
      labs(
        title = paste(input$method, "- K-means clustering"),
        x = colnames(selectedData())[1],
        y = colnames(selectedData())[2],
        color = "Cluster",
        shape = "TB Status"
      ) +
      theme_minimal()
  })
  
  # Cross-tabulation of clusters and TB status
  output$clusterTable <- renderTable({
    
    as.matrix(table(
      Cluster = clusters()$cluster,
      TB_Status = tb_status
    ))
    
  }, rownames = TRUE)
    
  
  # Calculate adjusted Rand index
  output$ari <- renderText({
    
    ari <- mclust::adjustedRandIndex(
      clusters()$cluster,
      tb_status
    )
    
    paste("ARI =", round(ari, 4))
  })
}

# Launch the Shiny application
shinyApp(ui = ui, server = server)