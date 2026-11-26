# TB NanoString Shiny App

This Shiny application explores TB gene expression data using PCA, UMAP, NMF, and K-means clustering.

## How to Run the App

1. Download this repository and unzip the folder.
2. Open RStudio.
3. Install the required packages:

```r
install.packages(c("shiny", "ggplot2", "mclust", "umap"))
install.packages("BiocManager")
BiocManager::install("Biobase")
install.packages("NMF")
```

4. Make sure app.R and TBnanostring.rds are in the same folder.
5. Open app.R in RStudio and click Run App.

## App Features

- Select PCA, UMAP, or NMF.
- Change the number of K-means clusters.
- Visualize clusters and cluster centers.
- Compare clusters with actual TB status.
- Calculate the adjusted Rand index (ARI).
