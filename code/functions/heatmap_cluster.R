#' Heatmap_dendogram - Clusters a matrix of numerical values and returns row and column dendogram objects in a list 
#' @param input.matrix input matrix of data
#' @param dist.method Default "euclidean". Method for "dist" function
#' @param clust.method Default "ward.D2". Method for hclust function
#' @param sort.method Default = "average". Method for dendsort function
#' 
heatmap_cluster <- function(input.matrix, dist.method = "euclidean", clust.method = "ward.D2", sort.method = "average"){
  
  required_packages <- c("dendsort")
  for (pkg in required_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      message(paste("Package", pkg, "is required but not installed. Please install it using install.packages()."))
    } else {
      library(pkg, character.only = TRUE)
    }
  }
  
  output <- list()
  dist_matrix <- dist(t(input.matrix), method = dist.method)  # Transpose to cluster samples
  col_dend <- hclust(dist_matrix, method = clust.method)
  output[["col_dend"]] <- dendsort(col_dend, type = "average")
  
  p_dist_matrix <- dist(input.matrix, method = dist.method)  # Transpose to cluster samples
  row_dend <- hclust(p_dist_matrix, method = clust.method)
  output[["row_dend"]] <- dendsort(row_dend, type = "average")
  return(output)
}