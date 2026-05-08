#' Heatmap_w_denodgram - Contains Default parameters for plotting a heatmap. Requires `graph_oncoprint_colors` to be sourced
#' 
#' @param input.matrix Matrix to be plotted. Must contain colnames equal to all columns of matrices 
#' @param input.meta Dataframe which provides top annotation information
#' @param title Title for heatmap legend
#' @param anno.legend Annotation legend paramaters. Default Filled below
#' @param hm.legened description
#' @param top_anno description
#' @param stackedbar.data Matrix containing values for stacked dataframe, with row names corresponding to factors
#' @param stackedbar.data.col Named vector of colors corresponding to the fill color for the stacked bar
#' @param color_scale Default NULL. Vector of min and max value c(-2,2) OR default colorscale created with the colorRamp2 function
#' @param rowdendogram Dendogram object for rows
#' @param coldendogram Dendogram object for rows 
#' @param n.row.branch.col Number of clusters to color on the dendogram
#' @param n.col.branch.col Number of clusters to color on the dendogram


heatmap_default <- function(input.matrix, input.meta = NULL, title, anno.legend = "default", hm.legened = "default", 
                            top_anno = c("default", "none")[1], stackedbar.data = NULL, stackedbar.data.col = NULL,
                            color_scale = NULL, rowdendogram = NULL,  coldendogram = NULL, 
                            n.row.branch.col = 1, n.col.branch.col = 1, ...){
  
  
  required_packages <- c("dendextend", "ComplexHeatmap", "RColorBrewer", "circlize")
  for (pkg in required_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      message(paste("Package", pkg, "is required but not installed. Please install it using install.packages()."))
    } else {
      library(pkg, character.only = TRUE)
    }
  }
  
  source(here('code/functions/heatmap_top_annotation_colors.R'))
  #Set Default Annotation Legend
  
  if(!is.null(input.meta)){
    coldata = input.meta
    
    if(all(colnames(input.matrix) != coldata$sampleID)){
      stop("Input Matrix and Input Metadata files do not match")
    }
  }
 
  if(anno.legend == "default"){
    annotation_legend_param = list(title_gp = gpar(fontsize = 4, fontface = "bold"), 
                                   grid_height = unit(2, "mm"),
                                   grid_width = unit(2, "mm"), 
                                   labels_gp = gpar(fontsize = 4), 
                                   annotation_name_align = TRUE)
  }
  
  if(hm.legened == "default"){
    hm.legend.param = list(title = title,
                           title_gp = gpar(fontsize = 4, fontface = "bold"), 
                           grid_height = unit(2, "mm"),
                           grid_width = unit(2, "mm"), 
                           labels_gp = gpar(fontsize = 4))
  }
  
  if (top_anno == "default") {
    if (!is.null(stackedbar.data)) {
      # Ensure color assignments are available
      if (is.null(stackedbar.data.col)) {
        stop("Need to assign stackedbar.data.col")
      }
      
      barplot.cols <- stackedbar.data.col
      
      # Set top annotation including bar plot
      top_anno <- HeatmapAnnotation(
        height = unit(2, "cm"),
        simple_anno_size = unit(0.2, "cm"),
        annotation_legend_param = annotation_legend_param,
        show_legend = TRUE,
        annotation_name_gp = gpar(fontsize = 6),
        Pattern = anno_barplot(t(stackedbar.data), gp = gpar(fill = barplot.cols, col = barplot.cols)),
        Type = coldata$type, 
        col = list(Type = type.col)
      )
    } else {
      # Setup top annotation without the bar plot
      top_anno <- HeatmapAnnotation(
        # height = unit(2, "cm"), # Uncomment if needed
        simple_anno_size = unit(0.2, "cm"),
        annotation_legend_param = annotation_legend_param,
        show_legend = TRUE,
        annotation_name_gp = gpar(fontsize = 6),
        Type = coldata$type, 
        col = list(Type = type.col)
      )
      
    }
  }

  hm_args <- list(
    mat = input.matrix,
    heatmap_legend_param = hm.legend.param,
    column_names_gp = gpar(fontsize = 4, fontface = "bold"),
    row_names_gp = gpar(fontsize = 6, fontface = "bold"),
    column_dend_height = unit(2, "cm"),
    ...

  )
  
  if(!is.null(input.meta)){
    hm_args$top_annotation = top_anno
  }
  
  if(!is.null(coldendogram)){
    coldendogram = color_branches(coldendogram, k = n.col.branch.col, 
                                  col = if(n.col.branch.col == 1) 
                                  {"black"} else 
                                  {brewer.pal(9, "Set1")[1:n.col.branch.col]}
                                  )

    hm_args$cluster_columns = coldendogram
    
  }
  
  if(!is.null(rowdendogram)){
    rowdendogram = color_branches(rowdendogram, k = n.row.branch.col, 
                                  col = if(n.col.branch.col == 1) 
                                  {"black"} else 
                                  {brewer.pal(9, "Set1")[1:n.col.branch.col]})
    hm_args$cluster_rows = rowdendogram
  }
  
  if(!is.null(color_scale)){
    if(class(color_scale) == "function"){
      hm_args$col <-  color_scale 
    } else{
      color_scale <- colorRamp2(c(color_scale[1],  0,  color_scale[2]), 
                                c("darkblue",  "black",  "red"))
      hm_args$col = color_scale
    }
  }
  
  p <-  do.call("Heatmap", hm_args)
  return(p)
}


               
  
  
  

