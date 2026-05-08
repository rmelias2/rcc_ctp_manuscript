#' Function cns_df_to_binned_matrix. Takes a CNS dataframe (with multiple samples) and a granges object and generates a matrix with binned calls. 
#' @param cns.object CNS Dataframe. Must have columns Chromosome, Start, and End
#' @param sampleID Default sampleID. Colname which contains the sample ID
#' @param value Default Log2. Colnames which contains the value to put into the final object
#' @param gr_object Granges object which contains the binning parameters. Note, should include column information to use as rowname
#' @param grange.mcol Default NULL. Specify the column name which contains the  desired output matrix rowname
#' @param bin_method Default bin_method to use in average in window. Default is "weighted"
#' @param ... Passess arguments to the average in window functionj


## Note - GR object requires `Chromosome`, `Start`, `End`
fileprep_cns_to_binned_matrix <- function(cns.object, sampleID = "sampleID", value = "log2", gr_object, bin_method = "weighted" ,
                          grange.mcol = NULL,...){
  if(!"Chromosome" %in% colnames(cns.object) | 
     !"Start" %in% colnames(cns.object) |
     !"End" %in% colnames(cns.object)){
    stop("CNS file must contain the column names `Chromosome`, `Start`, and `End`")
  }
  if(all(cns.object$Chromosome %in% seqnames(gr_object)) == FALSE){
    stop("Chromosome format differs between cns.object and gr_object")
  }
  
  if(is.null(grange.mcol) & length(colnames(mcols(gr_object))) != 1){
    stop("Specify the gr_object metatdata column 'mcols' to use as rowdata")
  }
  samples <- unique(cns.object[[sampleID]])
  df <- tibble(chr = as.vector(seqnames(gr_object)))
  output.rowname <- which(colnames(mcols(gr_object)) == grange.mcol)
  
  average_in_window = function(window, gr, v, method = "weighted", empty_v = NA) {
    
    if(missing(v)) v = rep(1, length(gr))
    if(is.null(v)) v = rep(1, length(gr))
    if(is.atomic(v) && is.vector(v)) v = cbind(v)
    
    v = as.matrix(v)
    if(is.character(v) && ncol(v) > 1) {
      stop("`v` can only be a character vector.")
    }
    
    if(length(empty_v) == 1) {
      empty_v = rep(empty_v, ncol(v))
    }
    
    u = matrix(rep(empty_v, each = length(window)), nrow = length(window), ncol = ncol(v))
    
    mtch = as.matrix(findOverlaps(window, gr))
    intersect = pintersect(window[mtch[,1]], gr[mtch[,2]])
    w = width(intersect)
    v = v[mtch[,2], , drop = FALSE]
    n = nrow(v)
    
    ind_list = split(seq_len(n), mtch[, 1])
    window_index = as.numeric(names(ind_list))
    window_w = width(window)
    
    if(is.character(v)) {
      for(i in seq_along(ind_list)) {
        ind = ind_list[[i]]
        if(is.function(method)) {
          u[window_index[i], ] = method(v[ind], w[ind], window_w[i])
        } else {
          tb = tapply(w[ind], v[ind], sum)
          u[window_index[i], ] = names(tb[which.max(tb)])
        }
      }
    } else {
      if(method == "w0") {
        gr2 = reduce(gr, min.gapwidth = 0)
        mtch2 = as.matrix(findOverlaps(window, gr2))
        intersect2 = pintersect(window[mtch2[, 1]], gr2[mtch2[, 2]])
        
        width_intersect = tapply(width(intersect2), mtch2[, 1], sum)
        ind = unique(mtch2[, 1])
        width_setdiff = width(window[ind]) - width_intersect
        
        w2 = width(window[ind])
        
        for(i in seq_along(ind_list)) {
          ind = ind_list[[i]]
          x = colSums(v[ind, , drop = FALSE]*w[ind])/sum(w[ind])
          u[window_index[i], ] = (x*width_intersect[i] + empty_v*width_setdiff[i])/w2[i]
        }
        
      } else if(method == "absolute") {
        for(i in seq_along(ind_list)) {
          u[window_index[i], ] = colMeans(v[ind_list[[i]], , drop = FALSE])
        }
        
      } else if(method == "weighted") {
        for(i in seq_along(ind_list)) {
          ind = ind_list[[i]]
          u[window_index[i], ] = colSums(v[ind, , drop = FALSE]*w[ind])/sum(w[ind])
        }
      } else {
        if(is.function(method)) {
          for(i in seq_along(ind_list)) {
            ind = ind_list[[i]]
            u[window_index[i], ] = method(v[ind], w[ind], window_w[i])
          }
        } else {
          stop("wrong method.")
        }
      }
    }
    
    return(u)
  }
  
  for(i in seq_along(samples)) {
    cns.sample <- cns.object %>% filter(!!sym(sampleID) %in% samples[i])
    gr.cns.sample1 <- GRanges(seqnames = cns.sample$Chromosome, ranges = IRanges(cns.sample$Start,  cns.sample$End))
    num_mat.test = average_in_window(gr_object, gr.cns.sample1, cns.sample[[value]], method = bin_method)
    colname <- samples[i]
    assign(colname, num_mat.test[,1])
    df[colname] <- num_mat.test[,1]
    rm(colname)
  }
  
  output <- as.matrix(df[-1])
  output[is.na(output)] <- 0  
  rownames(output) <- mcols(gr_object)[[output.rowname]]
  return(output)
}

