#' @param CTP weighted vector of single CTP
#' @param universe Weighted vector of all CTPs
#' @param mat Log2tpm values




CTPscorev2 <- function(CTP.marker.gene.list, mat, universe = NULL, weighted = F) {
  res <- list()
  for(i in names(CTP.marker.gene.list)) {
    print(i)
    aggweights <- as.numeric(CTP.marker.gene.list[[i]][,1])
    names(aggweights) <- rownames(CTP.marker.gene.list[[i]])
    overlap <- sum(names(aggweights) %in% rownames(mat))
    print(paste0(overlap, " of " , length(aggweights), " genes in ", i," overlap with matrix"))
    
    ## Calculate score
    aggweights <- aggweights[names(aggweights) %in% rownames(mat)]
    CTP.product <- colSums(mat[names(aggweights), , drop = FALSE] * aggweights)
    if(weighted){
      universe <- unlist(lapply(CTP.marker.gene.list, function(df) setNames(as.numeric(df[, 1]), rownames(df))))
      names(universe) <- sub("^[^.]+\\.", "", names(universe))
      universe <- universe[names(universe) %in% rownames(mat)]
      universe.product <- colSums(mat[names(universe), , drop = FALSE] * universe)
      CTP.score <- CTP.product / universe.product
    }
    else {
      CTP.score <- CTP.product 
    }
    res[[i]] <- CTP.score
  }
  ctp.scores <- do.call(rbind, res)
  return(ctp.scores)
}