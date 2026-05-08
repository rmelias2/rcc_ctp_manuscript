#' @param df is an annotated nodes file with comm_infomap (community infomap number), CTP true/false value, name, and dataset
#' @param merged_A_matrices combined A matrices. Names match name in annotated nodes file
#' @param useRandomPatterns Samples the patterns for a control
#' @param weight.dataset.equal T/F. If datasets should be weighed equally
#' @param rank_buffer Buffer to offset outliers
#' @param ntopgenes Number of genes to select per pattern

comm_agg_weights <- function(df, weight.dataset.equal = F, useRandomPatterns = F, rank_buffer = 9, merged_A_matrices, ntopgenes = 100){
  aggWeights <- matrix(0,nrow = nrow(merged_A_matrices),ncol = length(unique(df$comm_infomap)))
  colnames(aggWeights) <- unique(df$comm_infomap)
  rownames(aggWeights) <- rownames(merged_A_matrices)
  
  for (pp in unique(df$comm_infomap)){
    patnames <- unique(df$name[df$comm_infomap==pp])
    if (useRandomPatterns)
      patnames <- sample(unique(df$name),length(patnames))
    dataset <- patnames %>% str_extract( "^[A-Za-z0-9_]+(?=_k)")
    nDatasets <- length(unique(dataset))
    datasetWeights <- 1/table(dataset)[dataset]/nDatasets
    smallA <- merged_A_matrices[,patnames]
    rankA <- smallA
    for (ii in 1:ncol(smallA)){
      rankA[rownames(smallA)[order(smallA[,ii],decreasing = T)],ii] = seq(1,nrow(smallA))    
    }
    if(weight.dataset.equal){
      weightsA <- (1/(rankA + rank_buffer)) %*% diag(datasetWeights)
    } else{
      weightsA <- (1/(rankA + rank_buffer))
    }
    
    aggWeights[,pp] <- apply(weightsA,1,mean) #Changing to mean, as opposed to sum. 
  }
  
  aggRanks <- aggWeights
  for (ii in 1:ncol(aggWeights)){
    aggRanks[rownames(aggWeights)[order(aggWeights[,ii],decreasing = T)],ii] = seq(1,nrow(aggWeights))    
  }
  
  
  topGenes <- list()
  for (ii in 1:ncol(aggRanks)){
    topGenes[[ii]] <- data.frame(aggWeight = aggWeights[rownames(aggRanks)[order(aggRanks[,ii])[1:ntopgenes]],ii]) 
  }
  names(topGenes) <- colnames(aggRanks)
  output <- list("aggWeights" = aggWeights, "topGenes" = topGenes, "ranks" = aggRanks)
}
