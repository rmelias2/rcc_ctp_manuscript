#' ---
#' title: Pearson-correlation graph + Infomap community detection over NMF factors
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Build a sparse graph over the merged NMF factor matrix (factors as
#' nodes, edges where Pearson r >= 0.6 between gene-loading vectors),
#' then run Infomap community detection. Multi-dataset communities are
#' flagged as candidate CTPs (`CTP == "yes"`).
#' Outputs:
#'   - Final_igraph.obj.rds  (tbl_graph)
#'   - nodes_annotated.csv
#'   - edges_annotated.csv

library(here)
library(tidyverse)
library(Hmisc)
library(igraph)
library(tidygraph)
library(ggraph)

here::i_am("code/2.02_define_ctps_infomap_graph.R")
output.path <- here("output/2.02_define_ctps_infomap_graph")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Load merged NMF factor matrix ####
MP <- readRDS(here("output/2.01_define_ctps_merge_nmf_factors/merged_A_matrices.rds"))


# Pairwise Pearson correlations + p-values ####
cor_res <- rcorr(as.matrix(MP), type = "pearson")

edges <- as.data.frame(as.table(cor_res$r))
colnames(edges) <- c("pattern1", "pattern2", "cor")
pvals <- as.data.frame(as.table(cor_res$P))
colnames(pvals) <- c("pattern1", "pattern2", "pval")

edges <- merge(edges, pvals, by = c("pattern1", "pattern2")) %>%
  mutate(pattern1 = as.character(pattern1),
         pattern2 = as.character(pattern2),
         k1 = as.numeric(str_extract(pattern1, "(?<=_k)\\d+")),
         k2 = as.numeric(str_extract(pattern2, "(?<=_k)\\d+"))) %>%
  filter(pattern1 < pattern2,
         k1 >= 10, k2 >= 10,
         cor >= 0.6) %>%
  mutate(dataset1    = sub("_k\\d+_P\\d+$", "", pattern1),
         dataset2    = sub("_k\\d+_P\\d+$", "", pattern2),
         pattern_id1 = str_extract(pattern1, "k\\d+_P\\d+$"),
         pattern_id2 = str_extract(pattern2, "k\\d+_P\\d+$"))


# Build graph + Infomap communities ####
set.seed(123)
graph <- as_tbl_graph(edges, directed = FALSE) %>%
  mutate(dataset  = sub("_k\\d+_P\\d+$", "", name),
         label_kp = str_extract(name, "k\\d+_P\\d+$"),
         deg      = centrality_degree()) %>%
  mutate(comm_infomap = group_infomap(weights = cor, trials = 50)) %>%
  group_by(comm_infomap) %>%
  mutate(CTP = if_else(n_distinct(dataset) > 1, "yes", "no")) %>%
  ungroup()


# Annotate edges with comm + node centralities ####
df_nodes <- graph %>%
  activate(nodes) %>%
  mutate(centrality_degree      = centrality_degree(),
         centrality_betweenness = centrality_betweenness(),
         centrality_closeness   = centrality_closeness()) %>%
  as_tibble() %>%
  dplyr::select(name, comm_infomap,
                centrality_degree, centrality_betweenness, centrality_closeness)

edges <- edges %>%
  left_join(df_nodes, by = c("pattern1" = "name")) %>%
  rename(comm_infomap1 = comm_infomap,
         centrality_degree1 = centrality_degree,
         centrality_betweenness1 = centrality_betweenness,
         centrality_closeness1 = centrality_closeness) %>%
  left_join(df_nodes, by = c("pattern2" = "name")) %>%
  rename(comm_infomap2 = comm_infomap,
         centrality_degree2 = centrality_degree,
         centrality_betweenness2 = centrality_betweenness,
         centrality_closeness2 = centrality_closeness) %>%
  filter(dataset1 != dataset2)


# Save ####
saveRDS(graph,    here(output.path, "Final_igraph.obj.rds"))
write_csv(as_tibble(graph, what = "nodes"), here(output.path, "nodes_annotated.csv"))
write_csv(edges,                            here(output.path, "edges_annotated.csv"))

sessionInfo()
