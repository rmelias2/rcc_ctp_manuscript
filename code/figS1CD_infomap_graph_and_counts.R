#' ---
#' title: Figure S1C/D — Infomap network graphs + per-community factor counts
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel C: force-directed (FR) plots of the correlation graph from
#' `2.02_define_ctps_infomap_graph` — by cohort and by Infomap community
#' (CTP-only subgraph).
#' Panel D: stacked bar plot of NMF factor counts per community, split
#' by source cohort, asterisks marking multi-cohort (CTP) communities.

library(here)
library(tidyverse)
library(igraph)
library(tidygraph)
library(ggraph)
library(RColorBrewer)

here::i_am("code/figS1CD_infomap_graph_and_counts.R")
output.path <- here("output/figS1CD_infomap_graph_and_counts")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
graph <- readRDS(here("output/2.02_define_ctps_infomap_graph/Final_igraph.obj.rds"))


# Panel C — full graph by cohort ####
set.seed(123)
g_ds <- ggraph(graph, layout = "fr") +
  geom_edge_link(aes(alpha = cor)) +
  geom_node_point(aes(color = factor(dataset),
                      text  = label_kp,
                      shape = dataset)) +
  scale_edge_width(range = c(0.5, 3)) +
  scale_edge_alpha(range = c(0.4, 1)) +
  scale_color_manual(values = c("red", "blue", "darkgreen")) +
  theme_void() +
  labs(edge_width = "cor", color = "Community", size = "Degree")

ggsave(plot = g_ds, filename = "infomap_graph10_25_bydataset.pdf",
       device = "pdf", path = output.path, width = 5, height = 5)


# Panel C — CTP-only subgraph by community ####
graph_ctp <- graph %>%
  activate(nodes) %>%
  filter(CTP == "yes", !comm_infomap %in% c(16, 17))

n_comm <- length(unique(igraph::V(graph_ctp)$comm_infomap))
pal    <- if (n_comm <= 12) {
  brewer.pal(max(3, n_comm), "Paired")[seq_len(n_comm)]
} else {
  colorRampPalette(brewer.pal(12, "Paired"))(n_comm)
}

set.seed(123)
g_ctp <- ggraph(graph_ctp, layout = "fr") +
  geom_edge_link(aes(alpha = cor)) +
  geom_node_point(aes(color = factor(comm_infomap),
                      text  = label_kp,
                      shape = dataset)) +
  scale_edge_width(range = c(0.5, 3)) +
  scale_edge_alpha(range = c(0.4, 1)) +
  scale_color_manual(values = pal) +
  theme_void() +
  labs(edge_width = "cor", color = "Community", size = "Degree")

ggsave(plot = g_ctp, filename = "infomap_graph10_25_CTPonly.pdf",
       device = "pdf", path = output.path, width = 6, height = 6)


# Panel D — per-community factor counts ####
nodes <- graph %>% activate(nodes) %>% as.data.frame()
nodes$comm_infomap <- paste0("CTP", nodes$comm_infomap)

df_counts <- nodes %>%
  group_by(comm_infomap) %>%
  dplyr::count(dataset) %>%
  group_by(comm_infomap) %>%
  mutate(total = sum(n)) %>%
  ungroup() %>%
  mutate(comm_infomap = fct_reorder(comm_infomap, total, .desc = TRUE))

ctp_comms <- nodes %>% filter(CTP == "yes") %>% pull(comm_infomap) %>% unique()
totals <- df_counts %>%
  group_by(comm_infomap) %>%
  summarise(total_n = sum(n), .groups = "drop")

g_counts <- ggplot(df_counts, aes(x = comm_infomap, y = n, fill = dataset)) +
  geom_bar(stat = "identity") +
  scale_fill_brewer(palette = "Set1") +
  geom_text(data = filter(totals, comm_infomap %in% ctp_comms),
            aes(x = comm_infomap, y = total_n + 1, label = "*"),
            inherit.aes = FALSE, vjust = 0, size = 6) +
  scale_x_discrete(labels = function(x) gsub("^CTP", "", x)) +
  theme_bw() +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 9),
        legend.title = element_text(size = 10),
        legend.text  = element_text(size = 9)) +
  labs(x = "'Infomap' Community", y = "Number of Factors", fill = "Dataset")

ggsave(plot = g_counts, filename = "Community_Dataset_counts.pdf",
       device = "pdf", path = output.path, width = 6.5, height = 2)

sessionInfo()
