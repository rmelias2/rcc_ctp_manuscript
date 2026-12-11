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
#' `2.02_define_ctps_infomap_graph` — by cohort (top) and by consensus
#' Infomap community on the same coordinates, excluded communities in gray
#' (bottom). Insets: gene weights of two factors from different datasets.
#' Panel D: stacked bar plot of NMF factor counts per community, split
#' by source cohort, asterisks marking multi-cohort (CTP) communities.

library(here)
library(tidyverse)
library(igraph)
library(tidygraph)
library(ggraph)
library(RColorBrewer)
library(ggrepel)
library(ggrastr)
library(grid)

here::i_am("code/figS1CD_infomap_graph_and_counts.R")
output.path <- here("output/figS1/figS1CD_infomap_graph_and_counts")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
graph <- readRDS(here("output/2.02_define_ctps_infomap_graph/Final_igraph.obj.rds"))
MP    <- readRDS(here("output/2.01_define_ctps_merge_nmf_factors/merged_A_matrices.rds"))


# Panel C — graphs on shared coordinates ####
set.seed(123)
xy <- create_layout(graph, layout = "fr")
# x mirrored so the inset communities face the right side
graph_xy <- graph %>%
  activate(nodes) %>%
  mutate(x0 = -xy$x, y0 = xy$y, keep = CTP == "yes" & !comm_infomap %in% c(16, 17))
nodes_xy <- as_tibble(graph_xy)
cat("Factors:", nrow(nodes_xy), "| retained:", sum(nodes_xy$keep), "| excluded:", sum(!nodes_xy$keep), "\n")

ds_cols <- c(IM151 = "red", JR101 = "blue", TCGA = "darkgreen")
comms   <- sort(unique(nodes_xy$comm_infomap[nodes_xy$keep]))
pal     <- colorRampPalette(brewer.pal(12, "Paired"))(length(comms))

inset_pairs <- list("5" = list(x = "IM151_k19_P8", y = "JR101_k23_P12", genes = c("TIGIT", "CD8B", "PDCD1")),
                    "6" = list(x = "IM151_k13_P8", y = "JR101_k10_P9", genes = c("CENPA", "DEPDC1", "NEK2")))
hl <- nodes_xy %>% filter(name %in% unlist(map(inset_pairs, ~ c(.x$x, .x$y))))
stopifnot(nrow(hl) == 4)

pad <- function(v) range(v) + c(-1, 1) * 0.03 * diff(range(v))
rx <- pad(nodes_xy$x0); ry <- pad(nodes_xy$y0)
graph_theme <- list(theme_void(base_family = "Arial"),
                    theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0)),
                    scale_edge_alpha(range = c(0.4, 1)),
                    coord_cartesian(xlim = rx, ylim = ry, expand = FALSE, clip = "off"))

g_ds <- ggraph(graph_xy, layout = "manual", x = x0, y = y0) +
  geom_edge_link(aes(alpha = cor), edge_width = 0.2) +
  geom_node_point(aes(color = dataset, shape = dataset), size = 0.9) +
  scale_color_manual(values = ds_cols) +
  graph_theme

g_ctp <- ggraph(graph_xy, layout = "manual", x = x0, y = y0) +
  geom_edge_link(edge_colour = "gray88", edge_width = 0.2) +
  geom_node_point(aes(shape = dataset, filter = !keep), color = "gray75", size = 0.9) +
  geom_edge_link(aes(alpha = cor, filter = node1.keep & node2.keep), edge_width = 0.2) +
  geom_node_point(aes(color = factor(comm_infomap), shape = dataset, filter = keep), size = 0.9) +
  geom_point(data = hl, aes(x0, y0), shape = c(IM151 = 21, JR101 = 24)[hl$dataset], fill = ds_cols[hl$dataset],
             color = "black", size = 1.4, stroke = 0.3, inherit.aes = FALSE) +
  scale_color_manual(values = pal) +
  graph_theme


# Panel C — inset scatter plots ####
inset_cor <- imap_dfr(inset_pairs, ~ tibble(community = .y, factor_x = .x$x, factor_y = .x$y, n_genes = nrow(MP),
                                           pearson_r = cor(MP[, .x$x], MP[, .x$y])))
write_csv(inset_cor, here(output.path, "figS1C_inset_correlations.csv"))

inset_plot <- function(k) {
  pr  <- inset_pairs[[k]]
  d   <- tibble(gene = rownames(MP), x = MP[, pr$x], y = MP[, pr$y])
  lab <- filter(d, gene %in% pr$genes)
  ggplot(d, aes(x, y)) +
    rasterise(geom_point(color = "gray70", size = 0.3), dpi = 600) +
    geom_point(data = lab, size = 0.6) +
    geom_text_repel(data = lab, aes(label = gene), size = 8 / .pt, family = "Arial", fontface = "italic",
                    min.segment.length = 0, segment.size = 0.3, seed = 1, nudge_x = -0.25 * max(d$x), direction = "y", hjust = 1) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.08, vjust = -0.6, label = sprintf("r = %.2f", cor(d$x, d$y)),
             size = 8 / .pt, family = "Arial") +
    scale_x_continuous(breaks = scales::breaks_pretty(3)) +
    scale_y_continuous(breaks = scales::breaks_pretty(3)) +
    labs(title = paste("Community", k), x = sub("_P", "_F", pr$x), y = sub("_P", "_F", pr$y)) +
    theme_bw(base_size = 8, base_family = "Arial") +
    theme(panel.grid   = element_blank(),
          panel.border = element_rect(color = "black", fill = NA),
          axis.text    = element_text(size = 8, color = "black"),
          plot.title   = element_text(size = 8, hjust = 0.5, margin = margin(0, 0, 1, 0)),
          axis.title.x = element_text(size = 8, face = "bold", color = ds_cols[["IM151"]], margin = margin(1, 0, 0, 0)),
          axis.title.y = element_text(size = 8, face = "bold", color = ds_cols[["JR101"]], margin = margin(0, 1, 0, 0)),
          plot.margin  = margin(0, 1, 0, 0))
}


# Panel C — assemble (inches) ####
c.w <- 3.75; c.h <- 4.8
gx <- 0.02; gw <- 2.1              # graphs: left, width
y1 <- 2.78; h1 <- 1.84             # top graph
y2 <- 0.02; h2 <- 2.0              # bottom graph
ix <- 2.28; iw <- 1.45; ih <- 1.12 # insets
iy <- c("5" = 1.12, "6" = 0)
lx <- 2.35; ly <- c.h - 0.12       # legends

inch <- function(v) unit(v, "in")
txt  <- function(s, x, y, size = 8, ...) textGrob(s, inch(x), inch(y), gp = gpar(fontsize = size), ...)
bold <- function(s, x, y) textGrob(s, inch(x), inch(y), just = "left", gp = gpar(fontsize = 8, fontface = "bold"))
place <- function(p, x, y, w, h) {
  gTree(children = gList(ggplotGrob(p)), vp = viewport(inch(x), inch(y), inch(w), inch(h), just = c("left", "bottom")))
}
key <- function(x, y, pch, col) pointsGrob(inch(rep(x, length(y))), inch(y), pch = pch, size = unit(5, "pt"), gp = gpar(col = col))

cairo_pdf(here(output.path, "figS1C_graphs_insets.pdf"), width = c.w, height = c.h, family = "Arial")
grid.newpage()

leaders <- map(names(inset_pairs), function(k) {
  cl <- filter(hl, comm_infomap == as.integer(k))
  cx <- gx + gw * (mean(cl$x0) - rx[1]) / diff(rx)
  cy <- y2 + h2 * (mean(cl$y0) - ry[1]) / diff(ry)
  ty <- iy[[k]] + c(0.27, ih - 0.15)
  segmentsGrob(inch(cx), inch(cy), inch(ix), inch(ty), gp = gpar(lwd = 0.8))
})

insets <- map(names(inset_pairs), ~ place(inset_plot(.x), ix, iy[[.x]], iw, ih))

ax <- gx + gw * 0.62
labels <- list(
  txt("Community detection", gx + gw / 2, c.h - 0.08, 9),
  txt("Consensus communities", gx + gw / 2 - 0.25, y2 + h2 + 0.11, 9),
  linesGrob(inch(c(ax, ax)), inch(c(y1 - 0.04, y2 + h2 + 0.24)), arrow = arrow(length = inch(0.1), type = "closed"),
            gp = gpar(lwd = 2.5, fill = "black")),
  textGrob("Exclude dataset-\nspecific communities", inch(ax - 0.1), inch((y1 + y2 + h2 + 0.18) / 2), just = "right",
           gp = gpar(fontsize = 8, lineheight = 0.9)))

rc     <- range(igraph::E(graph)$cor)
cor_at <- c(0.7, 0.8, 0.9)
row_y  <- function(top, i) top - 0.14 * i
ly2    <- ly - 0.64
legends <- c(
  list(bold("Dataset", lx, ly), bold("Correlation", lx + 0.75, ly), bold("Consensus community", lx, ly2)),
  list(key(lx + 0.08, row_y(ly, 1:3), c(16, 17, 15), ds_cols),
       txt(names(ds_cols), lx + 0.2, row_y(ly, 1:3), just = "left"),
       segmentsGrob(inch(lx + 0.75), inch(row_y(ly, 1:3)), inch(lx + 0.95), inch(row_y(ly, 1:3)),
                    gp = gpar(col = alpha("black", 0.4 + 0.6 * (cor_at - rc[1]) / diff(rc)))),
       txt(cor_at, lx + 1.02, row_y(ly, 1:3), just = "left")),
  imap(comms, function(cm, i) {
    x <- lx + 0.08 + (i - 1) %/% 6 * 0.45; y <- row_y(ly2, (i - 1) %% 6 + 1)
    grobTree(key(x, y, 16, pal[i]), txt(cm, x + 0.1, y, just = "left"))
  }),
  list(key(lx + 0.08, row_y(ly2, 7), 16, "gray75"), txt("Excluded", lx + 0.18, row_y(ly2, 7), just = "left")))

g_C <- gTree(children = do.call(gList, unname(c(leaders, list(place(g_ds, gx, y1, gw, h1), place(g_ctp, gx, y2, gw, h2)),
                                                insets, labels, legends))))
grid.draw(g_C)
dev.off()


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

ctp_comms <- nodes %>% filter(CTP == "yes", !comm_infomap %in% c("CTP16", "CTP17")) %>% pull(comm_infomap) %>% unique()
totals <- df_counts %>%
  group_by(comm_infomap) %>%
  summarise(total_n = sum(n), .groups = "drop")

g_counts <- ggplot(df_counts, aes(x = comm_infomap, y = n, fill = dataset)) +
  geom_bar(stat = "identity") +
  scale_fill_brewer(palette = "Set1") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.22))) +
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
       device = cairo_pdf, family = "Arial", path = output.path, width = 6.5, height = 2)
saveRDS(list(C = g_C, D = g_counts), here(output.path, "FigS1CD_panels.rds"))

sessionInfo()
