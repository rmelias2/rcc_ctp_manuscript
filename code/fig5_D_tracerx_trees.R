#' ---
#' title: Figure 5D — TRACERx Renal phylogenies with regional CTPscores (K153, K136, K228)
#' author: Roy Elias
#' date: 2026-10-29
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Clone trees from TRACERx Renal clones_annotation.txt (parent_clone, events), pruned to
#' RNA-sequenced regions; each region placed at its terminal clone. Branches coloured by
#' trajectory, leaf tips by TS (rC3TP::ctp_calls, inclusive mode, on the 3.06 z-scores).

library(here)
library(tidyverse)
library(circlize)
library(patchwork)
library(ComplexHeatmap)

here::i_am("code/fig5_D_tracerx_trees.R")
output.path <- here("output/fig5/fig5_D_tracerx_trees")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

pt8 <- 8 / .pt
ts_cols   <- c("Early" = "darkgreen", "Intermediate" = "orange", "Late" = "red")
traj_cols <- c("PBRM1-like" = "brown", "BAP1-like" = "blue")
zcol <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))
ctps <- c("R1", "R2", "R4", "R3", "MP-Prolif")


# Inputs ####
z.tx <- read_rds(here("output/3.06_score_ctps_tracerx/tracerx_zscores.rds"))
inc  <- rC3TP::ctp_calls(z.tx, mode = "inclusive")


# Trees ####
## nodes: clone, parent, branch label, colour; leaves: region, clone, label (top to bottom) ##
dx <- 1.8; xl <- 3.5 * dx; xc <- xl + 1.3 + 0.62 * (0:(length(ctps) + 1)) + c(0, 0, rep(0.3, length(ctps)))
tree <- function(pt, nodes, leaves, header = FALSE, pad = 1.0) {
  n <- nrow(leaves)
  leaves <- leaves %>% mutate(sampleID = paste0(pt, "_", region), y = rev(seq_len(n))) %>% left_join(inc, by = "sampleID")
  stopifnot(!anyNA(leaves$TS), all(leaves$sampleID %in% colnames(z.tx)))
  dep <- function(id) { p <- nodes$parent[nodes$id == id]; if (p == "GL") 1 else 1 + dep(p) }
  nodes$nx <- map_dbl(nodes$id, dep) * dx
  ky <- function(id) mean(c(leaves$y[leaves$clone == id], map_dbl(nodes$id[nodes$parent == id], ky)))
  nodes$ny <- map_dbl(nodes$id, ky)
  nodes$px <- ifelse(nodes$parent == "GL", -1.4, nodes$nx[match(nodes$parent, nodes$id)])
  vert <- map_dfr(seq_len(nrow(nodes)), function(i) { cy <- c(leaves$y[leaves$clone == nodes$id[i]], nodes$ny[nodes$parent == nodes$id[i]])
    if (length(cy) > 1) tibble(x = nodes$nx[i], xend = nodes$nx[i], y = min(cy), yend = max(cy), col = nodes$col[i]) })
  seg <- bind_rows(transmute(nodes, x = px, xend = nx, y = ny, yend = ny, col), vert,
    leaves %>% left_join(select(nodes, clone = id, nx), by = "clone") %>% transmute(x = xl - 0.8, xend = xl, y, yend = y, col = ts_cols[TS]),
    leaves %>% left_join(select(nodes, clone = id, nx, col), by = "clone") %>% transmute(x = nx, xend = xl - 0.8, y, yend = y, col))
  ev <- nodes %>% filter(lab != "") %>% mutate(x = (px + nx) / 2)
  tl <- map_dfr(seq_along(ctps), ~ tibble(x = xc[.x + 2], y = leaves$y, z = z.tx[ctps[.x], leaves$sampleID]))
  top <- n + pad + if (header) 2.4 else 0
  g <- ggplot() +
    geom_segment(data = seg, aes(x, y, xend = xend, yend = yend), color = seg$col, linewidth = 0.8, lineend = "butt") +
    geom_text(data = ev, aes(x, ny, label = lab), color = ev$col, vjust = -0.3, size = pt8, family = "Arial", lineheight = 0.85, fontface = "italic") +
    geom_text(data = leaves, aes(xl + 0.1, y, label = lab), hjust = 0, size = pt8, family = "Arial") +
    geom_tile(data = tl, aes(x, y), fill = zcol(tl$z), width = 0.56, height = 0.86) +
    geom_tile(data = leaves, aes(xc[1], y), fill = ts_cols[leaves$TS], width = 0.56, height = 0.86) +
    geom_tile(data = leaves, aes(xc[2], y), fill = traj_cols[leaves$Trajectory], width = 0.56, height = 0.86) +
    annotate("segment", x = mean(xc[2:3]), xend = mean(xc[2:3]), y = 0.5, yend = n + 0.5, linewidth = 0.6) +
    annotate("text", x = -1.4, y = n + 0.9, label = pt, hjust = 0, vjust = 1, size = pt8, family = "Arial", fontface = "bold") +
    scale_x_continuous(limits = c(-1.5, max(xc) + 0.3), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.45, top), expand = c(0, 0)) +
    theme_void(base_family = "Arial") + theme(plot.margin = margin(0, 2, 0, 2))
  if (header) g <- g + annotate("text", x = xc, y = n + 0.65, label = c("TS", "Trajectory", ctps), angle = 90, hjust = 0, size = pt8, family = "Arial")
  attr(g, "h") <- top - 0.45; g
}
B <- traj_cols[["BAP1-like"]]; P <- traj_cols[["PBRM1-like"]]

gK136 <- tree("K136",
  tribble(~id, ~parent, ~lab, ~col,
    "C1", "GL", "VHL, PBRM1\n3p loss", P, "C2", "C1", "", P, "C3", "C1", "BAP1, TSC1\n9, 14q loss", P),
  tribble(~region, ~clone, ~lab, "R5", "C3", "R5", "R2", "C2", "R2"), pad = 1.6)
gK228 <- tree("K228",
  tribble(~id, ~parent, ~lab, ~col,
    "C1", "GL", "PBRM1\n3p loss", P, "C2", "C1", "TP53\n9p loss", P, "C8", "C2", "", P, "C3", "C2", "", P),
  tribble(~region, ~clone, ~lab, "R3", "C8", "R3", "R6", "C3", "R6", "R9", "C1", "R9"))
gK153 <- tree("K153",
  tribble(~id, ~parent, ~lab, ~col,
    "C1", "GL", "VHL\n3p loss", "black", "C4", "C1", "BAP1\n9p, 14q loss", B, "C8", "C1", "PBRM1", P,
    "C9", "C8", "PIK3CA", P, "C20", "C8", "SETD2", P, "C19", "C8", "SETD2", P),
  tribble(~region, ~clone, ~lab, "R59", "C4", "R59", "R26", "C4", "R26", "R4", "C4", "R4",
          "R54", "C9", "R54", "R55", "C20", "R55", "R58", "C19", "R58"), header = TRUE)

## legends ##
pl <- list(title_gp = gpar(fontsize = 8, fontfamily = "Arial"), labels_gp = gpar(fontsize = 8, fontfamily = "Arial"))
leg <- wrap_elements(full = grid.grabExpr(draw(packLegend(
  do.call(Legend, c(list(col_fun = zcol, title = "CTPscore", at = c(-4, 0, 4), direction = "horizontal", legend_width = unit(15, "mm")), pl)),
  do.call(Legend, c(list(labels = names(traj_cols), title = "Trajectory", legend_gp = gpar(fill = traj_cols)), pl)),
  do.call(Legend, c(list(labels = names(ts_cols), title = "Transcriptomic stage", legend_gp = gpar(fill = ts_cols)), pl)),
  row_gap = unit(5, "mm")), x = unit(3, "mm"), just = "left")))

trees <- list(gK153, gK136, gK228)
panel <- wrap_plots(trees, ncol = 1, heights = map_dbl(trees, ~ attr(.x, "h")))
g <- (panel | leg) + plot_layout(widths = c(1, 0.22))
saveRDS(patchworkGrob(g), here(output.path, "Fig5D_panel.rds"))
ggsave(here(output.path, "Fig5D_trees.pdf"), g, width = 7.2, height = 3.9, device = cairo_pdf, family = "Arial")

sessionInfo()
