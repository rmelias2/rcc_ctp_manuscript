#' ---
#' title: Figure 2 — assembled panel
#' author: Roy Elias
#' date: 2026-10-15
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Left: one stack sharing the 17 CTP columns (A ORA, B scRNA compartments,
#' D normal / tumor / tumorgraft, F published signatures). Right: C, Li UMAPs,
#' and E, example CTPs across normal / tumor / tumorgraft. Panels are built in fig2A_ORA.R,
#' fig2_UMAP_dotplot.R and fig2_PDX.R.

library(here)
library(tidyverse)
library(ComplexHeatmap)
library(patchwork)

here::i_am("code/fig2.R")
output.path <- here("output/fig2")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
pA <- readRDS(here("output/fig2/fig2A_ORA/Fig2A_panel.rds"))
pB <- readRDS(here("output/fig2/fig2_UMAP_dotplot/Fig2B_panel.rds"))
pC <- readRDS(here("output/fig2/fig2_UMAP_dotplot/Fig2C_panel.rds"))
pD <- readRDS(here("output/fig2/fig2_PDX/Fig2D_panel.rds"))
pE <- readRDS(here("output/fig2/fig2_PDX/Fig2E_panel.rds"))
pF <- readRDS(here("output/fig2/fig2A_ORA/Fig2F_panel.rds"))

stopifnot(identical(colnames(pA$ht@matrix), colnames(pF$ht@matrix)),
          identical(colnames(pA$ht@matrix), colnames(pB$ht@matrix)),
          identical(colnames(pA$ht@matrix), colnames(pD$ht@matrix)))


# Left stack ####
class.cols <- c(R = "#6A3D9A", TME = "#009E73", B = "#E69F00", MP = "gray50")
class_strip <- HeatmapAnnotation(
  class = anno_block(gp = gpar(fill = class.cols, col = NA),
                     labels = c("RCC", "TME", "B", "MP"),
                     labels_gp = gpar(col = "white", fontsize = 8, fontface = "bold"),
                     height = unit(3.5, "mm")))

hA <- pA$ht; hA@column_names_param$show <- FALSE
hB <- pB$ht; hB@column_names_param$show <- FALSE
hD <- pD$ht; hD@column_names_param$show <- FALSE
hF <- pF$ht

stack <- class_strip %v% hA %v% hB %v% hD %v% hF


# Legends: color bars with vertical titles, 10 mm long ####
bar.param <- list(title_position = "leftcenter-rot", legend_height = unit(10, "mm"), grid_width = unit(3, "mm"),
                  title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 8))
bar_legend <- function(h, ...) {
  color_mapping_legend(h@matrix_color_mapping, plot = FALSE,
                       param = modifyList(h@matrix_legend_param, c(list(...), bar.param)))
}
lgd.panel <- list(
  A = bar_legend(hA),
  B = packLegend(bar_legend(hB, title = "Log OR", at = c(-8, 0, 8), labels = c("\u2264-8", "0", "\u22658")),
                 pB$lgd[[2]], direction = "vertical", gap = unit(1, "mm")),
  D = bar_legend(hD, title = "% utilizing", at = c(0, 0.5, 1), labels = c("0", "50", "100")),
  F = bar_legend(hF)
)


# Draw ####
fig.h  <- 24 / 2.54
left.w <- unit(12.2, "cm")
umap.w <- unit(2.2, "cm")
lgd.C  <- packLegend(list = pC$lgd, direction = "vertical", gap = unit(3, "mm"))
cm     <- function(u) convertWidth(u, "cm", valueOnly = TRUE)

draw_fig2 <- function() {
  grid.newpage()
  pushViewport(viewport(x = 0, width = left.w, just = "left"))
  ht <- draw(stack, newpage = FALSE, ht_gap = unit(2.5, "mm"),
             show_heatmap_legend = FALSE, show_annotation_legend = FALSE)
  body.loc <- map(c(A = hA@name, B = hB@name, D = hD@name, F = hF@name), function(nm) {
    n.slice <- length(ht@ht_list[[nm]]@row_order_list)
    decorate_heatmap_body(nm, row_slice = 1, column_slice = 1, {
      top <- deviceLoc(unit(0, "npc"), unit(1, "npc"))
    }, envir = environment())
    decorate_heatmap_body(nm, row_slice = n.slice, column_slice = 4, {
      bottom <- deviceLoc(unit(1, "npc"), unit(0, "npc"))
    }, envir = environment())
    list(top = top$y, bottom = bottom$y, right = bottom$x)
  })
  popViewport()

  for (k in names(body.loc)) {
    grid.text(k, x = unit(2, "mm"), y = body.loc[[k]]$top, just = c("left", "top"),
              gp = gpar(fontsize = 10, fontface = "bold"))
  }

  ## Each heatmap legend beside its panel, vertically centred ##
  leg.x <- body.loc$A$right + unit(22, "mm")
  for (k in names(lgd.panel)) {
    draw(lgd.panel[[k]], x = leg.x, y = 0.5 * (body.loc[[k]]$top + body.loc[[k]]$bottom),
         just = c("left", "center"))
  }

  ## C: one column of UMAPs, its legends to the right ##
  umap.x   <- leg.x + unit(max(map_dbl(lgd.panel, ~ cm(widthDetails(.x@grob)))) + 0.3, "cm")
  umap.top <- body.loc$A$top + unit(9, "mm")
  pushViewport(viewport(x = umap.x, y = umap.top, width = umap.w, height = 4 * umap.w + unit(14, "mm"),
                        just = c("left", "top")))
  print(pC$plot, newpage = FALSE)
  popViewport()
  grid.text("C", x = umap.x - unit(3, "mm"), y = umap.top, just = c("left", "top"),
            gp = gpar(fontsize = 10, fontface = "bold"))
  draw(lgd.C, x = umap.x + umap.w + unit(1, "mm"), y = umap.top - unit(4, "mm"), just = c("left", "top"))

  ## E: example CTPs across normal / tumor / tumorgraft, below C ##
  f.top <- umap.top - 4 * umap.w - unit(20, "mm")
  pushViewport(viewport(x = umap.x - unit(2, "mm"), y = f.top, width = unit(3.0, "cm"), height = unit(10.8, "cm"),
                        just = c("left", "top")))
  print(pE + theme(legend.position = "none"), newpage = FALSE)
  popViewport()
  grid.text("E", x = umap.x - unit(3, "mm"), y = f.top + unit(2, "mm"), just = c("left", "top"),
            gp = gpar(fontsize = 10, fontface = "bold"))
  max(cm(umap.x + umap.w) + 0.1 + cm(widthDetails(lgd.C@grob)), cm(umap.x) + 4.2) + 0.2
}

## Pass 1 measures the right edge, pass 2 draws on a page of that width ##
pdf(NULL, width = 20 / 2.54, height = fig.h)
fig.w.cm <- draw_fig2()
dev.off()
cat("Figure width (cm):", round(fig.w.cm, 2), "\n")

cairo_pdf(here(output.path, "Figure2.pdf"), width = fig.w.cm / 2.54, height = fig.h, family = "Arial")
draw_fig2()
dev.off()

sessionInfo()
