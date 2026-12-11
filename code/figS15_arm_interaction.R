#' ---
#' title: Figure S15 — Treatment-interaction screen, IO + VEGF vs sunitinib
#' author: Roy Elias
#' date: 2026-11-10
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Trial analysis set from 3.13 (IM151, JR101, IM150), IO + VEGF vs sunitinib; IM150 atezolizumab
#' monotherapy excluded.
#' A  Subgroup forest, IM151 and JR101: IO + VEGF vs sunitinib HR within each level of TS, trajectory
#'      and utilization of R1-R4, MP-Prolif and the TME programs (one Cox model per subgroup).
#'      Interaction p: LRT of PFS ~ Arm * marker vs Arm + marker (TS and trajectory Other in the
#'      model, not plotted). Shaded: markers with p < 0.05 in at least one trial. All 17 programs and
#'      IM150 are in the CSV, with BH FDR across the 19 markers within each trial.
#' p values nominal. Panels are assembled in figS15.R (B-E come from fig7_tme_treatment.R).

library(here)
library(tidyverse)
library(survival)
library(patchwork)

here::i_am("code/figS15_arm_interaction.R")
output.path <- here("output/figS15/figS15_arm_interaction")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

# Inputs ####
d.all <- readRDS(here("output/3.13_define_trial_analysis_set/trial_analysis_set.rds"))
ctp <- c(paste0("R", 1:6), "MP-Prolif", "MP-Cilia", "MP-Trans", "MP-Unch", "MP-Ychr", "B-Epi", "B-RenEpi", "TME-Endo", "TME-Tcell", "TME-Myelo", "TME-Stroma")
util <- cbind(readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds")), readRDS(here("output/3.12_score_ctps_IM150/CTP_util.rds")))
util <- as_tibble(t(util[paste0(ctp, "_util"), ]) * 1L, rownames = "sampleID") %>% rename_with(~ sub("_util$", "", .x), -sampleID)
d <- d.all %>% filter(!is.na(ARM)) %>% select(sampleID, cohort, time, event, ARM, TS, Trajectory) %>%
  mutate(Trajectory = factor(replace_na(as.character(Trajectory), "Other"), levels = c("PBRM1-like", "BAP1-like", "Other"))) %>%
  left_join(util, by = "sampleID")
cat("All arms:", nrow(d.all), "| IO + VEGF vs sunitinib:", nrow(d), "\n"); print(table(d$cohort, d$ARM))
stopifnot(!anyNA(d[ctp]), !anyNA(d$TS), identical(d$`TME-Endo`, as.integer(d.all$`TME-Endo_util`[!is.na(d.all$ARM)])))
trials <- levels(d$cohort)


# Subgroup models ####
levs <- c(list(TS = c("Early", "Intermediate", "Late"), Trajectory = c("PBRM1-like", "BAP1-like")), set_names(rep(list(c("0", "1")), length(ctp)), ctp))
arm_hr <- function(x) {
  f <- summary(coxph(Surv(time, event) ~ ARM, x))
  tibble(n = nrow(x), events = sum(x$event), HR = f$conf.int[1], low = f$conf.int[3], high = f$conf.int[4], p.value = f$coefficients[5])
}
sg <- map_dfr(trials, function(co) {
  x <- filter(d, cohort == co)
  bind_rows(arm_hr(x) %>% mutate(marker = "All", level = "All"),
            imap_dfr(levs, function(l, m) map_dfr(l, ~ arm_hr(filter(x, as.character(.data[[m]]) == .x)) %>% mutate(marker = m, level = .x)))) %>%
    mutate(trial = co, .before = 1)
})
pint <- map_dfr(trials, function(co) {
  x <- filter(d, cohort == co)
  map_dfr(names(levs), function(m) {
    red <- coxph(as.formula(sprintf("Surv(time, event) ~ ARM + `%s`", m)), x)
    tibble(trial = co, marker = m, p.int = anova(red, update(red, as.formula(sprintf(". ~ ARM * `%s`", m))))[2, 4])
  })
}) %>% group_by(trial) %>% mutate(fdr = p.adjust(p.int, "BH")) %>% ungroup()
cat("\nInteraction p (LRT) and BH FDR:\n")
print(pint %>% mutate(across(c(p.int, fdr), ~ signif(.x, 2))) %>% pivot_wider(names_from = trial, values_from = c(p.int, fdr)), n = Inf)
write_csv(sg, here(output.path, "figS15A_subgroup_HR.csv"))
write_csv(pint, here(output.path, "figS15A_interaction_p.csv"))


# Forests ####
lab_lev <- function(m, l) if (m %in% c("TS", "Trajectory")) l else c(`0` = "Not utilized", `1` = "Utilized")[l]
forest <- function(sg, pint, show, hi, ft, tr.cols, tr.shp, fav, xlab) {
  lay <- bind_rows(tibble(marker = "All", level = "All", label = "All patients", hdr = FALSE),
                   map_dfr(show, ~ tibble(marker = .x, level = c(NA, levs[[.x]]), label = c(if (.x == "TS") "Transcriptomic stage" else .x, lab_lev(.x, levs[[.x]])),
                                          hdr = c(TRUE, rep(FALSE, length(levs[[.x]])))))) %>% mutate(y = rev(seq_len(n())))
  pd <- sg %>% filter(trial %in% ft) %>% inner_join(filter(lay, !hdr), by = c("marker", "level")) %>%
    mutate(trial = factor(trial, ft), yy = y + if (length(ft) > 1) if_else(trial == ft[1], 0.15, -0.15) else 0, txt = sprintf("%.2f (%.2f-%.2f)", HR, low, high))
  ph <- pint %>% filter(trial %in% ft) %>% inner_join(filter(lay, hdr), by = "marker") %>%
    mutate(txt = sprintf("p int %s", if_else(p.int < 0.001, "<0.001", sprintf("%.3f", p.int))), face = if_else(p.int < 0.05, "bold", "plain"))
  ytop <- max(lay$y) + 1; ylims <- c(0.4, ytop + 0.5)
  band <- if (length(hi)) geom_rect(data = lay %>% filter(marker %in% hi) %>% group_by(marker) %>% summarise(ymin = min(y) - 0.5, ymax = max(y) + 0.5),
                    aes(ymin = ymin, ymax = ymax), xmin = -Inf, xmax = Inf, fill = "#EEF1F6", color = NA, inherit.aes = FALSE)
  g_lab <- ggplot(lay, aes(0, y)) + band +
    geom_text(aes(label = label, x = if_else(hdr | marker == "All", 0, 0.07), fontface = if_else(hdr, "bold", "plain")), hjust = 0, size = 8 / .pt) +
    coord_cartesian(xlim = c(0, 1), ylim = ylims, clip = "off", expand = FALSE) + theme_void()
  g_hr <- ggplot(pd, aes(HR, yy, color = trial, shape = trial)) + band +
    geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, color = "gray40") +
    geom_errorbar(aes(xmin = low, xmax = high), width = 0, linewidth = 0.4, orientation = "y") + geom_point(size = 1.4) +
    annotate("text", x = c(0.42, 2.4), y = ytop + 0.1, label = fav, size = 8 / .pt) +
    scale_color_manual(values = tr.cols, guide = "none") + scale_shape_manual(values = tr.shp, guide = "none") +
    scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4"), limits = c(0.2, 5), expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) + coord_cartesian(ylim = ylims, clip = "off") +
    labs(x = xlab, y = NULL) + theme_classic(base_size = 8) +
    theme(text = element_text(size = 8, color = "black"), axis.text.x = element_text(size = 8, color = "black"), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), axis.line.y = element_blank())
  tr_text <- function(k) {
    ggplot(filter(pd, trial == k), aes(0, y)) + band + geom_text(aes(label = txt), x = 0.04, hjust = 0, size = 8 / .pt, color = tr.cols[[k]]) +
      geom_text(data = filter(ph, trial == k), aes(label = txt, fontface = face), x = 0.04, hjust = 0, size = 8 / .pt, color = tr.cols[[k]]) +
      annotate("point", x = 0.06, y = ytop + 0.1, shape = tr.shp[[k]], color = tr.cols[[k]], size = 1.5) +
      annotate("text", x = 0.13, y = ytop + 0.1, label = k, hjust = 0, size = 8 / .pt, fontface = "bold", color = tr.cols[[k]]) +
      coord_cartesian(xlim = c(0, 1), ylim = ylims, clip = "off", expand = FALSE) + theme_void()
  }
  cols <- c(map(ft, tr_text), if (length(ft) == 1) list(plot_spacer()))
  list(plot = reduce(c(list(g_lab, g_hr), cols), `+`) + plot_layout(widths = c(3.4, 7.4, 3.6, 3.6)) & theme(plot.margin = margin(0, 0, 0, 0)),
       rows = nrow(lay))
}
tme <- c("TME-Endo", "TME-Tcell", "TME-Myelo", "TME-Stroma")
pA <- forest(sg, pint, c("TS", "Trajectory", paste0("R", 1:4), "MP-Prolif", tme), c("TS", "R1", "R2", "MP-Prolif", "TME-Endo", "TME-Tcell"),
             c("IM151", "JR101"), c(IM151 = "#5B3A8C", JR101 = "#C77C14"), c(IM151 = 16, JR101 = 15),
             c("Favors IO + VEGF", "Favors sunitinib"), "IO + VEGF vs sunitinib, HR for progression or death (95% CI)")


saveRDS(list(A = pA$plot, A.rows = pA$rows), here(output.path, "FigS15_panels.rds"))

sessionInfo()
