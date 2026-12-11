#' ---
#' title: Figure 7 — TS and TME programs interact with treatment
#' author: Roy Elias
#' date: 2026-11-02
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Trial analysis set from 3.13 (IM151, JR101, IM150), IO + VEGF vs sunitinib; IM150 atezolizumab
#' monotherapy excluded.
#'   A  One Cox model per trial: PFS ~ Arm * (TS + TME-Endo + TME-Tcell). TS reference Early; TME
#'      programs utilized vs not. TME-Myelo and TME-Stroma are left out on the single-program screen
#'      (Fig S15A). Forest shows TS Late vs Early and TME-Endo only, per trial and for the
#'      trial-stratified model of all three trials: HR within each arm, interaction ratio (HR on
#'      IO + VEGF / HR on sunitinib), Wald p. All terms are in Table S9.
#'   B  PFS by arm in TS Early and Late by TME-Endo utilization, IM151 and JR101, with the unadjusted
#'      Cox HR, median PFS and n per arm. TS Late cells are Figure 7B-E, TS Early cells Figure S15B-E.
#' p values nominal. Panels are assembled in fig7.R and figS15.R.

library(here)
library(tidyverse)
library(survival)
library(ggsurvfit)
library(patchwork)

here::i_am("code/fig7_tme_treatment.R")
output.path <- here("output/fig7/fig7_tme_treatment")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/km_panel.R"))


# Palettes ####
arm.cols <- c("Sunitinib" = "#CB181D", "IO + VEGF" = "#2166AC")
arm.shp  <- c("Sunitinib" = 16, "IO + VEGF" = 15)


# Inputs ####
d.all <- readRDS(here("output/3.13_define_trial_analysis_set/trial_analysis_set.rds"))
d <- d.all %>% filter(!is.na(ARM)) %>% rename(Endo = `TME-Endo_util`, Tcell = `TME-Tcell_util`)
cat("All arms:", nrow(d.all), "| IO + VEGF vs sunitinib:", nrow(d), "\n"); print(table(d$cohort, d$ARM))
stopifnot(!anyNA(d$Endo), !anyNA(d$Tcell), !anyNA(d$TS))
trials <- levels(d$cohort)


# Panel A: model ####
terms <- c(`Intermediate vs Early` = "TSIntermediate", `Late vs Early` = "TSLate", `Other vs Early` = "TSOther",
           `TME-Endo` = "Endo", `TME-Tcell` = "Tcell")
fits <- map(set_names(trials), ~ coxph(Surv(time, event) ~ ARM * (TS + Endo + Tcell), data = filter(d, cohort == .x)))
arm_hr <- function(f, co, terms) {
  b <- coef(f); V <- vcov(f)
  imap_dfr(terms, function(tm, lab) {
    it <- paste0("ARMIO + VEGF:", tm); stopifnot(tm %in% names(b), it %in% names(b))
    e  <- c(Sunitinib = unname(b[tm]), `IO + VEGF` = unname(b[tm] + b[it]))
    se <- c(Sunitinib = sqrt(V[tm, tm]), `IO + VEGF` = sqrt(V[tm, tm] + V[it, it] + 2 * V[tm, it]))
    tibble(trial = co, n = f$n, events = f$nevent, label = lab, arm = names(e), HR = exp(e),
           low = exp(e - 1.96 * se), high = exp(e + 1.96 * se), p.value = 2 * pnorm(-abs(e / se)),
           int.ratio = exp(unname(b[it])), int.low = exp(unname(b[it]) - 1.96 * sqrt(V[it, it])),
           int.high = exp(unname(b[it]) + 1.96 * sqrt(V[it, it])), int.p = 2 * pnorm(-abs(unname(b[it]) / sqrt(V[it, it]))))
  })
}
res <- imap_dfr(fits, arm_hr, terms = terms)
arm.main <- imap_dfr(fits, function(f, co) {
  s <- summary(f); i <- "ARMIO + VEGF"
  tibble(trial = co, HR = s$conf.int[i, 1], low = s$conf.int[i, 3], high = s$conf.int[i, 4], p.value = s$coefficients[i, "Pr(>|z|)"])
})
lrt <- imap_dfr(fits, function(f, co) {
  x <- filter(d, cohort == co); red <- function(fo) anova(coxph(fo, data = x), f)[2, 4]
  tibble(trial = co, test = c("Arm x TS (3 df)", "Arm x TME (2 df)", "Arm x TME-Endo (1 df)"),
         p = c(red(Surv(time, event) ~ ARM * (Endo + Tcell) + TS), red(Surv(time, event) ~ ARM * TS + Endo + Tcell),
               red(Surv(time, event) ~ ARM * (TS + Tcell) + Endo)))
})
pool <- summary(coxph(Surv(time, event) ~ strata(cohort) + ARM:cohort + TS + Endo + Tcell + ARM:TS + ARM:Endo + ARM:Tcell, data = d))
k <- grep("(Endo|Tcell):ARM", rownames(pool$conf.int))
pooled <- tibble(term = rownames(pool$conf.int)[k], ratio = pool$conf.int[k, 1], low = pool$conf.int[k, 3], high = pool$conf.int[k, 4],
                 p = pool$coefficients[k, "Pr(>|z|)"])
cat("\nInteraction ratios:\n")
print(res %>% distinct(trial, label, int.ratio, int.low, int.high, int.p) %>% mutate(across(where(is.double), ~ signif(.x, 3))), n = Inf)
cat("\nArm term (reference profile):\n"); print(arm.main)
cat("\nLRT:\n"); print(lrt)
cat("\nTrial-stratified interactions, all three trials:\n"); print(pooled)
cat("\nPH (cox.zph):\n"); iwalk(fits, ~ { cat(.y, "\n"); print(signif(cox.zph(.x)$table[, "p"], 2)) })
write_csv(res, here(output.path, "fig7A_model_HRs.csv"))
write_csv(arm.main, here(output.path, "fig7A_arm_term.csv"))
write_csv(lrt, here(output.path, "fig7A_LRT.csv"))
write_csv(pooled, here(output.path, "fig7A_pooled_interactions.csv"))
write_csv(imap_dfr(fits, ~ as_tibble(cox.zph(.x)$table, rownames = "term") %>% mutate(trial = .y, .before = 1)), here(output.path, "fig7A_PH.csv"))


# Panel A: forest ####
# same model as `pool`, parametrised so the within-arm HRs can be read off
fit.all <- coxph(Surv(time, event) ~ ARM * (TS + Endo + Tcell) + arm.JR101 + arm.IM150 + strata(cohort),
                 data = d %>% mutate(arm.JR101 = as.integer(ARM == "IO + VEGF" & cohort == "JR101"), arm.IM150 = as.integer(ARM == "IO + VEGF" & cohort == "IM150")))
blk <- c(`Late vs Early` = "Transcriptomic stage, Late vs Early", `TME-Endo` = "TME-Endo, utilized vs not")
resA <- bind_rows(res, arm_hr(fit.all, "All trials", terms)) %>% filter(label %in% names(blk))
stopifnot(isTRUE(all.equal(resA$int.ratio[resA$trial == "All trials" & resA$label == "TME-Endo"][1], unname(pooled$ratio[pooled$term == "Endo:ARMIO + VEGF"]))))
cat("\nPanel A rows:\n"); print(resA %>% mutate(across(where(is.double), ~ signif(.x, 3))), n = Inf, width = Inf)
write_csv(resA, here(output.path, "fig7A_forest.csv"))

rows <- c(trials, "All trials")
lay <- imap_dfr(blk, ~ tibble(label = .y, trial = c(NA, rows), lab = c(.x, rows))) %>%
  left_join(distinct(resA, trial, n, events), by = "trial") %>%
  mutate(hdr = is.na(trial), lab = if_else(hdr, lab, sprintf("%s (%d/%d)", trial, events, n)),
         y = rev(seq_len(n())) + if_else(label == "Late vs Early", 0.6, 0))
pd <- resA %>% inner_join(filter(lay, !hdr) %>% select(label, trial, y), by = c("label", "trial")) %>%
  mutate(yy = y + if_else(arm == "Sunitinib", 0.16, -0.16), arm = factor(arm, names(arm.cols)))
tx <- pd %>% distinct(label, trial, y, int.ratio, int.low, int.high, int.p) %>%
  mutate(txt = sprintf("%.2f (%.2f-%.2f)", int.ratio, int.low, int.high), ptxt = if_else(int.p < 0.001, "<0.001", sprintf("%.3f", int.p)))
ytop <- max(lay$y) + 1; ylims <- c(0.4, ytop + 0.5)
g_lab <- ggplot(lay, aes(0, y)) +
  geom_text(aes(label = lab, x = if_else(hdr, 0, 0.05), fontface = if_else(hdr | trial == "All trials", "bold", "plain")), hjust = 0, size = 8 / .pt) +
  coord_cartesian(xlim = c(0, 1), ylim = ylims, clip = "off", expand = FALSE) + theme_void()
g_hr <- ggplot(pd, aes(HR, yy, color = arm, shape = arm)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, color = "gray40") +
  geom_errorbar(aes(xmin = low, xmax = high), width = 0, linewidth = 0.4, orientation = "y") + geom_point(size = 1.8) +
  annotate("point", x = c(0.16, 1.5), y = ytop, shape = arm.shp, color = arm.cols, size = 1.8) +
  annotate("text", x = c(0.185, 1.74), y = ytop, label = names(arm.shp), hjust = 0, size = 8 / .pt, fontface = "bold", color = arm.cols) +
  scale_color_manual(values = arm.cols, guide = "none") + scale_shape_manual(values = arm.shp, guide = "none") +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4"), limits = c(0.13, 5), expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) + coord_cartesian(ylim = ylims, clip = "off") +
  labs(x = "Hazard ratio for progression or death within arm (95% CI)", y = NULL) + theme_classic(base_size = 8) +
  theme(text = element_text(size = 8, color = "black"), axis.text.x = element_text(size = 8, color = "black"), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), axis.line.y = element_blank())
g_tx <- ggplot(tx, aes(0, y)) + geom_text(aes(label = txt), x = 0.05, hjust = 0, size = 8 / .pt) + geom_text(aes(label = ptxt), x = 0.75, hjust = 0, size = 8 / .pt) +
  annotate("text", x = c(0.05, 0.75), y = ytop, label = c("Interaction ratio", "p"), hjust = 0, size = 8 / .pt, fontface = "bold") +
  coord_cartesian(xlim = c(0, 1), ylim = ylims, clip = "off", expand = FALSE) + theme_void()
pA <- g_lab + g_hr + g_tx + plot_layout(widths = c(5.2, 6.4, 3.6)) & theme(plot.margin = margin(0, 0, 0, 0))


# Panel B ####
d <- d %>% mutate(Arm = factor(if_else(ARM == "Sunitinib", "S", "IO"), c("S", "IO")))
km.cols <- c(S = arm.cols[["Sunitinib"]], IO = arm.cols[["IO + VEGF"]])
cell <- expand_grid(TS = c("Early", "Late"), Endo = 0:1)
cell_stat <- function(x) {
  f  <- summary(coxph(Surv(time, event) ~ Arm, x))
  md <- summary(survfit(Surv(time, event) ~ Arm, x))$table[, "median"]
  tibble(n.IO = sum(x$Arm == "IO"), n.S = sum(x$Arm == "S"), events = sum(x$event), HR = f$conf.int[1], low = f$conf.int[3],
         high = f$conf.int[4], p.value = f$coefficients[5], median.IO = md[2], median.S = md[1])
}
get_cell <- function(co, ts, e) filter(d, cohort == co, TS == ts, Endo == e)
km.res <- expand_grid(trial = trials, cell) %>%
  pmap_dfr(function(trial, TS, Endo) cell_stat(get_cell(trial, TS, Endo)) %>% mutate(trial, TS, Endo, .before = 1))
cat("\nTreatment HR (IO + VEGF vs sunitinib):\n"); print(km.res %>% mutate(across(where(is.double), ~ signif(.x, 3))), n = Inf)
write_csv(km.res, here(output.path, "fig7B_treatment_HR.csv"))
three <- map_dfr(trials, function(co) {
  x <- d %>% filter(cohort == co, TS %in% c("Early", "Late")) %>% mutate(TS = droplevels(TS))
  tibble(trial = co, n = nrow(x), p.three.way = anova(coxph(Surv(time, event) ~ Arm * TS + Arm * Endo + TS:Endo, x),
                                                      coxph(Surv(time, event) ~ Arm * TS * Endo, x))[2, 4])
})
cat("\nArm x TS x TME-Endo LRT, Early and Late only:\n"); print(three)
write_csv(three, here(output.path, "fig7B_three_way_LRT.csv"))
fmt_m <- function(v) ifelse(is.na(v), "NR", sprintf("%.1f", v))
km_cell <- function(co, ts, e) {
  k <- filter(km.res, trial == co, TS == ts, Endo == e)
  km_panel(get_cell(co, ts, e), "time", "event", "Arm", km.cols, "PFS (mo)",
           label = sprintf("HR %.2f (%.2f-%.2f)\n%s vs %s mo\n%d/%d patients", k$HR, k$low, k$high, fmt_m(k$median.IO), fmt_m(k$median.S), k$n.IO, k$n.S),
           label.x = 30, label.y = 1.42, label.hjust = 1, label.vjust = 1, xmax = 30, legend.nrow = 1, risktable.height = 0.27,
           legend.position = "none", y.max = 1.42, x.by = 10, x.lo = -4)
}
pB <- map(c("IM151", "JR101"), function(co) pmap(cell, function(TS, Endo) km_cell(co, TS, Endo))) %>% flatten()

saveRDS(list(A = pA, B = pB), here(output.path, "Fig7_panels.rds"))

sessionInfo()
