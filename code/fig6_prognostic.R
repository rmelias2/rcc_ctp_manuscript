#' ---
#' title: Figure 6 — Transcriptomic stage and recurrence after nephrectomy
#' author: Roy Elias
#' date: 2026-11-10
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' TCGA-KIRC stage I-III, one sample per patient (first sample ID in sort order: the original -01A aliquot),
#' progression-free interval (TCGA-CDR, Liu 2018); IMmotion010 (adjuvant atezolizumab vs placebo), baseline
#' nephrectomy transcriptomes, both arms (collaborator calls; data/IMM010), disease-free survival.
#'   A  TCGA PFI by TS     B  IMmotion010 DFS by TS
#'   C  Recurrence forest, TCGA PFI (top) and IMmotion010 DFS (bottom): one Cox model per cohort,
#'      TS + the four TME programs (utilized vs not), IMmotion010 stratified by arm; LRT for the
#'      TME programs added to TS.
#' KM: log-rank test; Cox HR vs Early. Numbers behind every panel are written to CSV. Panels are
#' assembled in fig6.R.

library(here)
library(tidyverse)
library(survival)
library(ggsurvfit)
library(scales)
library(patchwork)

here::i_am("code/fig6_prognostic.R")
output.path <- here("output/fig6/fig6_prognostic")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/km_panel.R"))


# Palettes ####
ts.cols   <- c("Early" = "darkgreen", "Intermediate" = "orange", "Late" = "red", "Other" = "gray70")


# Inputs ####
meta  <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"), show_col_types = FALSE)
calls <- readRDS(here("output/3.01_score_ctps_bulk/CTP_calls.rds")) %>% as_tibble()
tme   <- paste0("TME-", c("Endo", "Tcell", "Myelo", "Stroma"), "_util")
util  <- as_tibble(t(readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))[tme, ]) * 1L, rownames = "sampleID")
cdr   <- readxl::read_excel(here("data/PANCAN/raw_download/TCGA-CDR-SupplementalTableS1.xlsx"),
                            sheet = 1, guess_max = 20000, .name_repair = "unique_quiet") %>%
  filter(type == "KIRC") %>%
  transmute(ptID = bcr_patient_barcode, PFI = as.numeric(PFI), PFI.time = as.numeric(PFI.time) / 30.44)
stopifnot(!anyDuplicated(cdr$ptID))
imm <- read_csv(here("data/IMM010/Metadata_IMmotion010_Baseline_TranscriptomicsOnly_20260603_RoyCTP.csv"),
                show_col_types = FALSE)


# TCGA frame ####
tcga.all <- meta %>% filter(cohort == "TCGA", type == "Tumor")
tcga <- tcga.all %>% arrange(sampleID) %>% distinct(ptID, .keep_all = TRUE) %>%
  left_join(calls, by = "sampleID") %>%
  left_join(util, by = "sampleID") %>%
  left_join(cdr, by = "ptID") %>%
  mutate(TS    = factor(replace_na(TS, "Other"), levels = names(ts.cols)),
         Stage = factor(Stage, levels = paste("Stage", c("I", "II", "III", "IV")), labels = c("I", "II", "III", "IV")),
         Grade = factor(recode(Grade, G1 = "G1-2", G2 = "G1-2"), levels = c("G1-2", "G3", "G4")))
cat("TCGA tumors:", nrow(tcga.all), "samples ->", nrow(tcga), "patients (one sample each)\n")
stopifnot(!anyDuplicated(tcga$ptID), !anyNA(tcga[tme]))


# Survival frames ####
pfi <- tcga %>% filter(Stage %in% c("I", "II", "III"), !is.na(PFI), !is.na(PFI.time))
cat("\nTCGA stage I-III with PFI:", nrow(pfi), "patients,", sum(pfi$PFI), "events\n")

imm <- imm %>%
  transmute(sampleID = HASHED_RNA_SAMPLE_ID, DFS.time = DFS_MONTHS, DFS = as.integer(DFS_CENSOR),
            TS = factor(TS, levels = names(ts.cols)),
            arm = factor(TREATMENT_ARM), risk = factor(SCORE, levels = c("T2/T3a", "T3b/c/T4/N+", "M1 NED")),
            across(all_of(tme), as.integer))
stopifnot(!anyDuplicated(imm$sampleID), !anyNA(imm))
cat("IMmotion010 baseline:", nrow(imm), "patients,", sum(imm$DFS), "DFS events\n")


# KM panels ####
km_set <- function(d, time, event, group, cols, xlab, drop = NULL, label.x = 0) {
  hr  <- cox_hr_lines(d, time, event, group, drop = drop)
  ann <- paste(c(logrank_p(d, time, event, group), sprintf("%d events / %d patients", sum(d[[event]]), nrow(d)), hr), collapse = "\n")
  list(plot = km_panel(d, time, event, group, cols, xlab, label = ann, label.x = label.x, legend.nrow = 1, risktable.height = 0.25),
       cox = attr(hr, "table") %>% mutate(logrank = logrank_p(d, time, event, group)))
}
kms <- list(A = km_set(pfi, "PFI.time", "PFI", "TS", ts.cols, "Progression-free interval (mo)", drop = "Other"),
            B = km_set(imm, "DFS.time", "DFS", "TS", ts.cols, "Disease-free survival (mo)", drop = "Other"))
cox <- imap_dfr(kms, ~ .x$cox %>% mutate(panel = .y, .before = 1))
cat("\nCox HRs behind the KM panels:\n"); print(cox %>% mutate(across(c(HR, low, high), ~ round(.x, 2)), p.value = signif(p.value, 2)), width = Inf)
write_csv(cox, here(output.path, "fig6AB_cox.csv"))


# Forest ####
coh <- list(TCGA = list(d = pfi, time = "PFI.time", event = "PFI", adj = "", clin = "Stage + Grade", title = "TCGA PFI"),
            IMM = list(d = imm, time = "DFS.time", event = "DFS", adj = "+ strata(arm)", clin = "risk", title = "IMmotion010 DFS"))
tme.terms <- paste0("`", tme, "`", collapse = " + ")
fit_cox <- function(k, rhs) { x <- coh[[k]]
  coxph(as.formula(sprintf("Surv(%s, %s) ~ %s %s", x$time, x$event, rhs, x$adj)), data = x$d) }
tidy_cox <- function(f, cohort, model) { s <- summary(f); keep <- grepl("^TS|_util", rownames(s$coefficients))
  tibble(cohort, model, term = gsub("`|_util|^TS", "", rownames(s$coefficients)[keep]), n = f$n, events = f$nevent,
         HR = s$conf.int[keep, 1], low = s$conf.int[keep, 3], high = s$conf.int[keep, 4], p.value = s$coefficients[keep, "Pr(>|z|)"]) }
forest <- map_dfr(names(coh), ~ bind_rows(tidy_cox(fit_cox(.x, paste("TS +", tme.terms)), .x, "TS + TME"),
                                          tidy_cox(fit_cox(.x, paste("TS +", tme.terms, "+", coh[[.x]]$clin)), .x, "TS + TME + clinical")))
lrt <- map_dbl(names(coh), ~ anova(fit_cox(.x, "TS"), fit_cox(.x, paste("TS +", tme.terms)))[2, 4]) %>% set_names(names(coh))
cat("\nForest models:\n"); print(forest %>% mutate(across(c(HR, low, high), ~ round(.x, 2)), p.value = signif(p.value, 2)), n = Inf)
cat("\nLRT, TME programs added to TS:\n"); print(lrt)
write_csv(bind_rows(forest, tibble(cohort = names(lrt), model = "LRT TME added to TS", p.value = lrt)), here(output.path, "fig6C_forest.csv"))

rows <- tribble(~lab, ~term, ~hdr,
                "Transcriptomic stage (vs Early)", NA, TRUE, "Intermediate", "Intermediate", FALSE, "Late", "Late", FALSE,
                "TME program utilized (vs not)", NA, TRUE, "TME-Endo", "TME-Endo", FALSE, "TME-Tcell", "TME-Tcell", FALSE,
                "TME-Myelo", "TME-Myelo", FALSE, "TME-Stroma", "TME-Stroma", FALSE) %>% mutate(y = rev(seq_len(n())))
fd <- forest %>% filter(model == "TS + TME") %>% inner_join(filter(rows, !hdr), by = "term") %>%
  mutate(txt = sprintf("%.2f (%.2f-%.2f)", HR, low, high), ptxt = if_else(p.value < 0.001, "<0.001", sprintf("%.3f", p.value)))
ytop <- max(rows$y) + 1; ylims <- c(-0.6, ytop + 1.3)
forest_block <- function(k) { x <- coh[[k]]; f <- filter(fd, cohort == k)
  g_lab <- ggplot(rows, aes(0, y)) +
    geom_text(aes(label = lab, x = if_else(hdr, 0, 0.06), fontface = if_else(hdr, "bold", "plain")), hjust = 0, size = 8 / .pt) +
    annotate("text", x = 0, y = ytop + 1, label = sprintf("%s (%d/%d)", x$title, sum(x$d[[x$event]]), nrow(x$d)), hjust = 0, size = 8 / .pt, fontface = "bold") +
    annotate("text", x = 0, y = 0, label = sprintf("TME added to TS: LRT p = %.2f", lrt[[k]]), hjust = 0, size = 8 / .pt) +
    coord_cartesian(xlim = c(0, 1), ylim = ylims, clip = "off", expand = FALSE) + theme_void()
  g_hr <- ggplot(f, aes(HR, y)) +
    geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, color = "gray40") +
    geom_errorbar(aes(xmin = low, xmax = high), width = 0, linewidth = 0.4, orientation = "y") + geom_point(size = 1.6) +
    scale_x_log10(breaks = c(0.5, 1, 2, 4), labels = c("0.5", "1", "2", "4"), limits = c(0.4, 7.5), expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) + coord_cartesian(ylim = ylims, clip = "off") +
    labs(x = "HR for recurrence (95% CI)", y = NULL) + theme_classic(base_size = 8) +
    theme(text = element_text(size = 8, color = "black"), axis.text.x = element_text(size = 8, color = "black"), axis.title.x = element_text(size = 8),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), panel.background = element_blank(),
          plot.background = element_blank(), plot.margin = margin(0, 2, 0, 2))
  g_tx <- ggplot(f, aes(0, y)) +
    geom_text(aes(label = txt), hjust = 0, size = 8 / .pt) + geom_text(aes(x = 0.72, label = ptxt), hjust = 0, size = 8 / .pt) +
    annotate("text", x = c(0, 0.72), y = ytop, label = c("HR (95% CI)", "p"), hjust = 0, size = 8 / .pt, fontface = "bold") +
    coord_cartesian(xlim = c(0, 1), ylim = ylims, clip = "off", expand = FALSE) + theme_void()
  g_lab + g_hr + g_tx + plot_layout(widths = c(4.1, 2.6, 3.3)) }

saveRDS(c(map(kms, "plot"), list(C = map(set_names(names(coh)), forest_block))), here(output.path, "Fig6_panels.rds"))

sessionInfo()
