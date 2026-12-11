#' ---
#' title: Figure 5E/F — IMmotion010 nephrectomy -> relapse TS and trajectory (paired)
#' author: Roy Elias
#' date: 2026-10-29
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' 58 IMmotion010 patients with paired nephrectomy and relapse RNA-seq; CTP calls as provided
#' by the collaborator (data/IMM010). Flows coloured by the tested outcome. Panel E: TS Sankey, sign test on ordered stage
#' (Early < Intermediate < Late) among patients staged at both time points. Panel F: trajectory
#' Sankey, concordance among patients called at both time points vs a permutation null
#' (relapse labels shuffled across patients, 10,000 permutations).

library(here)
library(tidyverse)
library(ggalluvial)

here::i_am("code/fig5_EF_imm010.R")
output.path <- here("output/fig5/fig5_EF_imm010")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

pt8 <- 8 / .pt
ts_cols   <- c("Early" = "darkgreen", "Intermediate" = "orange", "Late" = "red", "Other" = "gray70")
traj_cols <- c("PBRM1-like" = "brown", "BAP1-like" = "blue", "Other" = "gray70")


# Inputs ####
imm <- read_csv(here("data/IMM010/Metadata_EliasR_CTPprograms_IMmotion010_BaselineRecurrence_20260713.csv"), show_col_types = FALSE) %>%
  transmute(id = PATIENT_ID, TS.b = factor(TS_Baseline, names(ts_cols)), TS.r = factor(TS_Progression, names(ts_cols)),
            Tr.b = factor(Trajectory_Baseline, names(traj_cols)), Tr.r = factor(Trajectory_Progression, names(traj_cols)))
stopifnot(nrow(imm) == 58, !anyNA(imm), !anyDuplicated(imm$id))


# Statistics ####
st <- imm %>% filter(TS.b != "Other", TS.r != "Other") %>% mutate(d = as.integer(TS.r) - as.integer(TS.b))
sign.p <- binom.test(sum(st$d > 0), sum(st$d != 0))$p.value

tr <- imm %>% filter(Tr.b != "Other", Tr.r != "Other")
obs <- mean(tr$Tr.b == tr$Tr.r)
set.seed(123)
null <- replicate(10000, mean(tr$Tr.b == sample(tr$Tr.r)))
perm.p <- mean(null >= obs)

stats <- tibble(n = nrow(imm), ts.n = nrow(st), ts.advanced = sum(st$d > 0), ts.regressed = sum(st$d < 0), ts.unchanged = sum(st$d == 0),
                late.baseline = sum(imm$TS.b == "Late"), late.relapse = sum(imm$TS.r == "Late"), sign.p = sign.p,
                traj.n = nrow(tr), traj.same = sum(tr$Tr.b == tr$Tr.r), traj.concordance = obs, null.mean = mean(null), perm.p = perm.p)
print(as.data.frame(stats))
write_csv(stats, here(output.path, "Fig5EF_paired_statistics.csv"))


# Panels ####
flow_cols <- c(Advanced = "#3F007D", Regressed = "#4DD0E1", Unchanged = "gray88", Consistent = "#00695C", Switched = "#F06292", "Not called" = "gray95")
hi <- c("Advanced", "Regressed", "Consistent", "Switched")
sankey <- function(x, b, r, pal, cls, label) {
  d <- x %>% dplyr::count(base = .data[[b]], rel = .data[[r]]) %>% mutate(flow = factor(cls(base, rel), names(flow_cols))) %>%
    arrange(flow) %>% mutate(alluvium = row_number(), top = if_else(flow %in% hi, as.character(flow), NA_character_))
  n.flow <- d %>% group_by(flow) %>% summarise(n = sum(n))
  d <- d %>% pivot_longer(c(base, rel), names_to = "time", values_to = "stratum") %>%
    mutate(time = factor(time, c("base", "rel"), c("Nephrectomy", "Relapse")), stratum = factor(stratum, names(pal)))
  fl <- intersect(names(flow_cols), as.character(n.flow$flow))
  ggplot(d, aes(time, n, stratum = stratum, alluvium = alluvium)) +
    geom_alluvium(aes(fill = flow), alpha = 0.8, width = 0.34, knot.pos = 0.3, color = "white", linewidth = 0.15) +
    geom_alluvium(aes(fill = top, color = !is.na(top)), alpha = 1, width = 0.34, knot.pos = 0.3, linewidth = 0.3, show.legend = FALSE) +
    scale_color_manual(values = c("TRUE" = "black", "FALSE" = NA), guide = "none") +
    geom_stratum(aes(fill = stratum), width = 0.34, color = "black", linewidth = 0.25) +
    geom_text(stat = "stratum", aes(label = after_stat(ifelse(count >= 2, count, ""))), size = pt8, color = "white", family = "Arial") +
    annotate("text", x = 1.5, y = nrow(x) * 1.13, label = label, size = pt8, family = "Arial", lineheight = 0.9) +
    scale_fill_manual(values = c(pal, flow_cols[fl]), breaks = c(names(pal), fl), na.value = NA,
                      labels = c(names(pal), paste0(fl, " (", n.flow$n[match(fl, as.character(n.flow$flow))], ")")), name = NULL) +
    guides(fill = guide_legend(ncol = 1, override.aes = list(alpha = 1, color = "black", linewidth = 0.25))) +
    scale_x_discrete(expand = c(0.12, 0.12)) + scale_y_continuous(breaks = seq(0, 60, 20), expand = expansion(mult = c(0.01, 0.24))) +
    labs(x = NULL, y = paste0("Patients (n = ", nrow(x), ")")) + theme_classic(base_size = 8) +
    theme(text = element_text(family = "Arial", size = 8), axis.text = element_text(size = 8, color = "black"),
          axis.line.x = element_blank(), axis.ticks.x = element_blank(), legend.key.size = unit(3, "mm"),
          legend.text = element_text(size = 8), legend.spacing.y = unit(0, "mm"))
}
ts.cls <- function(b, r) case_when(b == "Other" | r == "Other" ~ "Not called", as.integer(r) > as.integer(b) ~ "Advanced",
                                   as.integer(r) < as.integer(b) ~ "Regressed", TRUE ~ "Unchanged")
tr.cls <- function(b, r) case_when(b == "Other" | r == "Other" ~ "Not called", b == r ~ "Consistent", TRUE ~ "Switched")
g_E <- sankey(imm, "TS.b", "TS.r", ts_cols, ts.cls, sprintf("Advanced %d vs regressed %d\np = %.4f", stats$ts.advanced, stats$ts.regressed, sign.p))
g_F <- sankey(imm, "Tr.b", "Tr.r", traj_cols, tr.cls, sprintf("Consistent trajectory %d/%d (%.0f%%)\n%s", stats$traj.same, stats$traj.n, 100 * obs,
                                                             if (perm.p == 0) "p < 0.0001" else sprintf("p = %.4f", perm.p)))

saveRDS(list(E = g_E, F = g_F), here(output.path, "Fig5EF_panels.rds"))
ggsave(here(output.path, "Fig5E_TS_sankey.pdf"), g_E, width = 3.4, height = 2.1, device = cairo_pdf)
ggsave(here(output.path, "Fig5F_trajectory_sankey.pdf"), g_F, width = 3.4, height = 2.1, device = cairo_pdf)

sessionInfo()
