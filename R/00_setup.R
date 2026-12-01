# 00_setup.R: packages, file locations and shared functions

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(naniar)
  library(rstatix)
  library(ggpubr)
  library(pROC)
  library(ROCR)
})

data_dir <- Sys.getenv("IPAST_DATA_DIR", "data")
out_dir  <- Sys.getenv("IPAST_OUTPUT_DIR", "output")
tab_dir  <- file.path(out_dir, "tables")
fig_dir  <- file.path(out_dir, "figures")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

dpath    <- function(f) file.path(data_dir, f)
read_dat <- function(f, ...) suppressMessages(suppressWarnings(read_csv(dpath(f), show_col_types = FALSE, ...)))
save_tab <- function(x, f) { write_csv(x, file.path(tab_dir, f), na = ""); invisible(x) }

files <- list(
  cohorts       = "MOCA_COHORTS_SPLIT.csv",
  npsy          = "NPSYCH_ALS_bvFTD.csv",
  npsy_als      = "OND01_ALS_01_NPSY_MINIMUM_2020DEC16_DATA(in).csv",
  npsy_full_als = "OND01_ALS_01_NPSY_FULL_2020DEC16_DATA.csv",
  npsy_full_ftd = "OND01_FTD_01_NPSY_FULL_2020DEC16_DATA.csv",
  ipast_als     = "OND01_ALS_01_EYTK_IPAST_BEHAV_2021MAY20_DATA.csv",
  ipast_ftd     = "OND01_FTD_01_EYTK_IPAST_BEHAV_2021MAY20_DATA.csv",
  ipast_ctrl    = "OND01_CTRL4ALS_01_EYTK_IPAST_BEHAV_2021MAY12_DATA_orig.csv",
  ctrl_id       = "CTRL_ID_AGESEX_MoCA.csv",
  demog_als     = "OND01_ALS_01_CLIN_DEMOG_2021JUN28_DATA(in).csv",
  demog_ftd     = "OND01_FTD_01_CLIN_DEMOG_2021JUN28_DATA.csv",
  dhx_als       = "OND01_ALS_01_CLIN_DHX_2018SEP04_DATA.csv",
  dhx_ftd       = "OND01_FTD_01_CLIN_DHX_2020JAN17_DATA.csv",
  alsfrs        = "OND01_ALS_02_CLIN_ALSFRSR_2019FEB25_DATA.csv",
  conmed_als    = "OND01_ALS_CV_CLIN_CONMED_ANNOTATED_2021FEB03_DATA.csv")

# Groups: CTRL, A = ALS no CI, B = ALS MCI, bvFTD
grp_levels <- c("CTRL", "A", "B", "bvFTD")
grp_names  <- c(CTRL = "Control", A = "ALS no CI", B = "ALS MCI", bvFTD = "bvFTD")

# IPAST data ####
ipast_data_prep <- function(ipast_file, demog_file) {
  ipast <- read_csv(dpath(ipast_file))
  demog <- read_csv(dpath(demog_file)) %>% select(SUBJECT, AGE, SEX)
  ipast %>% inner_join(demog, by = "SUBJECT") %>%
    replace_with_na_all(condition = ~ .x %in% c("M_OTHER", "M_AE", "NaN"))
}

direction_err <- function(exp_cor, reg_cor, exp_err, reg_err) {
  (exp_err + reg_err) / (exp_cor + reg_cor + exp_err + reg_err) * 100
}

load_ipast <- function() {
  keep <- function(x) x %>% select(SUBJECT, any_of(c("COHORT", "MOCA_TOTAL")), starts_with(c("PS_", "AS_"))) %>%
    mutate(across(-any_of(c("SUBJECT", "COHORT")), ~ suppressWarnings(as.numeric(.x))))
  als <- suppressMessages(suppressWarnings(ipast_data_prep(files$ipast_als, files$demog_als)))
  ftd <- suppressMessages(suppressWarnings(ipast_data_prep(files$ipast_ftd, files$demog_ftd)))
  ctrl_bhv <- read_dat(files$ipast_ctrl) %>%
    mutate(SUBJECT = paste("MUNOZ_HDH_0000", substr(SUBJECT, 9, 13), sep = "")) %>%
    rename(MOCA_TOTAL = MoCA)
  ctrl <- read_dat(files$ctrl_id) %>% select(SUBJECT) %>%
    left_join(ctrl_bhv, by = "SUBJECT") %>% mutate(COHORT = "CTRL")
  read_dat(files$cohorts) %>% select(SUBJECT, COHORT, MOCA_TOTAL) %>%
    left_join(keep(bind_rows(keep(als), keep(ftd))), by = "SUBJECT") %>%
    bind_rows(keep(ctrl)) %>%
    mutate(PS_dir_err_perc = direction_err(PS_cnt_exp_cor, PS_cnt_reg_cor, PS_cnt_exp_err, PS_cnt_reg_err),
           AS_dir_err_perc = direction_err(AS_cnt_exp_cor, AS_cnt_reg_cor, AS_cnt_exp_err, AS_cnt_reg_err),
           AS_viable       = AS_cnt_exp_cor + AS_cnt_reg_cor + AS_cnt_exp_err + AS_cnt_reg_err,
           AS_perc_exp_err = AS_cnt_exp_err / AS_viable * 100,
           AS_perc_reg_err = AS_cnt_reg_err / AS_viable * 100)
}

# Groups ####
load_classification <- function() read_csv(file.path(tab_dir, "mci_classification.csv"), show_col_types = FALSE)

add_group <- function(df, cls) {
  df %>% mutate(G = case_when(COHORT == "CTRL" ~ "CTRL", COHORT == "bvFTD" ~ "bvFTD",
                              SUBJECT %in% cls$SUBJECT[cls$MCI] ~ "B", TRUE ~ "A"),
                G = factor(G, levels = grp_levels))
}

# Clinical variables ####
load_clinical <- function() {
  als_dhx <- read_dat(files$dhx_als) %>%
    mutate(Onset_site = case_when(HX_ALS_body_part == "Bulbar" ~ "Bulbar",
                                  HX_ALS_body_part == "Respiratory" ~ "Respiratory",
                                  HX_ALS_body_part %in% c("LUE", "RUE", "LLE", "RLE") ~ "Spinal"),
           onset_ym = case_when(str_length(HX_ALS_date_sympt_onset) == 4 ~ paste0(HX_ALS_date_sympt_onset, "JAN"),
                                str_length(HX_ALS_date_sympt_onset) == 9 ~ substr(HX_ALS_date_sympt_onset, 1, 7),
                                TRUE ~ HX_ALS_date_sympt_onset),
           Ds.duration = suppressWarnings(interval(ymd(onset_ym, truncated = 1), ymd(CLIN_DHX_DATE)) %/% months(1))) %>%
    select(SUBJECT, Onset_site, Ds.duration, FVC = HX_ALS_fvc_result)
  ftd_dhx <- read_dat(files$dhx_ftd) %>%
    mutate(Ds.duration = suppressWarnings(interval(ymd(HX_FTD_YR_FRST_SYMPT, truncated = 2), ymd(CLIN_DHX_DATE)) %/% months(1))) %>%
    select(SUBJECT, Ds.duration)
  alsfrs <- read_dat(files$alsfrs) %>% select(SUBJECT, ALSFRS_total = Total)
  bind_rows(als_dhx, ftd_dhx) %>% left_join(alsfrs, by = "SUBJECT") %>%
    mutate(Prog_rate = (48 - as.numeric(ALSFRS_total)) / Ds.duration)
}

# Group comparisons: Kruskal-Wallis, Dunn post hoc with Holm correction ####
compare_groups <- function(df, v) {
  d <- df[!is.na(df[[v]]), ]
  kw <- kruskal.test(reformulate("G", v), d)
  desc <- d %>% group_by(G) %>%
    summarise(N = n(), Median = median(.data[[v]]), IQR = IQR(.data[[v]]), .groups = "drop")
  dunn <- dunn_test(d, reformulate("G", v), p.adjust.method = "holm") %>%
    transmute(g1 = group1, g2 = group2, Z = statistic, P_Holm = p.adj)
  list(desc = desc, kw_h = unname(kw$statistic), kw_p = kw$p.value, dunn = dunn)
}

# Normality: Shapiro-Wilk test within each group ####
shapiro_by_group <- function(df, vars) {
  sw <- function(x) if (length(x) >= 3 && n_distinct(x) > 1) shapiro.test(x) else list(statistic = NA_real_, p.value = NA_real_)
  map_dfr(vars, function(v) df %>% filter(!is.na(.data[[v]]), !is.na(G)) %>% group_by(G) %>%
    summarise(Variable = v, n = n(), W = unname(sw(.data[[v]])$statistic), P = sw(.data[[v]])$p.value, .groups = "drop")) %>%
    mutate(Group = grp_names[as.character(G)]) %>% select(Variable, Group, n, W, P)
}

# Figure panel ####
panel_theme <- theme(
  panel.background = element_rect(fill = "transparent"),
  plot.background  = element_rect(fill = "white", colour = NA),
  panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(),
  axis.line = element_line(colour = "black", linewidth = 0.8),
  axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
  axis.title.y = element_text(size = 13, face = "bold"), axis.text.y = element_text(size = 11),
  legend.title = element_text(size = 13, face = "bold"), legend.text = element_text(size = 12),
  plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

stars <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", "*"))

make_panel <- function(df, v, res, title, ylab_txt, bg, ylim_min, ylim_max, breaks, labels) {
  pos <- c(CTRL = 1, A = 2, B = 3, bvFTD = 4)
  d <- df[!is.na(df[[v]]), ]
  sig <- if (res$kw_p < .05) filter(res$dunn, P_Holm < .05) else res$dunn[0, ]
  step <- (ylim_max - ylim_min) * 0.055
  y0 <- max(d[[v]]) + step * 0.6
  top <- if (nrow(sig)) y0 + step * nrow(sig) + step else ylim_max
  p <- ggplot(d, aes(x = G, y = .data[[v]], fill = G)) +
    annotate("rect", xmin = 0.4, xmax = 4.6, ymin = -Inf, ymax = Inf, fill = bg, alpha = 0.5) +
    geom_boxplot(width = 0.65, outlier.color = NA, lwd = 0.5, fatten = 1) +
    geom_point(position = position_jitterdodge(jitter.width = 0.4), alpha = 0.2) +
    scale_y_continuous(limits = c(ylim_min, max(ylim_max, top)), breaks = breaks) +
    scale_fill_discrete(name = "Group", labels = labels) +
    ylab(ylab_txt) + ggtitle(title) + panel_theme
  if (nrow(sig)) {
    sig <- sig %>% mutate(x1 = pmin(pos[g1], pos[g2]), x2 = pmax(pos[g1], pos[g2]), span = x2 - x1) %>%
      arrange(span, x1) %>% mutate(y = y0 + (row_number() - 1) * step)
    tick <- step * 0.3
    for (i in seq_len(nrow(sig))) {
      p <- p + annotate("segment", x = sig$x1[i], xend = sig$x2[i], y = sig$y[i], yend = sig$y[i]) +
        annotate("segment", x = sig$x1[i], xend = sig$x1[i], y = sig$y[i] - tick, yend = sig$y[i]) +
        annotate("segment", x = sig$x2[i], xend = sig$x2[i], y = sig$y[i] - tick, yend = sig$y[i]) +
        annotate("text", x = (sig$x1[i] + sig$x2[i]) / 2 - ifelse(sig$span[i] == 2, 0.4, 0),
                 y = sig$y[i] + tick * 0.5, label = stars(sig$P_Holm[i]), size = 6)
    }
  }
  p
}
