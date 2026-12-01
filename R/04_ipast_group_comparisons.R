# 04_ipast_group_comparisons.R: IPAST group comparisons, Figures 1 and 2

source("R/00_setup.R")
cls <- load_classification()
df  <- load_ipast() %>% add_group(cls)

outcomes <- c(AS_dir_err_perc = "ANTI TDE%", AS_perc_reg_err = "ANTI RE%", AS_perc_exp_err = "ANTI EE%",
              PS_dir_err_perc = "PRO TDE%", PS_median_ViaCor_SRT = "PRO SRT", AS_median_ViaCor_SRT = "ANTI SRT")
res <- map(names(outcomes), ~ compare_groups(df, .x)) %>% set_names(names(outcomes))

medians <- imap_dfr(res, ~ .x$desc %>% mutate(Outcome = outcomes[[.y]], Group = grp_names[as.character(G)],
                                               KW_H = .x$kw_h, KW_P = .x$kw_p)) %>%
  select(Outcome, Group, N, Median, IQR, KW_H, KW_P)
dunn <- imap_dfr(res, ~ .x$dunn %>% mutate(Outcome = outcomes[[.y]], Group1 = grp_names[g1], Group2 = grp_names[g2])) %>%
  select(Outcome, Group1, Group2, Z, P_Holm)
save_tab(medians, "IPAST_group_medians.csv")
save_tab(dunn, "IPAST_dunn_holm.csv")
save_tab(shapiro_by_group(df, names(outcomes)) %>% mutate(Variable = outcomes[Variable]), "IPAST_shapiro.csv")

# Figures
pro <- "#E6F3FF"; anti <- "#FFE9F8"; brk <- c(0, 20, 40, 60, 80, 100)

set.seed(2026)
fig1 <- ggarrange(
  make_panel(df, "AS_dir_err_perc", res$AS_dir_err_perc, "Anti-Saccade Total Direction Error", "Direction Error (%)", anti, 0, 115, brk, grp_names),
  make_panel(df, "PS_dir_err_perc", res$PS_dir_err_perc, "Pro-Saccade Total Direction Error", "Direction Error (%)", pro, 0, 85, brk, grp_names),
  make_panel(df, "AS_perc_reg_err", res$AS_perc_reg_err, "Anti-Saccade Regular Error", "Regular Error (%)", anti, 0, 125, brk, grp_names),
  make_panel(df, "AS_perc_exp_err", res$AS_perc_exp_err, "Anti-Saccade Express Error", "Express Error (%)", anti, 0, 110, brk, grp_names),
  labels = c("A", "B", "C", "D"), font.label = list(size = 18, face = "bold"),
  ncol = 2, nrow = 2, common.legend = TRUE, legend = "right")
ggsave(file.path(fig_dir, "Fig1_IPAST_errors.png"), fig1, width = 10, height = 8.3, dpi = 300, bg = "white")

set.seed(2026)
fig2 <- ggarrange(
  make_panel(df, "AS_median_ViaCor_SRT", res$AS_median_ViaCor_SRT, "Anti-Saccade SRT", "SRT (ms)", anti, 90, 480, c(100, 200, 300, 400), grp_names),
  make_panel(df, "PS_median_ViaCor_SRT", res$PS_median_ViaCor_SRT, "Pro-Saccade SRT", "SRT (ms)", pro, 90, 480, c(100, 200, 300, 400), grp_names),
  labels = c("A", "B"), font.label = list(size = 18, face = "bold"),
  ncol = 2, nrow = 1, common.legend = TRUE, legend = "right")
ggsave(file.path(fig_dir, "Fig2_SRT.png"), fig2, width = 10, height = 5.3, dpi = 300, bg = "white")
