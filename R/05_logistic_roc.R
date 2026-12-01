# 05_logistic_roc.R: logistic regression and ROC analysis (ALS MCI vs ALS no CI), Figure 3

source("R/00_setup.R")
cls <- load_classification()
d <- load_ipast() %>% add_group(cls) %>%
  filter(G %in% c("A", "B"), !is.na(AS_dir_err_perc), !is.na(AS_perc_exp_err), !is.na(AS_perc_reg_err)) %>%
  mutate(y = as.numeric(G == "B"))

preds <- c(TDE = "AS_dir_err_perc", EE = "AS_perc_exp_err", RE = "AS_perc_reg_err", MoCA = "MOCA_TOTAL")
full  <- c(TDE = "Total Direction Error", EE = "Express Error", RE = "Regular Error", MoCA = "MoCA total")
step  <- c(TDE = 10, EE = 10, RE = 10, MoCA = -1)   # OR per 10% increase / per 1-point decrease

fits <- map(preds, ~ glm(reformulate(.x, "y"), data = d, family = binomial))
rocs <- map(fits, ~ roc(d$y, predict(.x, type = "response"), quiet = TRUE))
set.seed(12345)
cis  <- map(rocs, ~ ci.auc(.x, method = "bootstrap", boot.n = 2000, progress = "none"))

tab <- map_dfr(names(preds), function(k) {
  f <- fits[[k]]; x <- d[[preds[[k]]]]; b <- coef(f)
  prof <- suppressMessages(suppressWarnings(confint(f)))[2, ]
  # Youden cutoff on the raw score (midpoint between adjacent observed values), with bootstrap CIs
  r_raw <- roc(d$y, x, quiet = TRUE)
  best <- coords(r_raw, x = "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE)
  set.seed(12345)
  cc <- ci.coords(r_raw, x = "best", input = "threshold", best.method = "youden",
                  best.policy = "random", ret = c("threshold", "sensitivity", "specificity"),
                  method = "bootstrap", boot.n = 2000, progress = "none")
  tibble(Predictor = full[[k]], N_noCI = sum(d$y == 0), N_MCI = sum(d$y == 1),
         OR = exp(step[[k]] * b[2]), OR_L = exp(min(step[[k]] * prof)), OR_U = exp(max(step[[k]] * prof)),
         P_LRT = drop1(f, test = "LRT")[2, "Pr(>Chi)"],
         AUC = as.numeric(auc(rocs[[k]])), AUC_L = cis[[k]][1], AUC_U = cis[[k]][3],
         Cutoff = best$threshold, Cutoff_L = cc$threshold[1], Cutoff_U = cc$threshold[3],
         Sens = best$sensitivity * 100, Sens_L = cc$sensitivity[1] * 100, Sens_U = cc$sensitivity[3] * 100,
         Spec = best$specificity * 100, Spec_L = cc$specificity[1] * 100, Spec_U = cc$specificity[3] * 100)
})
save_tab(tab, "Logistic_ROC.csv")

# Figure 3
curves <- map_dfr(names(preds), function(k) {
  cr <- coords(rocs[[k]], x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE)
  tibble(FPR = 1 - cr$specificity, TPR = cr$sensitivity, Model = full[[k]]) %>% arrange(FPR, TPR)
}) %>% mutate(Model = factor(Model, levels = c("MoCA total", "Express Error", "Total Direction Error", "Regular Error")))
lbl  <- setNames(sprintf("%s: AUC = %.2f (%.2f-%.2f)", tab$Predictor, tab$AUC, tab$AUC_L, tab$AUC_U), tab$Predictor)
brks <- c("Total Direction Error", "Express Error", "Regular Error", "MoCA total")
n_lab <- c(sprintf("ALS no CI n = %d", sum(d$y == 0)), sprintf("ALS MCI n = %d", sum(d$y == 1)))
n_df  <- tibble(FPR = c(0, 0), TPR = c(0, 0), N = factor(n_lab, levels = n_lab))
fig3 <- ggplot(curves, aes(FPR, TPR, color = Model, linetype = Model)) +
  geom_line(linewidth = 1.2) +
  geom_point(data = n_df, aes(FPR, TPR, shape = N), inherit.aes = FALSE, alpha = 0) +
  scale_shape_manual(values = c(NA, NA), name = "Sample size") +
  guides(color = guide_legend(order = 1), linetype = guide_legend(order = 1),
         shape = guide_legend(order = 2, keywidth = unit(0, "cm"), override.aes = list(alpha = 0))) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = c("Total Direction Error" = "#E41A1C", "Express Error" = "#377EB8",
                                "Regular Error" = "#4DAF4A", "MoCA total" = "#4D4D4D"), labels = lbl, breaks = brks) +
  scale_linetype_manual(values = c("Total Direction Error" = "solid", "Express Error" = "solid",
                                   "Regular Error" = "solid", "MoCA total" = "longdash"), labels = lbl, breaks = brks) +
  labs(x = "False Positive Rate (1 - Specificity)", y = "True Positive Rate (Sensitivity)",
       color = "Model (95% Bootstrap CI)", linetype = "Model (95% Bootstrap CI)") +
  theme_bw(base_size = 12) +
  theme(legend.background = element_rect(fill = "white", color = "gray80"),
        legend.key.width = unit(1.5, "cm"), legend.text = element_text(size = 9),
        legend.title = element_text(size = 10, face = "bold"), legend.box.just = "left",
        plot.margin = margin(5, 5, 5, 5)) +
  coord_fixed(ratio = 1) + xlim(0, 1) + ylim(0, 1)
ggsave(file.path(fig_dir, "Fig3_ROC.png"), fig3, width = 9.5, height = 5, dpi = 300, bg = "white")
