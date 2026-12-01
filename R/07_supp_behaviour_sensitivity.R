# 07_supp_behaviour_sensitivity.R: Supplementary Table S2

source("R/00_setup.R")
cls <- load_classification()
npi <- read_dat(files$npsy_full_als) %>%
  transmute(SUBJECT, beh = NPI_apath_pres == "Yes" | NPI_disin_pres == "Yes")
d0 <- load_ipast() %>% filter(COHORT == "ALS") %>%
  filter(!is.na(AS_dir_err_perc), !is.na(AS_perc_exp_err), !is.na(AS_perc_reg_err)) %>%
  inner_join(cls %>% select(SUBJECT, MCI), by = "SUBJECT") %>%
  left_join(npi, by = "SUBJECT") %>%
  mutate(y = as.numeric(MCI))

preds <- c("TDE%" = "AS_dir_err_perc", "EE%" = "AS_perc_exp_err", "RE%" = "AS_perc_reg_err")

fit_one <- function(d, x, adjust, auc_ci = NULL) {
  f  <- glm(reformulate(c(x, if (adjust) "beh"), "y"), data = d, family = binomial)
  pr <- predict(f, type = "response")
  r  <- roc(d$y, pr, quiet = TRUE)
  if (is.null(auc_ci)) { set.seed(12345); auc_ci <- ci.auc(r, method = "bootstrap", boot.n = 2000, progress = "none") }
  prof <- suppressMessages(suppressWarnings(confint(f)))
  dr <- drop1(f, test = "LRT")
  perf <- performance(prediction(pr, d$y), "tpr", "fpr")
  tpr <- perf@y.values[[1]]; fpr <- perf@x.values[[1]]; i <- which.max(tpr - fpr)
  out <- tibble(n_noCI = sum(d$y == 0), n_MCI = sum(d$y == 1),
                OR_per10 = exp(10 * coef(f)[x]), OR_L = exp(10 * prof[x, 1]), OR_U = exp(10 * prof[x, 2]),
                P_LRT = dr[x, "Pr(>Chi)"], AUC = as.numeric(auc(r)), AUC_L = auc_ci[1], AUC_U = auc_ci[3],
                Sens = 100 * tpr[i], Spec = 100 * (1 - fpr[i]))
  if (adjust) out <- out %>% mutate(OR_beh = exp(coef(f)["behTRUE"]), OR_beh_L = exp(prof["behTRUE", 1]),
                                    OR_beh_U = exp(prof["behTRUE", 2]), P_beh_LRT = dr["beh", "Pr(>Chi)"])
  out
}

# All patients: bootstrap AUC CIs as in 05_logistic_roc.R
ref_rocs <- map(preds, ~ roc(d0$y, predict(glm(reformulate(.x, "y"), data = d0, family = binomial), type = "response"), quiet = TRUE))
set.seed(12345)
ref_cis <- map(ref_rocs, ~ ci.auc(.x, method = "bootstrap", boot.n = 2000, progress = "none"))

res <- map_dfr(names(preds), function(p) bind_rows(
  fit_one(d0, preds[[p]], FALSE, ref_cis[[p]]) %>% mutate(Analysis = "All patients"),
  fit_one(d0 %>% filter(!beh), preds[[p]], FALSE) %>% mutate(Analysis = "Excluded"),
  fit_one(d0, preds[[p]], TRUE) %>% mutate(Analysis = "Adjusted")) %>%
    mutate(Measure = p)) %>% relocate(Measure, Analysis)
save_tab(res, "SuppTableS2_behaviour_sensitivity.csv")
