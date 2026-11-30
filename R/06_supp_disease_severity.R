# 06_supp_disease_severity.R: Supplementary Table S1

source("R/00_setup.R")
d <- load_ipast() %>% filter(COHORT == "ALS") %>%
  select(SUBJECT, AS_dir_err_perc) %>%
  inner_join(load_clinical(), by = "SUBJECT") %>%
  mutate(across(c(ALSFRS_total, FVC), as.numeric))

fit <- lm(AS_dir_err_perc ~ ALSFRS_total + FVC + Ds.duration, data = d)
s <- summary(fit); f <- s$fstatistic

coefs <- as_tibble(s$coefficients, rownames = "Variable") %>% setNames(c("Variable", "Estimate", "SE", "t", "P"))
model <- tibble(N = nobs(fit), R2 = s$r.squared, Adj_R2 = s$adj.r.squared, F = f[["value"]],
                df1 = f[["numdf"]], df2 = f[["dendf"]], P = pf(f[1], f[2], f[3], lower.tail = FALSE))
save_tab(coefs, "SuppTableS1_coefficients.csv")
save_tab(model, "SuppTableS1_model.csv")
