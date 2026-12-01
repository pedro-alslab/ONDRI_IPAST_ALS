# 01_mci_classification.R: ALS cognitive classification (ALS MCI vs ALS no CI)

source("R/00_setup.R")

als <- read_dat(files$cohorts) %>% filter(COHORT == "ALS")
np  <- read_dat(files$npsy_als, col_types = cols(.default = "c")) %>% filter(SUBJECT %in% als$SUBJECT)
num <- function(v) suppressWarnings(as.numeric(np[[v]]))

# Scores listed together count as one test
tests <- tribble(
  ~test,          ~domain, ~vars,                                             ~type,
  "SDMT",         "AWM",   "SDMT_code_zscore",                                "z",
  "DigitSpan",    "AWM",   "DS_forward_zscore|DS_backward_zscore|DS_total_ss","z|z|ss",
  "StroopColor",  "AWM",   "Stroop_color_ss",                                 "ss",
  "StroopWord",   "AWM",   "Stroop_word_ss",                                  "ss",
  "TMTA",         "AWM",   "TMT_A_zscore",                                    "z",
  "TMTB",         "EF",    "TMT_B_zscore",                                    "z",
  "StroopInhib",  "EF",    "Stroop_inhibit_ss",                               "ss",
  "StroopSwitch", "EF",    "Stroop_switch_ss",                                "ss",
  "Fluency",      "EF",    "VF_letter_ss|VF_category_ss",                     "ss|ss",
  "MR",           "EF",    "MR_tscore",                                       "t",
  "BNT",          "LANG",  "BNT_total_zscore",                                "z",
  "TAWF",         "LANG",  "TAWF_zscore",                                     "z",
  "Vocab",        "LANG",  "Vocab_tscore",                                    "t",
  "RAVLT",        "MEM",   "RAVLT_A1_A5tot_zscore|RAVLT_A7_zscore",           "z|z",
  "JLO",          "VS",    "JLO_ss",                                          "ss",
  "VOSP",         "VS",    "VOSP_zscore",                                     "z")
cutoff  <- c(z = -1.5, ss = 5, t = 35)
domains <- c("AWM", "EF", "LANG", "MEM", "VS")

score_test <- function(vars, type) {
  v <- strsplit(vars, "\\|")[[1]]; ty <- strsplit(type, "\\|")[[1]]
  x <- matrix(sapply(seq_along(v), function(i) num(v[i]) <= cutoff[[ty[i]]]), nrow = nrow(np))
  apply(x, 1, function(r) if (all(is.na(r))) NA else any(r, na.rm = TRUE))
}
abn_na <- map2(tests$vars, tests$type, score_test) %>% set_names(tests$test) %>% as_tibble()
abn    <- abn_na %>% mutate(across(everything(), ~ replace_na(.x, FALSE)))   # missing = not impaired

dom_count <- sapply(domains, function(d) rowSums(abn[, tests$test[tests$domain == d], drop = FALSE]))
n_abn <- rowSums(abn); n_dom <- rowSums(dom_count > 0)

classification <- tibble(SUBJECT = np$SUBJECT, n_impaired_tests = n_abn, n_domains = n_dom, MCI = n_abn >= 2) %>%
  bind_cols(as_tibble(dom_count) %>% rename_with(~ paste0("n_impaired_", .x)))

save_tab(classification, "mci_classification.csv")
save_tab(bind_cols(SUBJECT = np$SUBJECT, abn_na), "mci_test_impairment.csv")
