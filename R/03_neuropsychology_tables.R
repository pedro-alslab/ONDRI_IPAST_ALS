# 03_neuropsychology_tables.R: Table 2 (neuropsychological tests) and Table 3 (pattern of impairment)

source("R/00_setup.R")
cls <- load_classification()
cohorts <- read_dat(files$cohorts)

# Table 2 ####
spec <- tribble(
  ~var,                    ~test,
  "TMT_B_zscore",          "KW",
  "Stroop_inhibit_ss",     "ANOVA",
  "Stroop_switch_ss",      "ANOVA",
  "VF_letter_ss",          "ANOVA",
  "VF_category_ss",        "ANOVA",
  "MR_tscore",             "KW",
  "SDMT_code_zscore",      "ANOVA",
  "TMT_A_zscore",          "KW",
  "DS_forward_zscore",     "ANOVA",
  "DS_backward_zscore",    "ANOVA",
  "DS_total_ss",           "ANOVA",
  "Stroop_color_ss",       "ANOVA",
  "Stroop_word_ss",        "KW",
  "BNT_total_zscore",      "KW",
  "TAWF_zscore",           "KW",
  "Vocab_tscore",          "ANOVA",
  "RAVLT_A1_A5tot_zscore", "ANOVA",
  "RAVLT_A7_zscore",       "ANOVA",
  "JLO_ss",                "KW",
  "VOSP_zscore",           "KW")

np <- read_dat(files$npsy) %>% filter(SUBJECT %in% cohorts$SUBJECT) %>%
  mutate(across(all_of(spec$var), ~ suppressWarnings(as.numeric(.x)))) %>%
  left_join(cohorts %>% select(SUBJECT, COHORT), by = "SUBJECT") %>%
  add_group(cls)

# Nemenyi test, chi-square approximation with tie correction
nemenyi <- function(x, g) {
  r <- rank(x); n <- length(x); k <- n_distinct(g); tt <- table(x)
  cc <- 1 - sum(tt^3 - tt) / (n^3 - n)
  pair <- function(a, b) {
    chi <- (mean(r[g == a]) - mean(r[g == b]))^2 / (n * (n + 1) / 12 * (1 / sum(g == a) + 1 / sum(g == b))) / cc
    pchisq(chi, k - 1, lower.tail = FALSE)
  }
  c(AB = pair("A", "B"), AF = pair("A", "bvFTD"), BF = pair("B", "bvFTD"))
}

row_stats <- function(var, test) {
  d <- np[!is.na(np[[var]]), c(var, "G")]; names(d)[1] <- "x"
  d$G <- factor(as.character(d$G), levels = c("A", "B", "bvFTD"))
  if (test == "ANOVA") {
    p  <- summary(aov(x ~ G, d))[[1]][1, 5]
    tk <- TukeyHSD(aov(x ~ G, d))$G[, "p adj"]
    ph <- c(AB = tk[["B-A"]], AF = tk[["bvFTD-A"]], BF = tk[["bvFTD-B"]])
  } else {
    p  <- kruskal.test(x ~ G, d)$p.value
    ph <- nemenyi(d$x, as.character(d$G))
  }
  d %>% group_by(G) %>% summarise(n = n(), Mean = mean(x), SD = sd(x), .groups = "drop") %>%
    pivot_wider(names_from = G, values_from = c(n, Mean, SD)) %>%
    mutate(P = p, P_noCI_vs_MCI = ph[["AB"]], P_noCI_vs_bvFTD = ph[["AF"]], P_MCI_vs_bvFTD = ph[["BF"]])
}

t2 <- spec %>% mutate(s = map2(var, test, row_stats)) %>% unnest(s)
save_tab(t2, "Table2.csv")
save_tab(shapiro_by_group(np %>% filter(G %in% c("A", "B", "bvFTD")), spec$var), "Table2_shapiro.csv")

# Table 3 ####
mci <- cls$MCI
nimp <- function(dm) cls[[paste0("n_impaired_", dm)]]
count3 <- function(measure, x) tibble(Measure = measure, ALS_no_CI = sum(x[!mci]), ALS_MCI = sum(x[mci]), All_ALS = sum(x))
t3 <- bind_rows(
  tibble(Measure = "N", ALS_no_CI = sum(!mci), ALS_MCI = sum(mci), All_ALS = length(mci)),
  map_dfr(c("AWM", "EF", "LANG", "MEM", "VS"), ~ count3(paste0(.x, ": 1 or more impaired tests"), nimp(.x) >= 1)),
  map_dfr(c("AWM", "EF", "LANG", "VS"), ~ count3(paste0(.x, ": 2 or more impaired tests"), nimp(.x) >= 2)),
  count3("Single-domain MCI", mci & cls$n_domains == 1),
  count3("Multiple-domain MCI", mci & cls$n_domains >= 2),
  count3("Multiple-domain MCI, amnestic", mci & cls$n_domains >= 2 & nimp("MEM") > 0),
  count3("Multiple-domain MCI, non-amnestic", mci & cls$n_domains >= 2 & nimp("MEM") == 0),
  count3("1 impaired test", cls$n_impaired_tests == 1),
  count3("No impaired test", cls$n_impaired_tests == 0),
  map_dfr(1:5, ~ count3(paste("Domains affected:", .x), cls$n_domains == .x)))
save_tab(t3, "Table3.csv")
