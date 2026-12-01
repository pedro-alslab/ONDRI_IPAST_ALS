# 02_table1_demographics.R: Table 1

source("R/00_setup.R")
cls <- load_classification()

# Riluzole on the IPAST date
ril <- read_dat(files$conmed_als) %>% filter(MED_NAME_GEN == "Riluzole") %>% select(SUBJECT, STRT_DATE, STOP_DATE)
ipast_dates <- read_dat(files$ipast_als) %>%
  select(SUBJECT, B1 = EYTK_IPAST_BEHAV_DATE_B1, B2 = EYTK_IPAST_BEHAV_DATE_B2) %>%
  replace_with_na_all(condition = ~ .x %in% c("M_AE", "M_TE", "M_PI"))
riluzole <- cls %>% select(SUBJECT) %>%
  left_join(ipast_dates, by = "SUBJECT") %>% left_join(ril, by = "SUBJECT") %>%
  mutate(IPAST_DATE = ifelse(is.na(B1), B2, B1),
         Riluzole = suppressWarnings(ifelse(str_length(STRT_DATE) == 9, ymd(IPAST_DATE) > ymd(STRT_DATE),
                    ifelse(str_length(STRT_DATE) == 7, ymd(IPAST_DATE) > ymd(STRT_DATE, truncated = 1),
                           ymd(IPAST_DATE) > ymd(STRT_DATE, truncated = 2)))),
         Stopped = suppressWarnings(!is.na(STOP_DATE) & ymd(IPAST_DATE) > ymd(STOP_DATE, truncated = 1)),
         Riluzole = replace_na(Riluzole, FALSE) & !Stopped) %>%
  select(SUBJECT, Riluzole)

ctrl_moca <- read_dat(files$ipast_ctrl) %>%
  transmute(SUBJECT = paste("MUNOZ_HDH_0000", substr(SUBJECT, 9, 13), sep = ""), MOCA_TOTAL = MoCA)
d <- bind_rows(read_dat(files$demog_als) %>% select(SUBJECT, AGE, SEX),
               read_dat(files$demog_ftd) %>% select(SUBJECT, AGE, SEX)) %>%
  inner_join(read_dat(files$cohorts) %>% select(SUBJECT, COHORT, MOCA_TOTAL), by = "SUBJECT") %>%
  bind_rows(read_dat(files$ctrl_id) %>% left_join(ctrl_moca, by = "SUBJECT") %>%
              mutate(COHORT = "CTRL", SEX = ifelse(SEX == "male", "Male", "Female"))) %>%
  left_join(read_dat(files$npsy) %>% select(SUBJECT, NPSY_EDU), by = "SUBJECT") %>%
  left_join(load_clinical(), by = "SUBJECT") %>%
  left_join(riluzole, by = "SUBJECT") %>%
  mutate(across(c(ALSFRS_total, FVC), as.numeric)) %>%
  add_group(cls)

# NPI-Q (patients only)
npiq <- bind_rows(read_dat(files$npsy_full_als, col_types = cols(.default = "c")),
                  read_dat(files$npsy_full_ftd, col_types = cols(.default = "c"))) %>%
  select(SUBJECT, NPI_dep_pres, NPI_anx_pres, NPI_apath_pres, NPI_disin_pres) %>%
  mutate(across(-SUBJECT, ~ case_when(.x == "Yes" ~ TRUE, .x == "No" ~ FALSE)),
         NPI_dep_or_anx = NPI_dep_pres | NPI_anx_pres,
         NPI_apath_or_disin = NPI_apath_pres | NPI_disin_pres) %>%
  select(SUBJECT, NPI_dep_or_anx, NPI_apath_or_disin)
d <- d %>% left_join(npiq, by = "SUBJECT")

als <- filter(d, G %in% c("A", "B")) %>% mutate(G = droplevels(G), Onset_bulbar = Onset_site == "Bulbar")
pts <- filter(d, COHORT != "CTRL") %>% mutate(G = droplevels(G))

# Summary statistics by group
continuous  <- c("AGE", "NPSY_EDU", "MOCA_TOTAL", "Ds.duration", "ALSFRS_total", "Prog_rate", "FVC")
categorical <- list(SEX = "Male", Onset_site = "Bulbar", Onset_site = "Spinal", Onset_site = "Respiratory",
                    Riluzole = TRUE, NPI_dep_or_anx = TRUE, NPI_apath_or_disin = TRUE)
summ_cont <- map_dfr(continuous, function(v) d %>% filter(!is.na(.data[[v]])) %>% group_by(G) %>%
  summarise(Variable = v, n = n(), Mean = mean(.data[[v]]), SD = sd(.data[[v]]),
            Median = median(.data[[v]]), Min = min(.data[[v]]), Max = max(.data[[v]]), .groups = "drop"))
summ_cat <- imap_dfr(categorical, function(val, v) d %>% filter(!is.na(.data[[v]])) %>% group_by(G) %>%
  summarise(Variable = if (v == "Onset_site") paste0(v, ": ", val) else v, n = n(),
            Count = sum(.data[[v]] == val), Percent = 100 * mean(.data[[v]] == val), .groups = "drop"))
summ <- bind_rows(summ_cont, summ_cat) %>% mutate(Group = grp_names[as.character(G)]) %>%
  select(Variable, Group, n, Mean, SD, Median, Min, Max, Count, Percent)

# P-values: all groups with data, and ALS groups only
aov_p  <- function(v, x) summary(aov(reformulate("G", v), data = x))[[1]][1, 5]
kw_p   <- function(v, x) kruskal.test(reformulate("G", v), x)$p.value
prop_p <- function(v, x, correct) suppressWarnings(prop.test(table(x$G, x[[v]]), correct = correct)$p.value)
fish_p <- function(v, x) { x <- x[!is.na(x[[v]]), ]; fisher.test(table(droplevels(x$G), x[[v]]))$p.value }
pvals <- tribble(
  ~Variable,            ~Test,            ~P_all_groups,                     ~P_ALS_groups,
  "AGE",                "ANOVA",          aov_p("AGE", d),                   aov_p("AGE", als),
  "SEX",                "Chi-square",     prop_p("SEX", d, FALSE),           prop_p("SEX", als, TRUE),
  "NPSY_EDU",           "ANOVA",          aov_p("NPSY_EDU", d),              aov_p("NPSY_EDU", als),
  "MOCA_TOTAL",         "Kruskal-Wallis", kw_p("MOCA_TOTAL", d),             kw_p("MOCA_TOTAL", als),
  "Ds.duration",        "Kruskal-Wallis", kw_p("Ds.duration", pts),          kw_p("Ds.duration", als),
  "Onset_site: Bulbar vs non-bulbar", "Chi-square", NA,                      prop_p("Onset_bulbar", als, TRUE),
  "Onset_site: 3 categories", "Fisher's exact", NA,                        fish_p("Onset_site", als),
  "ALSFRS_total",       "ANOVA",          NA,                                aov_p("ALSFRS_total", als),
  "Prog_rate",          "Kruskal-Wallis", NA,                                kw_p("Prog_rate", als),
  "Riluzole",           "Chi-square",     NA,                                prop_p("Riluzole", als, TRUE),
  "FVC",                "ANOVA",          NA,                                aov_p("FVC", als),
  "NPI_dep_or_anx",     "Fisher's exact", fish_p("NPI_dep_or_anx", pts),     fish_p("NPI_dep_or_anx", als),
  "NPI_apath_or_disin", "Fisher's exact", fish_p("NPI_apath_or_disin", pts), fish_p("NPI_apath_or_disin", als))

save_tab(summ, "Table1_summary.csv")
save_tab(shapiro_by_group(d, continuous), "Table1_shapiro.csv")
save_tab(pvals, "Table1_pvalues.csv")
