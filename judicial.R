
library(dplyr)
library(readr)
library(sandwich)
library(lmtest)
library(tibble)
library(ggplot2)
library(tidyr)

# ============================================================
# 1. LOAD DATA AND CONSTRUCT LAGS
# ============================================================

panel <- read_csv("r_panel_general_art11.csv") %>%
  group_by(Country) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(
    gen_CredShare_lag1   = lag(gen_CredShare, 1),
    art11_CredShare_lag1 = lag(art11_CredShare, 1),
    gen_CredShare_lag2   = lag(gen_CredShare, 2),
    art11_CredShare_lag2 = lag(art11_CredShare, 2)
  ) %>%
  ungroup()

# ============================================================
# 2. DEFINE SAMPLES
# ============================================================

# Main sample:
# Russia retained through 2021; excluded from 2022 onwards.

df_main <- panel %>%
  filter(
    Year >= 1995,
    Country != "Russia" | Year <= 2021
  )

# Active country-years: at least one international TU claim

df_act <- df_main %>%
  filter(tot_tu > 0)

# Multi-claim country-years

df_gt1 <- df_main %>%
  filter((ILO + ECtHR) > 1)

# Alternative sample 1: exclude Russia entirely

df_no_russia <- panel %>%
  filter(Year >= 1995, Country != "Russia", tot_tu > 0)

# Alternative sample 2: retain Russia through 2022

df_russia_2022 <- panel %>%
  filter(
    Year >= 1995,
    Country != "Russia" | Year <= 2022,
    tot_tu > 0
  )

# ============================================================
# 3. MODEL-OUTPUT FUNCTION
# ============================================================

show_model <- function(title, m) {
  
  cat(
    "\n========================================\n",
    title,
    "\n========================================\n",
    sep = ""
  )
  
  ct <- coeftest(
    m,
    vcov. = vcovCL(m, cluster = ~Country)
  )
  
  print(
    round(
      ct[!grepl("^factor\\(Year\\)", rownames(ct)), , drop = FALSE],
      4
    )
  )
  
  cat("N =", nobs(m))
  
  if (inherits(m, "lm") && !inherits(m, "glm")) {
    cat(" | Adj. R2 =", round(summary(m)$adj.r.squared, 4))
  }
  
  cat("\n")
}

# ============================================================
# 4. BASELINE OLS MODELS
# ============================================================

# H1: General enforcement credibility

m1_gen_base <- lm(
  TU_ECtHR_Share ~ gen_CredShare_lag1 + factor(Year),
  data = df_act
)

m2_gen_ctrl <- lm(
  TU_ECtHR_Share ~ gen_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = df_act
)

m3_gen_lit <- lm(
  TU_ECtHR_Share ~ gen_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 +
    log1p_ecthr_lag1 + log1p_ilo_lag1 +
    factor(Year),
  data = df_act
)

# H2: Article 11 enforcement credibility

m1_art11_base <- lm(
  TU_ECtHR_Share ~ art11_CredShare_lag1 + factor(Year),
  data = df_act
)

m2_art11_ctrl <- lm(
  TU_ECtHR_Share ~ art11_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = df_act
)

m3_art11_lit <- lm(
  TU_ECtHR_Share ~ art11_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 +
    log1p_ecthr_lag1 + log1p_ilo_lag1 +
    factor(Year),
  data = df_act
)

# ============================================================
# 5. ROBUSTNESS CHECKS
# ============================================================

# General enforcement

r1_gen_lag2 <- lm(
  TU_ECtHR_Share ~ gen_CredShare_lag2 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = df_act
)

r2_gen_notr <- lm(
  TU_ECtHR_Share ~ gen_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = filter(df_act, Country != "Turkey")
)

r3_gen_flogit <- glm(
  TU_ECtHR_Share ~ gen_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = df_act,
  family = quasibinomial(link = "logit")
)

r4_gen_ud <- lm(
  TU_ECtHR_Share ~ gen_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 +
    log1p_ecthr_lag1 + log1p_ilo_lag1 +
    UD_merged_lag1 + factor(Year),
  data = df_act
)

r5_gen_gt1 <- lm(
  TU_ECtHR_Share ~ gen_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 +
    log1p_ecthr_lag1 + log1p_ilo_lag1 +
    factor(Year),
  data = df_gt1
)

# Article 11 enforcement

r1_art11_lag2 <- lm(
  TU_ECtHR_Share ~ art11_CredShare_lag2 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = df_act
)

r2_art11_notr <- lm(
  TU_ECtHR_Share ~ art11_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = filter(df_act, Country != "Turkey")
)

r3_art11_flogit <- glm(
  TU_ECtHR_Share ~ art11_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = df_act,
  family = quasibinomial(link = "logit")
)

r4_art11_ud <- lm(
  TU_ECtHR_Share ~ art11_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 +
    log1p_ecthr_lag1 + log1p_ilo_lag1 +
    UD_merged_lag1 + factor(Year),
  data = df_act
)

r5_art11_gt1 <- lm(
  TU_ECtHR_Share ~ art11_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 +
    log1p_ecthr_lag1 + log1p_ilo_lag1 +
    factor(Year),
  data = df_gt1
)

# ============================================================
# 6. RUSSIA SENSITIVITY ANALYSES
# ============================================================

# General enforcement: exclude Russia entirely

rus1_gen <- lm(
  TU_ECtHR_Share ~ gen_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = df_no_russia
)

# General enforcement: retain Russia through 2022

rus2_gen <- lm(
  TU_ECtHR_Share ~ gen_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = df_russia_2022
)

# Article 11: exclude Russia entirely

rus1_art11 <- lm(
  TU_ECtHR_Share ~ art11_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = df_no_russia
)

# Article 11: retain Russia through 2022

rus2_art11 <- lm(
  TU_ECtHR_Share ~ art11_CredShare_lag1 +
    Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year),
  data = df_russia_2022
)

# ============================================================
# 7. PRINT BASELINE MODELS
# ============================================================

show_model("General (1): Baseline", m1_gen_base)
show_model("General (2): Controls", m2_gen_ctrl)
show_model("General (3): Caseload Controls", m3_gen_lit)

show_model("Article 11 (1): Baseline", m1_art11_base)
show_model("Article 11 (2): Controls", m2_art11_ctrl)
show_model("Article 11 (3): Caseload Controls", m3_art11_lit)

# ============================================================
# 8. PRINT ROBUSTNESS MODELS
# ============================================================

show_model("General: Lag 2", r1_gen_lag2)
show_model("General: Exclude Turkey", r2_gen_notr)
show_model("General: Fractional Logit", r3_gen_flogit)
show_model("General: Union Density", r4_gen_ud)
show_model("General: ILO + ECtHR > 1", r5_gen_gt1)

show_model("Article 11: Lag 2", r1_art11_lag2)
show_model("Article 11: Exclude Turkey", r2_art11_notr)
show_model("Article 11: Fractional Logit", r3_art11_flogit)
show_model("Article 11: Union Density", r4_art11_ud)
show_model("Article 11: ILO + ECtHR > 1", r5_art11_gt1)

# ============================================================
# 9. PRINT RUSSIA SENSITIVITY MODELS
# ============================================================

show_model("General: Exclude Russia entirely", rus1_gen)
show_model("General: Russia through 2022", rus2_gen)

show_model("Article 11: Exclude Russia entirely", rus1_art11)
show_model("Article 11: Russia through 2022", rus2_art11)

# ============================================================
# 10. COUNTRY-LEVEL SUMMARY TABLE
# ============================================================

df_95 <- df_main

tablo <- aggregate(
  cbind(ECtHR, ILO, tot_tu) ~ Country,
  data = df_95,
  sum
)

tablo <- tablo[order(-tablo$tot_tu, tablo$Country), ]

print(tablo, row.names = FALSE)
print(colSums(tablo[, c("ECtHR", "ILO", "tot_tu")]))

# ============================================================
# 11. FIGURE A.3: ENFORCEMENT CREDIBILITY OVER TIME
# ============================================================

df <- df_main

cred_yearly <- df %>%
  group_by(Year) %>%
  summarise(
    General = mean(gen_CredShare, na.rm = TRUE),
    `Article 11` = mean(art11_CredShare, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(General, `Article 11`),
    names_to = "Series",
    values_to = "MeanCred"
  )

p_a3 <- ggplot(
  cred_yearly,
  aes(
    x = Year,
    y = MeanCred,
    color = Series,
    linetype = Series,
    shape = Series
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.9) +
  scale_color_manual(
    values = c("General" = "#1f4e78", "Article 11" = "#d97706")
  ) +
  scale_linetype_manual(
    values = c("General" = "solid", "Article 11" = "dashed")
  ) +
  scale_shape_manual(
    values = c("General" = 16, "Article 11" = 15)
  ) +
  scale_x_continuous(breaks = seq(1995, 2025, by = 5)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "Figure A.3: General and Article-11-Specific Enforcement Credibility Over Time",
    x = "Year",
    y = "Mean Credibility Share",
    color = NULL,
    linetype = NULL,
    shape = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

# ============================================================
# 12. FIGURE A.4: MEAN ECtHR SHARE OVER TIME
# ============================================================

share_yearly <- df %>%
  filter(tot_tu > 0) %>%
  group_by(Year) %>%
  summarise(
    ecthr_share_mean = mean(TU_ECtHR_Share, na.rm = TRUE),
    .groups = "drop"
  )

p_a4 <- ggplot(
  share_yearly,
  aes(x = Year, y = ecthr_share_mean)
) +
  geom_line(color = "#1f4e78", linewidth = 1) +
  geom_point(color = "#1f4e78", size = 1.9) +
  scale_x_continuous(breaks = seq(1995, 2025, by = 5)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "Figure A.4: Mean ECtHR Share of Trade Union Claims Over Time",
    x = "Year",
    y = "Mean ECtHR Share (TU_ECtHR_Share)"
  ) +
  theme_minimal(base_size = 12)

print(p_a3)
print(p_a4)

ggsave(
  "Figure_A3_Credibility.png",
  p_a3,
  width = 8.5,
  height = 4.8,
  dpi = 300
)

ggsave(
  "Figure_A4_ECtHR_Share.png",
  p_a4,
  width = 8.5,
  height = 4.8,
  dpi = 300
)

# ============================================================
# 13. SAMPLE CONSTRUCTION AND MISSING OBSERVATIONS
# ============================================================

model_variables <- list(
  
  "H1: General enforcement (baseline)" = c(
    "TU_ECtHR_Share",
    "gen_CredShare_lag1"
  ),
  
  "H1: General enforcement (controls)" = c(
    "TU_ECtHR_Share",
    "gen_CredShare_lag1",
    "Polyarchy_lag1",
    "log_GDP_PC_lag1"
  ),
  
  "H1: General enforcement (caseload controls)" = c(
    "TU_ECtHR_Share",
    "gen_CredShare_lag1",
    "Polyarchy_lag1",
    "log_GDP_PC_lag1",
    "log1p_ecthr_lag1",
    "log1p_ilo_lag1"
  ),
  
  "H2: Article 11 enforcement (baseline)" = c(
    "TU_ECtHR_Share",
    "art11_CredShare_lag1"
  ),
  
  "H2: Article 11 enforcement (controls)" = c(
    "TU_ECtHR_Share",
    "art11_CredShare_lag1",
    "Polyarchy_lag1",
    "log_GDP_PC_lag1"
  ),
  
  "H2: Article 11 enforcement (caseload controls)" = c(
    "TU_ECtHR_Share",
    "art11_CredShare_lag1",
    "Polyarchy_lag1",
    "log_GDP_PC_lag1",
    "log1p_ecthr_lag1",
    "log1p_ilo_lag1"
  )
)

sample_table <- bind_rows(
  lapply(names(model_variables), function(model_name) {
    
    vars <- model_variables[[model_name]]
    
    complete_sample <- df_act %>%
      filter(if_all(all_of(vars), ~ !is.na(.x)))
    
    tibble(
      Model = model_name,
      Observations = nrow(complete_sample),
      Countries = n_distinct(complete_sample$Country),
      Excluded = nrow(df_act) - nrow(complete_sample)
    )
  })
)

initial_samples <- tibble(
  Model = c(
    "Full panel (1995???2025; Russia excluded from 2022)",
    "Active country-years (at least one claim)"
  ),
  Observations = c(
    nrow(df_95),
    nrow(df_act)
  ),
  Countries = c(
    n_distinct(df_95$Country),
    n_distinct(df_act$Country)
  ),
  Excluded = c(
    NA_integer_,
    nrow(df_95) - nrow(df_act)
  )
)

sample_table <- bind_rows(initial_samples, sample_table)

print(sample_table, n = Inf)

write.csv(
  sample_table,
  "sample_construction_table.csv",
  row.names = FALSE
)

# Missingness table

variables_to_check <- unique(unlist(model_variables))

missingness_table <- tibble(
  Variable = variables_to_check,
  Missing = sapply(
    variables_to_check,
    function(x) sum(is.na(df_act[[x]]))
  ),
  Total = nrow(df_act)
) %>%
  mutate(
    Non_missing = Total - Missing,
    Missing_percent = round(100 * Missing / Total, 2)
  ) %>%
  select(
    Variable,
    Total,
    Missing,
    Non_missing,
    Missing_percent
  )

print(missingness_table, n = Inf)

write.csv(
  missingness_table,
  "missingness_by_variable.csv",
  row.names = FALSE
)

# ============================================================
# 14. DESCRIPTIVE STATISTICS
# ============================================================

descriptive_variables <- c(
  "TU_ECtHR_Share",
  "gen_CredShare_lag1",
  "art11_CredShare_lag1",
  "Polyarchy_lag1",
  "log_GDP_PC_lag1",
  "log1p_ecthr_lag1",
  "log1p_ilo_lag1",
  "UD_merged_lag1"
)

descriptive_table <- bind_rows(
  lapply(descriptive_variables, function(v) {
    
    x <- df_act[[v]]
    
    tibble(
      Variable = v,
      N = sum(!is.na(x)),
      Mean = mean(x, na.rm = TRUE),
      SD = sd(x, na.rm = TRUE),
      Minimum = min(x, na.rm = TRUE),
      Maximum = max(x, na.rm = TRUE)
    )
  })
) %>%
  mutate(
    across(c(Mean, SD, Minimum, Maximum), ~ round(.x, 3))
  )

print(descriptive_table, n = Inf)

write.csv(
  descriptive_table,
  "descriptive_statistics.csv",
  row.names = FALSE
)


library(dplyr)
library(tidyr)
library(knitr)
install.packages("kableExtra")
library(kableExtra)

desc_vars <- c(
  "TU_ECtHR_Share",
  "gen_CredShare_lag1",
  "art11_CredShare_lag1",
  "Polyarchy_lag1",
  "log_GDP_PC_lag1",
  "log1p_ecthr_lag1",
  "log1p_ilo_lag1",
  "UD_merged_lag1"
)

desc_labels <- c(
  TU_ECtHR_Share = "ECtHR share of total trade union claims",
  gen_CredShare_lag1 = "General enforcement credibility (t-1)",
  art11_CredShare_lag1 = "Article 11 enforcement credibility (t-1)",
  Polyarchy_lag1 = "Electoral democracy (t-1)",
  log_GDP_PC_lag1 = "Log GDP per capita (t-1)",
  log1p_ecthr_lag1 = "Log ECtHR claims (t-1)",
  log1p_ilo_lag1 = "Log ILO claims (t-1)",
  UD_merged_lag1 = "Trade union density (t-1)"
)

table_A2 <- df_act %>%
  select(all_of(desc_vars)) %>%
  pivot_longer(
    cols = everything(),
    names_to = "Variable",
    values_to = "Value"
  ) %>%
  group_by(Variable) %>%
  summarise(
    N = sum(!is.na(Value)),
    Mean = mean(Value, na.rm = TRUE),
    SD = sd(Value, na.rm = TRUE),
    Min = min(Value, na.rm = TRUE),
    Max = max(Value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Variable = recode(Variable, !!!desc_labels),
    across(c(Mean, SD, Min, Max), ~ round(.x, 3))
  )

kable(
  table_A2,
  caption = "Table A.2: Descriptive Statistics of the Sample",
  align = c("l", "r", "r", "r", "r", "r")
) %>%
  kable_styling(
    bootstrap_options = c("striped", "condensed"),
    full_width = FALSE,
    position = "center"
  )


d <- subset(df, Year >= 1995 & tot_tu > 0)
hist(d$TU_ECtHR_Share, breaks = seq(0, 1, 0.1),
     main = "", xlab = "ECtHR share of union claims",
     ylab = "Number of country-years")


# ============================================================
# COUNTRY FIXED EFFECTS ROBUSTNESS
# Control models only: H1 and H2
# ============================================================

# H1: General enforcement
m_H1_country_FE <- lm(
  TU_ECtHR_Share ~ gen_CredShare_lag1 +
    Polyarchy_lag1 +
    log_GDP_PC_lag1 +
    factor(Year) +
    factor(Country),
  data = df_act
)

# H2: Article 11-specific enforcement
m_H2_country_FE <- lm(
  TU_ECtHR_Share ~ art11_CredShare_lag1 +
    Polyarchy_lag1 +
    log_GDP_PC_lag1 +
    factor(Year) +
    factor(Country),
  data = df_act
)

# Country-clustered standard errors
cat("\nH1: General enforcement — Country Fixed Effects\n")
print(coeftest(
  m_H1_country_FE,
  vcov. = vcovCL(m_H1_country_FE, cluster = ~Country)
))

cat("\nH2: Article 11 enforcement — Country Fixed Effects\n")
print(coeftest(
  m_H2_country_FE,
  vcov. = vcovCL(m_H2_country_FE, cluster = ~Country)
))

# Model information
cat("\nH1: N =", nobs(m_H1_country_FE),
    "| Countries =", length(unique(model.frame(m_H1_country_FE)$Country)),
    "| Adjusted R2 =", summary(m_H1_country_FE)$adj.r.squared, "\n")

cat("H2: N =", nobs(m_H2_country_FE),
    "| Countries =", length(unique(model.frame(m_H2_country_FE)$Country)),
    "| Adjusted R2 =", summary(m_H2_country_FE)$adj.r.squared, "\n")

cat("\nH1 Country FE\n")
cat("Adjusted R2:", round(summary(m_H1_country_FE)$adj.r.squared, 4), "\n")
cat("Observations (N):", nobs(m_H1_country_FE), "\n")

cat("\nH2 Country FE\n")
cat("Adjusted R2:", round(summary(m_H2_country_FE)$adj.r.squared, 4), "\n")
cat("Observations (N):", nobs(m_H2_country_FE), "\n")

