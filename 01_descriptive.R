# =============================================================
#  01_descriptive.R
#  Descriptive statistics for data8.xlsx
#  SSA Female Labor Force Participation Analysis
# =============================================================

library(readxl)
library(dplyr)
library(tidyr)
library(zoo)
library(moments)

# ── 1. LOAD & CLEAN ───────────────────────────────────────────
raw <- read_excel("data/data_ssa_final.xlsx")

# Drop Seychelles (flfp missing all years)
df <- raw %>% filter(country != "Seychelles")
cat(sprintf("After dropping Seychelles: %d rows, %d countries\n",
            nrow(df), n_distinct(df$country)))

# ── 2. GOVERNANCE INDEX ───────────────────────────────────────
# country_risk = simple mean of 4 WGI dimensions
# Year 2001 gap interpolated (all countries missing)
gov_vars <- c("political stability", "effectiveness",
              "rule of law", "voice and acc")

if (all(gov_vars %in% names(df))) {
  df <- df %>%
    arrange(country, year) %>%
    group_by(country) %>%
    mutate(across(all_of(gov_vars),
                  ~ zoo::na.approx(.x, x = year, na.rm = FALSE))) %>%
    ungroup() %>%
    mutate(country_risk = rowMeans(select(., all_of(gov_vars)),
                                   na.rm = FALSE)) %>%
    select(-all_of(gov_vars))
  cat("country_risk index constructed (mean of 4 WGI dimensions)\n")
} else {
  warning("Governance columns not found in data8. country_risk will be NA.")
  df$country_risk <- NA_real_
}

# ── 3. TRANSFORMATIONS ────────────────────────────────────────
df <- df %>%
  mutate(
    lgdp_pc  = log(gdp_pc),
    lpoptotl = log(poptotl),
    lgdp_pc2 = lgdp_pc^2
  )

# ── 4. PANEL STRUCTURE ───────────────────────────────────────
cat("\n=== PANEL STRUCTURE ===\n")
cat(sprintf("Countries:    %d\n",  n_distinct(df$country)))
cat(sprintf("Years:        %d - %d\n", min(df$year), max(df$year)))
cat(sprintf("Total obs:    %d\n",  nrow(df)))
obs_pc <- df %>% group_by(country) %>% summarise(n = n(), .groups = "drop")
cat(sprintf("Obs/country:  min=%d, max=%d, mean=%.1f\n",
            min(obs_pc$n), max(obs_pc$n), mean(obs_pc$n)))
cat(sprintf("Balanced:     %s\n", ifelse(min(obs_pc$n) == max(obs_pc$n),
                                         "Yes", "No")))

# ── 5. MISSING VALUES ─────────────────────────────────────────
main_vars <- c("flfp", "acft", "ae", "lgdp_pc", "fertility",
               "fdi", "lpoptotl", "urb_pop_grwth", "country_risk")

cat("\n=== MISSING VALUES ===\n")
cat(sprintf("  %-22s %10s %12s\n", "Variable", "N missing", "% missing"))
cat(sprintf("  %s\n", strrep("-", 46)))
for (v in main_vars) {
  if (v %in% names(df)) {
    n_m <- sum(is.na(df[[v]]))
    pct <- n_m / nrow(df) * 100
    cat(sprintf("  %-22s %10d %11.1f%%\n", v, n_m, pct))
  }
}

# Countries with all gdp_pc missing
all_miss_gdp <- df %>%
  group_by(country) %>%
  summarise(all_na = all(is.na(gdp_pc)), .groups = "drop") %>%
  filter(all_na) %>%
  pull(country)
cat(sprintf("\n  Countries with all gdp_pc missing: %s\n",
            paste(all_miss_gdp, collapse = ", ")))

# ── 6. DESCRIPTIVE STATISTICS ─────────────────────────────────
desc_vars <- c("flfp", "acft", "ae", "gdp_pc", "fertility",
               "fdi", "poptotl", "urb_pop_grwth", "country_risk")

cat("\n=== DESCRIPTIVE STATISTICS ===\n")
cat(sprintf("  %-20s %6s %8s %8s %8s %8s %8s %6s\n",
            "Variable", "N", "Mean", "Std", "Min", "Median", "Max", "Skew"))
cat(sprintf("  %s\n", strrep("-", 76)))

for (v in desc_vars) {
  if (v %in% names(df)) {
    x <- df[[v]][!is.na(df[[v]])]
    cat(sprintf("  %-20s %6d %8.3f %8.3f %8.3f %8.3f %8.3f %6.3f\n",
                v, length(x), mean(x), sd(x),
                min(x), median(x), max(x), skewness(x)))
  }
}

# ── 7. LOG TRANSFORMATION CHECK ──────────────────────────────
cat("\n=== LOG TRANSFORMATION (Wooldridge Ch.6, p.182) ===\n")
for (v in c("gdp_pc", "poptotl")) {
  x   <- df[[v]][!is.na(df[[v]])]
  lx  <- log(x)
  cat(sprintf("  %-12s  levels skew=%6.3f  log skew=%6.3f  → log applied\n",
              v, skewness(x), skewness(lx)))
}
cat("  Percentage vars (flfp, acft, ae, fertility): level form\n")
cat("  fdi, urb_pop_grwth (can be negative): level form\n")

# ── 8. WITHIN-COUNTRY VARIATION ──────────────────────────────
cat("\n=== WITHIN-COUNTRY VARIATION (for FE identification) ===\n")
cat(sprintf("  %-20s %16s %16s\n", "Variable",
            "Mean within-std", "Min within-std"))
cat(sprintf("  %s\n", strrep("-", 54)))
for (v in c("flfp", "acft", "ae", "lgdp_pc", "country_risk")) {
  if (v %in% names(df)) {
    ws <- df %>%
      group_by(country) %>%
      summarise(sd_v = sd(.data[[v]], na.rm = TRUE), .groups = "drop")
    cat(sprintf("  %-20s %16.4f %16.4f\n",
                v, mean(ws$sd_v, na.rm=TRUE), min(ws$sd_v, na.rm=TRUE)))
  }
}

# ── 9. AR(1) PERSISTENCE ─────────────────────────────────────
cat("\n=== AR(1) PERSISTENCE (Wooldridge Ch.11, p.366) ===\n")
cat(sprintf("  %-15s %12s %14s\n", "Variable", "Mean AR(1)", "Median AR(1)"))
cat(sprintf("  %s\n", strrep("-", 43)))
for (v in c("flfp", "acft", "ae", "lgdp_pc", "fertility")) {
  if (v %in% names(df)) {
    ar1s <- df %>%
      arrange(country, year) %>%
      group_by(country) %>%
      summarise(ar1 = tryCatch(
        cor(head(.data[[v]], -1), tail(.data[[v]], -1), use = "complete.obs"),
        error = function(e) NA_real_
      ), .groups = "drop") %>%
      pull(ar1)
    ar1s <- ar1s[!is.na(ar1s)]
    flag <- ifelse(mean(ar1s) > 0.90, " <- near I(1)", "")
    cat(sprintf("  %-15s %12.4f %14.4f%s\n",
                v, mean(ar1s), median(ar1s), flag))
  }
}

# ── 10. TIME TRENDS ──────────────────────────────────────────
cat("\n=== TIME TRENDS — Mean by Period ===\n")
cat(sprintf("  %-14s %8s %8s %8s %6s\n",
            "Period", "flfp", "acft", "ae", "N"))
cat(sprintf("  %s\n", strrep("-", 46)))
periods <- list(c(2000,2005), c(2006,2010), c(2011,2015), c(2016,2023))
for (p in periods) {
  sub <- df %>% filter(year >= p[1], year <= p[2])
  cat(sprintf("  %-14s %8.2f %8.2f %8.2f %6d\n",
              paste0(p[1], "-", p[2]),
              mean(sub$flfp, na.rm=TRUE),
              mean(sub$acft, na.rm=TRUE),
              mean(sub$ae, na.rm=TRUE),
              nrow(sub)))
}

cat("\n=== SCRIPT 01 COMPLETE ===\n")
