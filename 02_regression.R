# =============================================================
#  02_regression.R
#  Regression results: Pooled OLS | Two-Way FE | FE + Lag + Interaction
#  Dependent variable: flfp
#  Key vars: acft, ae (mean-centered, lag t-1, interaction)
#  Controls: lgdp_pc, lgdp_pc2, fertility, fdi, lpoptotl,
#             urb_pop_grwth, country_risk
# =============================================================

library(readxl)
library(dplyr)
library(zoo)
library(plm)
library(lmtest)
library(sandwich)
library(car)

# ── 1. LOAD & CLEAN ───────────────────────────────────────────
raw <- read_excel("data/data_ssa_final.xlsx")
df  <- raw %>% filter(country != "Seychelles")

# Governance index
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
} else {
  warning("Governance columns not found. country_risk set to NA.")
  df$country_risk <- NA_real_
}

# Drop robustness-only variables
drop_cols <- c("emp_agr", "emp_ind", "emp_serv")
df <- df %>% select(-any_of(drop_cols))

# ── 2. TRANSFORMATIONS ────────────────────────────────────────
df <- df %>%
  mutate(
    lgdp_pc  = log(gdp_pc),
    lpoptotl = log(poptotl),
    lgdp_pc2 = lgdp_pc^2
  )

# One-period lags (Wooldridge Ch.10, p.341)
df <- df %>%
  arrange(country, year) %>%
  group_by(country) %>%
  mutate(
    acft_lag = lag(acft, 1),
    ae_lag   = lag(ae,   1)
  ) %>%
  ungroup()

# Mean-centering after lagging (Wooldridge Ch.6, p.191)
# Forces β_acft to equal APE at sample mean of ae
acft_lag_mean <- mean(df$acft_lag, na.rm = TRUE)
ae_lag_mean   <- mean(df$ae_lag,   na.rm = TRUE)

df <- df %>%
  mutate(
    acft_c    = acft_lag - acft_lag_mean,
    ae_c      = ae_lag   - ae_lag_mean,
    acft_ae_c = acft_c * ae_c
  )

cat("=== MEAN-CENTERING VALUES ===\n")
cat(sprintf("  acft_lag mean: %.4f%%\n", acft_lag_mean))
cat(sprintf("  ae_lag mean:   %.4f%%\n", ae_lag_mean))
cat("  Interpretation: β_acft = APE at mean ae level\n\n")

# ── 3. DEFINE CONTROLS ────────────────────────────────────────
controls <- c("lgdp_pc", "lgdp_pc2", "fertility", "fdi",
              "lpoptotl", "urb_pop_grwth", "country_risk")

# ── 4. PANEL DATA OBJECTS ────────────────────────────────────
# Contemporaneous (Models 1 & 2)
vars_cont <- c("flfp", "acft", "ae", controls, "country", "year")
df_cont   <- df %>%
  select(all_of(vars_cont)) %>%
  drop_na(flfp, acft, ae, lgdp_pc, country_risk)

pdata_cont <- pdata.frame(df_cont, index = c("country", "year"))

# Lagged + centered (Model 3)
vars_lag <- c("flfp", "acft_c", "ae_c", "acft_ae_c",
              controls, "country", "year")
df_lag   <- df %>%
  select(all_of(vars_lag)) %>%
  drop_na(flfp, acft_c, ae_c, lgdp_pc, country_risk)

pdata_lag <- pdata.frame(df_lag, index = c("country", "year"))

cat(sprintf("Contemporaneous sample: N=%d, Countries=%d\n",
            nrow(df_cont), n_distinct(df_cont$country)))
cat(sprintf("Lagged sample:          N=%d, Countries=%d\n\n",
            nrow(df_lag), n_distinct(df_lag$country)))

# ── 5. MODEL FORMULAS ─────────────────────────────────────────
f_cont <- as.formula(paste(
  "flfp ~ acft + ae +",
  paste(controls, collapse = " + ")
))

f_lag <- as.formula(paste(
  "flfp ~ acft_c + ae_c + acft_ae_c +",
  paste(controls, collapse = " + ")
))

# ── 6. MODEL 1: POOLED OLS ───────────────────────────────────
m1 <- lm(f_cont, data = df_cont)
se1 <- sqrt(diag(vcovCL(m1, cluster = ~country, data = df_cont)))

# ── 7. MODEL 2: TWO-WAY FE (no lag) ──────────────────────────
m2 <- plm(f_cont, data = pdata_cont,
          model = "within", effect = "twoways")
se2 <- sqrt(diag(vcovCL(m2, cluster = ~country)))

# ── 8. MODEL 3: TWO-WAY FE + LAG + INTERACTION ───────────────
m3 <- plm(f_lag, data = pdata_lag,
          model = "within", effect = "twoways")
se3 <- sqrt(diag(vcovCL(m3, cluster = ~country)))

# ── 9. HELPER: FORMAT CELL ────────────────────────────────────
fmt_cell <- function(model, se_vec, varname) {
  coefs <- coef(model)
  if (!varname %in% names(coefs)) return(list(coef = "—", se = ""))
  b <- coefs[varname]
  s <- se_vec[varname]
  t <- b / s
  p <- 2 * pt(abs(t), df = length(coef(model)), lower.tail = FALSE)
  sig <- ifelse(p < 0.001, "***",
         ifelse(p < 0.01,  "**",
         ifelse(p < 0.05,  "*",
         ifelse(p < 0.10,  ".", ""))))
  list(coef = sprintf("%.4f%s", b, sig),
       se   = sprintf("(%.4f)", s))
}

# ── 10. PRINT TABLE ───────────────────────────────────────────
cat("=".repeat(72), "\n", sep = "")
cat("REGRESSION RESULTS\n")
cat("Dependent variable: Female Labor Force Participation Rate (%)\n")
cat("=".repeat(72), "\n", sep = "")

var_rows <- list(
  list("ACFT",                   "acft",       "acft",       NULL),
  list("AE",                     "ae",         "ae",         NULL),
  list("ACFT (t-1, centered)",   NULL,         NULL,         "acft_c"),
  list("AE (t-1, centered)",     NULL,         NULL,         "ae_c"),
  list("ACFT x AE (t-1)",        NULL,         NULL,         "acft_ae_c"),
  list("lgdp_pc",                "lgdp_pc",    "lgdp_pc",    "lgdp_pc"),
  list("lgdp_pc2",               "lgdp_pc2",   "lgdp_pc2",   "lgdp_pc2"),
  list("fertility",              "fertility",  "fertility",  "fertility"),
  list("fdi",                    "fdi",        "fdi",        "fdi"),
  list("log(population)",        "lpoptotl",   "lpoptotl",   "lpoptotl"),
  list("urban growth",           "urb_pop_grwth","urb_pop_grwth","urb_pop_grwth"),
  list("country_risk",           "country_risk","country_risk","country_risk")
)

cat(sprintf("\n  %-28s %14s %14s %14s\n",
            "Variable", "(1) OLS", "(2) FE", "(3) FE-Lag"))
cat(sprintf("  %s\n", strrep("-", 72)))

for (row in var_rows) {
  lbl <- row[[1]]
  c1  <- if (is.null(row[[2]])) list(coef="—", se="") else fmt_cell(m1, se1, row[[2]])
  c2  <- if (is.null(row[[3]])) list(coef="—", se="") else fmt_cell(m2, se2, row[[3]])
  c3  <- if (is.null(row[[4]])) list(coef="—", se="") else fmt_cell(m3, se3, row[[4]])
  cat(sprintf("  %-28s %14s %14s %14s\n", lbl, c1$coef, c2$coef, c3$coef))
  if (any(c(c1$se, c2$se, c3$se) != "")) {
    cat(sprintf("  %-28s %14s %14s %14s\n", "", c1$se, c2$se, c3$se))
  }
}

cat(sprintf("  %s\n", strrep("-", 72)))
cat(sprintf("  %-28s %14s %14s %14s\n",
            "Estimator", "Pooled OLS", "Two-Way FE", "Two-Way FE"))
cat(sprintf("  %-28s %14s %14s %14s\n",
            "Lag (t-1)", "No", "No", "Yes"))
cat(sprintf("  %-28s %14s %14s %14s\n",
            "Mean-centering", "No", "No", "Yes"))
cat(sprintf("  %-28s %14s %14s %14s\n",
            "Country FE", "No", "Yes", "Yes"))
cat(sprintf("  %-28s %14s %14s %14s\n",
            "Year FE", "No", "Yes", "Yes"))
cat(sprintf("  %-28s %14s %14s %14s\n",
            "Cluster-robust SE", "Yes", "Yes", "Yes"))
cat(sprintf("  %-28s %14d %14d %14d\n",
            "N", nrow(df_cont), nrow(df_cont), nrow(df_lag)))
cat(sprintf("  %-28s %14d %14d %14d\n",
            "Countries",
            n_distinct(df_cont$country),
            n_distinct(df_cont$country),
            n_distinct(df_lag$country)))
cat(sprintf("  %-28s %14.4f %14s %14s\n",
            "R²", summary(m1)$r.squared, "—", "—"))
cat(sprintf("  %-28s %14s %14.4f %14.4f\n",
            "Within R²", "—",
            summary(m2)$r.squared[["rsq"]],
            summary(m3)$r.squared[["rsq"]]))

# ── 11. NET EFFECT OF ACFT AT DIFFERENT AE LEVELS ─────────────
cat("\n", "=".repeat(72), "\n", sep = "")
cat("NET EFFECT OF ACFT ON FLFP\n")
cat("Partial effect = beta_acft + beta_inter * ae(t-1)\n")
cat("=".repeat(72), "\n", sep = "")

b_acft  <- coef(m3)["acft_c"]
b_inter <- coef(m3)["acft_ae_c"]

# Delta-method SE using cluster-robust covariance
V3     <- vcovCL(m3, cluster = ~country)
i_a    <- which(names(coef(m3)) == "acft_c")
i_i    <- which(names(coef(m3)) == "acft_ae_c")

turning <- -b_acft / b_inter
cat(sprintf("\n  beta_acft  = %.4f\n", b_acft))
cat(sprintf("  beta_inter = %.4f\n", b_inter))
cat(sprintf("  Turning point: ae* = %.1f%%\n", turning))
if (turning > 100) cat("  (ae* > 100% → acft effect negative across entire sample)\n")

ae_scenarios <- list(
  list(lbl = sprintf("10th pct (ae ~%.0f%%)", quantile(df$ae_lag, .10, na.rm=TRUE)),
       ae  = quantile(df$ae_lag, .10, na.rm=TRUE)),
  list(lbl = sprintf("Mean (ae ~%.0f%%) <- APE", ae_lag_mean),
       ae  = ae_lag_mean),
  list(lbl = sprintf("Median (ae ~%.0f%%)", median(df$ae_lag, na.rm=TRUE)),
       ae  = median(df$ae_lag, na.rm=TRUE)),
  list(lbl = sprintf("90th pct (ae ~%.0f%%)", quantile(df$ae_lag, .90, na.rm=TRUE)),
       ae  = quantile(df$ae_lag, .90, na.rm=TRUE))
)

cat(sprintf("\n  %-30s %10s %22s  %s\n",
            "AE level", "Net effect", "95% CI", "Sig"))
cat(sprintf("  %s\n", strrep("-", 70)))

for (sc in ae_scenarios) {
  ae_v  <- sc$ae
  pe    <- b_acft + b_inter * ae_v
  v_pe  <- V3[i_a, i_a] + ae_v^2 * V3[i_i, i_i] + 2 * ae_v * V3[i_a, i_i]
  se_pe <- sqrt(max(0, v_pe))
  t_pe  <- pe / se_pe
  p_pe  <- 2 * pnorm(abs(t_pe), lower.tail = FALSE)
  ci_lo <- pe - 1.96 * se_pe
  ci_hi <- pe + 1.96 * se_pe
  sig   <- ifelse(p_pe < 0.001, "***",
           ifelse(p_pe < 0.01,  "**",
           ifelse(p_pe < 0.05,  "*",
           ifelse(p_pe < 0.10,  ".", "n.s."))))
  cat(sprintf("  %-30s %+10.4f [%+8.4f, %+8.4f]  %s\n",
              sc$lbl, pe, ci_lo, ci_hi, sig))
}

# ── 12. TURNING POINT — lgdp_pc² (Wooldridge Ch.6, p.189) ────
cat("\n", "=".repeat(72), "\n", sep = "")
cat("TURNING POINT CHECK — lgdp_pc2 (Wooldridge Ch.6, p.189)\n")
cat("=".repeat(72), "\n", sep = "")

b1   <- coef(m3)["lgdp_pc"]
b2   <- coef(m3)["lgdp_pc2"]
tp_l <- -b1 / (2 * b2)
tp_g <- exp(tp_l)
lgdp_data <- pdata_lag$lgdp_pc[!is.na(pdata_lag$lgdp_pc)]
in_range  <- (min(lgdp_data) < tp_l) & (tp_l < max(lgdp_data))
pct_above <- mean(lgdp_data > tp_l, na.rm = TRUE) * 100

t_b1 <- coeftest(m3, vcov = vcovCL(m3, cluster = ~country))["lgdp_pc",  ]
t_b2 <- coeftest(m3, vcov = vcovCL(m3, cluster = ~country))["lgdp_pc2", ]

cat(sprintf("\n  beta_lgdp_pc  = %.4f  (t=%.3f, p=%.4f)\n",
            b1, t_b1["t value"], t_b1["Pr(>|t|)"]))
cat(sprintf("  beta_lgdp_pc2 = %.4f  (t=%.3f, p=%.4f)\n",
            b2, t_b2["t value"], t_b2["Pr(>|t|)"]))
cat(sprintf("  Turning point: x* = %.4f (log scale)\n", tp_l))
cat(sprintf("  In GDP/capita: exp(%.4f) = $%s\n",
            tp_l, formatC(tp_g, format = "f", digits = 0, big.mark = ",")))
cat(sprintf("  Within data range [%.3f, %.3f]: %s\n",
            min(lgdp_data), max(lgdp_data),
            ifelse(in_range, "YES", "NO")))
cat(sprintf("  %% obs below turning point (left arm): %.1f%%\n", 100 - pct_above))
cat(sprintf("  %% obs above turning point (right arm): %.1f%%\n", pct_above))

cat("\n=== SCRIPT 02 COMPLETE ===\n")
cat("*** p<0.001  ** p<0.01  * p<0.05  . p<0.10\n")
cat("Cluster-robust SE clustered at country level (Arellano 1987)\n")
cat(sprintf("Mean-centering: acft_c = acft_lag - %.2f\n", acft_lag_mean))
cat(sprintf("                ae_c   = ae_lag   - %.2f\n", ae_lag_mean))
