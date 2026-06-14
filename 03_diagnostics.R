# =============================================================
#  03_diagnostics.R
#  Diagnostic tests for panel data analysis
#  Tests: IPS unit root, Pedroni/Kao cointegration,
#         CRE/Mundlak, BG serial correlation, BP LM,
#         RESET, Strict exogeneity, Interaction Wald
# =============================================================

library(readxl)
library(dplyr)
library(zoo)
library(plm)
library(lmtest)
library(sandwich)
library(car)
library(tseries)

# ── 1. LOAD & CLEAN ───────────────────────────────────────────
raw <- read_excel("data/data_ssa_final.xlsx")
df  <- raw %>% filter(country != "Seychelles")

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

df <- df %>%
  select(-any_of(c("emp_agr","emp_ind","emp_serv"))) %>%
  mutate(
    lgdp_pc  = log(gdp_pc),
    lpoptotl = log(poptotl),
    lgdp_pc2 = lgdp_pc^2
  ) %>%
  arrange(country, year) %>%
  group_by(country) %>%
  mutate(
    acft_lag  = lag(acft,  1),
    ae_lag    = lag(ae,    1),
    acft_lead = lead(acft, 1),
    ae_lead   = lead(ae,   1)
  ) %>%
  ungroup()

acft_lag_mean <- mean(df$acft_lag, na.rm = TRUE)
ae_lag_mean   <- mean(df$ae_lag,   na.rm = TRUE)

df <- df %>%
  mutate(
    acft_c      = acft_lag   - acft_lag_mean,
    ae_c        = ae_lag     - ae_lag_mean,
    acft_ae_c   = acft_c * ae_c,
    acft_lead_c = acft_lead  - acft_lag_mean,
    ae_lead_c   = ae_lead    - ae_lag_mean
  )

controls <- c("lgdp_pc", "lgdp_pc2", "fertility", "fdi",
              "lpoptotl", "urb_pop_grwth", "country_risk")

x_lag  <- c("acft_c", "ae_c", "acft_ae_c", controls)
f_lag  <- as.formula(paste("flfp ~", paste(x_lag, collapse = " + ")))
f_cont <- as.formula(paste(
  "flfp ~ acft + ae +", paste(controls, collapse = " + ")))

df_lag  <- df %>%
  select(all_of(c("flfp", x_lag, "country", "year"))) %>%
  drop_na(flfp, acft_c, ae_c, lgdp_pc, country_risk)
pdata_lag <- pdata.frame(df_lag, index = c("country", "year"))

# Main FE model (used in several tests)
fe_main <- plm(f_lag, data = pdata_lag,
               model = "within", effect = "twoways")
vcov_cl <- vcovCL(fe_main, cluster = ~country)

# ── 2. TEST 1: PANEL UNIT ROOT (IPS) ─────────────────────────
cat("=".repeat(65), "\n", sep = "")
cat("TEST 1 — PANEL UNIT ROOT (Im-Pesaran-Shin)\n")
cat("H0: All panels contain a unit root  →  I(1)\n")
cat("H1: Some panels are stationary      →  I(0)\n")
cat("Wooldridge Ch.11, p.366\n")
cat("=".repeat(65), "\n", sep = "")

ips_test <- function(data, var, T_crit = 24) {
  countries <- unique(data$country)
  adf_stats <- c()
  for (cty in countries) {
    x <- data[[var]][data$country == cty]
    x <- x[!is.na(x)]
    if (length(x) >= 10) {
      tryCatch({
        r <- adf.test(x, k = 2)
        adf_stats <- c(adf_stats, r$statistic)
      }, error = function(e) NULL)
    }
  }
  n_t  <- length(adf_stats)
  E_t  <- -1.530   # approximate for T≈24, constant only
  V_t  <- 1.070
  W    <- sqrt(n_t) * (mean(adf_stats) - E_t) / sqrt(V_t)
  p    <- pnorm(W)
  dec  <- ifelse(p > 0.05, "I(1) — unit root", "I(0) — stationary")
  list(n = n_t, mean_adf = mean(adf_stats), W = W, p = p, dec = dec)
}

cat(sprintf("\n  %-15s %8s %10s %9s %9s  %s\n",
            "Variable", "N", "Mean ADF", "W-stat", "p-value", "Decision"))
cat(sprintf("  %s\n", strrep("-", 65)))

ur_results <- list()
for (v in c("flfp", "acft", "ae", "lgdp_pc", "fertility")) {
  if (v %in% names(df)) {
    r <- ips_test(df, v)
    ur_results[[v]] <- r
    cat(sprintf("  %-15s %8d %10.4f %9.4f %9.4f  %s\n",
                v, r$n, r$mean_adf, r$W, r$p, r$dec))
  }
}

# ── 3. TEST 2: PANEL COINTEGRATION ────────────────────────────
cat("\n", "=".repeat(65), "\n", sep = "")
cat("TEST 2 — PANEL COINTEGRATION (Pedroni 1999 / Kao 1999)\n")
cat("H0: No cointegration  →  residuals are I(1)\n")
cat("H1: Cointegration exists  →  residuals are I(0)\n")
cat("=".repeat(65), "\n", sep = "")

coint_vars <- c("acft_lag", "ae_lag", controls)
df_co <- df %>%
  select(all_of(c("flfp", coint_vars, "country", "year"))) %>%
  drop_na()

adf_resids <- c()
ar1_resids <- c()
n_co       <- 0

for (cty in unique(df_co$country)) {
  sub <- df_co[df_co$country == cty, ]
  if (nrow(sub) < length(coint_vars) + 3) next
  X_c <- cbind(1, as.matrix(sub[, coint_vars]))
  tryCatch({
    b   <- solve(t(X_c) %*% X_c) %*% t(X_c) %*% sub$flfp
    res <- sub$flfp - X_c %*% b
    r   <- adf.test(res, k = 1)
    adf_resids <- c(adf_resids, r$statistic)
    if (length(res) > 2) {
      ar1 <- cor(head(res, -1), tail(res, -1))
      if (!is.na(ar1)) ar1_resids <- c(ar1_resids, ar1)
    }
    n_co <- n_co + 1
  }, error = function(e) NULL)
}

N_co      <- length(adf_resids)
E_p       <- -1.730; V_p <- 1.000
Z_pedroni <- sqrt(N_co) * (mean(adf_resids) - E_p) / sqrt(V_p)
p_pedroni <- pnorm(Z_pedroni)

rho_mean <- mean(ar1_resids)
T_bar_co <- nrow(df_co) / n_co
se_kao   <- sqrt((1 - rho_mean^2) / (N_co * T_bar_co))
t_kao    <- (rho_mean - 1) / se_kao
p_kao    <- pnorm(t_kao)

cat(sprintf("\n  Countries tested:        %d\n", N_co))
cat(sprintf("  Mean ADF on residuals:   %.4f\n\n", mean(adf_resids)))
cat(sprintf("  Pedroni Z-statistic:     %.4f\n", Z_pedroni))
cat(sprintf("  Pedroni p-value:         %.4f  →  %s\n", p_pedroni,
            ifelse(p_pedroni < 0.05,
                   "Reject H0: cointegration detected",
                   "Fail to reject H0")))
cat(sprintf("\n  Kao t-statistic:         %.4f\n", t_kao))
cat(sprintf("  Kao p-value:             %.4f  →  %s\n", p_kao,
            ifelse(p_kao < 0.05,
                   "Reject H0: cointegration detected",
                   "Fail to reject H0")))
coint_ok <- (p_pedroni < 0.05) & (p_kao < 0.05)
cat(sprintf("\n  → %s\n",
            ifelse(coint_ok,
                   "Cointegration confirmed: FE in levels is valid.",
                   "CAUTION: cointegration not confirmed.")))

# ── 4. TEST 3: CRE/MUNDLAK ────────────────────────────────────
cat("\n", "=".repeat(65), "\n", sep = "")
cat("TEST 3 — CRE/MUNDLAK TEST (Hausman alternative)\n")
cat("H0: All x_bar_i = 0  →  RE sufficient\n")
cat("H1: Some x_bar_i != 0  →  FE required\n")
cat("Wooldridge Ch.14, p.474\n")
cat("=".repeat(65), "\n", sep = "")

# Theta for RE quasi-demeaning
fe_for_theta <- plm(f_lag, data = pdata_lag,
                    model = "within", effect = "twoways")
be_for_theta <- plm(f_lag, data = pdata_lag, model = "between")
sigma2_e <- summary(fe_for_theta)$sigma2[["idios"]]
sigma2_a <- max(0, summary(be_for_theta)$sigma2[["id"]] -
                  sigma2_e / nrow(pdata_lag) * n_distinct(df_lag$country))
T_bar_re <- nrow(df_lag) / n_distinct(df_lag$country)
theta     <- 1 - sqrt(sigma2_e / (sigma2_e + T_bar_re * sigma2_a))

# Add country means and quasi-demean
df_cre <- df_lag
for (v in x_lag) {
  df_cre[[paste0(v, "_bar")]] <- ave(df_cre[[v]], df_cre$country,
                                     FUN = function(x) mean(x, na.rm = TRUE))
}
bar_vars <- paste0(x_lag, "_bar")
all_cre_vars <- c(x_lag, bar_vars)

for (v in c("flfp", all_cre_vars)) {
  gm <- ave(df_cre[[v]], df_cre$country,
            FUN = function(x) mean(x, na.rm = TRUE))
  df_cre[[paste0(v, "_re")]] <- df_cre[[v]] - theta * gm
}

f_full_cre <- as.formula(paste(
  "flfp_re ~",
  paste(paste0(x_lag, "_re"), collapse = " + "), "+",
  paste(paste0(bar_vars, "_re"), collapse = " + ")
))
f_rest_cre <- as.formula(paste(
  "flfp_re ~", paste(paste0(x_lag, "_re"), collapse = " + ")
))

cre_full <- lm(f_full_cre, data = df_cre)
cre_rest <- lm(f_rest_cre, data = df_cre)
q_cre    <- length(x_lag)
k_full   <- length(coef(cre_full)) - 1
n_cre    <- nrow(df_cre)
F_cre    <- ((summary(cre_full)$r.squared - summary(cre_rest)$r.squared) / q_cre) /
            ((1 - summary(cre_full)$r.squared) / (n_cre - k_full - 1))
p_cre    <- pf(F_cre, q_cre, n_cre - k_full - 1, lower.tail = FALSE)

cat(sprintf("\n  theta (RE weight):       %.4f  (1=FE, 0=Pooled OLS)\n", theta))
cat(sprintf("  CRE F(%d, %d):     %.4f\n", q_cre, n_cre - k_full - 1, F_cre))
cat(sprintf("  p-value:                 %.4f  →  %s\n", p_cre,
            ifelse(p_cre < 0.05,
                   "Reject H0: FE required",
                   "Fail to reject H0: RE sufficient")))

# ── 5. TEST 4: BREUSCH-GODFREY ────────────────────────────────
cat("\n", "=".repeat(65), "\n", sep = "")
cat("TEST 4 — BREUSCH-GODFREY SERIAL CORRELATION\n")
cat("H0: No serial correlation in u_it\n")
cat("Wooldridge Ch.12, p.399\n")
cat("=".repeat(65), "\n", sep = "")

bg_res <- bgtest(fe_main, order = 1)
cat(sprintf("\n  LM statistic:   %.4f\n", bg_res$statistic))
cat(sprintf("  p-value:        %.4f  →  %s\n", bg_res$p.value,
            ifelse(bg_res$p.value < 0.05,
                   "Reject H0: serial correlation → cluster-robust SE required",
                   "Fail to reject H0")))

ar1_fe <- c()
for (cty in unique(df_lag$country)) {
  r <- residuals(fe_main)[df_lag$country == cty]
  if (length(r) > 2) {
    ar1 <- cor(head(r,-1), tail(r,-1))
    if (!is.na(ar1)) ar1_fe <- c(ar1_fe, ar1)
  }
}
cat(sprintf("  Mean AR(1) of FE residuals: %.4f\n", mean(ar1_fe)))

# ── 6. TEST 5: BP LM ──────────────────────────────────────────
cat("\n", "=".repeat(65), "\n", sep = "")
cat("TEST 5 — BREUSCH-PAGAN LM (Panel Effects)\n")
cat("H0: sigma2_a = 0  →  No panel effects\n")
cat("Wooldridge Ch.14, p.473\n")
cat("=".repeat(65), "\n", sep = "")

df_bp  <- df_lag %>% drop_na()
X_bp   <- model.matrix(f_lag, data = df_bp)[, -1]
ols_bp <- lm(flfp ~ ., data = df_bp %>% select(flfp, all_of(x_lag)))
res_bp <- residuals(ols_bp)
T_bar_bp <- nrow(df_bp) / n_distinct(df_bp$country)
N_bp     <- n_distinct(df_bp$country)
sm_sq    <- tapply(res_bp, df_bp$country, function(r) mean(r)^2 * length(r))
LM_bp    <- (length(res_bp) * T_bar_bp / (2 * (T_bar_bp - 1))) *
            (sum(sm_sq) / sum(res_bp^2) - 1)^2
p_bp     <- 1 - pchisq(LM_bp, N_bp)

cat(sprintf("\n  LM statistic:  %.2f\n", LM_bp))
cat(sprintf("  p-value:       %.4f  →  %s\n", p_bp,
            ifelse(p_bp < 0.05,
                   "Panel effects confirmed",
                   "No panel effects detected")))

# ── 7. TEST 6: RESET ──────────────────────────────────────────
cat("\n", "=".repeat(65), "\n", sep = "")
cat("TEST 6 — RAMSEY RESET (Functional Form)\n")
cat("H0: Model correctly specified (no missing nonlinearity)\n")
cat("Wooldridge Ch.9, p.296\n")
cat("=".repeat(65), "\n", sep = "")

df_rst  <- df %>%
  select(flfp, acft, ae, all_of(controls), country) %>%
  drop_na()
ols_rst <- lm(f_cont, data = df_rst)
rst     <- resettest(ols_rst, power = 2:3, type = "fitted")

cat(sprintf("\n  F statistic:   %.4f\n", rst$statistic))
cat(sprintf("  p-value:       %.4f  →  %s\n", rst$p.value,
            ifelse(rst$p.value < 0.05,
                   "Reject H0: nonlinearity present → lgdp_pc2 justified",
                   "Fail to reject H0: linear form adequate")))

# ── 8. TEST 7: STRICT EXOGENEITY ─────────────────────────────
cat("\n", "=".repeat(65), "\n", sep = "")
cat("TEST 7 — STRICT EXOGENEITY (Lead Variable Test)\n")
cat("H0: X(t+1) insignificant  →  FE.4 not violated\n")
cat("H1: X(t+1) significant  →  Reverse causality / feedback\n")
cat("Wooldridge Ch.14, p.464\n")
cat("=".repeat(65), "\n", sep = "")

# ACFT lead test
f_acft_lead <- as.formula(paste(
  "flfp ~ acft_lag + acft + acft_lead_c +",
  paste(controls, collapse = " + ")
))
df_lex <- df %>%
  select(flfp, acft_lag, acft, acft_lead_c,
         ae_lag, ae, ae_lead_c, all_of(controls), country, year) %>%
  drop_na(flfp, acft_lag, acft_lead_c, lgdp_pc, country_risk)
p_lex <- pdata.frame(df_lex, index = c("country","year"))

fe_lead_acft <- plm(f_acft_lead, data = p_lex,
                    model = "within", effect = "twoways")
ct_a <- coeftest(fe_lead_acft,
                 vcov = vcovCL(fe_lead_acft, cluster = ~country))

# AE lead test
f_ae_lead <- as.formula(paste(
  "flfp ~ ae_lag + ae + ae_lead_c +",
  paste(controls, collapse = " + ")
))
df_lex2 <- df %>%
  select(flfp, ae_lag, ae, ae_lead_c,
         acft_lag, acft, acft_lead_c, all_of(controls), country, year) %>%
  drop_na(flfp, ae_lag, ae_lead_c, lgdp_pc, country_risk)
p_lex2 <- pdata.frame(df_lex2, index = c("country","year"))

fe_lead_ae <- plm(f_ae_lead, data = p_lex2,
                  model = "within", effect = "twoways")
ct_e <- coeftest(fe_lead_ae,
                 vcov = vcovCL(fe_lead_ae, cluster = ~country))

cat(sprintf("\n  %-25s %9s %9s %8s %9s  %s\n",
            "Variable", "Coef", "SE", "t", "p", "Decision"))
cat(sprintf("  %s\n", strrep("-", 65)))

for (nm in c("acft_lead_c", "ae_lead_c")) {
  ct  <- if (nm == "acft_lead_c") ct_a else ct_e
  lbl <- if (nm == "acft_lead_c") "acft_lead (t+1)" else "ae_lead (t+1)"
  if (nm %in% rownames(ct)) {
    b <- ct[nm, "Estimate"]
    s <- ct[nm, "Std. Error"]
    t <- ct[nm, "t value"]
    p <- ct[nm, "Pr(>|t|)"]
    dec <- ifelse(p < 0.05, "VIOLATION", "No violation ✓")
    cat(sprintf("  %-25s %+9.4f %9.4f %8.3f %9.4f  %s\n",
                lbl, b, s, t, p, dec))
  }
}

# Joint F for both leads
f_both_leads <- as.formula(paste(
  "flfp ~ acft_lag + acft + acft_lead_c + ae_lag + ae + ae_lead_c +",
  paste(controls, collapse = " + ")
))
f_no_leads <- as.formula(paste(
  "flfp ~ acft_lag + acft + ae_lag + ae +",
  paste(controls, collapse = " + ")
))
df_both <- df %>%
  select(flfp, acft_lag, acft, acft_lead_c,
         ae_lag, ae, ae_lead_c, all_of(controls), country, year) %>%
  drop_na(flfp, acft_lag, acft_lead_c, ae_lag, ae_lead_c,
          lgdp_pc, country_risk)
p_both <- pdata.frame(df_both, index = c("country","year"))

fe_both  <- plm(f_both_leads, data = p_both,
                model = "within", effect = "twoways")
fe_nol   <- plm(f_no_leads,   data = p_both,
                model = "within", effect = "twoways")
F_joint  <- ((summary(fe_both)$r.squared[["rsq"]] -
              summary(fe_nol)$r.squared[["rsq"]]) / 2) /
            ((1 - summary(fe_both)$r.squared[["rsq"]]) /
             (nrow(p_both) - length(coef(fe_both)) - 1))
p_joint  <- pf(F_joint, 2, nrow(p_both) - length(coef(fe_both)) - 1,
               lower.tail = FALSE)

cat(sprintf("  %-25s %9s %9s %8.3f %9.4f  %s\n",
            "Joint F (both leads)", "", "", F_joint, p_joint,
            ifelse(p_joint < 0.05,
                   "Violation (check multicollinearity)",
                   "No joint violation ✓")))

# ── 9. TEST 8: INTERACTION WALD ───────────────────────────────
cat("\n", "=".repeat(65), "\n", sep = "")
cat("TEST 8 — INTERACTION WALD TEST\n")
cat("H0: acft_c = ae_c = acft_ae_c = 0  (jointly)\n")
cat("Wooldridge Ch.6, p.193: joint test required\n")
cat("=".repeat(65), "\n", sep = "")

ct_main <- coeftest(fe_main, vcov = vcov_cl)
if ("acft_ae_c" %in% rownames(ct_main)) {
  b_i <- ct_main["acft_ae_c", "Estimate"]
  t_i <- ct_main["acft_ae_c", "t value"]
  p_i <- ct_main["acft_ae_c", "Pr(>|t|)"]
  sig <- ifelse(p_i < 0.001, "***", ifelse(p_i < 0.01, "**",
                ifelse(p_i < 0.05, "*", ifelse(p_i < 0.10, ".", ""))))
  cat(sprintf("\n  Individual t-test: acft_ae_c = %.6f, t=%.4f, p=%.4f %s\n",
              b_i, t_i, p_i, sig))
}

f_no_key <- as.formula(paste("flfp ~", paste(controls, collapse = " + ")))
fe_no_key <- plm(f_no_key, data = pdata_lag,
                 model = "within", effect = "twoways")
F_wald  <- ((summary(fe_main)$r.squared[["rsq"]] -
             summary(fe_no_key)$r.squared[["rsq"]]) / 3) /
           ((1 - summary(fe_main)$r.squared[["rsq"]]) /
            (nrow(pdata_lag) - length(coef(fe_main)) - 1))
p_wald  <- pf(F_wald, 3, nrow(pdata_lag) - length(coef(fe_main)) - 1,
              lower.tail = FALSE)

cat(sprintf("  Joint Wald F(3, %d): %.4f\n",
            nrow(pdata_lag) - length(coef(fe_main)) - 1, F_wald))
cat(sprintf("  p-value: %.4f  →  %s\n", p_wald,
            ifelse(p_wald < 0.05,
                   "Reject H0: energy variables jointly significant",
                   "Fail to reject H0")))

# ── 10. SUMMARY TABLE ─────────────────────────────────────────
cat("\n", "=".repeat(65), "\n", sep = "")
cat("DIAGNOSTIC SUMMARY TABLE\n")
cat("=".repeat(65), "\n", sep = "")
cat(sprintf("\n  %-38s %-18s %s\n", "Test", "Statistic", "Decision"))
cat(sprintf("  %s\n", strrep("-", 75)))

rows <- list(
  list("IPS unit root — flfp",
       sprintf("W=%.2f, p=%.4f", ur_results$flfp$W, ur_results$flfp$p),
       ur_results$flfp$dec),
  list("IPS unit root — acft",
       sprintf("W=%.2f, p=%.4f", ur_results$acft$W, ur_results$acft$p),
       ur_results$acft$dec),
  list("IPS unit root — ae",
       sprintf("W=%.2f, p=%.4f", ur_results$ae$W, ur_results$ae$p),
       ur_results$ae$dec),
  list("Pedroni cointegration",
       sprintf("Z=%.2f, p=%.4f", Z_pedroni, p_pedroni),
       ifelse(p_pedroni < 0.05, "Cointegrated", "No cointegration")),
  list("Kao cointegration",
       sprintf("t=%.2f, p=%.4f", t_kao, p_kao),
       ifelse(p_kao < 0.05, "Cointegrated", "No cointegration")),
  list("CRE/Mundlak (Hausman alt.)",
       sprintf("F=%.2f, p=%.4f", F_cre, p_cre),
       ifelse(p_cre < 0.05, "FE required", "RE sufficient")),
  list("BG serial correlation",
       sprintf("LM=%.2f, p=%.4f", bg_res$statistic, bg_res$p.value),
       ifelse(bg_res$p.value < 0.05,
              "Serial corr → cluster SE", "No serial corr")),
  list("BP LM panel effects",
       sprintf("chi2=%.0f, p=%.4f", LM_bp, p_bp),
       ifelse(p_bp < 0.05, "Panel effects confirmed", "No panel effects")),
  list("RESET functional form",
       sprintf("F=%.2f, p=%.4f", rst$statistic, rst$p.value),
       ifelse(rst$p.value < 0.05, "lgdp2 justified", "Linear form ok")),
  list("Strict exogeneity — acft",
       sprintf("t=%.3f, p=%.4f",
               ct_a["acft_lead_c","t value"],
               ct_a["acft_lead_c","Pr(>|t|)"]),
       ifelse(ct_a["acft_lead_c","Pr(>|t|)"] >= 0.05,
              "No violation", "VIOLATION")),
  list("Strict exogeneity — ae",
       sprintf("t=%.3f, p=%.4f",
               ct_e["ae_lead_c","t value"],
               ct_e["ae_lead_c","Pr(>|t|)"]),
       ifelse(ct_e["ae_lead_c","Pr(>|t|)"] >= 0.05,
              "No violation", "VIOLATION")),
  list("Interaction Wald (joint)",
       sprintf("F=%.2f, p=%.4f", F_wald, p_wald),
       ifelse(p_wald < 0.05, "Interaction confirmed", "Not significant"))
)

for (r in rows) {
  cat(sprintf("  %-38s %-18s %s\n", r[[1]], r[[2]], r[[3]]))
}

cat("\n=== SCRIPT 03 COMPLETE ===\n")
