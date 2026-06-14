# SSA Female Labor Force Participation — Panel Data Analysis

Replication code for the panel data analysis of energy access and female labor force participation in Sub-Saharan Africa.

## Project Structure

```
├── data/
│   └── data_ssa_final.xlsx            # Raw dataset (48 SSA countries, 2000–2023)
├── R/
│   ├── 01_descriptive.R      # Descriptive statistics
│   ├── 02_regression.R       # Regression results (OLS + FE + FE-Lag)
│   └── 03_diagnostics.R      # Diagnostic tests
├── README.md
```

## Data

- **Source:** World Bank WDI, International Country Risk Guide (ICRG)
- **Coverage:** 47 SSA countries × 24 years (2000–2023) after dropping Seychelles
- **Dependent variable:** `flfp` — Female labor force participation rate (% of female population 15+)
- **Key variables:** `acft` (clean cooking fuels, %), `ae` (electricity access, %)
- **Controls:** `gdp_pc`, `fertility`, `fdi`, `poptotl`, `urb_pop_grwth`
- **Governance index:** `country_risk` — simple mean of `political stability`, `effectiveness`, `rule of law`, `voice and acc` (Worldwide Governance Indicators)
- **Robustness only:** `emp_agr`, `emp_ind`, `emp_serv`

## Setup

### Required R Packages

```r
install.packages(c(
  "readxl",    # read xlsx
  "dplyr",     # data manipulation
  "tidyr",     # fill / pivot
  "zoo",       # na.approx interpolation
  "plm",       # panel data models
  "lmtest",    # coeftest, bgtest, resettest
  "sandwich",  # vcovCL cluster-robust SE
  "car",       # linearHypothesis (Wald test)
  "moments",   # skewness
  "tseries"    # adf.test
))
```

### How to Run

Place `data_ssa_final.xlsx` in the `data/` folder, then run scripts in order:

```r
source("R/01_descriptive.R")
source("R/02_regression.R")
source("R/03_diagnostics.R")
```

## Model Specification

$$flfp_{it} = \beta_1 \widetilde{acft}_{i,t-1} + \beta_2 \widetilde{ae}_{i,t-1} + \beta_3 (\widetilde{acft} \times \widetilde{ae})_{i,t-1} + \beta_4 lgdp_{it} + \beta_5 lgdp_{it}^2 + \gamma X_{it} + \eta_i + \delta_t + u_{it}$$

where `~` denotes mean-centering. Estimated by two-way fixed effects with cluster-robust standard errors (Arellano 1987).

## Key Decisions (Wooldridge 2020)

| Decision | Method | Reference |
|---|---|---|
| Log transforms | gdp_pc, poptotl | Ch.6, p.182 |
| Quadratic gdp | RESET + t-test + turning point | Ch.6, p.187–189; Ch.9, p.296 |
| Interaction acft×ae | Joint Wald F-test | Ch.6, p.192–193 |
| FE over RE | CRE/Mundlak test | Ch.14, p.473–474 |
| Lag (t-1) | BG test + strict exogeneity | Ch.10, p.341; Ch.14, p.464 |
| Cluster-robust SE | BG serial correlation | Ch.13 App., p.460 |
| Mean-centering | APE interpretation | Ch.6, p.191 |
