# Statistical Inference for Stochastic Differential Equations

### Methods, Simulation Studies, and Application to the Athens Stock Exchange

R code and data for the MSc thesis of **Angeliki Moschopoulou**
MSc in Statistics, Actuarial & Financial Mathematics, University of the Aegean
Supervisor: Prof. Evangelia Kalligiannaki · Defence: 9 July 2026

---

## Overview

Diffusion processes live in continuous time, but data arrive at discrete times. This thesis asks how the parameters of a stochastic differential equation (SDE) can be estimated from discrete observations, and how reliable the estimators are at realistic sample sizes.

Three classical diffusions are studied. Each has a closed-form transition density, so the exact likelihood can serve as a benchmark for the approximate methods.

| Model | SDE | Transition density | Stationary / ergodic |
|---|---|---|---|
| Geometric Brownian Motion (GBM) | dXₜ = a Xₜ dt + σ Xₜ dWₜ | Log-normal | No |
| Ornstein–Uhlenbeck (OU, Vasicek) | dXₜ = κ(θ − Xₜ) dt + σ dWₜ | Gaussian | Yes (κ > 0) |
| Cox–Ingersoll–Ross (CIR) | dXₜ = κ(θ − Xₜ) dt + σ √Xₜ dWₜ | Scaled non-central χ² | Yes |

Three estimation methods are compared on every model:

1. **Exact maximum likelihood**, from the closed-form transition density.
2. **Euler–Maruyama pseudo-likelihood**, from a locally Gaussian approximation of each step.
3. **Generalised Method of Moments (GMM)**, from four exact conditional moment conditions and the two-step Hansen algorithm (Iacus 2008, Listing 3.11).

The thesis then applies the methods to five Athens Stock Exchange stocks: GBM estimation, model comparison with OU/CIR, an inverse-variance portfolio, VaR/ES, and backtesting.

---

## Repository structure

All scripts are in `StatInf BS, OU, CIR& applic stocks/`.

| Script | Thesis section | Produces |
|---|---|---|
| `1. simple process stoch inter.R` | §3.2 | Figure 3.1: simple adapted process (Itô integral construction) |
| `GBM .R` | §3.6.1 | Figures 3.2–3.8: GBM paths; effect of σ and a |
| `OU.R` | §3.6.2 | Figures 3.9–3.18: OU paths; effect of κ, θ, σ |
| `CIR.R` | §3.6.3 | Figures 3.19–3.32: CIR paths; effect of κ, θ, σ; Feller condition; stationary Gamma law |
| `GBM Exact Likelihood Inference.R` | §5.1.1 | Figures 5.1–5.6, Tables 5.1–5.4 |
| `OU Exact Lik Inference for GENERAL MODEL.R` | §5.1.2 | Figures 5.7–5.18, Tables 5.6–5.12 |
| `OU Exact Lik Inference for Special Cases.R` | §5.1.2.2 | Figures 5.19–5.24, Tables 5.13–5.16 (θ = 0; θ = 0, σ = 1) |
| `CIR Exact Likelihood Inference.R` | §5.1.3 | Figures 5.25–5.33, Tables 5.17–5.21 |
| `GBM Euler - Maruyama.R` | §5.2.1.1 | Figures 5.34–5.45, Tables 5.23–5.27 (plus a `yuima::qmle` cross-check) |
| `OU Euler- Maruyama.R` | §5.2.1.2 | Figures 5.46–5.66, Tables 5.29–5.37 (plus a `yuima::qmle` cross-check) |
| `CIR Euler-Maruyama.R` | §5.2.1.3 | Figures 5.67–5.84, Tables 5.39–5.52 |
| `GMM GBM.R` | §5.3.1.1 | Figures 5.85–5.86, Tables 5.53–5.55 |
| `GMM OU .R` | §5.3.1.2 | Figures 5.87–5.89, Tables 5.56–5.58 |
| `GMM CIR .R` | §5.3.1.3 | Figures 5.90–5.92, Tables 5.59–5.61 |
| `application Athens Stocks.R` | Ch. 7 | All of Chapter 7: descriptive analysis, GBM estimation, AIC/BIC, portfolio, VaR/ES, backtesting |
| `data/` | Ch. 7 | Daily closes and log returns (see below) |

---

## Simulation design

The benchmark parameters are the same across all methods:

| Model | True parameters | X₀ |
|---|---|---|
| GBM | a = 0.08 (and a = 2), σ = 0.25 | 1 |
| OU | κ = 2, θ = 1, σ = 0.5 | 0 |
| CIR | κ = 2, θ = 1, σ = 0.5 (Feller: 2κθ = 4 > σ² = 0.25) | 0.5 |

Each script uses two designs:

- **Sampling distribution.** M independent paths of length N with Δt = 1/N and T = 1. The output is a KDE against the asymptotic normal, plus bias, SE, RMSE and an empirical 95% CI.
- **Consistency.** One long path (T up to 300 for GBM, 500 for OU and CIR), re-estimated on growing sub-paths.

**Scenarios.** The scenario parameters (N, M, a, T) are set by hand at the top of each script. To reproduce every table, edit them and re-run:

| Scenario | N | Δt | M | Purpose |
|---|---|---|---|---|
| 1 | 250 | 1/250 | 500 | Dense sampling, large Monte Carlo |
| 2 | 10 | 1/10 | 500 | Sparse sampling: discretisation bias |
| 3 | 250 | 1/250 | 30 | Dense sampling, small Monte Carlo |
| 4 | 10 | 1/10 | 30 | Sparse sampling, small Monte Carlo |
| + | 50 | 1/50 | 500 | Intermediate case (OU Euler, Figures 5.58–5.60) |

For GBM Euler, scenarios 3–4 use a = 2, which makes the Euler bias visible.

---

## Empirical application (Chapter 7)

**Data.** Daily closing prices from 1 April 2020 to 1 April 2025: 1,245 observations and 1,244 log returns per series.

| File | Series |
|---|---|
| `finalHistoryClosesΟΤΕall.csv` | OTE |
| `finalHistoryClosesΔΕΗall.csv` | PPC (ΔΕΗ) |
| `finalHistoryClosesΕΛΒΕall.csv` | ELVE (ΕΛΒΕ) |
| `finalHistoryClosesΑΡΑΙΓall.csv` | Aegean Airlines (ΑΡΑΙΓ) |
| `finalHistoryClosesΜΠΕΛΑall.csv` | Jumbo (ΜΠΕΛΑ) |
| `Athens General Composite Historical Data.csv` | Athens General Composite (ΓΔ ΧΑ) |
| `FTSE_ATHEX Large Cap Historical Data.csv` | FTSE/Athex Large Cap |
| `FTSE_Athex Mid Cap Historical Data.csv` | FTSE/Athex Mid Cap |

The files are semicolon-separated, with decimal commas and dates in `dd/mm/yyyy`. Rows are ordered newest first; the script reverses them where chronological order is needed.

**Workflow** (Δt = 1/252):

1. **Descriptive analysis (§7.1).** Price and return paths, moments, histograms, Q–Q plots.
2. **GBM exact MLE (§7.2).** Closed-form estimators for the full period, plus sub-periods for Aegean and Jumbo split at 31/12/2022. Each fit is validated against a band of 500 simulated paths.
3. **Model comparison (§7.3).** GBM vs OU vs CIR by AIC/BIC for OTE, ELVE, Aegean P1 and Jumbo P1.
4. **Portfolio (§7.4).** Inverse-variance weights on €10,000,000, compared with three ATHEX indices.
5. **VaR and ES (§7.5).** Historical simulation vs parametric (GBM) at 95% and 99%, plus the diversification benefit.
6. **Backtesting (§7.6).** 250-day rolling window; Z-test, Kupiec LR<sub>uc</sub> and Christoffersen LR<sub>cc</sub>. The test functions of the `GAS` package are embedded in the script, because the package was archived from CRAN.

---

## Requirements

R ≥ 4.2 and the following packages:

```r
install.packages(c("sde", "stats4", "ggplot2", "yuima", "moments", "MASS", "readxl"))
```

`stats4` ships with base R. `yuima` is used only for the cross-checks in the GBM and OU Euler scripts.

---

## How to run

- **Chapters 3 and 5.** Each script is self-contained: open it, set the parameters at the top if needed, and run it top to bottom. Every simulation uses `set.seed(123)`.
- **Chapter 7.** Run `application Athens Stocks.R`. The script asks for each data file through `file.choose()`, in this order:
  1. OTE
  2. ΔΕΗ
  3. ΕΛΒΕ
  4. ΑΡΑΙΓ
  5. ΜΠΕΛΑ
  6. later, in §7.4: General Composite, Large Cap, Mid Cap

  Lines 9–11 install an archived version of `GAS`. They can be skipped, since the backtesting functions are already embedded in the script.

The longer simulations (M = 500, and the consistency runs up to T = 500) can take a long time, especially the CIR scripts.

---

## Main findings, as reported in the thesis

1. **Diffusion vs drift.** σ̂ converges quickly, at rate √N, in every model and under every method. The drift parameters (a, κ, θ) converge at rate √T and need long observation horizons.
2. **Euler vs exact.** With dense sampling (Δt = 1/250), Euler and exact MLE agree. With sparse sampling (Δt = 1/10), the Euler estimator converges to the wrong limit; for example, for GBM with a = 2, â → (e^{aΔ} − 1)/Δ ≈ 2.214.
3. **GMM.** GMM is valid but less efficient than exact MLE, even with exact conditional moments.
4. **ATHEX data.** Returns show fat tails and volatility clustering. Parametric (Gaussian) VaR fails for ELVE at 99%: 28 violations against 9.94 expected. Historical simulation captures the tails better.
5. **Portfolio.** The inverse-variance portfolio returned less than all three indices over the period, without a meaningful reduction in volatility.

---

## Known issues found after submission

A later review of the code found four issues. They affect some of the results above. The code in this repository reproduces the thesis **as submitted**.

1. **Parameter order in the exact likelihood (OU and CIR scripts, §5.1.2, §5.1.3, and the "Exact" columns of §5.2).** `sde::dcOU` and `dcCIR` use the parameterisation θ = (κθ, κ, σ), but the likelihood functions pass `c(kappa, theta, sigma)`. As a result, the reported "κ̂" estimates κθ and the reported "θ̂" estimates κ. Read correctly, θ̂ ≈ 1.01 (OU) and ≈ 1.00 (CIR) at T = 500. The "θ̂ fails to converge / κ–θ flat ridge" finding is therefore an artefact. The fix is `theta = c(kappa * theta, kappa, sigma)`, as already used in `fit_OU()`/`fit_CIR()` in the application script.
2. **AIC/BIC scale (Table 7.7).** The GBM log-likelihood is computed on log returns, while OU/CIR are computed on price levels. To compare them on the same scale, the GBM likelihood needs the Jacobian term −Σ log Xₜ. With this correction, OU has the lower AIC in all four cases (e.g. OTE: GBM −140.78 vs OU −156.07).
3. **Asymptotic variance V(κ, σ) for θ = 0 (`OU Exact Lik Inference for Special Cases.R`).** The term 4κΔ(e^{2κΔ} − 1) in V₂₂ should carry a minus sign. With the minus sign, SD(σ̂) ≈ 0.0225, which matches the simulation.
4. **CIR conditional variance in GMM (`GMM CIR .R`).** The second term should be θσ²(1 − e^{−κΔ})²/(2κ) (Iacus 2008, eq. 1.50).

---

## References

- Iacus, S. M. (2008). *Simulation and Inference for Stochastic Differential Equations: With R Examples*. Springer.
- Iacus, S. M., & Yoshida, N. (2018). *Simulation and Inference for Stochastic Processes with YUIMA*. Springer.
- Pavliotis, G. A. (2014). *Stochastic Processes and Applications*. Springer.
- Fuchs, C. (2013). *Inference for Diffusion Processes*. Springer.
- Craigmile, P., Herbei, R., Liu, G., & Schneider, G. (2023). Statistical inference for stochastic differential equations. *WIREs Computational Statistics*, 15(2), e1585.
- Christoffersen, P. F. (2012). *Elements of Financial Risk Management* (2nd ed.). Academic Press.
- Zhang, Y., & Nadarajah, S. (2018). A review of backtesting for value at risk. *Communications in Statistics – Theory and Methods*.
- Χαλιδιάς, Ν. (2021). *Εφαρμοσμένα Μαθηματικά για Οικονομολόγους και Μηχανικούς*. Broken Hill Publishers.

---

## Author

**Angeliki Moschopoulou**, MSc Statistics, Actuarial & Financial Mathematics, University of the Aegean
