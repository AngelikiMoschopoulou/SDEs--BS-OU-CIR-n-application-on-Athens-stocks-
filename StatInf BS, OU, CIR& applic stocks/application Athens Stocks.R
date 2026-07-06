#install.packages("readxl")
library("readxl")
library(moments)
library(ggplot2)
library(MASS) 
library(sde)
library(stats4)

install.packages("remotes")
remotes::install_version("GAS", version = "0.3.4.1", repos = "https://cran.r-project.org")
library(GAS)
#########'*-----------DATA INPUT*---

#'*OTE*
path <- file.choose()
ote_raw <- read.csv2(path, header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
head(ote_raw, 10)
tail(ote_raw, 10)

#'*ΔΕΗ*
path1 <- file.choose()
dei_raw <- read.csv2(path1, header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
head(dei_raw, 10)
tail(dei_raw, 10)

#'*ΕΛΒΕ*
path2 <- file.choose()
elbe_raw <- read.csv2(path2, header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
head(elbe_raw, 10)
tail(elbe_raw, 10)

#'*AEGEAN AIRLINES*
path3 <- file.choose()
aegean_raw <- read.csv2(path3, header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
head(aegean_raw, 10)
tail(aegean_raw, 10)

#'*JUMBO*
path4 <- file.choose()
jumbo_raw <- read.csv2(path4, header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
head(jumbo_raw, 10)
tail(jumbo_raw, 10)

#########'*-----------CHECK DATES*---
ote_raw$Date <- as.Date(ote_raw$Date, format = "%d/%m/%Y")
dei_raw$Date <- as.Date(dei_raw$Date, format = "%d/%m/%Y")
elbe_raw$Date <- as.Date(elbe_raw$Date, format = "%d/%m/%Y")
aegean_raw$Date <- as.Date(aegean_raw$Date, format = "%d/%m/%Y")
jumbo_raw$Date <- as.Date(jumbo_raw$Date, format = "%d/%m/%Y")

range(ote_raw$Date); length(ote_raw$Date)
range(dei_raw$Date); length(dei_raw$Date)
range(elbe_raw$Date); length(elbe_raw$Date)
range(aegean_raw$Date); length(aegean_raw$Date)
range(jumbo_raw$Date); length(jumbo_raw$Date)

#########'*-----------PRICE TRAJECTORIES*---
ote_raw$Price <- as.numeric(gsub(",", ".", ote_raw$Price))
dei_raw$Price <- as.numeric(gsub(",", ".", dei_raw$Price))
elbe_raw$Price <- as.numeric(gsub(",", ".", elbe_raw$Price))
aegean_raw$Price <- as.numeric(gsub(",", ".", aegean_raw$Price))
jumbo_raw$Price <- as.numeric(gsub(",", ".", jumbo_raw$Price))

ggplot(ote_raw, aes(x = Date, y = Price)) +
  geom_line(color = "steelblue") +
  labs(title = "OTE Closing Price", x = "Date", y = "Price (€)") +
  theme_minimal()

ggplot(dei_raw, aes(x = Date, y = Price)) +
  geom_line(color = "firebrick") +
  labs(title = "PPC Closing Price", x = "Date", y = "Price (€)") +
  theme_minimal()

ggplot(elbe_raw, aes(x = Date, y = Price)) +
  geom_line(color = "darkorchid3") +
  labs(title = "ELVE Closing Price", x = "Date", y = "Price (€)") +
  theme_minimal()

ggplot(aegean_raw, aes(x = Date, y = Price)) +
  geom_line(color = "deepskyblue") +
  labs(title = "Aegean Airlines Closing Price", x = "Date", y = "Price (€)") +
  theme_minimal()

ggplot(jumbo_raw, aes(x = Date, y = Price)) +
  geom_line(color = "limegreen") +
  labs(title = "Jumbo Closing Price", x = "Date", y = "Price (€)") +
  theme_minimal()

#########'*-----------DAILY LOG RETURNS*---
OTE <- as.numeric(gsub(",", ".", ote_raw$Log.return))
DEH <- as.numeric(gsub(",", ".", dei_raw$Log.returns))
ELBE <- as.numeric(gsub(",", ".", elbe_raw$Log.returns))
AEGEAN_airlines <- as.numeric(gsub(",", ".", aegean_raw$Log.Returns))
JUMBO <- as.numeric(gsub(",", ".", jumbo_raw$Log.return))

#########'*-----------LOG RETURN TRAJECTORIES*---
ote_ret_df <- data.frame(Date = ote_raw$Date[-nrow(ote_raw)], Return = na.omit(OTE))
dei_ret_df <- data.frame(Date = dei_raw$Date[-nrow(dei_raw)], Return = na.omit(DEH))
elbe_ret_df <- data.frame(Date = elbe_raw$Date[-nrow(elbe_raw)], Return = na.omit(ELBE))
aegean_ret_df <- data.frame(Date = aegean_raw$Date[-nrow(aegean_raw)], Return = na.omit(AEGEAN_airlines))
jumbo_ret_df <- data.frame(Date = jumbo_raw$Date[-nrow(jumbo_raw)], Return = na.omit(JUMBO))

ggplot(ote_ret_df, aes(x = Date, y = Return)) +
  geom_line(color = "steelblue", linewidth = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  labs(title = "OTE Daily Log Returns", x = "Date", y = "Log Return") +
  theme_minimal()

ggplot(dei_ret_df, aes(x = Date, y = Return)) +
  geom_line(color = "firebrick", linewidth = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  labs(title = "PPC Daily Log Returns", x = "Date", y = "Log Return") +
  theme_minimal()

ggplot(elbe_ret_df, aes(x = Date, y = Return)) +
  geom_line(color = "darkorchid3", linewidth = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  labs(title = "ELVE Daily Log Returns", x = "Date", y = "Log Return") +
  theme_minimal()

ggplot(aegean_ret_df, aes(x = Date, y = Return)) +
  geom_line(color = "deepskyblue", linewidth = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  labs(title = "Aegean Airlines Daily Log Returns", x = "Date", y = "Log Return") +
  theme_minimal()

ggplot(jumbo_ret_df, aes(x = Date, y = Return)) +
  geom_line(color = "limegreen", linewidth = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  labs(title = "Jumbo Daily Log Returns", x = "Date", y = "Log Return") +
  theme_minimal()

#########'*-----------DESCRIPTIVE STATISTICS*---

#'*OTE*
summary(OTE)
ote_raw[order(OTE, na.last = NA), ][1:5, ]
ote_raw[order(-OTE, na.last = NA), ][1:5, ]
ote_mean <- mean(OTE, na.rm = TRUE)
ote_sd <- sd(OTE, na.rm = TRUE)
ote_var <- var(OTE, na.rm = TRUE)
ote_IQR <- IQR(OTE, na.rm = TRUE)
ote_range_value <- diff(range(OTE, na.rm = TRUE))
ote_skew <- skewness(OTE, na.rm = TRUE)
ote_kurt <- kurtosis(OTE, na.rm = TRUE)
ote_mean; ote_sd; ote_var; ote_IQR; ote_range_value; ote_skew; ote_kurt

#'*ΔΕΗ*
summary(DEH)
dei_raw[order(DEH, na.last = NA), ][1:5, ]
dei_raw[order(-DEH, na.last = NA), ][1:5, ]
dei_mean <- mean(DEH, na.rm = TRUE)
dei_sd <- sd(DEH, na.rm = TRUE)
dei_var <- var(DEH, na.rm = TRUE)
dei_IQR <- IQR(DEH, na.rm = TRUE)
dei_range_value <- diff(range(DEH, na.rm = TRUE))
dei_skew <- skewness(DEH, na.rm = TRUE)
dei_kurt <- kurtosis(DEH, na.rm = TRUE)
dei_mean; dei_sd; dei_var; dei_IQR; dei_range_value; dei_skew; dei_kurt

#'*ΕΛΒΕ*
summary(ELBE)
elbe_raw[order(ELBE, na.last = NA), ][1:5, ]
elbe_raw[order(-ELBE, na.last = NA), ][1:5, ]
elbe_mean <- mean(ELBE, na.rm = TRUE)
elbe_sd <- sd(ELBE, na.rm = TRUE)
elbe_var <- var(ELBE, na.rm = TRUE)
elbe_IQR <- IQR(ELBE, na.rm = TRUE)
elbe_range_value <- diff(range(ELBE, na.rm = TRUE))
elbe_skew <- skewness(ELBE, na.rm = TRUE)
elbe_kurt <- kurtosis(ELBE, na.rm = TRUE)
elbe_mean; elbe_sd; elbe_var; elbe_IQR; elbe_range_value; elbe_skew; elbe_kurt

#'*AEGEAN AIRLINES*
summary(AEGEAN_airlines)
aegean_raw[order(AEGEAN_airlines, na.last = NA), ][1:5, ]
aegean_raw[order(-AEGEAN_airlines, na.last = NA), ][1:5, ]
aegean_mean <- mean(AEGEAN_airlines, na.rm = TRUE)
aegean_sd <- sd(AEGEAN_airlines, na.rm = TRUE)
aegean_var <- var(AEGEAN_airlines, na.rm = TRUE)
aegean_IQR <- IQR(AEGEAN_airlines, na.rm = TRUE)
aegean_range_value <- diff(range(AEGEAN_airlines, na.rm = TRUE))
aegean_skew <- skewness(AEGEAN_airlines, na.rm = TRUE)
aegean_kurt <- kurtosis(AEGEAN_airlines, na.rm = TRUE)
aegean_mean; aegean_sd; aegean_var; aegean_IQR; aegean_range_value; aegean_skew; aegean_kurt

#'*JUMBO*
summary(JUMBO)
jumbo_raw[order(JUMBO, na.last = NA), ][1:5, ]
jumbo_raw[order(-JUMBO, na.last = NA), ][1:5, ]
jumbo_mean  <- mean(JUMBO, na.rm = TRUE)
jumbo_sd <- sd(JUMBO, na.rm = TRUE)
jumbo_var <- var(JUMBO, na.rm = TRUE)
jumbo_IQR <- IQR(JUMBO, na.rm = TRUE)
jumbo_range_value <- diff(range(JUMBO, na.rm = TRUE))
jumbo_skew <- skewness(JUMBO, na.rm = TRUE)
jumbo_kurt <- kurtosis(JUMBO, na.rm = TRUE)
jumbo_mean; jumbo_sd; jumbo_var; jumbo_IQR; jumbo_range_value; jumbo_skew; jumbo_kurt

#########'*-----------na.omit BEFORE PLOTS*---
OTE <- na.omit(OTE)
DEH <- na.omit(DEH)
ELBE <- na.omit(ELBE)
AEGEAN_airlines <- na.omit(AEGEAN_airlines)
JUMBO <- na.omit(JUMBO)

#########'*-----------HISTOGRAMS WITH NORMAL DENSITY*---
hist(OTE, breaks = 100, probability = TRUE,
     main = "Histogram of OTE Returns", xlab = "Return",
     col = "lightgray", border = "white")
curve(dnorm(x, ote_mean, ote_sd), col = "deeppink2", lwd = 2, add = TRUE)
lines(density(OTE), col = "blue2", lwd = 2, lty = 2)
legend("topright", legend = c("Normal distribution", "Kernel density"),
       col = c("deeppink2", "blue2"), lwd = 2, lty = c(1, 2))

hist(DEH, breaks = 100, probability = TRUE,
     main = "Histogram of PPC Returns", xlab = "Return",
     col = "lightgray", border = "white")
curve(dnorm(x, dei_mean, dei_sd), col = "deeppink2", lwd = 2, add = TRUE)
lines(density(DEH), col = "blue2", lwd = 2, lty = 2)
legend("topright", legend = c("Normal distribution", "Kernel density"),
       col = c("deeppink2", "blue2"), lwd = 2, lty = c(1, 2))

hist(ELBE, breaks = 100, probability = TRUE,
     main = "Histogram of ELVE Returns", xlab = "Return",
     col = "lightgray", border = "white")
curve(dnorm(x, elbe_mean, elbe_sd), col = "deeppink2", lwd = 2, add = TRUE)
lines(density(ELBE), col = "blue2", lwd = 2, lty = 2)
legend("topright", legend = c("Normal distribution", "Kernel density"),
       col = c("deeppink2", "blue2"), lwd = 2, lty = c(1, 2))

hist(AEGEAN_airlines, breaks = 100, probability = TRUE,
     main = "Histogram of Aegean Airlines Returns", xlab = "Return",
     col = "lightgray", border = "white")
curve(dnorm(x, aegean_mean, aegean_sd), col = "deeppink2", lwd = 2, add = TRUE)
lines(density(AEGEAN_airlines), col = "blue2", lwd = 2, lty = 2)
legend("topright", legend = c("Normal distribution", "Kernel density"),
       col = c("deeppink2", "blue2"), lwd = 2, lty = c(1, 2))

hist(JUMBO, breaks = 100, probability = TRUE,
     main = "Histogram of Jumbo Returns", xlab = "Return",
     col = "lightgray", border = "white")
curve(dnorm(x, jumbo_mean, jumbo_sd), col = "deeppink2", lwd = 2, add = TRUE)
lines(density(JUMBO), col = "blue2", lwd = 2, lty = 2)
legend("topright", legend = c("Normal distribution", "Kernel density"),
       col = c("deeppink2", "blue2"), lwd = 2, lty = c(1, 2))

#########'*-----------Q-Q PLOTS*---
qqnorm(OTE, main = "Q-Q Plot OTE"); qqline(OTE, col = "orangered1")
qqnorm(DEH, main = "Q-Q Plot PPC");  qqline(DEH, col = "maroon1")
qqnorm(ELBE, main = "Q-Q Plot ELVE"); qqline(ELBE, col = "darkorchid3")
qqnorm(AEGEAN_airlines, main = "Q-Q Plot Aegean Airlines"); qqline(AEGEAN_airlines, col = "deepskyblue")
qqnorm(JUMBO, main = "Q-Q Plot Jumbo"); qqline(JUMBO, col = "limegreen")

#########'*------------------------------------------------------*
#########'*---------- SECTION 7.2: GBM EXACT MLE----------*---
#########'*------------------------------------------------*---
#########'*------------------------------------------------------*


#########'*-----------TRADING DAYS CHECK*---
trading_days_per_year <- table(format(ote_raw$Date, "%Y"))
cat("Trading days per calendar year (Athens Stock Exchange):\n")
print(trading_days_per_year)
cat("\nConvention: Delta = 1/252 (Iacus and Yoshida 2018, §2.5)\n")
cat("Full-year counts 2021-2024: 248-250 days — consistent with convention\n\n")

Delta <- 1/252

#########'*-----------GBM PLUG-IN ESTIMATOR FUNCTION*---
# Iacus and Yoshida (2018), §2.5 — Section 5.1.1 of thesis
# alpha_hat = mean(R)/Delta
# sigma_hat = sqrt(var(R)/Delta)
# mu_hat = alpha_hat + 0.5*sigma_hat^2
# SE(alpha) = sigma_hat/sqrt(T)  [Fisher information, §5.1.1]
# SE(sigma) = sigma_hat/sqrt(2*N)

gbm_estimate <- function(R, Delta) {
  R <- na.omit(as.numeric(R))
  N <- length(R)
  T <- N * Delta
  alpha_hat <- mean(R) / Delta
  sigma_hat <- sqrt(var(R) / Delta)
  mu_hat <- alpha_hat + 0.5 * sigma_hat^2
  se_alpha <- sigma_hat / sqrt(T)
  se_sigma <- sigma_hat / sqrt(2 * N)
  list(N = N, T = round(T, 4),
       mu_hat = round(mu_hat, 5),
       alpha_hat = round(alpha_hat, 5),
       sigma_hat = round(sigma_hat, 5),
       se_alpha = round(se_alpha, 5),
       se_sigma = round(se_sigma, 5))
}

#########'*-----------FULL PERIOD ESTIMATES — ALL STOCKS*---
est_OTE <- gbm_estimate(OTE, Delta)
est_DEH <- gbm_estimate(DEH, Delta)
est_ELBE <- gbm_estimate(ELBE, Delta)
est_AEGEAN <- gbm_estimate(AEGEAN_airlines, Delta)
est_JUMBO <- gbm_estimate(JUMBO, Delta)

results_full <- data.frame(
  Stock = c("OTE","DEH","ELBE","AEGEAN","JUMBO"),
  mu_hat = c(est_OTE$mu_hat, est_DEH$mu_hat,    
                est_ELBE$mu_hat, est_AEGEAN$mu_hat, est_JUMBO$mu_hat),
  alpha_hat = c(est_OTE$alpha_hat, est_DEH$alpha_hat,  
                est_ELBE$alpha_hat, est_AEGEAN$alpha_hat, est_JUMBO$alpha_hat),
  sigma_hat = c(est_OTE$sigma_hat, est_DEH$sigma_hat,  
                est_ELBE$sigma_hat, est_AEGEAN$sigma_hat, est_JUMBO$sigma_hat),
  SE_alpha = c(est_OTE$se_alpha, est_DEH$se_alpha,   
                est_ELBE$se_alpha, est_AEGEAN$se_alpha, est_JUMBO$se_alpha),
  SE_sigma = c(est_OTE$se_sigma, est_DEH$se_sigma,   
                est_ELBE$se_sigma, est_AEGEAN$se_sigma, est_JUMBO$se_sigma),
  N = c(est_OTE$N,est_DEH$N, est_ELBE$N, est_AEGEAN$N,est_JUMBO$N),
  T_years = c(est_OTE$T, est_DEH$T,est_ELBE$T, est_AEGEAN$T, est_JUMBO$T)
)

cat(" GBM Exact MLE: Full Period (Apr 2020 - Apr 2025)\n")
print(results_full, digits = 5, row.names = FALSE)

#########'*-----------SUB-PERIOD SPLIT: AEGEAN & JUMBO*---
# Structural break observed ~early 2023 (Section 7.1)

aegean_raw$LR <- as.numeric(gsub(",", ".", aegean_raw$Log.Returns))
aegean_p1_raw <- aegean_raw[aegean_raw$Date <= as.Date("2022-12-31"), ]
aegean_p1_raw <- aegean_p1_raw[order(aegean_p1_raw$Date), ]
aegean_p2_raw <- aegean_raw[aegean_raw$Date >= as.Date("2023-01-01"), ]
aegean_p2_raw <- aegean_p2_raw[order(aegean_p2_raw$Date), ]

AEGEAN_p1 <- na.omit(aegean_p1_raw$LR)
AEGEAN_p2 <- na.omit(aegean_p2_raw$LR)

est_AEGEAN_p1 <- gbm_estimate(AEGEAN_p1, Delta)
est_AEGEAN_p2 <- gbm_estimate(AEGEAN_p2, Delta)

jumbo_raw$LR <- as.numeric(gsub(",", ".", jumbo_raw$Log.return))
jumbo_p1_raw <- jumbo_raw[jumbo_raw$Date <= as.Date("2022-12-31"), ]
jumbo_p1_raw <- jumbo_p1_raw[order(jumbo_p1_raw$Date), ]
jumbo_p2_raw <- jumbo_raw[jumbo_raw$Date >= as.Date("2023-01-01"), ]
jumbo_p2_raw <- jumbo_p2_raw[order(jumbo_p2_raw$Date), ]

JUMBO_p1 <- na.omit(jumbo_p1_raw$LR)
JUMBO_p2 <- na.omit(jumbo_p2_raw$LR)

est_JUMBO_p1 <- gbm_estimate(JUMBO_p1, Delta)
est_JUMBO_p2 <- gbm_estimate(JUMBO_p2, Delta)

results_subperiods <- data.frame(
  Stock = c("AEGEAN","AEGEAN","JUMBO","JUMBO"),
  Period = c("Apr 2020 - Dec 2022","Jan 2023 - Apr 2025",
                "Apr 2020 - Dec 2022","Jan 2023 - Apr 2025"),
  mu_hat = c(est_AEGEAN_p1$mu_hat, est_AEGEAN_p2$mu_hat, est_JUMBO_p1$mu_hat, est_JUMBO_p2$mu_hat),
  alpha_hat = c(est_AEGEAN_p1$alpha_hat, est_AEGEAN_p2$alpha_hat, est_JUMBO_p1$alpha_hat, est_JUMBO_p2$alpha_hat),
  sigma_hat = c(est_AEGEAN_p1$sigma_hat, est_AEGEAN_p2$sigma_hat, est_JUMBO_p1$sigma_hat, est_JUMBO_p2$sigma_hat),
  SE_alpha = c(est_AEGEAN_p1$se_alpha, est_AEGEAN_p2$se_alpha, est_JUMBO_p1$se_alpha, est_JUMBO_p2$se_alpha),
  SE_sigma = c(est_AEGEAN_p1$se_sigma, est_AEGEAN_p2$se_sigma, est_JUMBO_p1$se_sigma, est_JUMBO_p2$se_sigma),
  N = c(est_AEGEAN_p1$N, est_AEGEAN_p2$N, est_JUMBO_p1$N, est_JUMBO_p2$N),
  T_years = c(est_AEGEAN_p1$T, est_AEGEAN_p2$T, est_JUMBO_p1$T, est_JUMBO_p2$T)
)

cat("\nGBM by Sub-period: Aegean Airlines & Jumbo\n")
print(results_subperiods, digits = 5, row.names = FALSE)


#########'*----------------------------------------------------------*---
#########'*---------- VISUAL VALIDATION (GBM): ALL STOCKS ----------*---
#########'*----------------------------------------------------------*---
# Simulate M GBM paths with estimated parameters
# Real trajectory vs 5th-95th percentile band

set.seed(123)
M_sim <- 500

sim_band_GBM <- function(mu, sigma, X0, N, Delta, M) {
  mat <- matrix(NA, nrow = N + 1, ncol = M)
  for (m in 1:M) {
    X <- sde.sim(model = "BS", theta = c(mu, sigma), X0 = X0, N = N, delta = Delta)
    mat[, m] <- as.numeric(X)
  }
  list(mean = rowMeans(mat),
       lower = apply(mat, 1, quantile, 0.05),
       upper = apply(mat, 1, quantile, 0.95))
}

plot_validation <- function(real_prices, band, dates_vec, title,
                            color_real = "black", model_label = "GBM") {
  ylim_range <- range(c(real_prices, band$lower, band$upper), na.rm = TRUE)
  plot(dates_vec, real_prices, type = "l", lwd = 2, col = color_real,
       ylim = ylim_range, main = title, font.main = 1,
       xlab = "Date", ylab = "Price (€)")
  polygon(c(dates_vec, rev(dates_vec)), c(band$upper, rev(band$lower)),
          col = adjustcolor("grey70", alpha.f = 0.4), border = NA)
  lines(dates_vec, band$mean, col = "darkred", lwd = 1.5, lty = 2)
  lines(dates_vec, real_prices, col = color_real, lwd = 2)
  legend("topleft",
         legend = c("Real price", paste(model_label, "mean path"),
                    paste(model_label, "5th-95th percentile")),
         col = c(color_real, "darkred", adjustcolor("grey70", alpha.f = 0.6)),
         lwd = c(2, 1.5, 8), lty = c(1, 2, 1), bty = "n")
}

#'*OTE*
N_ote <- nrow(ote_raw) - 1
band_ote <- sim_band_GBM(est_OTE$mu_hat, est_OTE$sigma_hat,
                         ote_raw$Price[nrow(ote_raw)], N_ote, Delta, M_sim)
plot_validation(rev(ote_raw$Price), band_ote, rev(ote_raw$Date),
                "OTE — Real vs GBM (Apr 2020 - Apr 2025)", "steelblue")

#'*DEH*
N_deh <- nrow(dei_raw) - 1
band_deh <- sim_band_GBM(est_DEH$mu_hat, est_DEH$sigma_hat,
                         dei_raw$Price[nrow(dei_raw)], N_deh, Delta, M_sim)
plot_validation(rev(dei_raw$Price), band_deh, rev(dei_raw$Date),
                "PPC (ΔΕΗ) — Real vs GBM (Apr 2020 - Apr 2025)", "firebrick")

#'*ELBE*
N_elbe <- nrow(elbe_raw) - 1
band_elbe <- sim_band_GBM(est_ELBE$mu_hat, est_ELBE$sigma_hat,
                          elbe_raw$Price[nrow(elbe_raw)], N_elbe, Delta, M_sim)
plot_validation(rev(elbe_raw$Price), band_elbe, rev(elbe_raw$Date),
                "ELVE (ΕΛΒΕ) — Real vs GBM (Apr 2020 - Apr 2025)", "darkorchid3")

#'*AEGEAN full*
N_aeg <- nrow(aegean_raw) - 1
band_aeg_full <- sim_band_GBM(est_AEGEAN$mu_hat, est_AEGEAN$sigma_hat,
                              aegean_raw$Price[nrow(aegean_raw)], N_aeg, Delta, M_sim)
plot_validation(rev(aegean_raw$Price), band_aeg_full, rev(aegean_raw$Date),
                "Aegean Airlines — Real vs GBM Full Period", "deepskyblue")

#'*AEGEAN Period 1*
N_aeg_p1 <- nrow(aegean_p1_raw) - 1
band_aeg_p1 <- sim_band_GBM(est_AEGEAN_p1$mu_hat, est_AEGEAN_p1$sigma_hat,
                            aegean_p1_raw$Price[1], N_aeg_p1, Delta, M_sim)
plot_validation(aegean_p1_raw$Price, band_aeg_p1, aegean_p1_raw$Date,
                "Aegean Airlines — Real vs GBM Period 1 (Apr 2020 - Dec 2022)", "deepskyblue")

#'*AEGEAN Period 2*
N_aeg_p2 <- nrow(aegean_p2_raw) - 1
band_aeg_p2 <- sim_band_GBM(est_AEGEAN_p2$mu_hat, est_AEGEAN_p2$sigma_hat,
                            aegean_p2_raw$Price[1], N_aeg_p2, Delta, M_sim)
plot_validation(aegean_p2_raw$Price, band_aeg_p2, aegean_p2_raw$Date,
                "Aegean Airlines — Real vs GBM Period 2 (Jan 2023 - Apr 2025)", "deepskyblue")

#'*JUMBO full*
N_jum <- nrow(jumbo_raw) - 1
band_jum_full <- sim_band_GBM(est_JUMBO$mu_hat, est_JUMBO$sigma_hat,
                              jumbo_raw$Price[nrow(jumbo_raw)], N_jum, Delta, M_sim)
plot_validation(rev(jumbo_raw$Price), band_jum_full, rev(jumbo_raw$Date),
                "Jumbo — Real vs GBM Full Period", "limegreen")

#'*JUMBO Period 1*
N_jum_p1 <- nrow(jumbo_p1_raw) - 1
band_jum_p1 <- sim_band_GBM(est_JUMBO_p1$mu_hat, est_JUMBO_p1$sigma_hat,
                            jumbo_p1_raw$Price[1], N_jum_p1, Delta, M_sim)
plot_validation(jumbo_p1_raw$Price, band_jum_p1, jumbo_p1_raw$Date,
                "Jumbo — Real vs GBM Period 1 (Apr 2020 - Dec 2022)", "limegreen")

#'*JUMBO Period 2*
N_jum_p2 <- nrow(jumbo_p2_raw) - 1
band_jum_p2 <- sim_band_GBM(est_JUMBO_p2$mu_hat, est_JUMBO_p2$sigma_hat,
                            jumbo_p2_raw$Price[1], N_jum_p2, Delta, M_sim)
plot_validation(jumbo_p2_raw$Price, band_jum_p2, jumbo_p2_raw$Date,
                "Jumbo — Real vs GBM Period 2 (Jan 2023 - Apr 2025)", "limegreen")


#########'*---- GBM RELIABILITY ASSESSMENT: ALL 9 CASES -------------*---
#########'*---- (objective check, complements visual validation) ---*---

#########'*-----------RELIABILITY METRIC FUNCTION*---
# RMSE/MAE: distance between real price and GBM mean path
# RMSE_pct: RMSE as % of mean real price — needed because stocks have
#           very different price scales (OTE ~13 vs Jumbo ~20), so raw
#           RMSE is not comparable across stocks
# Coverage_pct: % of days the real price falls within the simulated
#               5th-95th percentile band — checks if the band is well
#               calibrated, not just whether the mean path tracks well

compute_reliability_GBM <- function(real_prices, band) {  #every day 
  rmse <- sqrt(mean((real_prices - band$mean)^2))
  mae <- mean(abs(real_prices - band$mean))
  rmse_pct <- rmse / mean(real_prices) * 100
  coverage <- mean(real_prices >= band$lower & real_prices <= band$upper) * 100  #if price is in 5ο - 95ο quantile of simiulation
  list(RMSE = round(rmse, 4), RMSE_pct = round(rmse_pct, 2),
       MAE = round(mae, 4), Coverage_pct = round(coverage, 2))
}

#########'*-----------COMPUTE FOR ALL 9 CASES*---
# Reuses real price vectors and band objects already created in the
# "VISUAL VALIDATION (GBM): ALL STOCKS" block above — no re-simulation

rel_OTE <- compute_reliability_GBM(rev(ote_raw$Price), band_ote)
rel_DEH <- compute_reliability_GBM(rev(dei_raw$Price), band_deh)
rel_ELBE <- compute_reliability_GBM(rev(elbe_raw$Price), band_elbe)
rel_AEGEAN <- compute_reliability_GBM(rev(aegean_raw$Price), band_aeg_full)
rel_AEGEAN_p1 <- compute_reliability_GBM(aegean_p1_raw$Price, band_aeg_p1)
rel_AEGEAN_p2 <- compute_reliability_GBM(aegean_p2_raw$Price, band_aeg_p2)
rel_JUMBO <- compute_reliability_GBM(rev(jumbo_raw$Price), band_jum_full)
rel_JUMBO_p1 <- compute_reliability_GBM(jumbo_p1_raw$Price, band_jum_p1)
rel_JUMBO_p2 <- compute_reliability_GBM(jumbo_p2_raw$Price, band_jum_p2)

#########'*-----------RELIABILITY SUMMARY TABLE*---
reliability_table <- data.frame(
  Stock = c("OTE", "DEH", "ELBE",
            "AEGEAN (full)", "AEGEAN (P1)", "AEGEAN (P2)",
            "JUMBO (full)",  "JUMBO (P1)",  "JUMBO (P2)"),
  RMSE = c(rel_OTE$RMSE, rel_DEH$RMSE, rel_ELBE$RMSE,
           rel_AEGEAN$RMSE, rel_AEGEAN_p1$RMSE, rel_AEGEAN_p2$RMSE,
           rel_JUMBO$RMSE, rel_JUMBO_p1$RMSE, rel_JUMBO_p2$RMSE),
  RMSE_pct = c(rel_OTE$RMSE_pct, rel_DEH$RMSE_pct, rel_ELBE$RMSE_pct,
               rel_AEGEAN$RMSE_pct, rel_AEGEAN_p1$RMSE_pct, rel_AEGEAN_p2$RMSE_pct,
               rel_JUMBO$RMSE_pct, rel_JUMBO_p1$RMSE_pct, rel_JUMBO_p2$RMSE_pct),
  MAE = c(rel_OTE$MAE, rel_DEH$MAE, rel_ELBE$MAE,
          rel_AEGEAN$MAE, rel_AEGEAN_p1$MAE, rel_AEGEAN_p2$MAE,
          rel_JUMBO$MAE, rel_JUMBO_p1$MAE, rel_JUMBO_p2$MAE),
  Coverage_pct = c(rel_OTE$Coverage_pct, rel_DEH$Coverage_pct, rel_ELBE$Coverage_pct,
                   rel_AEGEAN$Coverage_pct, rel_AEGEAN_p1$Coverage_pct, rel_AEGEAN_p2$Coverage_pct,
                   rel_JUMBO$Coverage_pct, rel_JUMBO_p1$Coverage_pct, rel_JUMBO_p2$Coverage_pct)
)

cat("\nGBM Reliability Assessment: Real Price vs Simulated Mean Path\n")
print(reliability_table, digits = 4, row.names = FALSE)

#########'*----------------------------------------------------------*---
#########'*-- SECTION 7.3: MODEL COMPARISON (GBM vs OU vs CIR) -----*---
#########'*-- Using EXACT likelihoods (consistent with §5.1.1, ----*---
#########'*-- §5.1.2, §5.1.3) — Applied only where mean-reversion -*---
#########'*-- is a plausible hypothesis: OTE (full), ELVE (full), -*---
#########'*-- Aegean P1, Jumbo P1 (Section 7.2 observations) -----*---
#########'*----------------------------------------------------------*---

#########'*-----------EXPONENTIALLY RESCALED BESSEL FUNCTION*---
# Iacus (2008), pg. 120 — required for exact CIR transition density
expBes <- function(x, nu) {
  mu <- 4 * nu^2
  A1 <- 1
  A2 <- A1 * (mu - 1) / (1 * (8 * x))
  A3 <- A2 * (mu - 9) / (2 * (8 * x))
  A4 <- A3 * (mu - 25) / (3 * (8 * x))
  A5 <- A4 * (mu - 49) / (4 * (8 * x))
  A6 <- A5 * (mu - 81)  / (5 * (8 * x))
  A7 <- A6 * (mu - 121) / (6 * (8 * x))
  1 / sqrt(2 * pi * x) * (A1 - A2 + A3 - A4 + A5 - A6 + A7)
}

#########'*-----------EXACT CONDITIONAL DENSITY — CIR*---
# Iacus (2008), pg. 120 — Section 5.1.3 of thesis
dcCIR <- function(x, t, x0, theta, log = FALSE) {
  c <- 2 * theta[2] / ((1 - exp(-theta[2] * t)) * theta[3]^2)
  ncp <- 2 * c * x0 * exp(-theta[2] * t)
  df <- 4 * theta[1] / theta[3]^2
  u <- c * x0 * exp(-theta[2] * t)
  v <- c * x
  q <- 2 * theta[1] / theta[3]^2 - 1
  lik <- (log(c) - (u + v) + q/2 * log(v/u) +
            log(expBes(2 * sqrt(u * v), q)) + 2 * sqrt(u * v))
  if (!log) lik <- exp(lik)
  lik
}

#########'*-----------EXACT LOG-LIKELIHOOD: OU AND CIR*---

#'*OU exact log-likelihood via dcOU (Iacus 2008, §3.1.1 — Section 5.1.2)*
ll_OU <- function(X, kappa, theta, sigma, Delta) {
  n <- length(X)
  sum(dcOU(X[2:n], Delta, X[1:(n - 1)],
           theta = c(kappa, theta, sigma), log = TRUE))
}

#'*CIR exact log-likelihood via dcCIR (Iacus 2008, §3.1.3 — Section 5.1.3)*
ll_CIR <- function(X, kappa, theta, sigma, Delta) {
  n <- length(X)
  sum(dcCIR(x = X[2:n], t = Delta, x0 = X[1:(n - 1)],
            theta = c(kappa, theta, sigma), log = TRUE))
}

#########'*-----------AIC / BIC FUNCTION*---
# AIC (Iacus 2008, §4.1; Iacus and Yoshida 2018, §2.8)
# BIC (Fuchs 2013, §9.7)
compute_AIC_BIC <- function(loglik, n, k) {
  c(AIC = round(-2 * loglik + 2 * k, 2),
    BIC = round(-2 * loglik + log(n) * k, 2))
}

#########'*-----------EXACT MLE: OU AND CIR VIA mle()*---
# Consistent with §5.1.2 and §5.1.3: mle() + L-BFGS-B + dcOU/dcCIR

fit_OU <- function(X, Delta) {
  n <- length(X)
  X_ts <- ts(X, deltat = Delta)
  
  OU.lik.local <- function(kappa, theta, sigma) {
    -sum(dcOU(X_ts[2:n], Delta, X_ts[1:(n - 1)],
              theta = c(kappa * theta, kappa, sigma), log = TRUE))
  }
  
  theta0 <- mean(X)
  sigma0 <- sd(diff(X)) / sqrt(Delta)
  
  fit <- tryCatch(
    mle(OU.lik.local,
        start  = list(kappa = 1, theta = theta0, sigma = sigma0),
        method = "L-BFGS-B",
        lower  = c(kappa = 1e-4, theta = -Inf, sigma = 1e-4)),
    error = function(e) NULL)
  
  if (is.null(fit)) return(list(kappa = NA, theta = NA, sigma = NA, loglik = NA))
  
  list(kappa = coef(fit)["kappa"], theta = coef(fit)["theta"],
       sigma = coef(fit)["sigma"], loglik = as.numeric(logLik(fit)))
}

fit_CIR <- function(X, Delta) {
  n <- length(X)
  X_ts <- ts(X, deltat = Delta)
  
  CIR.lik.local <- function(kappa, theta, sigma) {
    -sum(dcCIR(x = X_ts[2:n], t = Delta, x0 = X_ts[1:(n - 1)],
               theta = c(kappa * theta, kappa, sigma), log = TRUE))
  }
  
  theta0 <- mean(X)
  sigma0 <- sd(diff(X)) / sqrt(mean(X) * Delta)
  
  fit <- tryCatch(
    mle(CIR.lik.local,
        start  = list(kappa = 1, theta = theta0, sigma = sigma0),
        method = "L-BFGS-B",
        lower  = c(kappa = 1e-4, theta = 1e-4, sigma = 1e-4)),  #Feller 
    error = function(e) NULL)
  
  if (is.null(fit)) return(list(kappa = NA, theta = NA, sigma = NA, loglik = NA))
  
  list(kappa = coef(fit)["kappa"], theta = coef(fit)["theta"],
       sigma = coef(fit)["sigma"], loglik = as.numeric(logLik(fit)))
}

#########'*-----------SIMULATION FUNCTIONS FOR OU/CIR VALIDATION*---
# sde.sim parametrization: theta = c(kappa*theta, kappa, sigma)

sim_band_OU <- function(kappa, theta, sigma, X0, N, Delta, M) {
  mat <- matrix(NA, nrow = N + 1, ncol = M)
  for (m in 1:M) {
    X <- sde.sim(model = "OU", theta = c(theta * kappa, kappa, sigma),
                 X0 = X0, N = N, delta = Delta)
    mat[, m] <- as.numeric(X)
  }
  list(mean = rowMeans(mat), lower = apply(mat, 1, quantile, 0.05),
       upper = apply(mat, 1, quantile, 0.95))
}

sim_band_CIR <- function(kappa, theta, sigma, X0, N, Delta, M) {
  mat <- matrix(NA, nrow = N + 1, ncol = M)
  for (m in 1:M) {
    X <- sde.sim(model = "CIR", theta = c(theta * kappa, kappa, sigma),
                 X0 = X0, N = N, delta = Delta)
    mat[, m] <- as.numeric(X)
  }
  list(mean = rowMeans(mat), lower = apply(mat, 1, quantile, 0.05),
       upper = apply(mat, 1, quantile, 0.95))
}

#########'*-----------COMPARISON + VALIDATION WRAPPER*---
compare_and_validate <- function(R, X, dates_vec, Delta, stock_name,
                                 models = c("GBM", "OU"), M = M_sim) {
  
  n_R <- length(R)
  n_X <- length(X) - 1
  results <- list()
  
  # --- GBM (exact, always run) ---
  e_gbm  <- gbm_estimate(R, Delta)
  ll_g   <- ll_GBM(R, e_gbm$mu_hat, e_gbm$sigma_hat, Delta)
  ab_g   <- compute_AIC_BIC(ll_g, n_R, k = 2)
  results$GBM <- ab_g
  
  band_g <- sim_band_GBM(e_gbm$mu_hat, e_gbm$sigma_hat, X[1], n_X, Delta, M)
  plot_validation(X, band_g, dates_vec,
                  paste0(stock_name, " — Real vs GBM"), "black", "GBM")
  
  # --- OU (exact MLE, if requested) ---
  if ("OU" %in% models) {
    e_ou <- fit_OU(X, Delta)
    if (!is.na(e_ou$loglik)) {
      ab_o <- compute_AIC_BIC(e_ou$loglik, n_X, k = 3)
      results$OU <- ab_o
      
      band_o <- sim_band_OU(e_ou$kappa, e_ou$theta, e_ou$sigma, X[1], n_X, Delta, M)
      plot_validation(X, band_o, dates_vec,
                      paste0(stock_name, " — Real vs OU"), "black", "OU")
    } else {
      results$OU <- c(AIC = NA, BIC = NA)
      cat("  OU fit failed for", stock_name, "\n")
    }
  }
  
  # --- CIR (exact MLE, if requested and prices > 0) ---
  if ("CIR" %in% models) {
    if (all(X > 0)) {
      e_cir <- fit_CIR(X, Delta)
      if (!is.na(e_cir$loglik)) {
        ab_c  <- compute_AIC_BIC(e_cir$loglik, n_X, k = 3)
        results$CIR <- ab_c
        
        band_c <- sim_band_CIR(e_cir$kappa, e_cir$theta, e_cir$sigma, X[1], n_X, Delta, M)
        plot_validation(X, band_c, dates_vec,
                        paste0(stock_name, " — Real vs CIR"), "black", "CIR")
      } else {
        results$CIR <- c(AIC = NA, BIC = NA)
        cat("  CIR fit failed for", stock_name, "\n")
      }
    } else {
      results$CIR <- c(AIC = NA, BIC = NA)
      cat("  CIR skipped for", stock_name, "— prices not strictly positive\n")
    }
  }
  
  # --- Summary table ---
  tbl <- data.frame(
    Model = names(results),
    AIC   = sapply(results, function(x) x["AIC"]),
    BIC   = sapply(results, function(x) x["BIC"])
  )
  cat("\n=== Model Comparison:", stock_name, "===\n")
  print(tbl, row.names = FALSE)
  best <- tbl$Model[which.min(tbl$AIC)]
  cat("  --> Best model (min AIC):", best, "\n")
  
  invisible(tbl)
}

#########'*-----------RUN: OTE (full period) — GBM + OU*---
cmp_OTE <- compare_and_validate(
  R = OTE, X = rev(ote_raw$Price), dates_vec = rev(ote_raw$Date),
  Delta = Delta, stock_name = "OTE", models = c("GBM", "OU"))

#########'*-----------RUN: ELVE (full period) — GBM + OU + CIR*---
cmp_ELBE <- compare_and_validate(
  R = ELBE, X = rev(elbe_raw$Price), dates_vec = rev(elbe_raw$Date),
  Delta = Delta, stock_name = "ELVE (ΕΛΒΕ)", models = c("GBM", "OU", "CIR"))

#########'*-----------RUN: AEGEAN Period 1 — GBM + OU + CIR*---
cmp_AEGEAN_p1 <- compare_and_validate(
  R = AEGEAN_p1, X = aegean_p1_raw$Price, dates_vec = aegean_p1_raw$Date,
  Delta = Delta, stock_name = "Aegean Airlines Period 1 (Apr 2020 - Dec 2022)",
  models = c("GBM", "OU", "CIR"))

#########'*-----------RUN: JUMBO Period 1 — GBM + OU*---
cmp_JUMBO_p1 <- compare_and_validate(
  R = JUMBO_p1, X = jumbo_p1_raw$Price, dates_vec = jumbo_p1_raw$Date,
  Delta = Delta, stock_name = "Jumbo Period 1 (Apr 2020 - Dec 2022)",
  models = c("GBM", "OU"))

#########'*---- ------ OU/CIR PARAMETER DIAGNOSTICS --*---
#########'*---- (numerical only — reuses fit_OU()/fit_CIR(), -------*---


e_ou_OTE        <- fit_OU(rev(ote_raw$Price), Delta)
e_ou_ELBE       <- fit_OU(rev(elbe_raw$Price), Delta)
e_cir_ELBE      <- fit_CIR(rev(elbe_raw$Price), Delta)
e_ou_AEGEAN_p1  <- fit_OU(aegean_p1_raw$Price, Delta)
e_cir_AEGEAN_p1 <- fit_CIR(aegean_p1_raw$Price, Delta)
e_ou_JUMBO_p1   <- fit_OU(jumbo_p1_raw$Price, Delta)

#########'*-----------IMPLIED STATIONARY SD*---
# OU:  SD = sigma / sqrt(2*kappa)               (Iacus 2008, eq. 3.3)
# CIR: SD = sqrt(theta*sigma^2 / (2*kappa))      (Iacus 2008, eq. 1.49-1.50, stationary case)
stationary_sd <- function(model, kappa, theta, sigma) {
  if (model == "OU")  return(sigma / sqrt(2 * kappa))
  if (model == "CIR") return(sqrt(theta * sigma^2 / (2 * kappa)))
  NA
}

#########'*-----------SUMMARY TABLE*---
rows <- list(
  list(Case = "OTE",       Model = "OU",  est = e_ou_OTE,        price = rev(ote_raw$Price)),
  list(Case = "ELVE",      Model = "OU",  est = e_ou_ELBE,       price = rev(elbe_raw$Price)),
  list(Case = "ELVE",      Model = "CIR", est = e_cir_ELBE,      price = rev(elbe_raw$Price)),
  list(Case = "AEGEAN P1", Model = "OU",  est = e_ou_AEGEAN_p1,  price = aegean_p1_raw$Price),
  list(Case = "AEGEAN P1", Model = "CIR", est = e_cir_AEGEAN_p1, price = aegean_p1_raw$Price),
  list(Case = "JUMBO P1",  Model = "OU",  est = e_ou_JUMBO_p1,   price = jumbo_p1_raw$Price)
)

ou_cir_estimates <- do.call(rbind, lapply(rows, function(r) {
  kappa <- unname(r$est$kappa); theta <- unname(r$est$theta); sigma <- unname(r$est$sigma)
  mean_price <- mean(r$price)
  data.frame(
    Case = r$Case, Model = r$Model,
    kappa_hat = round(kappa, 4),
    theta_hat = round(theta, 4),
    sigma_hat = round(sigma, 4),
    mean_price = round(mean_price, 2),
    theta_vs_mean_pct = round((theta - mean_price) / mean_price * 100, 1),
    stationary_SD = round(stationary_sd(r$Model, kappa, theta, sigma), 4)
  )
}))

cat("\nOU/CIR Parameter Estimates and Diagnostics\n")
print(ou_cir_estimates, row.names = FALSE)

#########'*----------------------------------------------------------*---
#########'*---------- SECTION 7.4: PORTFOLIO CONSTRUCTION ----------*---
#########'*----------------------------------------------------------*---

#########'*-----------INVESTMENT AMOUNT AND WEIGHTS*---
# Inverse-variance weighting: w_i proportional to 1/sigma_hat_i^2
# (risk-averse allocation, using GBM full-period sigma_hat estimates, Section 7.2)

my_money <- 10000000

# sigma_hat estimates from Section 7.2 (GBM full period)
sigma_ote    <- est_OTE$sigma_hat
sigma_dei    <- est_DEH$sigma_hat
sigma_elbe   <- est_ELBE$sigma_hat
sigma_aegean <- est_AEGEAN$sigma_hat
sigma_jumbo  <- est_JUMBO$sigma_hat

inv_var <- c(OTE = 1/sigma_ote^2, DEH = 1/sigma_dei^2, ELBE = 1/sigma_elbe^2,
             AEGEAN = 1/sigma_aegean^2, JUMBO = 1/sigma_jumbo^2)

weights <- inv_var / sum(inv_var)

cat("Inverse-variance portfolio weights (risk-averse allocation):\n")
print(round(weights, 4))
cat("Sum of weights:", sum(weights), "\n")

w1_ote    <- weights["OTE"]
w2_dei    <- weights["DEH"]
w3_elbe   <- weights["ELBE"]
w4_aegean <- weights["AEGEAN"]
w5_jumbo  <- weights["JUMBO"]

#'*Investment amount per stock*
investments_ote    <- my_money * w1_ote
investments_dei    <- my_money * w2_dei
investments_elbe   <- my_money * w3_elbe
investments_aegean <- my_money * w4_aegean
investments_jumbo  <- my_money * w5_jumbo

investment_table <- data.frame(
  Stock  = c("OTE","DEH","ELBE","AEGEAN","JUMBO"),
  Weight = round(c(w1_ote, w2_dei, w3_elbe, w4_aegean, w5_jumbo), 4),
  Investment_EUR = round(c(investments_ote, investments_dei, investments_elbe,
                           investments_aegean, investments_jumbo), 2)
)
cat("\nPortfolio allocation:\n")
print(investment_table, row.names = FALSE)

#########'*-----------PORTFOLIO RETURNS*---
# Christoffersen (2012, p. 8): weighted average of log returns
# (valid approximation at daily frequency, Section 6.5)

returns_matrix <- cbind(OTE, DEH, ELBE, AEGEAN_airlines, JUMBO)
weights_vec <- c(w1_ote, w2_dei, w3_elbe, w4_aegean, w5_jumbo)

portfolio_returns <- as.numeric(returns_matrix %*% weights_vec)

#########'*-----------PORTFOLIO DESCRIPTIVE STATISTICS*---

portfolio_mean  <- mean(portfolio_returns, na.rm = TRUE)
portfolio_sd    <- sd(portfolio_returns, na.rm = TRUE)
portfolio_var   <- var(portfolio_returns, na.rm = TRUE)
portfolio_IQR   <- IQR(portfolio_returns, na.rm = TRUE)
portfolio_range_value <- diff(range(portfolio_returns, na.rm = TRUE))
portfolio_skew  <- skewness(portfolio_returns, na.rm = TRUE)
portfolio_kurt  <- kurtosis(portfolio_returns, na.rm = TRUE)

portfolio_stats <- data.frame(
  Mean = round(portfolio_mean, 6),
  SD   = round(portfolio_sd, 6),
  Variance = round(portfolio_var, 8),
  IQR  = round(portfolio_IQR, 6),
  Range = round(portfolio_range_value, 6),
  Skewness = round(portfolio_skew, 4),
  Kurtosis = round(portfolio_kurt, 4)
)
cat("\nPortfolio descriptive statistics:\n")
print(portfolio_stats, row.names = FALSE)

#########'*-----------PORTFOLIO PLOTS*---

hist(portfolio_returns, breaks = 100, probability = TRUE,
     main = "Histogram of Portfolio Returns", xlab = "Return",
     col = "lightgray", border = "white")
curve(dnorm(x, portfolio_mean, portfolio_sd), col = "deeppink2", lwd = 2, add = TRUE)
lines(density(portfolio_returns), col = "blue2", lwd = 2, lty = 2)
legend("topright", legend = c("Normal distribution", "Kernel density"),
       col = c("deeppink2", "blue2"), lwd = 2, lty = c(1, 2))

qqnorm(portfolio_returns, main = "Q-Q Plot Portfolio Returns")
qqline(portfolio_returns, col = "orangered1")

#########'*-----------PORTFOLIO CUMULATIVE VALUE TRAJECTORY*---

portfolio_dates <- ote_raw$Date[-nrow(ote_raw)]  # log return dates (N-1)
portfolio_returns_chrono <- rev(portfolio_returns)
portfolio_dates_chrono   <- rev(portfolio_dates)
portfolio_cum_chrono     <- cumprod(1 + portfolio_returns_chrono) * my_money

portfolio_value_df <- data.frame(Date = portfolio_dates_chrono, Value = portfolio_cum_chrono)

ggplot(portfolio_value_df, aes(x = Date, y = Value)) +
  geom_line(color = "darkblue") +
  labs(title = "Portfolio Value Over Time", x = "Date", y = "Value (€)") +
  theme_minimal()



#########'*----  COMPARISON WITH 3 INDICES -----*---
#########'*---- GD (ΓΔ ΧΑ), FTSE Large Cap, FTSE Mid Cap -----------*---
#########'*----------------------------------------------------------*---


#########'*-----------LOAD 3 INDICES (GD, LARGE CAP, MID CAP)*---

#'*GD (ΓΔ ΧΑ)*
path5 <- file.choose()
gd_raw <- read.csv2(path5, header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
head(gd_raw, 10)
tail(gd_raw, 10)

#'*FTSE/Athex Large Cap*
path6 <- file.choose()
large_raw <- read.csv2(path6, header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
head(large_raw, 10)
tail(large_raw, 10)

#'*FTSE/Athex Mid Cap*
path7 <- file.choose()
mid_raw <- read.csv2(path7, header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
head(mid_raw, 10)
tail(mid_raw, 10)

#########'*-----------DATE CONVERSION + PRICE PARSING*---
gd_raw$Date    <- as.Date(gd_raw$Date,    format = "%d/%m/%Y")
large_raw$Date <- as.Date(large_raw$Date, format = "%d/%m/%Y")
mid_raw$Date   <- as.Date(mid_raw$Date,   format = "%d/%m/%Y")

gd_raw$Price    <- as.numeric(gsub(",", ".", gd_raw$Price))
large_raw$Price <- as.numeric(gsub(",", ".", large_raw$Price))
mid_raw$Price   <- as.numeric(gsub(",", ".", mid_raw$Price))

range(gd_raw$Date);    length(gd_raw$Date)
range(large_raw$Date); length(large_raw$Date)
range(mid_raw$Date);   length(mid_raw$Date)

#########'*-----------DATE ALIGNMENT CHECK: STOCKS VS ALL 3 INDICES*---
# Reference dates: ote_raw$Date (same source/period, Section 7.1)
length(ote_raw$Date) == length(gd_raw$Date)
length(ote_raw$Date) == length(large_raw$Date)
length(ote_raw$Date) == length(mid_raw$Date)

setdiff(ote_raw$Date, gd_raw$Date);    setdiff(gd_raw$Date, ote_raw$Date)
setdiff(ote_raw$Date, large_raw$Date); setdiff(large_raw$Date, ote_raw$Date)
setdiff(ote_raw$Date, mid_raw$Date);   setdiff(mid_raw$Date, ote_raw$Date)

#########'*-----------LOG RETURNS — 3 INDICES*---
GD    <- as.numeric(gsub(",", ".", gd_raw$Log.return))
LARGE <- as.numeric(gsub(",", ".", large_raw$Log.return))
MID   <- as.numeric(gsub(",", ".", mid_raw$Log.return))

#########'*-----------DESCRIPTIVE STATISTICS — 3 INDICES*---

#'*GD*
gd_mean <- mean(GD, na.rm = TRUE); gd_sd <- sd(GD, na.rm = TRUE)
gd_var  <- var(GD, na.rm = TRUE);  gd_IQR <- IQR(GD, na.rm = TRUE)
gd_range_value <- diff(range(GD, na.rm = TRUE))
gd_skew <- skewness(GD, na.rm = TRUE); gd_kurt <- kurtosis(GD, na.rm = TRUE)

#'*Large Cap*
large_mean <- mean(LARGE, na.rm = TRUE); large_sd <- sd(LARGE, na.rm = TRUE)
large_var  <- var(LARGE, na.rm = TRUE);  large_IQR <- IQR(LARGE, na.rm = TRUE)
large_range_value <- diff(range(LARGE, na.rm = TRUE))
large_skew <- skewness(LARGE, na.rm = TRUE); large_kurt <- kurtosis(LARGE, na.rm = TRUE)

#'*Mid Cap*
mid_mean <- mean(MID, na.rm = TRUE); mid_sd <- sd(MID, na.rm = TRUE)
mid_var  <- var(MID, na.rm = TRUE);  mid_IQR <- IQR(MID, na.rm = TRUE)
mid_range_value <- diff(range(MID, na.rm = TRUE))
mid_skew <- skewness(MID, na.rm = TRUE); mid_kurt <- kurtosis(MID, na.rm = TRUE)

#########'*-----------COMPARISON TABLE: PORTFOLIO VS 3 INDICES*---
comparison_stats <- data.frame(
  Series   = c("Portfolio", "GD (ΓΔ ΧΑ)", "FTSE Large Cap", "FTSE Mid Cap"),
  Mean     = round(c(portfolio_mean, gd_mean, large_mean, mid_mean), 6),
  SD       = round(c(portfolio_sd, gd_sd, large_sd, mid_sd), 6),
  Variance = round(c(portfolio_var, gd_var, large_var, mid_var), 8),
  Skewness = round(c(portfolio_skew, gd_skew, large_skew, mid_skew), 4),
  Kurtosis = round(c(portfolio_kurt, gd_kurt, large_kurt, mid_kurt), 4)
)
cat("\nPortfolio vs 3 Indices — Descriptive Statistics\n")
print(comparison_stats, row.names = FALSE)

#########'*-----------CORRELATION: PORTFOLIO VS EACH INDEX (DATE-MATCHED)*---
portfolio_ret_df <- data.frame(Date = portfolio_dates, Return = portfolio_returns)
gd_ret_df    <- data.frame(Date = gd_raw$Date[-nrow(gd_raw)],       Return = na.omit(GD))
large_ret_df <- data.frame(Date = large_raw$Date[-nrow(large_raw)], Return = na.omit(LARGE))
mid_ret_df   <- data.frame(Date = mid_raw$Date[-nrow(mid_raw)],     Return = na.omit(MID))

m_gd    <- merge(portfolio_ret_df, gd_ret_df,    by = "Date", suffixes = c("_Portfolio","_GD"))
m_large <- merge(portfolio_ret_df, large_ret_df, by = "Date", suffixes = c("_Portfolio","_Large"))
m_mid   <- merge(portfolio_ret_df, mid_ret_df,   by = "Date", suffixes = c("_Portfolio","_Mid"))

nrow(m_gd) == length(portfolio_returns)
nrow(m_large) == length(portfolio_returns)
nrow(m_mid) == length(portfolio_returns)

cor_portfolio_gd    <- cor(m_gd$Return_Portfolio,    m_gd$Return_GD)
cor_portfolio_large <- cor(m_large$Return_Portfolio, m_large$Return_Large)
cor_portfolio_mid   <- cor(m_mid$Return_Portfolio,   m_mid$Return_Mid)

correlation_table <- data.frame(
  Index = c("GD (ΓΔ ΧΑ)", "FTSE Large Cap", "FTSE Mid Cap"),
  Correlation_with_Portfolio = round(c(cor_portfolio_gd, cor_portfolio_large, cor_portfolio_mid), 4)
)
cat("\nCorrelation: Portfolio vs each Index\n")
print(correlation_table, row.names = FALSE)

#########'*-----------CUMULATIVE VALUE — 3 INDICES (CHRONOLOGICAL ORDER)*---
# Same logic as portfolio: hypothetical investment of my_money in each index

gd_returns_chrono <- rev(na.omit(GD))
gd_dates_chrono <- rev(gd_raw$Date[-nrow(gd_raw)])
gd_cum_chrono  <- cumprod(1 + gd_returns_chrono) * my_money

large_returns_chrono <- rev(na.omit(LARGE))
large_dates_chrono <- rev(large_raw$Date[-nrow(large_raw)])
large_cum_chrono <- cumprod(1 + large_returns_chrono) * my_money

mid_returns_chrono <- rev(na.omit(MID))
mid_dates_chrono <- rev(mid_raw$Date[-nrow(mid_raw)])
mid_cum_chrono <- cumprod(1 + mid_returns_chrono) * my_money

gd_value_df <- data.frame(Date = gd_dates_chrono,    Value = gd_cum_chrono)
large_value_df <- data.frame(Date = large_dates_chrono, Value = large_cum_chrono)
mid_value_df <- data.frame(Date = mid_dates_chrono,   Value = mid_cum_chrono)

#########'*-----------COMPARISON PLOT: PORTFOLIO VS 3 INDICES — VALUE OVER TIME*---
comparison_value_df <- rbind(
  data.frame(portfolio_value_df, Series = "Portfolio"),
  data.frame(gd_value_df,  Series = "GD (ΓΔ ΧΑ)"),
  data.frame(large_value_df, Series = "FTSE Large Cap"),
  data.frame(mid_value_df, Series = "FTSE Mid Cap")
)

ggplot(comparison_value_df, aes(x = Date, y = Value, color = Series)) +
  geom_line() +
  scale_color_manual(values = c("Portfolio" = "darkblue", "GD (ΓΔ ΧΑ)" = "darkorange",
                                "FTSE Large Cap" = "forestgreen", "FTSE Mid Cap" = "purple3")) +
  labs(title = "Portfolio vs Athens Stock Exchange Indices — Value Over Time",
       x = "Date", y = "Value (€)", color = NULL) +
  theme_minimal()

#########'*-----------TOTAL RETURN OVER PERIOD: PORTFOLIO VS 3 INDICES*---
total_return_portfolio <- tail(portfolio_cum_chrono, 1) / my_money - 1
total_return_gd <- tail(gd_cum_chrono, 1) / my_money - 1
total_return_large <- tail(large_cum_chrono, 1) / my_money - 1
total_return_mid  <- tail(mid_cum_chrono, 1) / my_money - 1

total_return_table <- data.frame(
  Series  = c("Portfolio", "GD (ΓΔ ΧΑ)", "FTSE Large Cap", "FTSE Mid Cap"),
  Final_Value_EUR  = round(c(tail(portfolio_cum_chrono, 1), tail(gd_cum_chrono, 1),
                             tail(large_cum_chrono, 1), tail(mid_cum_chrono, 1)), 2),
  Total_Return_pct = round(c(total_return_portfolio, total_return_gd,
                             total_return_large, total_return_mid) * 100, 2)
)
cat("\nTotal Return Over Period: Portfolio vs 3 Indices\n")
print(total_return_table, row.names = FALSE)

#########'*-----------RETURN DISTRIBUTION: PORTFOLIO VS 3 INDICES (KDE OVERLAY)*---
plot(density(portfolio_returns), col = "darkblue", lwd = 2,
     main = "Return Distribution: Portfolio vs Indices", font.main = 1,
     xlab = "Log Return",
     ylim = range(c(density(portfolio_returns)$y, density(na.omit(GD))$y,
                    density(na.omit(LARGE))$y, density(na.omit(MID))$y)))
lines(density(na.omit(GD)), col = "darkorange",  lwd = 2, lty = 2)
lines(density(na.omit(LARGE)),col = "forestgreen", lwd = 2, lty = 3)
lines(density(na.omit(MID)), col = "purple3",     lwd = 2, lty = 4)
legend("topright", legend = c("Portfolio", "GD (ΓΔ ΧΑ)", "FTSE Large Cap", "FTSE Mid Cap"),
       col = c("darkblue", "darkorange", "forestgreen", "purple3"),
       lwd = 2, lty = c(1, 2, 3, 4))

#########'*----------------------------------------------------------*---
#########'*---- SECTION 7.4 continue: GBM EXACT MLE ON PORTFOLIO ----*---
#########'*---- AND ON THE 3 INDICES (SDE-based comparison) -------*---


#########'*-----------GBM EXACT MLE: PORTFOLIO AND 3 INDICES*---
# Same gbm_estimate() function as Section 7.2 — applied here to the
# portfolio returns and to each index's returns

est_PORTFOLIO <- gbm_estimate(portfolio_returns, Delta)
est_GD <- gbm_estimate(GD,    Delta)
est_LARGE <- gbm_estimate(LARGE, Delta)
est_MID  <- gbm_estimate(MID,   Delta)

results_sde_comparison <- data.frame(
  Series  = c("Portfolio", "GD (ΓΔ ΧΑ)", "FTSE Large Cap", "FTSE Mid Cap"),
  mu_hat = c(est_PORTFOLIO$mu_hat, est_GD$mu_hat, est_LARGE$mu_hat, est_MID$mu_hat),
  alpha_hat = c(est_PORTFOLIO$alpha_hat, est_GD$alpha_hat, est_LARGE$alpha_hat, est_MID$alpha_hat),
  sigma_hat = c(est_PORTFOLIO$sigma_hat, est_GD$sigma_hat, est_LARGE$sigma_hat, est_MID$sigma_hat),
  SE_alpha = c(est_PORTFOLIO$se_alpha, est_GD$se_alpha, est_LARGE$se_alpha, est_MID$se_alpha),
  SE_sigma  = c(est_PORTFOLIO$se_sigma, est_GD$se_sigma, est_LARGE$se_sigma, est_MID$se_sigma),
  N  = c(est_PORTFOLIO$N, est_GD$N, est_LARGE$N, est_MID$N),
  T_years = c(est_PORTFOLIO$T, est_GD$T, est_LARGE$T, est_MID$T)
)

cat("\nGBM Exact MLE: Portfolio vs 3 Indices (Apr 2020 - Apr 2025)\n")
print(results_sde_comparison, digits = 5, row.names = FALSE)

#########'*-----------VISUAL VALIDATION: PORTFOLIO UNDER GBM*---
# Same logic as Section 7.2 — simulated GBM band vs real portfolio value

band_portfolio <- sim_band_GBM(est_PORTFOLIO$mu_hat, est_PORTFOLIO$sigma_hat,
                               portfolio_cum_chrono[1], length(portfolio_returns_chrono) - 1, Delta, M_sim)
plot_validation(portfolio_cum_chrono, band_portfolio, portfolio_dates_chrono,
                "Portfolio — Real vs GBM (Apr 2020 - Apr 2025)", "darkblue")

#########'*-----------VISUAL VALIDATION: GD (ΓΔ ΧΑ) UNDER GBM*---

band_gd <- sim_band_GBM(est_GD$mu_hat, est_GD$sigma_hat,
                        gd_cum_chrono[1], length(gd_returns_chrono) - 1, Delta, M_sim)
plot_validation(gd_cum_chrono, band_gd, gd_dates_chrono,
                "GD (ΓΔ ΧΑ) — Real vs GBM (Apr 2020 - Apr 2025)", "darkorange")
#########'*-----------VISUAL VALIDATION: FTSE LARGE CAP UNDER GBM*---
band_large <- sim_band_GBM(est_LARGE$mu_hat, est_LARGE$sigma_hat,
                           large_cum_chrono[1], length(large_returns_chrono) - 1, Delta, M_sim)
plot_validation(large_cum_chrono, band_large, large_dates_chrono,
                "FTSE Large Cap — Real vs GBM (Apr 2020 - Apr 2025)", "forestgreen")

#########'*-----------VISUAL VALIDATION: FTSE MID CAP UNDER GBM*---
band_mid <- sim_band_GBM(est_MID$mu_hat, est_MID$sigma_hat,
                         mid_cum_chrono[1], length(mid_returns_chrono) - 1, Delta, M_sim)
plot_validation(mid_cum_chrono, band_mid, mid_dates_chrono,
                "FTSE Mid Cap — Real vs GBM (Apr 2020 - Apr 2025)", "purple3")

#########'*-----------GBM RELIABILITY: PORTFOLIO VS 3 INDICES*---
rel_PORTFOLIO <- compute_reliability_GBM(portfolio_cum_chrono, band_portfolio)
rel_GD <- compute_reliability_GBM(gd_cum_chrono, band_gd)
rel_LARGE  <- compute_reliability_GBM(large_cum_chrono, band_large)
rel_MID <- compute_reliability_GBM(mid_cum_chrono, band_mid)

reliability_table_74 <- data.frame(
  Series = c("Portfolio", "GD (ΓΔ ΧΑ)", "FTSE Large Cap", "FTSE Mid Cap"),
  RMSE = c(rel_PORTFOLIO$RMSE, rel_GD$RMSE, rel_LARGE$RMSE, rel_MID$RMSE),
  RMSE_pct = c(rel_PORTFOLIO$RMSE_pct, rel_GD$RMSE_pct, rel_LARGE$RMSE_pct, rel_MID$RMSE_pct),
  MAE  = c(rel_PORTFOLIO$MAE, rel_GD$MAE, rel_LARGE$MAE, rel_MID$MAE),
  Coverage_pct = c(rel_PORTFOLIO$Coverage_pct, rel_GD$Coverage_pct, rel_LARGE$Coverage_pct, rel_MID$Coverage_pct)
)

cat("\nGBM Reliability Assessment: Portfolio vs 3 Indices\n")
print(reliability_table_74, digits = 4, row.names = FALSE)

#########'*----------------------------------------------------------*---
#########'*---------- SECTION 7.5: VALUE AT RISK (VaR) -------------*---
#########'*---------- AND EXPECTED SHORTFALL (ES) ---------------------*---
#########'*----------------------------------------------------------*---
#
# WHICH SERIES, AND WHY
# ----------------------
# Seven series total (updated from the original six): OTE, DEH, ELVE,
# JUMBO (all full period), FTSE Mid Cap (best-fitting index), and
# AEGEAN reported for BOTH Period 1 and Period 2 -- not Period 1 alone.
#
# WHY BOTH AEGEAN PERIODS: Period 1 has the better IN-SAMPLE GBM fit
# (RMSE% 23.03 vs 27.54, Table 7.6), which is why it was used alone in
# Sections 7.2-7.3. But VaR/ES is a FORWARD-LOOKING risk measure, and
# Period 1 (Apr 2020 - Dec 2022) is now the OLDER regime, while Period 2
# (Jan 2023 - Apr 2025) is the CURRENT one. Fit quality and forward
# relevance are different criteria, and they disagree here -- so both
# periods are reported side by side rather than silently picking one.
#
# NOTATION: `conf_level` = VaR/ES tail probability (0.05, 0.01).
# Kept deliberately distinct from `alpha_hat`, the GBM drift parameter
# of Section 7.2, to avoid confusing the two unrelated uses of "alpha".

#########'*-----------FUNCTION: HISTORICAL SIMULATION (REAL DATA)*---
var_es_historical <- function(returns, investment, conf_level) {
  returns <- na.omit(returns)
  q <- quantile(returns, probs = conf_level, na.rm = TRUE)
  tail_returns <- returns[returns <= q]
  VaR_return <- -as.numeric(q)
  ES_return  <- -mean(tail_returns)
  list(VaR_return = VaR_return, VaR_EUR = round(VaR_return * investment, 2),
       ES_return  = ES_return,  ES_EUR  = round(ES_return  * investment, 2))
}

#########'*-----------FUNCTION: PARAMETRIC (GBM-MODEL-BASED)*---
# mu_daily = alpha_hat * Delta ; sigma_daily = sigma_hat * sqrt(Delta)
# (Section 6.3/6.4 -- Christoffersen 2012, Ch. 3)
var_es_parametric <- function(mu_daily, sigma_daily, investment, conf_level) {
  z  <- qnorm(conf_level)
  phi_z <- dnorm(z)
  q_return  <- mu_daily + z * sigma_daily
  es_return <- mu_daily - sigma_daily * phi_z / conf_level
  list(VaR_return = -q_return,  VaR_EUR = round(-q_return  * investment, 2),
       ES_return  = -es_return, ES_EUR  = round(-es_return * investment, 2))
}

#########'*-----------THE SEVEN SERIES (reuses Section 7.2/7.4 objects)*---
# AEGEAN now appears TWICE, under two distinct keys -- AEGEAN_P1 and
# AEGEAN_P2 -- so neither name is ambiguous downstream.

series_var_es <- list(
  OTE = list(ret = OTE,mu = est_OTE$alpha_hat  * Delta,
                   sd = est_OTE$sigma_hat * sqrt(Delta), inv = investments_ote),
  DEH = list(ret = DEH,       mu = est_DEH$alpha_hat * Delta,
                   sd = est_DEH$sigma_hat * sqrt(Delta), inv = investments_dei),
  ELBE = list(ret = ELBE,      mu = est_ELBE$alpha_hat  * Delta,
                   sd = est_ELBE$sigma_hat* sqrt(Delta), inv = investments_elbe),
  JUMBO = list(ret = JUMBO,     mu = est_JUMBO$alpha_hat  * Delta,
                   sd = est_JUMBO$sigma_hat * sqrt(Delta), inv = investments_jumbo),
  AEGEAN_P1 = list(ret = AEGEAN_p1, mu = est_AEGEAN_p1$alpha_hat * Delta,
                   sd = est_AEGEAN_p1$sigma_hat * sqrt(Delta), inv = investments_aegean),
  AEGEAN_P2 = list(ret = AEGEAN_p2, mu = est_AEGEAN_p2$alpha_hat * Delta,
                   sd = est_AEGEAN_p2$sigma_hat * sqrt(Delta), inv = investments_aegean),
  MID  = list(ret = MID, mu = est_MID$alpha_hat * Delta,
                   sd = est_MID$sigma_hat  * sqrt(Delta), inv = my_money)
)

#########'*-----------STEP 1: HISTORICAL (REAL DATA) VaR & ES -- FIRST*---
build_historical_table <- function(series_list, conf_level) {
  do.call(rbind, lapply(names(series_list), function(nm) {
    h <- var_es_historical(series_list[[nm]]$ret, series_list[[nm]]$inv, conf_level)
    data.frame(Series = nm, VaR_EUR = h$VaR_EUR, ES_EUR = h$ES_EUR)
  }))
}
hist_var_es_95 <- build_historical_table(series_var_es, 0.05)
hist_var_es_99 <- build_historical_table(series_var_es, 0.01)
cat("\n[STEP 1] Historical Simulation VaR & ES (95%) -- real data only\n")
print(hist_var_es_95, row.names = FALSE)
cat("\n[STEP 1] Historical Simulation VaR & ES (99%) -- real data only\n")
print(hist_var_es_99, row.names = FALSE)

#########'*-----------STEP 2: PARAMETRIC (GBM) VaR & ES -- SECOND*---
build_parametric_table <- function(series_list, conf_level) {
  do.call(rbind, lapply(names(series_list), function(nm) {
    p <- var_es_parametric(series_list[[nm]]$mu, series_list[[nm]]$sd,
                           series_list[[nm]]$inv, conf_level)
    data.frame(Series = nm, VaR_EUR = p$VaR_EUR, ES_EUR = p$ES_EUR)
  }))
}
param_var_es_95 <- build_parametric_table(series_var_es, 0.05)
param_var_es_99 <- build_parametric_table(series_var_es, 0.01)
cat("\n[STEP 2] Parametric (GBM) VaR & ES (95%) -- best-fitting model\n")
print(param_var_es_95, row.names = FALSE)
cat("\n[STEP 2] Parametric (GBM) VaR & ES (99%) -- best-fitting model\n")
print(param_var_es_99, row.names = FALSE)

#########'*=========================================================*---
#########'*---------- DIVERSIFICATION BENEFIT (VaR & ES) ------------*---
#########'*---------- Uses the ACTUAL portfolio of Section 7.4 -------*---
#########'*=========================================================*---
# UNCHANGED by the AEGEAN_P2 addition above: this block builds its own
# independent list, using FULL-PERIOD AEGEAN (est_AEGEAN, not P1 or P2),
# because the actual portfolio was built with one full-period estimate
# per stock (Section 7.4). It does not reference the AEGEAN_P1/AEGEAN_P2
# keys in series_var_es at all -- so adding AEGEAN_P2 above has no
# effect on this block, by construction.

stocks_for_diversification <- series_var_es[c("OTE", "DEH", "ELBE", "JUMBO")]
stocks_for_diversification$AEGEAN <- list(
  ret = AEGEAN_airlines, mu = est_AEGEAN$alpha_hat * Delta,
  sd = est_AEGEAN$sigma_hat * sqrt(Delta), inv = investments_aegean
)

mu_PF <- est_PORTFOLIO$alpha_hat * Delta
sd_PF <- est_PORTFOLIO$sigma_hat * sqrt(Delta)

diversification_benefit <- function(conf_level) {
  ind_hist <- build_historical_table(stocks_for_diversification, conf_level)
  ind_param <- build_parametric_table(stocks_for_diversification, conf_level)
  pf_hist <- var_es_historical(portfolio_returns, my_money, conf_level)
  pf_param <- var_es_parametric(mu_PF, sd_PF, my_money, conf_level)
  
  data.frame(
    Level = paste0(round((1 - conf_level) * 100), "%"),
    Method = c("Historical", "Parametric"),
    Sum_Individual_VaR_EUR = c(sum(ind_hist$VaR_EUR), sum(ind_param$VaR_EUR)),
    Portfolio_VaR_EUR  = c(pf_hist$VaR_EUR, pf_param$VaR_EUR),
    VaR_Diversification_Benefit_EUR = c(sum(ind_hist$VaR_EUR)  - pf_hist$VaR_EUR,
                                        sum(ind_param$VaR_EUR) - pf_param$VaR_EUR),
    Sum_Individual_ES_EUR  = c(sum(ind_hist$ES_EUR), sum(ind_param$ES_EUR)),
    Portfolio_ES_EUR  = c(pf_hist$ES_EUR, pf_param$ES_EUR),
    ES_Diversification_Benefit_EUR = c(sum(ind_hist$ES_EUR)  - pf_hist$ES_EUR,
                                       sum(ind_param$ES_EUR) - pf_param$ES_EUR)
  )
}
div_benefit_95 <- diversification_benefit(0.05)
div_benefit_99 <- diversification_benefit(0.01)
cat("\nDiversification Benefit -- 95%\n"); print(div_benefit_95, row.names = FALSE)
cat("\nDiversification Benefit -- 99%\n"); print(div_benefit_99, row.names = FALSE)

#########'*----------  FIGURES -------------------*---
#########'*----------------------------------------------------------*---
# Uses ggplot2. Reuses hist_var_es_95/99, param_var_es_95/99,
# div_benefit_95/99 -- NO re-calculation, only reshaping for plotting.
# series_order below is UPDATED to 7 entries (AEGEAN_P1, AEGEAN_P2
# instead of a single AEGEAN).

build_comparison_long <- function(hist_tbl, param_tbl, level_label) {
  m <- merge(hist_tbl, param_tbl, by = "Series", suffixes = c("_Historical", "_Parametric"))
  var_long <- data.frame(
    Series = rep(m$Series, 2),
    Method = rep(c("Historical", "Parametric"), each = nrow(m)),
    Metric = "VaR",
    EUR  = c(m$VaR_EUR_Historical, m$VaR_EUR_Parametric)
  )
  es_long <- data.frame(
    Series = rep(m$Series, 2),
    Method = rep(c("Historical", "Parametric"), each = nrow(m)),
    Metric = "ES",
    EUR  = c(m$ES_EUR_Historical, m$ES_EUR_Parametric)
  )
  out <- rbind(var_long, es_long)
  out$Level <- level_label
  out
}

comparison_long_95 <- build_comparison_long(hist_var_es_95, param_var_es_95, "95%")
comparison_long_99 <- build_comparison_long(hist_var_es_99, param_var_es_99, "99%")

# UPDATED: 7 series now, AEGEAN_P1 and AEGEAN_P2 shown as adjacent bars
series_order <- c("OTE", "DEH", "ELBE", "JUMBO", "AEGEAN_P1", "AEGEAN_P2", "MID")
comparison_long_95$Series <- factor(comparison_long_95$Series, levels = series_order)
comparison_long_99$Series <- factor(comparison_long_99$Series, levels = series_order)
comparison_long_95$Metric <- factor(comparison_long_95$Metric, levels = c("VaR", "ES"))
comparison_long_99$Metric <- factor(comparison_long_99$Metric, levels = c("VaR", "ES"))

# Sanity check: must not introduce NAs (would signal a name mismatch)
stopifnot(!any(is.na(comparison_long_95$Series)))
stopifnot(!any(is.na(comparison_long_99$Series)))
stopifnot(nrow(comparison_long_95) == 28)  # 7 series x 2 methods x 2 metrics

ggplot(comparison_long_95, aes(x = Series, y = EUR, fill = Method)) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_wrap(~ Metric) +
  scale_fill_manual(values = c("Historical" = "steelblue", "Parametric" = "darkorange")) +
  labs(title = "VaR and ES (95%) -- Historical Simulation vs Parametric (GBM)",
       x = NULL, y = "EUR", fill = "Method") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggplot(comparison_long_99, aes(x = Series, y = EUR, fill = Method)) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_wrap(~ Metric) +
  scale_fill_manual(values = c("Historical" = "steelblue", "Parametric" = "darkorange")) +
  labs(title = "VaR and ES (99%) -- Historical Simulation vs Parametric (GBM)",
       x = NULL, y = "EUR", fill = "Method") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#########'*-----------FIGURE B: DIVERSIFICATION BENEFIT (VaR & ES)*---
# UNCHANGED: still uses only div_benefit_95/99 (5 stocks: OTE, DEH,
# ELVE, JUMBO, full-period AEGEAN) -- not affected by AEGEAN_P1/P2.

build_diversification_long <- function(div_tbl) {
  rbind(
    data.frame(Level = div_tbl$Level, Method = div_tbl$Method, Metric = "VaR",
               Type = "Sum of Individual Positions", EUR = div_tbl$Sum_Individual_VaR_EUR),
    data.frame(Level = div_tbl$Level, Method = div_tbl$Method, Metric = "VaR",
               Type = "Diversified Portfolio", EUR = div_tbl$Portfolio_VaR_EUR),
    data.frame(Level = div_tbl$Level, Method = div_tbl$Method, Metric = "ES",
               Type = "Sum of Individual Positions", EUR = div_tbl$Sum_Individual_ES_EUR),
    data.frame(Level = div_tbl$Level, Method = div_tbl$Method, Metric = "ES",
               Type = "Diversified Portfolio", EUR = div_tbl$Portfolio_ES_EUR)
  )
}

diversification_long <- rbind(build_diversification_long(div_benefit_95),
                              build_diversification_long(div_benefit_99))
diversification_long$Level  <- factor(diversification_long$Level,  levels = c("95%", "99%"))
diversification_long$Metric <- factor(diversification_long$Metric, levels = c("VaR", "ES"))

ggplot(diversification_long, aes(x = Method, y = EUR, fill = Type)) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_grid(Metric ~ Level, scales = "free_y") +
  scale_fill_manual(values = c("Sum of Individual Positions" = "firebrick",
                               "Diversified Portfolio" = "forestgreen")) +
  labs(title = "Diversification Benefit: Sum of Individual Positions vs Portfolio",
       x = NULL, y = "EUR", fill = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")



#########'*----------------------------------------------------------*---
#########'*---------- SECTION 7.6: MODEL VALIDATION VIA -------------*---
#########'*---------- BACKTESTING (ROLLING WINDOW) --------------------*---
#########'*----------------------------------------------------------*---
#
# GAS PACKAGE -- NOTE ON AVAILABILITY
# --------------------------------------------------------
# The GAS package (Catania, Boudt, Ardia) was archived from CRAN on
# 2025-12-19 and requires a compiler (Rtools) to build from source,
# which is not available on this machine. The three functions below
# (GAS_HitSequence, GAS_Kupiec, GAS_Christoffersen, GAS_BacktestVaR)
# are a VERBATIM copy of GAS's own source code (R/Testing.R, CRAN
# mirror), used here in place of library(GAS)/GAS::BacktestVaR() --
# the algorithm is identical, only the installation path differs.

#########'*-----------GAS PACKAGE FUNCTIONS (embedded, verbatim)*---
GAS_HitSequence <- function(returns_X, VaR_X) {
  N = length(returns_X)
  Hit_X = numeric(N)
  Hit_X[which(returns_X <= VaR_X)] = 1L
  return(Hit_X)
}

GAS_Kupiec <- function(Hit, tau) {
  N = length(Hit); x = sum(Hit); rate = x / N
  test = -2 * log(((1 - tau)^(N - x) * tau^x) / ((1 - rate)^(N - x) * rate^x))
  if (is.nan(test))
    test = -2 * ((N - x) * log(1 - tau) + x * log(tau) - (N - x) * log(1 - rate) - x * log(rate))
  pvalue = 1 - pchisq(test, df = 1)
  LRpof = c(test, pvalue); names(LRpof) = c("Test", "Pvalue")
  return(LRpof)
}

GAS_Christoffersen <- function(Hit, tau) {
  n00 = n01 = n10 = n11 = 0; N = length(Hit)
  for (i in 2:N) {
    if (Hit[i] == 0L & Hit[i - 1L] == 0L) n00 = n00 + 1
    if (Hit[i] == 0L & Hit[i - 1L] == 1L) n01 = n01 + 1
    if (Hit[i] == 1L & Hit[i - 1L] == 0L) n10 = n10 + 1
    if (Hit[i] == 1L & Hit[i - 1L] == 1L) n11 = n11 + 1
  }
  p01 = n01 / (n00 + n01); p11 = n11 / (n10 + n11)
  if (is.nan(p01)) p01 = 0
  if (is.nan(p11)) p11 = 0
  p = (n01 + n11) / (n00 + n01 + n10 + n11)
  Luc = ((1 - p)^(n00 + n10)) * (p^(n01 + n11))
  Lc  = ((1 - p01)^n00) * (p01^n01) * ((1 - p11)^n10) * (p11^n11)
  test = -2 * log(Luc / Lc)
  if (is.nan(test)) test = 0
  pvalue = 1 - pchisq(test, df = 1)
  ucRes = GAS_Kupiec(Hit, tau)
  ccTest = ucRes[1] + test; ccP = 1 - pchisq(ccTest, df = 2)
  LRcc = c(ccTest, ccP); names(LRcc) = c("Test", "Pvalue")
  return(LRcc)
}

GAS_BacktestVaR <- function(data, VaR, alpha) {
  Hit = GAS_HitSequence(as.numeric(data), as.numeric(VaR))
  list(LRuc = GAS_Kupiec(Hit, alpha), LRcc = GAS_Christoffersen(Hit, alpha))
}

#########'*-----------CRITICAL -- CHRONOLOGICAL ORDER*---
# OTE, DEH, ELBE, JUMBO, MID were loaded NEWEST-FIRST in Section 7.2
# (hence rev(ote_raw$Price) etc. before every validation plot there).
# AEGEAN_p1/AEGEAN_p2 were already chronological. rev() is applied ONLY
# to the five series that need it, below.

backtest_window <- 250   # Christoffersen (2012); Section 6.6

rolling_var_forecast <- function(returns, window, conf_level, method) {
  returns <- as.numeric(na.omit(returns))
  n <- length(returns)
  if (n <= window) stop("Series shorter than the rolling window.")
  n_forecasts <- n - window
  VaR_forecast <- numeric(n_forecasts)
  realized_return <- numeric(n_forecasts)
  
  for (i in 1:n_forecasts) {
    window_data <- returns[i:(i + window - 1)]
    realized_return[i] <- returns[i + window]
    
    if (method == "historical") {
      VaR_forecast[i] <- quantile(window_data, probs = conf_level, na.rm = TRUE)
    } else if (method == "parametric") {
      mu_w <- mean(window_data); sigma_w <- sd(window_data)
      VaR_forecast[i] <- mu_w + qnorm(conf_level) * sigma_w
    } else stop("method must be 'historical' or 'parametric'")
  }
  list(VaR_forecast = VaR_forecast, realized_return = realized_return,
       n_forecasts = n_forecasts)
}

z_test_backtest <- function(hits, conf_level) {
  n <- length(hits); H <- sum(hits)
  Z <- (H - n * conf_level) / sqrt(n * conf_level * (1 - conf_level))
  list(Z = round(Z, 4), p_value = round(2 * (1 - pnorm(abs(Z))), 4),
       violations = H, expected = round(n * conf_level, 2))
}

kupiec_LRuc <- function(hits, conf_level) {
  n <- length(hits); H <- sum(hits); p_hat <- H / n
  if (p_hat == 0 || p_hat == 1) return(list(LRuc = NA, p_value = NA))
  LRuc <- -2 * ((n - H) * log(1 - conf_level) + H * log(conf_level)) +
    2 * ((n - H) * log(1 - p_hat)     + H * log(p_hat))
  list(LRuc = round(LRuc, 4), p_value = round(1 - pchisq(LRuc, df = 1), 4))
}

christoffersen_LRind_LRcc <- function(hits, LRuc_value) {
  n00 <- n01 <- n10 <- n11 <- 0
  for (i in 2:length(hits)) {
    prev <- hits[i - 1]; curr <- hits[i]
    if (prev == 0 && curr == 0) n00 <- n00 + 1
    if (prev == 0 && curr == 1) n01 <- n01 + 1
    if (prev == 1 && curr == 0) n10 <- n10 + 1
    if (prev == 1 && curr == 1) n11 <- n11 + 1
  }
  n0 <- n00 + n01; n1 <- n10 + n11
  pi01 <- if (n0 > 0) n01 / n0 else 0
  pi11 <- if (n1 > 0) n11 / n1 else 0
  pi   <- (n01 + n11) / (n0 + n1)
  safe_term <- function(n, p) if (n == 0) 0 else n * log(p)
  logL_pooled <- safe_term(n00 + n10, 1 - pi) + safe_term(n01 + n11, pi)
  logL_split  <- safe_term(n00, 1 - pi01) + safe_term(n01, pi01) +
    safe_term(n10, 1 - pi11) + safe_term(n11, pi11)
  LRind <- -2 * (logL_pooled - logL_split)
  if (is.nan(LRind) || is.na(LRind)) LRind <- 0
  LRcc  <- LRuc_value + LRind
  list(LRind = round(LRind, 4), p_ind = round(1 - pchisq(LRind, df = 1), 4),
       LRcc  = round(LRcc, 4),  p_cc  = round(1 - pchisq(LRcc, df = 2), 4))
}

run_backtest <- function(returns, series_name, method, conf_level,
                         window = backtest_window) {
  fc   <- rolling_var_forecast(returns, window, conf_level, method)
  hits <- as.integer(fc$realized_return <= fc$VaR_forecast)
  
  z   <- z_test_backtest(hits, conf_level)
  kup <- kupiec_LRuc(hits, conf_level)
  chr <- christoffersen_LRind_LRcc(hits, LRuc_value = kup$LRuc)
  
  gas_check <- GAS_BacktestVaR(data = fc$realized_return,
                               VaR  = fc$VaR_forecast, alpha = conf_level)
  
  summary_row <- data.frame(
    Series = series_name, Method = method, Level = paste0((1 - conf_level) * 100, "%"),
    N_forecasts = fc$n_forecasts, Violations = z$violations, Expected = z$expected,
    Z = z$Z, Z_p = z$p_value,
    LRuc_own = kup$LRuc, LRuc_own_p = kup$p_value,
    LRcc_own = chr$LRcc, LRcc_own_p = chr$p_cc,
    LRuc_GAS = round(unname(gas_check$LRuc["Test"]), 4),
    LRuc_GAS_p = round(unname(gas_check$LRuc["Pvalue"]), 4),
    LRcc_GAS = round(unname(gas_check$LRcc["Test"]), 4),
    LRcc_GAS_p = round(unname(gas_check$LRcc["Pvalue"]), 4)
  )
  list(summary = summary_row, fc = fc, hits = hits)
}

backtest_series <- list(
  OTE  = rev(OTE),
  DEH  = rev(DEH),
  ELBE  = rev(ELBE),
  JUMBO = rev(JUMBO),
  AEGEAN_P1 = AEGEAN_p1,
  AEGEAN_P2 = AEGEAN_p2,
  MID  = rev(MID)
)

backtest_full <- list()
for (nm in names(backtest_series)) {
  backtest_full[[nm]] <- list()
  for (m in c("historical", "parametric")) {
    backtest_full[[nm]][[m]] <- list()
    for (a in c(0.05, 0.01)) {
      a_key <- as.character(a * 100)
      backtest_full[[nm]][[m]][[a_key]] <- run_backtest(backtest_series[[nm]], nm, m, a)
    }
  }
}

backtest_results <- do.call(rbind, lapply(names(backtest_full), function(nm) {
  do.call(rbind, lapply(names(backtest_full[[nm]]), function(m) {
    do.call(rbind, lapply(names(backtest_full[[nm]][[m]]), function(a_key) {
      backtest_full[[nm]][[m]][[a_key]]$summary
    }))
  }))
}))

cat("\nBacktesting Results -- Own Tests vs GAS Algorithm Cross-Check\n")
print(backtest_results, row.names = FALSE)

#########'*---------- FIGURE A: OBSERVED VS EXPECTED VIOLATIONS -----*---
bar_long <- rbind(
  data.frame(Series = backtest_results$Series, Method = backtest_results$Method,
             Level = backtest_results$Level, Type = "Violations",
             Count = backtest_results$Violations),
  data.frame(Series = backtest_results$Series, Method = backtest_results$Method,
             Level = backtest_results$Level, Type = "Expected",
             Count = backtest_results$Expected)
)
series_order <- c("OTE", "DEH", "ELBE", "JUMBO", "AEGEAN_P1", "AEGEAN_P2", "MID")
bar_long$Series <- factor(bar_long$Series, levels = series_order)
bar_long$Method <- factor(bar_long$Method, levels = c("historical", "parametric"),
                          labels = c("Historical", "Parametric"))
bar_long$Level  <- factor(bar_long$Level, levels = c("95%", "99%"))

print(
  ggplot(bar_long, aes(x = Series, y = Count, fill = Type)) +
    geom_bar(stat = "identity", position = "dodge") +
    facet_grid(Method ~ Level) +
    scale_fill_manual(values = c("Violations" = "firebrick", "Expected" = "steelblue")) +
    labs(title = "Backtesting: Observed vs Expected Violations",
         x = NULL, y = "Number of violations", fill = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

#########'*---------- FIGURE B: VIOLATION PLOTS (BASE R, par(mfrow)) *---
plot_backtest_panel <- function(fc, hits, series_name) {
  idx <- seq_along(fc$realized_return)
  plot(idx, fc$realized_return, type = "l", col = "grey40", lwd = 1,
       main = series_name, font.main = 1, cex.main = 1,
       xlab = "Forecast day", ylab = "Return")
  lines(idx, fc$VaR_forecast, col = "steelblue", lwd = 1.5, lty = 2)
  points(idx[hits == 1], fc$realized_return[hits == 1], col = "red", pch = 19, cex = 0.7)
}

for (m in c("historical", "parametric")) {
  for (a_key in c("5", "1")) {
    level_label  <- if (a_key == "5") "95%" else "99%"
    method_label <- if (m == "historical") "Historical" else "Parametric"
    
    par(mfrow = c(3, 3), oma = c(0, 0, 2, 0))
    for (nm in names(backtest_series)) {
      res <- backtest_full[[nm]][[m]][[a_key]]
      plot_backtest_panel(res$fc, res$hits, nm)
    }
    plot.new()
    legend("center", legend = c("Realized return", "VaR forecast", "Violation"),
           col = c("grey40", "steelblue", "red"), lty = c(1, 2, NA), pch = c(NA, NA, 19),
           lwd = c(1, 1.5, NA), bty = "n", cex = 1)
    mtext(paste0("Backtesting -- ", method_label, ", ", level_label),
          outer = TRUE, cex = 1.1, font = 2)
    par(mfrow = c(1, 1))
  }
}

