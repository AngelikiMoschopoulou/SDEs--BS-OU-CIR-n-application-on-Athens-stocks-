#'*----------------------------------------------------------*
#'*---------- Distribution of MLE estimators — CIR ----------*
#'*----------------------------------------------------------*
# Iacus (2008), Section 3.1.3
# dXt = kappa*(theta - Xt)*dt + sigma*sqrt(Xt)*dWt

library(stats4)
library(sde)

set.seed(123)
kappa_true <- 2
theta_true <- 1
sigma_true <- 0.5
X0 <- 0.5   # strictly positive (CIR requires X0 > 0)
N <- 250
dt <- 1/N
M <- 30

# Feller condition check
feller <- 2 * kappa_true * theta_true > sigma_true^2
cat("Feller condition (2*kappa*theta > sigma^2):", feller, "\n")

# Parameter vector for sde package: theta = c(kappa*theta, kappa, sigma)
# dXt = (theta1 - theta2*Xt)*dt + theta3*sqrt(Xt)*dWt
theta_sde <- c(kappa_true * theta_true, kappa_true, sigma_true)

#'*--- Exponentially rescaled Bessel function (Iacus 2008, pg. 120) ---*
# Avoids numerical overflow of besselI() for large arguments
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

#'*--- Exact conditional density — CIR (Iacus 2008, pg. 120) ---*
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

#'*--- Negative log-likelihood via dcCIR  ---*
CIR.lik <- function(kappa, theta, sigma) {
  n <- length(X)
  dt <- deltat(X)
  -sum(dcCIR(x = X[2:n], t = dt, x0 = X[1:(n-1)],
             theta = c(kappa, theta, sigma), log = TRUE))
}

#'*--- M repetitions: simulate --> estimate --> store ---*
kappa_hat <- numeric(M)
theta_hat <- numeric(M)
sigma_hat <- numeric(M)
vcov_list <- vector("list", M)

for(m in 1:M) {
  X <- sde.sim(model = "CIR", theta = theta_sde,
               X0 = X0, N = N, delta = dt)
  fit <- tryCatch(
    mle(CIR.lik,
        start  = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",lower  = c(0.001, 0.001, 0.001)),
    error = function(e) NULL)
  if (!is.null(fit)) {
    kappa_hat[m] <- coef(fit)["kappa"]
    theta_hat[m] <- coef(fit)["theta"]
    sigma_hat[m] <- coef(fit)["sigma"]
    vcov_list[[m]] <- vcov(fit)
  }
}

# Successful estimations only
ok <- kappa_hat != 0
kappa_hat <- kappa_hat[ok]
theta_hat <- theta_hat[ok]
sigma_hat <- sigma_hat[ok]
vcov_list <- vcov_list[ok]

# Mean vcov from all successful fits (Fisher information)
vcov_mean <- Reduce("+", vcov_list) / length(vcov_list)

# Asymptotic SD from mean Fisher information
se_k_theor <- sqrt(vcov_mean["kappa", "kappa"])
se_t_theor <- sqrt(vcov_mean["theta", "theta"])
se_s_theor <- sqrt(vcov_mean["sigma", "sigma"])
se_k_theor
se_t_theor
se_s_theor

#'*--- Reliability metrics ---*
summary(kappa_hat); summary(theta_hat); summary(sigma_hat)

bias_k <- mean(kappa_hat) - kappa_true
bias_t <- mean(theta_hat) - theta_true
bias_s <- mean(sigma_hat) - sigma_true
se_k <- sd(kappa_hat)
se_t <- sd(theta_hat)
se_s <- sd(sigma_hat)
rmse_k <- sqrt(bias_k^2 + se_k^2)
rmse_t <- sqrt(bias_t^2 + se_t^2)
rmse_s <- sqrt(bias_s^2 + se_s^2)

bias_k; bias_t; bias_s
se_k; se_t; se_s
rmse_k; rmse_t; rmse_s

cov(cbind(kappa_hat, theta_hat, sigma_hat))  # Var-Cov

ci_k <- quantile(kappa_hat, c(0.025, 0.975))
ci_t <- quantile(theta_hat,  c(0.025, 0.975))
ci_s <- quantile(sigma_hat,  c(0.025, 0.975))
ci_k; ci_t; ci_s

#'*--- KDE plots ---*

# κ̂
dk <- density(kappa_hat)
plot(dk, main = paste0("CIR \u2014 Empirical Distribution of MLE Estimator \u03ba\u0302",
                       "  (\u03ba = ", kappa_true, ",  \u03b8 = ", theta_true,
                       ",  \u03c3 = ", sigma_true, ",  M = ", M, ",  N = ", N, ")"),
     font.main = 1, xlab = expression(hat(kappa)), ylab = "Density", ylim = c(0, 0.30),
     col = "steelblue", lwd = 2)
lines(dk$x, dnorm(dk$x, mean = kappa_true, sd = se_k),
      col = "darkred", lwd = 2, lty = 2)
abline(v = kappa_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical density (KDE)", "Asymptotic (empirical SD)",
                  paste("True value  \u03ba =", kappa_true)),
       col = c("steelblue", "darkred", "black"),
       lwd = c(2, 2, 1.5), lty = c(1, 2, 3), bty = "n")

# θ̂
dt2 <- density(theta_hat)
plot(dt2, main = paste0("CIR \u2014 Empirical Distribution of MLE Estimator \u03b8\u0302",
                        "  (\u03ba = ", kappa_true, ",  \u03b8 = ", theta_true,
                        ",  \u03c3 = ", sigma_true, ",  M = ", M, ",  N = ", N, ")"),
     font.main = 1, xlab = expression(hat(theta)), ylab = "Density", ylim = c(0, 0.15),
     col = "forestgreen", lwd = 2)
lines(dt2$x, dnorm(dt2$x, mean = theta_true, sd = se_t),
      col = "darkred", lwd = 2, lty = 2)
abline(v = theta_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical density (KDE)", "Asymptotic (empirical SD)",
                  paste("True value  \u03b8 =", theta_true)),
       col = c("forestgreen", "darkred", "black"),
       lwd = c(2, 2, 1.5), lty = c(1, 2, 3), bty = "n")

# σ̂
ds <- density(sigma_hat)
plot(ds, main = paste0("CIR \u2014 Empirical Distribution of MLE Estimator \u03c3\u0302",
                       "  (\u03ba = ", kappa_true, ",  \u03b8 = ", theta_true,
                       ",  \u03c3 = ", sigma_true, ",  M = ", M, ",  N = ", N, ")"),
     font.main = 1, xlab = expression(hat(sigma)), ylab = "Density", ylim = c(0, 17),
     col = "darkorange", lwd = 2)
lines(ds$x, dnorm(ds$x, mean = sigma_true, sd = se_s),
      col = "darkred", lwd = 2, lty = 2)
abline(v = sigma_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical density (KDE)", "Asymptotic (empirical SD)",
                  paste("True value  \u03c3 =", sigma_true)),
       col = c("darkorange", "darkred", "black"), 
       lwd = c(2, 2, 1.5), lty = c(1, 2, 3), bty = "n")

# All parameters can be modified above (kappa_true, theta_true, sigma_true, X0, N, dt, M)
# Re-run the full script to update simulations, plots and summary accordingly


#'*----------------------------------------------------------*
#'*---------- Consistency of MLE estimators — CIR -----------*
#'*----------------------------------------------------------*

set.seed(123)
T_long <- 500
N_long <- round(T_long / dt)

X_long <- sde.sim(model = "CIR", theta = theta_sde,
                  X0 = X0, N = N_long, delta = dt)

t_seq     <- seq(2, T_long, by = 0.5)
kappa_seq <- numeric(length(t_seq))
theta_seq <- numeric(length(t_seq))
sigma_seq <- numeric(length(t_seq))

for(j in seq_along(t_seq)) {
  n_j <- round(t_seq[j] / dt)
  X   <- ts(X_long[1:(n_j + 1)], deltat = dt)
  fit <- tryCatch(
    mle(CIR.lik,
        start  = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower  = c(0.001, 0.001, 0.001)),
    error = function(e) NULL)
  if (!is.null(fit)) {
    kappa_seq[j] <- coef(fit)["kappa"]
    theta_seq[j] <- coef(fit)["theta"]
    sigma_seq[j] <- coef(fit)["sigma"]
  }
}

ok_seq <- kappa_seq != 0
t_ok <- t_seq[ok_seq]
kappa_ok <- kappa_seq[ok_seq]
theta_ok <- theta_seq[ok_seq]
sigma_ok <- sigma_seq[ok_seq]

#'*--- Figure: Consistency of κ̂ ---*
plot(t_ok, kappa_ok, type = "l", lwd = 1.5, col = "steelblue",
     main = paste0("CIR \u2014 Consistency of MLE Estimator \u03ba\u0302",
                   "  (\u03ba = ", kappa_true, ",  \u03b8 = ", theta_true,
                   ",  \u03c3 = ", sigma_true, ")"),
     font.main = 1,
     xlab = "Observation horizon  T", ylab = expression(hat(kappa)))
abline(h = kappa_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c(expression(hat(kappa) ~ "(single path)"),
                  paste("True value  \u03ba =", kappa_true)),
       col = c("steelblue", "black"), lwd = c(1.5, 1.5), lty = c(1, 3), bty = "n")

#'*--- Figure: Consistency of θ̂ ---*
plot(t_ok, theta_ok, type = "l", lwd = 1.5, col = "forestgreen",
     main = paste0("CIR \u2014 Consistency of MLE Estimator \u03b8\u0302",
                   "  (\u03ba = ", kappa_true, ",  \u03b8 = ", theta_true,
                   ",  \u03c3 = ", sigma_true, ")"),
     font.main = 1,
     xlab = "Observation horizon  T", ylab = expression(hat(theta)))
abline(h = theta_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c(expression(hat(theta) ~ "(single path)"),
                  paste("True value  \u03b8 =", theta_true)),
       col = c("forestgreen", "black"), lwd = c(1.5, 1.5), lty = c(1, 3), bty = "n")

#'*--- Figure: Consistency of σ̂ ---*
plot(t_ok, sigma_ok, type = "l", lwd = 1.5, col = "darkorange",
     main = paste0("CIR \u2014 Consistency of MLE Estimator \u03c3\u0302",
                   "  (\u03ba = ", kappa_true, ",  \u03b8 = ", theta_true,
                   ",  \u03c3 = ", sigma_true, ")"),
     font.main = 1,
     xlab = "Observation horizon  T", ylab = expression(hat(sigma)))
abline(h = sigma_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c(expression(hat(sigma) ~ "(single path)"),
                  paste("True value  \u03c3 =", sigma_true)),
       col = c("darkorange", "black"), lwd = c(1.5, 1.5), lty = c(1, 3), bty = "n")

#'*--- Final estimates + reliability at T = T_long ---*
df_all <- data.frame(
  t         = round(t_ok, 2),
  kappa_hat = round(kappa_ok, 4),
  theta_hat = round(theta_ok, 4),
  sigma_hat = round(sigma_ok, 4))
specific_t <- c(5, 10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200,
                220, 240, 260, 280, 300, 320, 340, 360, 380, 400,
                420, 440, 460, 480, 500)
df_all[df_all$t %in% specific_t, ]
summary(fit)

bias_k_T <- coef(fit)["kappa"] - kappa_true
bias_t_T <- coef(fit)["theta"] - theta_true
bias_s_T <- coef(fit)["sigma"] - sigma_true
se_k_T <- sqrt(vcov(fit)["kappa", "kappa"])
se_t_T <- sqrt(vcov(fit)["theta", "theta"])
se_s_T <- sqrt(vcov(fit)["sigma", "sigma"])
rmse_k_T <- sqrt(bias_k_T^2 + se_k_T^2)
rmse_t_T <- sqrt(bias_t_T^2 + se_t_T^2)
rmse_s_T <- sqrt(bias_s_T^2 + se_s_T^2)

bias_k_T; bias_t_T; bias_s_T
se_k_T; se_t_T; se_s_T
rmse_k_T; rmse_t_T; rmse_s_T
vcov(fit)
confint(fit)

# T_long: total observation horizon — increase to see clearer convergence
# by: step between evaluation points — decrease for smoother curve (slower)
# dt: fixed from above — do not change