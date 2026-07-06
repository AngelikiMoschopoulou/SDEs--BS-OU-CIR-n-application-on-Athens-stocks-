#'*----------------------------------------------------------*
#'*--- Euler-Maruyama Approximate Likelihood Inference ------*
#'*--- Model: Cox-Ingersoll-Ross (CIR) ----------------------*
#'*----------------------------------------------------------*
# Iacus (2008), Sections 2.1, 2.4.1, 3.2.1
# dXt = kappa*(theta - Xt)*dt + sigma*sqrt(Xt)*dWt
# Multiplicative noise: sigma(x) = sigma*sqrt(x) (state-dependent)
# Unlike the OU process, sigma cannot be estimated separately via quadratic
# variation — all three parameters (kappa, theta, sigma) must be estimated
# jointly via mle() (Iacus, 2008, Section 3.2.1)
# Comparison with exact MLE of Section 5.1.3

library(stats4)
library(sde)

set.seed(123)
kappa_true <- 2
theta_true <- 1
sigma_true <- 0.5
X0  <- 0.5   # strictly positive (CIR requires X0 > 0)
N <- 10
dt <- 1/N
M <- 30

# Feller condition check
feller <- 2 * kappa_true * theta_true > sigma_true^2
cat("Feller condition (2*kappa*theta > sigma^2):", feller, "\n")

# Parameter vector for sde package: theta = c(kappa*theta, kappa, sigma)
# dXt = (theta1 - theta2*Xt)*dt + theta3*sqrt(Xt)*dWt
theta_sde <- c(kappa_true * theta_true, kappa_true, sigma_true)


#'*--- Exponentially rescaled Bessel function (Iacus 2008, pg. 120) ---*
expBes <- function(x, nu) {
  mu <- 4 * nu^2
  A1 <- 1
  A2 <- A1 * (mu - 1) / (1 * (8 * x))
  A3 <- A2 * (mu - 9) / (2 * (8 * x))
  A4 <- A3 * (mu - 25) / (3 * (8 * x))
  A5 <- A4 * (mu - 49) / (4 * (8 * x))
  A6 <- A5 * (mu - 81) / (5 * (8 * x))
  A7 <- A6 * (mu - 121) / (6 * (8 * x))
  1 / sqrt(2 * pi * x) * (A1 - A2 + A3 - A4 + A5 - A6 + A7)
}

#'*--- Exact conditional density — CIR (Iacus 2008, pg. 120) ---*
dcCIR <- function(x, t, x0, theta, log = FALSE) {
  c <- 2 * theta[2] / ((1 - exp(-theta[2] * t)) * theta[3]^2)
  u <- c * x0 * exp(-theta[2] * t)
  v <- c * x
  q <- 2 * theta[1] / theta[3]^2 - 1
  lik <- (log(c) - (u + v) + q/2 * log(v/u) +
            log(expBes(2 * sqrt(u * v), q)) + 2 * sqrt(u * v))
  if (!log) lik <- exp(lik)
  lik
}

#'*--- Exact negative log-likelihood via dcCIR (Section 5.1.3) ---*
CIR.lik <- function(kappa, theta, sigma) {
  n <- length(X)
  dt <- deltat(X)
  -sum(dcCIR(x = X[2:n], t = dt, x0 = X[1:(n-1)],
             theta = c(kappa, theta, sigma), log = TRUE))
}

#'*--- Euler approximate transition density — CIR ---*
# Iacus (2008), Section 3.2.1, eq. (3.15)
# X_{t+dt} | X_t = x ~ N(x + kappa*(theta-x)*dt,  sigma^2*x*dt)
# Unlike the OU process (constant diffusion), the state-dependent diffusion
# sigma*sqrt(x) introduces x into the variance — joint estimation required
dcEuler.CIR <- function(x, dt, x0, kappa, theta, sigma, log = FALSE) {
  m <- x0 + kappa * (theta - x0) * dt   # Euler conditional mean
  v <- sigma^2 * x0 * dt   # Euler conditional variance
  dnorm(x, mean = m, sd = sqrt(v), log = log)
}

#'*--- Euler negative pseudo-log-likelihood (Iacus 2008, eq. 3.15-3.16) ---*
CIR.Euler.lik <- function(kappa, theta, sigma) {
  n  <- length(X)
  dt <- deltat(X)
  -sum(dcEuler.CIR(x = as.numeric(X[2:n]),
                   dt = dt,
                   x0 = as.numeric(X[1:(n-1)]),
                   kappa = kappa, theta = theta, sigma = sigma,
                   log = TRUE))
}


#'*--- M replications: simulate -> estimate -> store ---*
kappa_hat_euler <- numeric(M)
theta_hat_euler <- numeric(M)
sigma_hat_euler <- numeric(M)
kappa_hat_exact <- numeric(M)
theta_hat_exact <- numeric(M)
sigma_hat_exact <- numeric(M)

for (m in 1:M) {
  
  X <- sde.sim(model = "CIR", theta = theta_sde,
               X0 = X0, N = N, delta = dt)   #2.10.3
  
  # Euler pseudo-MLE: all three parameters jointly (multiplicative noise)
  fit_euler <- tryCatch(
    mle(CIR.Euler.lik,
        start  = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower = c(0.001, 0.001, 0.001),
        upper = c(50, 10, 10)),
    error = function(e) NULL)
  
  # Exact MLE: all three parameters jointly (Section 5.1.3)
  fit_exact <- tryCatch(
    mle(CIR.lik,
        start = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower = c(0.001, 0.001, 0.001),
        upper = c(50, 10, 10)),
    error = function(e) NULL)
  
  if (!is.null(fit_euler)) {
    kappa_hat_euler[m] <- coef(fit_euler)["kappa"]
    theta_hat_euler[m] <- coef(fit_euler)["theta"]
    sigma_hat_euler[m] <- coef(fit_euler)["sigma"]
  }
  if (!is.null(fit_exact)) {
    kappa_hat_exact[m] <- coef(fit_exact)["kappa"]
    theta_hat_exact[m] <- coef(fit_exact)["theta"]
    sigma_hat_exact[m] <- coef(fit_exact)["sigma"]
  }
}

#'*--- Filter successful fits ---*
ok_euler <- kappa_hat_euler != 0
kappa_hat_euler <- kappa_hat_euler[ok_euler]
theta_hat_euler <- theta_hat_euler[ok_euler]
sigma_hat_euler <- sigma_hat_euler[ok_euler]

ok_exact  <- kappa_hat_exact != 0
kappa_hat_exact <- kappa_hat_exact[ok_exact]
theta_hat_exact <- theta_hat_exact[ok_exact]
sigma_hat_exact <- sigma_hat_exact[ok_exact]

#'*--- Asymptotic SD for KDE overlay (empirical SD) ---*
se_kappa_euler <- sd(kappa_hat_euler)
se_theta_euler <- sd(theta_hat_euler)
se_sigma_euler <- sd(sigma_hat_euler)
se_kappa_exact <- sd(kappa_hat_exact)
se_theta_exact <- sd(theta_hat_exact)
se_sigma_exact <- sd(sigma_hat_exact)


#'*----------------------------------------------------------*
#'*--- KDE plots: Euler vs Exact ---*
#'*----------------------------------------------------------*
cat("Successful Euler fits:", length(kappa_hat_euler), "\n")
cat("Successful Exact fits:", length(kappa_hat_exact), "\n")

plot_kde <- function(est_euler, est_exact,
                     se_euler, se_exact,
                     true_val, par_name,
                     par_unicode, xlab_expr) {
  
  d_euler <- density(est_euler)
  d_exact <- density(est_exact)
  
  ylim_max <- max(d_euler$y, d_exact$y,
                  dnorm(true_val, true_val, se_euler),
                  dnorm(true_val, true_val, se_exact)) * 1.15
  
  plot(d_euler,
       main = paste0("CIR \u2014 Empirical Distribution of ", par_unicode,
                     "  (\u03ba = ", kappa_true,
                     ",  \u03b8 = ", theta_true,
                     ",  \u03c3 = ", sigma_true,
                     ",  M = ", M,
                     ",  N = ", N, ")"),
       font.main = 1,
       xlab = xlab_expr, ylab = "Density",
       col = "steelblue", lwd = 2, ylim = c(0, ylim_max))
  lines(d_exact$x, d_exact$y,
        col = "forestgreen", lwd = 2, lty = 2)
  lines(d_euler$x,
        dnorm(d_euler$x, mean = true_val, sd = se_euler),
        col = "steelblue", lwd = 1.5, lty = 3)
  lines(d_exact$x,
        dnorm(d_exact$x, mean = true_val, sd = se_exact),
        col = "forestgreen", lwd = 1.5, lty = 3)
  abline(v = true_val, col = "black", lwd = 1.5, lty = 3)
  legend("topright",
         legend = c("Euler \u2014 KDE",
                    "Exact \u2014 KDE",
                    "Euler \u2014 Asymptotic normal (empirical SD)",
                    "Exact \u2014 Asymptotic normal (empirical SD)",
                    paste("True value  ", par_name, "=", true_val)),
         col = c("steelblue", "forestgreen",
                 "steelblue", "forestgreen", "black"),
         lwd = c(2, 2, 1.5, 1.5, 1.5),
         lty = c(1, 2, 3, 3, 3), bty = "n")
}

# KDE: kappa
plot_kde(kappa_hat_euler, kappa_hat_exact,
         se_kappa_euler, se_kappa_exact,
         kappa_true, "\u03ba", "\u03ba\u0302",
         expression(hat(kappa)))

# KDE: theta
plot_kde(theta_hat_euler, theta_hat_exact,
         se_theta_euler, se_theta_exact,
         theta_true, "\u03b8", "\u03b8\u0302",
         expression(hat(theta)))

# KDE: sigma
plot_kde(sigma_hat_euler, sigma_hat_exact,
         se_sigma_euler, se_sigma_exact,
         sigma_true, "\u03c3", "\u03c3\u0302",
         expression(hat(sigma)))


########################################################################################
# Scenario 2 & 4: Euler only (Exact MLE failed numerically for N=10)
cat("Note: Exact MLE failed for N=10 (expBes overflow). Euler only.\n")

dk_e <- density(kappa_hat_euler)
plot(dk_e, main = paste0("CIR Euler only  —  \u03ba\u0302  (\u03ba=2, \u03b8=1, \u03c3=0.5, M=", M, ", N=", N, ")"),
     font.main=1, xlab=expression(hat(kappa)), ylab="Density",
     col="steelblue", lwd=2)
abline(v=kappa_true, col="black", lwd=1.5, lty=3)
legend("topright",
       legend=c("Euler \u2014 KDE", paste("True value  \u03ba =", kappa_true)),
       col=c("steelblue","black"), lwd=c(2,1.5), lty=c(1,3), bty="n")

dt2_e <- density(theta_hat_euler)
plot(dt2_e, main = paste0("CIR Euler only  —  \u03b8\u0302  (\u03ba=2, \u03b8=1, \u03c3=0.5, M=", M, ", N=", N, ")"),
     font.main=1, xlab=expression(hat(theta)), ylab="Density",
     col="forestgreen", lwd=2)
abline(v=theta_true, col="black", lwd=1.5, lty=3)
legend("topright",
       legend=c("Euler \u2014 KDE", paste("True value  \u03b8 =", theta_true)),
       col=c("forestgreen","black"), lwd=c(2,1.5), lty=c(1,3), bty="n")

ds_e <- density(sigma_hat_euler)
plot(ds_e, main = paste0("CIR Euler only  —  \u03c3\u0302  (\u03ba=2, \u03b8=1, \u03c3=0.5, M=", M, ", N=", N, ")"),
     font.main=1, xlab=expression(hat(sigma)), ylab="Density",
     col="darkorange", lwd=2)
abline(v=sigma_true, col="black", lwd=1.5, lty=3)
legend("topright",
       legend=c("Euler \u2014 KDE", paste("True value  \u03c3 =", sigma_true)),
       col=c("darkorange","black"), lwd=c(2,1.5), lty=c(1,3), bty="n")
########################################################################################


#'*----------------------------------------------------------*
#'*--- Reliability metrics ----------------------------------*
#'*----------------------------------------------------------*

# Summary statistics
# Euler
summary(kappa_hat_euler)
summary(theta_hat_euler)
summary(sigma_hat_euler)
# Exact
summary(kappa_hat_exact)
summary(theta_hat_exact)
summary(sigma_hat_exact)

# Bias, SE, RMSE
bias_k_e <- mean(kappa_hat_euler) - kappa_true
bias_t_e <- mean(theta_hat_euler)  - theta_true
bias_s_e <- mean(sigma_hat_euler)  - sigma_true

bias_k_x <- mean(kappa_hat_exact) - kappa_true
bias_t_x <- mean(theta_hat_exact)  - theta_true
bias_s_x <- mean(sigma_hat_exact)  - sigma_true

se_k_e <- sd(kappa_hat_euler); se_t_e <- sd(theta_hat_euler); se_s_e <- sd(sigma_hat_euler)
se_k_x <- sd(kappa_hat_exact); se_t_x <- sd(theta_hat_exact); se_s_x <- sd(sigma_hat_exact)

rmse_k_e <- sqrt(bias_k_e^2 + se_k_e^2)
rmse_t_e <- sqrt(bias_t_e^2 + se_t_e^2)
rmse_s_e <- sqrt(bias_s_e^2 + se_s_e^2)

rmse_k_x <- sqrt(bias_k_x^2 + se_k_x^2)
rmse_t_x <- sqrt(bias_t_x^2 + se_t_x^2)
rmse_s_x <- sqrt(bias_s_x^2 + se_s_x^2)

# Bias, SE, RMSE
# Euler
bias_k_e; bias_t_e; bias_s_e
se_k_e;   se_t_e;   se_s_e
rmse_k_e; rmse_t_e; rmse_s_e

# Exact
bias_k_x; bias_t_x; bias_s_x
se_k_x;   se_t_x;   se_s_x
rmse_k_x; rmse_t_x; rmse_s_x

# Empirical 95% CI
ci_k_e <- quantile(kappa_hat_euler, c(0.025, 0.975))
ci_t_e <- quantile(theta_hat_euler,  c(0.025, 0.975))
ci_s_e <- quantile(sigma_hat_euler,  c(0.025, 0.975))

ci_k_x <- quantile(kappa_hat_exact, c(0.025, 0.975))
ci_t_x <- quantile(theta_hat_exact,  c(0.025, 0.975))
ci_s_x <- quantile(sigma_hat_exact,  c(0.025, 0.975))

# Euler
ci_k_e; ci_t_e; ci_s_e
# Exact
ci_k_x; ci_t_x; ci_s_x

# Var-Cov matrices
cov(cbind(kappa_hat_euler, theta_hat_euler, sigma_hat_euler))
cov(cbind(kappa_hat_exact, theta_hat_exact, sigma_hat_exact))


#'*----------------------------------------------------------*
#'*--- Consistency: Euler vs Exact — CIR -------------------*
#'*--- Single path, increasing horizon T -------------------*
#'*----------------------------------------------------------*

set.seed(123)
T_long <- 500
N_long <- round(T_long / dt)

X_long <- sde.sim(model = "CIR", theta = theta_sde,
                  X0 = X0, N = N_long, delta = dt)

t_seq <- seq(2, T_long, by = 0.5)

#'*--- kappa ---*
kappa_seq_euler <- numeric(length(t_seq))
kappa_seq_exact <- numeric(length(t_seq))

for (j in seq_along(t_seq)) {
  n_j <- round(t_seq[j] / dt)
  X <- ts(X_long[1:(n_j + 1)], deltat = dt)
  
  fit_e <- tryCatch(
    mle(CIR.Euler.lik,
        start = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower = c(0.001, 0.001, 0.001),
        upper = c(50, 10, 10)),
    error = function(e) NULL)
  
  fit_x <- tryCatch(
    mle(CIR.lik,
        start  = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower = c(0.001, 0.001, 0.001),
        upper = c(50, 10, 10)),
    error = function(e) NULL)
  
  if (!is.null(fit_e)) kappa_seq_euler[j] <- coef(fit_e)["kappa"]
  if (!is.null(fit_x)) kappa_seq_exact[j] <- coef(fit_x)["kappa"]
}

ok_e_k <- kappa_seq_euler != 0; ok_x_k <- kappa_seq_exact != 0
t_ok_e_k <- t_seq[ok_e_k]; kappa_ok_euler <- kappa_seq_euler[ok_e_k]
t_ok_x_k <- t_seq[ok_x_k]; kappa_ok_exact <- kappa_seq_exact[ok_x_k]

#'*--- Consistency plot: kappa ---*
ylim_k <- range(kappa_ok_euler, kappa_ok_exact, kappa_true) * c(0.95, 1.05)

plot(t_ok_e_k, kappa_ok_euler,
     type = "l", lwd = 1.5, col = "steelblue",
     ylim = ylim_k,
     main = paste0("CIR \u2014 Consistency of \u03ba\u0302",
                   "  (\u03ba = ", kappa_true,
                   ",  \u03b8 = ", theta_true,
                   ",  \u03c3 = ", sigma_true, ")"),
     font.main = 1,
     xlab = "Observation horizon  T",
     ylab = expression(hat(kappa)))
lines(t_ok_x_k, kappa_ok_exact,
      col = "forestgreen", lwd = 1.5, lty = 2)
abline(h = kappa_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c(expression(hat(kappa)[Euler] ~ "(single path)"),
                  expression(hat(kappa)[Exact] ~ "(single path)"),
                  paste("True value  \u03ba =", kappa_true)),
       col = c("steelblue", "forestgreen", "black"),
       lwd = c(1.5, 1.5, 1.5), lty = c(1, 2, 3), bty = "n")


#'*--- theta ---*
theta_seq_euler <- numeric(length(t_seq))
theta_seq_exact <- numeric(length(t_seq))

for (j in seq_along(t_seq)) {
  n_j <- round(t_seq[j] / dt)
  X <- ts(X_long[1:(n_j + 1)], deltat = dt)
  
  fit_e <- tryCatch(
    mle(CIR.Euler.lik,
        start = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower = c(0.001, 0.001, 0.001),
        upper = c(50, 10, 10)),
    error = function(e) NULL)
  
  fit_x <- tryCatch(
    mle(CIR.lik,
        start = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower = c(0.001, 0.001, 0.001),
        upper = c(50, 10, 10)),
    error = function(e) NULL)
  
  if (!is.null(fit_e)) theta_seq_euler[j] <- coef(fit_e)["theta"]
  if (!is.null(fit_x)) theta_seq_exact[j] <- coef(fit_x)["theta"]
}

ok_e_t <- theta_seq_euler != 0; ok_x_t <- theta_seq_exact != 0
t_ok_e_t <- t_seq[ok_e_t]; theta_ok_euler <- theta_seq_euler[ok_e_t]
t_ok_x_t <- t_seq[ok_x_t]; theta_ok_exact <- theta_seq_exact[ok_x_t]

#'*--- Consistency plot: theta ---*
ylim_t <- range(theta_ok_euler, theta_ok_exact, theta_true) * c(0.95, 1.05)

plot(t_ok_e_t, theta_ok_euler,
     type = "l", lwd = 1.5, col = "steelblue",
     ylim = ylim_t,
     main = paste0("CIR \u2014 Consistency of \u03b8\u0302",
                   "  (\u03ba = ", kappa_true,
                   ",  \u03b8 = ", theta_true,
                   ",  \u03c3 = ", sigma_true, ")"),
     font.main = 1,
     xlab = "Observation horizon  T",
     ylab = expression(hat(theta)))
lines(t_ok_x_t, theta_ok_exact,
      col = "forestgreen", lwd = 1.5, lty = 2)
abline(h = theta_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c(expression(hat(theta)[Euler] ~ "(single path)"),
                  expression(hat(theta)[Exact] ~ "(single path)"),
                  paste("True value  \u03b8 =", theta_true)),
       col = c("steelblue", "forestgreen", "black"),
       lwd = c(1.5, 1.5, 1.5), lty = c(1, 2, 3), bty = "n")


#'*--- sigma ---*
sigma_seq_euler <- numeric(length(t_seq))
sigma_seq_exact <- numeric(length(t_seq))

for (j in seq_along(t_seq)) {
  n_j <- round(t_seq[j] / dt)
  X <- ts(X_long[1:(n_j + 1)], deltat = dt)
  
  fit_e <- tryCatch(
    mle(CIR.Euler.lik,
        start = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower = c(0.001, 0.001, 0.001),
        upper = c(50, 10, 10)),
    error = function(e) NULL)
  
  fit_x <- tryCatch(
    mle(CIR.lik,
        start = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower = c(0.001, 0.001, 0.001),
        upper = c(50, 10, 10)),
    error = function(e) NULL)
  
  if (!is.null(fit_e)) sigma_seq_euler[j] <- coef(fit_e)["sigma"]
  if (!is.null(fit_x)) sigma_seq_exact[j] <- coef(fit_x)["sigma"]
}

ok_e_s <- sigma_seq_euler != 0; ok_x_s <- sigma_seq_exact != 0
t_ok_e_s <- t_seq[ok_e_s]; sigma_ok_euler <- sigma_seq_euler[ok_e_s]
t_ok_x_s <- t_seq[ok_x_s]; sigma_ok_exact <- sigma_seq_exact[ok_x_s]

#'*--- Consistency plot: sigma ---*
ylim_s <- range(sigma_ok_euler, sigma_ok_exact, sigma_true) * c(0.95, 1.05)

plot(t_ok_e_s, sigma_ok_euler,
     type = "l", lwd = 1.5, col = "steelblue",
     ylim = ylim_s,
     main = paste0("CIR \u2014 Consistency of \u03c3\u0302",
                   "  (\u03ba = ", kappa_true,
                   ",  \u03b8 = ", theta_true,
                   ",  \u03c3 = ", sigma_true, ")"),
     font.main = 1,
     xlab = "Observation horizon  T",
     ylab = expression(hat(sigma)))
lines(t_ok_x_s, sigma_ok_exact,
      col = "forestgreen", lwd = 1.5, lty = 2)
abline(h = sigma_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c(expression(hat(sigma)[Euler] ~ "(single path)"),
                  expression(hat(sigma)[Exact] ~ "(single path)"),
                  paste("True value  \u03c3 =", sigma_true)),
       col = c("steelblue", "forestgreen", "black"),
       lwd = c(1.5, 1.5, 1.5), lty = c(1, 2, 3), bty = "n")

# All parameters defined once above: kappa_true, theta_true, sigma_true, X0, N, dt, M
# Re-run the full script to update all simulations, plots and metrics
# Four scenarios: change N and M at the top and re-run:
# Scenario 1: N=250, M=500  --  small Dt, large M (reference)
# Scenario 2: N=10,  M=500  --  large Dt, large M (Euler bias visible)
# Scenario 3: N=250, M=30   --  small Dt, small M (sampling variability)
# Scenario 4: N=10,  M=30   --  large Dt, small M (combined effects)