#'*----------------------------------------------------------*
#'*--- Euler-Maruyama Approximate Likelihood Inference ------*
#'*--- Model: Ornstein-Uhlenbeck (OU) -----------------------*
#'*----------------------------------------------------------*
# Iacus (2008), Section 3.2.1
# dXt = kappa*(theta - Xt)*dt + sigma*dWt
# Additive noise: sigma(x) = sigma (constant)
# Drift parameters (kappa, theta) estimated via simplified pseudo-log-likelihood Q_n (Iacus, 2008, eq. 3.16)
# Diffusion parameter sigma estimated independently via quadratic variation estimator (Iacus, 2008, eq. 3.17)
# Comparison with exact MLE of Section 5.1.2

library(stats4)
library(sde)

set.seed(123)
kappa_true <- 2
theta_true <- 1
sigma_true <- 0.5
X0 <- 0
N <- 10
dt <- 1/N
M <- 30


#'*--- Exact log-likelihood OU (Section 5.1.2) ---*
OU.lik <- function(kappa, theta, sigma){
  n <- length(X)
  dt_ <- deltat(X)
  -sum(dcOU(X[2:n], dt_, X[1:(n-1)],
            theta=c(kappa, theta, sigma), log=TRUE))
}

#'*--- Euler drift function required format (t, x, theta) ---*
# Iacus (2008), eq. 3.16 simplified pseudo-likelihood for additive noise: only drift function needed
mydrift <- function(x, theta) theta[1] * (theta[2] - x)  # kappa*(theta-x)

#'*--- Simplified Euler pseudo-log-likelihood Q_n ---*
# Iacus (2008), eq. 3.16
# Valid only for constant diffusion sigma(x) = sigma
dcEuler.OU <- function(x, t, x0, theta, drift) {
  dd <- drift(x0, theta)
  (x - x0) * dd - 0.5 * t * dd^2
}

Euler.lik.OU <- function(kappa, theta) {
  n <- length(X)
  dt_ <- deltat(X)
  -sum(dcEuler.OU(X[2:n], dt_, X[1:(n-1)],
                  c(kappa, theta), mydrift))
}

#'*--- Quadratic variation estimator for sigma ---*
# Iacus (2008), eq. 3.17
# sigma_hat = sqrt( (1/n*dt) * sum((X_i - X_{i-1})^2) )
sigma_hat_qv <- function(X) {
  n <- length(X)
  dt_ <- deltat(X)
  sqrt(mean((X[2:n] - X[1:(n-1)])^2) / dt_)
}

#'*--- M replications: simulate -> estimate -> store ---*
kappa_hat_euler <- numeric(M)
theta_hat_euler <- numeric(M)
sigma_hat_euler <- numeric(M)
kappa_hat_exact <- numeric(M)
theta_hat_exact <- numeric(M)
sigma_hat_exact <- numeric(M)

for (m in 1:M) {
  
  X <- sde.sim(model = "OU",
               theta = c(kappa_true * theta_true,
                         kappa_true,
                         sigma_true),
               X0 = X0, N = N, delta = dt)
  
  # Euler pseudo-MLE: drift parameters via Q_n
  fit_euler <- tryCatch(
    mle(Euler.lik.OU,
        start  = list(kappa = 1, theta = 0.5),
        method = "L-BFGS-B",
        lower  = c(0.001, -10),
        upper  = c(50, 10)),
    error = function(e) NULL)
  
  # Exact MLE: all three parameters jointly
  fit_exact <- tryCatch(
    mle(OU.lik,
        start  = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower  = c(0.001, -10, 0.001),
        upper  = c(50, 10, 10)),
    error = function(e) NULL)
  
  if (!is.null(fit_euler)) {
    kappa_hat_euler[m] <- coef(fit_euler)["kappa"]
    theta_hat_euler[m] <- coef(fit_euler)["theta"]
    sigma_hat_euler[m] <- sigma_hat_qv(X)   # eq. 3.17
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

ok_exact <- kappa_hat_exact != 0
kappa_hat_exact <- kappa_hat_exact[ok_exact]
theta_hat_exact <- theta_hat_exact[ok_exact]
sigma_hat_exact <- sigma_hat_exact[ok_exact]

#'*--- Asymptotic SD for KDE overlay ---*
# Exact: mean vcov(fit) across M fits (no closed form for general OU)
# Euler drift: no closed-form asymptotic SD -> empirical SD
#Sigma (both): empirical SD from M fits !!!!
se_kappa_euler <- sd(kappa_hat_euler)
se_theta_euler <- sd(theta_hat_euler)
se_sigma_euler <- sd(sigma_hat_euler)
se_kappa_exact <- sd(kappa_hat_exact)
se_theta_exact <- sd(theta_hat_exact)
se_sigma_exact <- sd(sigma_hat_exact)

#'*----------------------------------------------------------*
#'*--- KDE plots: Euler vs Exact ---*
#'*----------------------------------------------------------*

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
       main = paste0("OU \u2014 Empirical Distribution of ", par_unicode,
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
         lwd = c(2, 2, 1.5, 1.5, 1.5), lty = c(1, 2, 3, 3, 3), bty = "n")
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

#'*----------------------------------------------------------*
#'*--- Reliability metrics ----------------------------------*
#'*----------------------------------------------------------*

# Summary statistics
#Euler
summary(kappa_hat_euler)
summary(theta_hat_euler)
summary(sigma_hat_euler)
#Exact
summary(kappa_hat_exact)
summary(theta_hat_exact)
summary(sigma_hat_exact)

# Bias, SE, RMSE
bias_k_e <- mean(kappa_hat_euler) - kappa_true
bias_t_e <- mean(theta_hat_euler) - theta_true
bias_s_e <- mean(sigma_hat_euler) - sigma_true

bias_k_x <- mean(kappa_hat_exact) - kappa_true
bias_t_x <- mean(theta_hat_exact) - theta_true
bias_s_x <- mean(sigma_hat_exact) - sigma_true

se_k_e <- sd(kappa_hat_euler); se_t_e <- sd(theta_hat_euler); se_s_e <- sd(sigma_hat_euler)
se_k_x <- sd(kappa_hat_exact); se_t_x <- sd(theta_hat_exact); se_s_x <- sd(sigma_hat_exact)

rmse_k_e <- sqrt(bias_k_e^2 + se_k_e^2)
rmse_t_e <- sqrt(bias_t_e^2 + se_t_e^2)
rmse_s_e <- sqrt(bias_s_e^2 + se_s_e^2)

rmse_k_x <- sqrt(bias_k_x^2 + se_k_x^2)
rmse_t_x <- sqrt(bias_t_x^2 + se_t_x^2)
rmse_s_x <- sqrt(bias_s_x^2 + se_s_x^2)

# Bias, SE, RMSE
#Euler
bias_k_e; bias_t_e; bias_s_e
se_k_e; se_t_e; se_s_e
rmse_k_e; rmse_t_e; rmse_s_e

#Exact
bias_k_x; bias_t_x; bias_s_x
se_k_x; se_t_x; se_s_x
rmse_k_x; rmse_t_x; rmse_s_x

#Empirical 95% CI
ci_k_e <- quantile(kappa_hat_euler, c(0.025, 0.975))
ci_t_e <- quantile(theta_hat_euler, c(0.025, 0.975))
ci_s_e <- quantile(sigma_hat_euler, c(0.025, 0.975))

ci_k_x <- quantile(kappa_hat_exact, c(0.025, 0.975))
ci_t_x <- quantile(theta_hat_exact, c(0.025, 0.975))
ci_s_x <- quantile(sigma_hat_exact, c(0.025, 0.975))

#Euler
ci_k_e; ci_t_e; ci_s_e
#Exact
ci_k_x; ci_t_x; ci_s_x

# Var-Cov matrices
cov(cbind(kappa_hat_euler, theta_hat_euler, sigma_hat_euler))
cov(cbind(kappa_hat_exact, theta_hat_exact, sigma_hat_exact))

# All parameters defined once above: kappa_true, theta_true, sigma_true, X0, N, dt, M
# Re-run the full script to update all simulations, plots and metrics

#'*----------------------------------------------------------*
#'*--- Validation: qmle (yuima package) ---------------------*
#'*----------------------------------------------------------*
# Iacus & Yoshida (2018), Section 2.4.1
library(yuima)
set.seed(123)

ou_model <- setModel(drift = "kappa*(theta - x)", diffusion = "sigma")
samp <- setSampling(Terminal = N * dt, n = N)

kappa_hat_yuima <- numeric(M)
theta_hat_yuima <- numeric(M)
sigma_hat_yuima <- numeric(M)

for (m in 1:M) {
  yuima_sim <- simulate(ou_model,
                        xinit = X0,
                        true.parameter = list(kappa = kappa_true,
                                              theta = theta_true,
                                              sigma = sigma_true),
                        sampling = samp)
  
  fit_y <- tryCatch(
    qmle(yuima_sim,
         start = list(kappa = 1, theta = 0.5, sigma = 0.3),
         lower = list(kappa = 0.001, theta = -10, sigma = 0.001),
         upper = list(kappa = 20, theta = 10, sigma = 5)),
    error = function(e) NULL)
  
  if (!is.null(fit_y)) {
    kappa_hat_yuima[m] <- coef(fit_y)["kappa"]
    theta_hat_yuima[m] <- coef(fit_y)["theta"]
    sigma_hat_yuima[m] <- coef(fit_y)["sigma"]
  }
}

ok_yuima <- kappa_hat_yuima != 0
kappa_hat_yuima <- kappa_hat_yuima[ok_yuima]
theta_hat_yuima <- theta_hat_yuima[ok_yuima]
sigma_hat_yuima <- sigma_hat_yuima[ok_yuima]

# Reliability
#metrics yuima
summary(kappa_hat_yuima); summary(theta_hat_yuima); summary(sigma_hat_yuima)

bias_k_y <- mean(kappa_hat_yuima) - kappa_true
bias_t_y <- mean(theta_hat_yuima) - theta_true
bias_s_y <- mean(sigma_hat_yuima) - sigma_true
se_k_y <- sd(kappa_hat_yuima)
se_t_y <- sd(theta_hat_yuima)
se_s_y <- sd(sigma_hat_yuima)
rmse_k_y <- sqrt(bias_k_y^2 + se_k_y^2)
rmse_t_y <- sqrt(bias_t_y^2 + se_t_y^2)
rmse_s_y <- sqrt(bias_s_y^2 + se_s_y^2)

bias_k_y; bias_t_y; bias_s_y
se_k_y;   se_t_y;   se_s_y
rmse_k_y; rmse_t_y; rmse_s_y

ci_k_y <- quantile(kappa_hat_yuima, c(0.025, 0.975))
ci_t_y <- quantile(theta_hat_yuima, c(0.025, 0.975))
ci_s_y <- quantile(sigma_hat_yuima, c(0.025, 0.975))
ci_k_y; ci_t_y; ci_s_y

cov(cbind(kappa_hat_yuima, theta_hat_yuima, sigma_hat_yuima))

# Comparison: sde (dcEuler + QV) vs yuima (qmle)
cat("Mean \u03ba\u0302  \u2014 sde:", round(mean(kappa_hat_euler), 6),
    "  yuima:", round(mean(kappa_hat_yuima), 6), "\n")
cat("Mean \u03b8\u0302  \u2014 sde:", round(mean(theta_hat_euler), 6),
    "  yuima:", round(mean(theta_hat_yuima), 6), "\n")
cat("Mean \u03c3\u0302  \u2014 sde:", round(mean(sigma_hat_euler), 6),
    "  yuima:", round(mean(sigma_hat_yuima), 6), "\n")
cat("SE \u03ba\u0302    \u2014 sde:", round(se_k_e, 6),
    "  yuima:", round(se_k_y, 6), "\n")
cat("SE \u03b8\u0302    \u2014 sde:", round(se_t_e, 6),
    "  yuima:", round(se_t_y, 6), "\n")
cat("SE \u03c3\u0302    \u2014 sde:", round(se_s_e, 6),
    "  yuima:", round(se_s_y, 6), "\n")

#'*----------------------------------------------------------*
#'*--- Consistency: Euler vs Exact - OU --------------------*
#'*--- Single path, increasing horizon T -------------------*
#'*----------------------------------------------------------*

set.seed(123)
T_long <- 500
N_long <- round(T_long / dt)

X_long <- sde.sim(model = "OU",
                  theta = c(kappa_true * theta_true,
                            kappa_true,
                            sigma_true),
                  X0 = X0, N = N_long, delta = dt)

t_seq <- seq(2, T_long, by = 0.5)

#'*--- kappa ---*
kappa_seq_euler <- numeric(length(t_seq))
kappa_seq_exact <- numeric(length(t_seq))

for (j in seq_along(t_seq)) {
  n_j <- round(t_seq[j] / dt)
  X <- ts(X_long[1:(n_j + 1)], deltat = dt)
  
  fit_e <- tryCatch(
    mle(Euler.lik.OU,
        start = list(kappa = 1, theta = 0.5),
        method = "L-BFGS-B",
        lower = c(0.001, -10), upper = c(50, 10)),
    error = function(e) NULL)
  
  fit_x <- tryCatch(
    mle(OU.lik,
        start = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower = c(0.001, -10, 0.001), upper = c(50, 10, 10)),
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
     main = paste0("OU \u2014 Consistency of \u03ba\u0302",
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
    mle(Euler.lik.OU,
        start = list(kappa = 1, theta = 0.5),
        method = "L-BFGS-B",
        lower = c(0.001, -10), upper = c(50, 10)),
    error = function(e) NULL)
  
  fit_x <- tryCatch(
    mle(OU.lik,
        start = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower = c(0.001, -10, 0.001),upper = c(50, 10, 10)),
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
     main = paste0("OU \u2014 Consistency of \u03b8\u0302",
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
       lwd = c(1.5, 1.5, 1.5),
       lty = c(1, 2, 3), bty = "n")

#'*--- sigma ---*
sigma_seq_euler <- numeric(length(t_seq))
sigma_seq_exact <- numeric(length(t_seq))

for (j in seq_along(t_seq)) {
  n_j <- round(t_seq[j] / dt)
  X   <- ts(X_long[1:(n_j + 1)], deltat = dt)
  
  # Euler: sigma via quadratic variation
  sigma_seq_euler[j] <- sigma_hat_qv(X)
  
  fit_x <- tryCatch(
    mle(OU.lik,
        start = list(kappa = 1, theta = 0.5, sigma = 0.3),
        method = "L-BFGS-B",
        lower = c(0.001, -10, 0.001), upper = c(50, 10, 10)),
    error = function(e) NULL)
  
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
     main = paste0("OU \u2014 Consistency of \u03c3\u0302",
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
       lwd = c(1.5, 1.5, 1.5),
       lty = c(1, 2, 3), bty = "n")

# All parameters defined once above: kappa_true, theta_true, sigma_true, X0, N, dt, M
# Re-run the full script to update all simulations, plots and metrics
