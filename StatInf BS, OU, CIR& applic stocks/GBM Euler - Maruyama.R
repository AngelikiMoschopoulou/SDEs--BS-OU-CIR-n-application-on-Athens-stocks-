#'*----------------------------------------------------------*
#'*--- Euler-Maruyama Approximate Likelihood Inference ------*
#'*--- Model: Geometric Brownian Motion (GBM) ---------------*
#'*----------------------------------------------------------*
# Iacus (2008), Section 3.2.1
# dXt = a*Xt*dt + sigma*Xt*dWt
# Euler approximate transition density (eq. 3.15)
# Joint estimation of (a, sigma) via EULERloglik (Appendix B)
# Comparison with exact MLE of Section 5.1.1

library(stats4)
library(sde)

set.seed(123)
a_true <- 2
sigma_true <- 0.25
X0 <- 1
N <- 250
dt <- 1/N
M <- 30

#'*--- Exact log-likelihood — GBM (Section 5.1.1) ---*
dcBS <- function(x, t, x0, theta, log = TRUE){
  ml <- log(x0) + (theta[1] - theta[2]^2/2) * t
  sl <- sqrt(t) * theta[2]
  lik <- dlnorm(x, meanlog = ml, sdlog = sl, log = TRUE)
  if(!log) lik <- exp(lik)
  lik
}

BS.lik <- function(a, sigma){
  n <- length(X)
  dt <- deltat(X)
  -sum(dcBS(x = X[2:n], t = dt, x0 = X[1:(n-1)],
            theta = c(a, sigma), log = TRUE))
}

#'*--- Euler drift and diffusion - required format (t, x, theta) ---*
#Iacus(2008), Appendix B, p.244
d_GBM <- function(t, x, theta) theta[1] * x   #b(x,theta) = a*x
s_GBM <- function(t, x, theta) theta[2] * x   #sigma(x,theta) = sigma*x

#'*--- Negative Euler pseudo-log-likelihood ---*
# sigma(x)=sigma*x depends on x -> full pseudo-likelihood required
# (Iacus, 2008, Section 3.2.1)
Euler.lik.GBM <- function(a, sigma){
  -EULERloglik(X, theta = c(a, sigma),
               d = d_GBM, s = s_GBM, log = TRUE)
}


#M repetitions: simulate --> estimate --> store
a_hat_euler <- numeric(M)
sigma_hat_euler <- numeric(M)
a_hat_exact <- numeric(M)
sigma_hat_exact <- numeric(M)

for(m in 1:M){
  
  X <- sde.sim(model = "BS",
               theta = c(a_true, sigma_true),
               X0 = X0, N = N, delta = dt)
  
  # Euler pseudo-MLE
  fit_euler <- tryCatch(
    mle(Euler.lik.GBM,
        start  = list(a = 0.5, sigma = 0.5),
        method = "L-BFGS-B",lower  = c(-10, 0.001)),
    error = function(e) NULL)
  
  # Exact MLE
  fit_exact <- tryCatch(
    mle(BS.lik,
        start  = list(a = 0.5, sigma = 0.5),
        method = "L-BFGS-B",lower  = c(-10, 0.001)),
    error = function(e) NULL)
  
  if(!is.null(fit_euler)){
    a_hat_euler[m] <- coef(fit_euler)["a"]
    sigma_hat_euler[m] <- coef(fit_euler)["sigma"]
  }
  if(!is.null(fit_exact)){
    a_hat_exact[m] <- coef(fit_exact)["a"]
    sigma_hat_exact[m] <- coef(fit_exact)["sigma"]
  }
}

#only successful estimations 
ok_euler <- a_hat_euler != 0
a_hat_euler <- a_hat_euler[ok_euler]
sigma_hat_euler <- sigma_hat_euler[ok_euler]

ok_exact <- a_hat_exact != 0
a_hat_exact <- a_hat_exact[ok_exact]
sigma_hat_exact <- sigma_hat_exact[ok_exact]

#'*--- Asymptotic SD for KDE overlay ---*
#Exact:closed-form
se_a_theor <- sqrt(sigma_true^2 / (N * dt))   # SE(â) = sigma/sqrt(T)
se_s_theor <- sigma_true / sqrt(2 * N)         # SE(σ̂) = sigma/sqrt(2N)
#Euler:no closed-form available — empirical SD from M fits
se_a_euler <- sd(a_hat_euler)
se_s_euler <- sd(sigma_hat_euler)

#'*----------------------------------------------------------*
#'*--- KDE plots: Euler vs Exact --- â ----------------------*
#'*----------------------------------------------------------*
da_euler <- density(a_hat_euler)
da_exact <- density(a_hat_exact)

plot(da_euler,
     main = paste0("GBM \u2014 Empirical Distribution of \u00e2",
                   "  (a = ", a_true, ",  \u03c3 = ", sigma_true,
                   ",  M = ", M, ",  N = ", N, ")"),
     font.main = 1,
     xlab = expression(hat(a)), ylab = "Density",
     col = "steelblue", lwd = 2,
     ylim = c(0, max(da_euler$y, da_exact$y,
                     dnorm(a_true, a_true, se_a_theor),
                     dnorm(a_true, a_true, se_a_euler)) * 1.15))
lines(da_exact$x, da_exact$y,
      col = "forestgreen", lwd = 2, lty = 2)
lines(da_euler$x,
      dnorm(da_euler$x, mean = a_true, sd = se_a_euler),
      col = "steelblue", lwd = 1.5, lty = 3)
lines(da_exact$x,
      dnorm(da_exact$x, mean = a_true, sd = se_a_theor),
      col = "forestgreen", lwd = 1.5, lty = 3)
abline(v = a_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Euler \u2014 KDE",
                  "Exact \u2014 KDE",
                  "Euler \u2014 Asymptotic normal (empirical SD)",
                  "Exact \u2014 Asymptotic normal (theoretical SD)",
                  paste("True value  a =", a_true)),
       col = c("steelblue","forestgreen","steelblue","forestgreen","black"),
       lwd = c(2, 2, 1.5, 1.5, 1.5),
       lty = c(1, 2, 3, 3, 3), bty = "n")

#'*--- KDE plots: Euler vs Exact --- σ̂ ----------------------*
ds_euler <- density(sigma_hat_euler)
ds_exact <- density(sigma_hat_exact)

plot(ds_euler,
     main = paste0("GBM \u2014 Empirical Distribution of \u03c3\u0302",
                   "  (a = ", a_true, ",  \u03c3 = ", sigma_true,
                   ",  M = ", M, ",  N = ", N, ")"),
     font.main = 1,
     xlab = expression(hat(sigma)), ylab = "Density",
     col  = "steelblue", lwd = 2,
     ylim = c(0, max(ds_euler$y, ds_exact$y,
                     dnorm(sigma_true, sigma_true, se_s_theor),
                     dnorm(sigma_true, sigma_true, se_s_euler)) * 1.15))
lines(ds_exact$x, ds_exact$y,
      col = "forestgreen", lwd = 2, lty = 2)
lines(ds_euler$x,
      dnorm(ds_euler$x, mean = sigma_true, sd = se_s_euler),
      col = "steelblue", lwd = 1.5, lty = 3)
lines(ds_exact$x,
      dnorm(ds_exact$x, mean = sigma_true, sd = se_s_theor),
      col = "forestgreen", lwd = 1.5, lty = 3)
abline(v = sigma_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Euler \u2014 KDE",
                  "Exact \u2014 KDE",
                  "Euler \u2014 Asymptotic normal (empirical SD)",
                  "Exact \u2014 Asymptotic normal (theoretical SD)",
                  paste("True value  \u03c3 =", sigma_true)),
       col = c("steelblue","forestgreen","steelblue","forestgreen","black"),
       lwd = c(2, 2, 1.5, 1.5, 1.5),
       lty = c(1, 2, 3, 3, 3), bty = "n")


#'*--- Reliability metrics ----------------------------------*
# Summary statistics 
#Euler
summary(a_hat_euler); summary(sigma_hat_euler)
#Exact
summary(a_hat_exact); summary(sigma_hat_exact)

bias_a_euler <- mean(a_hat_euler) - a_true
bias_s_euler <- mean(sigma_hat_euler) - sigma_true
bias_a_exact <- mean(a_hat_exact) - a_true
bias_s_exact <- mean(sigma_hat_exact) - sigma_true

se_a_e <- sd(a_hat_euler); se_s_e <- sd(sigma_hat_euler)
se_a_x <- sd(a_hat_exact); se_s_x <- sd(sigma_hat_exact)

rmse_a_euler <- sqrt(bias_a_euler^2 + se_a_e^2)
rmse_s_euler <- sqrt(bias_s_euler^2 + se_s_e^2)
rmse_a_exact <- sqrt(bias_a_exact^2 + se_a_x^2)
rmse_s_exact <- sqrt(bias_s_exact^2 + se_s_x^2)

# Bias, SE, RMSE
# Euler
bias_a_euler; bias_s_euler
se_a_e; se_s_e
rmse_a_euler; rmse_s_euler

#Exact
bias_a_exact; bias_s_exact
se_a_x; se_s_x
rmse_a_exact; rmse_s_exact

# Empirical 95% CI
ci_a_euler <- quantile(a_hat_euler, c(0.025, 0.975))
ci_s_euler <- quantile(sigma_hat_euler, c(0.025, 0.975))
ci_a_exact <- quantile(a_hat_exact, c(0.025, 0.975))
ci_s_exact <- quantile(sigma_hat_exact, c(0.025, 0.975))
#Euler
ci_a_euler; ci_s_euler
#Exact
ci_a_exact; ci_s_exact

#Var-Cov matrices
cov(cbind(a_hat_euler, sigma_hat_euler))
cov(cbind(a_hat_exact, sigma_hat_exact))

# All parameters defined once above: a_true, sigma_true, X0, N, dt, M
# Re-run the full script to update all simulations, plots and metrics



#'*----------------------------------------------------------*
#'*--- Validation: qmle (yuima package) ---------------------*
#'*----------------------------------------------------------*
#Iacus & Yoshida (2018), Section 2.4.1
library(yuima)
set.seed(123)

gbm_model <- setModel(drift = "a * x", diffusion = "sigma * x")  #(Iacus Yuima, p.92)
samp <- setSampling(Terminal = N * dt, n = N)  #Sampling
 
a_hat_yuima <- numeric(M)
sigma_hat_yuima <- numeric(M)

for(m in 1:M){
  #Simulate GBM path
  yuima_sim <- simulate(gbm_model,xinit = X0,
                        true.parameter = list(a = a_true, sigma = sigma_true),
                        sampling = samp)
  
  # QMLE = Euler pseudo-MLE (Iacus Yuima, p.93)
  fit_y <- tryCatch(
    qmle(yuima_sim,
         start = list(a = 0.5,sigma = 0.5),
         lower = list(a = -10,sigma = 0.001),
         upper = list(a = 10, sigma = 10)),
    error = function(e) NULL)
  
  if(!is.null(fit_y)){
    a_hat_yuima[m] <- coef(fit_y)["a"]
    sigma_hat_yuima[m] <- coef(fit_y)["sigma"]
  }
}

#only successful estimations 
ok_yuima <- a_hat_yuima != 0
a_hat_yuima <- a_hat_yuima[ok_yuima]
sigma_hat_yuima <- sigma_hat_yuima[ok_yuima]

#Reliability metrics — yuima
#Validation: yuima qmle
summary(a_hat_yuima); summary(sigma_hat_yuima)

bias_a_y <- mean(a_hat_yuima) - a_true
bias_s_y <- mean(sigma_hat_yuima) - sigma_true
se_a_y <- sd(a_hat_yuima)
se_s_y <- sd(sigma_hat_yuima)
rmse_a_y <- sqrt(bias_a_y^2 + se_a_y^2)
rmse_s_y <- sqrt(bias_s_y^2 + se_s_y^2)

bias_a_y; bias_s_y
se_a_y; se_s_y
rmse_a_y; rmse_s_y

ci_a_y <- quantile(a_hat_yuima, c(0.025, 0.975))
ci_s_y <- quantile(sigma_hat_yuima, c(0.025, 0.975))
ci_a_y; ci_s_y

cov(cbind(a_hat_yuima, sigma_hat_yuima))

# Comparison: sde (EULERloglik) vs yuima (qmle)
#Comparison: sde vs yuima 
cat("Mean â   — sde:", round(mean(a_hat_euler), 6),
    "  yuima:", round(mean(a_hat_yuima), 6), "\n")
cat("Mean σ̂   — sde:", round(mean(sigma_hat_euler), 6),
    "  yuima:", round(mean(sigma_hat_yuima), 6), "\n")
cat("SE â     — sde:", round(se_a_e, 6),
    "  yuima:", round(se_a_y, 6), "\n")
cat("SE σ̂     — sde:", round(se_s_e, 6),
    "  yuima:", round(se_s_y, 6), "\n")

# All parameters can be modified above (a_true, sigma_true, X0, N, dt, M)
# Re-run the full script to update simulations and summary accordingly

#'*----------------------------------------------------------*
#'*--- Consistency of Euler vs Exact MLE — GBM --------------*
#'*--- Single path, increasing horizon T --------------------*
#'*----------------------------------------------------------*
# For fixed dt , the Euler pseudo-MLE converges to (e^{a*dt}-1)/dt != a  as n -> inf  (Iacus, 2008, p.125)
# The exact MLE converges to the true value a

set.seed(123)
T_long <- 500
N_long <- round(T_long / dt)

X_long <- sde.sim(model = "BS", theta = c(a_true, sigma_true),
                  X0 = X0, N = N_long,delta = dt)
t_seq <- seq(2, T_long, by = 0.5)

#'*--- α ---*
a_seq_euler <- numeric(length(t_seq))
a_seq_exact <- numeric(length(t_seq))

for(j in seq_along(t_seq)){
  n_j <- round(t_seq[j] / dt)
  X <- ts(X_long[1:(n_j + 1)], deltat = dt)
  
  # Euler pseudo-MLE
  fit_e <- tryCatch(
    mle(Euler.lik.GBM,
        start = list(a = 0.5, sigma = 0.5),
        method = "L-BFGS-B", lower = list(a = -10, sigma = 0.001)),
    error = function(e) NULL)
  
  # Exact MLE
  fit_x <- tryCatch(
    mle(BS.lik,
        start  = list(a = 0.5, sigma = 0.5),
        method = "L-BFGS-B", lower = list(a = -10, sigma = 0.001)),
    error = function(e) NULL)
  
  if(!is.null(fit_e)) a_seq_euler[j] <- coef(fit_e)["a"]
  if(!is.null(fit_x)) a_seq_exact[j] <- coef(fit_x)["a"]
}

#successful fits
ok_e <- a_seq_euler != 0
ok_x <- a_seq_exact != 0
t_ok_e <- t_seq[ok_e]; a_ok_euler <- a_seq_euler[ok_e]
t_ok_x <- t_seq[ok_x]; a_ok_exact <- a_seq_exact[ok_x]

#Theoretical limit of Euler estimator for fixed dt
# hat_a -> (e^{a*dt} - 1) / dt  as n -> inf
euler_limit <- (exp(a_true * dt) - 1) / dt

#'*--- Consistency plot: â ---*
ylim_range <- range(a_ok_euler, a_ok_exact, a_true, euler_limit) * c(0.95, 1.05)

plot(t_ok_e, a_ok_euler,
     type = "l", lwd = 1.5, col = "steelblue",
     ylim = ylim_range,
     main = paste0("GBM \u2014 Consistency of \u00e2",
                   "  (a = ", a_true, ",  \u03c3 = ", sigma_true, ")"),
     font.main = 1,
     xlab = "Observation horizon  T",
     ylab = expression(hat(a)))
lines(t_ok_x, a_ok_exact,
      col = "forestgreen", lwd = 1.5, lty = 2)
abline(h = a_true,       col = "black",  lwd = 1.5, lty = 3)
abline(h = euler_limit,  col = "darkred", lwd = 1.5, lty = 4)
legend("topright",
       legend = c(expression(hat(a)[Euler] ~ "(single path)"),
                  expression(hat(a)[Exact] ~ "(single path)"),
                  paste("True value  a =", a_true),
                  paste0("Euler limit  (e^{a\u0394}-1)/\u0394 = ",
                         round(euler_limit, 5))),
       col = c("steelblue","forestgreen","black","darkred"),
       lwd = c(1.5, 1.5, 1.5, 1.5),
       lty = c(1, 2, 3, 4), bty = "n")


#'*--- σ ---*
sigma_seq_euler <- numeric(length(t_seq))
sigma_seq_exact <- numeric(length(t_seq))

for(j in seq_along(t_seq)){
  n_j <- round(t_seq[j] / dt)
  X <- ts(X_long[1:(n_j + 1)], deltat = dt)
  
  fit_e <- tryCatch(
    mle(Euler.lik.GBM,
        start  = list(a = 0.5, sigma = 0.5),
        method = "L-BFGS-B",
        lower  = list(a = -10, sigma = 0.001)),
    error = function(e) NULL)
  
  fit_x <- tryCatch(
    mle(BS.lik,
        start  = list(a = 0.5, sigma = 0.5),
        method = "L-BFGS-B",
        lower = list(a = -10, sigma = 0.001)),
    error = function(e) NULL)
  
  if(!is.null(fit_e)) sigma_seq_euler[j] <- coef(fit_e)["sigma"]
  if(!is.null(fit_x)) sigma_seq_exact[j] <- coef(fit_x)["sigma"]
}

ok_e_s <- sigma_seq_euler != 0
ok_x_s <- sigma_seq_exact != 0
t_ok_e_s <- t_seq[ok_e_s]; sigma_ok_euler <- sigma_seq_euler[ok_e_s]
t_ok_x_s <- t_seq[ok_x_s]; sigma_ok_exact <- sigma_seq_exact[ok_x_s]

#'*--- Consistency plot: σ̂ ---*
ylim_range_s <- range(sigma_ok_euler, sigma_ok_exact, sigma_true) * c(0.95, 1.05)

plot(t_ok_e_s, sigma_ok_euler,
     type = "l", lwd = 1.5, col = "steelblue",
     ylim = ylim_range_s,
     main = paste0("GBM \u2014 Consistency of \u03c3\u0302",
                   "  (a = ", a_true, ",  \u03c3 = ", sigma_true, ")"),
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

# All parameters defined once above: a_true, sigma_true, X0, N, dt
# Re-run to update consistency plots
