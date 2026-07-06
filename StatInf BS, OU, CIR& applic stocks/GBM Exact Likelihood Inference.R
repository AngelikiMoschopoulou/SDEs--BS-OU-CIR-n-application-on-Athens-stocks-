#'*-------------------------------------------------*
#'*---------- Statistical Inference — GBM ----------*
#'*------  Exact Likelihood Inference --------------*
#'*--- Model: Geometric Brownian Motion (GBM) ------*
#'* GBM: MLE estimators*

#'*----------------------------------------------------------*
#'*---------- Distribution of MLE estimators — GBM ----------*
#'*----------------------------------------------------------*
# Iacus (2008), Section 3.1.2, pg. 118
# dXt = a*Xt*dt + sigma*Xt*dWt

library(stats4)
library(sde)

set.seed(123)
a_true <- 0.08
sigma_true <- 0.25
X0 <- 1
N <- 250
dt <- 1/N
M <- 30

# Conditional log-density of GBM
dcBS <- function(x, t, x0, theta, log = TRUE){
  ml <- log(x0) + (theta[1] - theta[2]^2/2)*t
  sl <- sqrt(t)*theta[2]
  lik <- dlnorm(x, meanlog = ml, sdlog = sl, log = TRUE)
  if(!log) lik <- exp(lik)
  lik
  }
# Negative log-likelihood of the full path
BS.lik <- function(a, sigma){
  n <- length(X)
  dt <- deltat(X)
  -sum(dcBS(x = X[2:n], t = dt, x0 = X[1:(n-1)],
            theta = c(a, sigma), log = TRUE))
}

# M repetitions: simulate --> estimate --> store
a_hat <- numeric(M)
sigma_hat <- numeric(M)
for(m in 1:M){
  X <- sde.sim(model = "BS", theta = c(a_true, sigma_true),
               X0 = X0, N = N, delta = dt)
  fit <- tryCatch(
    mle(BS.lik, start = list(a = 0.5, sigma = 0.5),
        method = "L-BFGS-B", 
        lower = c(-Inf, 0.001)),
    error = function(e) NULL)
  if(!is.null(fit)){
    a_hat[m] <- coef(fit)["a"]
    sigma_hat[m] <- coef(fit)["sigma"]}
}

#only successful estimations
ok <- sigma_hat != 0    #unsuccessful estimation has sigma_hat = 0
a_hat <- a_hat[ok]
sigma_hat <- sigma_hat[ok]

title_a <- paste0("GBM \u2014 Empirical Distribution of MLE Estimator a\u0302","  (a = ", a_true,
                  ",  \u03c3 = ", sigma_true,",  M = ", M,",  N = ", N, ")")
title_s <- paste0("GBM \u2014 Empirical Distribution of MLE Estimator \u03c3\u0302",
                  "  (a = ", a_true,",  \u03c3 = ", sigma_true,",  M = ", M,",  N = ", N, ")")

#'*--- Empirical distribution of â ---*
se_a_theor <- sqrt(sigma_true^2 / (N * dt)) # σ/√(NΔt) = σ/√T
da <- density(a_hat)
plot(da,
     main = title_a, font.main = 1,
     xlab = expression(hat(a)),
     ylab = "Density",ylim  = c(0, 2),
     col = "steelblue", lwd = 2)
lines(da$x,
      dnorm(da$x, mean = a_true, sd = se_a_theor),
      col = "darkred", lwd = 2, lty = 2)
abline(v = a_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical density (KDE)",
                  "Asymptotic normal",
                  paste("True value  a =", a_true)),
       col = c("steelblue", "darkred", "black"),
       lwd = c(2, 2, 1.5),lty = c(1, 2, 3),bty = "n")

#'*--- Empirical distribution of σ̂ ---*
se_s_theor <- sigma_true / sqrt(2 * N)   # √(2σ⁴/N)
ds <- density(sigma_hat)
plot(ds,
     main = title_s, font.main = 1,
     xlab = expression(hat(sigma)),
     ylab = "Density", ylim  = c(0, 50),
     col = "darkorange", lwd = 2)
lines(ds$x,
      dnorm(ds$x, mean = sigma_true, sd = se_s_theor),
      col = "darkred", lwd = 2, lty = 2)
abline(v = sigma_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical density (KDE)",
                  "Asymptotic normal",
                  paste("True value  σ =", sigma_true)),
       col = c("darkorange", "darkred", "black"),
       lwd = c(2, 2, 1.5), lty = c(1, 2, 3),bty = "n")

#Reliability of MLE estimators
summary(a_hat)
summary(sigma_hat)
bias_a <- mean(a_hat) - a_true
bias_s <- mean(sigma_hat) - sigma_true
se_a <- sd(a_hat)
se_s <- sd(sigma_hat)
rmse_a <- sqrt(bias_a^2 + se_a^2)
rmse_s <- sqrt(bias_s^2 + se_s^2)
bias_a; bias_s
se_a; se_s
rmse_a; rmse_s
a_true; sigma_true
mean(a_hat) ;mean(sigma_hat)

cov(cbind(a_hat, sigma_hat)) #Var-Cov
# empirical  95% CI
ci_a <- quantile(a_hat, c(0.025, 0.975))
ci_s <- quantile(sigma_hat, c(0.025, 0.975))
ci_a; ci_s




# All parameters (a_true, sigma_true, X0, N, dt, M) can be modified above
# Re-run the full script to update simulations, plots and summary accordingly



#'*----------------------------------------------------------*
#'*---------- Consistency of MLE estimators — GBM -----------*
#'*----------------------------------------------------------*

# As T = N*dt increases, MLE estimators converge to the true values
# One long path (T = 100): MLE applied to growing sub-paths

set.seed(123)
T_long <- 300                     
N_long <- round(T_long / dt) #25000 = 100 / 0.004

X_long <- sde.sim(model = "BS", theta = c(a_true, sigma_true),
                  X0 = X0, N = N_long, delta = dt) #25001 'items'

t_seq <- seq(2, T_long, by = 0.5)
a_seq <- numeric(length(t_seq))
sigma_seq <- numeric(length(t_seq))

for(j in seq_along(t_seq)){
  n_j <- round(t_seq[j] / dt)
  X <- ts(X_long[1:(n_j + 1)], deltat = dt)
  fit <- tryCatch(
    mle(BS.lik,
        start  = list(a = 0.5, sigma = 0.5),
        method = "L-BFGS-B",
        lower  = c(-Inf, 0.001)),
    error = function(e) NULL)
  if(!is.null(fit)){
    a_seq[j] <- coef(fit)["a"]
    sigma_seq[j] <- coef(fit)["sigma"]}
}

ok_seq <- sigma_seq != 0
t_ok <- t_seq[ok_seq]
a_ok <- a_seq[ok_seq]
sigma_ok <- sigma_seq[ok_seq]

#'*--- Figure: Consistency of â ---*
plot(t_ok, a_ok,
     type = "l", lwd = 1.5, col = "steelblue",
     ylim = c(0.02,0.23),
     main = paste0("GBM \u2014 Consistency of MLE Estimator a\u0302",
                   "  (a = ", a_true, ",  \u03c3 = ", sigma_true, ")"),
     font.main = 1,
     xlab = "Observation horizon  T",
     ylab = expression(hat(a)))
abline(h = a_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c(expression(hat(a) ~ "(single path)"),
                  paste("True value  a =", a_true)),
       col = c("steelblue", "black"),
       lwd = c(1.5, 1.5), lty = c(1, 3), bty = "n")

#'*--- Figure: Consistency of σ̂ ---*
plot(t_ok, sigma_ok,
     type = "l", lwd = 1.5, col = "darkorange",
     ylim = c(0.24, 0.26),
     main = paste0("GBM \u2014 Consistency of MLE Estimator \u03c3\u0302",
                   "  (a = ", a_true, ",  \u03c3 = ", sigma_true, ")"),
     font.main = 1,
     xlab = "Observation horizon  T",
     ylab = expression(hat(sigma))) 
abline(h = sigma_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c(expression(hat(sigma) ~ "(single path)"),
                  paste("True value  \u03c3 =", sigma_true)),
       col = c("darkorange", "black"),
       lwd = c(1.5, 1.5), lty = c(1, 3), bty = "n")

df_all<- data.frame(   #Final estimate 
  t = round(t_ok, 2),
  a_hat = round(a_ok,  4),
  sig_hat = round(sigma_ok, 4))   
#specific_t <- c(5, 10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200, 220, 240, 260, 280, 300)
#df_all[df_all$t %in% specific_t, ]
summary(fit)

# Reliability at T = T_long
bias_a_T <- coef(fit)["a"] - a_true
bias_s_T <- coef(fit)["sigma"] - sigma_true
se_a_T <- sqrt(vcov(fit)["a", "a"])
se_s_T <- sqrt(vcov(fit)["sigma", "sigma"])
rmse_a_T <- sqrt(bias_a_T^2 + se_a_T^2)
rmse_s_T <- sqrt(bias_s_T^2 + se_s_T^2)

bias_a_T; bias_s_T 
se_a_T;se_s_T
rmse_a_T; rmse_s_T
vcov(fit)
confint(fit)

# T_long: total observation horizon — increase to see clearer convergence
# by: step between evaluation points — decrease for smoother curve (slower)
# dt: fixed from above — do not change
