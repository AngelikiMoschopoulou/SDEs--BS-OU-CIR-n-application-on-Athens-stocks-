#'*----------------------------------------------------------*
#'*------- Exact Likelihood Inference — OU Special Cases ----*
#'*----------------------------------------------------------*
# Iacus (2008), Section 3.1.1
# Case 1: theta = 0  -->  dXt = -kappa*Xt*dt + sigma*dWt
# Case 2: theta = 0, sigma = 1  -->  dXt = -kappa*Xt*dt + dWt

library(stats4)
library(sde)

set.seed(123)
kappa_true <- 2
sigma_true <- 0.5 #used only in Case 1
X0 <- 0
N <- 250
dt <- 1/N
M <- 500

#'*----------------------------------------------------------*
#'*--- CASE 1: theta = 0  ---*
#'*----------------------------------------------------------*

# Closed-form MLE estimators (Iacus, 2008, Section 3.1.1)
# kappa_hat = -1/dt * log(sum(X[i-1]*X[i]) / sum(X[i-1]^2))
# sigma_hat^2 = 2*kappa_hat / (n*(1-exp(-2*dt*kappa_hat))) *sum((X[i] - X[i-1]*exp(-dt*kappa_hat))^2)

kappa_hat1 <- numeric(M)
sigma_hat1  <- numeric(M)

for(m in 1:M){
  X <- sde.sim(model = "OU",
               theta = c(0, kappa_true, sigma_true),
               X0 = X0, N = N, delta = dt)
  
  n <- length(X) - 1
  xi <- as.numeric(X[1:n])  # X_{i-1}
  xi1 <- as.numeric(X[2:(n+1)])  # X_i
  
  # closed-form kappa
  ratio <- sum(xi * xi1) / sum(xi^2)
  if(ratio > 0){
    khat <- -1/dt * log(ratio)
    # closed-form sigma^2
    resid <- xi1 - xi * exp(-dt * khat)
    s2hat <- 2 * khat / (n * (1 - exp(-2 * dt * khat))) * sum(resid^2)
    kappa_hat1[m] <- khat
    sigma_hat1[m] <- sqrt(s2hat)
  }
}

# Successful estimations only
ok1 <- kappa_hat1 != 0
kappa_hat1 <- kappa_hat1[ok1]
sigma_hat1  <- sigma_hat1[ok1]

# Asymptotic SD from V(kappa, sigma) — Iacus (2008), eq. 3.34
# Var(kappa_hat) = (e^{2k*dt}-1) / (n * dt^2)  -- diagonal element [1,1] / n
e2  <- exp(2 * kappa_true * dt)
# V matrix diagonal elements (before dividing by n):
V11 <- (e2 - 1) / dt^2
V22_num <- sigma_true^4 * ((e2-1)^2 + 2*kappa_true^2*dt^2*(e2+1) + 4*kappa_true*dt*(e2-1))
V22_den <- kappa_true^2 * dt^2 * (e2 - 1)
V22 <- V22_num / V22_den

se_k1_theor <- sqrt(V11 / N)
se_s1_theor <- sqrt(V22 / (4 * sigma_true^2 * N))  # Var(sigma) = Var(sigma^2)/(4*sigma^2)
se_k1_theor
se_s1_theor

#'*--- KDE plots — Case 1 ---*

# κ̂
dk1 <- density(kappa_hat1)
plot(dk1,
     main = paste0("OU \u2014 Empirical Distribution of MLE Estimator \u03ba\u0302",
                   "  (\u03ba = ", kappa_true, ",  \u03b8 = 0",
                   ",  \u03c3 = ", sigma_true,
                   ",  M = ", M, ",  N = ", N, ")"),
     font.main = 1, xlab = expression(hat(kappa)), ylab = "Density", ylim = c(0, 0.21),
     col = "steelblue", lwd = 2)
lines(dk1$x, dnorm(dk1$x, mean = kappa_true, sd = se_k1_theor),
      col = "darkred", lwd = 2, lty = 2)
abline(v = kappa_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical density (KDE)", "Asymptotic normal",
                  paste("True value  \u03ba =", kappa_true)),
       col = c("steelblue", "darkred", "black"),
       lwd = c(2, 2, 1.5), lty = c(1, 2, 3), bty = "n")

# σ̂
ds1 <- density(sigma_hat1)
plot(ds1,
     main = paste0("OU \u2014 Empirical Distribution of MLE Estimator \u03c3\u0302",
                   "  (\u03ba = ", kappa_true, ",  \u03b8 = 0",
                   ",  \u03c3 = ", sigma_true,
                   ",  M = ", M, ",  N = ", N, ")"),
     font.main = 1, xlab = expression(hat(sigma)), ylab = "Density",
     col = "darkorange", lwd = 2)
lines(ds1$x, dnorm(ds1$x, mean = sigma_true, sd = se_s1_theor),
      col = "darkred", lwd = 2, lty = 2)
abline(v = sigma_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical density (KDE)", "Asymptotic normal",
                  paste("True value  \u03c3 =", sigma_true)),
       col = c("darkorange", "darkred", "black"),
       lwd = c(2, 2, 1.5), lty = c(1, 2, 3), bty = "n")
# rerun with : ylim = c(0.79, 0.8), xlim = c(0.45,0.55),

#'*--- Reliability metrics — Case 1 ---*
summary(kappa_hat1); summary(sigma_hat1)

bias_k1 <- mean(kappa_hat1) - kappa_true
bias_s1 <- mean(sigma_hat1) - sigma_true
se_k1 <- sd(kappa_hat1)
se_s1 <- sd(sigma_hat1)
rmse_k1 <- sqrt(bias_k1^2 + se_k1^2)
rmse_s1 <- sqrt(bias_s1^2 + se_s1^2)

bias_k1; bias_s1
se_k1; se_s1
rmse_k1; rmse_s1

ci_k1 <- quantile(kappa_hat1, c(0.025, 0.975))
ci_s1 <- quantile(sigma_hat1, c(0.025, 0.975))
ci_k1; ci_s1

#'*--- Consistency — Case 1 ---*
set.seed(123)
T_long <- 500
N_long <- round(T_long / dt)

X_long1 <- sde.sim(model = "OU",
                   theta = c(0, kappa_true, sigma_true),
                   X0 = X0, N = N_long, delta = dt)

t_seq1 <- seq(2, T_long, by = 0.5)
kappa_seq1 <- numeric(length(t_seq1))
sigma_seq1 <- numeric(length(t_seq1))

for(j in seq_along(t_seq1)){
  n_j <- round(t_seq1[j] / dt)
  Xj <- as.numeric(X_long1[1:(n_j + 1)])
  xi <- Xj[1:n_j]
  xi1 <- Xj[2:(n_j + 1)]
  ratio <- sum(xi * xi1) / sum(xi^2)
  if(ratio > 0){
    khat <- -1/dt * log(ratio)
    resid <- xi1 - xi * exp(-dt * khat)
    s2hat <- 2 * khat / (n_j * (1 - exp(-2*dt*khat))) * sum(resid^2)
    kappa_seq1[j] <- khat
    sigma_seq1[j] <- sqrt(s2hat)
  }
}

ok_seq1  <- kappa_seq1 != 0
t_ok1 <- t_seq1[ok_seq1]
kappa_ok1 <- kappa_seq1[ok_seq1]
sigma_ok1 <- sigma_seq1[ok_seq1]

# Consistency of κ̂ — Case 1
plot(t_ok1, kappa_ok1, type = "l", lwd = 1.5, col = "steelblue",
     main = paste0("OU \u2014 Consistency of MLE Estimator \u03ba\u0302",
                   "  (\u03ba = ", kappa_true, ",  \u03b8 = 0",
                   ",  \u03c3 = ", sigma_true, ")"),
     font.main = 1,
     xlab = "Observation horizon  T", ylab = expression(hat(kappa)))
abline(h = kappa_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c(expression(hat(kappa) ~ "(single path)"),
                  paste("True value  \u03ba =", kappa_true)),
       col = c("steelblue", "black"), lwd = c(1.5, 1.5), lty = c(1, 3), bty = "n")

# Consistency of σ̂ — Case 1
plot(t_ok1, sigma_ok1, type = "l", lwd = 1.5, col = "darkorange",
     main = paste0("OU \u2014 Consistency of MLE Estimator \u03c3\u0302",
                   "  (\u03ba = ", kappa_true, ",  \u03b8 = 0",
                   ",  \u03c3 = ", sigma_true, ")"),
     font.main = 1,
     xlab = "Observation horizon  T", ylab = expression(hat(sigma)))
abline(h = sigma_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c(expression(hat(sigma) ~ "(single path)"),
                  paste("True value  \u03c3 =", sigma_true)),
       col = c("darkorange", "black"), lwd = c(1.5, 1.5), lty = c(1, 3), bty = "n")


#'*----------------------------------------------------------*
#'*--- CASE 2: theta = 0, sigma = 1 ---*
#'*----------------------------------------------------------*
# X0 ~ N(0, 1/(2*kappa)) — stationary initial condition
# kappa_hat = -sum(X[i-1]*dX[i]) / sum(X[i-1]^2 * dt)
# Asymptotic: sqrt(T)*(kappa_hat - kappa) -> N(0, 2*kappa) => sd = sqrt(2*kappa / T)  where T = N*dt

kappa_hat2 <- numeric(M)

for(m in 1:M){
  X0_stat <- rnorm(1, mean = 0, sd = sqrt(1 / (2 * kappa_true)))
  X <- sde.sim(model = "OU",
               theta = c(0, kappa_true, 1),
               X0 = X0_stat, N = N, delta = dt)
  
  n <- length(X) - 1
  xi <- as.numeric(X[1:n])
  dxi <- diff(as.numeric(X))
  
  # closed-form kappa (Pavliotis, 2014, Theorem 5.1 — discrete approx)
  khat2 <- -sum(xi * dxi) / (sum(xi^2) * dt)
  kappa_hat2[m] <- khat2
}

# Successful estimations only
ok2 <- kappa_hat2 > 0
kappa_hat2 <- kappa_hat2[ok2]

# Asymptotic SD: sqrt(2*kappa / T) where T = N*dt
T_obs <- N * dt
se_k2_theor <- sqrt(2 * kappa_true / T_obs)
se_k2_theor

#'*--- KDE plot — Case 2 ---*
dk2 <- density(kappa_hat2)
plot(dk2,
     main = paste0("OU \u2014 Empirical Distribution of MLE Estimator \u03ba\u0302",
                   "  (\u03ba = ", kappa_true, ",  \u03b8 = 0",
                   ",  \u03c3 = 1,  M = ", M, ",  N = ", N, ")"),
     font.main = 1, xlab = expression(hat(kappa)), ylab = "Density",ylim = c(0, 0.22),
     col = "steelblue", lwd = 2)
lines(dk2$x, dnorm(dk2$x, mean = kappa_true, sd = se_k2_theor),
      col = "darkred", lwd = 2, lty = 2)
abline(v = kappa_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical density (KDE)", "Asymptotic normal",
                  paste("True value  \u03ba =", kappa_true)),
       col = c("steelblue", "darkred", "black"),
       lwd = c(2, 2, 1.5), lty = c(1, 2, 3), bty = "n")

#'*--- Reliability metrics — Case 2 ---*
summary(kappa_hat2)

bias_k2 <- mean(kappa_hat2) - kappa_true
se_k2 <- sd(kappa_hat2)
rmse_k2 <- sqrt(bias_k2^2 + se_k2^2)

bias_k2; se_k2; rmse_k2

ci_k2 <- quantile(kappa_hat2, c(0.025, 0.975))
ci_k2

#'*--- Consistency — Case 2 ---*
set.seed(123)
X0_stat <- rnorm(1, mean = 0, sd = sqrt(1 / (2 * kappa_true)))
X_long2 <- sde.sim(model = "OU",
                   theta = c(0, kappa_true, 1),
                   X0 = X0_stat, N = N_long, delta = dt)

t_seq2 <- seq(2, T_long, by = 0.5)
kappa_seq2 <- numeric(length(t_seq2))

for(j in seq_along(t_seq2)){
  n_j <- round(t_seq2[j] / dt)
  Xj <- as.numeric(X_long2[1:(n_j + 1)])
  xi <- Xj[1:n_j]
  dxi <- diff(Xj)
  khat2 <- -sum(xi * dxi) / (sum(xi^2) * dt)
  if(khat2 > 0) kappa_seq2[j] <- khat2
}

ok_seq2 <- kappa_seq2 != 0
t_ok2 <- t_seq2[ok_seq2]
kappa_ok2 <- kappa_seq2[ok_seq2]

# Consistency of κ̂ — Case 2
plot(t_ok2, kappa_ok2, type = "l", lwd = 1.5, col = "steelblue",
     main = paste0("OU \u2014 Consistency of MLE Estimator \u03ba\u0302",
                   "  (\u03ba = ", kappa_true, ",  \u03b8 = 0,  \u03c3 = 1)"),
     font.main = 1,
     xlab = "Observation horizon  T", ylab = expression(hat(kappa)))
abline(h = kappa_true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c(expression(hat(kappa) ~ "(single path)"),
                  paste("True value  \u03ba =", kappa_true)),
       col = c("steelblue", "black"), lwd = c(1.5, 1.5), lty = c(1, 3), bty = "n")

# All parameters can be modified above (kappa_true, sigma_true, N, dt, M, T_long)
# Re-run the full script to update simulations, plots and summary accordingly