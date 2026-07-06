# =============================================================
# Section 5.3.1.1 — GMM Estimation: Geometric Brownian Motion
# =============================================================
# Model:  dXt = a*Xt*dt + sigma*Xt*dWt,  X0 = 1
# Method: Generalised Method of Moments (Hansen 1982)
#         4 conditional moment conditions (exact)
#         Two-step algorithm — Iacus (2008), Listing 3.11
# =============================================================
gmm <- function(X, u, dim, guess, lower, upper,
                maxiter = 30, tol1 = 1e-3, tol2 = 1e-3) {
  
  if (!is.ts(X))
    stop("Please provide a `ts' object")
  
  DELTA <- deltat(X)
  n     <- length(X)
  
  if (!missing(guess)) {
    if (length(guess) > 0) {
      dim <- length(guess)
      cat(sprintf("\nDimension of parameter space set to %d", dim))
    }
  }
  
  if (missing(dim))
    stop("Please specify dimension of parameter space")
  
  # Sample mean of moment conditions
  H <- function(theta)
    apply(u(X[2:n], X[1:(n-1)], theta, DELTA), 2, mean)
  
  # Unweighted criterion (Step 1)
  Q <- function(theta) sum(H(theta)^2)
  
  # Autocovariance of moment function at lag j
  S <- function(j, theta)
    ((t(u(X[(j+2):n], X[(j+1):(n-1)], theta, DELTA)) %*%
        u(X[2:(n-j)],   X[1:(n-j-1)],   theta, DELTA)) / n)
  
  ell <- n - 2
  w   <- 1 - (1:ell) / (ell + 1)   # Bartlett weights
  
  # Initial values
  cat("\nInitial values for the optimization algorithm")
  if (missing(guess)) {
    guess <- runif(dim)
    cat(" (random)\n")
  } else {
    cat("\n")
    print(guess)
  }
  
  if (missing(lower))  lower <- rep(-Inf, dim)
  if (missing(upper))  upper <- rep( Inf, dim)
  
  cat("\nOptimization constraints\n")
  ct <- as.matrix(cbind(lower, upper))
  rownames(ct) <- paste("theta", 1:dim, sep = "")
  colnames(ct) <- c("lower", "upper")
  print(ct)
  
  cat("\nRunning optimizer...\n")
  
  # ── Step 1: W = I ──
  theta1 <- optim(guess, Q, method = "L-BFGS-B",
                  upper = upper, lower = lower)$par
  for (i in 1:dim)
    names(theta1)[i] <- sprintf("theta%d", i)
  
  cat("\nFirst stage estimates:\n")
  print(theta1)
  cat("\nStarting second stage...\n")
  
  # ── Step 2: iterate with optimal W = S^{-1} ──
  goOn <- TRUE
  iter <- 0
  
  while (goOn) {
    iter <- iter + 1
    
    # Estimate long-run covariance matrix S with Bartlett weights
    S.hat <- S(0, theta1)
    for (i in 1:ell)
      S.hat <- S.hat + w[i] * (S(i, theta1) + t(S(i, theta1)))
    
    W  <- solve(S.hat)
    Q1 <- function(theta) H(theta) %*% W %*% H(theta)
    
    fit    <- optim(theta1, Q1, method = "L-BFGS-B",
                    upper = upper, lower = lower, hessian = TRUE)
    theta2 <- fit$par
    val    <- fit$value
    hes    <- fit$hessian
    
    out <- c(theta2, val, sum(abs(theta1 - theta2)))
    names(out) <- c(names(theta1), "Q1", "|theta1-theta2|")
    print(out)
    
    names(theta2) <- names(theta1)
    
    if (sum(abs(theta1 - theta2)) < tol1 ||
        val < tol2 ||
        iter > maxiter)
      goOn <- FALSE
    
    theta1 <- theta2
  }
  
  list(par = theta1, val = val, hessian = hes)
}
# -------------------------------------------------------------
# -------------------------------------------------------------
# -------------------------------------------------------------
# -------------------------------------------------------------
# -------------------------------------------------------------






library(sde)
library(stats4)

# -------------------------------------------------------------
# 0. Source the gmm() function (Iacus 2008, Listing 3.11)
#    Run Iacus_Listing3_11_gmm.R first, or ensure sde::gmm
#    is available. Here we rely on the Listing 3.11 version.
# -------------------------------------------------------------

# -------------------------------------------------------------
# 1. True parameters  (consistent with Sections 5.1.1, 5.2.1.1)
# -------------------------------------------------------------
a.true     <- 0.08
sigma.true <- 0.25
X0         <- 1
Tmax       <- 1
N          <- 250
DELTA      <- Tmax / N          # Δt = 1/250
M          <- 30               # Monte Carlo replications

cat("=============================================================\n")
cat(" Section 5.3.1.1 — GMM for Geometric Brownian Motion\n")
cat("=============================================================\n")
cat(sprintf(" True parameters : a = %.2f,  sigma = %.2f\n",
            a.true, sigma.true))
cat(sprintf(" X0 = %d,  T = %d,  N = %d,  Delta = %.4f,  M = %d\n",
            X0, Tmax, N, DELTA, M))
cat("-------------------------------------------------------------\n\n")

# -------------------------------------------------------------
# 2. Moment function u(x, y, theta, DELTA)
#    x = X_{t_i},  y = X_{t_{i-1}}
#    theta = c(a, sigma)
#
#    Exact conditional moments of GBM (from log-normal density,
#    see Appendix A and Section 3.6.1):
#
#      E[X_{t_i} | X_{t_{i-1}} = y]      = y * exp(a * Delta)
#      Var[X_{t_i} | X_{t_{i-1}} = y]    = y^2 * exp(2*a*Delta)
#                                           * (exp(sigma^2*Delta) - 1)
#
#    4 moment conditions (Iacus 2008, Section 3.7.2):
#      u1 = eps_i                          (residual mean)
#      u2 = y * eps_i                      (weighted residual mean)
#      u3 = c.var - eps_i^2               (residual variance)
#      u4 = y * (c.var - eps_i^2)         (weighted residual variance)
# -------------------------------------------------------------
u.GBM <- function(x, y, theta, DELTA) {
  a     <- theta[1]
  sigma <- theta[2]
  # Exact conditional mean and variance of GBM
  c.mean <- y * exp(a * DELTA)
  c.var  <- y^2 * exp(2 * a * DELTA) * (exp(sigma^2 * DELTA) - 1)
  # Residual
  eps    <- x - c.mean
  # 4 moment conditions as n x 4 matrix
  cbind(eps,
        y * eps,
        c.var - eps^2,
        y * (c.var - eps^2))
}

# -------------------------------------------------------------
# 3. Simulation study — M replications
# -------------------------------------------------------------
set.seed(123)

a.hat     <- numeric(M)
sigma.hat <- numeric(M)
success   <- logical(M)

cat("Running GMM simulation study ...\n\n")

for (m in 1:M) {
  
  # Simulate one GBM path using exact solution
  # log(X_t) = log(X0) + (a - sigma^2/2)*t + sigma*W_t
  t.grid <- seq(0, Tmax, by = DELTA)
  dW     <- rnorm(N, mean = 0, sd = sqrt(DELTA))
  W      <- c(0, cumsum(dW))
  X.path <- X0 * exp((a.true - 0.5 * sigma.true^2) * t.grid +
                       sigma.true * W)
  
  # Convert to ts object (required by gmm)
  X.ts <- ts(X.path, start = 0, deltat = DELTA)
  
  # GMM estimation with tryCatch for numerical robustness
  tryCatch({
    fit <- gmm(X.ts, u.GBM,
               guess = c(a.true, sigma.true),   # start near truth
               lower = c(-5,   0.001),
               upper = c( 5,   5.000))
    a.hat[m]     <- fit$par[1]
    sigma.hat[m] <- fit$par[2]
    success[m]   <- TRUE
  }, error = function(e) {
    success[m] <<- FALSE
  })
}

# Keep only successful replications
n.ok      <- sum(success)
a.ok      <- a.hat[success]
sigma.ok  <- sigma.hat[success]

cat(sprintf("Successful replications: %d / %d\n\n", n.ok, M))

# -------------------------------------------------------------
# 4. Summary statistics
# -------------------------------------------------------------
cat("--- Summary statistics: a_hat ---\n")
print(summary(a.ok))
cat(sprintf("SD = %.6f\n\n", sd(a.ok)))

cat("--- Summary statistics: sigma_hat ---\n")
print(summary(sigma.ok))
cat(sprintf("SD = %.6f\n\n", sd(sigma.ok)))

# -------------------------------------------------------------
# 5. Reliability metrics
# -------------------------------------------------------------
bias.a     <- mean(a.ok)     - a.true
bias.sigma <- mean(sigma.ok) - sigma.true
se.a       <- sd(a.ok)
se.sigma   <- sd(sigma.ok)
rmse.a     <- sqrt(bias.a^2     + se.a^2)
rmse.sigma <- sqrt(bias.sigma^2 + se.sigma^2)

# Empirical 95% confidence intervals
ci.a     <- quantile(a.ok,     probs = c(0.025, 0.975))
ci.sigma <- quantile(sigma.ok, probs = c(0.025, 0.975))

# Coverage: proportion of CIs containing the true value
# (asymptotic normal CI for each replication)
# SE from Fisher information: SE(a) = sigma/sqrt(T),  SE(sigma) = sigma/sqrt(2N)
se.a.asymp     <- sigma.true / sqrt(Tmax)
se.sigma.asymp <- sigma.true / sqrt(2 * N)

cover.a <- mean(abs(a.ok - a.true) <= 1.96 * se.a.asymp)
cover.s <- mean(abs(sigma.ok - sigma.true) <= 1.96 * se.sigma.asymp)

cat("--- Reliability metrics ---\n")
cat(sprintf("  Bias(a_hat)     = %+.6f\n", bias.a))
cat(sprintf("  SE(a_hat)       =  %.6f\n", se.a))
cat(sprintf("  RMSE(a_hat)     =  %.6f\n", rmse.a))
cat(sprintf("  95%% CI(a_hat)  = [%.4f, %.4f]\n", ci.a[1], ci.a[2]))
cat(sprintf("  Coverage(a_hat) =  %.4f\n\n", cover.a))

cat(sprintf("  Bias(sigma_hat)     = %+.6f\n", bias.sigma))
cat(sprintf("  SE(sigma_hat)       =  %.6f\n", se.sigma))
cat(sprintf("  RMSE(sigma_hat)     =  %.6f\n", rmse.sigma))
cat(sprintf("  95%% CI(sigma_hat)  = [%.4f, %.4f]\n", ci.sigma[1], ci.sigma[2]))
cat(sprintf("  Coverage(sigma_hat) =  %.4f\n\n", cover.s))

# -------------------------------------------------------------
# 6. Empirical variance-covariance matrix
# -------------------------------------------------------------
cat("--- Empirical variance-covariance matrix ---\n")
cov.mat <- cov(cbind(a.ok, sigma.ok))
rownames(cov.mat) <- colnames(cov.mat) <- c("a_hat", "sigma_hat")
print(round(cov.mat, 8))
cat(sprintf("Empirical correlation: %.6f\n\n",
            cor(a.ok, sigma.ok)))

# -------------------------------------------------------------
# 7. KDE plots — GMM estimator distributions
# -------------------------------------------------------------

# Asymptotic SE (from Fisher information, same as exact MLE)
se.a.th     <- sigma.true / sqrt(Tmax)
se.sigma.th <- sigma.true / sqrt(2 * N)

par(mfrow = c(1, 2))

# --- a_hat ---
d.a  <- density(a.ok)
x.a  <- seq(min(d.a$x), max(d.a$x), length.out = 500)
y.th <- dnorm(x.a, mean = a.true, sd = se.a.th)

plot(d.a,
     main  = expression(paste("GMM — Distribution of ", hat(a))),
     xlab  = expression(hat(a)),
     ylab  = "Density",
     col   = "steelblue",
     lwd   = 2,
     ylim  = c(0, max(d.a$y, y.th) * 1.1),
     bty   = "l")
lines(x.a, y.th, col = "tomato", lwd = 2, lty = 2)
abline(v = a.true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical KDE", "Asymptotic N", "True a"),
       col    = c("steelblue", "tomato", "black"),
       lty    = c(1, 2, 3),
       lwd    = c(2, 2, 1.5),
       bty    = "n",
       cex    = 0.85)

# --- sigma_hat ---
d.s  <- density(sigma.ok)
x.s  <- seq(min(d.s$x), max(d.s$x), length.out = 500)
y.th <- dnorm(x.s, mean = sigma.true, sd = se.sigma.th)

plot(d.s,
     main  = expression(paste("GMM — Distribution of ", hat(sigma))),
     xlab  = expression(hat(sigma)),
     ylab  = "Density",
     col   = "steelblue",
     lwd   = 2,
     ylim  = c(0, max(d.s$y, y.th) * 1.1),
     bty   = "l")
lines(x.s, y.th, col = "tomato", lwd = 2, lty = 2)
abline(v = sigma.true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical KDE", "Asymptotic N", "True sigma"),
       col    = c("steelblue", "tomato", "black"),
       lty    = c(1, 2, 3),
       lwd    = c(2, 2, 1.5),
       bty    = "n",
       cex    = 0.85)

par(mfrow = c(1, 1))

# -------------------------------------------------------------
# 8. Note on non-ergodicity
# -------------------------------------------------------------
cat("-------------------------------------------------------------\n")
cat("NOTE: GBM is not ergodic (see Table 3.X and Section 3.6.1).\n")
cat("The ergodic-theorem argument underlying the asymptotic theory\n")
cat("of Section 5.3.1 does not apply here. Moment conditions are\n")
cat("conditional and remain valid, but some performance degradation\n")
cat("relative to exact MLE is expected.\n")
cat("-------------------------------------------------------------\n")
