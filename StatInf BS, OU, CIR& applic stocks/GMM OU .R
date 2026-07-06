#'*----------------------------------------------------------*
#'*------------- GMM Estimation -----------------------------*
#'*--- Model: Ornstein-Uhlenbeck Process (OU) ---------------*
#'*----------------------------------------------------------*
# dXt = kappa*(theta - Xt)*dt + sigma*dWt,  X0 = 0
# Method: Generalised Method of Moments
# 4 conditional moment conditions (exact)
# Two-step algorithm — Iacus (2008), Listing 3.11
# =============================================================
# gmm() function — Iacus (2008), Listing 3.11
gmm <- function(X, u, dim, guess, lower, upper,
                maxiter = 30, tol1 = 1e-3, tol2 = 1e-3) {
  
  if (!is.ts(X))
    stop("Please provide a `ts' object")
  
  DELTA <- deltat(X)
  n <- length(X)
  
  if (!missing(guess)) {
    if (length(guess) > 0) {
      dim <- length(guess)
    }
  }
  
  if (missing(dim))
    stop("Please specify dimension of parameter space")
  
  # g_n(theta) = sample mean of moment conditions
  H <- function(theta)
    apply(u(X[2:n], X[1:(n-1)], theta, DELTA), 2, mean)
  
  # Step 1:unweighted criterion
  Q <- function(theta) sum(H(theta)^2)
  
  #Autocovariance of u at lag j (for Bartlett estimation of S)
  S <- function(j, theta)
    (t(u(X[(j+2):n], X[(j+1):(n-1)], theta, DELTA)) %*%
       u(X[2:(n-j)], X[1:(n-j-1)], theta, DELTA)) / n
  
  ell <- n - 2
  w   <- 1 - (1:ell) / (ell + 1)   # Bartlett weights
  
  if (missing(guess)) guess <- runif(dim)
  if (missing(lower)) lower <- rep(-Inf, dim)
  if (missing(upper)) upper <- rep( Inf, dim)
  
  #Step 1:W = I
  theta1 <- optim(guess, Q, method = "L-BFGS-B",
                  upper = upper, lower = lower)$par
  for (i in 1:dim)
    names(theta1)[i] <- sprintf("theta%d", i)
  
  #Step 2:iterate with W = S^{-1}
  goOn <- TRUE
  iter <- 0
  
  while (goOn) {
    iter  <- iter + 1
    S.hat <- S(0, theta1)
    for (i in 1:ell)
      S.hat <- S.hat + w[i] * (S(i, theta1) + t(S(i, theta1)))
    
    W  <- solve(S.hat)
    Q1 <- function(theta) H(theta) %*% W %*% H(theta)
    
    fit <- optim(theta1, Q1, method = "L-BFGS-B",
                 upper = upper, lower = lower, hessian = TRUE)
    theta2 <- fit$par
    val <- fit$value
    hes <- fit$hessian
    
    names(theta2) <- names(theta1)
    
    if (sum(abs(theta1 - theta2)) < tol1 ||
        val < tol2 ||
        iter > maxiter)
      goOn <- FALSE
    
    theta1 <- theta2
  }
  
  list(par = theta1, val = val, hessian = hes)
}




library(sde)
library(stats4)

kappa.true <- 2
theta.true <- 1
sigma.true <- 0.5
X0 <- 0
Tmax <- 1
N <- 250
DELTA <- Tmax / N 
M <- 500 

#'* Moment function u(x, y, theta, DELTA) *
# x = X_{t_i},  y = X_{t_{i-1}},  theta = c(kappa, theta, sigma)
# Exact conditional moments of OU from Gaussian transition density (Section 3.6.2):
#   E[X_{t_i} | X_{t_{i-1}} = y]   = m(Delta, y) = theta + (y - theta)*exp(-kappa*Delta)
#   Var[X_{t_i} | X_{t_{i-1}} = y] = v(Delta)    = sigma^2*(1 - exp(-2*kappa*Delta))/(2*kappa)
# 4 moment conditions — same structure as Section 5.3.1.1 

u.OU <- function(x, y, theta, DELTA) {
  kappa <- theta[1]
  th <- theta[2]
  sigma <- theta[3]
  c.mean <- th + (y - th) * exp(-kappa * DELTA)
  c.var <- sigma^2 * (1 - exp(-2 * kappa * DELTA)) / (2 * kappa)
  eps <- x - c.mean
  cbind(eps,
        y * eps,
        c.var - eps^2,
        y * (c.var - eps^2))
}

#'* Simulation study — M replications *
set.seed(123)

kappa.hat <- numeric(M)
theta.hat <- numeric(M)
sigma.hat <- numeric(M)
success <- logical(M)

for (m in 1:M) {
  # exact OU path via exact solution
  # sde.sim parametrisation: c(kappa*theta, kappa, sigma)
  dW <- rnorm(N, mean = 0, sd = sqrt(DELTA))
  t.grid <- seq(0, Tmax, by = DELTA)
  X.path <- numeric(N + 1)
  X.path[1] <- X0
  for (i in 1:N)
    X.path[i+1] <- theta.true + (X.path[i] - theta.true) * exp(-kappa.true * DELTA) +
    sigma.true * sqrt((1 - exp(-2 * kappa.true * DELTA)) / (2 * kappa.true)) * rnorm(1)
  
  X.ts <- ts(X.path, start = 0, deltat = DELTA)
  
  tryCatch({
    fit <- gmm(X.ts, u.OU,
               guess = c(kappa.true, theta.true, sigma.true),
               lower = c(0.001, -10,  0.001),
               upper = c(50,     10,  10.000))
    kappa.hat[m] <- fit$par[1]
    theta.hat[m] <- fit$par[2]
    sigma.hat[m] <- fit$par[3]
    success[m] <- TRUE
  }, error = function(e) {
    success[m] <<- FALSE
  })
}

n.ok <- sum(success)
kappa.ok <- kappa.hat[success]
theta.ok <- theta.hat[success]
sigma.ok <- sigma.hat[success]

sprintf("Successful replications: %d / %d", n.ok, M)

#'* Summary statistics *
summary(kappa.ok); sd(kappa.ok)
summary(theta.ok); sd(theta.ok)
summary(sigma.ok); sd(sigma.ok)

#'* Reliability metrics *
bias.kappa <- mean(kappa.ok) - kappa.true
bias.theta <- mean(theta.ok) - theta.true
bias.sigma <- mean(sigma.ok) - sigma.true
se.kappa <- sd(kappa.ok)
se.theta <- sd(theta.ok)
se.sigma <- sd(sigma.ok)
rmse.kappa <- sqrt(bias.kappa^2 + se.kappa^2)
rmse.theta <- sqrt(bias.theta^2 + se.theta^2)
rmse.sigma <- sqrt(bias.sigma^2 + se.sigma^2)

ci.kappa <- quantile(kappa.ok, probs = c(0.025, 0.975))
ci.theta <- quantile(theta.ok, probs = c(0.025, 0.975))
ci.sigma <- quantile(sigma.ok, probs = c(0.025, 0.975))

bias.kappa; se.kappa; rmse.kappa; ci.kappa
bias.theta; se.theta; rmse.theta; ci.theta
bias.sigma; se.sigma; rmse.sigma; ci.sigma

#'* Empirical variance-covariance matrix *
cov.mat <- cov(cbind(kappa.ok, theta.ok, sigma.ok))
rownames(cov.mat) <- colnames(cov.mat) <- c("kappa_hat", "theta_hat", "sigma_hat")
round(cov.mat, 8)
cor(cbind(kappa.ok, theta.ok, sigma.ok))

#'*--- KDE plots ---*
# Asymptotic overlay: empirical SD from simulation
# (consistent with Section 5.2.1.2 approach)

# kappa_hat
d.k <- density(kappa.ok)
x.k <- seq(min(d.k$x), max(d.k$x), length.out = 500)
y.th <- dnorm(x.k, mean = kappa.true, sd = se.kappa)

plot(d.k,
     main = paste0("OU \u2014 Empirical Distribution of GMM Estimator \u03ba\u0302",
                   "  (\u03ba = ", kappa.true, ",  \u03b8 = ", theta.true,
                   ",  \u03c3 = ", sigma.true,
                   ",  M = ", M,",  N = ", N, ")"),
     font.main = 1,
     xlab = expression(hat(kappa)), ylab = "Density",
     col = "steelblue", lwd = 2,
     ylim = c(0, max(d.k$y, y.th) * 1.1), bty = "l")
lines(x.k, y.th, col = "tomato", lwd = 2, lty = 2)
abline(v = kappa.true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical KDE", "Asymptotic (empirical SD)",
                  paste("True value  \u03ba =", kappa.true)),
       col = c("steelblue", "tomato", "black"),
       lty = c(1, 2, 3), lwd = c(2, 2, 1.5), bty = "n", cex = 0.85)

# theta_hat
d.t <- density(theta.ok)
x.t <- seq(min(d.t$x), max(d.t$x), length.out = 500)
y.th <- dnorm(x.t, mean = theta.true, sd = se.theta)

plot(d.t,
     main = paste0("OU \u2014 Empirical Distribution of GMM Estimator \u03b8\u0302",
                   "  (\u03ba = ", kappa.true,
                   ",  \u03b8 = ", theta.true, ",  \u03c3 = ", sigma.true,
                   ",  M = ", M, ",  N = ", N, ")"),
     font.main = 1,
     xlab = expression(hat(theta)), ylab = "Density",
     col = "steelblue", lwd = 2,
     ylim = c(0, max(d.t$y, y.th) * 1.1), bty = "l")
lines(x.t, y.th, col = "tomato", lwd = 2, lty = 2)
abline(v = theta.true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical KDE", "Asymptotic (empirical SD)",
                  paste("True value  \u03b8 =", theta.true)),
       col = c("steelblue", "tomato", "black"),
       lty = c(1, 2, 3), lwd = c(2, 2, 1.5), bty = "n", cex = 0.85)

# sigma_hat
d.s <- density(sigma.ok)
x.s <- seq(min(d.s$x), max(d.s$x), length.out = 500)
y.th <- dnorm(x.s, mean = sigma.true, sd = se.sigma)

plot(d.s,
     main = paste0("OU \u2014 Empirical Distribution of GMM Estimator \u03c3\u0302",
                   "  (\u03ba = ", kappa.true,
                   ",  \u03b8 = ", theta.true, ",  \u03c3 = ", sigma.true,
                   ",  M = ", M, ",  N = ", N, ")"),
     font.main = 1,
     xlab = expression(hat(sigma)), ylab = "Density",
     col = "steelblue", lwd = 2,
     ylim = c(0, max(d.s$y, y.th) * 1.1), bty = "l")
lines(x.s, y.th, col = "tomato", lwd = 2, lty = 2)
abline(v = sigma.true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical KDE", "Asymptotic (empirical SD)",
                  paste("True value  \u03c3 =", sigma.true)),
       col = c("steelblue", "tomato", "black"),
       lty = c(1, 2, 3), lwd = c(2, 2, 1.5), bty = "n", cex = 0.85)
