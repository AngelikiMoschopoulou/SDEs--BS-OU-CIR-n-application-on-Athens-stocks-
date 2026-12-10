#'*----------------------------------------------------------*
#'*------------- GMM Estimation -----------------------------*
#'*--- Model: Geometric Brownian Motion (GBM) ---------------*
#'*----------------------------------------------------------*
# dXt = a*Xt*dt + sigma*Xt*dWt,  X0 = 1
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

# -------------------------------------------------------------
library(sde)
library(stats4)

a.true <- 0.08
sigma.true <- 0.25
X0 <- 1
Tmax <- 1
N <- 250
DELTA  <- Tmax / N
M <- 500

#'* Moment function u(x, y, theta, DELTA) *
# x = X_{t_i},  y = X_{t_{i-1}},  theta = c(a, sigma)
# Exact conditional moments of GBM from log-normal density:
# E[X_{t_i} | X_{t_{i-1}} = y]   = y * exp(a * Delta)
# Var[X_{t_i} | X_{t_{i-1}} = y] = y^2 * exp(2a*Delta) * (exp(sigma^2*Delta) - 1)
# 4 moment conditions (Iacus 2008, Section 3.7.2):
#  u1 = eps_i  (residual mean)
#  u2 = y * eps_i  (weighted residual mean)
#  u3 = c.var - eps_i^2(residual variance)
#  u4 = y*(c.var - eps_i^2)(weighted residual variance)

u.GBM <- function(x, y, theta, DELTA) {
  a <- theta[1]
  sigma <- theta[2]
  c.mean <- y * exp(a * DELTA)
  c.var <- y^2 * exp(2 * a * DELTA) * (exp(sigma^2 * DELTA) - 1)
  eps <- x - c.mean
  cbind(eps,
        y * eps,
        c.var - eps^2,
        y * (c.var - eps^2))
}

#'* Simulation study — M replications *
set.seed(123)
a.hat <- numeric(M)
sigma.hat <- numeric(M)
success <- logical(M)

for (m in 1:M) {
  # exact GBM solution: Xt = X0 * exp((a - sigma^2/2)*t + sigma*Wt)
  t.grid <- seq(0, Tmax, by = DELTA)
  dW <- rnorm(N, mean = 0, sd = sqrt(DELTA))
  W  <- c(0, cumsum(dW))
  X.path <- X0 * exp((a.true - 0.5 * sigma.true^2) * t.grid +
                       sigma.true * W)
  X.ts <- ts(X.path, start = 0, deltat = DELTA)
  
  tryCatch({
    fit <- gmm(X.ts, u.GBM,
                         guess = c(a.true, sigma.true),
                         lower = c(-5,  0.001),
                         upper = c( 5,  5.000))
    a.hat[m] <- fit$par[1]
    sigma.hat[m] <- fit$par[2]
    success[m] <- TRUE
  }, error = function(e) {
    success[m] <<- FALSE
  })
}

n.ok <- sum(success)
a.ok <- a.hat[success]
sigma.ok <- sigma.hat[success]

sprintf("Successful replications: %d / %d", n.ok, M)

#'* Summary statistics *
summary(a.ok); sd(a.ok)
summary(sigma.ok); sd(sigma.ok)

#'* Reliability metrics *
bias.a <- mean(a.ok) - a.true
bias.sigma <- mean(sigma.ok) - sigma.true
se.a <- sd(a.ok)
se.sigma <- sd(sigma.ok)
rmse.a  <- sqrt(bias.a^2 + se.a^2)
rmse.sigma <- sqrt(bias.sigma^2 + se.sigma^2)

ci.a <- quantile(a.ok,probs = c(0.025, 0.975))
ci.sigma <- quantile(sigma.ok, probs = c(0.025, 0.975))

# asymptotic SE from Fisher information: SE(a) = sigma/sqrt(T), SE(sigma) = sigma/sqrt(2N)
se.a.asymp <- sigma.true / sqrt(Tmax)
se.sigma.asymp <- sigma.true / sqrt(2 * N)

cover.a <- mean(abs(a.ok - a.true) <= 1.96 * se.a.asymp)
cover.s <- mean(abs(sigma.ok - sigma.true) <= 1.96 * se.sigma.asymp)

bias.a; se.a; rmse.a; ci.a; cover.a
bias.sigma; se.sigma; rmse.sigma; ci.sigma; cover.s

#'* Empirical variance-covariance matrix *
cov.mat <- cov(cbind(a.ok, sigma.ok))
rownames(cov.mat) <- colnames(cov.mat) <- c("a_hat", "sigma_hat")
round(cov.mat, 8)
cor(a.ok, sigma.ok)

#'* KDE plots *
se.a.th <- sigma.true / sqrt(Tmax)
se.sigma.th <- sigma.true / sqrt(2 * N)

par(mfrow = c(1, 2))
# a_hat
d.a <- density(a.ok)
x.a <- seq(min(d.a$x), max(d.a$x), length.out = 500)
y.th <- dnorm(x.a, mean = a.true, sd = se.a.th)
plot(d.a,
     main = expression(paste("GMM — Distribution of ", hat(a))),
     xlab = expression(hat(a)), ylab = "Density", col = "steelblue", lwd = 2,
     ylim = c(0, max(d.a$y, y.th) * 1.1), bty = "l")
lines(x.a, y.th, col = "tomato", lwd = 2, lty = 2)
abline(v = a.true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical KDE", "Asymptotic (exact MLE)", "True a"),
       col = c("steelblue", "tomato", "black"),
       lty = c(1, 2, 3), lwd = c(2, 2, 1.5), bty = "n", cex = 0.85)

# sigma_hat
d.s <- density(sigma.ok)
x.s <- seq(min(d.s$x), max(d.s$x), length.out = 500)
y.th <- dnorm(x.s, mean = sigma.true, sd = se.sigma.th)
plot(d.s,
     main = expression(paste("GMM — Distribution of ", hat(sigma))),
     xlab = expression(hat(sigma)), ylab = "Density",
     col = "steelblue", lwd = 2, ylim = c(0, max(d.s$y, y.th) * 1.1), bty = "l")
lines(x.s, y.th, col = "tomato", lwd = 2, lty = 2)
abline(v = sigma.true, col = "black", lwd = 1.5, lty = 3)
legend("topright",
       legend = c("Empirical KDE", "Asymptotic (exact MLE)", "True sigma"),
       col = c("steelblue", "tomato", "black"),
       lty = c(1, 2, 3), lwd = c(2, 2, 1.5), bty = "n", cex = 0.85)

par(mfrow = c(1, 1))
