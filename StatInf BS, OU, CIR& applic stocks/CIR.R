# Chapter 3.6.3 -- Cox-Ingersoll-Ross Process: Exact Simulation
# Reference: Iacus (2008), Sections 2.10.3, 2.10.4, Appendix B


# install.packages("sde")
library(sde)
library(ggplot2)
set.seed(123)

#'*------------- Benchmark parameters (CIR) -------------------*
X0 <- 0.5 # initial value (positive, below equilibrium)
kappa <- 2  # speed of mean reversion
theta <- 1 # long-run equilibrium level
sigma <- 0.5 # volatility
Tmax <- 3 # time horizon (long enough to show convergence)
N <- 250   # number of time steps
M <- 30    # number of sample paths
dt <- Tmax / N
t_cir <- seq(0, Tmax, length = N + 1)

# Feller condition check
feller <- 2 * kappa * theta > sigma^2
cat("Feller condition (2*kappa*theta > sigma^2):", feller, "\n")

# Parameter vector for sde package: theta = c(kappa*theta, kappa, sigma)
# dXt = (theta1 - theta2*Xt) dt + theta3*sqrt(Xt) dWt
theta_sde <- c(kappa * theta, kappa, sigma)

# Theoretical conditional mean
E_Xt <- theta + (X0 - theta) * exp(-kappa * t_cir)


#'*---  custom rcCIR (Iacus 2008, Section 2.10.3, pg. 84) ---*

rcCIR <- function(n = 1, Dt, x0, theta_vec = theta_sde) {
  c_val <- 2 * theta_vec[2] / ((1 - exp(-theta_vec[2] * Dt)) * theta_vec[3]^2)
  ncp <- 2 * c_val * x0 * exp(-theta_vec[2] * Dt)
  df <- 4 * theta_vec[1] / theta_vec[3]^2
  rchisq(n, df = df, ncp = ncp) / (2 * c_val)
}

sde.sim.cdist.cir <- function(x0, t0 = 0, Dt, N, rcCIR_fn, theta_vec) {
  X <- numeric(N + 1)
  X[1] <- x0
  for (i in seq_len(N))
    X[i + 1] <- rcCIR_fn(n = 1, Dt = Dt, x0 = X[i], theta_vec = theta_vec)
  ts(X, start = t0, deltat = Dt)
}

paths_cir1 <- replicate(M, as.numeric(
  sde.sim.cdist.cir(X0, t0 = 0, Dt = Tmax / N, N = N,
                    rcCIR_fn = rcCIR, theta_vec = theta_sde)
))

df_cir1 <- data.frame(t = rep(t_cir, times = M),
                      X = as.vector(paths_cir1),
                      path = factor(rep(1:M, each = N + 1)))
df_mean_cir1 <- data.frame(t = t_cir, EX = E_Xt)
print(
  ggplot(df_cir1, aes(x = t, y = X, group = path, color = path)) +
    geom_line(linewidth = 0.7, alpha = 0.6) +
    geom_line(data = df_mean_cir1, aes(x = t, y = EX), color = "black",
              linewidth = 1.2, inherit.aes = FALSE) +
    geom_hline(yintercept = theta, linetype = "dashed", color = "black") +
    labs(x = "t", y = expression(X[t]),
         title = paste0("Cox-Ingersoll-Ross  (rcCIR, custom)  ",
                        "kappa=", kappa, ",  theta=", theta,
                        ",  sigma=", sigma, ",  X0=", X0)) +
    theme_classic(base_size = 12) +
    theme(legend.position = "none"))


#'*--- or sde.sim with rcdist=rcCIR (Iacus 2008, pg. 84) ---*
set.seed(123)
paths_cir2 <- replicate(M, as.numeric(
  sde.sim(X0 = X0, T = Tmax, N = N,
          rcdist = rcCIR, method = "cdist",
          theta = theta_sde)
))

df_cir2 <- data.frame(t = rep(t_cir, times = M),
                      X = as.vector(paths_cir2),
                      path = factor(rep(1:M, each = N + 1)))
df_mean_cir2 <- data.frame(t = t_cir, EX = E_Xt)
print(
  ggplot(df_cir2, aes(x = t, y = X, group = path, color = path)) +
    geom_line(linewidth = 0.7, alpha = 0.6) +
    geom_line(data = df_mean_cir2, aes(x = t, y = EX), color = "black",
              linewidth = 1.2, inherit.aes = FALSE) +
    geom_hline(yintercept = theta, linetype = "dashed", color = "black") +
    labs(x = "t", y = expression(X[t]),
         title = paste0("Cox-Ingersoll-Ross  (sde.sim, cdist)  ",
                        "kappa=", kappa, ",  theta=", theta,
                        ",  sigma=", sigma, ",  X0=", X0)) +
    theme_classic(base_size = 12) +
    theme(legend.position = "none"))


#'*--- or sde.sim(model="CIR") (Iacus 2008, Appendix B, pg. 252) ---*
set.seed(123)
paths_cir3 <- replicate(M, as.numeric(
  sde.sim(X0 = X0, T = Tmax, N = N,
          model = "CIR", theta = theta_sde)))

df_cir3 <- data.frame(t = rep(t_cir, times = M),
                      X = as.vector(paths_cir3),
                      path = factor(rep(1:M, each = N + 1)))
df_mean_cir3 <- data.frame(t = t_cir, EX = E_Xt)
print(
  ggplot(df_cir3, aes(x = t, y = X, group = path, color = path)) +
    geom_line(linewidth = 0.7, alpha = 0.6) +
    geom_line(data = df_mean_cir3, aes(x = t, y = EX), color = "black",
              linewidth = 1.2, inherit.aes = FALSE) +
    geom_hline(yintercept = theta, linetype = "dashed", color = "black") +
    labs(x = "t", y = expression(X[t]),
         title = paste0("30 CIR paths  —  kappa=", kappa, ",  theta=", theta,
                        ",  sigma=", sigma, ",  N=", N)) +
    theme_classic(base_size = 12) +
    theme(legend.position = "none"))


#'*--------------- Effects of parameters -------------------------------------------*

#'*------------  Effect of kappa (Iacus 2008, pg. 84) ---*
# slow mean reversion: kappa = 0.5 -- paths wander slowly toward theta
# moderate reversion: kappa = 2    -- benchmark
# fast mean reversion: kappa = 8   -- paths reach theta almost immediately
set.seed(123)
for (k in c(0.5, 2, 8)) {
  theta_k <- c(k * theta, k, sigma)
  E_Xt_k <- theta + (X0 - theta) * exp(-k * t_cir)
  paths_k <- replicate(M, as.numeric(
    sde.sim(X0 = X0, T = Tmax, N = N, model = "CIR", theta = theta_k)))
  df_k <- data.frame(t = rep(t_cir, times = M),
                     X = as.vector(paths_k),
                     path = factor(rep(1:M, each = N + 1)))
  df_mean_k <- data.frame(t = t_cir, EX = E_Xt_k)
  print(
    ggplot(df_k, aes(x = t, y = X, group = path, color = path)) +
      geom_line(linewidth = 0.7, alpha = 0.6) +
      geom_line(data = df_mean_k, aes(x = t, y = EX), color = "black",
                linewidth = 1.2, inherit.aes = FALSE) +
      geom_hline(yintercept = theta, linetype = "dashed", color = "black") +
      labs(x = "t", y = expression(X[t]),
           title = paste0("30 CIR paths  —  kappa=", k,
                          ",  theta=", theta, ",  sigma=", sigma, ",  N=", N)) +
      theme_classic(base_size = 12) +
      theme(legend.position = "none"))
}


#'*------------ Effect of theta (Iacus 2008, pg. 84) ---*
# equilibrium at 0.5: theta = 0.5 -- paths converge to 0.5
# equilibrium at 1: theta = 1     -- benchmark
# equilibrium at 2: theta = 2     -- paths rise toward 2
set.seed(123)
for (th in c(0.5, 1, 2)) {
  theta_th <- c(kappa * th, kappa, sigma)
  E_Xt_th  <- th + (X0 - th) * exp(-kappa * t_cir)
  paths_th <- replicate(M, as.numeric(
    sde.sim(X0 = X0, T = Tmax, N = N, model = "CIR", theta = theta_th)
  ))
  df_th <- data.frame(t = rep(t_cir, times = M),
                      X = as.vector(paths_th),
                      path = factor(rep(1:M, each = N + 1)))
  df_mean_th <- data.frame(t = t_cir, EX = E_Xt_th)
  print(
    ggplot(df_th, aes(x = t, y = X, group = path, color = path)) +
      geom_line(linewidth = 0.7, alpha = 0.6) +
      geom_line(data = df_mean_th, aes(x = t, y = EX), color = "black",
                linewidth = 1.2, inherit.aes = FALSE) +
      geom_hline(yintercept = th, linetype = "dashed", color = "black") +
      labs(x = "t", y = expression(X[t]),
           title = paste0("30 CIR paths  —  kappa=", kappa,
                          ",  theta=", th, ",  sigma=", sigma,
                          ",  N=", N)) +
      theme_classic(base_size = 12) +
      theme(legend.position = "none"))
}


#'*------------  Effect of sigma (Iacus 2008, pg. 84) ---*
# sigma = 0.1 : low volatility  -- paths tightly clustered around E[Xt]
# sigma = 0.5 : benchmark
# sigma = 1.0 : high volatility -- wider spread, Feller holds
# sigma = 2.1 : Feller violated -- process may reach zero
set.seed(123)
for (s in c(0.1, 0.5, 1.0, 2.1)) {
  feller_s <- 2 * kappa * theta > s^2
  theta_s  <- c(kappa * theta, kappa, s)
  E_Xt_s   <- theta + (X0 - theta) * exp(-kappa * t_cir)
  paths_s  <- replicate(M, as.numeric(
    sde.sim(X0 = X0, T = Tmax, N = N, model = "CIR", theta = theta_s)))
  df_s <- data.frame(t = rep(t_cir, times = M),
                     X = as.vector(paths_s),
                     path = factor(rep(1:M, each = N + 1)))
  df_mean_s <- data.frame(t = t_cir, EX = E_Xt_s)
  print(
    ggplot(df_s, aes(x = t, y = X, group = path, color = path)) +
      geom_line(linewidth = 0.7, alpha = 0.6) +
      geom_line(data = df_mean_s, aes(x = t, y = EX), color = "black",
                linewidth = 1.2, inherit.aes = FALSE) +
      geom_hline(yintercept = theta, linetype = "dashed", color = "black") +
      geom_hline(yintercept = 0, linetype = "dotted", color = "red") +
      labs(x = "t", y = expression(X[t]),
           title = paste0("30 CIR paths  —  kappa=", kappa,
                          ",  theta=", theta, ",  sigma=", s, ",  N=", N,
                          "  (Feller: 2*kappa*theta=", 2*kappa*theta,
                          " > sigma^2=", s^2, ": ", feller_s, ")")) +
      theme_classic(base_size = 12) +
      theme(legend.position = "none"))
}


#'*--------------Stationary distribution (Iacus 2008, Appendix B, pg. 254) ---*
# Case 1: benchmark      -- kappa=2, theta=1, sigma=0.5  (Feller: 4 > 0.25)
# Case 2: high reversion -- kappa=4, theta=1, sigma=0.5  (Feller: 8 > 0.25)
# Case 3: Feller violated-- kappa=2, theta=1, sigma=2.1  (Feller: 4 < 4.41)

set.seed(123)
cases <- list(
  list(kappa=2, theta=1, sigma=0.5, Tsim=3),
  list(kappa=4, theta=1, sigma=0.5, Tsim=3),
  list(kappa=2, theta=1, sigma=2.1, Tsim=10))

for (case in cases) {
  k <- case$kappa
  th <- case$theta
  s <- case$sigma
  Tsim <- case$Tsim
  t_case <- seq(0, Tsim, length = N + 1)
  
  feller_ok <- 2 * k * th > s^2
  theta_case <- c(k * th, k, s)
  
  if (!feller_ok) {
    cat("Feller condition violated: 2*kappa*theta=", 2*k*th,
        "< sigma^2=", s^2, "\n")
    x0_case <- rep(X0, M)
  } else {
    x0_case <- rsCIR(M, theta = theta_case)
  }
  
  paths_case <- sapply(seq_len(M), function(i)
    as.numeric(sde.sim(X0 = x0_case[i], T = Tsim, N = N,
                       model = "CIR", theta = theta_case)))
  
  x_T <- paths_case[N + 1, ]
  
  main_title <- paste0("30 CIR paths  —  kappa=", k,
                       ",  theta=", th, ",  sigma=", s,
                       ",  N=", N, ",  T=", Tsim,
                       "  (Feller: ", 2*k*th, " > ", s^2,
                       ": ", feller_ok, ")")
  
  plot(density(x_T), main = main_title, font.main = 1,
       xlab = "x", ylab = "density",
       col = "lightblue", lwd = 2)
  abline(v = th, lty = 2, col = "black")
  
  if (feller_ok) {
    alpha_st <- 2 * k * th / s^2
    beta_st <- 2 * k / s^2
    x_grid <- seq(0.001, max(x_T) + 0.5, length = 200)
    f_stat <- dgamma(x_grid, shape = alpha_st, rate = beta_st)
    lines(x_grid, f_stat, col = "black", lwd = 2, lty = 2)
    legend("topright",
           legend = c("KDE of X(T)",
                      paste0("Gamma(", round(alpha_st, 2),
                             ", ", round(beta_st, 2), ")"),
                      expression(theta)),
           col = c("lightblue", "black", "black"),lty = c(1, 2, 2), lwd = c(2, 2, 1))
  } else {
    legend("topright",
           legend = c("KDE of X(T)", expression(theta)),
           col = c("lightblue", "black"),lty = c(1, 2), lwd = c(2, 1))
  }
}
