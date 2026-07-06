## 3rd plot
#'* OU: many simulated paths (exact solution) *


library(ggplot2)
set.seed(123)
# parameters  #dXt = κ(θ - Xt)dt + σdWt
X0_ou <- 0  # initial value
kappa <- 2 # speed of mean reversion
theta <- 1  # long-run mean
sigma_ou <- 0.5 # volatility
Tmax_ou <- 3  # time
N_ou <- 250  # time steps
M_ou <- 30  # number of paths
dt_ou <- Tmax_ou/N_ou
t_ou <- seq(0, Tmax_ou,length = N_ou + 1)  # t0=0, t1=Δt, ..., tN=T

# simulate Brownian increments (Wt−Ws∼N(0,t−s))
dW_ou <- matrix(rnorm(N_ou * M_ou, mean = 0, sd = sqrt(dt_ou)),
                nrow = N_ou, ncol = M_ou) # matrix 250steps * 30paths 
# exact OU solution: Xt = θ + (X0 - θ)e^(-κt) + σ * Σ e^(-κ(t-ti)) * ΔWi
X_ou <- matrix(NA, nrow = N_ou + 1, ncol = M_ou)
X_ou[1, ] <- X0_ou
for (i in 2:(N_ou + 1)) {
  det <- theta + (X0_ou - theta) * exp(-kappa * t_ou[i])
  wi <- dW_ou[1:(i-1), , drop = FALSE]
  wts <- exp(-kappa * (t_ou[i] - t_ou[1:(i-1)]))
  stoch <- sigma_ou * colSums(wts * wi)
  X_ou[i, ] <- det + stoch}
class(X_ou) # output: matrix array
# build data for ggplot (t, X, path)
df_ou <- data.frame(
  t = rep(t_ou, times = M_ou),
  X = as.vector(X_ou),
  path = factor(rep(1:M_ou, each = length(t_ou))))
# theoretical mean: E[Xt] = θ + (X0 - θ)e^(-κt)
EX_ou <- theta + (X0_ou - theta) * exp(-kappa * t_ou)
df_mean_ou <- data.frame(t = t_ou, EX = EX_ou)
p_ou <- ggplot(df_ou, aes(x = t, y = X, group = path, color = path)) +
  geom_line(linewidth = 0.7, alpha = 0.6) +
  geom_line(data = df_mean_ou, aes(x = t, y = EX), color = "black",
            linewidth = 1.2, inherit.aes = FALSE) +
  labs(x = "t", y = expression(X[t]),
       title = paste0("30 OU paths  —  kappa=", kappa, ",  theta=", theta,
                      ",  sigma=", sigma_ou, ",  N=", N_ou)) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")
print(p_ou)



#'*---------- or based on Iacus(2008) Section 2.10.1, pg. 83 --------*

# rcOU: random number generator from conditional (transition) density of OU
# OU: dXt = kappa*(theta - Xt)*dt + sigma*dWt
# theta[1]=kappa, theta[2]=theta, theta[3]=sigma_ou
rcOU <- function(n=1, Dt, x0, theta){
  Ex <- theta[2] + (x0 - theta[2]) * exp(-theta[1] * Dt)
  Vx <- theta[3]^2 * (1 - exp(-2 * theta[1] * Dt)) / (2 * theta[1])
  rnorm(n, mean=Ex, sd=sqrt(Vx))}
# sde.sim.cdist: simulates one path by iterating rcOU
sde.sim.cdist.ou <- function(X0, t0, Dt, N, rcdist, theta){
  X <- numeric(N+1)
  X[1] <- X0
  for(i in 2:(N+1)){
    X[i] <- rcdist(1, Dt, X[i-1], theta)}
  ts(X, start=t0, deltat=Dt)}
set.seed(123)
theta_OU <- c(kappa, theta, sigma_ou)
# simulate M paths
paths_ou2 <- replicate(M_ou, as.numeric(
  sde.sim.cdist.ou(X0=X0_ou, t0=0, Dt=Tmax_ou/ N_ou, N=N_ou, rcdist=rcOU, theta=theta_OU)))
df_ou2 <- data.frame(
  t= rep(t_ou, times = M_ou),
  X = as.vector(paths_ou2),
  path = factor(rep(1:M_ou, each = N_ou + 1)))
df_mean_ou2 <- data.frame(t= t_ou, EX = theta + (X0_ou - theta) * exp(-kappa * t_ou))
pp_ou <- ggplot(df_ou2, aes(x = t, y = X, group = path, color = path)) +
  geom_line(linewidth = 0.7, alpha = 0.6) +
  geom_line(data = df_mean_ou2, aes(x = t, y = EX),
            color = "black", linewidth = 1.2, inherit.aes = FALSE) +
  labs(x = "t", y = expression(X[t]),
       title = paste0("30 OU paths (Iacus 2008, pg.83)  —  kappa=", kappa,
                      ",  theta=", theta,", sigma=", sigma_ou,", N=", N_ou)) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")
print(pp_ou)



#'*---------- or based on Iacus(2008) Appendix B, pg. 254 -----------*

library(sde)
set.seed(123)
# parameterization Iacus: theta[1]=kappa*theta, theta[2]=kappa, theta[3]=sigma_ou
# dXt = (theta[1] - theta[2]*Xt)dt + theta[3]*dWt <=> dXt = kappa*(theta - Xt)dt + sigma_ou*dWt
theta_OU_sde <- c(kappa * theta, kappa, sigma_ou)
paths_ou3 <- replicate(M_ou, as.numeric(
  sde.sim(X0 = X0_ou, T = Tmax_ou, N = N_ou, model = "OU", theta = theta_OU_sde)))
df_ou3 <- data.frame(
  t = rep(t_ou, times = M_ou),
  X = as.vector(paths_ou3),
  path = factor(rep(1:M_ou, each = N_ou + 1)))
df_mean_ou3 <- data.frame(
  t = t_ou,
  EX = theta + (X0_ou - theta) * exp(-kappa * t_ou))
ppp_ou <- ggplot(df_ou3, aes(x = t, y = X, group = path, color = path)) +
  geom_line(linewidth = 0.7, alpha = 0.6) +
  geom_line(data = df_mean_ou3, aes(x = t, y = EX),
            color = "black", linewidth = 1.2, inherit.aes = FALSE) +
  labs(x = "t", y = expression(X[t]),
       title = paste0("30 OU paths (Iacus 2008, pg.254)  —  kappa=", kappa,
                      ",  theta=", theta, ",  sigma=", sigma_ou, ",  N=", N_ou)) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")
print(ppp_ou)



#'*---------- OU: effect of kappa (Iacus 2008, pg. 254) -----------*

# slow mean reversion: kappa = 0.5 — paths wander freely around theta
# moderate reversion: kappa = 2 — benchmark
# fast mean reversion: kappa = 8 — paths stay close to theta
set.seed(123)
for (k in c(0.5, 2, 8)) {
  paths_k <- replicate(M_ou, as.numeric(
    sde.sim(X0=X0_ou, T=Tmax_ou, N=N_ou,
            model="OU", theta=c(k*theta, k, sigma_ou))))
  df_k <- data.frame(
    t = rep(t_ou, times=M_ou),
    X = as.vector(paths_k),
    path = factor(rep(1:M_ou, each=N_ou+1)))
  df_mean_k <- data.frame(t=t_ou, EX=theta + (X0_ou-theta)*exp(-k*t_ou))
  print(
    ggplot(df_k, aes(x=t, y=X, group=path, color=path)) +
      geom_line(linewidth=0.7, alpha=0.6) +
      geom_line(data=df_mean_k, aes(x=t, y=EX),
                color="black", linewidth=1.2, inherit.aes=FALSE) +
      labs(x="t", y=expression(X[t]),
           title=paste0("OU paths  —  kappa=", k, ",  theta=", theta,
                        ",  sigma=", sigma_ou, ",  N=", N_ou)) +
      theme_classic(base_size=12) +
      theme(legend.position="none"))}



#'*---------- OU: effect of theta (Iacus 2008, pg. 254) -----------*

# equilibrium at 0: theta = 0 — paths converge to 0
# equilibrium at 1: theta = 1 — benchmark
# equilibrium at 3: theta = 3 — paths rise from X0=0 toward 3
set.seed(123)
for (th in c(0, 1, 3)) {
  paths_th <- replicate(M_ou, as.numeric(
    sde.sim(X0=X0_ou, T=Tmax_ou, N=N_ou,
            model="OU", theta=c(kappa*th, kappa, sigma_ou))))
  df_th <- data.frame(
    t = rep(t_ou, times=M_ou),
    X = as.vector(paths_th),
    path = factor(rep(1:M_ou, each=N_ou+1)))
  df_mean_th <- data.frame(t=t_ou, EX=th + (X0_ou-th)*exp(-kappa*t_ou))
  print(
    ggplot(df_th, aes(x=t, y=X, group=path, color=path)) +
      geom_line(linewidth=0.7, alpha=0.6) +
      geom_line(data=df_mean_th, aes(x=t, y=EX),
                color="black", linewidth=1.2, inherit.aes=FALSE) +
      labs(x="t", y=expression(X[t]),
           title=paste0("OU paths  —  kappa=", kappa, ",  theta=", th,
                        ",  sigma=", sigma_ou, ",  N=", N_ou)) +
      theme_classic(base_size=12) +
      theme(legend.position="none"))}



#'*---------- OU: effect of sigma (Iacus 2008, pg. 254) -----------*

# low volatility: sigma = 0.1 — paths stay close to the mean
# medium volatility: sigma = 0.5 — benchmark
# high volatility: sigma = 1.5 — paths may become negative
set.seed(123)
for (s_ou in c(0.1, 0.5, 1.5)) {
  paths_s_ou <- replicate(M_ou, as.numeric(
    sde.sim(X0=X0_ou, T=Tmax_ou, N=N_ou,
            model="OU", theta=c(kappa*theta, kappa, s_ou))))
  df_s_ou <- data.frame(
    t = rep(t_ou, times=M_ou),
    X = as.vector(paths_s_ou),
    path = factor(rep(1:M_ou, each=N_ou+1)))
  df_mean_s_ou <- data.frame(t=t_ou, EX=theta + (X0_ou-theta)*exp(-kappa*t_ou))
  print(
    ggplot(df_s_ou, aes(x=t, y=X, group=path, color=path)) +
      geom_line(linewidth=0.7, alpha=0.6) +
      geom_line(data=df_mean_s_ou, aes(x=t, y=EX),
                color="black", linewidth=1.2, inherit.aes=FALSE) +
      labs(x="t", y=expression(X[t]),
           title=paste0("OU paths  —  kappa=", kappa, ",  theta=", theta,
                        ",  sigma=", s_ou, ",  N=", N_ou)) +
      theme_classic(base_size=12) +
      theme(legend.position="none"))}


