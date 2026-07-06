## 2nd plot
#'* GBM: many simulated paths (exact solution) *


library(ggplot2)
set.seed(123)
#parameters  # dXt=aXtdt+σXtdWt
X0 <- 1 # initial value
a <- 0.08  # drift
sigma <- 0.25 # volatility
Tmax<- 1
N <- 250    # time steps 
M <- 30   # number of paths
dt <- Tmax/N  #Δt = T/N
t <- seq(0, Tmax, length = N + 1) #to=0 , t1= Δt, ... , tN = T

#simulate Brownian increments and build Wt
dW <- matrix(rnorm(N * M, mean = 0, sd = sqrt(dt)), nrow = N, ncol = M)
W <- rbind(rep(0, M), apply(dW, 2, cumsum))  #(WΔτ, W2Δτ, ..., Wτ) , W0=0 #Wt(m) ,t=0,..,T
# exact GBM solution: Xt = X0 * exp((a - 0.5*sigma^2)t +sigma*Wt)
X <- X0 * exp((a - 0.5 * sigma^2) * t + sigma * W)
class(X) #output: matrix array 
# build data for ggplot
df <- data.frame(t = rep(t, times = M),
                 X = as.vector(X), # matrix-> vector
                 path = factor(rep(1:M, each = length(t))))
EX <- X0 * exp(a * t)
df_mean <- data.frame(t = t, EX = EX)
p <- ggplot(df, aes(x = t, y = X, group = path, color = path)) +
  geom_line(linewidth = 0.7, alpha = 0.6) +
  geom_line(data = df_mean, aes(x = t, y = EX), color = "black",
            linewidth = 1.2, inherit.aes = FALSE) +
  labs(x = "t", y = expression(X[t]),
       title = paste0("30 GBM paths  —  a=", a, ",  sigma=", sigma, ",  N=", N)) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")
print(p)



#'*---------- or based on Iacus(2008) Section 2.10.2, pg. 83 --------*

#install.packages("sde", repos="https://cran.r-project.org")
library(sde)
# rcBS: random number generator from conditional (transition) density of GBM
# GBM: dXt = theta[1]*Xt*dt + theta[2]*Xt*dWt
rcBS <- function(n=1, Dt, x0, theta){
  lmean <- log(x0) + (theta[1] - 0.5*theta[2]^2) * Dt
  lsd <- sqrt(Dt) * theta[2]
  rlnorm(n, meanlog=lmean, sdlog=lsd)}
# sde.sim.cdist: simulates one path by iterating rcBS
sde.sim.cdist <- function(X0, t0, Dt, N, rcdist, theta){
  X <- numeric(N+1)
  X[1] <- X0
  for(i in 2:(N+1)){
    X[i] <- rcdist(1, Dt, X[i-1], theta)}
  ts(X, start=t0, deltat=Dt)}
set.seed(123)
theta_BS <- c(a, sigma)  # theta[1]=a, theta[2]=sigma
# simulate M paths
paths2 <- replicate(M, as.numeric(
  sde.sim.cdist(X0=X0, t0=0, Dt=dt, N=N, rcdist=rcBS, theta=theta_BS)))
df2 <- data.frame(t = rep(t, times=M),
  X = as.vector(paths2),
  path = factor(rep(1:M, each=N+1)))
df_mean2 <- data.frame(t=t, EX=X0*exp(a*t))
pp <- ggplot(df2, aes(x=t, y=X, group=path, color=path)) +
  geom_line(linewidth=0.7, alpha=0.6) +
  geom_line(data=df_mean2, aes(x=t, y=EX),
            color="black", linewidth=1.2, inherit.aes=FALSE) +
  labs(x="t", y=expression(X[t]),
       title=paste0("30 GBM paths (Iacus 2008, pg.83)  —  a=",a,",  sigma=",sigma,",  N=",N)) +
  theme_classic(base_size=12) +
  theme(legend.position="none")
print(pp)



#'*---------- or based on Iacus(2008) Appendix B, pg. 234 -----------*

set.seed(123)
paths3 <- replicate(M, as.numeric(GBM(x=X0, r=a, sigma=sigma, T=Tmax, N=N)))
df3 <- data.frame(
  t = rep(t, times=M),
  X = as.vector(paths3),
  path = factor(rep(1:M, each=N+1)))
df_mean3 <- data.frame(t=t, EX=X0*exp(a*t))
ppp <- ggplot(df3, aes(x=t, y=X, group=path, color=path)) +
  geom_line(linewidth=0.7, alpha=0.6) +
  geom_line(data=df_mean3, aes(x=t, y=EX),
            color="black", linewidth=1.2, inherit.aes=FALSE) +
  labs(x="t", y=expression(X[t]),
       title=paste0("30 GBM paths (Iacus 2008, pg.234)  —  a=",a,",  sigma=",sigma,",  N=",N)) +
  theme_classic(base_size=12) +
  theme(legend.position="none")
print(ppp)



#'*---------- GBM: effect of volatility (Iacus 2008, pg. 234) -----------*

# low volatility: sigma = 0.10 — paths stay close to the mean
# medium volatility: sigma = 0.25 — benchmark
# high volatility: sigma = 0.40 — paths spread widely
set.seed(123)
for (s in c(0.10, 0.25, 0.40)) {
  paths_s <- replicate(M, as.numeric(GBM(x=X0, r=a, sigma=s, T=Tmax, N=N)))
  df_s <- data.frame(
    t = rep(t, times=M),
    X = as.vector(paths_s),
    path = factor(rep(1:M, each=N+1)))
  df_mean_s <- data.frame(t=t, EX=X0*exp(a*t))
  print(
    ggplot(df_s, aes(x=t, y=X, group=path, color=path)) +
      geom_line(linewidth=0.7,alpha=0.6) +
      geom_line(data=df_mean_s,aes(x=t, y=EX),
                color="black", linewidth=1.2, inherit.aes=FALSE) +
      labs(x="t", y=expression(X[t]),
           title=paste0("GBM paths  —  sigma=", s, ", a=", a, ", N=", N)) +
      theme_classic(base_size=12) +
      theme(legend.position="none"))}



#'*---------- GBM: effect of drift (Iacus 2008, pg. 234) -----------*

# negative drift: a = -0.10 — downward trend, mean declines over time
# zero drift: a = 0.00 — no trend, pure random walk
# positive drift: a = 0.10 — upward trend, mean grows over time
set.seed(123)
for (drift in c(-0.10, 0.0, 0.10)) {
  paths_d <- replicate(M, as.numeric(GBM(x=X0, r=drift, sigma=sigma, T=Tmax, N=N)))
  df_d <- data.frame(
    t = rep(t, times=M),
    X = as.vector(paths_d),
    path = factor(rep(1:M, each=N+1)))
  df_mean_d <- data.frame(t=t, EX=X0*exp(drift*t))
  print(
    ggplot(df_d, aes(x=t, y=X, group=path, color=path)) +
      geom_line(linewidth=0.7,alpha=0.6) +
      geom_line(data=df_mean_d,aes(x=t, y=EX),
                color="black",linewidth=1.2, inherit.aes=FALSE) +
      labs(x="t", y=expression(X[t]),
           title=paste0("GBM paths  —  a=", drift, ", sigma=", sigma, ", N=", N)) +
      theme_classic(base_size=12) +
      theme(legend.position="none"))}
