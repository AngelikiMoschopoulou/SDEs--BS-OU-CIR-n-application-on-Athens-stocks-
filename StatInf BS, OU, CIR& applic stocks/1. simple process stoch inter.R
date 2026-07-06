## 1st plot
#'* Simple adapted process X_t *
## piecewise constant on (t_{k-1}, t_k]

set.seed(123)

T  <- 1
N  <- 8   #number of intervals
t_grid <- seq(0, T, length.out = N + 1)  # 0 = t0 < ... < tN
dt <- diff(t_grid)

#BΜ W_t στα σημεία t_k
W <- numeric(N + 1)
W[1] <- 0
for (k in 2:(N + 1)) {W[k] <- W[k - 1] + rnorm(1, mean = 0, sd = sqrt(dt[k - 1]))}
##προσαρμοσμένα e_k
e_k <- W[1:N]

#Plot X_t με οριζόντια segments
ylim_range <- range(e_k) + c(-0.5, 0.5)
plot(NA, NA, xlim = c(0, T), ylim = ylim_range, xlab = "t",ylab = "X_t", main = "Simple adapted process X_t")
grid(col = "grey90")

##X_t = e_k στο (t_{k-1}, t_k]
for (k in 1:N) {segments(x0 = t_grid[k], y0 = e_k[k], x1 = t_grid[k+1], y1 = e_k[k], lwd = 2)}

##jumps
for (k in 2:N) {segments(x0 = t_grid[k], y0 = e_k[k-1], x1 = t_grid[k], y1 = e_k[k], lty = 2)}
points(t_grid[-1], e_k, pch = 19)  # τα e_k στα t_k

