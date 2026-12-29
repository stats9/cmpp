# Simulated example data. Both cumulative incidences follow the proportional hazards model of Jeong and Fine (2007):
# F_k(t; z) = 1 - exp[-tau_k exp(z' beta_k) {exp(rho_k t) - 1} / rho_k]
set.seed(2027)
n <- 400
treatment <- rep(0:1, each = n / 2)
age <- round(rnorm(n, 60, 8))
z <- cbind(treatment, (age - 60) / 10)
truth <- list(c(tau = 0.12, rho = -0.25, -0.6, 0.3), c(tau = 0.06, rho = -0.20, 0.2, 0.2))
end <- sapply(truth, function(p) 1 - exp(p[1] * exp(z %*% p[3:4]) / p[2]))
stopifnot(all(rowSums(end) < 1))
u <- runif(n)
type <- ifelse(u < end[, 1], 1L, ifelse(u < end[, 1] + end[, 2], 2L, 0L))
event_time <- rep(Inf, n)
for (k in 1:2) {
  i <- type == k
  p <- truth[[k]]
  F <- if (k == 1) u[i] else u[i] - end[i, 1]
  event_time[i] <- log(1 - p[2] * log(1 - F) / (p[1] * exp(z[i, ] %*% p[3:4]))) / p[2]
}
censoring <- runif(n, 2, 12)
sim_risks <- data.frame(treatment, age, time = round(pmin(event_time, censoring), 3) + 0.001,
                        cause = ifelse(event_time <= censoring, type, 0L))
save(sim_risks, file = "data/sim_risks.rda", version = 2, compress = "xz")
