## breakeven.R -- the variance between tunings (tau, six tunings, K 4) at which the step 2 lower end against the 5 by 5 is 0.
D <- read.csv("two_drugs/v6_large/out/d2_large.csv")
lo <- function(t, d, m) { s2 <- m^2 + t^2; d - qt(1 - 0.025 / 4, s2^2 / (t^4 / 5)) * sqrt(s2) }
for (i in which(D$vs == "factorial5")) cat(sprintf("%s vs 5x5: lower end 0 at tau %.4f (used %.4f)\n", D$version[i],
  uniroot(function(t) lo(t, D$d[i], D$mcse[i]), c(1e-4, 0.05), tol = 1e-10)$root, D$tau[i]))
