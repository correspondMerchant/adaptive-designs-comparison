## Origin: ported from https://github.com/ISIDLSHTM/CoBeDOA (Python), MIT License, Copyright (c) 2022 ISIDLSHTM.
## Paper: Benest J et al. (2022), Vaccines 10:1838. The full notice is in THIRD_PARTY_NOTICES.md.
# cobe_env.R -- true dose-efficacy curves of Benest et al. (2022) objective 1, rebuilt in R.
# Port of useful_functions.smooth_1D / _smooth_1D and pickling_for_environments/pickling.py lines 4-50
# of the authors' code (the authors' repository CoBeDOA-main). The .npy files are not in the repository, so the
# curves are regenerated with the same nearest-neighbor smoothing (float32 storage as in the code).
# Checked against the stored values in CoBeDOA_Data-main/__Objective_1_Database.db by accept_cobe.R.

f32 <- function(x) readBin(writeBin(as.numeric(x), raw(), size = 4), "numeric", size = 4, n = length(x))

np_linspace <- function(a, b, n) {
  step <- (b - a) / (n - 1)
  y <- (0:(n - 1)) * step + a
  y[n] <- b
  y
}

# _smooth_1D(data, value, m, xlim, xres): mean of the m nearest data values at each grid point,
# with the authors' exact insertion rule (replace the first slot whose distance is larger, then
# re-sort the slots by decreasing distance; numpy argsort on <= 16 items is a stable insertion sort).
smooth1_once <- function(data, value, m, xlim, xres) {
  xs <- np_linspace(xlim[1], xlim[2], xres)
  out <- numeric(xres)
  for (ip in seq_along(xs)) {
    x <- xs[ip]
    dist <- rep(Inf, m); vals <- rep(1, m)
    dd <- sqrt((data - x)^2)
    for (k in seq_along(data)) {
      ds <- dd[k]
      for (s in seq_len(m)) {
        if (ds < dist[s]) { dist[s] <- ds; vals[s] <- value[k]; break }
      }
      o <- order(-dist, method = "radix")
      dist <- dist[o]; vals <- vals[o]
    }
    out[ip] <- mean(vals)
  }
  list(p = xs, v = f32(out))
}

smooth1 <- function(data, value, iterations = 10, m = 2, xlim = c(0, 1), xres = 6) {
  r <- smooth1_once(data, value, 1, xlim, xres)
  for (i in seq_len(iterations)) {
    r <- smooth1_once(c(data, r$p), c(value, r$v), m, xlim, xres)
  }
  smooth1_once(r$p, r$v, m, xlim, xres)
}

# Scenario definitions copied from pickling.py (objective 1, environments 1..7)
cobe_env1 <- function(k) {
  r <- switch(k,
    { z <- smooth1(c(-0.5, 1.5), c(0.05, 0.95), 11, 21, xlim = c(-1, 2), xres = 301)
      list(p = z$p[101:201], v = z$v[101:201]) },
    smooth1(c(0, 1), c(0.05, 0.9), 21, 9, xres = 101),
    { z <- smooth1(c(-0.2, .1, .5, .9, 1.2), c(0.1, 0.5, 0.8, 0.55, 0.2), 21, 15, xlim = c(-0.5, 1.5), xres = 201)
      list(p = z$p[51:151], v = z$v[51:151]) },
    smooth1(c(0, .2, .4, .6, .7, 1), c(0.05, 0.1, 0.15, 0.3, 0.7, 0.5), 21, 5, xres = 101),
    smooth1(c(0, .2, .4, .6, .8, 1), c(.8, .7, .3, .15, .1, 0.05), 21, 5, xres = 101),
    smooth1(c(0, .2, .55, .65, 1), c(.3, .5, .7, .50, .7), 21, 5, xres = 101),
    smooth1(c(0, .5, 1), c(0.75, 0.85, .75), 11, 11, xlim = c(0, 1), xres = 101))
  data.frame(dose = r$p, eff = r$v)
}
