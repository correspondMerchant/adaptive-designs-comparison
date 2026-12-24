/* Origin: the Nelder-Mead optimizer is a port of scipy.optimize.fmin of SciPy 1.4.1, BSD 3-Clause License. The full notice is in THIRD_PARTY_NOTICES.md. */
/* ms_nm.c -- compiled copy of ms_nm (designs/base/continual.R: port of scipy 1.4.1 fmin) applied to the
 * negative log-likelihoods ms_nll_sat / ms_nll_peak of the same file. Same operations in the same order as the
 * R code (sum in long double as R's sum; min/max propagate NaN as R's; stable ordering with NaN last as R's
 * order), so the result is meant to be bit-identical; ms_nm_check.R verifies this.
 * Build: R CMD SHLIB (PKG_CFLAGS=-ffp-contract=off, see build_ms_nm.sh). */
#include <R.h>
#include <Rinternals.h>
#include <math.h>

static double rmin2(double a, double b) { if (ISNAN(a) || ISNAN(b)) return R_NaN; return a < b ? a : b; }
static double rmax2(double a, double b) { if (ISNAN(a) || ISNAN(b)) return R_NaN; return a > b ? a : b; }

/* ms_sat(x, p) = m / (1 + exp(-g * (x - mid))), g = min(6, |p1|), mid = |p2|, m = min(1, max(0, |p3|)) */
/* ms_peak(x, p) = 1 / (1 + exp(-(p1 + b1 x + b2 x^2))), b1 = min(6, |p2|), b2 = -|p3| */
static double nll(int model, const double *p, const double *x, const double *y, const double *w, int n) {
  long double s = 0.0;
  if (model == 1) {
    double g = rmin2(6.0, fabs(p[0])), mid = fabs(p[1]), m = rmin2(1.0, rmax2(0.0, fabs(p[2])));
    double ng = -g;
    for (int i = 0; i < n; i++) {
      double pr = m / (1.0 + exp(ng * (x[i] - mid)));
      double L = pr * y[i] + (1.0 - pr) * (1.0 - y[i]);
      if (!ISNAN(L) && L < 0) L = R_NaN;
      double lg = (L > 0) ? log(L) : ((L == 0) ? R_NegInf : R_NaN);
      s += w[i] * lg;
    }
  } else {
    double b1 = rmin2(6.0, fabs(p[1])), b2 = -fabs(p[2]);
    for (int i = 0; i < n; i++) {
      double xx = x[i] * x[i];
      double eta = p[0] + b1 * x[i] + b2 * xx;
      double pr = 1.0 / (1.0 + exp(-eta));
      double L = pr * y[i] + (1.0 - pr) * (1.0 - y[i]);
      if (!ISNAN(L) && L < 0) L = R_NaN;
      double lg = (L > 0) ? log(L) : ((L == 0) ? R_NegInf : R_NaN);
      s += w[i] * lg;
    }
  }
  double v;
  if (s > DBL_MAX) v = R_PosInf; else if (s < -DBL_MAX) v = R_NegInf; else v = (double) s;
  return -v;
}

/* R's isTRUE(a < b): FALSE when either is NaN */
static int lt(double a, double b) { return !ISNAN(a) && !ISNAN(b) && a < b; }
static int le(double a, double b) { return !ISNAN(a) && !ISNAN(b) && a <= b; }

/* stable sort of fsim (NaN last) carrying the rows of sim (N1 x N, row-major here) */
static void order_sim(double *fsim, double *sim, int N1, int N) {
  for (int i = 1; i < N1; i++) {
    double f = fsim[i]; double row[8];
    for (int k = 0; k < N; k++) row[k] = sim[i * N + k];
    int j = i - 1;
    /* move j while fsim[j] > f in R's order: NaN is greater than everything; NaN vs NaN equal */
    while (j >= 0) {
      double a = fsim[j];
      int greater = ISNAN(f) ? 0 : (ISNAN(a) ? 1 : (a > f));
      if (!greater) break;
      fsim[j + 1] = fsim[j];
      for (int k = 0; k < N; k++) sim[(j + 1) * N + k] = sim[j * N + k];
      j--;
    }
    fsim[j + 1] = f;
    for (int k = 0; k < N; k++) sim[(j + 1) * N + k] = row[k];
  }
}

SEXP ms_nm_c(SEXP sx, SEXP sy, SEXP sw, SEXP sx0, SEXP smodel) {
  int n = LENGTH(sx), N = LENGTH(sx0), N1 = N + 1, model = asInteger(smodel);
  const double *x = REAL(sx), *y = REAL(sy), *w = REAL(sw), *x0 = REAL(sx0);
  double xatol = 1e-4, fatol = 1e-4;
  double sim[8 * 8], fsim[8], xbar[8], xr[8], xe[8], xc[8], xcc[8];
  if (N > 7) error("ms_nm_c: at most 7 parameters");
  for (int j = 0; j < N1; j++) for (int k = 0; k < N; k++) sim[j * N + k] = x0[k];
  for (int k = 0; k < N; k++) sim[(k + 1) * N + k] = (x0[k] != 0) ? (1 + 0.05) * x0[k] : 0.00025;
  int maxit = 200 * N;
  for (int j = 0; j < N1; j++) fsim[j] = nll(model, sim + j * N, x, y, w, n);
  int fcalls = N1;
  order_sim(fsim, sim, N1, N);
  int it = 1;
  while (fcalls < maxit && it < maxit) {
    /* max(abs(sim[-1, ] - rep(sim[1, ], each = N))) <= xatol and max(abs(fsim[1] - fsim[-1])) <= fatol */
    double m1 = R_NegInf; int nan1 = 0;
    for (int j = 1; j < N1; j++) for (int k = 0; k < N; k++) {
      double d = fabs(sim[j * N + k] - sim[k]);
      if (ISNAN(d)) nan1 = 1; else if (d > m1) m1 = d;
    }
    double m2 = R_NegInf; int nan2 = 0;
    for (int j = 1; j < N1; j++) {
      double d = fabs(fsim[0] - fsim[j]);
      if (ISNAN(d)) nan2 = 1; else if (d > m2) m2 = d;
    }
    if (!nan1 && m1 <= xatol && !nan2 && m2 <= fatol) break;
    for (int k = 0; k < N; k++) xbar[k] = sim[k];
    for (int i = 1; i < N; i++) for (int k = 0; k < N; k++) xbar[k] = xbar[k] + sim[i * N + k];
    for (int k = 0; k < N; k++) xbar[k] = xbar[k] / N;
    double *xw = sim + N * N;   /* row N1 (index N) */
    for (int k = 0; k < N; k++) xr[k] = 2 * xbar[k] - xw[k];
    double fxr = nll(model, xr, x, y, w, n); fcalls++;
    int shrink = 0;
    if (lt(fxr, fsim[0])) {
      for (int k = 0; k < N; k++) xe[k] = 3 * xbar[k] - 2 * xw[k];
      double fxe = nll(model, xe, x, y, w, n); fcalls++;
      if (lt(fxe, fxr)) { for (int k = 0; k < N; k++) xw[k] = xe[k]; fsim[N] = fxe; }
      else { for (int k = 0; k < N; k++) xw[k] = xr[k]; fsim[N] = fxr; }
    } else if (lt(fxr, fsim[N - 1])) {
      for (int k = 0; k < N; k++) xw[k] = xr[k]; fsim[N] = fxr;
    } else {
      if (lt(fxr, fsim[N])) {
        for (int k = 0; k < N; k++) xc[k] = 1.5 * xbar[k] - 0.5 * xw[k];
        double fxc = nll(model, xc, x, y, w, n); fcalls++;
        if (le(fxc, fxr)) { for (int k = 0; k < N; k++) xw[k] = xc[k]; fsim[N] = fxc; } else shrink = 1;
      } else {
        for (int k = 0; k < N; k++) xcc[k] = 0.5 * xbar[k] + 0.5 * xw[k];
        double fxcc = nll(model, xcc, x, y, w, n); fcalls++;
        if (lt(fxcc, fsim[N])) { for (int k = 0; k < N; k++) xw[k] = xcc[k]; fsim[N] = fxcc; } else shrink = 1;
      }
      if (shrink) for (int j = 1; j < N1; j++) {
        for (int k = 0; k < N; k++) sim[j * N + k] = sim[k] + 0.5 * (sim[j * N + k] - sim[k]);
        fsim[j] = nll(model, sim + j * N, x, y, w, n); fcalls++;
      }
    }
    order_sim(fsim, sim, N1, N);
    it++;
  }
  SEXP out = PROTECT(allocVector(REALSXP, N + 3));
  for (int k = 0; k < N; k++) REAL(out)[k] = sim[k];
  REAL(out)[N] = fsim[0]; REAL(out)[N + 1] = fcalls; REAL(out)[N + 2] = it;
  UNPROTECT(1);
  return out;
}
