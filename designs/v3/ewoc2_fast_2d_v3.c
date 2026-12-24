/* Origin: follows the published method of Jimenez JL, Tighiouart M (2022), J R Stat Soc C, doi 10.1111/rssc.12598, and the authors' code at
 * https://github.com/jjimenezm1989/Phase-I-II-design-combining-two-cytotoxics (no license stated there).
 * Written anew for this study. See THIRD_PARTY_NOTICES.md. */
/* ewoc2_fast_2d_v3.c -- two inner loops of the EWOC-2 rule (designs/base/ewoc2.R) in C, for speed only.
 * ewoc2_tox_ll_c: tox_ll -- for each observation i (in order), ll <- ll + pnorm(a0 + a1 x + a2 y + a3 x y,
 *   lower = (z == 1), log.p = TRUE), over all draws; same operation order as the R expression.
 * ewoc2_ltarget_c: the closure ltarget inside eff_posterior -- B = (u1, zb(u2), zb(u3), zb(u4), u5, u6) with
 *   zb(z) = qgamma(pnorm(z, log.p = TRUE), 0.1, rate 0.1, log.p = TRUE); eta = mm_t(Xd, B) (same summation order as
 *   mm_t); ll = colSums(pnorm(eta * (2 e - 1), log.p = TRUE)) with a long double sum as colSums; lp = the three
 *   N(0, 10^2) log densities plus rowSums of the three N(0, 1) log densities (long double, as rowSums).
 * Observations with the same design row and the same outcome give the same term, so each distinct term is computed
 * once (grp: 1-based group of each observation, rep: one observation of each group) and the terms are then added
 * in the original observation order: the sum is the same sequence of additions as in R.
 * The R math library functions are the ones R itself calls (pnorm, qgamma, dnorm). check_ewoc2_fast_v3_2d.R
 * verifies identical results against the R code on every call inside whole trials. */
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/BLAS.h>
#include <math.h>
#ifndef FCONE
# define FCONE
#endif

#pragma GCC optimize ("fp-contract=off")

SEXP ewoc2_tox_ll_c(SEXP sa0, SEXP sa1, SEXP sa2, SEXP sa3, SEXP sx, SEXP sy, SEXP sz, SEXP sll, SEXP sgrp, SEXP srep) {
  int M = length(sa0), n = length(sx), ng = length(srep);
  const double *a0 = REAL(sa0), *a1 = REAL(sa1), *a2 = REAL(sa2), *a3 = REAL(sa3), *x = REAL(sx), *y = REAL(sy);
  const double *z = REAL(sz);
  const int *grp = INTEGER(sgrp), *rep = INTEGER(srep);
  SEXP ans = PROTECT(allocVector(REALSXP, M));
  double *ll = REAL(ans);
  const double *l0 = REAL(sll);
  double *val = (double *) R_alloc((size_t) (ng > 0 ? ng : 1), sizeof(double));
  for (int s = 0; s < M; s++) {
    for (int g = 0; g < ng; g++) {
      int i = rep[g] - 1;
      int low = (z[i] == 1.0);
      double xi = x[i], yi = y[i];
      double t1 = a1[s] * xi, t2 = a2[s] * yi, t3 = a3[s] * xi; t3 = t3 * yi;
      double eta = a0[s] + t1; eta = eta + t2; eta = eta + t3;
      val[g] = pnorm(eta, 0.0, 1.0, low, 1);
    }
    double acc = (length(sll) == 1) ? l0[0] : l0[s];
    for (int i = 0; i < n; i++) acc = acc + val[grp[i] - 1];
    ll[s] = acc;
  }
  UNPROTECT(1);
  return ans;
}

static double zb1(double z, double scale) {
  return qgamma(pnorm(z, 0.0, 1.0, 1, 1), 0.1, scale, 1, 1);
}

/* U: K x 6 draws; Xd: n x 6 design; e: response 0/1 (double), length n; grp, rep: groups of identical terms.
 * Returns list(lt = log target, zb = K x 3 matrix of zb(u2), zb(u3), zb(u4)) so the caller can build B without
 * calling qgamma again (same values). */
SEXP ewoc2_ltarget_c(SEXP sU, SEXP sXd, SEXP se, SEXP sgrp, SEXP srep) {
  int K = nrows(sU), n = nrows(sXd), ng = length(srep);
  const double *U = REAL(sU), *X = REAL(sXd), *e = REAL(se);
  const int *grp = INTEGER(sgrp), *rep = INTEGER(srep);
  double scale = 1.0 / 0.1;
  SEXP ans = PROTECT(allocVector(REALSXP, K));
  SEXP zbm = PROTECT(allocMatrix(REALSXP, K, 3));
  double *out = REAL(ans), *Z = REAL(zbm);
  double *val = (double *) R_alloc((size_t) (ng > 0 ? ng : 1), sizeof(double));
  for (int k = 0; k < K; k++) {
    double b[6];
    b[0] = U[k];
    b[1] = zb1(U[k + (size_t) K], scale);
    b[2] = zb1(U[k + 2 * (size_t) K], scale);
    b[3] = zb1(U[k + 3 * (size_t) K], scale);
    b[4] = U[k + 4 * (size_t) K];
    b[5] = U[k + 5 * (size_t) K];
    Z[k] = b[1]; Z[k + (size_t) K] = b[2]; Z[k + 2 * (size_t) K] = b[3];
    for (int g = 0; g < ng; g++) {
      int i = rep[g] - 1;
      double eta = X[i] * b[0];
      for (int j = 1; j < 6; j++) { double t = X[i + (size_t) j * n] * b[j]; eta = eta + t; }
      double v = eta * (2 * e[i] - 1);
      val[g] = pnorm(v, 0.0, 1.0, 1, 1);
    }
    long double ll = 0.0;
    for (int i = 0; i < n; i++) ll += val[grp[i] - 1];
    double lp = dnorm(U[k], 0.0, 10.0, 1) + dnorm(U[k + 4 * (size_t) K], 0.0, 10.0, 1);
    lp = lp + dnorm(U[k + 5 * (size_t) K], 0.0, 10.0, 1);
    long double rs = 0.0;
    for (int j = 1; j <= 3; j++) rs += dnorm(U[k + j * (size_t) K], 0.0, 1.0, 1);
    lp = lp + (double) rs;
    out[k] = (double) ll + lp;
  }
  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(res, 0, ans); SET_VECTOR_ELT(res, 1, zbm);
  UNPROTECT(3);
  return res;
}

static int not_finite(const double *x, R_xlen_t n) {
  int bad = 0;
  for (R_xlen_t i = 0; i < n; i++) bad |= !R_FINITE(x[i]);
  return bad;
}

/* eff_lpost(th, Xd, e) of designs/base/ewoc2.R:
 *   b <- c(th[1], zb(th[2:4]), th[5:6]); eta <- drop(Xd %*% b) (R's matprod: dgemv, or the long double simple
 *   product when an input may hold NaN / Inf); sum(pnorm(eta, log)[e == 1]) + sum(pnorm(eta, upper, log)[e == 0]) +
 *   sum(dnorm(th[c(1, 5, 6)], 0, 10, log)) + sum(dnorm(th[2:4], log)), each sum in long double. */
SEXP ewoc2_lpost_c(SEXP sth, SEXP sXd, SEXP se) {
  const double *th = REAL(sth), *X = REAL(sXd), *e = REAL(se);
  int n = nrows(sXd), p = 6, ione = 1;
  double scale = 1.0 / 0.1, one = 1.0, zero = 0.0;
  double b[6];
  b[0] = th[0]; b[1] = zb1(th[1], scale); b[2] = zb1(th[2], scale); b[3] = zb1(th[3], scale);
  b[4] = th[4]; b[5] = th[5];
  double *eta = (double *) R_alloc((size_t) (n > 0 ? n : 1), sizeof(double));
  if (n > 0) {
    if (not_finite(X, (R_xlen_t) n * p) || not_finite(b, p)) {
      for (int i = 0; i < n; i++) { long double s = 0.0; for (int k = 0; k < p; k++) s += X[i + (size_t) k * n] * b[k]; eta[i] = (double) s; }
    } else {
      F77_CALL(dgemv)("N", &n, &p, &one, X, &n, b, &ione, &zero, eta, &ione FCONE);
    }
  }
  long double s1 = 0.0, s0 = 0.0, s3 = 0.0, s4 = 0.0;
  for (int i = 0; i < n; i++) if (e[i] == 1) s1 += pnorm(eta[i], 0.0, 1.0, 1, 1);
  for (int i = 0; i < n; i++) if (e[i] == 0) s0 += pnorm(eta[i], 0.0, 1.0, 0, 1);
  s3 += dnorm(th[0], 0.0, 10.0, 1); s3 += dnorm(th[4], 0.0, 10.0, 1); s3 += dnorm(th[5], 0.0, 10.0, 1);
  s4 += dnorm(th[1], 0.0, 1.0, 1); s4 += dnorm(th[2], 0.0, 1.0, 1); s4 += dnorm(th[3], 0.0, 1.0, 1);
  double r = (double) s1 + (double) s0; r = r + (double) s3; r = r + (double) s4;
  return ScalarReal(r);
}
