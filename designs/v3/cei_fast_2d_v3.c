/* cei_fast_2d_v3.c -- two inner loops of the cEI rule (designs/base/cei.R) in C, for speed only.
 * cei_ll_c: the importance-weight loop of cei_fit. For every prior draw s it builds the same kernel matrix as
 *   cei_fit, factors it with the LAPACK routine that R's chol calls (dpotrf, upper), solves with the BLAS
 *   routine that R's backsolve calls (dtrsm), and sums with long double accumulation as R's sum does.
 * cei_post_c: cei_post followed by cei_chol(C + diag(1e-8, nc)) as in the prep step of cei_step. The
 *   matrix-vector product uses dgemv and crossprod(V) uses dsyrk, as R's %*% and crossprod do.
 * Both reproduce the jitter fallback of cei_chol with R's two-pass long double mean. check_cei_fast_v3_2d.R
 * verifies identical results against the R code on every call inside whole trials. */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Lapack.h>
#include <R_ext/BLAS.h>
#include <math.h>
#include <string.h>
#ifndef FCONE
# define FCONE
#endif

/* mean of the diagonal in long double, corrected once by the mean of the residuals */
static double r_mean_diag(const double *M, int m) {
  long double centre = 0.0;
  for (int pass = 0; pass < 2; pass++) {
    long double s = 0.0;
    for (int i = 0; i < m; i++) s += M[i + (size_t) i * m] - centre;
    centre += s / m;
    if (!R_FINITE((double) centre)) break;
  }
  return (double) centre;
}

/* chol of R: copy, zero the lower triangle, dpotrf("U"); returns info */
static int r_chol(const double *M, double *L, int m) {
  int info = 0;
  memcpy(L, M, sizeof(double) * (size_t) m * m);
  for (int j = 0; j < m; j++) for (int i = j + 1; i < m; i++) L[i + (size_t) j * m] = 0.0;
  F77_CALL(dpotrf)("U", &m, L, &m, &info FCONE);
  return info;
}

/* cei_chol: chol(M), on failure jitter 1e-10 * mean(diag(M)) * 10^k added to the diagonal */
static void r_cei_chol(const double *M, double *L, double *work, int m) {
  int info = r_chol(M, L, m);
  if (info == 0) return;
  double jit = 1e-10 * r_mean_diag(M, m);
  while (info != 0) {
    jit = jit * 10;
    memcpy(work, M, sizeof(double) * (size_t) m * m);
    for (int i = 0; i < m; i++) work[i + (size_t) i * m] = work[i + (size_t) i * m] + jit;
    info = r_chol(work, L, m);
  }
}

SEXP cei_ll_c(SEXP sD1, SEXP sD2, SEXP sr, SEXP snu, SEXP sdraws, SEXP sn, SEXP sW) {
  int m = length(sr);
  int S0 = nrows(sdraws);
  const double *D1 = REAL(sD1), *D2 = REAL(sD2), *r = REAL(sr), *nu = REAL(snu), *dr = REAL(sdraws);
  double n = asReal(sn), W = asReal(sW);
  SEXP ans = PROTECT(allocVector(REALSXP, S0));
  double *ll = REAL(ans);
  double *K = (double *) R_alloc((size_t) m * m, sizeof(double));
  double *Mj = (double *) R_alloc((size_t) m * m, sizeof(double));
  double *L = (double *) R_alloc((size_t) m * m, sizeof(double));
  double *v = (double *) R_alloc((size_t) m, sizeof(double));
  double one = 1.0; int ione = 1;
  double nm = n - (double) m;
  for (int s = 0; s < S0; s++) {
    double l1 = dr[s], l2 = dr[s + S0], nv = dr[s + 2 * (size_t) S0], ta = dr[s + 3 * (size_t) S0];
    double c1 = 2 * (l1 * l1), c2 = 2 * (l2 * l2), nv2 = nv * nv, ta2 = ta * ta;
    for (int j = 0; j < m; j++) for (int i = 0; i < m; i++) {
      size_t k = i + (size_t) j * m;
      double E = D1[k] / c1;
      E = E + D2[k] / c2;
      double val = nv2 * exp(-E);
      if (i == j) val = val + ta2 / nu[i]; else val = val + 0.0;
      K[k] = val;
    }
    r_cei_chol(K, L, Mj, m);
    memcpy(v, r, sizeof(double) * (size_t) m);
    F77_CALL(dtrsm)("L", "U", "T", "N", &m, &ione, &one, L, &m, v, &m FCONE FCONE FCONE FCONE);
    long double sl = 0.0, sv = 0.0;
    for (int i = 0; i < m; i++) sl += log(L[i + (size_t) i * m]);
    for (int i = 0; i < m; i++) { double vv = v[i] * v[i]; sv += vv; }
    double a = (double) sl, b = (double) sv;
    ll[s] = -a - 0.5 * b - nm * log(ta) - W / (2 * (ta * ta));
  }
  UNPROTECT(1);
  return ans;
}

/* D1, D2: P x P squared distances; ui, cand: 1-based indices; r, nu: length m; pre: (beta_P[cand] - cen) / sc;
 * th: (l1, l2, nv, ta). Returns list(mu, sd, R). */
SEXP cei_post_c(SEXP sD1, SEXP sD2, SEXP sui, SEXP scand, SEXP sr, SEXP snu, SEXP spre, SEXP sth) {
  int P = nrows(sD1), m = length(sui), nc = length(scand);
  const double *D1 = REAL(sD1), *D2 = REAL(sD2), *r = REAL(sr), *nu = REAL(snu), *pre = REAL(spre), *th = REAL(sth);
  const int *ui = INTEGER(sui), *cd = INTEGER(scand);
  double l1 = th[0], l2 = th[1], nv = th[2], ta = th[3];
  double c1 = 2 * (l1 * l1), c2 = 2 * (l2 * l2), nv2 = nv * nv, ta2 = ta * ta;
  double *Ku = (double *) R_alloc((size_t) m * m, sizeof(double));
  double *L = (double *) R_alloc((size_t) m * m, sizeof(double));
  double *wk = (double *) R_alloc((size_t) (m > nc ? m : nc) * (m > nc ? m : nc), sizeof(double));
  double *Ks = (double *) R_alloc((size_t) nc * m, sizeof(double));
  double *a = (double *) R_alloc((size_t) m, sizeof(double));
  double *V = (double *) R_alloc((size_t) m * nc, sizeof(double));
  double *CV = (double *) R_alloc((size_t) nc * nc, sizeof(double));
  double *C = (double *) R_alloc((size_t) nc * nc, sizeof(double));
  double one = 1.0, zero = 0.0; int ione = 1;
  /* L <- cei_chol(nv^2 * K(ui, ui) + diag(ta^2 / nu, m)) */
  for (int j = 0; j < m; j++) for (int i = 0; i < m; i++) {
    size_t k = (size_t) (ui[i] - 1) + (size_t) (ui[j] - 1) * P;
    double E = D1[k] / c1; E = E + D2[k] / c2;
    double val = nv2 * exp(-E);
    if (i == j) val = val + ta2 / nu[i]; else val = val + 0.0;
    Ku[i + (size_t) j * m] = val;
  }
  r_cei_chol(Ku, L, wk, m);
  /* Ks <- nv^2 * K(cand, ui) */
  for (int j = 0; j < m; j++) for (int i = 0; i < nc; i++) {
    size_t k = (size_t) (cd[i] - 1) + (size_t) (ui[j] - 1) * P;
    double E = D1[k] / c1; E = E + D2[k] / c2;
    Ks[i + (size_t) j * nc] = nv2 * exp(-E);
  }
  /* a <- backsolve(L, backsolve(L, r, transpose = TRUE)) */
  memcpy(a, r, sizeof(double) * (size_t) m);
  F77_CALL(dtrsm)("L", "U", "T", "N", &m, &ione, &one, L, &m, a, &m FCONE FCONE FCONE FCONE);
  F77_CALL(dtrsm)("L", "U", "N", "N", &m, &ione, &one, L, &m, a, &m FCONE FCONE FCONE FCONE);
  /* V <- backsolve(L, t(Ks), transpose = TRUE) */
  for (int j = 0; j < nc; j++) for (int i = 0; i < m; i++) V[i + (size_t) j * m] = Ks[j + (size_t) i * nc];
  F77_CALL(dtrsm)("L", "U", "T", "N", &m, &nc, &one, L, &m, V, &m FCONE FCONE FCONE FCONE);
  /* mu <- pre + as.vector(Ks %*% a) */
  SEXP smu = PROTECT(allocVector(REALSXP, nc));
  double *mu = REAL(smu);
  double *ka = (double *) R_alloc((size_t) nc, sizeof(double));
  F77_CALL(dgemv)("N", &nc, &m, &one, Ks, &nc, a, &ione, &zero, ka, &ione FCONE);
  for (int i = 0; i < nc; i++) mu[i] = pre[i] + ka[i];
  /* C <- nv^2 * K(cand, cand) - crossprod(V) */
  F77_CALL(dsyrk)("U", "T", &nc, &m, &one, V, &m, &zero, CV, &nc FCONE FCONE);
  for (int col = 1; col < nc; col++) for (int row = 0; row < col; row++) CV[col + (size_t) row * nc] = CV[row + (size_t) col * nc];
  for (int j = 0; j < nc; j++) for (int i = 0; i < nc; i++) {
    size_t k = (size_t) (cd[i] - 1) + (size_t) (cd[j] - 1) * P;
    double E = D1[k] / c1; E = E + D2[k] / c2;
    C[i + (size_t) j * nc] = nv2 * exp(-E) - CV[i + (size_t) j * nc];
  }
  SEXP ssd = PROTECT(allocVector(REALSXP, nc));
  double *sd = REAL(ssd);
  for (int i = 0; i < nc; i++) { double d = C[i + (size_t) i * nc]; double v2 = (d < 1e-12) ? 1e-12 : d;
    if (ISNAN(d)) v2 = d; sd[i] = sqrt(v2); }
  /* R <- cei_chol(C + diag(1e-8, nc)) */
  for (int j = 0; j < nc; j++) for (int i = 0; i < nc; i++) {
    size_t k = i + (size_t) j * nc;
    C[k] = (i == j) ? C[k] + 1e-8 : C[k] + 0.0;
  }
  SEXP sR = PROTECT(allocMatrix(REALSXP, nc, nc));
  r_cei_chol(C, REAL(sR), wk, nc);
  SEXP out = PROTECT(allocVector(VECSXP, 3));
  SET_VECTOR_ELT(out, 0, smu); SET_VECTOR_ELT(out, 1, ssd); SET_VECTOR_ELT(out, 2, sR);
  SEXP nms = PROTECT(allocVector(STRSXP, 3));
  SET_STRING_ELT(nms, 0, mkChar("mu")); SET_STRING_ELT(nms, 1, mkChar("sd")); SET_STRING_ELT(nms, 2, mkChar("R"));
  setAttrib(out, R_NamesSymbol, nms);
  UNPROTECT(5);
  return out;
}
