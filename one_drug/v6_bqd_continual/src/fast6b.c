/* Origin: follows the published method of Tian F, Lin R, Wang L, Yuan Y (2024), Stat Methods Med Res, doi 10.1177/09622802241239268,
 * and the authors' code at https://github.com/FTBIOS666/Bayesian-quasi-likelihood-dose-ranging-design (no license stated there).
 * Written anew for this study. See THIRD_PARTY_NOTICES.md.
 * Origin: ported from https://github.com/ISIDLSHTM/Model_Size_Selection (Python), MIT License, Copyright (c) 2022 ISIDLSHTM.
 * Paper: Benest J et al. (2022), Vaccines 10:756. The full notice is in THIRD_PARTY_NOTICES.md.
 * Origin: the Nelder-Mead optimizer is a port of scipy.optimize.fmin of SciPy 1.4.1, BSD 3-Clause License. The full notice is in THIRD_PARTY_NOTICES.md. */
/* fast6.c -- V6 run of the quasi-likelihood and continual designs, one drug. (1) the V3 trial engine (engine_v3.R, run_trial_v2, one drug, shared safety rule) in C,
 * same order of operations and same use of R's random numbers; (2) the learning of the continual design in C, with the
 * starting-dose option; other designs call back their unchanged R rule; (3) bqd_analyse of designs/base/bqd.R in C (same draws);
 * (4) the quasi-likelihood final statistic from many posterior draws; (5) bsa_post_mean of designs/base/bsa.R in C.
 * The optimizer is the text of one_drug/v3/src/ms_nm.c. check_v6.R compares everything with saved V3 trials. */
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Utils.h>
#include <R_ext/Random.h>
#include <math.h>
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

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

static void nm(int model, const double *x0, int N, const double *x, const double *y, const double *w, int n, double *par) {
  int N1 = N + 1;
  double xatol = 1e-4, fatol = 1e-4;
  double sim[8 * 8], fsim[8], xbar[8], xr[8], xe[8], xc[8], xcc[8];
  if (N > 7) error("nm: at most 7 parameters");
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
  for (int k = 0; k < N; k++) par[k] = sim[k];
}

/* ------------------------------------------------------------------ continual design: one dose decision */
static const double PX[6] = {1, 1, 5, 5, 9, 9}, PY[6] = {1, 0, 1, 0, 1, 0}, PN[6] = {10, 90, 50, 50, 90, 10};
static double f_sat(double x, const double *p) {
  double g = rmin2(6.0, fabs(p[0])), mid = fabs(p[1]), m = rmin2(1.0, rmax2(0.0, fabs(p[2])));
  return m / (1.0 + exp(-g * (x - mid)));
}
static double f_peak(double x, const double *p) {
  double b1 = rmin2(6.0, fabs(p[1])), b2 = -fabs(p[2]);
  return 1.0 / (1.0 + exp(-(p[0] + b1 * x + b2 * (x * x))));
}
/* one level drawn with probability proportional to w, with the random number and the order of ties of R's sample.int */
static int draw1(double *w, int n) {
  int level[64], k = 0; double total = 0;
  for (int i = 0; i < n; i++) { if (!R_FINITE(w[i])) error("draw1: weight is not finite"); if (w[i] > 0) total += w[i]; level[i] = i; }
  for (int i = 0; i < n; i++) w[i] /= total;
  revsort(w, level, n);
  double u = unif_rand(), reached = w[0];
  while (k < n - 1 && u > reached) reached += w[++k];
  return level[k];
}
/* li, y: patients 0..n-1; ob: outcome known. par: eff_score, pseudo, lambda, model (0 weighted, 1 saturating), prior,
 * p_goal. Levels are 0-based here. */
static int next_cont(int n, const int *li, const int *y, const int *ob, int L, const double *lev, const int *open, int sj,
                     const double *par) {
  int mn = L, mx = -1, nc = 0, cand[64], j;
  for (int i = 0; i < n; i++) if (li[i] > 0) { if (li[i] - 1 < mn) mn = li[i] - 1; if (li[i] - 1 > mx) mx = li[i] - 1; }
  for (int k = 0; k < L; k++) if (open[k]) cand[nc++] = k;
  if (!nc) cand[nc++] = 0;
  if (mx < 0) j = sj;
  else {
    int w0 = mn - 1 < sj ? mn - 1 : sj, w1 = mx + 1 > sj ? mx + 1 : sj;
    if (w0 < 0) w0 = 0; if (w1 > L - 1) w1 = L - 1;
    /* pooled rows in the order of first appearance, after the six pseudo rows */
    double X[140], Y[140], W[140]; int nr = 6, pos[65][2];
    for (int k = 0; k <= L; k++) pos[k][0] = pos[k][1] = -1;
    for (int r = 0; r < 6; r++) { X[r] = PX[r]; Y[r] = PY[r]; W[r] = PN[r] * par[1]; }
    for (int i = 0; i < n; i++) if (ob[i]) {
      int *q = &pos[li[i]][y[i]];
      if (*q < 0) { *q = nr; X[nr] = li[i] ? 10 * lev[li[i] - 1] : 0.0; Y[nr] = y[i]; W[nr] = 0; nr++; }
      W[*q] += 1;
    }
    if (nr > 6 || par[4] > 0) {
      int sat = par[3] == 1; double ps[3], pp[3], wt[2] = {0.5, 0.5};
      const double s0[3] = {1, 5, 0.8}, q0[3] = {-1, 0.6, -0.05};
      nm(1, s0, 3, X, Y, W, nr, ps);
      if (!sat) {
        nm(2, q0, 3, X, Y, W, nr, pp);
        if (nr > 6) {
          double a = nll(1, ps, X + 6, Y + 6, W + 6, nr - 6), b = nll(2, pp, X + 6, Y + 6, W + 6, nr - 6);
          if (ISNAN(a)) a = R_PosInf; if (ISNAN(b)) b = R_PosInf;
          double m = a < b ? a : b, ua = exp(-(a - m)), ub = exp(-(b - m)), s = (double) ((long double) ua + ub);
          if (R_FINITE(ua) && R_FINITE(ub) && s > 0) { wt[0] = ua / s; wt[1] = ub / s; }
        }
      }
      double U[64], beta = 69 * par[0], mxs = R_NegInf; long double se = 0;
      for (int k = 0; k < nc; k++) {
        double d = lev[cand[k]], x = 10 * d, p = sat ? f_sat(x, ps) : wt[0] * f_sat(x, ps) + wt[1] * f_peak(x, pp);
        double u = ISNAN(p) ? R_NegInf : (p < par[5] ? p : par[5]) - par[2] * d;
        U[k] = beta * u; if (U[k] > mxs) mxs = U[k];
      }
      if (mxs >= 705) for (int k = 0; k < nc; k++) U[k] = U[k] - (mxs - 705);
      for (int k = 0; k < nc; k++) { U[k] = exp(U[k]); se += U[k]; }
      for (int k = 0; k < nc; k++) U[k] = U[k] / (double) se;
      j = cand[draw1(U, nc)];
    } else j = sj;
    if (j < w0) j = w0; if (j > w1) j = w1;
  }
  int best = -1;
  for (int k = 0; k < L; k++) if (open[k] && k <= j) best = k;
  if (best < 0) for (int k = L - 1; k >= 0; k--) if (open[k]) best = k;
  return best < 0 ? 0 : best;
}

/* ------------------------------------------------------------------ engine */
static signed char TX[320][320]; static int TX_ready = 0; static double TX_lim = -1, TX_cut = -1;
static int tox_high(int x, int n, double lim, double cut) {
  if (!TX_ready || TX_lim != lim || TX_cut != cut) { memset(TX, -1, sizeof TX); TX_ready = 1; TX_lim = lim; TX_cut = cut; }
  if (TX[n][x] < 0) TX[n][x] = pbeta(lim, 0.5 + x, 0.5 + n - x, 0, 0) > cut;
  return TX[n][x];
}
/* updates closed, writes open; returns the number of open levels */
static int open_now(int n, double t, int fin, const int *li, const int *tox, const int *drop, const double *tt, double Tt,
                    int L, int hi, int *closed, int *open, double lim, double cut) {
  int nn[64] = {0}, xx[64] = {0}, k, no = 0, was[64];
  for (int i = 0; i < n; i++) if (li[i] > 0 && !drop[i] && (fin || tt[i] + Tt <= t + 1e-9)) { nn[li[i] - 1]++; xx[li[i] - 1] += tox[i]; }
  for (k = 0; k < L; k++) was[k] = closed[k];
  for (k = 0; k < L; k++) if (nn[k] >= 3 && !was[k] && tox_high(xx[k], nn[k], lim, cut)) for (int h = k; h < L; h++) closed[h] = 1;
  for (k = 0; k < L; k++) { open[k] = !closed[k] && k <= hi + 1; no += open[k]; }
  return no;
}
/* rp: N, Tw, Tt, pause, start index (1-based), p_pl, t_pl, tox limit, tox cut, rate, placebo_every, dropout, native
 * (1 continual, 0 call back). cb(n, clock, s, open, li, tt, y, tox) returns list(level indices, stop). */
SEXP engine6(SEXP rp, SEXP sU, SEXP sp, SEXP st, SEXP slev, SEXP ssz, SEXP spar, SEXP cb, SEXP env) {
  const double *r = REAL(rp), *U = REAL(sU), *p = REAL(sp), *pt = REAL(st), *lev = REAL(slev), *par = REAL(spar);
  int N = (int) r[0], pause = (int) r[3], sj = (int) r[4] - 1, every = (int) r[10], native = (int) r[12];
  double Tw = r[1], Tt = r[2], lim = r[7], cut = r[8], rate = r[9];
  int L = LENGTH(slev), nsz = LENGTH(ssz); const int *sz = INTEGER(ssz);
  SEXP Sli = PROTECT(allocVector(INTSXP, N)), Stt = PROTECT(allocVector(REALSXP, N)), Sy = PROTECT(allocVector(INTSXP, N)),
       Stx = PROTECT(allocVector(INTSXP, N));
  int *li = INTEGER(Sli), *y = INTEGER(Sy), *tox = INTEGER(Stx); double *tt = REAL(Stt);
  int *drop = (int *) R_alloc(N, sizeof(int)), *ob = (int *) R_alloc(N, sizeof(int)), *queue = (int *) R_alloc(N + 1, sizeof(int));
  for (int i = 0; i < N; i++) { li[i] = 0; tt[i] = NA_REAL; y[i] = 0; tox[i] = 0; drop[i] = U[3 * i + 2] < r[11]; }
  int closed[64] = {0}, open[64], hi = sj, nq = 0, qi = 0, s = 0, n_enr = 0, ncalls = 0, nclamp = 0, stop = 0;
  double clock = 0;
  GetRNGstate();
  for (int i = 0; i < N; i++) {
    if ((i + 1) % every != 0) {
      if (qi >= nq) {
        s++;
        if (s > nsz) break;
        if (pause && s > 1 && n_enr > 0) { double m = tt[0]; for (int k = 1; k < n_enr; k++) if (tt[k] > m) m = tt[k]; if (m + Tw > clock) clock = m + Tw; }
        if (!open_now(n_enr, clock, 0, li, tox, drop, tt, Tt, L, hi, closed, open, lim, cut)) { stop = 1; break; }
        ncalls++;
        nq = sz[s - 1]; qi = 0;
        if (native == 1) {
          for (int k = 0; k < n_enr; k++) ob[k] = !drop[k] && tt[k] + Tw <= clock + 1e-9;
          queue[0] = next_cont(n_enr, li, y, ob, L, lev, open, sj, par); nq = 1;
        } else {
          PutRNGstate();
          SEXP so = PROTECT(allocVector(LGLSXP, L)); for (int k = 0; k < L; k++) LOGICAL(so)[k] = open[k];
          SEXP a1 = PROTECT(ScalarInteger(n_enr)), a2 = PROTECT(ScalarReal(clock)), a3 = PROTECT(ScalarInteger(s));
          SEXP call = PROTECT(LCONS(cb, CONS(a1, CONS(a2, CONS(a3, CONS(so, list4(Sli, Stt, Sy, Stx)))))));
          SEXP res = PROTECT(eval(call, env));
          GetRNGstate();
          if (LOGICAL(VECTOR_ELT(res, 1))[0]) { stop = 2; UNPROTECT(6); break; }
          SEXP q = VECTOR_ELT(res, 0); int lq = LENGTH(q);
          for (int k = 0; k < nq; k++) queue[k] = INTEGER(q)[k % lq] - 1;
          UNPROTECT(6);
        }
      }
      int d = queue[qi++];
      if (!open_now(n_enr, clock, 0, li, tox, drop, tt, Tt, L, hi, closed, open, lim, cut)) { stop = 1; break; }
      if (!open[d]) { int b = -1; for (int k = 0; k < d; k++) if (open[k]) b = k; if (b < 0) { stop = 1; break; } nclamp++; d = b; }
      li[i] = d + 1; if (d > hi) hi = d;
      y[i] = U[3 * i] < p[d]; tox[i] = U[3 * i + 1] < pt[d];
    } else { y[i] = U[3 * i] < r[5]; tox[i] = U[3 * i + 1] < r[6]; }
    tt[i] = clock; n_enr = i + 1; clock = clock + 1 / rate;
  }
  PutRNGstate();
  double te = 0; if (n_enr) { te = tt[0]; for (int k = 1; k < n_enr; k++) if (tt[k] > te) te = tt[k]; te += Tw; }
  open_now(n_enr, te, 1, li, tox, drop, tt, Tt, L, hi, closed, open, lim, cut);
  SEXP Sop = PROTECT(allocVector(LGLSXP, L)), Ssc = PROTECT(allocVector(REALSXP, 5)), out = PROTECT(allocVector(VECSXP, 6));
  for (int k = 0; k < L; k++) LOGICAL(Sop)[k] = open[k];
  REAL(Ssc)[0] = n_enr; REAL(Ssc)[1] = ncalls; REAL(Ssc)[2] = nclamp; REAL(Ssc)[3] = stop; REAL(Ssc)[4] = te;
  SET_VECTOR_ELT(out, 0, Sli); SET_VECTOR_ELT(out, 1, Stt); SET_VECTOR_ELT(out, 2, Sy); SET_VECTOR_ELT(out, 3, Stx);
  SET_VECTOR_ELT(out, 4, Sop); SET_VECTOR_ELT(out, 5, Ssc);
  UNPROTECT(7);
  return out;
}

/* ------------------------------------------------------------------ bqd_analyse (designs/base/bqd.R), same draws */
static void pava_rows(const double *Y, const double *W, int T, int J, double *out) {   /* W: T x J */
  double cy[65], cw[65];
  for (int t = 0; t < T; t++) {
    cy[0] = cw[0] = 0;
    for (int j = 0; j < J; j++) { double yw = Y[t + (R_xlen_t) T * j] * W[t + (R_xlen_t) T * j]; cy[j + 1] = cy[j] + yw; cw[j + 1] = cw[j] + W[t + (R_xlen_t) T * j]; }
    for (int j = 0; j < J; j++) {
      double best = R_NegInf;
      for (int i = 0; i <= j; i++) { double m = R_PosInf;
        for (int k = j; k < J; k++) { double a = (cy[k + 1] - cy[i]) / (cw[k + 1] - cw[i]); if (a < m) m = a; }
        if (m > best) best = m; }
      out[t + (R_xlen_t) T * j] = best;
    }
  }
}
SEXP bqd_an6(SEXP sa, SEXP sT, SEXP spi) {   /* sa: J x 6 matrix aT bT aE0 bE0 aE1 bE1 */
  int J = nrows(sa), T = asInteger(sT); const double *a = REAL(sa); double up = asReal(spi); size_t M = (size_t) T * J;
  SEXP PI = PROTECT(allocMatrix(REALSXP, T, J)), MU = PROTECT(allocMatrix(REALSXP, T, J)), kt = PROTECT(allocVector(REALSXP, J)),
       ke = PROTECT(allocVector(REALSXP, J)), out = PROTECT(allocVector(VECSXP, 4));
  double *A = (double *) R_alloc(M, 8), *W = (double *) R_alloc(M, 8), *M0 = (double *) R_alloc(M, 8), *M1 = (double *) R_alloc(M, 8), *pi = REAL(PI), *mu = REAL(MU);
#define V(x, y) ((x) * (y) / (((x) + (y)) * ((x) + (y)) * ((x) + (y) + 1)))
  GetRNGstate();
  for (int j = 0; j < J; j++) for (int t = 0; t < T; t++) A[t + (size_t) T * j] = rbeta(a[j], a[j + J]);
  for (int j = 0; j < J; j++) { double w = 1 / V(a[j], a[j + J]); for (int t = 0; t < T; t++) W[t + (size_t) T * j] = w; }
  pava_rows(A, W, T, J, pi);
  for (int j = 0; j < J; j++) {
    for (int t = 0; t < T; t++) M0[t + (size_t) T * j] = rbeta(a[j + 2 * J], a[j + 3 * J]);
    for (int t = 0; t < T; t++) M1[t + (size_t) T * j] = rbeta(a[j + 4 * J], a[j + 5 * J]);
  }
  PutRNGstate();
  for (int j = 0; j < J; j++) { double v0 = V(a[j + 2 * J], a[j + 3 * J]), v1 = V(a[j + 4 * J], a[j + 5 * J]);
    for (int t = 0; t < T; t++) { size_t q = t + (size_t) T * j; double p = pi[q], o = 1 - p;
      A[q] = p * M1[q] + o * M0[q]; W[q] = 1 / (p * p * v1 + o * o * v0); } }
  pava_rows(A, W, T, J, mu);
  for (int j = 0; j < J; j++) { int c1 = 0, c2 = 0;
    for (int t = 0; t < T; t++) { size_t q = t + (size_t) T * j; c1 += (pi[q] - pi[t]) > up; c2 += mu[q] <= mu[t]; }
    REAL(kt)[j] = (double) ((long double) c1 / T); REAL(ke)[j] = (double) ((long double) c2 / T); }
  SET_VECTOR_ELT(out, 0, PI); SET_VECTOR_ELT(out, 1, MU); SET_VECTOR_ELT(out, 2, kt); SET_VECTOR_ELT(out, 3, ke);
  UNPROTECT(5);
  return out;
}

/* ------------------------------------------------------------------ final statistic from many draws */
static uint64_t S[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t nx(void) { uint64_t r = rotl(S[1] * 5, 7) * 9, t = S[1] << 17; S[2] ^= S[0]; S[3] ^= S[1]; S[1] ^= S[2]; S[0] ^= S[3]; S[2] ^= t; S[3] = rotl(S[3], 45); return r; }
static void seed6(uint64_t z) { for (int i = 0; i < 4; i++) { z += 0x9e3779b97f4a7c15ULL; uint64_t x = z; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL; x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL; S[i] = x ^ (x >> 31); } }
/* exact rejection sampler for Beta(a, b), a, b >= 1 (bounded unimodal density): NC equal cells on [0, 1], cell chosen by the
 * alias method with weight = the largest density in the cell, accepted at once below the smallest density in the cell */
#define NC 512
typedef struct { double q[NC], mx[NC], mn[NC]; int al[NC]; double la, lb, lc; } Tab;
static Tab *TB[320][320];
static double dens(const Tab *t, double x) {
  double s = 0; if (t->la > 0) s += t->la * log(x); if (t->lb > 0) s += t->lb * log1p(-x); return exp(s - t->lc);
}
static Tab *tab(int a, int b) {
  if (a < 1 || b < 1 || a >= 320 || b >= 320) error("tab: parameter outside the range");
  if (TB[a][b]) return TB[a][b];
  Tab *t = (Tab *) malloc(sizeof(Tab)); if (!t) error("tab: memory");
  t->la = a - 1; t->lb = b - 1; double mode = (a + b == 2) ? 0.5 : (double) (a - 1) / (a + b - 2); t->lc = 0;
  { double s = 0; if (a > 1) s += t->la * log(mode); if (b > 1) s += t->lb * log1p(-mode); t->lc = s; }   /* density 1 at the mode */
  double f[NC + 1], sum = 0, P[NC];
  for (int i = 0; i <= NC; i++) { double x = (double) i / NC; f[i] = (x == 0 && a > 1) || (x == 1 && b > 1) ? 0 : dens(t, x); }
  for (int i = 0; i < NC; i++) { double lo = (double) i / NC, hi = (double) (i + 1) / NC, m = f[i] > f[i + 1] ? f[i] : f[i + 1];
    t->mn[i] = (f[i] < f[i + 1] ? f[i] : f[i + 1]) * (1 - 1e-12);
    if (mode >= lo && mode <= hi) m = 1; t->mx[i] = m * (1 + 1e-12); sum += t->mx[i]; }
  int sm[NC], lg[NC], ns = 0, nl = 0;
  for (int i = 0; i < NC; i++) { P[i] = t->mx[i] * NC / sum; t->al[i] = i; if (P[i] < 1) sm[ns++] = i; else lg[nl++] = i; }
  while (ns && nl) { int s = sm[--ns], l = lg[nl - 1]; t->q[s] = P[s]; t->al[s] = l; P[l] -= 1 - P[s]; if (P[l] < 1) { nl--; sm[ns++] = l; } }
  while (nl) t->q[lg[--nl]] = 1; while (ns) t->q[sm[--ns]] = 1;
  return TB[a][b] = t;
}
static inline double rb(const Tab *t) {
  for (;;) {
    uint64_t u = nx(); int c = u & (NC - 1); double f = (u >> 11) * 0x1.0p-53;       /* bits 0-8 cell, 11-63 alias coin */
    if (f >= t->q[c]) c = t->al[c];
    uint64_t v = nx(); double x = (c + ((v >> 32) + 0.5) * 0x1.0p-32) / NC, h = ((v & 0xffffffffULL) + 0.5) * 0x1.0p-32 * t->mx[c];
    if (h <= t->mn[c] || h <= dens(t, x)) return x;
  }
}
SEXP rbeta6(SEXP n, SEXP a, SEXP b, SEXP seed) { int m = asInteger(n); SEXP o = PROTECT(allocVector(REALSXP, m)); seed6((uint64_t) asReal(seed)); Tab *t = tab(asInteger(a), asInteger(b)); for (int i = 0; i < m; i++) REAL(o)[i] = rb(t); UNPROTECT(1); return o; }
/* max over active arms of P(mu_j > mu_placebo) after isotonic regression = share of draws in which the isotonic means
 * are not all equal (they are nondecreasing, so the top arm has the largest share). */
SEXP poc6(SEXP sa, SEXP sT, SEXP seed) {   /* draws in blocks of BL, one parameter at a time */
#define BL 1000
  int J = nrows(sa); long T = (long) asReal(sT), cnt = 0; const double *a = REAL(sa); Tab *t[3][64]; double wp[64], v0[64], v1[64];
  if (J > 12 || T % BL) error("poc6: arms or draws");
  for (int j = 0; j < J; j++) { for (int g = 0; g < 3; g++) t[g][j] = tab((int) a[j + 2 * g * J], (int) a[j + (2 * g + 1) * J]);
    wp[j] = 1 / V(a[j], a[j + J]); v0[j] = V(a[j + 2 * J], a[j + 3 * J]); v1[j] = V(a[j + 4 * J], a[j + 5 * J]); }
  seed6((uint64_t) asReal(seed));
  static double P[12][BL], C[13][BL], PI[12][BL], M0[BL], M1[BL], CY[12][BL], CW[12][BL], mn[12][BL], best[BL]; double cw[13];
  cw[0] = 0; for (int j = 0; j < J; j++) cw[j + 1] = cw[j] + wp[j];
  for (long d = 0; d < T; d += BL) {
    for (int j = 0; j < J; j++) for (int b = 0; b < BL; b++) P[j][b] = rb(t[0][j]);
    for (int b = 0; b < BL; b++) C[0][b] = 0;
    for (int j = 0; j < J; j++) for (int b = 0; b < BL; b++) C[j + 1][b] = C[j][b] + P[j][b] * wp[j];
    /* max-min formula: mn[i] = min over k >= j of the mean of arms i..k, updated from j = J-1 down */
    for (int i = 0; i < J; i++) for (int b = 0; b < BL; b++) mn[i][b] = R_PosInf;
    for (int j = J - 1; j >= 0; j--) {
      for (int b = 0; b < BL; b++) best[b] = R_NegInf;
      for (int i = 0; i <= j; i++) { double iw = 1 / (cw[j + 1] - cw[i]); double *m = mn[i], *hi = C[j + 1], *lo = C[i];
        for (int b = 0; b < BL; b++) { double v = (hi[b] - lo[b]) * iw; m[b] = v < m[b] ? v : m[b]; best[b] = m[b] > best[b] ? m[b] : best[b]; } }
      for (int b = 0; b < BL; b++) PI[j][b] = best[b];
    }
    for (int j = 0; j < J; j++) {
      for (int b = 0; b < BL; b++) M0[b] = rb(t[1][j]);
      for (int b = 0; b < BL; b++) M1[b] = rb(t[2][j]);
      for (int b = 0; b < BL; b++) { double p = PI[j][b], o = 1 - p, w = 1 / (p * p * v1[j] + o * o * v0[j]), y = (p * M1[b] + o * M0[b]) * w;
        CY[j][b] = (j ? CY[j - 1][b] : 0) + y; CW[j][b] = (j ? CW[j - 1][b] : 0) + w; }
    }
    int up[BL] = {0};
    for (int k = 0; k < J - 1; k++) for (int b = 0; b < BL; b++) up[b] |= CY[k][b] * CW[J - 1][b] < CY[J - 1][b] * CW[k][b];
    for (int b = 0; b < BL; b++) cnt += up[b];
  }
  return ScalarReal((double) cnt / (double) T);
}

/* ------------------------------------------------------------------ bsa_post_mean (designs/base/bsa.R) */
SEXP bsa_pm6(SEXP r0, SEXP r1, SEXP lF, SEXP lG, SEXP m, SEXP e, SEXP v0, SEXP v1, SEXP a) {
  int n = LENGTH(r0), K = LENGTH(lF); const double *R0 = REAL(r0), *R1 = REAL(r1); double w = asReal(v1) - asReal(v0), V0 = asReal(v0), A = asReal(a);
  double *ll = (double *) R_alloc(n, 8), *th = (double *) R_alloc(n, 8); memset(ll, 0, 8 * (size_t) n);
  for (int i = 0; i < K; i++) { double ei = REAL(e)[i], fi = REAL(m)[i] - ei; const double *f = REAL(VECTOR_ELT(lF, i)), *g = REAL(VECTOR_ELT(lG, i));
    if (ei > 0) for (int k = 0; k < n; k++) ll[k] = ll[k] + ei * f[k];
    if (fi > 0) for (int k = 0; k < n; k++) ll[k] = ll[k] + fi * g[k]; }
  double mx = R_NegInf; for (int k = 0; k < n; k++) { th[k] = V0 + w * (A - R0[k]) / (R1[k] - R0[k]); if (th[k] > 0 && th[k] < 1 && ll[k] > mx) mx = ll[k]; }
  long double s1 = 0, s2 = 0;
  for (int k = 0; k < n; k++) if (th[k] > 0 && th[k] < 1) { double z = ll[k] - mx; if (z < -746) continue; double q = exp(z); s1 += q * th[k]; s2 += q; }
  return ScalarReal((double) s1 / (double) s2);
}
