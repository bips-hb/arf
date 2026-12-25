#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>

/* Truncated normal sampling by inverse CDF on the log scale. Invert the small
 * tail (lower when b <= mu, else upper, as arf_log_truncnorm_const()): its log
 * probability at the near bound and d = expm1(far - near) give the log tail
 * probability at a draw as near + log1p(u * d). That stays inside [a, b] where
 * pnorm() saturates, and qnorm(log_p = TRUE) stays accurate far beyond it. */
static void tails(double a, double b, double mu, double sigma, int *left, double *near, double *d) {
  double far;
  *left = b <= mu;
  if (*left) {
    *near = pnorm(b, mu, sigma, 1, 1);
    far = pnorm(a, mu, sigma, 1, 1);
  } else {
    *near = pnorm(a, mu, sigma, 0, 1);
    far = pnorm(b, mu, sigma, 0, 1);
  }
  *d = expm1(far - *near);
}

/* log(P(a <= X <= b)) from the same small tail as the sampler. Intervals much
 * narrower than sigma would lose digits in the tail difference, so they use the
 * midpoint rule with its second-order term: P = w phi(z) (1 + (z^2 - 1) w^2 / 24)
 * in standardized width w and midpoint z, with relative error O((w z)^4). */
static double log_const(double a, double b, double mu, double sigma) {
  double w = (b - a) / sigma;
  double z = ((a + b) / 2 - mu) / sigma;
  if (w < 1e-3 && w * fabs(z) < 1e-2) {
    return log(w) + dnorm(z, 0, 1, 1) + log1p((z * z - 1) * w * w / 24);
  }
  int left;
  double near, d;
  tails(a, b, mu, sigma, &left, &near, &d);
  /* d = expm1(far - near), so far - near = log1p(d) */
  return near + log1mexp(-log1p(d));
}

static double draw(double a, double b, double mu, double sigma, int left, double near, double d) {
  double lp = near + log1p(unif_rand() * d);
  double x = qnorm(lp, mu, sigma, left, 1);
  return x < a ? a : (x > b ? b : x);
}

/* One draw per element (all arguments length n). Computing the tail constants
 * per draw beats precomputing them per leaf in forge(): carrying three more
 * columns through its merges costs more than the two pnorm() calls. Draws
 * follow R's RNG stream in order, one uniform each. */
SEXP C_arf_rtruncnorm(SEXP a, SEXP b, SEXP mu, SEXP sigma) {
  R_xlen_t n = XLENGTH(a);
  SEXP out = PROTECT(allocVector(REALSXP, n));
  const double *pa = REAL(a), *pb = REAL(b), *pm = REAL(mu), *ps = REAL(sigma);
  double *po = REAL(out);
  int left;
  double near, d;
  GetRNGstate();
  for (R_xlen_t i = 0; i < n; i++) {
    tails(pa[i], pb[i], pm[i], ps[i], &left, &near, &d);
    po[i] = draw(pa[i], pb[i], pm[i], ps[i], left, near, d);
  }
  PutRNGstate();
  UNPROTECT(1);
  return out;
}

SEXP C_arf_log_truncnorm_const(SEXP a, SEXP b, SEXP mu, SEXP sigma) {
  R_xlen_t n = XLENGTH(a);
  SEXP out = PROTECT(allocVector(REALSXP, n));
  const double *pa = REAL(a), *pb = REAL(b), *pm = REAL(mu), *ps = REAL(sigma);
  double *po = REAL(out);
  for (R_xlen_t i = 0; i < n; i++) {
    po[i] = log_const(pa[i], pb[i], pm[i], ps[i]);
  }
  UNPROTECT(1);
  return out;
}

/* Log density on the closed support [a, b]; lognorm may be NULL. */
SEXP C_arf_log_dtruncnorm(SEXP x, SEXP a, SEXP b, SEXP mu, SEXP sigma, SEXP lognorm) {
  R_xlen_t n = XLENGTH(x);
  SEXP out = PROTECT(allocVector(REALSXP, n));
  const double *px = REAL(x), *pa = REAL(a), *pb = REAL(b), *pm = REAL(mu), *ps = REAL(sigma);
  const double *pz = isNull(lognorm) ? NULL : REAL(lognorm);
  double *po = REAL(out);
  for (R_xlen_t i = 0; i < n; i++) {
    if (px[i] < pa[i] || px[i] > pb[i]) {
      po[i] = R_NegInf;
    } else {
      double z = pz ? pz[i] : log_const(pa[i], pb[i], pm[i], ps[i]);
      po[i] = dnorm(px[i], pm[i], ps[i], 1) - z;
    }
  }
  UNPROTECT(1);
  return out;
}

/* log(exp(a) + exp(b)), exact when either is -Inf */
static double logaddexp(double a, double b) {
  double m = fmax(a, b);
  return m == R_NegInf ? R_NegInf : m + log1p(exp(-fabs(a - b)));
}

/* One conditioned continuous variable of cforde(): adds to each leaf's log
 * weight the log likelihood of the evidence under the leaf, the sum over the
 * or-combined values and intervals (cmin, cmax, val; val NA for an interval)
 * that fall in the leaf's support (lmin, lmax]. Leaves none falls in, or
 * already excluded (NA), become NA. lognorm and logsigma are per leaf
 * (truncnorm) and unused for uniform leaves. */
SEXP C_arf_cforde_cnt(SEXP logw, SEXP lmin, SEXP lmax, SEXP mu, SEXP sigma, SEXP lognorm, SEXP logsigma,
                      SEXP cmin, SEXP cmax, SEXP val, SEXP truncnorm) {
  R_xlen_t n = XLENGTH(logw), k = XLENGTH(val);
  int tn = asLogical(truncnorm);
  SEXP out = PROTECT(allocVector(REALSXP, n));
  const double *lw = REAL(logw), *pa = REAL(lmin), *pb = REAL(lmax);
  const double *pm = tn ? REAL(mu) : NULL, *ps = tn ? REAL(sigma) : NULL, *pz = tn ? REAL(lognorm) : NULL,
               *pls = tn ? REAL(logsigma) : NULL;
  const double *plo = REAL(cmin), *phi = REAL(cmax), *pv = REAL(val);
  double *po = REAL(out);
  for (R_xlen_t i = 0; i < n; i++) {
    if (ISNAN(lw[i])) {
      po[i] = NA_REAL;
      continue;
    }
    double a = pa[i], b = pb[i], acc = R_NegInf;
    int hit = 0;
    for (R_xlen_t j = 0; j < k; j++) {
      double w;
      if (!ISNAN(pv[j])) {
        double x = pv[j];
        if (!(a < x && x <= b)) continue;
        if (tn) {
          /* dnorm(x, mu, sigma, log = TRUE) as Rmath computes it, with
           * log(sigma) once per leaf rather than per evaluation */
          double z = fabs((x - pm[i]) / ps[i]);
          w = (z >= 2 * sqrt(DBL_MAX) ? R_NegInf : -(M_LN_SQRT_2PI + 0.5 * z * z + pls[i])) - pz[i];
        } else {
          w = dunif(x, a, b, 1);
        }
      } else {
        double lo = plo[j], hi = phi[j];
        if (!(a < hi && b >= lo)) continue;
        double nmin = fmax(a, lo), nmax = fmin(b, hi);
        if (nmin != a || nmax != b) {
          w = tn ? log_const(nmin, nmax, pm[i], ps[i]) - pz[i] : log(punif(nmax, a, b, 1, 0) - punif(nmin, a, b, 1, 0));
        } else {
          w = 0;
        }
      }
      hit = 1;
      acc = logaddexp(acc, w);
    }
    po[i] = hit ? lw[i] + acc : NA_REAL;
  }
  UNPROTECT(1);
  return out;
}

/* Log-likelihood of each query row under the leaf mixture: log sum_l exp(logw_l
 * + sum_v log p_lv(x_v)). cnt holds one list per continuous variable (min, max,
 * mu, sigma, lognorm per leaf; only min and max for uniform leaves), xcnt the
 * matching query columns. cat holds one list per categorical variable: the
 * leaf's levels are entries start[l] to start[l + 1] - 1 of code and logprob,
 * xcat the query's level codes (NA or unseen: no match). Leaves are narrowed
 * variable by variable and densities evaluated for the remaining ones only, so
 * a row costs little more than one pass over the leaves. */
SEXP C_arf_lik_rows(SEXP logw, SEXP cnt, SEXP xcnt, SEXP cat, SEXP xcat, SEXP nrows, SEXP truncnorm) {
  int n = LENGTH(logw), dc = LENGTH(cnt), dk = LENGTH(cat), nr = asInteger(nrows), tn = asLogical(truncnorm);
  const double *lw = REAL(logw);
  int *idx = (int *) R_alloc(n, sizeof(int));
  double *acc = (double *) R_alloc(n, sizeof(double));
  SEXP out = PROTECT(allocVector(REALSXP, nr));
  double *po = REAL(out);
  for (int i = 0; i < nr; i++) {
    R_CheckUserInterrupt();
    int m = n;
    for (int l = 0; l < n; l++) idx[l] = l;
    for (int v = 0; v < dc && m > 0; v++) {
      SEXP lp = VECTOR_ELT(cnt, v);
      const double *a = REAL(VECTOR_ELT(lp, 0)), *b = REAL(VECTOR_ELT(lp, 1));
      double x = REAL(VECTOR_ELT(xcnt, v))[i];
      int k = 0;
      for (int j = 0; j < m; j++) {
        int l = idx[j];
        idx[k] = l;
        /* Leaves cover (min, max]: ranger sends x <= threshold left */
        k += (a[l] < x) & (x <= b[l]);
      }
      m = k;
    }
    for (int j = 0; j < m; j++) acc[j] = lw[idx[j]];
    for (int v = 0; v < dk && m > 0; v++) {
      SEXP lp = VECTOR_ELT(cat, v);
      const int *start = INTEGER(VECTOR_ELT(lp, 0)), *code = INTEGER(VECTOR_ELT(lp, 1));
      const double *logprob = REAL(VECTOR_ELT(lp, 2));
      int x = INTEGER(VECTOR_ELT(xcat, v))[i], k = 0;
      if (x == NA_INTEGER) {
        m = 0;
        break;
      }
      for (int j = 0; j < m; j++) {
        int l = idx[j];
        for (int e = start[l]; e < start[l + 1]; e++) {
          if (code[e] == x) {
            idx[k] = l;
            acc[k++] = acc[j] + logprob[e];
            break;
          }
        }
      }
      m = k;
    }
    for (int v = 0; v < dc; v++) {
      SEXP lp = VECTOR_ELT(cnt, v);
      double x = REAL(VECTOR_ELT(xcnt, v))[i];
      if (tn) {
        const double *mu = REAL(VECTOR_ELT(lp, 2)), *sigma = REAL(VECTOR_ELT(lp, 3)), *z = REAL(VECTOR_ELT(lp, 4));
        for (int j = 0; j < m; j++) acc[j] += dnorm(x, mu[idx[j]], sigma[idx[j]], 1) - z[idx[j]];
      } else {
        const double *a = REAL(VECTOR_ELT(lp, 0)), *b = REAL(VECTOR_ELT(lp, 1));
        for (int j = 0; j < m; j++) acc[j] += dunif(x, a[idx[j]], b[idx[j]], 1);
      }
    }
    double top = R_NegInf, sum = 0;
    for (int j = 0; j < m; j++) if (acc[j] > top) top = acc[j];
    if (top > R_NegInf) {
      for (int j = 0; j < m; j++) sum += exp(acc[j] - top);
      top += log(sum);
    }
    po[i] = top;
  }
  UNPROTECT(1);
  return out;
}

/* Moment matching: (mu, sigma) such that N(mu, sigma^2) truncated to [a, b] has
 * a given mean and variance. In eta = (mu / sigma^2, -1 / (2 sigma^2)) this
 * maximizes a concave function, so damped Newton converges from anywhere.
 * Everything below works in units standardized to target mean 0, variance 1. */

/* Mean, central moments 2 to 4 and log-partition function */
typedef struct { double mean, c2, c3, c4, logA; } moments_t;

static moments_t tn_moments(double a, double b, double mu, double sigma) {
  double al = (a - mu) / sigma, be = (b - mu) / sigma, lz = log_const(a, b, mu, sigma);
  double pa = R_FINITE(al) ? exp(dnorm(al, 0, 1, 1) - lz) : 0;
  double pb = R_FINITE(be) ? exp(dnorm(be, 0, 1, 1) - lz) : 0;
  /* al^k * phi(al) vanishes at an infinite bound */
  if (!R_FINITE(al)) al = 0;
  if (!R_FINITE(be)) be = 0;
  double m1 = pa - pb, m2 = 1 + al * pa - be * pb;
  double m3 = 2 * m1 + al * al * pa - be * be * pb;
  double m4 = 3 * m2 + al * al * al * pa - be * be * be * pb;
  double s2 = sigma * sigma;
  moments_t m;
  m.mean = mu + sigma * m1;
  m.c2 = s2 * (m2 - m1 * m1);
  m.c3 = s2 * sigma * (m3 - 3 * m1 * m2 + 2 * m1 * m1 * m1);
  m.c4 = s2 * s2 * (m4 - 4 * m1 * m3 + 6 * m1 * m1 * m2 - 3 * m1 * m1 * m1 * m1);
  m.logA = mu * mu / (2 * s2) + log(sigma) + M_LN_SQRT_2PI + lz;
  return m;
}

/* Mean and variance of the density proportional to exp(e x) on [a, b], the
 * limit of the truncated normal as sigma grows with mu / sigma^2 = e */
static void tilted(double a, double b, double e, double *mean, double *var) {
  if (!R_FINITE(a) || !R_FINITE(b)) {
    *mean = (R_FINITE(a) ? a : b) - 1 / e;
    *var = 1 / (e * e);
    return;
  }
  double w = b - a, t = e * w, at = fabs(t);
  if (at < 1e-2) {
    *mean = (a + b) / 2 + w * (t / 12 - t * t * t / 720);
    *var = w * w * (1.0 / 12 - t * t / 240);
    return;
  }
  double q = 1 / expm1(at), d = w * (1 / at - q);
  *mean = t > 0 ? b - d : a + d;
  *var = w * w * (1 / (at * at) - q * (1 + q));
}

/* e for which tilted() has mean 0: Newton, bisecting when it leaves the bracket */
static double solve_tilt(double a, double b) {
  if (!R_FINITE(b)) return 1 / a;
  if (!R_FINITE(a)) return 1 / b;
  double lo = 1 / a, hi = 1 / b, e = 0, m, v;
  for (int i = 0; i < 200 && hi - lo > 1e-15 * (hi + fabs(lo)); i++) {
    tilted(a, b, e, &m, &v);
    if (fabs(m) < 1e-13 * (b - a)) break;
    if (m > 0) hi = e; else lo = e;
    double next = e - m / v;
    e = (next > lo && next < hi) ? next : (lo + hi) / 2;
  }
  return e;
}

static void match_std(double a, double b, double *mu, double *sigma) {
  *mu = 0;
  *sigma = 1;
  if (!R_FINITE(a) && !R_FINITE(b)) return;
  double e = solve_tilt(a, b), tmean, tvar;
  tilted(a, b, e, &tmean, &tvar);
  /* The variance has its supremum in the tilted limit. If the target exceeds
   * it, only the mean can be matched. sigma stands in for infinity, relative to
   * the length the density covers: larger would cost the mean its digits. */
  double smax = 100 * fmin2(b - a, 1 / fabs(e));
  int limit = tvar <= 1;
  if (!limit) {
    double e1 = 0, e2 = -0.5;
    moments_t m = tn_moments(a, b, 0, 1);
    double ll = e2 - m.logA;
    for (int it = 0; it < 100; it++) {
      double g1 = -m.mean, g2 = 1 - (m.c2 + m.mean * m.mean);
      if (fabs(g1) < 1e-8 && fabs(g2) < 1e-8) break;
      double h11 = m.c2, h12 = 2 * m.mean * m.c2 + m.c3;
      double h22 = 4 * m.mean * m.mean * m.c2 + 4 * m.mean * m.c3 + m.c4 - m.c2 * m.c2;
      double det = h11 * h22 - h12 * h12;
      if (!(det > 0)) break; /* rounding, only close to the limit */
      double d1 = (h22 * g1 - h12 * g2) / det, d2 = (h11 * g2 - h12 * g1) / det, step = 1;
      if (e2 + d2 > e2 / 4) {
        /* Let sigma at most double, with the best eta1 for that. Larger steps
         * can land where the variance has lost its digits, and shortening both
         * parts would leave the mean behind. */
        d2 = -0.75 * e2;
        d1 = (g1 - h12 * d2) / h11;
      }
      int ok = 0;
      for (int h = 0; h < 40 && !ok; h++, step /= 2) {
        double n1 = e1 + step * d1, n2 = e2 + step * d2;
        moments_t nm = tn_moments(a, b, -n1 / (2 * n2), sqrt(-1 / (2 * n2)));
        double nll = n2 - nm.logA;
        if (R_FINITE(nll) && nll >= ll - 1e-12) {
          e1 = n1;
          e2 = n2;
          m = nm;
          ll = nll;
          ok = 1;
        }
      }
      if (!ok) break;
    }
    *mu = -e1 / (2 * e2);
    *sigma = sqrt(-1 / (2 * e2));
    /* Newton stops short only next to the limit */
    limit = *sigma > smax || !(fabs(m.mean) < 1e-6 && fabs(m.c2 - 1) < 1e-6);
  }
  if (limit) {
    *sigma = smax;
    *mu = e * smax * smax;
  }
}

/* mu and sigma hold the target mean and sd. A mean on a bound has no solution,
 * so those elements stay as they are. */
SEXP C_arf_match_truncnorm(SEXP a, SEXP b, SEXP mu, SEXP sigma) {
  R_xlen_t n = XLENGTH(a);
  const char *names[] = {"mu", "sigma", ""};
  SEXP out = PROTECT(mkNamed(VECSXP, names));
  SEXP out_mu = allocVector(REALSXP, n);
  SET_VECTOR_ELT(out, 0, out_mu);
  SEXP out_sigma = allocVector(REALSXP, n);
  SET_VECTOR_ELT(out, 1, out_sigma);
  const double *pa = REAL(a), *pb = REAL(b), *pm = REAL(mu), *ps = REAL(sigma);
  double *om = REAL(out_mu), *os = REAL(out_sigma);
  for (R_xlen_t i = 0; i < n; i++) {
    double lo = (pa[i] - pm[i]) / ps[i], hi = (pb[i] - pm[i]) / ps[i], m = 0, s = 1;
    if (lo < 0 && hi > 0) match_std(lo, hi, &m, &s);
    om[i] = pm[i] + ps[i] * m;
    os[i] = ps[i] * s;
  }
  UNPROTECT(1);
  return out;
}
