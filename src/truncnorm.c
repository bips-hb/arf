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
