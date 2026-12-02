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

/* log(1 - exp(-x)) for x >= 0, switching at log(2) to keep both ends accurate
 * (Maechler 2012, "Accurately computing log(1 - exp(-|a|))"). */
static double l1mexp(double x) {
  return x <= M_LN2 ? log(-expm1(-x)) : log1p(-exp(-x));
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
  return near + l1mexp(-log1p(d));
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
