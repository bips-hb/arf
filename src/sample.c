#include <R.h>
#include <Rinternals.h>

/* Cumulative probabilities within groups, offset by group: row k of group g
 * (ids consecutive from 1, rows contiguous) gets g - 1 + P(rows <= k | g), and
 * the group's last positive row and any rows after it get exactly g. One
 * findInterval() of g - 1 + u then samples a row of group g for many draws at
 * once, where a per-group sample() call would dominate forge()'s run time. */
SEXP C_arf_group_cumprob(SEXP g, SEXP prob) {
  R_xlen_t n = XLENGTH(g);
  SEXP out = PROTECT(allocVector(REALSXP, n));
  const int *pg = INTEGER(g);
  const double *pp = REAL(prob);
  double *po = REAL(out);
  R_xlen_t i = 0;
  while (i < n) {
    R_xlen_t j = i, last = -1;
    double tot = 0;
    for (; j < n && pg[j] == pg[i]; j++) {
      tot += pp[j];
      if (pp[j] > 0) last = j;
    }
    double off = pg[i] - 1, cum = 0;
    for (R_xlen_t k = i; k < j; k++) {
      cum += pp[k];
      po[k] = (last < 0 || k >= last) ? off + 1 : off + fmin(cum / tot, 1);
    }
    i = j;
  }
  UNPROTECT(1);
  return out;
}
