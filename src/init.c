#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

SEXP C_arf_rtruncnorm(SEXP a, SEXP b, SEXP mu, SEXP sigma);
SEXP C_arf_group_cumprob(SEXP g, SEXP prob);
SEXP C_arf_cforde_cnt(SEXP logw, SEXP lmin, SEXP lmax, SEXP mu, SEXP sigma, SEXP lognorm, SEXP logsigma,
                      SEXP cmin, SEXP cmax, SEXP val, SEXP truncnorm);
SEXP C_arf_log_truncnorm_const(SEXP a, SEXP b, SEXP mu, SEXP sigma);
SEXP C_arf_log_dtruncnorm(SEXP x, SEXP a, SEXP b, SEXP mu, SEXP sigma, SEXP lognorm);
SEXP C_arf_match_truncnorm(SEXP a, SEXP b, SEXP mu, SEXP sigma);
SEXP C_arf_lik_rows(SEXP logw, SEXP cnt, SEXP xcnt, SEXP cat, SEXP xcat, SEXP nrows, SEXP truncnorm);

static const R_CallMethodDef CallEntries[] = {
  {"C_arf_rtruncnorm", (DL_FUNC) &C_arf_rtruncnorm, 4},
  {"C_arf_group_cumprob", (DL_FUNC) &C_arf_group_cumprob, 2},
  {"C_arf_cforde_cnt", (DL_FUNC) &C_arf_cforde_cnt, 11},
  {"C_arf_log_truncnorm_const", (DL_FUNC) &C_arf_log_truncnorm_const, 4},
  {"C_arf_log_dtruncnorm", (DL_FUNC) &C_arf_log_dtruncnorm, 6},
  {"C_arf_match_truncnorm", (DL_FUNC) &C_arf_match_truncnorm, 4},
  {"C_arf_lik_rows", (DL_FUNC) &C_arf_lik_rows, 7},
  {NULL, NULL, 0}
};

void R_init_arf(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
