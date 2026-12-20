#' @keywords internal
#' @noRd

# Per-fold workers for lik(), extracted so foreach and mirai backends share one
# definition (large arguments mori-shared under mirai). mirai daemons must have
# arf loaded: they use bare data.table verbs and arf's C routines.

# With an arf: preds carries the leaf each obs falls in, per tree.
arf_lik_fold <- function(fold, params, x, factor_cols, leaves, omega, preds, batch_idx, pure) {
  # To avoid data.table check issues
  tree <- cvg <- leaf <- variable <- mu <- sigma <- value <- obs <- prob <-
    V1 <- relation <- f_idx <- wt <- val <- family <- f_idx_uncond <- . <-
      lik <- lik_cnt <- lik_cat <- min <- max <- lognorm <- m <- NULL

  psi_cnt <- psi_cat <- NULL

  # Continuous data
  if (!all(factor_cols)) {
    fam <- params$meta[class == 'numeric', unique(family)]
    x_long <- melt(
      data.table(obs = batch_idx[[fold]], x[batch_idx[[fold]], !factor_cols, drop = FALSE]),
      id.vars = 'obs',
      variable.factor = FALSE
    )
    # lik() already cut params$cnt to the weighted leaves and added `lognorm`
    preds_cnt <- merge(preds[f_idx %in% leaves], x_long, by = 'obs', sort = FALSE, allow.cartesian = TRUE)
    rm(x_long)
    psi_cnt <- merge(params$cnt, preds_cnt, by = c('f_idx', 'variable'), sort = FALSE)
    rm(preds_cnt)
    if (fam == 'truncnorm') {
      psi_cnt[, lik := arf_log_dtruncnorm(value, min, max, mu, sigma, lognorm = lognorm)]
    } else if (fam == 'unif') {
      psi_cnt[, lik := stats::dunif(value, min = min, max = max, log = TRUE)]
    }
    # Leaves cover (min, max]: ranger sends x <= threshold left
    psi_cnt[value <= min, lik := -Inf]
    psi_cnt <- psi_cnt[, .(lik = sum(lik)), by = .(f_idx, obs)][lik > -Inf]
  }

  # Categorical data
  if (any(factor_cols)) {
    x_tmp <- x[batch_idx[[fold]], factor_cols, drop = FALSE]
    x_long <- melt(
      data.table(obs = batch_idx[[fold]], x_tmp),
      id.vars = 'obs',
      value.name = 'val',
      variable.factor = FALSE
    )
    preds_cat <- merge(preds[f_idx %in% leaves], x_long, by = 'obs', sort = FALSE, allow.cartesian = TRUE)
    rm(x_long)
    psi_cat <- merge(
      params$cat,
      preds_cat,
      by = c('f_idx', 'variable', 'val'),
      sort = FALSE,
      allow.cartesian = TRUE,
      all.y = TRUE
    )
    rm(preds_cat)
    psi_cat[, prob := fifelse(is.na(prob), -Inf, log(prob))]
    psi_cat <- psi_cat[, .(lik = sum(prob)), by = .(f_idx, obs)][lik > -Inf]
  }

  # Put it together, on the log scale. Both blocks drop zero-density leaves, so
  # a leaf where one block is zero is missing from that table: inner join, else
  # its sum is the other block's density alone.
  if (isTRUE(pure)) {
    psi_x <- rbind(psi_cnt, psi_cat)
  } else {
    psi_x <- merge(psi_cnt, psi_cat, by = c('f_idx', 'obs'), sort = FALSE, suffixes = c('_cnt', '_cat'))
    psi_x <- psi_x[, .(f_idx, obs, lik = lik_cnt + lik_cat)]
  }

  # Reduce to per-observation log-likelihoods here rather than on the calling
  # process: folds cover disjoint obs and omega is a worker argument, so the
  # reduction is fold-local. This shrinks the returned object from one row per
  # (obs, leaf) to one per obs (less to serialize back under mirai) and
  # parallelizes what used to be a serial post-pass over every obs x leaf pair.
  # Log-sum-exp per obs from grouped max and sum, which data.table runs
  # internally; a per-group R function would be called once per obs.
  psi_x <- merge(psi_x, omega, by = 'f_idx', sort = FALSE)
  psi_x[, lik := lik + log(wt)]
  psi_x[, m := max(lik), by = obs]
  psi_x[, lik := exp(lik - m)]
  psi_x <- psi_x[, .(lik = sum(lik), m = max(m)), by = obs]
  psi_x[, lik := m + log(lik)][, m := NULL]
  psi_x
}

# Without leaf assignments: every weighted leaf is checked against every obs, in
# C and one obs at a time, so memory does not grow with leaves x obs.
arf_lik_fold_rows <- function(fold, leaf_tab, x, batch_idx) {
  obs <- batch_idx[[fold]]
  x_cnt <- lapply(names(leaf_tab$cnt), function(v) as.double(x[[v]][obs]))
  x_cat <- lapply(names(leaf_tab$cat), function(v) match(as.character(x[[v]][obs]), leaf_tab$lvls[[v]]))
  lik <- .Call(
    C_arf_lik_rows,
    leaf_tab$logw,
    leaf_tab$cnt,
    x_cnt,
    leaf_tab$cat,
    x_cat,
    length(obs),
    leaf_tab$truncnorm
  )
  data.table(obs = obs, lik = lik)
}

# Leaf weights and parameters of the queried variables as plain vectors aligned
# by leaf, the layout C_arf_lik_rows() takes. Evidence can weight a leaf once
# per condition it satisfies, so weights are summed per leaf first.
arf_lik_leaves <- function(params, omega, cnt_vars, cat_vars) {
  . <- f_idx <- wt <- variable <- val <- prob <- pos <- family <- NULL
  omega <- omega[, .(wt = sum(wt)), by = f_idx]
  leaves <- omega$f_idx
  truncnorm <- "truncnorm" %in% params$meta$family
  cnt <- lapply(stats::setNames(nm = cnt_vars), function(v) {
    rows <- params$cnt[.(leaves, v), on = c("f_idx", "variable"), which = TRUE]
    cols <- if (truncnorm) c("min", "max", "mu", "sigma") else c("min", "max")
    lp <- lapply(cols, function(col) as.double(params$cnt[[col]][rows]))
    if (truncnorm) c(lp, list(arf_log_truncnorm_const(lp[[1]], lp[[2]], lp[[3]], lp[[4]]))) else lp
  })
  lvls <- list()
  cat <- lapply(stats::setNames(nm = cat_vars), function(v) {
    cv <- params$cat[variable == v, .(pos = match(f_idx, leaves), val, prob)]
    cv <- setorder(cv[!is.na(pos)], pos)
    lvls[[v]] <<- unique(cv$val)
    list(
      as.integer(c(0, cumsum(tabulate(cv$pos, length(leaves))))),
      match(cv$val, lvls[[v]]),
      log(as.double(cv$prob))
    )
  })
  list(logw = log(as.double(omega$wt)), cnt = cnt, cat = cat, lvls = lvls, truncnorm = truncnorm)
}
