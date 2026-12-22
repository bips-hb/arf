#' @keywords internal
#' @noRd

# Per-step worker for cforde(), extracted so foreach and mirai backends share one
# definition (params + condition_long mori-shared under mirai). Calls arf/data.table
# internals via bare names, so mirai daemons must have arf loaded.
#
# Returns the leaves matching each condition of the step with their log weight,
# log(coverage) plus the log likelihood of the evidence under the leaf:
# data.table(c_idx, f_idx_uncond, logw). A leaf matches when, for every
# conditioned variable, some value or interval of the condition falls in its
# support. Matching leaves keep logw = -Inf when the likelihood underflows, so
# callers can tell zero-likelihood evidence from evidence no leaf matches.
arf_cforde_step <- function(
  step_,
  condition_long,
  conds_conditioned,
  nconds_conditioned,
  stepsize,
  cat_cols,
  cnt_cols,
  params,
  family
) {
  # To avoid data.table check issues
  . <- c_idx <- variable <- val <- prob <- f_idx <- NULL

  # Define subset of conditions for step_
  index_start <- conds_conditioned[(step_ - 1) * stepsize + 1]
  index_end <- conds_conditioned[min(step_ * stepsize, nconds_conditioned)]
  conds <- condition_long[.(index_start:index_end), nomatch = NULL]
  conds <- conds[, .(c_idx, variable = as.character(variable), min, max, val)]

  leaves <- params$forest$f_idx
  n_leaves <- length(leaves)
  log_cvg <- log(params$forest$cvg)

  # Leaf parameters per conditioned variable, aligned with params$forest
  leaf_cnt <- lapply(stats::setNames(nm = intersect(unique(conds$variable), cnt_cols)), function(v) {
    lp <- arf_leaf_params(params, v)
    if (family == "truncnorm") {
      lp$lognorm <- arf_log_truncnorm_const(lp$min, lp$max, lp$mu, lp$sigma)
      lp$logsigma <- log(lp$sigma)
    }
    lp
  })
  leaf_cat <- lapply(stats::setNames(nm = intersect(unique(conds$variable), cat_cols)), function(v) {
    lc <- params$cat[variable == v, .(f_idx, val, prob)]
    lc[, f_idx := match(f_idx, leaves)]
    lc
  })

  tn <- family == "truncnorm"
  cvar <- conds$variable
  cmin <- as.double(conds$min)
  cmax <- as.double(conds$max)
  cval_num <- suppressWarnings(as.numeric(conds$val))
  cval <- conds$val
  by_cond <- split(seq_len(nrow(conds)), conds$c_idx)
  res <- lapply(by_cond, function(rows) {
    # NA marks leaves the evidence excludes
    logw <- log_cvg
    for (r in split(rows, cvar[rows])) {
      v <- cvar[r[1]]
      if (v %in% cnt_cols) {
        lp <- leaf_cnt[[v]]
        logw <- .Call(
          C_arf_cforde_cnt,
          logw,
          lp$min,
          lp$max,
          lp$mu,
          lp$sigma,
          lp$lognorm,
          lp$logsigma,
          cmin[r],
          cmax[r],
          cval_num[r],
          tn
        )
      } else {
        lc <- leaf_cat[[v]][val %chin% cval[r], .(p = sum(prob)), by = f_idx]
        hit <- logical(n_leaves)
        hit[lc$f_idx] <- TRUE
        logw[!hit] <- NA
        logw[lc$f_idx] <- logw[lc$f_idx] + log(lc$p)
      }
    }
    idx <- which(!is.na(logw))
    list(f_idx_uncond = leaves[idx], logw = logw[idx])
  })
  n <- vapply(res, function(x) length(x$logw), integer(1))
  data.table(
    c_idx = rep.int(as.integer(names(by_cond)), n),
    f_idx_uncond = unlist(lapply(res, `[[`, "f_idx_uncond"), use.names = FALSE),
    logw = unlist(lapply(res, `[[`, "logw"), use.names = FALSE)
  )
}

# Conditional leaf parameters for selected (c_idx, f_idx) pairs of a cforde()
# result, for the variables the evidence conditions on: continuous leaves
# narrowed to interval evidence or fixed at point evidence, with prob the share
# of each value or interval of a within-row or-condition (1 otherwise), and the
# categorical levels the evidence allows, renormalized. Computed on demand so
# cforde() itself only carries leaf weights.
#
# pairs: data.table with c_idx, f_idx, f_idx_uncond. vars: restrict to these.
arf_cond_leaf_params <- function(params, cparams, pairs, type = c("cnt", "cat"), vars = NULL) {
  type <- match.arg(type)
  . <- c_idx <- variable <- f_idx <- f_idx_uncond <- val <- prob <- lw <- m <- e <- n <- family <-
    NA_share <- mu <- sigma <- i.c_idx <- i.f_idx <- x.prob <- x.NA_share <- NULL
  meta <- params$meta
  cols <- if (type == "cnt") meta[family != "multinom", variable] else meta[family == "multinom", variable]
  if (!is.null(vars)) {
    cols <- intersect(cols, vars)
  }
  conds <- cparams$evidence_prepped[, .(c_idx, variable = as.character(variable), min, max, val)]
  conds <- conds[variable %in% cols]
  pairs <- unique(pairs[!is.na(f_idx), .(c_idx, f_idx, f_idx_uncond)])
  d <- merge(pairs, conds, by = "c_idx", allow.cartesian = TRUE)
  if (nrow(d) == 0) {
    return(d[, .(c_idx, f_idx, variable, val)][, prob := numeric()][])
  }

  if (type == "cat") {
    d <- params$cat[
      d,
      on = .(f_idx = f_idx_uncond, variable, val),
      nomatch = NULL,
      .(c_idx = i.c_idx, f_idx = i.f_idx, variable, val, prob = x.prob, NA_share = x.NA_share)
    ]
    d[, prob := prob / sum(prob), by = .(c_idx, f_idx, variable)]
    return(d[])
  }

  fam <- meta[family != "multinom", unique(family)]
  d[, val := as.numeric(val)]
  rows <- params$cnt[.(d$f_idx_uncond, d$variable), on = c("f_idx", "variable"), which = TRUE]
  lmin <- params$cnt$min[rows]
  lmax <- params$cnt$max[rows]
  d[, NA_share := params$cnt$NA_share[rows]]
  if (fam == "truncnorm") {
    d[, `:=`(mu = params$cnt$mu[rows], sigma = params$cnt$sigma[rows])]
  }
  point <- !is.na(d$val)
  d[, `:=`(min = fifelse(point, lmin, pmax(lmin, min)), max = fifelse(point, lmax, pmin(lmax, max)))]
  # Log likelihood of each value or interval, only needed to split or-conditions
  d[, n := .N, by = .(c_idx, f_idx, variable)]
  d[, lw := 0]
  or_rows <- which(d$n > 1)
  if (length(or_rows) > 0) {
    p <- or_rows[point[or_rows]]
    r <- or_rows[!point[or_rows]]
    if (fam == "truncnorm") {
      d[p, lw := arf_log_dtruncnorm(val, min, max, mu, sigma)]
      lognorm <- arf_log_truncnorm_const(lmin[r], lmax[r], d$mu[r], d$sigma[r])
      d[r, lw := arf_log_truncnorm_const(min, max, mu, sigma) - lognorm]
    } else {
      d[p, lw := stats::dunif(val, min, max, log = TRUE)]
      d[r, lw := log(stats::punif(max, lmin[r], lmax[r]) - stats::punif(min, lmin[r], lmax[r]))]
    }
  }
  # Leaves cover (min, max]: ranger sends x <= threshold left
  d[point & val == lmin, lw := -Inf]
  d <- d[min <= max]
  d[, m := max(lw), by = .(c_idx, f_idx, variable)]
  d[, e := exp(lw - m)]
  d[, prob := fifelse(n == 1, 1, e / sum(e)), by = .(c_idx, f_idx, variable)]
  d[, c("lw", "m", "e", "n", "f_idx_uncond") := NULL]
  d[]
}

# A continuous variable's leaf parameters as vectors aligned with
# params$forest, so callers index them by leaf position instead of joining
arf_leaf_params <- function(params, v) {
  . <- NULL
  rows <- params$cnt[.(params$forest$f_idx, v), on = c("f_idx", "variable"), which = TRUE]
  cols <- intersect(c("min", "max", "mu", "sigma", "NA_share", "leaf_mean"), names(params$cnt))
  stats::setNames(lapply(cols, function(col) params$cnt[[col]][rows]), cols)
}
