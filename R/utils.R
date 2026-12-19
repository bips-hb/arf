#' Adaptive column renaming
#'
#' This function renames columns in case the input colnames includes any
#' colnames required by internal functions (e.g., \code{"y"}).
#'
#' @param cn Column names.
#' @param old_name Name of column to be renamed.
#' @keywords internal

col_rename <- function(cn, old_name) {
  k <- 1L
  converged <- FALSE
  while (!isTRUE(converged)) {
    new_name <- paste0(old_name, k)
    if (!new_name %in% cn) {
      converged <- TRUE
    } else {
      k <- k + 1L
    }
  }
  return(new_name)
}

#' Rename all problematic columns with col_rename().
#'
#' @param cn Old column names.
#'
#' @return New columns names.
#' @keywords internal

col_rename_all <- function(cn) {
  if ('y' %in% cn) {
    cn[which(cn == 'y')] <- col_rename(cn, 'y')
  }
  if ('obs' %in% cn) {
    cn[which(cn == 'obs')] <- col_rename(cn, 'obs')
  }
  if ('tree' %in% cn) {
    cn[which(cn == 'tree')] <- col_rename(cn, 'tree')
  }
  if ('leaf' %in% cn) {
    cn[which(cn == 'leaf')] <- col_rename(cn, 'leaf')
  }
  if ('cnt' %in% cn) {
    cn[which(cn == 'cnt')] <- col_rename(cn, 'cnt')
  }
  if ('N' %in% cn) {
    cn[which(cn == 'N')] <- col_rename(cn, 'N')
  }
  cn
}

#' Safer version of sample()
#'
#' @param x A vector of one or more elements from which to choose.
#' @param ... Further arguments for sample().
#'
#' @return A vector of length size with elements drawn from x.
#' @keywords internal

resample <- function(x, ...) {
  x[sample.int(length(x), ...)]
}

#' which.max() with random at ties
#'
#' @param x A numeric vector.
#'
#' @return Index of maximum value in x, with random tie-breaking.
#' @keywords internal

which.max.random <- function(x) {
  if (all(is.na(x))) {
    return(NA)
  }
  which(rank(x, ties.method = "random", na.last = FALSE) == length(x))
}

#' Preprocess input data
#'
#' This function prepares input data for ARFs.
#'
#' @param x Input data.frame.
#' @param verbose Show warning if recoding integers?
#' @keywords internal

prep_x <- function(x, verbose = TRUE) {
  # Reclass all non-numeric features as factors
  x <- as.data.frame(x)
  idx_char <- sapply(x, is.character)
  if (any(idx_char)) {
    x[, idx_char] <- lapply(x[, idx_char, drop = FALSE], as.factor)
  }
  idx_logical <- sapply(x, is.logical)
  if (any(idx_logical)) {
    x[, idx_logical] <- lapply(x[, idx_logical, drop = FALSE], as.factor)
  }
  idx_integer <- sapply(x, is.integer)
  if (any(idx_integer)) {
    # Recoding integers with > 5 levels as numeric
    to_numeric <- sapply(seq_len(ncol(x)), function(j) {
      idx_integer[j] & length(unique(x[[j]])) > 5
    })
    if (any(to_numeric)) {
      if (verbose) {
        warning(
          'Recoding integers with more than 5 unique values as numeric. ',
          'To override this behavior, explicitly code these variables as factors.'
        )
      }
      x[, to_numeric] <- lapply(x[, to_numeric, drop = FALSE], as.numeric)
    }
    to_factor <- sapply(seq_len(ncol(x)), function(j) {
      idx_integer[j] & length(unique(x[[j]])) < 6
    })
    if (any(to_factor)) {
      if (verbose) {
        warning(
          'Recoding integers with fewer than 6 unique values as ordered factors. ',
          'To override this behavior, explicitly code these variables as numeric.'
        )
      }
      x[, to_factor] <- lapply(which(to_factor), function(j) {
        lvls <- sort(unique(x[[j]]))
        factor(x[[j]], levels = lvls, ordered = TRUE)
      })
    }
  }
  # Rename annoying columns
  colnames(x) <- col_rename_all(colnames(x))
  return(x)
}


# n all-NA rows of the given columns, typed like the training data, for
# evidence that nothing can satisfy
arf_na_rows <- function(params, n, round, cols = params$meta$variable) {
  variable <- NULL
  meta <- params$meta[variable %in% cols]
  x <- as.data.table(lapply(stats::setNames(meta$class, meta$variable), function(cl) {
    if (grepl("factor|ordered", cl)) rep(NA_character_, n) else rep(NA_real_, n)
  }))
  post_x(x, params, round)
}

#' Post-process data
#'
#' This function prepares output data for forge.
#'
#' @param x Input data.frame.
#' @param params Circuit parameters learned via \code{\link{forde}}.
#' @param round Round continuous variables to their respective maximum precision in the real data set?
#'
#' @import data.table
#' @keywords internal

post_x <- function(x, params, round = TRUE) {
  # To avoid data.table check issues
  variable <- val <- NULL

  # Order, classify features
  meta_tmp <- params$meta[variable %in% colnames(x)]
  setcolorder(x, match(meta_tmp$variable, colnames(x)))
  setDF(x)
  idx_numeric <- meta_tmp[, which(class == 'numeric')]
  idx_factor <- meta_tmp[, which(class == 'factor')]
  idx_ordered <- meta_tmp[, grep('ordered', class)]
  idx_logical <- meta_tmp[, which(class == 'logical')]
  idx_integer <- meta_tmp[, which(class == 'integer')]

  # Recode
  if (sum(idx_numeric) > 0L & round) {
    x[, idx_numeric] <- lapply(idx_numeric, function(j) {
      round(as.numeric(x[[j]]), meta_tmp$decimals[j])
    })
  }
  if (sum(idx_factor) > 0L) {
    x[, idx_factor] <- lapply(idx_factor, function(j) {
      factor(x[[j]], levels = params$levels[variable == colnames(x)[j], val])
    })
  }
  if (sum(idx_ordered) > 0L) {
    x[, idx_ordered] <- lapply(idx_ordered, function(j) {
      factor(x[[j]], levels = params$levels[variable == colnames(x)[j], val], ordered = TRUE)
    })
  }
  if (sum(idx_logical) > 0L) {
    x[, idx_logical] <- lapply(x[, idx_logical, drop = FALSE], as.logical)
  }
  if (sum(idx_integer) > 0L) {
    x[, idx_integer] <- lapply(idx_integer, function(j) {
      if (is.numeric(x[[j]])) {
        if (round) {
          as.integer(round(x[[j]]))
        } else {
          x[[j]]
        }
      } else {
        as.integer(as.character(x[[j]]))
      }
    })
  }

  # Export
  if ('data.table' %in% params$input_class) {
    setDT(x)[]
  } else if ('tbl_df' %in% params$input_class & requireNamespace("tibble", quietly = TRUE)) {
    x <- tibble::as_tibble(x)
  } else if ('matrix' %in% params$input_class) {
    x <- as.matrix(x)
  }
  return(x)
}


#' Compute conditional circuit parameters
#'
#' @param params Circuit parameters learned via \code{\link{forde}}.
#' @param evidence Data frame of conditioning event(s).
#' @param row_mode Interpretation of rows in multi-row conditions.
#' @param nomatch What to do if no leaf matches a condition in \code{evidence}?
#'   Options are to force sampling from a random leaf (\code{"force"}) or return
#'   \code{NA} (\code{"na"}). The default is \code{"force"}.
#' @param verbose Show warnings, e.g. when no leaf matches a condition?
#' @param stepsize Stepsize defining number of condition rows handled in one for each step.
#' @param parallel Compute in parallel? Requires a registered \code{foreach}
#'   backend (\code{doParallel}, \code{doFuture}) or active \code{mirai}
#'   daemons. See \code{\link{arf-options}}.
#'
#' @return List with conditions (\code{evidence_input}), prepared conditions
#'   (\code{evidence_prepped}) and the leaves matching each condition with their
#'   weights (\code{forest}). Conditional leaf parameters for selected leaves come
#'   from \code{arf_cond_leaf_params()}.
#'
#' @import data.table
#' @importFrom foreach foreach %dopar%
#' @importFrom stats dunif punif
#' @keywords internal

cforde <- function(
  params,
  evidence,
  row_mode = c("separate", "or"),
  nomatch = c("force", "na"),
  verbose = TRUE,
  stepsize = 0,
  parallel = TRUE
) {
  row_mode <- match.arg(row_mode)
  nomatch <- match.arg(nomatch)

  # To avoid data.table check issues
  . <- c_idx <- cvg <- f_idx <- f_idx_uncond <- leaf <- step_ <- val <- variable <- step <- logw <- grp <- w <- NULL

  # Store informations of params as variables
  meta <- params$meta
  family <- meta[family != "multinom", unique(family)]
  forest <- params$forest
  cat <- params$cat
  cnt <- params$cnt
  cnt_cols <- meta[family != "multinom", variable]
  cat_cols <- meta[family == "multinom", variable]

  # Calculate long format of evidence depending on row_mode
  condition_long <- prep_cond(evidence, params, row_mode)
  setkey(condition_long, c_idx)

  # If evidence does not any conditions (i.e. all entries equal NA), return NULL
  if (nrow(condition_long) == 0) {
    return(NULL)
  }

  # Store number of evidence rows and number of evidence rows that do not consist of NA only
  if (row_mode == "or") {
    nconds <- nconds_conditioned <- condition_long[, max(c_idx)]
  } else {
    # From the evidence, not the long format: all-NA rows have no long rows,
    # so trailing ones would otherwise be dropped
    is_long <- ncol(evidence) == 5 && all(names(evidence) == c("c_idx", "variable", "min", "max", "val"))
    nconds <- if (is_long) condition_long[, max(c_idx)] else nrow(evidence)
    nconds_conditioned <- condition_long[, uniqueN(c_idx)]
  }

  # Store set of condition (from evidence rows that do not consist of NA only)
  conds_conditioned <- condition_long[, unique(c_idx)]

  # Calculate stepsize for parallelization depending on number of conditions and registered workers
  if (stepsize == 0) {
    if (parallel) {
      stepsize <- ceiling(nconds_conditioned / arf_n_workers())
    } else {
      stepsize <- nconds_conditioned
    }
  }
  step_no <- ceiling(nconds_conditioned / stepsize)

  # Per-step work lives once in arf_cforde_step() (cforde_workers.R); this closure
  # adapts it to foreach's one-argument iteration.
  par_fun <- function(step_) {
    arf_cforde_step(
      step_,
      condition_long,
      conds_conditioned,
      nconds_conditioned,
      stepsize,
      cat_cols,
      cnt_cols,
      params,
      family
    )
  }
  # Parallelism is across condition steps: 1 step is inherently serial. mirai only
  # for step_no > 1. Under "separate" evidence_row_mode the caller (forge/expct)
  # already parallelizes and passes parallel = FALSE, so no daemon-in-daemon.
  use_mirai <- FALSE
  if (step_no > 1) {
    backend <- arf_select_backend(parallel)
    use_mirai <- identical(backend, "mirai")
  }
  if (use_mirai) {
    arf_load_on_daemons() # daemons call arf/data.table internals via bare names
    params_shared <- mori::share(params)
    condition_long_shared <- mori::share(condition_long)
    res <- mirai::mirai_map(
      seq_len(step_no),
      arf_cforde_step,
      .args = list(
        condition_long = condition_long_shared,
        conds_conditioned = mori::share(conds_conditioned),
        nconds_conditioned = nconds_conditioned,
        stepsize = stepsize,
        cat_cols = cat_cols,
        cnt_cols = cnt_cols,
        params = params_shared,
        family = family
      )
    )[]
    arf_stop_on_mirai_error(res)
    relevant_leaves <- rbindlist(res)
  } else if (isTRUE(parallel) && step_no > 1) {
    relevant_leaves <- foreach(step = 1:step_no, .combine = "rbind") %dopar% par_fun(step)
  } else {
    relevant_leaves <- foreach(step = 1:step_no, .combine = "rbind") %do% par_fun(step)
  }

  # Index matching leaves per condition
  relevant_leaves[, f_idx := .I]

  # Check for conditions with no matching leaves and handle this according to row_mode
  conds_impossible <- conds_conditioned[!(conds_conditioned %in% relevant_leaves[, unique(c_idx)])]
  if (relevant_leaves[, uniqueN(c_idx)] < nconds_conditioned) {
    if (relevant_leaves[, uniqueN(c_idx)] == 0 & row_mode == "or") {
      stop(
        "For all entered evidence rows, no matching leaves could be found. This is probably because evidence lies outside of the distribution calculated by FORDE. For continuous data, consider setting epsilon>0 or finite_bounds='no' in forde(). For categorical data, consider setting alpha>0 in forde()."
      )
    } else {
      if (verbose) {
        wrn <- "For some entered evidence rows, no matching leaves could be found. This is probably because evidence lies outside of the distribution calculated by FORDE. For continuous data, consider setting epsilon>0 or finite_bounds='no' in forde(). For categorical data, consider setting alpha>0 in forde()."
        if (nomatch == "force") {
          warning(paste(
            wrn,
            "Sampling from all leaves with equal probability (can be changed with 'nomatch' argument)."
          ))
        } else {
          warning(paste(wrn, "Returning NA for those rows (can be changed with 'nomatch' argument)."))
        }
      }
      impossible_leaves <- data.table(c_idx = conds_impossible, f_idx = NA_integer_, f_idx_uncond = NA_integer_)
      relevant_leaves <- setorder(rbind(relevant_leaves, impossible_leaves, fill = TRUE), c_idx, f_idx)
    }
  }

  # Normalize the log weights into leaf weights, per condition ("separate") or
  # over all rows of the evidence ("or"). Groups whose leaves all have zero
  # likelihood are drawn uniformly (nomatch = "force") or dropped ("na").
  # Normalized in place: these tables have one row per matching leaf and
  # condition, so copies dominate at many conditions
  leaves_new <- if (anyNA(relevant_leaves$f_idx)) relevant_leaves[!is.na(f_idx)] else relevant_leaves
  if (nrow(leaves_new) == 0) {
    leaves_new[, cvg := numeric()]
  } else {
    leaves_new[, grp := if (row_mode == "or") 1L else c_idx]
    agg <- leaves_new[, .(n = .N, m = max(logw)), by = grp]
    zero_lik <- agg$m == -Inf
    leaves_new[, w := exp(logw - rep(agg$m, agg$n))]
    wt <- leaves_new$w / rep(leaves_new[, .(s = sum(w)), by = grp]$s, agg$n)
    if (any(zero_lik)) {
      in_zero <- rep(zero_lik, agg$n)
      wt[in_zero] <- if (nomatch == "force") rep(1 / agg$n[zero_lik], agg$n[zero_lik]) else 0
      if (verbose) {
        if (row_mode == "or") {
          wrn <- "All leaves have zero likelihood. This is probably because evidence contains an (almost) impossible combination."
          warning(paste(
            wrn,
            if (nomatch == "force") "Sampling from all possible leaves with equal probability." else "Returning NA."
          ))
        } else {
          wrn <- "All leaves have zero likelihood for some entered evidence rows. This is probably because evidence contains an (almost) impossible combination."
          warning(paste(
            wrn,
            if (nomatch == "force") {
              "Sampling from all possible leaves with equal probability (can be changed with 'nomatch' argument)."
            } else {
              "Returning NA for those rows (can be changed with 'nomatch' argument)."
            }
          ))
        }
      }
    }
    leaves_new[, cvg := wt]
  }

  # Conditions left without a leaf get a single NA leaf
  leaves_new[, intersect(c("logw", "grp", "w"), names(leaves_new)) := NULL]
  forest_new <- if (all(leaves_new$cvg > 0)) leaves_new else leaves_new[cvg > 0]
  appended <- FALSE
  noleaf <- setdiff(unique(relevant_leaves$c_idx), unique(forest_new$c_idx))
  if (length(noleaf) > 0) {
    forest_new <- rbind(forest_new, data.table(c_idx = noleaf, f_idx = NA_integer_), fill = TRUE)
    appended <- TRUE
  }
  if (row_mode == "or") {
    if (forest_new[, all(is.na(f_idx))]) {
      # "or" is one condition: one NA leaf, so callers return NA rows rather
      # than one draw per evidence row
      forest_new <- forest_new[1][, cvg := 1]
    } else {
      forest_new[is.na(f_idx), cvg := 0]
    }
  } else {
    forest_new[is.na(f_idx), cvg := 1]
  }

  # Add all leaves for all-NA conditions to forest
  if (row_mode == "separate" & nconds != nconds_conditioned) {
    conds_unconditioned <- (1:nconds)[!(1:nconds) %in% conds_conditioned]
    k <- length(conds_unconditioned)
    forest_new_unconditioned <- data.table(
      f_idx = rep(forest$f_idx, k),
      c_idx = rep(conds_unconditioned, each = nrow(forest)),
      f_idx_uncond = rep(forest$f_idx, k),
      cvg = rep(forest$cvg, k)
    )
    forest_new <- rbind(forest_new, forest_new_unconditioned, use.names = TRUE)
    appended <- TRUE
  }

  # Step results arrive ordered by condition and leaf
  setcolorder(forest_new, c("f_idx", "c_idx", "f_idx_uncond", "cvg"))
  if (appended) {
    setorder(forest_new, c_idx, f_idx, f_idx_uncond)
  }

  # Conditional leaf parameters come from arf_cond_leaf_params() for the leaves
  # a caller needs
  list(evidence_input = evidence, evidence_prepped = condition_long, forest = forest_new)
}


#' Preprocess conditions
#'

#'
#' @param params Circuit parameters learned via \code{\link{forde}}.
#' @param evidence Optional set of conditioning events.
#' @param row_mode Interpretation of rows in multi-row conditions.
#'
#' @import data.table
#' @import stringr
#' @keywords internal

prep_cond <- function(evidence, params, row_mode) {
  # To avoid data.table check issues
  c_idx <- family <- val <- variable <- val._x <- . <- NULL

  # If condition already in correct long format, do nothing
  if (ncol(evidence) == 5 && all(names(evidence) == c("c_idx", "variable", "min", "max", "val"))) {
    return(evidence)
  }

  n_row_cond <- nrow(evidence)
  meta <- params$meta
  cat <- params$cat
  cnt_cols <- intersect(meta[family != "multinom", variable], colnames(evidence))
  cat_cols <- intersect(meta[family == "multinom", variable], colnames(evidence))

  cond <- copy(evidence)
  cond <- setDT(cond)
  if (length(cat_cols) > 0) {
    cond[, (cat_cols) := lapply(.SD, as.character), .SDcols = cat_cols]
  }

  cols_check_range <- cond[, sapply(.SD, function(x) sum((str_sub(x, , 1) == "(") | is.na(x))), .SDcols = cnt_cols]
  cols_check_or <- cond[, sapply(.SD, function(x) any(str_detect(x, "\\|"), na.rm = TRUE))]

  if (row_mode == "or") {
    if (any(cols_check_range > 0 & cols_check_range < nrow(cond))) {
      stop(
        "Condition vector contains columns with both range and scalar entries. No valid conditional density can be calculated."
      )
    }
  }

  cond[, c_idx := .I]

  suppressWarnings(
    condition_long <- melt(cond, id.vars = "c_idx", value.name = "val")[!is.na(val), ]
  )

  # handle logical or within rows
  if (any(cols_check_or)) {
    condition_long <- condition_long[, .(val = unlist(str_split(val, "\\|"))), by = .(c_idx, variable)]
  }

  # Logical not
  cond_lnot <- condition_long[(variable %in% cat_cols) & str_detect(val, "^!"), ]
  if (nrow(cond_lnot) > 0) {
    cond_lnot[, val := str_remove(val, "^!")]
    cond_lnot <- merge(cond_lnot, params$levels, by = "variable", suffixes = c("._x", ""), allow.cartesian = TRUE)
    cond_lnot <- cond_lnot[val != val._x, ][, val._x := NULL]
    condition_long <- rbind(condition_long[!((variable %in% cat_cols) & str_detect(val, "^!")), ], cond_lnot)
  }

  # Interval syntax, e.g. (X,Inf)
  condition_long[
    (variable %in% cnt_cols) & str_detect(val, "\\("),
    c("val", "min", "max") := cbind(c(NA_real_, transpose(strsplit(substr(val, 2, nchar(val) - 1), split = ","))))
  ]

  # >, < syntax
  condition_long[
    (variable %in% cnt_cols) & str_detect(val, "<"),
    c("val", "min", "max") := list(NA_real_, -Inf, as.numeric(str_remove_all(str_remove_all(val, "\\s"), "<")))
  ]
  condition_long[
    (variable %in% cnt_cols) & str_detect(val, ">"),
    c("val", "min", "max") := list(NA_real_, as.numeric(str_remove_all(str_remove_all(val, "\\s"), ">")), Inf)
  ]

  condition_long[, c("min", "max") := lapply(.SD, as.numeric), .SDcols = c("min", "max")]
  setcolorder(condition_long, c("c_idx", "variable", "min", "max"))

  setorder(condition_long, c_idx)
  condition_long[]
}

#' Fill NA cells of impossible evidence rows
#'
#' Column-wise replacement: \code{DT[logical_matrix]} is unsupported by
#' data.table, and \code{sampled} may have a single row (expct) that must be
#' recycled. Mismatched classes go through character; post_x restores types.
#'
#' @param rows_na data.table with NA cells to fill.
#' @param sampled data.frame/data.table of fill values, 1 or nrow(rows_na) rows.
#' @keywords internal
#' @noRd
fill_na_rows <- function(rows_na, sampled) {
  for (col in names(sampled)) {
    v <- rows_na[[col]]
    s <- rep_len(sampled[[col]], nrow(rows_na))
    if (!identical(class(v), class(s)) && !(is.numeric(v) && is.numeric(s))) {
      v <- as.character(v)
      s <- as.character(s)
    }
    v[is.na(v)] <- s[is.na(v)]
    set(rows_na, j = col, value = v)
  }
  rows_na
}

# One row per unmatched condition, holding its point evidence and NA elsewhere.
# A variable with several values ("a|b", "!a") has no single one to report and
# stays NA, as intervals do.
arf_nomatch_rows <- function(params, evidence_prepped, c_idx_na) {
  . <- c_idx <- variable <- val <- family <- NULL
  ev <- evidence_prepped[
    c_idx %in% c_idx_na,
    .(val = val[if (.N == 1L) 1L else NA_integer_]),
    by = .(c_idx, variable = as.character(variable))
  ]
  rows <- dcast(
    rbind(data.table(c_idx = 0, variable = params$meta$variable), ev, fill = TRUE),
    c_idx ~ variable,
    value.var = "val"
  )[c_idx != 0, ]
  # val is character as soon as the evidence mixes types
  cnt_cols <- params$meta[family != "multinom", variable]
  rows[, (cnt_cols) := lapply(.SD, as.numeric), .SDcols = cnt_cols]
  rows[]
}
