#' @keywords internal
#' @noRd

# Per-step worker for expct(), extracted so foreach and mirai backends share one
# definition (params/evidence mori-shared under mirai). Calls arf internals
# (cforde, post_x, which.max.random) so mirai daemons must have arf loaded.
arf_expct_step <- function(
  step_,
  params,
  evidence,
  query,
  factor_cols,
  evidence_row_mode,
  nomatch,
  verbose,
  round,
  stepsize,
  stepsize_cforde,
  parallel_cforde
) {
  # To avoid data.table check issues
  variable <- tree <- f_idx <- cvg <- wt <- V1 <- value <- val <- family <-
    mu <- sigma <- obs <- prob <- f_idx_uncond <- c_idx <- idx <- NA_share <-
      . <- I <- narrowed <- i.min <- i.max <- min <- max <- x <- wx <- point <- lo <- hi <- all_point <- NULL

  # Prepare the event space
  # Evidence may be leaf weights (f_idx, wt) rather than conditions
  leaf_weights <- !is.null(evidence) && ncol(evidence) == 2 && all(colnames(evidence) == c("f_idx", "wt"))
  n_rep <- 1L
  if (is.null(evidence) || leaf_weights) {
    cparams <- NULL
  } else {
    # Call cforde with part of the evidence for this step
    index_start <- (step_ - 1) * stepsize + 1
    index_end <- min(step_ * stepsize, nrow(evidence))
    evidence_part <- evidence[index_start:index_end, ]
    cparams <- cforde(params, evidence_part, evidence_row_mode, nomatch, verbose, stepsize_cforde, parallel_cforde)
    if (is.null(cparams) && evidence_row_mode == "separate") {
      # All rows NA: one unconditional expectation per row
      n_rep <- nrow(evidence_part)
    }
  }

  # omega contains the weight (wt) for each leaf (f_idx) for each condition (c_idx)
  # cparams is also NULL for a step of all-NA evidence rows: unconditional
  if (is.null(cparams)) {
    if (!leaf_weights) {
      num_trees <- params$forest[, max(tree)]
      omega <- params$forest[, .(f_idx, f_idx_uncond = f_idx, cvg)]
      omega[, `:=`(c_idx = 1, wt = cvg / num_trees)]
      omega[, cvg := NULL]
    } else {
      omega <- copy(evidence)
      omega[, f_idx_uncond := f_idx]
      omega[, c_idx := 1]
    }
  } else {
    # cforde() returns a fresh table: rename in place rather than copy it
    omega <- setnames(cparams$forest, "cvg", "wt")
  }
  if (!all(omega$wt > 0)) {
    omega <- omega[wt > 0, ]
  }

  # "or" evidence that nothing satisfies (nomatch = "na"): cforde leaves a
  # single NA leaf, and there is nothing to draw from
  if (evidence_row_mode == "or" && nrow(omega) > 0 && omega[, all(is.na(f_idx))]) {
    return(arf_na_rows(params, 1L, round, cols = query))
  }
  omega[, idx := .I]

  # Looked up once per variable: a join on all leaves, too slow to repeat per block
  cnt_vars <- intersect(params$meta[family != 'multinom', variable], query)
  leaf_means <- lapply(stats::setNames(nm = cnt_vars), function(v) {
    lp <- arf_leaf_params(params, v)
    # unif leaves carry no mu: their mean is the midpoint. With match_moments,
    # mu is not the leaf mean, so forde() keeps that separately.
    x <- if (is.null(lp$mu)) {
      (lp$min + lp$max) / 2
    } else if (is.null(lp$leaf_mean)) {
      lp$mu
    } else {
      lp$leaf_mean
    }
    list(x = x, all_na = lp$NA_share == 1)
  })

  # Synthesize expectations for one block of conditions (subset of omega
  # rows; cparams/params merges below self-restrict via the c_idx join keys).
  synth_block <- function(omega_) {
    synth_cnt <- synth_cat <- NULL
    # Continuous data
    if (!all(factor_cols)) {
      fam <- params$meta[class == 'numeric', unique(family)]
      # Conditions without a matching leaf (NA) get their rows further down
      om <- omega_[!is.na(f_idx_uncond)]
      c_ids <- sort(unique(om$c_idx))
      # Conditioned leaves of queried variables: point evidence gives the value
      # itself, interval evidence the model's mean over the narrowed range, and
      # sub-leaf areas of within-row or-conditions weigh in by their share
      cond <- list()
      cnt_cond <- if (!is.null(cparams)) arf_cond_leaf_params(params, cparams, om, "cnt", query)
      if (!is.null(cnt_cond) && nrow(cnt_cond) > 0) {
        cond <- merge(
          om[, .(idx, c_idx, f_idx, f_idx_uncond, wt)],
          cnt_cond,
          by = c('c_idx', 'f_idx'),
          allow.cartesian = TRUE
        )[prob > 0, ]
        cond[, wt := fifelse(NA_share == 1, 0, wt * prob)]
        if (fam == 'truncnorm') {
          mean_col <- if ("leaf_mean" %in% names(params$cnt)) "i.leaf_mean" else "i.mu"
          cond[
            params$cnt,
            on = .(f_idx_uncond = f_idx, variable),
            c("narrowed", "x") := .(min != i.min | max != i.max, get(mean_col))
          ]
          cond[!is.na(val), x := val]
          cond[is.na(val) & narrowed == TRUE, x := arf_etruncnorm(min, max, mu, sigma)]
        } else {
          # unif leaves carry no mu: their mean is the midpoint
          cond[, x := fifelse(is.na(val), (min + max) / 2, val)]
        }
        cond <- split(
          cond[, .(variable, idx, c_idx, wt, x, point = as.integer(!is.na(val)))],
          by = "variable",
          keep.by = FALSE
        )
      }
      synth_cnt <- data.table(c_idx = c_ids)
      leaf <- match(om$f_idx_uncond, params$forest$f_idx)
      grp <- match(om$c_idx, c_ids)
      for (v in cnt_vars) {
        x <- leaf_means[[v]]$x[leaf]
        w <- om$wt
        w[leaf_means[[v]]$all_na[leaf]] <- 0
        cv <- cond[[v]]
        if (!is.null(cv)) {
          w[om$idx %in% cv$idx] <- 0
        }
        sums <- arf_rowsum(cbind(w * x, w), grp, length(c_ids))
        if (!is.null(cv)) {
          sums <- sums + arf_rowsum(cbind(cv$wt * cv$x, cv$wt), match(cv$c_idx, c_ids), length(c_ids))
        }
        val <- sums[, 1] / sums[, 2]
        # A single point value is returned as is, whatever the weights
        if (!is.null(cv) && any(cv$point == 1L)) {
          pts <- cv[, .(lo = min(x), hi = max(x), all_point = min(point)), by = c_idx][all_point == 1L & lo == hi]
          val[match(pts$c_idx, c_ids)] <- pts$lo
        }
        set(synth_cnt, j = v, value = val)
      }
      synth_cnt[, c_idx := NULL]
    }

    # Categorical data
    if (any(factor_cols)) {
      # Most likely level per condition: leaf weights times level probabilities,
      # summed per condition, with leaves' levels narrowed where evidence is on
      # a queried variable. Levels no leaf of the condition has stay out (NA).
      om <- omega_[!is.na(f_idx_uncond)]
      c_ids <- sort(unique(om$c_idx))
      cond <- list()
      cat_cond <- if (!is.null(cparams)) arf_cond_leaf_params(params, cparams, om, "cat", query)
      if (!is.null(cat_cond) && nrow(cat_cond) > 0) {
        cond <- merge(om[, .(idx, c_idx, f_idx, wt)], cat_cond, by = c('c_idx', 'f_idx'), allow.cartesian = TRUE)
        cond[, wt := fifelse(NA_share == 1, 0, wt * prob)]
        cond <- split(cond[, .(variable, idx, c_idx, val, wt)], by = "variable", keep.by = FALSE)
      }
      cat_vars <- intersect(params$meta[family == 'multinom', variable], query)
      synth_cat <- data.table(c_idx = c_ids)
      for (v in cat_vars) {
        cat_v <- params$cat[variable == v]
        lvls <- sort(unique(cat_v$val))
        leaf_pos <- match(cat_v$f_idx, params$forest$f_idx)
        lvl_pos <- match(cat_v$val, lvls)
        n_leaves <- nrow(params$forest)
        prob <- present <- matrix(0, n_leaves, length(lvls))
        prob[cbind(leaf_pos, lvl_pos)] <- cat_v$prob
        present[cbind(leaf_pos, lvl_pos)] <- 1
        na_all <- logical(n_leaves)
        na_all[leaf_pos] <- cat_v$NA_share == 1
        leaf <- match(om$f_idx_uncond, params$forest$f_idx)
        w <- om$wt
        w[na_all[leaf]] <- 0
        grp <- match(om$c_idx, c_ids)
        cv <- cond[[v]]
        if (!is.null(cv)) {
          drop <- om$idx %in% cv$idx
          w[drop] <- 0
          leaf[drop] <- NA
        }
        score <- arf_rowsum(w * prob[leaf, , drop = FALSE], grp, length(c_ids))
        seen <- arf_rowsum(present[leaf, , drop = FALSE], grp, length(c_ids))
        if (!is.null(cv)) {
          cg <- match(cv$c_idx, c_ids)
          cl <- match(cv$val, lvls)
          ind <- matrix(0, nrow(cv), length(lvls))
          ind[cbind(seq_len(nrow(cv)), cl)] <- 1
          score <- score + arf_rowsum(cv$wt * ind, cg, length(c_ids))
          seen <- seen + arf_rowsum(ind, cg, length(c_ids))
        }
        score[seen == 0] <- NA
        pick <- vapply(
          seq_len(nrow(score)),
          function(r) {
            k <- which.max.random(score[r, ])
            if (length(k) == 1 && !is.na(k)) lvls[k] else NA_character_
          },
          character(1)
        )
        set(synth_cat, j = v, value = pick)
      }
      synth_cat[, c_idx := NULL]
    }
    cbind(synth_cnt, synth_cat)
  }

  # synth_block holds a few vectors per (matched leaf, query variable) of all
  # conditions it gets, which reaches GBs at large forest x condition counts.
  # Conditions are independent (every aggregation is per c_idx and omega is
  # sorted by c_idx), so beyond block_cap such rows, process conditions in
  # blocks. A single condition cannot be split. Lower via
  # options(arf.block_rows) for tight-memory runs; see ?arf-options.
  block_cap <- max(1, as.numeric(getOption("arf.block_rows", 5e6)))
  n_vars <- max(1L, length(query))
  # as.double: nrow * n_vars overflows integer arithmetic exactly in the
  # large-forest regime the blocking exists for
  if (as.double(nrow(omega)) * n_vars <= block_cap || omega[, uniqueN(c_idx)] == 1L) {
    x_synth <- synth_block(omega)
  } else {
    sizes <- omega[, .N, by = c_idx] # ascending c_idx
    g <- integer(nrow(sizes))
    gi <- 1L
    acc <- 0
    for (i in seq_len(nrow(sizes))) {
      r <- sizes$N[i] * n_vars
      if (acc > 0 && acc + r > block_cap) {
        gi <- gi + 1L
        acc <- 0
      }
      g[i] <- gi
      acc <- acc + r
    }
    x_synth <- rbindlist(lapply(split(sizes$c_idx, g), function(cs) {
      synth_block(omega[c_idx %in% cs])
    }))
  }

  # Create dataset with expectations
  x_synth <- post_x(x_synth, params, round)

  if (evidence_row_mode == "separate" & any(omega[, is.na(f_idx)])) {
    setDT(x_synth)
    indices_na <- cparams$forest[is.na(f_idx), c_idx]
    indices_sampled <- cparams$forest[!is.na(f_idx), unique(c_idx)]
    rows_na <- arf_nomatch_rows(params, cparams$evidence_prepped, indices_na)
    if (nomatch == "force") {
      # nested recovery runs serial (a worker must not spawn its own backend)
      rows_na_sampled <- expct(params, parallel = FALSE)
      rows_na <- fill_na_rows(rows_na, rows_na_sampled)
    }
    # Keep only query columns so output shape matches the no-fallback case
    rows_na <- rows_na[, c("c_idx", names(x_synth)), with = FALSE]
    x_synth[, c_idx := indices_sampled]
    x_synth <- rbind(x_synth, rows_na, fill = TRUE)
    setorder(x_synth, c_idx)[, c_idx := NULL]
    x_synth <- post_x(x_synth, params, round)
  }

  if (n_rep > 1L) {
    x_synth <- x_synth[rep(seq_len(nrow(x_synth)), n_rep), , drop = FALSE]
    rownames(x_synth) <- NULL
  }
  x_synth
}

# Column sums of x within groups 1..n_groups (rows NA where x is NA count as 0),
# one row per group even when a group has no rows
arf_rowsum <- function(x, group, n_groups) {
  out <- matrix(0, n_groups, ncol(x))
  if (nrow(x) > 0) {
    r <- rowsum(x, group, na.rm = TRUE)
    out[as.integer(rownames(r)), ] <- r
  }
  out
}
