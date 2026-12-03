#' @keywords internal
#' @noRd

# Per-step worker for forge(), extracted so the foreach and mirai backends share
# one definition. All dependencies are explicit arguments (params/evidence are
# mori-shared read-only under the mirai backend). Unlike the forde workers this
# calls arf internals (cforde, resample, post_x), so mirai daemons must have arf
# loaded (see arf_load_on_daemons() in forge()).
arf_forge_step <- function(
  step_,
  params,
  evidence,
  n_synth,
  factor_cols,
  evidence_row_mode,
  nomatch,
  verbose,
  round,
  sample_NAs,
  stepsize,
  stepsize_cforde,
  parallel_cforde
) {
  # To avoid data.table check issues
  tree <- cvg <- leaf <- idx <- family <- mu <- sigma <- prob <- dat <-
    variable <- relation <- wt <- j <- f_idx <- val <- . <- step_x <- c_idx <-
      f_idx_uncond <- min <- max <- NA_share <- NULL

  # Prepare the event space
  # Evidence may be leaf weights (f_idx, wt) rather than conditions
  leaf_weights <- !is.null(evidence) && ncol(evidence) == 2 && all(colnames(evidence) == c("f_idx", "wt"))
  if (is.null(evidence) || leaf_weights) {
    cparams <- NULL
  } else {
    # Call cforde with part of the evidence for this step
    index_start <- (step_ - 1) * stepsize + 1
    index_end <- min(step_ * stepsize, nrow(evidence))
    evidence_part <- evidence[index_start:index_end, ]
    cparams <- cforde(params, evidence_part, evidence_row_mode, nomatch, verbose, stepsize_cforde, parallel_cforde)
    if (is.null(cparams)) {
      n_synth <- n_synth * nrow(evidence_part)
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
    return(arf_na_rows(params, n_synth, round))
  }

  # For each synthetic sample and condition, draw a leaf according to the leaf weights
  if (nrow(omega) == 1) {
    omega <- omega[rep(1, n_synth), ][, idx := .I]
  } else {
    if (evidence_row_mode == "or") {
      draws <- omega[, .(f_idx = resample(f_idx, size = n_synth, replace = TRUE, prob = wt))]
      omega <- merge(draws, omega, by = "f_idx", sort = FALSE)[, idx := .I]
    } else {
      draws <- omega[, .(f_idx = resample(f_idx, size = n_synth, replace = TRUE, prob = wt)), by = c_idx]
      omega <- merge(draws, omega, by = c("c_idx", "f_idx"), sort = FALSE)[, idx := .I]
    }
    setcolorder(omega, "idx")
  }

  # Simulate one column per variable for the draws with a leaf (idx order). Rows
  # without one ("separate" evidence with nomatch = "na") are added further down.
  idx_drawn <- omega[!is.na(f_idx_uncond), idx]
  leaf_drawn <- omega[!is.na(f_idx_uncond), f_idx_uncond]
  n_drawn <- length(idx_drawn)
  pos <- integer(nrow(omega))
  pos[idx_drawn] <- seq_len(n_drawn)
  na_shares <- list()

  # Simulate continuous data
  synth_cnt <- synth_cat <- NULL
  if (!all(factor_cols)) {
    fam <- params$meta[family != 'multinom', unique(family)]
    # Conditions override the drawn leaf's parameters for their variables
    cond <- NULL
    if (!is.null(cparams)) {
      cond <- merge(
        omega[, .(idx, c_idx, f_idx)],
        arf_cond_leaf_params(params, cparams, omega, "cnt"),
        by = c('c_idx', 'f_idx'),
        sort = FALSE,
        allow.cartesian = TRUE
      )[prob > 0, ]
      # draw sub-leaf areas (resulting from within-row or-conditions)
      if (any(cond[, prob != 1])) {
        setorder(cond, idx, variable)
        cond <- cond[arf_sample_groups(rleid(idx, variable), prob)]
      }
      cond <- split(
        cond[, .(variable, pos = pos[idx], min, max, mu, sigma, val, NA_share)][pos > 0],
        by = "variable",
        keep.by = FALSE
      )
    }
    cnt_vars <- params$meta[family != 'multinom', variable]
    synth_cnt <- stats::setNames(vector("list", length(cnt_vars)), cnt_vars)
    for (v in cnt_vars) {
      rows <- params$cnt[.(leaf_drawn, v), on = c("f_idx", "variable"), which = TRUE]
      a <- params$cnt$min[rows]
      b <- params$cnt$max[rows]
      m <- params$cnt$mu[rows]
      s <- params$cnt$sigma[rows]
      na_share <- params$cnt$NA_share[rows]
      val <- rep(NA_real_, n_drawn)
      cv <- cond[[v]]
      if (!is.null(cv)) {
        a[cv$pos] <- cv$min
        b[cv$pos] <- cv$max
        m[cv$pos] <- cv$mu
        s[cv$pos] <- cv$sigma
        na_share[cv$pos] <- cv$NA_share
        val[cv$pos] <- cv$val
      }
      todo <- which(is.na(val))
      if (fam == 'truncnorm') {
        val[todo] <- arf_rtruncnorm(length(todo), a[todo], b[todo], m[todo], s[todo])
        todo <- todo[is.na(val[todo])]
        val[todo] <- m[todo]
      } else if (fam == 'unif') {
        val[todo] <- stats::runif(length(todo), min = a[todo], max = b[todo])
      }
      synth_cnt[[v]] <- val
      na_shares[[v]] <- na_share
    }
    setDT(synth_cnt)
  }

  # Simulate categorical data
  if (any(factor_cols)) {
    cat_params <- params$cat
    if (!identical(key(cat_params)[1:2], c("f_idx", "variable"))) {
      cat_params <- setkeyv(copy(cat_params), c("f_idx", "variable"))
    }
    group <- rleid(cat_params$f_idx, cat_params$variable)
    cumprob <- .Call(C_arf_group_cumprob, group, as.double(cat_params$prob))
    cond <- NULL
    if (!is.null(cparams)) {
      cond <- merge(
        omega[, .(idx, c_idx, f_idx)],
        arf_cond_leaf_params(params, cparams, omega, "cat"),
        by = c('c_idx', 'f_idx'),
        sort = FALSE,
        allow.cartesian = TRUE
      )
      setorder(cond, idx, variable)
      cond <- cond[arf_sample_groups(rleid(idx, variable), prob)]
      cond <- split(cond[, .(variable, pos = pos[idx], val, NA_share)][pos > 0], by = "variable", keep.by = FALSE)
    }
    cat_vars <- params$meta[family == 'multinom', variable]
    synth_cat <- stats::setNames(vector("list", length(cat_vars)), cat_vars)
    for (v in cat_vars) {
      first <- cat_params[.(leaf_drawn, v), which = TRUE, mult = "first"]
      rows <- arf_sample_groups(cumprob = cumprob, draw = group[first])
      val <- cat_params$val[rows]
      na_share <- cat_params$NA_share[rows]
      cv <- cond[[v]]
      if (!is.null(cv)) {
        val[cv$pos] <- cv$val
        na_share[cv$pos] <- cv$NA_share
      }
      synth_cat[[v]] <- val
      na_shares[[v]] <- na_share
    }
    setDT(synth_cat)
  }

  # Combine, optionally impose constraint(s)
  x_synth <- cbind(synth_cnt, synth_cat)
  if (length(x_synth) == 0) {
    x_synth <- evidence_part[FALSE, ]
  }

  # Clean up, export
  x_synth <- post_x(x_synth, params, round)

  if (sample_NAs) {
    setDT(x_synth)
    for (v in params$meta$variable) {
      set(x_synth, which(stats::rbinom(n_drawn, 1, prob = na_shares[[v]]) == 1), v, NA)
    }
    x_synth <- post_x(x_synth, params, round)
  }
  if (evidence_row_mode == "separate" & any(omega[, is.na(f_idx)])) {
    setDT(x_synth)
    indices_na <- cparams$forest[is.na(f_idx), c_idx]
    indices_sampled <- cparams$forest[!is.na(f_idx), unique(c_idx)]
    rows_na <- dcast(
      rbind(
        data.table(c_idx = 0, variable = params$meta[, variable]),
        cparams$evidence_prepped[c_idx %in% indices_na, ],
        fill = TRUE
      ),
      c_idx ~ variable,
      value.var = "val"
    )[c_idx != 0, ]
    rows_na <- rbindlist(replicate(n_synth, rows_na, simplify = FALSE))
    if (nomatch == "force") {
      # nested recovery draw runs serial (a worker must not spawn its own backend)
      rows_na_sampled <- forge(params, n_synth = nrow(rows_na), sample_NAs = sample_NAs, parallel = FALSE)
      rows_na <- fill_na_rows(rows_na, rows_na_sampled)
    }
    x_synth[, c_idx := rep(indices_sampled, each = n_synth)]
    x_synth <- rbind(x_synth, rows_na, fill = TRUE)
    setorder(x_synth, c_idx)[, c_idx := NULL]
    x_synth <- post_x(x_synth, params, round)
  }
  x_synth
}

# One row per group of a long table sorted by group (ids consecutive from 1),
# drawn with probability `prob` within its group, for each group in `draw`
# (default: every group once). Pass `cumprob` instead of `group` and `prob` to
# reuse it across calls.
arf_sample_groups <- function(group, prob, draw = seq_len(max(group, 0L)), cumprob = NULL) {
  if (is.null(cumprob)) {
    cumprob <- .Call(C_arf_group_cumprob, as.integer(group), as.double(prob))
  }
  findInterval(draw - 1 + stats::runif(length(draw)), cumprob, left.open = TRUE) + 1L
}
