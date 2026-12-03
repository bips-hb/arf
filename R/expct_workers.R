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
      . <- I <- narrowed <- i.min <- i.max <- min <- max <- x <- wx <- point <- NULL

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
    omega <- cparams$forest[, .(c_idx, f_idx, f_idx_uncond, wt = cvg)]
  }
  omega <- omega[wt > 0, ]

  # "or" evidence that nothing satisfies (nomatch = "na"): cforde leaves a
  # single NA leaf, and there is nothing to draw from
  if (evidence_row_mode == "or" && nrow(omega) > 0 && omega[, all(is.na(f_idx))]) {
    return(arf_na_rows(params, 1L, round, cols = query))
  }
  omega[, idx := .I]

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
          cond[params$cnt, on = .(f_idx_uncond = f_idx, variable), narrowed := min != i.min | max != i.max]
          cond[, x := fifelse(is.na(val), mu, val)]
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
      cnt_vars <- intersect(params$meta[family != 'multinom', variable], query)
      synth_cnt <- data.table(c_idx = c_ids)
      for (v in cnt_vars) {
        rows <- params$cnt[.(om$f_idx_uncond, v), on = c("f_idx", "variable"), which = TRUE]
        x <- if (fam == 'unif') (params$cnt$min[rows] + params$cnt$max[rows]) / 2 else params$cnt$mu[rows]
        w <- om$wt
        w[params$cnt$NA_share[rows] == 1] <- 0
        d <- data.table(c_idx = om$c_idx, wt = w, x = x, point = 0L)
        cv <- cond[[v]]
        if (!is.null(cv)) {
          d <- rbind(d[!om$idx %in% cv$idx], cv[, .(c_idx, wt, x, point)])
        }
        d[, wx := wt * x]
        agg <- d[, .(swx = sum(wx), sw = sum(wt), lo = min(x), hi = max(x), all_point = min(point)), keyby = c_idx]
        val <- agg$swx / agg$sw
        # A single point value is returned as is, whatever the weights
        single <- agg$all_point == 1L & agg$lo == agg$hi
        val[single] <- agg$lo[single]
        set(synth_cnt, j = v, value = val[match(c_ids, agg$c_idx)])
      }
      synth_cnt[, c_idx := NULL]
    }

    # Categorical data
    if (any(factor_cols)) {
      cat_cond <- if (!is.null(cparams)) arf_cond_leaf_params(params, cparams, omega_, "cat", query)
      if (is.null(cat_cond) || nrow(cat_cond) == 0) {
        psi <- merge(
          omega_,
          params$cat[variable %in% query, ],
          by.x = 'f_idx_uncond',
          by.y = 'f_idx',
          sort = FALSE,
          allow.cartesian = TRUE
        )
      } else {
        psi_cond <- merge(
          omega_,
          cat_cond,
          by = c('c_idx', 'f_idx'),
          sort = FALSE,
          allow.cartesian = TRUE
        )
        psi_uncond <- merge(
          omega_,
          params$cat[variable %in% query, ],
          by.x = 'f_idx_uncond',
          by.y = 'f_idx',
          sort = FALSE,
          allow.cartesian = TRUE
        )
        psi_uncond_relevant <- psi_uncond[!psi_cond, on = .(idx, variable)]
        psi <- rbind(psi_cond, psi_uncond_relevant)
      }
      psi[NA_share == 1, wt := 0]
      cat <- psi[, sum(wt * prob), by = .(c_idx, variable, val)]
      cat <- setDT(cat)[, .SD[which.max.random(V1)], by = .(c_idx, variable)]
      synth_cat <- dcast(cat, c_idx ~ variable, value.var = 'val')[, c_idx := NULL]
    }
    cbind(synth_cnt, synth_cat)
  }

  # The merges in synth_block materialize (#matched leaves x #query variables)
  # rows PER CONDITION -- all at once for the step, three times over via
  # merge/rbind/unique, on every backend alike; at large forest x condition
  # counts this reaches tens of GB. Conditions are independent here
  # (every aggregation groups by c_idx, omega arrives sorted by c_idx, and the
  # per-group RNG order of which.max.random is ascending c_idx either way), so
  # when the estimated join size exceeds block_cap rows, process conditions in
  # blocks that keep each materialization bounded. A single condition cannot be
  # split; its leaves x variables product is the floor of this algorithm.
  # Lower via options(arf.block_rows) for tight-memory runs; see ?arf-options.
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
    rows_na <- dcast(
      rbind(
        data.table(c_idx = 0, variable = params$meta[, variable]),
        cparams$evidence_prepped[c_idx %in% indices_na, ],
        fill = TRUE
      ),
      c_idx ~ variable,
      value.var = "val"
    )[c_idx != 0, ]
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
