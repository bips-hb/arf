#' Likelihood Estimation
#'
#' Compute the likelihood of input data, optionally conditioned on some event(s).
#'
#' @param params Circuit parameters learned via \code{\link{forde}}.
#' @param query Data frame of samples, optionally comprising just a subset of
#'   training features. Likelihoods will be computed for each sample. Missing
#'   features will be marginalized out. See Details.
#' @param evidence Optional set of conditioning events. This can take one of
#'   three forms: (1) a partial sample, i.e. a single row of data with some but
#'   not all columns; (2) a data frame of conditioning events, which allows for
#'   inequalities; or (3) a posterior distribution over leaves. See Details.
#' @param arf Pre-trained \code{\link{adversarial_rf}} or other object of class
#'   \code{ranger}. This is not required but speeds up computation considerably
#'   for total evidence queries. (Ignored for partial evidence queries, which
#'   check every leaf for each sample.)
#' @param oob Only use out-of-bag leaves for likelihood estimation? If
#'   \code{TRUE}, \code{x} must be the same dataset used to train \code{arf}.
#'   Only applicable for total evidence queries.
#' @param log Return likelihoods on log scale? Recommended to prevent underflow.
#' @param batch Batch size. The default computes densities for all queries in
#'   one round. Splitting into batches lowers peak memory with large samples or
#'   many trees, and is what \code{parallel} distributes across workers. This
#'   has no impact on results.
#' @param parallel Compute in parallel? Batches are processed in parallel, so
#'   this only takes effect when \code{batch} is smaller than
#'   \code{nrow(query)}. Requires a registered \code{foreach} backend
#'   (\code{doParallel}, \code{doFuture}) or active \code{mirai} daemons.
#'   See \code{\link{arf-options}}.
#'
#'
#' @details
#' This function computes the likelihood of input data, optionally conditioned
#' on some event(s). Queries may be partial, i.e. covering some but not all
#' features, in which case excluded variables will be marginalized out.
#'
#' There are three methods for (optionally) encoding conditioning events via the
#' \code{evidence} argument. The first is to provide a partial sample, where
#' some but not all columns from the training data are present. The second is to
#' provide a data frame with three columns: \code{variable}, \code{relation},
#' and \code{value}. This supports inequalities via \code{relation}.
#' Alternatively, users may directly input a pre-calculated posterior
#' distribution over leaves, with columns \code{f_idx} and \code{wt}. This may
#' be preferable for complex constraints. See Examples.
#'
#'
#' @return
#' A vector of likelihoods, optionally on the log scale.
#'
#'
#' @references
#' Watson, D., Blesch, K., Kapar, J., & Wright, M. (2023). Adversarial random
#' forests for density estimation and generative modeling. In \emph{Proceedings
#' of the 26th International Conference on Artificial Intelligence and
#' Statistics}, pp. 5357-5375.
#'
#'
#' @examples
#' # Train ARF and estimate leaf parameters
#' arf <- adversarial_rf(iris)
#' psi <- forde(arf, iris)
#'
#' # Estimate average log-likelihood
#' ll <- lik(psi, iris, arf = arf, log = TRUE)
#' mean(ll)
#'
#' # Identical but slower
#' ll <- lik(psi, iris, log = TRUE)
#' mean(ll)
#'
#' # Partial evidence query
#' lik(psi, query = iris[1, 1:3])
#'
#' # Condition on Species = "setosa"
#' evi <- data.frame(Species = "setosa")
#' lik(psi, query = iris[1, 1:3], evidence = evi)
#'
#' # Condition on Species = "setosa" and Petal.Width > 0.3
#' evi <- data.frame(Species = "setosa",
#'                   Petal.Width = ">0.3")
#' lik(psi, query = iris[1, 1:3], evidence = evi)
#'
#' \dontrun{
#' # Parallelization with doParallel
#' doParallel::registerDoParallel(cores = 4)
#'
#' # ... or with doFuture
#' doFuture::registerDoFuture()
#' future::plan("multisession", workers = 4)
#'
#' # ... or with mirai (shares large read-only inputs across workers via mori)
#' mirai::daemons(4)
#' }
#'
#' @seealso
#' \code{\link{arf}}, \code{\link{adversarial_rf}}, \code{\link{forde}}, \code{\link{forge}}, \code{\link{expct}}
#'
#'
#' @export
#' @import ranger
#' @import data.table
#' @importFrom stats predict
#' @importFrom foreach foreach %do% %dopar%
#'

lik <- function(
  params,
  query,
  evidence = NULL,
  arf = NULL,
  oob = FALSE,
  log = TRUE,
  batch = NULL,
  parallel = TRUE
) {
  # To avoid data.table check issues
  tree <- cvg <- leaf <- variable <- mu <- sigma <- value <- obs <- prob <-
    V1 <- relation <- f_idx <- wt <- val <- family <- fold <- f_idx_uncond <- lognorm <-
      min <- max <- . <- NULL

  # Check query
  x <- as.data.frame(query)
  colnames_x <- colnames(x)
  n <- nrow(x)
  d <- ncol(x)
  if (d == params$meta[, .N] & is.null(arf)) {
    warning('For total evidence queries, it is faster to include the ', 'pre-trained arf.')
  }
  if (!all(colnames(x) %in% params$meta$variable)) {
    err <- setdiff(colnames(x), params$meta$variable)
    stop('Unrecognized feature(s) among colnames: ', err)
  }
  x <- suppressWarnings(prep_x(x))
  factor_cols <- sapply(x, is.factor)
  pure <- all(factor_cols) | !any(factor_cols) # worker arg (was computed inside lik_fn)

  # Prep evidence
  conj <- !is.null(evidence) && !(ncol(evidence) == 2 && all(c("f_idx", "wt") %in% colnames(evidence)))

  # Check ARF
  preds <- NULL # set below iff arf-based leaf assignment is used
  if (d == params$meta[, .N] & !is.null(arf)) {
    num_trees <- arf$num.trees
    preds <- stats::predict(arf, x, type = 'terminalNodes')$predictions + 1L
    preds <- data.table(
      'tree' = rep(seq_len(num_trees), each = n),
      'leaf' = as.vector(preds),
      'obs' = rep(seq_len(n), times = num_trees)
    )
    if (isTRUE(oob)) {
      preds <- stats::na.omit(preds)
    }
    preds <- merge(preds, params$forest[, .(tree, leaf, f_idx)], by = c('tree', 'leaf'), sort = FALSE)
    setnames(x, params$meta$variable)
  } else {
    arf <- NULL
    setnames(x, colnames_x)
  }

  # PMF over leaves
  if (is.null(evidence)) {
    num_trees <- params$forest[, max(tree)]
    omega <- params$forest[, .(f_idx, cvg)]
    omega[, wt := cvg / num_trees]
    omega[, cvg := NULL]
  } else if (isTRUE(conj)) {
    omega <- cforde(params, evidence, "or")$forest[, .(f_idx = f_idx_uncond, wt = cvg)]
  } else {
    omega <- evidence
  }
  omega <- omega[wt > 0]
  leaves <- omega[, f_idx]

  # Once per call rather than per fold: only leaves with weight (and, with an
  # arf, only those the query reaches), and for truncnorm the per-leaf
  # normalizer. The subset is a copy, so := leaves the caller's params alone.
  if (is.null(preds)) {
    leaf_tab <- arf_lik_leaves(params, omega, names(x)[!factor_cols], names(x)[factor_cols])
  } else if (!all(factor_cols)) {
    used <- intersect(leaves, preds$f_idx)
    params$cnt <- params$cnt[f_idx %in% used]
    if (params$meta[class == 'numeric', unique(family)] == 'truncnorm') {
      params$cnt[, lognorm := arf_log_truncnorm_const(min, max, mu, sigma)]
    }
  }

  # Optional batching
  if (is.null(batch)) {
    batch <- n
  }
  k <- round(n / batch)
  if (k < 1) {
    k <- 1L
  }
  batch_idx <- suppressWarnings(split(seq_len(n), seq_len(k)))

  # Per-fold work lives in lik_workers.R: arf_lik_fold() when the arf gives each
  # obs its leaves, else arf_lik_fold_rows(), which checks every leaf. The
  # closure adapts them to foreach.
  if (is.null(preds)) {
    worker <- arf_lik_fold_rows
    args <- list(leaf_tab = leaf_tab, x = x, batch_idx = batch_idx)
  } else {
    worker <- arf_lik_fold
    args <- list(
      params = params,
      x = x,
      factor_cols = factor_cols,
      leaves = leaves,
      omega = omega,
      preds = preds,
      batch_idx = batch_idx,
      pure = pure
    )
  }
  lik_fn <- function(fold) do.call(worker, c(list(fold), args))
  # Parallelism is across folds: a single fold is inherently serial. mirai only
  # for k > 1.
  use_mirai <- FALSE
  if (k > 1) {
    backend <- arf_select_backend(parallel)
    use_mirai <- identical(backend, "mirai")
  }
  if (use_mirai) {
    arf_load_on_daemons() # daemons need arf (worker uses bare data.table verbs)
    shared <- setdiff(names(args), c("factor_cols", "pure"))
    args[shared] <- lapply(args[shared], mori::share)
    out <- arf_mirai_tree_map(k, worker, args)
  } else if (isTRUE(parallel) && k > 1) {
    out <- foreach(fold = seq_len(k), .combine = rbind) %dopar% lik_fn(fold)
  } else {
    out <- foreach(fold = seq_len(k), .combine = rbind) %do% lik_fn(fold)
  }

  # Folds return per-obs log-likelihoods, already reduced against omega inside
  # the worker (folds cover disjoint obs); nothing left to aggregate here.

  # Anybody missing?
  zeros <- setdiff(seq_len(n), out[, obs])
  if (length(zeros) > 0L) {
    zero_dt <- data.table(obs = zeros, lik = -Inf)
    out <- rbind(out, zero_dt)
  }

  # Export
  if (!isTRUE(log)) {
    out[, lik := exp(lik)]
  }
  return(out[order(obs), lik])
}
