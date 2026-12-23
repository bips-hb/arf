# Changelog

## arf (development version)

- Add mirai/mori parallel backend as an alternative to
  foreach/doParallel ([\#62](https://github.com/bips-hb/arf/issues/62))
  - Shares large read-only inputs (training data, forest, learned
    parameters) across workers via mori, lowering memory use in
    [`adversarial_rf()`](https://bips-hb.github.io/arf/dev/reference/adversarial_rf.md),
    [`forde()`](https://bips-hb.github.io/arf/dev/reference/forde.md),
    [`forge()`](https://bips-hb.github.io/arf/dev/reference/forge.md),
    [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md),
    and [`lik()`](https://bips-hb.github.io/arf/dev/reference/lik.md)
  - Enable with active mirai daemons or `options(arf.backend)`, see
    `?arf-options`
  - Parallel calls now report the backend in use once per session,
    including when `parallel = TRUE` finds no backend and runs
    sequentially; silence with `options(arf.verbose = FALSE)`
- Reduce peak memory of
  [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md) by
  processing conditions in bounded blocks: 3 to 8x lower than arf 0.2.5
  in our benchmarks, at equal or up to 15% lower run time (tune via
  `options(arf.block_rows)`, see `?arf-options`)
- Speed up unconditional
  [`forge()`](https://bips-hb.github.io/arf/dev/reference/forge.md) and
  reduce its memory use: it now draws each variable’s column directly
  instead of building and reshaping a long table of all draws and
  variables. With categorical features it runs about 4x faster, and
  memory drops about 3x in our benchmarks. Draws for a given seed differ
  from earlier versions.
- Speed up conditional
  [`forge()`](https://bips-hb.github.io/arf/dev/reference/forge.md) and
  [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md) and
  reduce their memory use: conditioning now computes only leaf weights,
  from the log likelihood of the evidence per leaf, and the narrowed
  leaf parameters only for the leaves a caller uses. On a 50-tree forest
  with 100 evidence rows, both run 3 to 4x faster than before. With 500
  evidence rows they run 5 to 6x faster, and peak memory drops from 8.5
  GB to 2 GB.
- Speed up [`lik()`](https://bips-hb.github.io/arf/dev/reference/lik.md)
  for partial queries, or without `arf`, and stop its memory use from
  growing with leaves times query rows. Each row is now checked against
  all leaves in C instead of joining every leaf, row and variable in one
  table
- Reduce memory and dispatch overhead in
  [`forde()`](https://bips-hb.github.io/arf/dev/reference/forde.md)
  (fused per-tree parameter pass, per-tree coverage) and
  [`lik()`](https://bips-hb.github.io/arf/dev/reference/lik.md)
  (per-batch reduction).
  [`forde()`](https://bips-hb.github.io/arf/dev/reference/forde.md) runs
  about 5 to 15% faster than in arf 0.2.5
- Fix [`forge()`](https://bips-hb.github.io/arf/dev/reference/forge.md)
  and [`lik()`](https://bips-hb.github.io/arf/dev/reference/lik.md)
  failing under non-forking `foreach` adapters (`doParallel` PSOCK
  clusters, `doFuture` multisession) with “object not found” errors:
  parallel worker bodies now take all inputs as explicit arguments
  ([\#62](https://github.com/bips-hb/arf/issues/62))
- Fix [`forge()`](https://bips-hb.github.io/arf/dev/reference/forge.md)
  and [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md)
  returning wrong values for evidence rows that match no leaf: if any
  such row had several values for a variable (`"a|b"`, `"!a"`), all of
  them were filled with counts instead of their evidence. Variables with
  several values are now `NA` there (or sampled with
  `nomatch = "force"`). Numeric columns also no longer turn into
  character, or lose their decimals for integer variables, when the
  evidence mixes types
- Fix within-row “or” evidence (`"a|b"`, `"<5|>7"`) not being split when
  the same evidence column contains an `NA`
- Fix [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md)
  failing with “dt passed to setcolorder has no names” when `evidence`
  covers every variable and `query` is left at its default: it now
  estimates all variables
- Fix [`darf()`](https://bips-hb.github.io/arf/dev/reference/darf.md),
  [`rarf()`](https://bips-hb.github.io/arf/dev/reference/rarf.md) and
  [`earf()`](https://bips-hb.github.io/arf/dev/reference/earf.md)
  ignoring a pre-trained `arf` or `params` passed via `...`: they
  retrained and recomputed anyway, then failed with “formal argument
  ‘params’ matched by multiple actual arguments”
- Fix a crash when arf runs with `parallel = TRUE` inside a forked
  worker (`future::plan(multicore)`,
  [`mclapply()`](https://rdrr.io/r/parallel/mclapply.html), fork-based
  `doParallel`) while mirai daemons exist in the parent process: the
  child inherited the daemon connection and used it, which aborts the
  process since mirai is not fork-safe. Forked children now ignore the
  parent’s daemons and use the `foreach` path; forcing
  `options(arf.backend = "mirai")` there errors with an explanation
- New argument `match_moments` for
  [`forde()`](https://bips-hb.github.io/arf/dev/reference/forde.md):
  with `TRUE`, truncated normal leaf parameters are chosen such that the
  truncated distribution has the mean and variance of the data in the
  leaf. By default, they are the mean and standard deviation of the
  leaf’s data, and truncation then shifts the mean and shrinks the
  variance. Matching mostly helps for skewed or bounded features with
  finite bounds, and can hurt for approximately Gaussian data with many
  features, so it is off by default.
- [`forge()`](https://bips-hb.github.io/arf/dev/reference/forge.md)
  draws truncated normal values with its own log-scale inverse-CDF
  sampler, which stays exact far in the tails. truncnorm moves from
  Imports to Suggests. Draws for a given seed differ from earlier
  versions. The sampler and the truncated normal densities used by
  [`lik()`](https://bips-hb.github.io/arf/dev/reference/lik.md),
  [`forge()`](https://bips-hb.github.io/arf/dev/reference/forge.md) and
  [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md) are
  implemented in C, so arf now needs compilation and R \>= 4.1.0.
- Fix [`forge()`](https://bips-hb.github.io/arf/dev/reference/forge.md)
  and [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md)
  dropping leaves, or reporting impossible evidence, when evidence lies
  far in a leaf’s tail: conditional leaf weights are now computed on the
  log scale. As in
  [`lik()`](https://bips-hb.github.io/arf/dev/reference/lik.md),
  evidence far outside the data under unbounded edge leaves
  (`finite_bounds = "no"`) is now a valid condition and samples from
  those leaves, where it used to warn about zero likelihood.
- Fix [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md)
  returning means outside interval evidence on the queried variable
  (e.g. below 7 for `Sepal.Length = ">7"`): leaves narrowed by the
  evidence now use the truncated mean of their narrowed range
- Fix [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md)
  returning 0 for every continuous variable with
  `forde(family = "unif")`
- Fix [`lik()`](https://bips-hb.github.io/arf/dev/reference/lik.md)
  returning `Inf` or `-Inf` for queries with many variables, even with
  `log = TRUE` ([\#74](https://github.com/bips-hb/arf/issues/74)).
  Likelihoods are now computed on the log scale throughout, and
  truncated normal densities stay exact far in the tails, where
  [`truncnorm::dtruncnorm()`](https://rdrr.io/pkg/truncnorm/man/dtruncnorm.html)
  falls back to a uniform density. Rows outside every leaf’s finite
  support still get `-Inf`, but rows far out under unbounded edge leaves
  (`finite_bounds = "no"`) now get their exact, very negative
  log-likelihood.
- Fix [`lik()`](https://bips-hb.github.io/arf/dev/reference/lik.md)
  overestimating likelihoods for mixed (continuous and categorical)
  queries: leaves where one variable block had zero density contributed
  the other block’s density instead of zero, so values were too high and
  batch-dependent, and the `arf` path disagreed with the slower path
  ([\#72](https://github.com/bips-hb/arf/issues/72))
  - Fix [`lik()`](https://bips-hb.github.io/arf/dev/reference/lik.md)
    assigning a repeated factor pattern the likelihood of the preceding
    row rather than of its match
  - Fix [`lik()`](https://bips-hb.github.io/arf/dev/reference/lik.md)
    erroring on purely categorical queries with duplicate rows and no
    `arf` (“column name ‘obs’ is not found”)
- Fix [`lik()`](https://bips-hb.github.io/arf/dev/reference/lik.md) for
  purely categorical queries with several evidence rows: leaves matching
  more than one of them counted their level probabilities repeatedly, so
  values were wrong
- Fix [`forge()`](https://bips-hb.github.io/arf/dev/reference/forge.md)
  and [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md)
  dropping all-NA evidence rows that come last
  (`evidence_row_mode = "separate"`), and erroring when a `stepsize`
  chunk consists only of all-NA rows
- Fix [`forge()`](https://bips-hb.github.io/arf/dev/reference/forge.md)
  and [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md)
  erroring with `evidence_row_mode = "or"`, `nomatch = "na"` and
  evidence that no leaf can satisfy: they now return NA rows
- [`forde()`](https://bips-hb.github.io/arf/dev/reference/forde.md) on a
  single-tree forest no longer selects a parallel backend or reports one

## arf 0.2.5

CRAN release: 2026-09-21

- **Behavior change**: New `mtry` argument for
  [`adversarial_rf()`](https://bips-hb.github.io/arf/dev/reference/adversarial_rf.md)
  with default `max(2, floor(sqrt(p)))` instead of ranger’s
  `floor(sqrt(p))`, which gave `mtry = 1` for fewer than 4 features
  ([\#59](https://github.com/bips-hb/arf/issues/59))
- Export
  [`sample_from_leaves()`](https://bips-hb.github.io/arf/dev/reference/sample_from_leaves.md)
  for intra-leaf marginal sampling
- Avoid fractional recycling of factor column indices in
  [`sample_from_leaves()`](https://bips-hb.github.io/arf/dev/reference/sample_from_leaves.md)
  ([\#63](https://github.com/bips-hb/arf/issues/63))
- Fix `nomatch = "force"` fallback in
  [`forge()`](https://bips-hb.github.io/arf/dev/reference/forge.md) and
  [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md) with
  `evidence_row_mode = "separate"` when evidence rows match no leaf
  (requires `finite_bounds != "no"` in
  [`forde()`](https://bips-hb.github.io/arf/dev/reference/forde.md)):
  errored with `data.table` input, and
  [`expct()`](https://bips-hb.github.io/arf/dev/reference/expct.md)
  silently filled impossible rows with misaligned values and returned
  `NA`-padded evidence columns for valid rows
  ([\#67](https://github.com/bips-hb/arf/issues/67))

## arf 0.2.4

CRAN release: 2025-02-24

- Let verbose=FALSE silence (some) warnings

## arf 0.2.3

- Add impute() function for direct missing data imputation with ARF
- Add one-line functions darf(), earf(), rarf()

## arf 0.2.2

- Faster and vectorized conditional sampling
- Use min.bucket argument from ranger to avoid pruning if possible
- Option to sample NAs in generated data if original data contains NAs
- Stepsize in forge() to reduce memory usage
- Option for local and global finite bounds

## arf 0.2.0

CRAN release: 2024-01-24

- Vectorized adversarial resampling
- Speed boost for compiling into a probabilistic circuit
- Conditional densities and sampling
- Bayesian solution for invariant continuous data within leaf nodes
- New function for computing (conditional) expectations
- Options for missing data

## arf 0.1.3

CRAN release: 2023-02-06

- Speed boost for the adversarial resampling step
- Early stopping option for adversarial training
- alpha parameter for regularizing multinomial distributions in forde
- Unified treatment of colnames with internal semantics (y, obs, tree,
  leaf)
