# Compute conditional circuit parameters

Compute conditional circuit parameters

## Usage

``` r
cforde(
  params,
  evidence,
  row_mode = c("separate", "or"),
  nomatch = c("force", "na"),
  verbose = TRUE,
  stepsize = 0,
  parallel = TRUE
)
```

## Arguments

- params:

  Circuit parameters learned via
  [`forde`](https://bips-hb.github.io/arf/dev/reference/forde.md).

- evidence:

  Data frame of conditioning event(s).

- row_mode:

  Interpretation of rows in multi-row conditions.

- nomatch:

  What to do if no leaf matches a condition in `evidence`? Options are
  to force sampling from a random leaf (`"force"`) or return `NA`
  (`"na"`). The default is `"force"`.

- verbose:

  Show warnings, e.g. when no leaf matches a condition?

- stepsize:

  Stepsize defining number of condition rows handled in one for each
  step.

- parallel:

  Compute in parallel? Requires a registered `foreach` backend
  (`doParallel`, `doFuture`) or active `mirai` daemons. See
  [`arf-options`](https://bips-hb.github.io/arf/dev/reference/arf-options.md).

## Value

List with conditions (`evidence_input`), prepared conditions
(`evidence_prepped`) and the leaves matching each condition with their
weights (`forest`). Conditional leaf parameters for selected leaves come
from `arf_cond_leaf_params()`.
