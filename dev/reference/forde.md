# Forests for Density Estimation

Uses a pre-trained ARF model to estimate leaf and distribution
parameters.

## Usage

``` r
forde(
  arf,
  x,
  oob = FALSE,
  family = "truncnorm",
  finite_bounds = c("no", "local", "global"),
  alpha = 0,
  epsilon = 0,
  parallel = TRUE,
  match_moments = FALSE
)
```

## Arguments

- arf:

  Pre-trained
  [`adversarial_rf`](https://bips-hb.github.io/arf/dev/reference/adversarial_rf.md).
  Alternatively, any object of class `ranger`.

- x:

  Training data for estimating parameters.

- oob:

  Only use out-of-bag samples for parameter estimation? If `TRUE`, `x`
  must be the same dataset used to train `arf`. Set to `"inbag"` to only
  use in-bag samples. Default is `FALSE`, i.e. use all observations.

- family:

  Distribution to use for density estimation of continuous features.
  Current options include truncated normal (the default
  `family = "truncnorm"`) and uniform (`family = "unif"`). See Details.

- finite_bounds:

  Impose finite bounds on all continuous variables? If `"local"`,
  infinite bounds are set to empirical extrema within leaves. If
  `"global"`, infinite bounds are set to global empirical extrema. if
  `"no"` (the default), infinite bounds are left unchanged.

- alpha:

  Optional pseudocount for Laplace smoothing of categorical features.
  This avoids zero-mass points when test data fall outside the support
  of training data. Effectively parameterizes a flat Dirichlet prior on
  multinomial likelihoods.

- epsilon:

  Optional slack parameter on empirical bounds when
  `finite_bounds != "no"`. This avoids zero-density points when test
  data fall outside the support of training data. The gap between lower
  and upper bounds is expanded by a factor of `1 + epsilon`.

- parallel:

  Compute in parallel? Requires a registered `foreach` backend
  (`doParallel`, `doFuture`) or active `mirai` daemons. See
  [`arf-options`](https://bips-hb.github.io/arf/dev/reference/arf-options.md).

- match_moments:

  Choose the truncated normal parameters such that the truncated
  distribution has the mean and variance of the data in the leaf? If
  `FALSE` (the default), the leaf's mean and standard deviation are used
  as location and scale of the normal distribution before truncation.
  Only applies to `family = "truncnorm"`. See Details.

## Value

A `list` with 5 elements: (1) parameters for continuous data; (2)
parameters for discrete data; (3) leaf indices and coverage; (4)
metadata on variables; and (5) the data input class. This list is used
for estimating likelihoods with
[`lik`](https://bips-hb.github.io/arf/dev/reference/lik.md) and
generating data with
[`forge`](https://bips-hb.github.io/arf/dev/reference/forge.md).

## Details

`forde` extracts leaf parameters from a pretrained forest and learns
distribution parameters for data within each leaf. The former includes
coverage (proportion of data falling into the leaf) and split criteria.
The latter includes proportions for categorical features and
mean/variance for continuous features. The result is a probabilistic
circuit, stored as a `data.table`, which can be used for various
downstream inference tasks.

Currently, `forde` only provides support for a limited number of
distributional families: truncated normal or uniform for continuous
data, and multinomial for discrete data.

With `family = "truncnorm"`, `forde` by default plugs the mean and
standard deviation of the data in a leaf into a normal distribution,
which is then truncated to the leaf's bounds. Truncation pulls the mean
towards the center of the leaf and reduces the variance, so the leaf's
distribution does not have the moments of its data. With
`match_moments = TRUE`, location and scale are chosen such that it does.
If the data vary more than any truncated normal on the leaf can, only
the mean is matched. This mostly helps for skewed or bounded features in
combination with finite bounds, where means of synthetic data get closer
to those of the original data. It can reduce the fit for approximately
Gaussian data with many features. `mu` and `sigma` in the output then
are only parameters of the untruncated normal and can lie far outside
the leaf, and the additional column `leaf_mean` holds the mean of the
data in the leaf.

Though `forde` was designed to take an adversarial random forest as
input, the function's first argument can in principle be any object of
class `ranger`. This allows users to test performance with alternative
pipelines (e.g., with supervised forest input). There is also no
requirement that `x` be the data used to fit `arf`, unless `oob = TRUE`.
In fact, using another dataset here may protect against overfitting.
This connects with Wager & Athey's (2018) notion of "honest trees".

## References

Watson, D., Blesch, K., Kapar, J., & Wright, M. (2023). Adversarial
random forests for density estimation and generative modeling. In
*Proceedings of the 26th International Conference on Artificial
Intelligence and Statistics*, pp. 5357-5375.

Wager, S. & Athey, S. (2018). Estimation and inference of heterogeneous
treatment effects using random forests. *J. Am. Stat. Assoc.*,
*113*(523): 1228-1242.

## See also

[`arf`](https://bips-hb.github.io/arf/dev/reference/arf-package.md),
[`adversarial_rf`](https://bips-hb.github.io/arf/dev/reference/adversarial_rf.md),
[`forge`](https://bips-hb.github.io/arf/dev/reference/forge.md),
[`expct`](https://bips-hb.github.io/arf/dev/reference/expct.md),
[`lik`](https://bips-hb.github.io/arf/dev/reference/lik.md)

## Examples

``` r
# Train ARF and estimate leaf parameters
arf <- adversarial_rf(iris)
#> Iteration: 0, Accuracy: 81.54%
#> Iteration: 1, Accuracy: 42.03%
psi <- forde(arf, iris)

# Generate 100 synthetic samples from the iris dataset
x_synth <- forge(psi, n_synth = 100)

# Condition on Species = "setosa" and Sepal.Length > 6
evi <- data.frame(Species = "setosa",
                  Sepal.Length = "(6, Inf)")
x_synth <- forge(psi, n_synth = 100, evidence = evi)

# Estimate average log-likelihood
ll <- lik(psi, iris, arf = arf, log = TRUE)
mean(ll)
#> [1] -0.5582779

# Expectation of Sepal.Length for class setosa
evi <- data.frame(Species = "setosa")
expct(psi, query = "Sepal.Length", evidence = evi)
#>   Sepal.Length
#> 1     5.013482

if (FALSE) { # \dontrun{
# Parallelization with doParallel
doParallel::registerDoParallel(cores = 4)

# ... or with doFuture
doFuture::registerDoFuture()
future::plan("multisession", workers = 4)

# ... or with mirai (shares large read-only inputs across workers via mori)
mirai::daemons(4)
} # }

```
