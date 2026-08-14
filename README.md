# arealinfill

`arealinfill` implements the estimators and two map-based inference procedures
from *Infill Identification and Inference with Spatial Data*.

The package is written for the data format applied spatial researchers commonly
use: one row per region in an [`sf`](https://r-spatial.github.io/sf/) polygon
object. Adjacency is constructed with
[`spdep::poly2nb()`](https://r-spatial.github.io/spdep/reference/poly2nb.html).
The interface follows familiar econometrics conventions: a formula creates a
fitted object, and `summary()`, `coef()`, `vcov()`, `confint()`, and `ai_test()`
provide post-estimation output.

## What the package estimates

Suppose the data contain regional means `y` and `x` and a positive regional
mass such as population or land area. For each region, `ai_fit()` compares its
outcome and treatment with neighboring regions. It forms a local slope and then
averages all local slopes using the supplied masses. The point estimate always
uses all `n` observed regions. It is not OLS on regional levels, and it does not
merge observations for point estimation.

```r
library(arealinfill)

dat <- ai_example_grid(6)
fit <- ai_fit(
  y ~ x,
  data = dat,
  mass = ~ mass,
  adjacency = "rook",
  neighborhood_order = 1,
  neighbor_weights = "equal"
)

coef(fit)
summary(fit)
head(ai_diagnose(fit))
```

For several effects of interest, put their regional means on the right-hand
side. Each local neighborhood must contain enough independent movement to
separate every coefficient that will be reported.

```r
dat_multi <- ai_example_grid(6, multiple = TRUE)
fit_multi <- ai_fit(y ~ x1 + x2, dat_multi, mass = "mass")
coef(fit_multi)
```

The intercept written implicitly in an R formula is not estimated: neighboring
differences remove any common intercept. Variables listed in `controls` enter
only through the partialling-out step described next.

## Controls whose slopes are not identified

Sometimes a variable belongs in the local comparison even though its own slope
is not an estimand. It may be binary and constant across many neighborhoods, or
it may duplicate another control. Put such variables in `controls`, not on the
right-hand side of the main formula:

```r
dat$urban <- as.numeric(
  sf::st_coordinates(sf::st_centroid(sf::st_geometry(dat)))[, 1] > 0.5
)

fit_controlled <- ai_fit(
  y ~ x,                    # estimate and report the effect of x
  controls = ~ urban,       # account for urban; do not estimate its slope
  data = dat,
  mass = ~ mass
)

coef(fit_controlled)        # contains x, not urban
```

Around each region, the package first removes the part of the treatment and
outcome differences explained by the controls. It then estimates the target
effect from the treatment movement that remains. A control may be locally
constant, and controls may be redundant with one another. Their slopes are
neither computed nor reported. Where a control is constant, there is no local
control difference to remove, so including it leaves that neighborhood's
calculation unchanged. Validity there relies on the control's coefficient (and
the resulting omitted spatial contribution) varying smoothly enough for the
paper's local approximation.

The target still has to be separable from the controls. If `urban` moves in
exactly the same way as `x` in a neighborhood, the data there cannot tell which
variable produced the outcome movement. Declaring `urban` a control does not
solve that problem, so the package stops and names the affected region. This is
why `arealinfill` does not print an arbitrary generalized-inverse coefficient.

The choice of effects and controls should be made before looking at results.
The same declaration is carried through every coarsened or one-boundary merged
map. Standard errors, confidence intervals, and p-values are returned only for
the effects listed in the main formula. Their validity additionally requires
the target to retain sufficiently strong residual variation, smooth nuisance
coefficient surfaces, and the assumptions of the chosen inference procedure.

The formula and `controls` may contain only bare numeric columns. For example,
use a released regional mean called `log_income`, not `log(income)` in either
formula. After two regions are merged, a population-weighted average of
`log_income` is observable; the log of the merged mean income is a different
quantity. A binary control becomes its mass-weighted share in a merged region,
so that share must have a meaningful interpretation in the application.

## Procedure 1: m-out-of-n geographic coarsening

`ai_coarsen()` repeatedly selects a shared boundary, erases it, and recomputes
the same estimator after exactly `m` connected unions remain. Regional masses,
treatment means, and outcome means are aggregated from additive totals. The
point estimate remains the original full-`n` estimate.

```r
coarse <- ai_coarsen(
  fit,
  m = 12,
  B = 999,
  rate = "sqrt",
  merge_rule = "uniform",
  seed = 2026
)

summary(coarse)
ai_se(coarse)
confint(coarse)
ai_test(coarse, null = 0)
ai_pvalue(coarse, null = 0)
```

The package computes the paper's *basic* interval, not a percentile interval.
If `T* = r_m (estimate_m* - estimate_n)`, it reports

```text
[ estimate_n - q_(1-alpha/2)(T*) / r_n,
  estimate_n - q_(alpha/2)(T*) / r_n ].
```

With `rate = "sqrt"`, the standard deviation of the coarsened estimates is
multiplied by `sqrt(m / n)`, not by `sqrt(n / m)`.

This procedure is a valid confidence-interval method only when the merge rule
matches a maintained map-making process across resolutions. In particular:

1. the estimator has the same limiting law at the `m` and `n` resolutions;
2. `m` grows but `m / n` tends to zero under the square-root rate;
3. merging a random `n`-region map to `m` regions produces the maintained
   `m`-region map law (projectivity);
4. after enough merges, the coarse map largely forgets accidental details of
   the observed fine map; and
5. merge choices are fixed without using outcomes.

The package cannot establish these institutional and asymptotic assumptions
from one shapefile. When they are not justified externally, the output should
be read as a geographic-coarsening sensitivity analysis rather than an
automatically valid confidence interval.

## Procedure 2: one-boundary merge influences

`ai_influence()` uses one merge at a time for a different purpose. It measures
how much the complete point estimate changes when one selected boundary is
erased. The resulting changes are centered and scaled as local influence
contributions.

```r
influence <- ai_influence(
  fit,
  separation = 1,
  B = 999,          # optional Rademacher sign-flip reference law
  seed = 2026
)

summary(influence, reference = "normal")
vcov(influence)
confint(influence, reference = "normal")
ai_test(influence, null = 0, reference = "simulation")
```

By default, automatically selected boundary sites have disjoint geographic
buffers. This is stronger than merely choosing pairs that do not share an
endpoint: erasing a boundary also changes neighboring local slopes and weights.

The normal standard errors require the estimator error to be an average of many
small local boundary effects, the centered one-merge changes to recover those
effects, no selected site to dominate, and the selected buffers to supply the
relevant conditionally independent map variation. The package reports `L / n`
because a small convenient matching may fail to represent uncertainty generated
elsewhere on the map.

## Contrasts and p-values

Inference with several reported effects is for a prespecified scalar
combination. Named contrasts are matched to the target names from the main
formula; controls cannot be tested because their slopes are not estimated.

```r
coarse_multi <- ai_coarsen(
  fit_multi,
  m = 18,
  B = 999,
  rate = "sqrt",
  seed = 2026
)
ai_test(
  coarse_multi,
  contrast = c(x1 = 1, x2 = -1),
  null = 0,
  alternative = "two.sided"
)
```

Normal merge-influence p-values are the usual normal-tail probabilities. For
coarsening and Rademacher inference, `arealinfill` uses equal-tail empirical
p-values with the `(1 + count) / (B + 1)` finite-simulation correction. These
p-values are package conventions obtained by inverting the paper's confidence
interval logic; the paper states confidence intervals but does not separately
print p-value formulas.

## Data requirements

- `data` must be an `sf` object containing valid `POLYGON` or `MULTIPOLYGON`
  geometries.
- Each row is one observed region, and the regions should form the fixed study
  area without overlapping interiors.
- The theory treats each region as connected. Multi-piece `MULTIPOLYGON` rows
  are accepted for practical data compatibility, but the package warns that
  this condition should be checked.
- `mass` must be strictly positive. Population-weighted means require population
  mass; polygon area is not a substitute.
- Outcome, target, and control columns must be regional means constructed with
  the same mass. Medians, quantiles, and rates without their additive numerators
  and denominators cannot be reconstructed after a merge.
- Controls may be locally rank deficient. After those controls are partialled
  out, the variables whose effects are reported must still have full local
  rank and enough remaining variation. The package never reports an arbitrary
  unidentified slope, silently drops a region, or discards a failed bootstrap
  draw.
- `snap` can help build estimation neighborhoods from numerically imperfect
  boundaries, but a merge is allowed only when the stored polygons share a
  boundary segment of positive length.

## Installation

The GitHub repository should contain the unpacked package directory (including
`DESCRIPTION`, `R/`, `man/`, and `tests/`), not only a zip file. After pushing
that directory, users can install it with, for example:

```r
pak::pak("YOUR-GITHUB-USERNAME/arealinfill")
```

From a local source directory:

```r
install.packages("arealinfill_0.2.0.tar.gz", repos = NULL, type = "source")
```

The source tree also contains `testthat` tests and a GitHub Actions workflow
that runs `R CMD check` on Linux, macOS, and Windows.
