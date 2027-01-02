# Distribution-based covariate assessment with the Wasserstein distance

Implements the method of Simon, Hulot and von Fabeck (2026). For each
run and each covariate, the empirical Bayes estimates of one ETA (read
from the `.phi` file) are split into two groups of subjects and compared
with the 1-Wasserstein distance `W` and a permutation test, together
with a Welch t-test for reference. A covariate that the model accounts
for leaves no residual distributional signal in the ETA: comparing a
base and a final model shows whether the signal has been removed. A
Wasserstein-based R2 (`R2W`) compares the distance of each run's ETA
distribution to 0 with the one of a reference run.

## Usage

``` r
nm_wasserstein(
  runs,
  covariates,
  eta = "CL",
  data = NULL,
  ref = 1,
  n_perm = 10000L,
  seed = 2025L,
  max_levels = 5L,
  continuous = c("extremes", "pairwise"),
  max_shrink_diff = 10,
  draws = FALSE,
  sims = NULL
)

# S3 method for class 'nm_wasserstein'
print(x, ...)
```

## Arguments

- runs:

  Character vector of run directories (`.reg`, `.nm7` or any directory
  holding the `.phi` file) or run path prefixes. Names, if any, are used
  as labels; otherwise the run names are used.

- covariates:

  Character vector of covariate columns of the data set.

- eta:

  The ETA to analyse: a PK parameter name (e.g. `"CL"`, identified from
  the control stream with
  [`nm_identify_parameters()`](https://nskoch.github.io/nmpilot/reference/nm_identify_parameters.md)),
  `"ETA(n)"` or an integer index.

- data:

  Covariate data: a data.frame or the path of a CSV file with an `ID`
  column (one row per subject is kept, the first one). If `NULL`
  (default), the data set named in `$DATA` of the first run's control
  stream is read.

- ref:

  Reference run for `R2W`: index or label (default 1).

- n_perm:

  Number of permutations (default 10000).

- seed:

  Random seed for the permutation tests (default 2025). Each test uses
  `seed + k`, so results are reproducible and independent of the order
  of the other tests. The user's random state is restored.

- max_levels:

  A numeric covariate with at most this many distinct values is treated
  as categorical (default 5).

- continuous:

  How continuous covariates are split into quartiles (defined once on
  the subjects of the covariate data): `"extremes"` (default) compares
  the highest quartile Q4 with the lowest Q1; `"pairwise"` compares
  every pair of quartiles (6 comparisons), as in the pairwise analysis
  of the original article. Adjusted p-values (`p_W_adj`, `p_t_adj`) use
  the Bonferroni correction over the comparisons of the same covariate
  within a run.

- max_shrink_diff:

  Largest difference of eta-shrinkage between two compared groups, in
  percentage points (default 10); above it, a warning is given. See the
  section on unequal shrinkage. `Inf` turns it off.

- draws:

  If `TRUE`, `W` is tested on the random draws of the ETA that NONMEM
  wrote in the `.ets` file of each run, instead of the estimated ETA
  (default `FALSE`). Categorical covariates only. See the section on the
  correction by draws and
  [`nm_eta_draws_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_eta_draws_ctl.md).

- sims:

  `TRUE`, or the directories of the runs of
  [`nm_wasserstein_sim_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein_sim_ctl.md):
  `W` is compared with its values in data sets simulated by the base
  model, instead of permutations (default `NULL`: no). With `TRUE`, the
  runs `<run>_wsim*` beside each run are used. Categorical covariates
  only. See the section on the test by simulation.

- x:

  An `nm_wasserstein` object.

- ...:

  Ignored.

## Value

An object of class `nm_wasserstein`, a list with:

- `tests`:

  one row per run x covariate comparison: `run`, `covariate`, `type`,
  `comparison`, `n_1`, `n_0`, `W`, `p_W`, `t_stat`, `p_t`, and the
  Bonferroni-adjusted `p_W_adj` and `p_t_adj` (equal to `p_W` and `p_t`
  when a covariate gives a single comparison), then the eta-shrinkage of
  each group in percent, `shrink_1` and `shrink_0` (`NA` without `ETC`
  in the `.phi` file or without `.ext`).

- `global`:

  one row per run x covariate with at least three groups (quartiles with
  `continuous = "pairwise"`, categorical covariate with three levels or
  more), otherwise `NULL`: `run`, `covariate`, `n_groups`, `n`, `W_sum`
  (sum of `W` over all the pairs of groups), `p_W_global` (a single
  permutation test of this sum, which needs no Bonferroni correction),
  and the lowest and highest eta-shrinkage of the groups, `shrink_min`
  and `shrink_max`. With `draws = TRUE`, `W`, `p_W`, `W_sum` and
  `p_W_global` come from the draws; the t-test, the shrinkage and `r2w`
  always come from the estimated ETA. With `sims`, `W` and `W_sum` come
  from the standardized ETA and the p-values from the simulated data
  sets.

- `sims`:

  with `sims`, the `W` of each simulated data set: `run`, `covariate`,
  `comparison` (`"global"` for `W_sum`), `data_set`, `W`; otherwise
  `NULL`.

- `r2w`:

  one row per run: `run`, `eta`, `n`, `W_to_zero`, `R2W`
  (`1 - W_to_zero / W_to_zero[ref]`), `omega` and `shrinkage_pct`
  (eta-shrinkage `1 - sd(EBE)/sqrt(omega)`, when the `.ext` is found). A
  large difference in shrinkage between runs can make the ETA
  distribution narrower without any real gain.

- `data`:

  the EBE (or the draws, or the standardized ETA) merged with the
  comparison groups (long format), used by
  [`plot.nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/plot.nm_wasserstein.md).

- `settings`:

  the arguments used.

## Unequal shrinkage between groups

The test compares the distributions of the *estimated* ETA. Shrinkage
narrows them, so two groups with the same true ETA but a different
amount of information per subject (for instance rich and sparse
sampling) have different distributions of estimates, and the test
rejects although the covariate has no effect. The shrinkage of each
group is therefore given (`shrink_1`, `shrink_0`), computed from the
conditional variances of the `.phi` file (`ETC`) as
`1 - sqrt(1 - mean(ETC)/OMEGA)`, on the scale of the usual
eta-shrinkage. The default limit of 10 points comes from simulations
(one compartment, oral dose, 30 % IIV, 25 or 75 subjects per group): the
false positive rate of the test was 5 to 8 % for a difference of 6
points and 9 to 20 % for 12 points; it already reached 14 % for 8 points
with 75 subjects per group, so the absence of a warning is not a
guarantee. With few subjects per quartile and sparse sampling, the limit
can also be exceeded by chance. A warning calls for caution; it does not
correct the p-value.

## Correction by draws (`draws = TRUE`)

For groups of subjects (sex, study, centre...) whose sampling differs,
the test can be done on random draws of the ETA from the conditional
distribution of each subject, instead of the estimated ETA. A subject
with little information gets dispersed draws, so that the groups have
comparable distributions when the covariate has no effect (Lavielle and
Ribba, 2016). NONMEM makes the draws: write the control stream with
[`nm_eta_draws_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_eta_draws_ctl.md),
run it with
[`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md), and
give that run to `nm_wasserstein()`. `W` is then the mean of the
distances of the draws, and the subjects are permuted with all their
draws.

In simulations without covariate effect (one compartment, oral dose, two
groups, 50 or 150 subjects, 1000 data sets per situation, NONMEM 7.6),
the false positive rate was 42 to 100 % with the estimated ETA and 0.4
to 2.9 % with the draws, for a level of 5 %. With three groups of 50
subjects (rich, medium and sparse sampling, 500 data sets, NONMEM 7.6),
it was 99.8 % and 2.4 % (global test). In further simulations without
NONMEM, it was 0.7 to 4.5 % with three or four groups, and 0 to 3.8 %
with two groups of unequal sizes (80/20 %), rich and sparse.

The test on draws is not valid at the 5 % level when the smaller group
has the richer sampling: with 30 subjects with rich sampling and 120
with medium sampling (1000 data sets, NONMEM 7.6), the false positive
rate was 9.2 % (95 % confidence interval 7.6 to 11.2 %). A warning is
given when the smaller of two groups (less than a third of their
subjects) has the lower shrinkage, by more than `max_shrink_diff`
points. In that case, require p \< 0.01: 3.7 % of the data sets without
effect were below this limit.

The draws cannot restore information that the data do not hold: with
very sparse sampling in one group, the test has little power.

The correction is limited to categorical covariates. For a continuous
covariate, a quadratic or spline regression of the estimated ETA on the
covariate kept its level with unequal sampling in the same simulations,
with a power at least close to that of the corrected test.

## Test by simulation (`sims`)

Part of the false positives comes from the estimation method: FOCE-I is
slightly biased with few samples per subject, and groups with different
sampling then differ without any covariate effect. The test by
simulation compares the study with data sets simulated by the base
model, with the same subjects and sampling times, and estimated in the
same way: the shrinkage and the bias are the same on both sides. Write
the control streams with
[`nm_wasserstein_sim_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein_sim_ctl.md),
run them with
[`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md), then
call `nm_wasserstein()` on the base run with `sims = TRUE`.

`W` is computed on the standardized ETA, `ETA / sqrt(OMEGA - ETC)`,
whose expected standard deviation is 1 for every subject; it is thus in
standard deviations and cannot be compared with the `W` of the other
tests.

The false positive rate was measured with NONMEM 7.6 (FOCE-I, one
compartment, 150 subjects, no covariate effect, 1000 data sets per
situation) for a level of 5 %: 5.5 % (95 % CI 3.6 to 7.9) with three
groups of 50 (rich, medium and sparse sampling), and 6.7 % (4.6 to 9.2)
with 30 subjects with rich and 120 with medium sampling, where the test
on draws gave 9.2 %. In these measures, each data set was simulated once
and the threshold was taken over all of them, instead of `n_sim`
simulations per data set. Other models and smaller studies were not
checked.

In simulations without NONMEM (same model, two to four groups), the rate
was 3.8 to 6.8 %. Compared with the test on draws, the power was higher
for a doubled standard deviation (40 and 26 %) and for an effect in a
sparsely sampled group (50 and 19 %), but lower for a 30 % higher
clearance in a small group with rich sampling (37 %, and 74 % for the
test on draws at p \< 0.01).

The test assumes that the base model is right apart from the covariate:
check it first (goodness of fit, VPC).

## References

Simon N, Hulot JS, von Fabeck K. Distribution-based covariate assessment
using Wasserstein distance in population pharmacokinetic models. *Front
Pharmacol.* 2026;17:1804989.
[doi:10.3389/fphar.2026.1804989](https://doi.org/10.3389/fphar.2026.1804989)

Lavielle M, Ribba B. Enhanced method for diagnosing pharmacometric
models: random sampling from conditional distributions. *Pharm Res.*
2016;33:2979-2988.
[doi:10.1007/s11095-016-2020-3](https://doi.org/10.1007/s11095-016-2020-3)

## See also

[`nm_eta_draws_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_eta_draws_ctl.md),
[`nm_wasserstein_sim_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein_sim_ctl.md),
[`nm_identify_parameters()`](https://nskoch.github.io/nmpilot/reference/nm_identify_parameters.md),
[`nm_compare()`](https://nskoch.github.io/nmpilot/reference/nm_compare.md)

## Examples

``` r
if (FALSE) { # \dontrun{
w <- nm_wasserstein(
  runs       = c(BASE = "C:/nm76g64/run/mtx/base.reg",
                 FINAL = "C:/nm76g64/run/mtx/final.reg"),
  covariates = c("CLCR", "CT01"),
  eta        = "CL"
)
w                      # tests and R2W
plot(w)                # ECDF of the ETA by group, per run and covariate
plot(w, type = "r2w")  # Wasserstein-based R2

# All pairs of CLCR quartiles, with Bonferroni-adjusted p-values
wp <- nm_wasserstein(c(BASE = "base.reg", FINAL = "final.reg"),
                     covariates = "CLCR", eta = "CL", continuous = "pairwise")
wp$tests

# Two studies with different sampling: test on draws made by NONMEM
ctl <- nm_eta_draws_ctl("C:/study/base.reg")      # writes base_ets.ctl
nm_run(basename(ctl), nmfe_path = "C:/nm760/run/nmfe76.bat", analysis_dir = "C:/study")
nm_wasserstein("C:/study/base_ets.reg", covariates = "STUDY", draws = TRUE)

# The same comparison, tested by simulation of the base model (99 data sets)
ctl <- nm_wasserstein_sim_ctl("C:/study/base.reg", n_sim = 99, n_files = 6)
nm_run(basename(ctl), nmfe_path = "C:/nm760/run/nmfe76.bat",
       analysis_dir = "C:/study", n_cores = 6)
nm_wasserstein("C:/study/base.reg", covariates = "STUDY", sims = TRUE)
} # }
```
