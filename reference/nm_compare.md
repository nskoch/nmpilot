# Compare two NONMEM runs

Paired comparison of two NONMEM runs at the observation level (CWRES,
NPDE) and at the subject level (individual OFV from `.phi`). Provides a
summary of residual diagnostics, per-subject iOFV deltas, and identifies
which subjects drive the OFV difference.

## Usage

``` r
nm_compare(
  run1,
  run2,
  labels = c("Run 1", "Run 2"),
  join_keys = c("ID", "TIME"),
  n_par = NULL,
  nested = FALSE,
  covariates = NULL,
  data = NULL,
  n_boot = 2000L,
  seed = 2026L,
  clarke_corrected = FALSE,
  nmfe_path = NULL,
  clarke_ctl = NULL,
  clarke_options = list()
)

# S3 method for class 'nm_compare'
print(x, ...)

# S3 method for class 'nm_compare'
summary(object, ...)
```

## Arguments

- run1, run2:

  Path to a run directory or run prefix (without extension). Each
  location must contain at least a `sdtab*` table. `.phi` and `.lst`
  files are used if available for iOFV and global OFV respectively.

- labels:

  Character vector of length 2. Display labels for the two runs.

- join_keys:

  Character vector. Columns used to pair observations between runs.
  Default `c("ID", "TIME")`. Add `"OCC"` for BOV models, `"CMT"` for
  multi-DV models.

- n_par:

  Numbers of estimated parameters of the two runs (length 2). Default:
  read from the `.ext` files (parameters not fixed).

- nested:

  `TRUE` if one model is nested in the other: a likelihood ratio test is
  added to the Vuong and Clarke tests.

- covariates:

  Covariates (columns of the data set) against which the per-subject
  delta iOFV is examined.

- data:

  Data set (path or data.frame) holding the covariates. Default: the
  `$DATA` file of run 1.

- n_boot:

  Number of subject resamples for the bootstrap of the delta iOFV.

- seed:

  Seed of the bootstrap.

- clarke_corrected:

  Corrected Clarke test of Brück, Fermanian and Min (2023), which
  accounts for the estimation of the parameters: `FALSE` (default),
  `"analytic"` (or `TRUE`), `"bootstrap"`, or
  `c("analytic", "bootstrap")`. `"analytic"` launches NONMEM runs with
  `MAXEVAL=0` at perturbed parameter values (`1 + 4k + k(k-1)/2` runs
  per model, `k` estimated parameters); `"bootstrap"` refits both models
  on `clarke_options$n_boot` resamples of the subjects. Both need
  `nmfe_path`, the control streams and the `.ext` files of both runs.

- nmfe_path:

  Path to the nmfe launcher (only with `clarke_corrected`).

- clarke_ctl:

  Control streams of the two runs (length 2), when they are not
  `<run>.ctl` or `<run>.mod` next to the outputs.

- clarke_options:

  List of settings of the corrected test: `work_dir` (directory of the
  `MAXEVAL=0` runs, without spaces; default: a folder
  `clarke_<run1>_vs_<run2>` next to the run directories; each run is in
  its own `<name>.reg` subdirectory; finished runs are reused, so an
  interrupted computation resumes), `n_cores` (parallel runs, default
  1), `rel_step` (relative step of the gradients, default 0.005),
  `rel_step_H` (relative step of the Hessian, default 0.02), `bw_mult`
  (kernel bandwidth as a multiple of Silverman's rule, default 0.5),
  `verbose` (default `TRUE`); for the bootstrap: `n_boot` (number of
  resamples, default 500), `seed` (default 2026), `boot_dir` (directory
  of the refits; default `clarke_boot_<run1>_vs_<run2>` next to the run
  directories), `sep` (field separator of the data files, default
  `","`), `accept_rounding` (keep refits ending with rounding errors,
  default `TRUE`) and `keep_runs` (keep the refit directories, default
  `FALSE`).

- x:

  An `nm_compare` object.

- ...:

  Unused.

- object:

  An `nm_compare` object.

## Value

An object of class `nm_compare`, a list with:

- `data_obs`:

  Observation-level paired data.frame with `_1`/`_2` suffixed columns
  and delta columns (`dCWRES`, `dAbsCWRES`, `dNPDE`, `dAbsNPDE`).

- `data_subj`:

  Per-subject summary including `iOFV_1`, `iOFV_2`, `diOFV`, and
  residual aggregates.

- `metrics`:

  Global metrics table (OFV, RMSE(CWRES), Mean \|CWRES\|, proportions of
  outliers, NPDE moments). Wilcoxon paired p-value stored as attribute
  `wilcox_absCWRES_p`.

- `meta`:

  Labels, global OFV, numbers of parameters, sample sizes, dataset
  compatibility check.

- `tests`:

  Vuong, Clarke (and LRT) tests, subject bootstrap and influence (`NULL`
  without `.phi` files); with `clarke_corrected`, rows "Clarke
  (corrected)" (analytic) and "Clarke (bootstrap)" in `tests$table`,
  with the ratio of the corrected to the binomial variance in
  `var_ratio`, and the details in `tests$clarke_corrected` and
  `tests$clarke_bootstrap`.

- `parameters`:

  Estimates, SE, RSE and shrinkage of the two runs matched by parameter
  name, with their ratio.

- `etas`:

  Paired EBEs of the ETAs present in both runs.

- `covariate_tests`:

  Delta iOFV versus each covariate.

- `run_info`:

  Run-level criteria (RSE, condition number, shrinkage, status).

[`summary()`](https://rdrr.io/r/base/summary.html): a data.frame of
decision criteria (class `nm_compare_summary`), one row per criterion
with the value for each run and the run it favours.

## Details

Observations are merged on `join_keys` (default `c("ID", "TIME")`). If
the two datasets differ (e.g. different BLQ handling), only the
intersection is retained and a warning is issued.

**Tests on the individual contributions.** With
`d_i = (iOFV_1,i - iOFV_2,i)/2`, the difference of the individual
log-likelihoods, the Vuong (1989) statistic is
`z = (sum(d_i) - c) / (sqrt(N) * sd(d_i))` and the Clarke (2007) test is
a sign test on `d_i - c/N`, where `N` is the number of subjects and `c`
the correction for the number of parameters: none, `k_2 - k_1`
(AIC-like) or `(k_2 - k_1) log(N) / 2` (BIC-like). Both apply to
non-nested models fitted to the same data; the subjects are the
independent units. The individual contributions are those of the
estimation method (FOCE: the iOFV of the `.phi` file).

**Corrected Clarke test.** When the parameters are estimated, the signs
of the `d_i` are not independent and the binomial p-value of Clarke's
test is anti-conservative. With `clarke_corrected = TRUE`, the variance
of the count is estimated as in Brück, Fermanian and Min (2023,
Corollary 4.2): gradients of each subject's iOFV and the Hessian of the
total OFV are obtained by finite differences from NONMEM runs with
`MAXEVAL=0` (first `$ESTIMATION` method of each control stream: FO, FOCE
or Laplace), and the derivative of `P(d > 0)` with respect to the
parameters by a Gaussian kernel. The `d_i` themselves are those of the
other tests (last table of the `.phi` files, e.g. IMP with `EONLY=1`).
The correction requires regular models: if the numerical Hessian of a
run is not positive definite (lag time, zero-order input, estimate on a
bound, local optimum), the test is not computed and a warning is issued.
Only THETA and diagonal OMEGA and SIGMA are supported (no BLOCK, SAME,
\$PRIOR or \$MSFI). The checks are returned in
`tests$clarke_corrected$details` (positive definiteness,
smallest/largest eigenvalue ratio, ratio of the numerical Hessian to
twice the inverse of NONMEM's covariance matrix `MATRIX=R`, close to 1
for a regular model).

**Bootstrap of Clarke's count.** With `clarke_corrected = "bootstrap"`,
the subjects are resampled with replacement (same draw for both runs,
new IDs 1 to N) and both runs are refitted from their final estimates
with their own `$ESTIMATION` records. The variance of the count is
estimated as `sum((B* - B)^2) / (N M)` over the `M` resamples in which
both refits ended with a successful minimisation (or rounding errors) of
the first estimation step (Brück et al. 2023, Section 6); a percentile
p-value is also given. Each resample is written to `boot_counts.csv` in
`boot_dir` as soon as it is complete, so that an interrupted computation
resumes. The bootstrap applies to irregular models too, but it inherits
their local minima: report the number of resamples kept.

**Bootstrap.** The subjects are resampled with their delta iOFV, without
re-estimation: the distribution measures how much the difference depends
on a few subjects, conditionally on the estimates (optimistic for the
larger model).

**Influence.** `n_reverse` is the number of subjects with the largest
contributions whose removal reverses the sign of dOFV (as `dOFV.vs.id`
in xpose4).

## References

Vuong QH. Likelihood ratio tests for model selection and non-nested
hypotheses. Econometrica 1989;57:307-33.

Clarke KA. A simple distribution-free test for nonnested model
selection. Political Analysis 2007;15:347-63.

Brück F, Fermanian JD, Min A. A corrected Clarke test for model
selection and beyond. Journal of Econometrics 2023;235:105-132.
doi:10.1016/j.jeconom.2021.12.013

## See also

[`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md),
[`plot.nm_compare()`](https://nskoch.github.io/nmpilot/reference/plot.nm_compare.md),
`print.nm_compare()`

## Examples

``` r
if (FALSE) { # \dontrun{
  cmp <- nm_compare("runs/run42", "runs/run43",
                    labels = c("Base", "+ CLcr"))
  print(cmp)
  plot(cmp)
  plot(cmp, type = "iofv_caterpillar")
  summary(cmp)
  plot(cmp, type = c("gain_map", "overlay_gof"))
} # }
```
