# Covariate assessment with the Wasserstein distance

[`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md)
implements the method of Simon, Hulot and von Fabeck (Front Pharmacol
2026, <doi:10.3389/fphar.2026.1804989>). For one or several runs, it
compares the distribution of the individual deviations (ETA) between
groups of subjects defined by a covariate:

- the distance between the two distributions is the 1-Wasserstein
  distance W (the area between their empirical cumulative
  distributions); its p-value comes from a permutation test, and a
  t-test is given for reference;
- a categorical covariate compares its levels; a continuous covariate
  compares its 4th and 1st quartiles (`continuous = "extremes"`,
  default) or every pair of quartiles (`continuous = "pairwise"`,
  Bonferroni-adjusted);
- a Wasserstein-based R2, `R2W = 1 - W/W_ref`, where W is the distance
  of the ETA distribution to 0, measures how much of the variability
  left in the reference run is explained by a model; the ETA shrinkage
  is reported with it.

## Example

The example project of the package contains a BASE model without
covariate and a FINAL model with body weight and genotype on CL
(simulated data, see
[`vignette("nmpilot")`](https://nskoch.github.io/nmpilot/articles/nmpilot.md)).
The covariates are read from the data set named in `$DATA`; the ETA on
CL is found from the model code.

``` r

library(nmpilot)
ex <- system.file("extdata", "example", package = "nmpilot")
w <- nm_wasserstein(
  runs       = c(BASE = file.path(ex, "run1.reg"), FINAL = file.path(ex, "run2.reg")),
  covariates = c("WT", "GENO"),
  eta        = "CL",
  n_perm     = 2000
)
w
#> Wasserstein covariate assessment (2000 permutations)
#> ETA: ETA(1) | reference run: BASE
#> 
#>    run covariate        type comparison n_1 n_0      W     p_W t_stat     p_t
#>   BASE        WT  continuous   Q4 vs Q1  15  15 0.1340   0.549   1.08   0.289
#>   BASE      GENO categorical     1 vs 0  15  45 0.5740 < 0.001   6.28 < 0.001
#>  FINAL        WT  continuous   Q4 vs Q1  15  15 0.1010   0.395  -0.77   0.450
#>  FINAL      GENO categorical     1 vs 0  15  45 0.0524   0.887  -0.04   0.969
#>  shrink_1 shrink_0
#>       2.2      1.5
#>       1.4      2.0
#>       4.4      2.9
#>       2.8      3.9
#> shrink_1, shrink_0: eta-shrinkage (%) of the two groups compared.
#> 
#> Wasserstein-based R2 (R2W = 1 - W/W_ref, W = distance of the ETA to 0):
#>    run    eta  n W_to_zero   R2W  omega shrinkage_pct
#>   BASE ETA(1) 60     0.285 0.000 0.1430           1.7
#>  FINAL ETA(1) 60     0.205 0.282 0.0683           3.5
```

In the BASE model the distribution of the CL deviations differs strongly
between genotypes; in the FINAL model, where genotype is in the model,
the two distributions overlap.

``` r

plot(w)
```

![](wasserstein_files/figure-html/ecdf-1.png)

``` r

plot(w, type = "r2w")
```

![](wasserstein_files/figure-html/r2w-1.png)

## Several pairs of quartiles

``` r

wp <- nm_wasserstein(c(BASE = file.path(ex, "run1.reg")), covariates = "WT",
                     eta = "CL", n_perm = 2000, continuous = "pairwise")
wp$tests[, c("comparison", "W", "p_W", "p_W_adj")]
#>   comparison         W       p_W   p_W_adj
#> 1   Q2 vs Q1 0.1080039 0.7576212 1.0000000
#> 2   Q3 vs Q1 0.2162271 0.2528736 1.0000000
#> 3   Q4 vs Q1 0.1339521 0.5597201 1.0000000
#> 4   Q3 vs Q2 0.2380052 0.1489255 0.8935532
#> 5   Q4 vs Q2 0.1601287 0.2763618 1.0000000
#> 6   Q4 vs Q3 0.1092407 0.8515742 1.0000000
```

With three groups or more, a global test is also given: the sum of the
distances over all the pairs of groups, tested with a single permutation
of the subjects between groups. It gives one p-value per covariate,
without Bonferroni correction.

``` r

wp$global
#>    run covariate n_groups  n     W_sum p_W_global shrink_min shrink_max
#> 1 BASE        WT        4 60 0.9655577  0.4702649   1.465603   2.192139
```

## Shrinkage of the groups

The method compares *estimated* ETA. When one group has less information
per subject than the other (for instance sparse and rich sampling), its
estimates are more shrunk towards 0: the two distributions differ even
if the covariate has no effect. `tests` gives the eta-shrinkage of the
two groups (`shrink_1`, `shrink_0`), and a warning is given when they
differ by more than `max_shrink_diff` points (10 by default). In that
case, a small p-value is not evidence of a covariate effect.

``` r

w$tests[, c("run", "covariate", "comparison", "p_W", "shrink_1", "shrink_0")]
#>     run covariate comparison          p_W shrink_1 shrink_0
#> 1  BASE        WT   Q4 vs Q1 0.5492253873 2.192139 1.465603
#> 2  BASE      GENO     1 vs 0 0.0004997501 1.401625 1.962743
#> 3 FINAL        WT   Q4 vs Q1 0.3948025987 4.382681 2.896270
#> 4 FINAL      GENO     1 vs 0 0.8865567216 2.837200 3.870865
```

### Comparing groups with unequal shrinkage

For groups of subjects (sex, study, centre…), the test can be done on
random draws of the ETA from the conditional distribution of each
subject, which NONMEM makes at the final estimates. Subjects with little
information get dispersed draws, and the groups are comparable again
when the covariate has no effect (Lavielle and Ribba, 2016).

``` r

ctl <- nm_eta_draws_ctl("C:/study/base.reg")       # writes C:/study/base_ets.ctl
nm_run("base_ets.ctl", nmfe_path = "C:/nm760/run/nmfe76.bat", analysis_dir = "C:/study")
nm_wasserstein("C:/study/base_ets.reg", covariates = "STUDY", draws = TRUE)
```

`W` is computed for each draw and averaged, and the subjects are
permuted with all their draws. With sparse data, the test has little
power: the draws cannot restore information that the data do not hold.
In simulations, the test kept its level with two to four groups, except
when the smaller group had the richer sampling (about 9 % of false
positives for 5 %, checked with NONMEM): a warning is then given, and p
\< 0.01 should be required. For a continuous covariate, use a quadratic
or spline regression of the estimated ETA on the covariate.

The comparison can also be tested by simulation of the base model.
NONMEM simulates the study without covariate effect, with the same
subjects and sampling times, and estimates the model again; `W` is
compared with its values in these data sets. This also corrects the bias
of the estimation method with sparse data, at the cost of about `n_sim`
estimations.

``` r

ctl <- nm_wasserstein_sim_ctl("C:/study/base.reg", n_sim = 99, n_files = 6)
nm_run(basename(ctl), nmfe_path = "C:/nm760/run/nmfe76.bat",
       analysis_dir = "C:/study", n_cores = 6)
nm_wasserstein("C:/study/base.reg", covariates = "STUDY", sims = TRUE)
```

Here `W` is in standard deviations of the ETA. Check the base model
first: the test assumes that it is right apart from the covariate.

## Inputs

`runs` takes run directories of any name (`run1.reg`, `run1.nm7`,
`run1/`) or a run prefix (`"C:/study/run1"` for `run1.ext`, `run1.phi`
and `run1.ctl` in the same folder). Each run needs its `.phi`
(individual ETAs), `.ext` (OMEGA, for the shrinkage) and control stream.
The covariates can also be given directly with `data`, a data.frame or a
CSV file with one row per subject.
