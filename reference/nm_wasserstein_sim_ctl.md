# Control streams that simulate and estimate again the base model

Writes the control streams of the test by simulation of
[`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md)
(`sims`). NONMEM simulates the study `n_sim` times with the final
estimates of the run, the same subjects, doses and sampling times and no
covariate effect other than those of the model, and estimates the model
again on each simulated data set. The estimated ETA of these data sets
show what `W` is when the covariate has no effect, with the same
shrinkage and the same bias of the estimation method as in the study.

## Usage

``` r
nm_wasserstein_sim_ctl(
  run,
  n_sim = 99L,
  n_files = 1L,
  output_dir = NULL,
  name = NULL,
  seed = 2025L
)
```

## Arguments

- run:

  Run directory (e.g. `"run1.reg"`) or path prefix (`"dir/run1"`), with
  its `.ctl`, `.ext` and `.phi` files.

- n_sim:

  Number of simulated data sets (default 99). The smallest p-value is
  `1 / (n_sim + 1)`.

- n_files:

  Number of control streams over which the `n_sim` data sets are spread
  (default 1).

- output_dir:

  Directory of the new control streams. Default: the analysis directory
  (parent of a `.reg`/`.nm7` run directory, otherwise the directory of
  the control stream), so that the `$DATA` path stays valid.

- name:

  Name of the new runs. Default `"<run>_wsim"`; with `n_files > 1`,
  followed by the file number.

- seed:

  Seed of the simulation in NONMEM (default 2025); each file has its
  own.

## Value

Invisibly, the paths of the control streams written.

## Details

The new control streams are copies of the one of the run, with the final
estimates as initial estimates (bounds, `FIX` and structure of `$OMEGA`
and `$SIGMA` kept) and the record

    $SIMULATION (seed) SUBPROBLEMS=n

before `$ESTIMATION`. `$COVARIANCE` and `$TABLE` are removed. Each run
holds `n` simulated data sets, in the same `.phi` and `.ext` files. The
original run is not modified.

The computing time is about `n_sim` times the one of the run, divided by
the number of runs made at the same time: give `n_files` the number of
cores and use `n_cores` in
[`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md).

The model must be estimated by FO, FOCE or Laplace. Not supported:
several `$PROBLEM`, `$MIX`, `$PRIOR`, `$MSFI`, an existing
`$SIMULATION`, likelihood models and M3 censoring (`F_FLAG`,
`LIKELIHOOD`), `$OMEGA` or `$SIGMA` written as standard deviations,
correlations or Cholesky factors, and `MAXEVAL=0`. `Y` must be the
simulated observation.

## See also

[`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md),
[`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md),
[`nm_eta_draws_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_eta_draws_ctl.md)

## Examples

``` r
ex <- system.file("extdata", "example", package = "nmpilot")
p <- nm_wasserstein_sim_ctl(file.path(ex, "run1.reg"), n_sim = 100, n_files = 4,
                            output_dir = tempdir())
basename(p)
#> [1] "run1_wsim1.ctl" "run1_wsim2.ctl" "run1_wsim3.ctl" "run1_wsim4.ctl"
cat(tail(readLines(p[1]), 20), sep = "\n")
#>   IRES  = DV - IPRED
#>   IWRES = IRES/W
#>   Y = IPRED + W*EPS(1)
#> 
#> $THETA
#>  (0, 6.0647)     ; CL
#>  (0, 54.1733)    ; V
#>  (0, 1.22299)     ; KA
#>  (0, 0.168218)   ; PROP
#>  (0, 0.0138296)  ; ADD
#> 
#> $OMEGA
#>   0.142845 ;IIV_CL
#>   0.08429 ;IIV_V
#>   0.177936 ;IIV_KA
#> $SIGMA
#>   1 FIX
#> ; ---- nmpilot: simulation with the final estimates, then estimation ----
#> $SIMULATION (2025) SUBPROBLEMS=25
#> $ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 PRINT=5 POSTHOC
```
