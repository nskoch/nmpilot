# Control stream that makes NONMEM draw the ETA of each subject

Writes a copy of a control stream with two more estimation steps, which
draw ETA values from the conditional distribution of each subject at the
final estimates of the run. The draws (`.ets` file) are the input of
[`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md)
with `draws = TRUE`, which compares groups of subjects whose sampling
differs.

## Usage

``` r
nm_eta_draws_ctl(
  run,
  output_dir = NULL,
  name = NULL,
  n_draws = 10L,
  n_burn = 200L,
  seed = 2025L
)
```

## Arguments

- run:

  Run directory (e.g. `"run1.reg"`), path prefix (`"dir/run1"`) or
  control stream (`"dir/run1.ctl"`).

- output_dir:

  Directory of the new control stream. Default: the analysis directory
  (parent of a `.reg`/`.nm7` run directory, otherwise the directory of
  the control stream), so that the `$DATA` path stays valid.

- name:

  Name of the new run. Default `"<run>_ets"`.

- n_draws:

  Number of draws per subject (default 10, the number used in the
  simulations quoted in
  [`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md)).

- n_burn:

  Number of burn-in iterations of the first added step (default 200).

- seed:

  Seed of the draws in NONMEM (default 2025).

## Value

Invisibly, the path of the control stream written.

## Details

The two records added after the last `$ESTIMATION` are

    $ESTIMATION METHOD=SAEM INTERACTION NBURN=200 NITER=0 EONLY=1 ISAMPLE=2 MASSRESET=1 ...
    $ESTIMATION METHOD=SAEM INTERACTION NBURN=0 NITER=0 EONLY=1 ISAMPLE=10 MASSRESET=0 ETASAMPLES=1

With `EONLY=1` the population parameters keep the values of the first
estimation. The first record lets the chains settle; the second one
writes the draws. `$COVARIANCE` and `$TABLE` are removed: the new run
only serves for the draws, and the original run is not modified.

The model is estimated again by the new run, from the same initial
estimates; check that its objective function is that of the original
run.

`ETASAMPLES` needs NONMEM 7.4 or later; the function was checked with
NONMEM 7.6, `METHOD=1 INTERACTION` and a closed-form model. The base
model must be estimated by FO, FOCE or Laplace. Mixture models (`$MIX`)
are not supported.

## See also

[`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md),
[`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md)

## Examples

``` r
ex <- system.file("extdata", "example", package = "nmpilot")
p <- nm_eta_draws_ctl(file.path(ex, "run1.reg"), output_dir = tempdir())
grep("EST", readLines(p), value = TRUE)
#> [1] "$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 PRINT=5 POSTHOC"                                                  
#> [2] "$ESTIMATION METHOD=SAEM INTERACTION NBURN=200 NITER=0 EONLY=1 ISAMPLE=2 MASSRESET=1 CTYPE=0 PRINT=100 SEED=2025"
#> [3] "$ESTIMATION METHOD=SAEM INTERACTION NBURN=0 NITER=0 EONLY=1 ISAMPLE=10 MASSRESET=0 ETASAMPLES=1"                
```
