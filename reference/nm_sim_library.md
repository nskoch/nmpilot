# Library of PK simulation control streams

Writes a library of NONMEM simulation control streams
(`$SIMULATION ONLYSIM`, `$DES` with `ADVAN13 TOL=9`) covering 109 PK
structures, the datasets they read and a catalogue describing every
model; optionally runs them with
[`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md). The
mean simulated profiles are drawn by
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and returned by
[`summary()`](https://rdrr.io/r/base/summary.html).

## Usage

``` r
nm_sim_library(
  output_dir = NULL,
  models = NULL,
  params = NULL,
  doses = c(10, 100, 250, 500),
  n_per_dose = 10L,
  times = c(0, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20,
    24),
  nsub = 100L,
  seed = 20261212L,
  n_doses = 1L,
  ii = 24,
  omega = 0.09,
  sigma = c(prop = 0.0225, add = 0.0025),
  write = !is.null(output_dir),
  overwrite = FALSE,
  run = FALSE,
  nmfe_path = NULL,
  n_cores = 1L,
  verbose = TRUE
)

# S3 method for class 'nm_sim_library'
summary(object, dv = c("DV", "IPRED"), ...)

# S3 method for class 'nm_sim_library'
plot(x, group = NULL, type = c("linear", "log"), dv = c("DV", "IPRED"), ...)
```

## Arguments

- output_dir:

  Folder where the files are written (created if needed). `NULL`:
  nothing is written, the object describes the library.

- models:

  Run names (e.g. `"po_savic_2cpt"`) or family names (column `family` of
  the catalogue, e.g. `"Savic transit"`) of the models to write; `NULL`
  (default) for all.

- params:

  Named numeric vector of typical values replacing the defaults (names
  as in the catalogue column `parameters`).

- doses:

  Doses (mg), one group of `n_per_dose` subjects per dose.

- n_per_dose:

  Number of subjects per dose.

- times:

  Observation times (h), from 0; the first one is a pre-dose sample.
  With a single dose, they must be below 168 h (oral dose of the IV +
  oral design). With repeated doses, they are counted from the first
  dose; an observation at a dose time is taken before the dose (trough).

- nsub:

  Number of simulated replicates (`SUBPROBLEMS`).

- seed:

  Seed of `$SIMULATION` (the same for every model).

- n_doses:

  Number of doses per subject (default 1). With more than one dose, the
  doses are given at 0, `ii`, 2 `ii`... Not available for the structures
  written for a single dose at time 0: Savic and Weibull input functions
  (`po_savic_*`, `po_weibull_*`), enterohepatic recirculation
  (`po_ehc_*`) and the IV then oral design (`ivpo_*`), which give an
  error. For Michaelis-Menten elimination, keep the dosing rate
  (dose/`ii`) below `VMAX`, otherwise the drug accumulates without
  limit.

- ii:

  Interval between doses (h), with `n_doses > 1` (default 24).

- omega:

  Variance of every ETA.

- sigma:

  Named vector `c(prop = , add = )` of residual variances.

- write:

  Logical. Write the files (default `TRUE` when `output_dir` is given).
  With `FALSE`, an existing library is described (e.g. to plot results
  in a new R session); its catalogue file is used when present.

- overwrite:

  Logical. Replace files whose content differs.

- run:

  Logical. Launch the models with
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md)
  (`clean = TRUE`).

- nmfe_path:

  Path to the nmfe launcher (needed with `run = TRUE`).

- n_cores:

  Passed to
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md).

- verbose:

  Logical. Print progress messages.

- object, x:

  An `nm_sim_library` object.

- dv:

  Column averaged: `"DV"` (default, with IIV and residual error) or
  `"IPRED"`.

- ...:

  Not used.

- group:

  Name of a figure (`plot_group` of the catalogue, followed for the
  special cases by `" | parent"`, `" | metabolite"`,
  `" | period 1: IV infusion"` or `" | period 2: oral"`). `NULL`: all
  figures.

- type:

  `"linear"` or `"log"` concentration axis.

## Value

An object of class `nm_sim_library`: a list with `catalogue` (data
frame, one row per model), `output_dir`, `settings`, `files` (status of
each written file: `"written"` or `"identical"`) and `run_log` (the
[`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md) log,
or `NULL`).

## Details

The library has 1-, 2- and 3-compartment versions of:

- set 0: first-order absorption (linear or Michaelis-Menten
  elimination), zero-order absorption with modelled duration (D1), 1 to
  3 transit compartments + KA, 2-h IV infusion (linear or
  Michaelis-Menten);

- set 1: D1 and transit absorption with Michaelis-Menten elimination;

- set 2: IV bolus (linear or Michaelis-Menten), first-order absorption
  with lag time, zero-order absorption with modelled rate (K0);

- set 3: zero-order absorption with lag time, sequential zero-order then
  first-order absorption, parallel first-order and zero-order
  absorption, two parallel first-order absorptions (double peak), Savic
  transit model with a continuous number of compartments, Weibull
  absorption, saturable absorption, enterohepatic recirculation
  (gallbladder emptied at 4 h and 10 h); and, after oral first-order
  absorption and after a 2-h infusion, parallel linear and
  Michaelis-Menten elimination, auto-induction (enzyme turnover),
  target-mediated drug disposition (quasi-steady-state approximation),
  elimination from a peripheral compartment, saturable protein binding,
  parent and metabolite; IV infusion (day 1) then oral dose (day 8) in
  the same subject.

Every structural parameter has an exponential IIV (logit IIV for the
fractions `FR`, `FM`, `FBIO`), all with the variance `omega`; the
residual error is combined. Parameters shared by several models have the
same typical values (e.g. `VMAX/KM = CL`), so that the profiles can be
compared. The design has `n_per_dose` subjects per dose, one dose at
time 0 (or `n_doses` doses every `ii` hours) and observations at
`times`.

Datasets written (only those used by the selected models): `sim.csv`
(set 0), `sim_lib.csv`, `sim_split.csv` (dose split between two
compartments), `sim_metab.csv` (parent `DVID = 1` and metabolite
`DVID = 2`) and `sim_ivpo.csv` (two periods, `PER`). The catalogue
`catalogue_models.csv` gives, for each model: run name, set (`point`),
route, family, absorption, number of transit and disposition
compartments, elimination, particular features, dataset, number of ODE
compartments, typical values, plot group, table file and description.

A file that already exists with the same content is left as it is; a
different one is replaced only with `overwrite = TRUE`. Line endings are
those of the platform (CRLF on Windows). A run already terminated is
skipped by
[`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md):
after changing a model, delete its `<run>.reg` folder.

## Methods (by generic)

- `summary(nm_sim_library)`: Mean simulated concentration by model, dose
  and time (and observation type or period): a data frame with `run`,
  `DOSE`, `TIME`, `DVID`, `PER`, `mean_dv`, `n`, `tad` (time after the
  dose of the period), `graph` and `series`. Models without a table are
  left out.

- `plot(nm_sim_library)`: Mean simulated profiles, one panel per dose
  and one curve per number of compartments (at most 5 curves per
  figure). Parent and metabolite, and the two periods of the IV + oral
  design, are drawn in separate figures. Returns one ggplot (with
  `group`) or a named list of ggplots.

## See also

[`nm_write_lib_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_lib_ctl.md)
(estimation or simulation control stream of a structure of the library
for your own dataset),
[`nm_write_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_ctl.md)
(`simulate = TRUE`),
[`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md).

## Examples

``` r
lib <- nm_sim_library()                  # the 109 models, nothing written
lib
#> NONMEM simulation library: 109 model(s)
#>   Routes: IV 29, IV+PO 3, PO 77 
#>   Families: 31 ; plot groups: 37 
#>   Not written (output_dir = NULL).
head(lib$catalogue[, c("run", "family", "n_cpt")])
#>          run           family n_cpt
#> 1    iv_1cpt      IV infusion     1
#> 2    iv_2cpt      IV infusion     2
#> 3    iv_3cpt      IV infusion     3
#> 4 iv_mm_1cpt IV infusion + MM     1
#> 5 iv_mm_2cpt IV infusion + MM     2
#> 6 iv_mm_3cpt IV infusion + MM     3

d <- file.path(tempdir(), "simlib")
lib <- nm_sim_library(d, models = c("Savic transit", "iv_bolus_2cpt"),
                      params = c(MTT = 2), verbose = FALSE)
list.files(d)
#> [1] "catalogue_models.csv" "iv_bolus_2cpt.ctl"    "po_savic_1cpt.ctl"   
#> [4] "po_savic_2cpt.ctl"    "po_savic_3cpt.ctl"    "sim_lib.csv"         
if (FALSE) { # \dontrun{
lib <- nm_sim_library("C:/nm76g64/run/sim_models", run = TRUE,
                      nmfe_path = "C:/nm76g64/run/nmfe76.bat", n_cores = "auto")
plot(lib, group = "PO | Savic transit")      # one group
figs <- plot(lib, type = "log")              # every group, log scale
head(summary(lib))                           # mean concentrations
} # }
```
