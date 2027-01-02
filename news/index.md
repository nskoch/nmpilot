# Changelog

## nmpilot (development version)

- [`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md):
  new argument `draws`. With `draws = TRUE`, groups of subjects
  (categorical covariate, two levels or more) are compared on random
  draws of the ETA from the conditional distribution of each subject,
  made by NONMEM, instead of the estimated ETA. This corrects the false
  positives due to an unequal eta-shrinkage between the groups
  (e.g. rich and sparse sampling): `W` is averaged over the draws, and
  the subjects are permuted with all their draws. The results with
  `draws = FALSE` (default) are unchanged; the warning on unequal
  shrinkage now names this solution. With `draws = TRUE`, a warning is
  given when the smaller group has the lower shrinkage: the false
  positive rate is then about 9 % for a level of 5 %, and p \< 0.01
  should be required.

- [`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md):
  new argument `sims`, test by simulation of the base model for groups
  of subjects (categorical covariate). `W`, computed on the standardized
  ETA, is compared with its values in data sets simulated by the base
  model with the same sampling and estimated again. This also corrects
  the false positives due to the bias of the estimation method, which
  the test on draws does not correct. The other results are unchanged.
  Checked with NONMEM 7.6 (FOCE-I, one compartment, 150 subjects, 1000
  data sets per situation): false positive rate of 5.5 % with three
  groups and 6.7 % with a small group with rich sampling, for a level of
  5 %.

- [`nm_wasserstein_sim_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein_sim_ctl.md):
  new function, writes the control streams of this test (`$SIMULATION`
  with `SUBPROBLEMS`, then the estimation of the run), to be run with
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md).

- [`nm_eta_draws_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_eta_draws_ctl.md):
  new function, writes the control stream of the draws (two
  `METHOD=SAEM EONLY=1` steps after the estimation, `ETASAMPLES=1`,
  NONMEM 7.4 or later), to be run with
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md).

## nmpilot 0.9.5

- [`nm_write_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_ctl.md):
  a small initial variance is no longer rounded to 0. The variances of
  `$OMEGA` and `$SIGMA` were written with 3 decimals, so that an
  additive variance of 0.000377, for example, gave `$SIGMA 0`, which
  NM-TRAN refuses without `FIX`. They now keep 3 significant digits when
  3 decimals would change them by more than 5 %; the other values are
  written as before.

- [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md):
  the line `NSIM = 1` is no longer required in `$PK`. When it is absent,
  it is added to the two VPC control streams (at the end of `$PK`, or of
  `$PRED`); the control stream of the run is not modified. Before, the
  VPC runs were launched after a warning and failed.

## nmpilot 0.9.4

- [`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md):
  the eta-shrinkage of each group compared is given in `tests`
  (`shrink_1`, `shrink_0`, from the conditional variances `ETC` of the
  `.phi` file), with a warning when the two groups differ by more than
  `max_shrink_diff` percentage points (new argument, 10 by default).
  With unequal shrinkage (e.g. rich and sparse sampling), the
  distributions of the estimated ETA differ without any covariate effect
  and the test rejects too often.

- [`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md):
  new global test for covariates with at least three groups (quartiles
  with `continuous = "pairwise"`, categorical covariates with three
  levels or more), in the new element `global`: sum of the Wasserstein
  distances over all the pairs of groups, with one permutation test and
  no Bonferroni correction. The columns already in `tests` keep their
  values.

- [`nm_sim_library()`](https://nskoch.github.io/nmpilot/reference/nm_sim_library.md)
  and
  [`nm_write_lib_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_lib_ctl.md),
  enterohepatic structures (`po_ehc_*`): the gallbladder emptying rate
  is now switched in `$PK` with `MPAST()` at the model event times
  `MTIME()`, instead of tests on `T` in `$DES`, so that the ODE solver
  restarts at each switch. Only the three `po_ehc_*` control streams
  change; the other files of the library are unchanged.

- [`nm_sim_library()`](https://nskoch.github.io/nmpilot/reference/nm_sim_library.md):
  arguments `n_doses` and `ii` for repeated doses (doses at 0, `ii`, 2
  `ii`…; an observation at a dose time is taken before the dose). Not
  available for the structures written for a single dose at time 0
  (Savic and Weibull input functions, enterohepatic recirculation, IV
  then oral design), which give an error. With a single dose (default),
  the files written are unchanged.

- [`nm_write_lib_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_lib_ctl.md):
  argument `iiv` (parameters that keep an ETA, the others written
  `$OMEGA 0 FIX`), argument `tol` (tolerance of `ADVAN13`, 9 by default)
  and method `"SAEM_IMP"` (SAEM followed by an IMP step with `EONLY=1`).
  With the default arguments, the control streams written are unchanged.

- Validation with NONMEM 7.6 of the 7 structures that still failed
  (December 2026, 10 replicates per variant, 100 estimations): repeated
  doses (7 doses every 24 h) make `po_tr1_mm_3cpt`, `po_tr2_mm_3cpt` and
  `po_tr3_mm_3cpt` recover their parameters (median relative errors 16
  to 25 %, against 49 to 57 % with single doses); dense samples in the
  first 3 hours do the same for `po_tr1_mm_2cpt` (10 %, against 43 %):
  106 of the 109 structures in total. Still failing: `iv_autoind_3cpt`
  (`EC50`, 48 %, with repeated doses), `po_ehc_2cpt` (FOCE-I with
  `TOL=12`: 4 of 10 estimations completed, accurate; SAEM then IMP: 10
  of 10, but `KEMP` biased by -67 %) and `po_savic_3cpt` (`V1`, 42 %).
  Keeping ETAs on the main parameters only (`iiv`), when the data have
  IIV on every parameter, biased the estimates further (`V1` up to 129
  %).

- Validation with NONMEM 7.6 of these 3 structures (December 2026, 10
  replicates per variant, 60 estimations, all accepted): with the
  library values, `iv_autoind_3cpt` recovers its parameters with 14
  doses every 24 h, doses from 25 to 2500 and a de-induction phase
  (worst median relative error 12.5 %, `EMAX`), and `po_ehc_2cpt` with
  the `MPAST()` coding and samples every 15 min around the emptyings (10
  of 10 estimations accepted, 14.5 %, `KEMP`). `po_savic_3cpt` recovers
  its parameters with dense early samples when absorption is faster
  (`MTT = 0.5`, `KA = 3`: 19.2 %) or distribution slower (`Q2 = 5`: 19.5
  %), values other than those of the library. 108 of the 109 structures
  recover their parameters with the library values and an adapted
  design.

- Validation with NONMEM 7.6 of the `MPAST()` coding for the two other
  enterohepatic structures (December 2026, library values, samples every
  15 min around the emptyings, 10 replicates each, all accepted):
  `po_ehc_1cpt` (worst median relative error 5.1 %, `KEMP`) and
  `po_ehc_3cpt` (16.0 %, `V1`; `KEMP` is recovered in median, -13.5 %,
  but varies widely between replicates). With the library values,
  `po_savic_3cpt` still overestimates `V1` (42 %) with dense early
  samples, as `V1` is confounded with `V2` and `Q2`: absorption
  (`MTT = 1.5` h) and distribution (`Q2/V1 = 1.5` /h) act on the same
  time scale.

## nmpilot 0.9.3

- New function
  [`nm_write_lib_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_lib_ctl.md):
  estimation (default) or simulation control stream, for your own
  dataset, of any of the 109 structures of
  [`nm_sim_library()`](https://nskoch.github.io/nmpilot/reference/nm_sim_library.md)
  (chosen by its run name in the catalogue). The model code is the code
  of the library; `$INPUT` follows the columns of the dataset, and the
  columns needed by the structure (rate column, `CMT`, `DVID`, `DOSE`)
  are checked. Initial values, IIV, residual error (combined,
  proportional or additive), estimation method (FOCEI, FOCE, IMP, SAEM)
  and NPDE can be chosen; `sdtab` and `patab` tables; FOCE, FOCEI and
  IMP are written with `NOABORT`.
  [`nm_write_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_ctl.md)
  is unchanged.

- Validation of
  [`nm_write_lib_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_lib_ctl.md)
  with NONMEM 7.6 (December 2026):

  - simulation: data simulated with the control streams identical to
    [`nm_sim_library()`](https://nskoch.github.io/nmpilot/reference/nm_sim_library.md)
    for the 109 structures;
  - re-estimation of 10 simulated replicates per structure, design of
    [`nm_sim_library()`](https://nskoch.github.io/nmpilot/reference/nm_sim_library.md):
    1 083 of 1 090 estimations completed; 76 of the 109 structures
    recover their parameters (at least half of the replicates accepted,
    median relative error within 30 % for every estimated THETA);
  - re-estimation of the 33 other structures with a richer design (doses
    10, 100, 500 and 2000, 20 subjects per dose, 26 sampling times; `FM`
    fixed for parent-metabolite structures): 26 more structures recover
    their parameters, 102 of 109 in total;
  - the 7 remaining structures are `iv_autoind_3cpt` (median error of
    `KENZ` 30.1 %), `po_ehc_2cpt` (only 4 of 10 replicates accepted),
    `po_savic_3cpt`, `po_tr1_mm_2cpt`, `po_tr1_mm_3cpt`,
    `po_tr2_mm_3cpt` and `po_tr3_mm_3cpt` (median errors of 43 to 57 %
    on `V1`, `VMAX` or `KM`): transit or Savic absorption combined with
    Michaelis-Menten elimination or three compartments, whose parameters
    are poorly identifiable from such data.

- [`nm_write_lib_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_lib_ctl.md):
  argument `theta_fix` to fix structural parameters at their initial
  value (e.g. `theta_fix = "FM"` for parent-metabolite structures, where
  `FM` and `VM` cannot be estimated separately).

## nmpilot 0.9.2

- New function
  [`nm_sim_library()`](https://nskoch.github.io/nmpilot/reference/nm_sim_library.md):
  writes a library of 109 NONMEM simulation control streams
  (`$SIMULATION ONLYSIM`, `$DES`, `ADVAN13 TOL=9`) with 1, 2 and 3
  compartments: first-order, zero-order (duration or rate), transit,
  Savic, Weibull, saturable, sequential, mixed and dual absorption, lag
  times, enterohepatic recirculation, IV bolus and infusion, IV then
  oral dose in the same subject; linear, Michaelis-Menten, mixed,
  auto-induction, TMDD (QSS), peripheral elimination, saturable protein
  binding, parent-metabolite. Also writes the datasets used (`sim.csv`,
  `sim_lib.csv`, `sim_split.csv`, `sim_metab.csv`, `sim_ivpo.csv`) and a
  catalogue (`catalogue_models.csv`). Models, typical values, design
  (doses, subjects per dose, times), replicates, seed, IIV and residual
  variances can be changed. An existing identical file is left as it is;
  a different one is replaced only with `overwrite = TRUE`. `run = TRUE`
  launches the models with
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md);
  [`summary()`](https://rdrr.io/r/base/summary.html) returns the mean
  simulated concentrations and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws them
  (one panel per dose, at most 5 curves per figure).

- [`nm_write_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_ctl.md):
  new arguments `lag` (absorption lag time `ALAG1 = ALAG` for
  first-order or zero-order input; with `from`, the lag time of the
  candidate becomes the initial value) and `simulate`, `nsub`,
  `sim_seed` (simulation control stream:
  `$SIMULATION (sim_seed) ONLYSIM SUBPROBLEMS=nsub` instead of
  `$ESTIMATION`/`$COVARIANCE`, `REP = IREP`, `simtab` table with `REP`,
  `PRED` and `IPRED`).

- [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md):
  new argument `clean` (default `TRUE`). Once a run has finished
  (estimation, evaluation or simulation), the NONMEM work files are
  removed from the run directory, as Wings for NONMEM does: NM-TRAN
  intermediate files (`FCON`, `FDATA`, `FDATA.csv`, `FREPORT`,
  `FSUBS`…), Fortran compilation and link files, the compiled executable
  (`nonmem.exe`, about 7 MB per run) and the `temp_dir` folder (about
  200 files). Results are kept (`.ctl`, `.lst`, `.ext`, `.phi`, `.cov`,
  `.cor`, `.coi`, `.shk`, `.grd`, `.xml`, `.cpu`, `$TABLE` files, MSF
  files, `INTER`, `PRDERR`): only files named in the list of NONMEM work
  files are removed. A run that did not finish (NM-TRAN error,
  compilation error, crash, interruption: no final status or no
  `#CPUT`/`Stop Time` line in the `.lst`) is left untouched, so that its
  files can be inspected. Works in sequence and in parallel (`n_cores`);
  runs skipped because already terminated are not cleaned. New column
  `cleaned` in the run log. `clean = FALSE` keeps every file (former
  behaviour).

## nmpilot 0.9.1

- [`nm_compare()`](https://nskoch.github.io/nmpilot/reference/nm_compare.md):
  new argument `clarke_corrected` (with `nmfe_path`, `clarke_ctl` and
  `clarke_options`) to add the corrected Clarke test of Brück, Fermanian
  and Min (2023), by an analytic estimator
  (`clarke_corrected = "analytic"` or `TRUE`) or by a bootstrap with
  re-estimation (`"bootstrap"`), or both. With estimated parameters, the
  signs of the individual log-likelihood ratios are dependent and the
  binomial p-value of Clarke’s test is anti-conservative (about 10%
  instead of 5% under its null hypothesis in the Vuong/Clarke simulation
  study). The variance of the count is estimated from the gradients of
  each subject’s iOFV and the Hessian of the total OFV, computed by
  finite differences from NONMEM runs with `MAXEVAL=0`
  (`1 + 4k + k(k-1)/2` runs per model, in parallel with
  `clarke_options$n_cores`, resumed after an interruption), and a kernel
  estimate of the derivative of `P(d > 0)`. New rows “Clarke
  (corrected)” in `tests$table`, with the ratio of the corrected to the
  binomial variance in `var_ratio`, and checks in
  `tests$clarke_corrected$details` (positive definite Hessian, ratio to
  NONMEM’s R matrix). The correction requires regular models: when the
  numerical Hessian of a run is not positive definite (lag time,
  zero-order input, estimate on a bound), the test is not computed and a
  warning says why. THETA and diagonal OMEGA/SIGMA only (no BLOCK, SAME,
  `$PRIOR` or `$MSFI`); first `$ESTIMATION` FO, FOCE or Laplace. Default
  `FALSE`: results of
  [`nm_compare()`](https://nskoch.github.io/nmpilot/reference/nm_compare.md)
  are unchanged otherwise. The bootstrap resamples the subjects (same
  draw for both runs, new IDs), refits both runs from their final
  estimates with their own `$ESTIMATION` records
  (`clarke_options$n_boot` resamples, default 500), keeps the resamples
  in which both refits end with a successful minimisation or rounding
  errors, and adds rows “Clarke (bootstrap)” with the variance ratio,
  the number of resamples kept and a percentile p-value. Each resample
  is written to `boot_counts.csv` as soon as it is complete (resume
  after an interruption) and its refits are deleted unless
  `keep_runs = TRUE`. It also applies to irregular models, but inherits
  their local minima. The `MAXEVAL=0` runs of the analytic test are
  written in `<name>.reg` subdirectories of `clarke_options$work_dir`
  (Wings for NONMEM convention), so that they are recognised as run
  directories.

- Runs in parallel (`n_cores > 1`) under Windows: the launcher batch of
  each run is now called as `.\<run>_nmpilot.bat`. Called by its bare
  name, it was never started when the environment variable
  `NoDefaultCurrentDirectoryInExePath` is set (cmd then ignores the
  current directory), and
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md),
  [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md),
  [`nm_jackknife()`](https://nskoch.github.io/nmpilot/reference/nm_jackknife.md),
  [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md),
  [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md)
  and
  [`nm_suggest_run()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_run.md)
  waited indefinitely. Found while running the Vuong/Clarke pilot study.

- [`nm_compare()`](https://nskoch.github.io/nmpilot/reference/nm_compare.md),
  tests on iOFV (Vuong, Clarke): when a run has several `$ESTIMATION`
  steps, its `.phi` file holds one table per step, each starting with
  “TABLE NO.”. Only the first table was read (for example FOCE-I iOFV
  when FOCE-I is followed by IMP with `EONLY=1`), and the tests did not
  use the likelihood of the last step. The iOFV are now read from the
  last table of the `.phi`. When that table holds only SAEMOBJ (SAEM
  without an IMP step), a warning says that it is not a marginal
  likelihood and that an IMP step with `EONLY=1` should be added. Found
  while running the Vuong/Clarke pilot study.

- New
  [`nm_runs_table()`](https://nskoch.github.io/nmpilot/reference/nm_runs_table.md)
  (action 8): summary table of all the runs of a project, one row per
  run with its description (`$PROBLEM`), its parent run (read in the
  control stream as in
  [`nm_model_diagram()`](https://nskoch.github.io/nmpilot/reference/nm_model_diagram.md),
  or given with `parents`), OFV, dOFV against the parent and against the
  best run, number of estimated parameters, AIC, BIC, minimisation and
  covariance status, largest ETA shrinkage and share of RSE above 50%.
  Written to a Word file in landscape format when `output_file` is given
  (`overwrite` to replace it); rows in tree order, by OFV or by run name
  (`sort`). In the task guide (step 5, no longer “planned”) and on the
  site.

- [`nm_suggest_model()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_model.md),
  sparse designs (no rich individual profile): the residual error model
  cannot be assessed before NONMEM, and the proportional model was
  always ranked first (the additive model never). The three error models
  now get the same support: the best structure is proposed with
  proportional, combined and additive error as candidates 1 to 3, which
  [`nm_suggest_run()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_run.md)
  fits by default, so that NONMEM decides. A test on the residuals
  within subjects around the pooled fit was tried and left out: it found
  an additive component in half of the additive-error simulations, but
  also in 60 to 90% of proportional-error simulations with a
  two-compartment or saturable structure.

- [`nm_gof()`](https://nskoch.github.io/nmpilot/reference/nm_gof.md)
  given a run directory: the estimation outputs of NONMEM (`.ext`,
  `.phi`, `.cov`, `.cor`, `.shk`…), which also start with “TABLE NO.”,
  are no longer taken for `$TABLE` files; among several tables, the ones
  holding DV are kept, then `sdtab*`.
  [`nm_gof()`](https://nskoch.github.io/nmpilot/reference/nm_gof.md)
  failed on the run directories of the example project (“Several NONMEM
  tables found”), and so did the examples of the task guide for
  diagnostics and the Word export.

- [`nm_suggest_model()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_model.md):
  the combined residual error model is now retained only when its BIC is
  better by more than 15 (10 before; point E28). The threshold was
  chosen with the simulation validation
  (`inst/validation/validate_suggest_model.R`, 8 scenarios, rich
  designs): correct error model 87% on average over the three true error
  models, as with 10, with the proportional model found more often (86%
  vs 82%), the additive model as often (85%) and the combined model a
  little less often (90% vs 95%); 20 replicates per scenario, one
  combined-error scenario. In sparse designs no BIC is computed and the
  threshold plays no role.

- New function
  [`nm_check_dataset()`](https://nskoch.github.io/nmpilot/reference/nm_check_dataset.md)
  (point B5): checks that a dataset can be read by NONMEM (ID, TIME and
  DV columns; missing ID or TIME; non-numeric values; decreasing times
  within a subject, except at reset records; inconsistent EVID, MDV and
  AMT; duplicated records or observations; negative DV and outliers
  compared with the observations taken at the same time after dose). It
  reads the file as NONMEM does and only reports: the data are never
  modified. Listed in the task guide (stage 1).

- Output files are named `output_file` everywhere (point B11): in
  [`nm_write_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_ctl.md),
  [`nm_ctl_mu()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_mu.md),
  [`nm_ctl_iov()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_iov.md),
  [`nm_ctl_m3()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_m3.md),
  [`nm_export_data()`](https://nskoch.github.io/nmpilot/reference/nm_export_data.md),
  [`nm_export_plot()`](https://nskoch.github.io/nmpilot/reference/nm_export_plot.md)
  and
  [`nm_guide()`](https://nskoch.github.io/nmpilot/reference/nm_guide.md)
  (formerly `file`),
  [`nm_add_rate()`](https://nskoch.github.io/nmpilot/reference/nm_add_rate.md)
  and
  [`nm_convert_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_convert_ctl.md)
  (formerly `out_file`),
  [`nm_gof()`](https://nskoch.github.io/nmpilot/reference/nm_gof.md)
  (formerly `docx_file`),
  [`nm_extract_run_table()`](https://nskoch.github.io/nmpilot/reference/nm_extract_run_table.md)
  (formerly `output_name`) and
  [`nm_vpc()`](https://nskoch.github.io/nmpilot/reference/nm_vpc.md)
  (formerly `plot_file`). The former names are still accepted, with a
  warning, until version 1.0. `overwrite` was already used everywhere.

- Every figure written by the package goes through
  [`nm_export_plot()`](https://nskoch.github.io/nmpilot/reference/nm_export_plot.md)
  (point B9): `nm_gof(save_docx = TRUE)` no longer calls `ggsave()`
  directly. Formats: `.jpg`, `.png`, `.pdf` and `.tiff`, chosen from the
  extension.

## nmpilot 0.9.0

- Task guide
  ([`nm_guide()`](https://nskoch.github.io/nmpilot/reference/nm_guide.md)):
  every argument of the code examples is explained by a comment at the
  end of its line, and
  [`nm_model_diagram()`](https://nskoch.github.io/nmpilot/reference/nm_model_diagram.md)
  is listed as available, with an example. New test `test-guide.R`:
  every function and every argument cited by the examples must exist (a
  former argument name, accepted with a warning, is reported), and every
  example must parse.

- Automatic checks on GitHub (point A.14): `R CMD check` runs at each
  push on Windows, macOS and Linux (current R), and on Linux with
  R-devel and the previous R; test coverage is measured with covr and
  sent to Codecov. Badges in the README.

- Documentation website (point A.13):
  <https://nskoch.github.io/nmpilot/>, built with pkgdown and published
  at each push: the README and the task guide on the home page, the
  functions grouped by stage of the analysis, the vignettes and this
  file. Its address is in `DESCRIPTION`.

- One reader for the records `$INPUT`, `$THETA`, `$OMEGA` and `$SIGMA`
  (point A.11, third part), shared by
  [`nm_ctl_check()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_check.md),
  the transformations,
  [`nm_identify_parameters()`](https://nskoch.github.io/nmpilot/reference/nm_identify_parameters.md),
  [`nm_convert_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_convert_ctl.md)
  and
  [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md),
  which had each their own (new internal file `R/nm_ctl_read.R`).
  Results are unchanged on the 186 control streams of the comparison
  corpus, except for the following corrections:

  - `$THETA`: all the `$THETA` records are read by the check of the
    transformations (only the first one before); `(0.5 FIX)`, with FIX
    inside the parentheses, and `(0 1 5)`, with blanks as separators,
    are read; `(2.0)X8` gives 8 THETAs; `$THETAP` and `$THETAPV`
    (priors) are no longer counted as THETAs by
    [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md);
  - `$OMEGA`/`$SIGMA`: FIX anywhere in a `BLOCK(n)` record fixes the
    whole block, as in NONMEM (only when FIX was on every line before);
    the label of an ETA of a BLOCK is the comment of the line of its
    variance (one value per line gave shifted labels); a comment-only
    line is no longer a label; `BLOCK(1) SAME` no longer swallows the
    values of the next record (one ETA was lost); new column
    `omega_comment` (full comment);
  - `$INPUT`: `DROP` written alone is not a data item;
  - [`nm_convert_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_convert_ctl.md):
    a name assigned after `IF(...)`, assigned as an array element
    (`MTIME(1) = ...`) or assigned in an earlier model record (`$PK`
    before `$DES` or `$ERROR`) is no longer replaced by
    `THETA(n)`/`ETA(n)`; control streams already in standard NONMEM
    syntax are left unchanged. Tests in `test-ctl-read.R`.

- Print and plot methods harmonised (point A.11, second part):

  - every [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
    method returns the figure (a ggplot, or a patchwork for the combined
    panels of `nm_gof`), shown when not assigned and ready for
    [`nm_export_plot()`](https://nskoch.github.io/nmpilot/reference/nm_export_plot.md).
    `plot.nm_gof()` and `plot.nm_model_diagram()` printed the figure
    themselves and returned the object;
  - the argument that chooses the figure is `type` in every method:
    [`plot.nm_compare()`](https://nskoch.github.io/nmpilot/reference/plot.nm_compare.md)
    and `plot.nm_gof()` (formerly `which`),
    [`plot.nm_optimize_base()`](https://nskoch.github.io/nmpilot/reference/nm_optimize_base.md)
    (formerly `area`); the former names still work until 1.0, with a
    warning;
  - the run log of
    [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md)
    and
    [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md)
    has the class `nm_run_log`, the result of
    [`nm_extract_run_table()`](https://nskoch.github.io/nmpilot/reference/nm_extract_run_table.md)
    the class `nm_run_table`, and the result of
    [`nm_data_previsual()`](https://nskoch.github.io/nmpilot/reference/nm_data_previsual.md)
    the class `nm_data_previsual`, each with a print method giving a
    short summary. They remain a data frame or a list: existing code
    that uses their columns or elements is unchanged.

- Argument names harmonised before version 1.0 (point A.11, first part).
  The former names and forms still work until 1.0, with a warning that
  gives the new one:

  - the control stream is `ctl` everywhere:
    `nm_run(ctl, nmfe_path, ...)` (formerly `ctl_files`, after
    `nmfe_path`), `nm_profile(ctl, nmfe_path, ...)` (formerly
    `ctl_path`, after `nmfe_path`), `nm_identify_parameters(ctl)`
    (formerly `file`), `nm_convert_ctl(ctl)` (formerly `ctl_file`). The
    former order, with `nmfe_path` first, is recognised when the
    arguments are given by position;
  - a finished run is given by its path, `run` (control stream, run
    directory or stem): `nm_vpc(run, ...)` and `nm_vpc_ctl(run, ...)`
    (formerly `run_name` + `analysis_dir`), `nm_extract_run_table(run)`
    (formerly `run_rep` + `run_name`, or `run_path`);
  - the output directory is `output_dir`:
    [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md)
    (formerly `run_dir`),
    [`nm_derivatives_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_derivatives_ctl.md)
    and
    [`nm_data_previsual()`](https://nskoch.github.io/nmpilot/reference/nm_data_previsual.md)
    (formerly `out_dir`);
  - [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md)
    takes `verbose` (formerly `quiet`, the opposite), and
    [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md)
    `strip_tables` (formerly `strip_table`), as the other functions. The
    README, the vignettes, the guide and the tests use the new names.
    Tests in `test-deprecated-args.R`.

- New function
  [`nm_model_diagram()`](https://nskoch.github.io/nmpilot/reference/nm_model_diagram.md)
  (point A.7): tree of the models tested in a project. Each run is
  linked to the run it was derived from, read in its control stream as a
  comment with the PsN and Pirana convention (`;; 1. Based on: run3`, or
  `;; Based on: 3` for `run3`) or given with `parents =`, which also
  corrects or removes links. Each run shows its OFV, its dOFV and its
  change in the number of estimated parameters relative to its parent,
  coloured by convergence state (covariance done, no covariance, not
  converged, not completed, simulation). Returns the table of the tree
  and a ggplot2 figure, which
  [`nm_export_plot()`](https://nskoch.github.io/nmpilot/reference/nm_export_plot.md)
  saves. Circular links and parents absent from the project are
  reported. Tests in `test-model-diagram.R`.

Reading of real outputs of NONMEM 7.1 to 7.6 (point A.3): a sample of 43
runs (7.1, 7.2, 7.3, 7.4.1, 7.6, and a few NONMEM V/VI outputs; models
with and without `$DES`, ADVAN1 to ADVAN13) was read with
[`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md);
the following problems were found and fixed. NONMEM 7.5 was not checked
(no output of this version was available).

- [`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md)
  failed for a whole directory (“subscript out of bounds”) when a run
  without `.ext` had 10 ETAs or more: from the 10th element on, NONMEM
  prints the rows of the matrices as `ET10`, `EP10`, which were not
  recognised. These labels are now read, and a correlation whose
  variance is missing is reported as `NA` instead of stopping
  [`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md)
  and
  [`nm_extract_run_table()`](https://nskoch.github.io/nmpilot/reference/nm_extract_run_table.md).

- A simulation-only run of NONMEM 7.1, which prints an empty `#METH:`
  line, was reported as interrupted; it is now reported as a simulation.

- [`nm_ctl_check()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_check.md)
  reads the use of `THETA(n)`, `ETA(n)`, `EPS(n)`, `CMT`, `EVID`, `MDV`
  and `RATE` in the code records only: an initial estimate such as
  `$THETA (18.3 FIXED)` was taken for a use of `THETA(18)` (“used but
  not declared”), and a title such as `$PROBLEM ... 1 CMT` for a use of
  `CMT`. With PREDPP (`$SUBROUTINES`), `EVID` and `MDV` used in the code
  without being in `$INPUT` are no longer reported, as NM-TRAN supplies
  these items. `RATE` with `KA` is no longer reported when a zero-order
  input into any compartment (`D2`, `R3`…) is modelled.

- NONMEM V/VI outputs: the tables printed in the `.lst` were read as
  parameter estimates, and the OFV, printed about ten lines below its
  banner, was not found. Both are now read.

- [`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md)
  reads the number of observations (`n_obs`) in the `.lst` (“TOT. NO. OF
  OBS RECS”) when there is no `.smr`, which is the case of the runs
  launched with
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md) or
  nmfe without Wings for NONMEM; the BIC is then computed as well. On
  the 43 runs of the sample, the value read in the `.lst` equals the one
  of the `.smr` whenever both exist.

- [`nm_extract_run_table()`](https://nskoch.github.io/nmpilot/reference/nm_extract_run_table.md)
  no longer requires a `.ext` file: when it is missing or holds no
  estimates (empty file), the estimates printed in the `.lst` are used,
  as in
  [`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md),
  and the table footer says so. This covers the runs of older NONMEM
  versions or of PsN without `.ext` (16 of the 43 runs of the sample
  have none). The `.lst` prints three significant digits: on three runs
  read both ways, the estimates differ by less than 0.4 % and the OFV is
  the same.

- A model written with `$DES` (the example run2 rewritten with ADVAN13)
  was run with NONMEM 7.6 through the whole chain: estimation (same OFV
  and estimates as run2),
  [`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md),
  [`nm_extract_run_table()`](https://nskoch.github.io/nmpilot/reference/nm_extract_run_table.md),
  [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md)
  and
  [`nm_vpc()`](https://nskoch.github.io/nmpilot/reference/nm_vpc.md),
  [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md),
  [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md)
  and the derivatives run of
  [`nm_derivatives_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_derivatives_ctl.md).

- Control streams written by
  [`nm_write_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_ctl.md),
  [`nm_ctl_mu()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_mu.md),
  [`nm_ctl_iov()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_iov.md)
  and
  [`nm_ctl_m3()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_m3.md)
  were run through NONMEM 7.6 (75 runs: every structure, error model,
  estimation method and transformation; action 26). Six errors were
  found and fixed:

  - `$DES` models (`ADVAN13`, `ADVAN6`) are written with `TOL=9`,
    required by NM-TRAN (error 145);
  - FO is written `METHOD=ZERO` instead of `METHOD=FO` (error 287);
  - [`nm_ctl_m3()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_m3.md)
    adds `M3LLOQ`, `M3SD`, `M3PBQL` before the options of `$TABLE`, not
    after `FILE=` (error 20);
  - [`nm_ctl_m3()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_m3.md)
    writes both definitions of `Y` in one `IF/THEN/ELSE` block, the M3
    quantities being computed before it. The former code defined `Y`
    with the residual error in a block written
    `IF (BQL.EQ.0.OR.ICALL.EQ.4) THEN`, which NM-TRAN 7.6 refused (error
    122, “EPS VARIABLES REQUIRED WITH POPULATION DATA”, and warning 53):
    a block testing `ICALL.EQ.4` is simulation code for NM-TRAN. The
    censoring flag `M3CENS` keeps the test of `ICALL` out of the blocks
    defining `Y`. The four M3 control streams then ran with NONMEM 7.6
    (estimation with LAPLACE converged, covariance step completed);
  - `nm_ctl_mu(mode = "linear")` writes 0.0001 instead of log(1) = 0 for
    a THETA whose initial value is 1 (error 260: initial estimate of 0);
  - three-compartment models with first-order absorption (ADVAN12): the
    default initial values of the second peripheral compartment are now
    Q4 = 2 and V4 = 400 (they were equal to Q3 and V3, which PREDPP
    refuses: “K32, OR K42 IS TOO CLOSE TO AN EIGENVALUE”).

- [`nm_ctl_check()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_check.md)
  reports these NM-TRAN errors: `TOL` missing with a general ADVAN,
  unknown `METHOD`, `THETA` initial estimate of 0 not fixed, `$TABLE`
  item written after the options, `Y` with `EPS`/`ERR` defined only in
  `IF` blocks testing `ICALL.EQ.4`. No false alarm on the 38 real
  control streams of the sample nor on the example project.

- New tests for these cases and for models written with `$DES`
  (`test-lst-versions.R`, `test-des.R`, `test-nmtran-errors.R`), built
  from the example run or written by hand.

- Tests on control streams and outputs not written by nmpilot (point
  A.4): seven runs of the package bbr (Metrum Research Group, MIT
  licence; NONMEM 7.4.4) are copied in
  `tests/testthat/fixtures/public/bbr`, with their licence and source.
  They cover `$DES`, `$PRIOR`, `MTIME`, BAYES, a FOCEI \> BAYES \> IMP
  chain, `$SIMULATION ONLYSIM`, `$ABBR REPLACE` with 62 ETAs and `$MIX`.
  The new tests check
  [`nm_ctl_check()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_check.md),
  [`nm_identify_parameters()`](https://nskoch.github.io/nmpilot/reference/nm_identify_parameters.md),
  the reading of the `.lst`,
  [`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md)
  and
  [`nm_convert_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_convert_ctl.md)
  on these files. They showed six problems, fixed:

  - [`nm_ctl_check()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_check.md)
    reported as an error `$TABLE` items written on a line below the
    options, which NM-TRAN accepts; only an item written after an option
    of the same line is reported now.
  - `$ABBR REPLACE` with a range (`ETA(OCC_CL)=ETA(,3:32)`, also
    `ETA(3 TO 32 BY 2)`): the ETAs were reported as unused by
    [`nm_ctl_check()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_check.md)
    and not linked to their parameter by
    [`nm_identify_parameters()`](https://nskoch.github.io/nmpilot/reference/nm_identify_parameters.md).
    The names given by `$ABBR REPLACE` (ranges and lists) are now
    replaced by their elements, so that IOV ETAs are linked to their
    parameter.
    [`nm_identify_parameters()`](https://nskoch.github.io/nmpilot/reference/nm_identify_parameters.md)
    also counts the ETAs of `$OMEGA BLOCK(n) SAME(k)` (k blocks, not
    one).
  - Shrinkage read in the `.lst`: beyond 10 ETAs, the values continued
    on the following lines were ignored (20 values read out of 62).
  - Without `.ext`, the OMEGA matrix of the `.lst` was misread beyond 12
    ETAs (rows wrapped by NONMEM): 12 variances read out of 62.
  - [`nm_identify_parameters()`](https://nskoch.github.io/nmpilot/reference/nm_identify_parameters.md):
    a covariate effect written in a helper variable added on the log
    scale (`CLEGFR = LOG(EGFR/90)*THETA(6)`,
    `CL = EXP(THETA(3) + CLEGFR + ETA(3))`) was taken for a typical
    value.
  - [`nm_identify_parameters()`](https://nskoch.github.io/nmpilot/reference/nm_identify_parameters.md):
    a THETA present in every branch of a conditional definition
    (`IF(PATIENT.EQ.0) KOUT = EXP(THETA(1) + ETA(1))`,
    `IF(PATIENT.EQ.1) KOUT = EXP(THETA(1) + ETA(2))`) was taken for a
    covariate effect; it is the typical value. The THETAs of `MTIME(n)`
    and of the mixture probabilities `P(n)` of `$MIX` are returned in
    the new element `special_theta` instead of `unmapped_theta`.

## nmpilot 0.8.1

- Linux and macOS:
  [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md)
  no longer depends on `cmd.exe`. Its sequential loop (`n_cores = 1`)
  now uses the launcher shared by
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md),
  [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md)
  and
  [`nm_jackknife()`](https://nskoch.github.io/nmpilot/reference/nm_jackknife.md),
  which calls `cmd.exe` on Windows and the nmfe script directly on Linux
  and macOS. On these systems, a launcher that is not executable is
  reported with a clear message (“chmod +x”) instead of a failure of the
  system call. The documentation of `nmfe_path` gives a Linux example.
  Checked on Linux with a simulated nmfe for
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md),
  [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md),
  [`nm_jackknife()`](https://nskoch.github.io/nmpilot/reference/nm_jackknife.md),
  [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md),
  [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md)
  and
  [`nm_vpc()`](https://nskoch.github.io/nmpilot/reference/nm_vpc.md),
  one run at a time and in parallel; not yet with a real NONMEM
  installation on Linux or macOS.

## nmpilot 0.8.0

- The package is renamed **nmpilot** (formerly **nmtools**), to avoid
  confusion with an unrelated GitHub repository of the same name in the
  same field. Install it with
  `remotes::install_github("nskoch/nmpilot")` and load it with
  [`library(nmpilot)`](https://github.com/nskoch/nmpilot); remove the
  old package with `remove.packages("nmtools")`. No function is renamed.
- The options are renamed `nmpilot.n_cores` and `nmpilot.warn_synced`
  (formerly `nmtools.n_cores` and `nmtools.warn_synced`).
- The files written by parallel runs are renamed `<run>_nmpilot.bat` (or
  `.sh`), `<run>_nmpilot.log`, `<run>_nmpilot.err` and
  `<run>.nmpilot_done`. Files left by earlier versions (`*_nmtools.*`,
  `*.nmtools_done`) are not used and can be deleted.
- [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md)
  wrote `FIX` on every row of the `$OMEGA` and `$SIGMA` blocks of the
  `_orig` and `_sim` control streams, which NM-TRAN refuses (error 52,
  “THIS OPTION HAS ALREADY BEEN SPECIFIED”): `FIX` is now written once,
  on the `BLOCK(n)` line. Found with NONMEM 7.6 on the example project.
- [`nm_vpc()`](https://nskoch.github.io/nmpilot/reference/nm_vpc.md):
  when a time bin between two others was empty, the bins after it were
  drawn at the wrong time (the midpoint of a bin was looked up by
  position instead of by bin number) and the last bin was dropped, with
  the warning “Removed 1 row containing missing values (geom_line)”. On
  the example project with automatic bins, the statistics of the 12 h
  bin were drawn at 24 h and the 24 h bin was missing. Fixed.
- [`nm_vpc()`](https://nskoch.github.io/nmpilot/reference/nm_vpc.md):
  the first line of the `.fit` tables was always skipped, as if it were
  a header, whereas
  [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md)
  writes them without header (`NOHEADER`): when a data set starts with
  an observation, that observation was lost. Header lines (“TABLE NO.”,
  column names) are now recognised and left out, and no record is
  skipped.
- [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md)
  (and the functions that launch runs through it, such as
  [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md)):
  a simulation-only run (`$SIMULATION ONLYSIM`, e.g. the `_sim` run of a
  VPC) that finished is now reported with
  `minimization_status = "simulation"` and `run_ok = TRUE`, and is
  skipped as done by `skip_terminated = TRUE`. It was reported with `NA`
  and relaunched at each call.
- [`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md):
  a simulation-only run (`$SIMULATION ONLYSIM`) that finished is now
  reported with `run_state = "simulation"`, `min_status = "SIMULATION"`
  and `min_ok = NA`; it was reported as `"interrupted"` with
  `min_ok = FALSE`. The subproblems of a run (`SUBPROBLEMS=n`) are no
  longer counted as problems in `n_problems` (the `_sim` run of a
  500-replicate VPC had `n_problems = 501`).
- The entries below, up to 0.7.1, were released under the name nmtools.

## nmpilot 0.7.1

- No change in the code. This release is the first to contain the work
  of versions 0.6.0 (parallel NONMEM runs) and 0.7.0 (reading NONMEM
  outputs), described below. By mistake, the GitHub releases v0.6.0 and
  v0.7.0 (and their Zenodo archives) were made on the commit of version
  0.5.0: they hold the code of 0.5.0. Use 0.7.1 or later.

## nmpilot 0.7.0

### Reading NONMEM outputs: several \$EST and \$PROB, IOV, \$MIX, failed runs

- With several `$EST` records (for example ITS \> SAEM \> IMP \> BAYES
  \> FOCEI), the OFV, the minimisation status, the shrinkage and the
  covariance step are now those of the last estimation step; they came
  from the first steps. New column `est_methods` in
  [`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md)
  (e.g. `"ITS > SAEM > IMP(eval) > BAYES > FOCEI"`) and `n_est`. EM and
  Bayesian status lines (“STOCHASTIC PORTION WAS COMPLETED”,
  “EXPECTATION ONLY PROCESS COMPLETED”, “OPTIMIZATION WAS NOT TESTED”)
  are recognised.
- The same rule is applied in
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md),
  [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md),
  [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md),
  [`nm_jackknife()`](https://nskoch.github.io/nmpilot/reference/nm_jackknife.md)
  (OFV, status and THETA of the last step) and
  [`nm_compare()`](https://nskoch.github.io/nmpilot/reference/nm_compare.md)
  (OFV).
- [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md):
  the covariance status is read from the status lines only; the sentence
  “AFTER CHECKING THAT THE COVARIANCE STEP PRODUCES REASONABLE OUTPUT”,
  printed after “HOWEVER, PROBLEMS OCCURRED”, made runs whose covariance
  step had succeeded appear as `"min_success_cov_failed"`.
- With several `$PROB`, the last problem that has an estimation is read
  (a simulation problem after the estimation is skipped); new column
  `n_problems`.
- [`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md):
  when the `.ext` is empty, has no final row, or gives an OFV different
  from the `.lst` (an `.ext` left by another run with the same name),
  the estimates and standard errors are read in the `.lst`, with a
  warning and “EXT/LST MISMATCH” in `warnings`; new column
  `params_source` (`"ext"`, `"lst"` or `"smr"`).
- New column `run_state`: `"completed"`, `"interrupted"` (the output
  stops before the end of the last step), `"terminated"` (PROGRAM
  TERMINATED) or `"nmtran_error"`. A run that is not completed has
  `min_ok = FALSE`.
- IOV: ETAs declared by `$OMEGA ... SAME` (also `BLOC(n)`, `SAME(k)`)
  are marked in `$params` (new column `same`) and counted in
  `n_eta_same`.
- `n_omega` and `n_sigma` now count the estimated elements only (not
  FIX, not SAME, not the zeros outside the blocks): on the example
  project, 3 and 0 instead of 6 and 1. ETAs fixed to 0 are left out of
  `max_eta_shrink`.
- `$MIX`: new columns `mix`, `n_subpop` and `mix_assign` (subjects per
  subpopulation, from the `.phm`); new element `$mixture` (probability
  of each subpopulation for each subject); mixing-proportion THETAs
  without another name are named `MIX_P`; the shrinkage of an ETA is its
  smallest value over the subpopulations (NONMEM prints 100 % in the
  subpopulations that do not use it).
  [`nm_filter_runs()`](https://nskoch.github.io/nmpilot/reference/nm_filter_runs.md)
  filters `$mixture` too.
- Run files are matched without regard to case (NONMEM 7.1 wrote
  `RUN.EXT` next to `run.lst`), and `.mod` control streams are
  recognised.
- Checked on 11 real runs (NONMEM 7.1 to 7.4): chains of five `$EST`,
  SAEM \> IMP, ITS \> FOCE, IOV, `$MIX` with `METHOD=1` and
  `CONDITIONAL`, empty `.ext`, `.ext` from another run.

## nmpilot 0.6.0

### Parallel NONMEM runs

- New argument `n_cores` in
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md),
  [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md),
  [`nm_jackknife()`](https://nskoch.github.io/nmpilot/reference/nm_jackknife.md),
  [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md),
  [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md)
  and
  [`nm_suggest_run()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_run.md)
  (default 1: runs one after the other, as before). With `n_cores > 1`,
  each run is started in the background from its own directory (NM-TRAN
  writes its work files in the current directory) and at most `n_cores`
  runs go on at the same time. `n_cores = "auto"` uses the physical
  cores minus one; `n_cores = "ask"` shows the cores and asks the number
  once per R session (the answer is kept in `options(nmtools.n_cores)`;
  set it to `NULL` to ask again).
- New
  [`nm_cores()`](https://nskoch.github.io/nmpilot/reference/nm_cores.md):
  logical and physical cores of the computer, and the number of runs
  `"auto"` would use.
- Each parallel run writes the console output of nmfe to
  `<run>_nmtools.log` (and `<run>_nmtools.err`). If R is interrupted,
  the runs already started go on in the background and are listed.
- [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md):
  with `n_cores > 1`, several control streams in a flat layout (shared
  folder) are run one after the other, with a warning.
  [`nm_jackknife()`](https://nskoch.github.io/nmpilot/reference/nm_jackknife.md)
  now always runs each jackknife data set in its own subdirectory
  `jk_run/<name>/`.
  [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md)
  uses working subdirectories `slot1`, `slot2`, …
- Checked with NONMEM 7.6 on Windows with 5 runs at a time:
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md) (4
  runs),
  [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md)
  (12 grid values),
  [`nm_jackknife()`](https://nskoch.github.io/nmpilot/reference/nm_jackknife.md)
  (60 runs) and
  [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md)
  (20 replicates), all successful. On Windows the launcher calls nmfe
  without any redirection inside the batch file: a `2>&1` there keeps
  the first `2>trash.tmp` of nmfe in force and the compilation fails.

### Display fixes

- [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md):
  the start message gives the initial value of the profiled THETA and,
  when the `.ext` of the control stream exists, its final estimate (it
  showed only the initial value, as “current value”).
- [`print.nm_jackknife()`](https://nskoch.github.io/nmpilot/reference/nm_jackknife.md):
  the reference OFV is printed with three decimals (it was rounded to
  four significant digits, e.g. -1224).

## nmpilot 0.5.0

### Direct comparison of two models (`nm_compare()`)

- Vuong (1989) and Clarke (2007) tests on the individual contributions
  to the objective function (iOFV of the `.phi` files), for non-nested
  models fitted to the same data, without correction and with AIC-like
  and BIC-like corrections for the number of parameters (read from the
  `.ext` files, or given with `n_par`). Likelihood ratio test when
  `nested = TRUE`.
- Subject bootstrap of the delta iOFV (no re-estimation): confidence
  interval of dOFV and probability that run 2 has a lower OFV (and AIC).
  Influence: number of subjects, largest contributions first, whose
  removal reverses the sign of dOFV.
- Delta iOFV versus covariates (`covariates =`, Spearman or
  Kruskal-Wallis with Bonferroni adjustment); parameters of the two runs
  matched by name (estimate, SE, RSE, shrinkage, ratio) and paired EBEs.
- New plots: `"gain_map"` (\|CWRES_2\| - \|CWRES_1\| versus TIME and
  PRED, loess with a 95% subject-bootstrap band), `"overlay_gof"`
  (diagnostics of both runs superimposed), `"bootstrap"`,
  `"iofv_covariate"`, `"parameters"`, `"eta_scatter"`.
- New [`summary()`](https://rdrr.io/r/base/summary.html) method:
  decision criteria (OFV, AIC, BIC, tests, bootstrap, influence,
  residual metrics, maximum RSE, condition number from the `.cor` file,
  maximum shrinkage, run status) with the run favoured by each.

### Improving a base model without iterative runs

- New
  [`nm_derivatives_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_derivatives_ctl.md):
  writes an evaluation run of a base model (final estimates fixed,
  `MAXEVAL=0`) that tabulates the derivatives of Y with respect to the
  ETAs, the EPSs and their cross derivatives (verbatim code at the end
  of `$ERROR`/`$PRED`, as PsN `linearize`). Checked with NONMEM 7.6.
- New
  [`nm_optimize_base()`](https://nskoch.github.io/nmpilot/reference/nm_optimize_base.md):
  level 1 from the outputs of the base run (resmod-like models on CWRES,
  EBE shrinkage, skewness and correlations, ETA-covariate screening);
  level 2 on the linearized model built from the derivatives table, each
  candidate re-estimated in R: residual error models, OMEGA blocks,
  removal of an ETA, inter-occasion variability, covariates on the ETAs
  (univariate tests, forward inclusion and backward elimination), then
  the combined proposal. The default objective (`objective = "focei"`)
  is NONMEM’s FOCE with interaction (modes of the full individual
  objective, residual-variance term in the determinant) and reproduces
  the OFV of the base run at its estimates; `objective = "fast"` is a
  quicker approximation.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
  dOFV of each candidate as better, no significant change or worse.

### Other changes

- [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md)
  reads the OFV and status of an evaluation run (`MAXEVAL=0`, status
  `"evaluation"`), and warns when the analysis directory is inside a
  folder synchronised by a cloud client (Dropbox, OneDrive, Google
  Drive, iCloud, Box), whose client can lock files during compilation
  (silence with `options(nmtools.warn_synced = FALSE)`).

## nmpilot 0.4.1

- [`nm_suggest_model()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_model.md):
  the residual error model is chosen on a common structural fit of each
  interval (iteratively reweighted least squares under a combined
  variance); the additive, proportional and combined variance models are
  then compared by BIC on the same leverage-corrected (PRESS) residuals,
  so that they are nested. Points of leverage above 0.7 and predictions
  below twice the LLOQ are left out, and the combined model is kept only
  when its BIC is better by more than 10. On simulated rich data (20
  replicates per scenario), the error model is recovered in 60 to 100%
  of the datasets; better than 0.4.0 for Michaelis-Menten, additive and
  combined error, lower for some proportional-error scenarios
  (`inst/validation/validate_suggest_model.R`).

## nmpilot 0.4.0

### Data-driven suggestion of structural models

- New
  [`nm_suggest_model()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_model.md):
  analyses a NONMEM dataset, rich or sparse, without running NONMEM and
  ranks candidate models: number of compartments (sums of exponentials
  compared by BIC), input (IV bolus or infusion, first-order,
  first-order with lag time, zero-order duration, transit compartments;
  full-profile fits with a censoring penalty for early BLQ samples),
  elimination (dose proportionality and curvature of the
  log-concentration decline) and residual error model (additive,
  proportional or combined; extended least squares on leverage-corrected
  residuals). Each candidate comes with initial values for THETA, IIV
  (variance of individual estimates) and SIGMA, the parameters likely to
  be hard to estimate and their reasons, and alerts on features outside
  the tested structures (double peaks, clearance changing between first
  dose and steady state, unexpected accumulation, less than
  dose-proportional exposure). Sparse data are analysed as naive pooled
  data. [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods
  (`"profiles"`, `"support"`, `"pooled"`, `"design"`).
- New
  [`nm_suggest_design()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_design.md):
  expected RSE and eta-shrinkage of a candidate for the sampling design
  of the dataset or another one (population Fisher information matrix,
  first-order approximation, analytic solution with superposition of
  doses).
- New
  [`nm_suggest_run()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_run.md):
  writes the control streams of the best candidates, runs them with
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md) and
  compares the BIC ranking with the data-driven score.
- New
  [`nm_suggest_covariates()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_covariates.md):
  Wasserstein-distance screening of covariates on the individual
  estimates (CL, central volume, absorption) before any modelling.
- [`nm_suggest_run()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_run.md)
  gives each candidate a dataset that matches its compartment numbering
  (depot 1 and central 2 for first-order and transit absorption; central
  1 for IV and zero-order input, with `RATE = -2` on the doses for a
  modelled duration). A copy is written only when the original dataset
  does not match; the original file is never modified. With
  `overwrite = TRUE`, the candidates are run again even when previous
  runs of the same name have terminated.
- [`nm_write_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_ctl.md):
  new arguments `from` and `candidate` to write the control stream of a
  candidate of
  [`nm_suggest_model()`](https://nskoch.github.io/nmpilot/reference/nm_suggest_model.md);
  explicit arguments keep priority. New argument `conc_factor`: the
  scale is written `S = V/conc_factor` (e.g. 1000 for doses in mg,
  volumes in L and DV in ng/mL); with `from`, the `dose_conc_factor` of
  the suggestion is used.
- New validation script `inst/validation/validate_suggest_model.R`
  (recognition rate of the true structure on simulated datasets).

## nmpilot 0.3.0

### Writing control streams

Functions ported from the Shiny application “Générateur NONMEM .ctl”
(<https://nicolas-simon-nonmem-ctl-publi.share.connect.posit.cloud/>).
All return an `nm_ctl` object (control stream lines, printed as text)
and can write a file.

- New
  [`nm_write_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_ctl.md):
  writes a control stream for a 1- to 3-compartment PK model, IV or
  extravascular, with first-order, zero-order (modelled rate `R1 = K0`,
  `RATE = -1`, or modelled duration `D1`, `RATE = -2`) or
  transit-compartment absorption, linear or Michaelis-Menten
  elimination, analytic (`ADVAN`/`TRANS`) or ODE solution. `$INPUT`
  follows the column order of the dataset; THETA bounds and FIX, IIV as
  CV% or variance, diagonal or block `$OMEGA`, additive, proportional or
  combined error, nine estimation methods, xpose-style
  `sdtab`/`patab`/`cotab` tables.
- New
  [`nm_ctl_mu()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_mu.md):
  MU referencing of log-normal parameters (`"readable"` or `"linear"`
  mode).
- New
  [`nm_ctl_iov()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_iov.md):
  inter-occasion variability with `$ABBR REPLACE` and
  `$OMEGA BLOCK(p) SAME(n-1)`; optional check of the occasion column.
- New
  [`nm_ctl_m3()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_m3.md):
  M3 method for BQL data, with the LLOQ given as a constant, a dataset
  column, or by analytical method code.
- New
  [`nm_ctl_check()`](https://nskoch.github.io/nmpilot/reference/nm_ctl_check.md):
  static check of a control stream (THETA/ETA/EPS used but not declared,
  over all records including `BLOCK`, `SAME` and `$ABBR REPLACE`;
  `$INPUT` items; M3 requirements), with optional line differences from
  a reference control stream.

## nmpilot 0.2.3

- New
  [`nm_jackknife()`](https://nskoch.github.io/nmpilot/reference/nm_jackknife.md):
  leave-one-subject-out jackknife of a NONMEM model (method of the
  standalone script nonmem-jackknife-influence,
  <doi:10.5281/zenodo.22257994>). Ranks the subjects by their likelihood
  influence \|dOFV\| and reports the relative THETA shifts (L2 norm,
  maximum, SE-standardised norm);
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods
  (`"bar"`, `"rank"`, `"scatter"`). Resumes an interrupted analysis.
  Data lines are copied verbatim, as in
  [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md).
- [`nm_identify_parameters()`](https://nskoch.github.io/nmpilot/reference/nm_identify_parameters.md):
  new column `derived_from` in `parameter_table`, naming the parameters
  a derived parameter is computed from (`"V"` for `S2 = V`, `"CL, V"`
  for `KE = CL/V`; `NA` otherwise).
- [`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md):
  covariate-effect and residual-error THETAs are named from their
  `$THETA` comment label when it is a short name (`CL_WT`, `PROP`,
  `RUV_A`, `4 Prop (...)` -\> `Prop`) instead of `THETA4`, `THETA5`…

## nmpilot 0.2.2

### Breaking changes

- Output column names are now in English.
  [`nm_extract_run_table()`](https://nskoch.github.io/nmpilot/reference/nm_extract_run_table.md),
  `params` table: `Parameter`, `Estimate`, `RSE_pct`, `CI95`,
  `CI95_lower`, `CI95_upper` (were `Parametre`, `Estimation`,
  `RSE_pourcent`, `IC95`, `IC95_lower`, `IC95_upper`).
  [`nm_summary()`](https://nskoch.github.io/nmpilot/reference/nm_summary.md)
  and
  [`nm_data_previsual()`](https://nskoch.github.io/nmpilot/reference/nm_data_previsual.md):
  `unique_doses` (was `doses_uniques`).

### Wings for NONMEM is optional

- [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md):
  new argument `run_subdir`. `".reg"` (default) keeps the
  Wings-compatible layout `run1.reg/`; any other suffix can be used;
  `""` runs NONMEM in the folder of the control stream, without copying
  it. A control stream in Wings label syntax cannot be run with
  `run_subdir = ""` (clear error message).
- [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md): a
  relative `$DATA` path is looked up from the folder of the control
  stream (`$DATA data.csv`), then from the run directory
  (`$DATA ../data.csv`, Wings style).
- [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md),
  [`nm_vpc()`](https://nskoch.github.io/nmpilot/reference/nm_vpc.md) and
  [`nm_extract_run_table()`](https://nskoch.github.io/nmpilot/reference/nm_extract_run_table.md)
  find a run in `<run>.reg/`, `<run>.nm7/`, a folder named `<run>`, or
  directly in the analysis directory.
  [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md)
  gains `run_subdir`; by default the VPC runs use the layout of the
  estimation run.

### Bug fixes

- [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md):
  NONMEM is now launched from the run directory (NM-TRAN failed when
  started from another working directory).
- [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md):
  standard control streams with comments after `$THETA` or `$OMEGA`
  values are no longer taken for Wings control streams.
- [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md):
  `verbose = FALSE` now silences all messages.

### Documentation

- Example project in `inst/extdata/example`: simulated data (60
  fictitious subjects, one-compartment oral model) and the NONMEM
  outputs of a BASE and a FINAL model.
- Two vignettes: `vignette("nmtools")` (getting started) and
  [`vignette("wasserstein")`](https://nskoch.github.io/nmpilot/articles/wasserstein.md).
- `citation("nmtools")` cites the package and, for
  [`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md),
  the original article.

## nmpilot 0.2.1

- [`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md):
  new argument `continuous = "pairwise"` to compare every pair of
  quartiles of a continuous covariate (6 comparisons), as in the
  pairwise analysis of the original article; Bonferroni-adjusted
  p-values `p_W_adj` and `p_t_adj` are added to the results. The default
  (`"extremes"`, Q4 vs Q1) is unchanged.
- [`nm_identify_parameters()`](https://nskoch.github.io/nmpilot/reference/nm_identify_parameters.md):
  a THETA assigned under an IF condition whose other branch is a plain
  constant (e.g. `IF (CT01.EQ.1) FALL = THETA(7)`, `ELSE FALL = 1`) is
  now a covariate effect; a covariate term added inside a sum written
  with extra parentheses (e.g.
  `((THETA(1)*FALL) + (THETA(8)*(CLCR/89)))`) is now a covariate effect.

## nmpilot 0.2.0

- New
  [`nm_wasserstein()`](https://nskoch.github.io/nmpilot/reference/nm_wasserstein.md):
  distribution-based covariate assessment with the Wasserstein distance
  (Simon, Hulot and von Fabeck, Front Pharmacol 2026,
  <doi:10.3389/fphar.2026.1804989>). For one or several runs, compares
  the distribution of an ETA between groups of subjects defined by
  covariates (permutation test on the 1-Wasserstein distance, with a
  t-test for reference) and reports a Wasserstein-based R2 with the
  eta-shrinkage. [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods (ECDF
  by group, R2W bar chart).

## nmpilot 0.1.0

First public release.

- Data sets:
  [`nm_read_csv()`](https://nskoch.github.io/nmpilot/reference/nm_read_csv.md),
  [`nm_data_previsual()`](https://nskoch.github.io/nmpilot/reference/nm_data_previsual.md),
  [`nm_plot_dv()`](https://nskoch.github.io/nmpilot/reference/nm_plot_dv.md),
  [`nm_summary()`](https://nskoch.github.io/nmpilot/reference/nm_summary.md),
  [`nm_add_rate()`](https://nskoch.github.io/nmpilot/reference/nm_add_rate.md),
  [`nm_export_data()`](https://nskoch.github.io/nmpilot/reference/nm_export_data.md).
- Running NONMEM:
  [`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md),
  [`nm_convert_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_convert_ctl.md)
  (Wings extended control streams).
- Results:
  [`nm_extract_runs()`](https://nskoch.github.io/nmpilot/reference/nm_extract_runs.md),
  [`nm_filter_runs()`](https://nskoch.github.io/nmpilot/reference/nm_filter_runs.md),
  [`nm_compare_runs()`](https://nskoch.github.io/nmpilot/reference/nm_compare_runs.md),
  [`nm_extract_run_table()`](https://nskoch.github.io/nmpilot/reference/nm_extract_run_table.md).
- Parameter identification from the model code:
  [`nm_identify_parameters()`](https://nskoch.github.io/nmpilot/reference/nm_identify_parameters.md),
  [`nm_identify_directory()`](https://nskoch.github.io/nmpilot/reference/nm_identify_directory.md).
- Diagnostics:
  [`nm_gof()`](https://nskoch.github.io/nmpilot/reference/nm_gof.md),
  [`nm_compare()`](https://nskoch.github.io/nmpilot/reference/nm_compare.md),
  [`nm_vpc_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_vpc_ctl.md),
  [`nm_vpc()`](https://nskoch.github.io/nmpilot/reference/nm_vpc.md).
- Uncertainty:
  [`nm_profile()`](https://nskoch.github.io/nmpilot/reference/nm_profile.md),
  [`nm_bootstrap()`](https://nskoch.github.io/nmpilot/reference/nm_bootstrap.md).
- Figures:
  [`nm_export_plot()`](https://nskoch.github.io/nmpilot/reference/nm_export_plot.md).
