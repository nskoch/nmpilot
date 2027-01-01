# Write a control stream for a structure of the simulation library

Writes an estimation control stream (default) or a simulation control
stream, for your own dataset, for any of the 109 PK structures of
[`nm_sim_library()`](https://nskoch.github.io/nmpilot/reference/nm_sim_library.md):
first-order, zero-order (duration or rate), transit, Savic, Weibull,
saturable, sequential, mixed and dual absorption, lag times,
enterohepatic recirculation, IV bolus and infusion, IV then oral dose in
the same subject; linear, Michaelis-Menten, mixed, auto-induction, TMDD
(QSS), peripheral elimination, saturable protein binding,
parent-metabolite; 1, 2 or 3 compartments. The model code (`$MODEL`,
`$PK`, `$DES`, `$ERROR`) is the code of the library, run with NONMEM 7.6
for the 109 structures. For the standard models, and for covariates, MU
referencing, IOV or BLQ data, use
[`nm_write_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_ctl.md).

## Usage

``` r
nm_write_lib_ctl(
  structure,
  output_file = NULL,
  data,
  data_name = NULL,
  rate = NULL,
  drop = NULL,
  theta_init = NULL,
  theta_fix = NULL,
  omega = 0.09,
  iiv = NULL,
  error = c("combined", "proportional", "additive"),
  sigma = c(prop = 0.0225, add = 0.0025),
  method = c("FOCEI", "FOCE", "IMP", "SAEM", "SAEM_IMP"),
  tol = 9L,
  npde = TRUE,
  simulate = FALSE,
  nsub = 1L,
  sim_seed = 12345L,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- structure:

  Run name of a structure of
  [`nm_sim_library()`](https://nskoch.github.io/nmpilot/reference/nm_sim_library.md),
  e.g. `"po_ka_alag_2cpt"`.

- output_file:

  File to write; `NULL` returns the lines only.

- data:

  Path of the dataset (its first line gives the columns of `$INPUT`), or
  a character vector of column names.

- data_name:

  Name written in `$DATA` (default: file name of `data`).

- rate:

  Column read as `RATE`. Default: the column `RATE`, otherwise the
  column used by the library dataset of the structure (`RD1`, `RIV`,
  `RK0`, `RSPL`). For a structure without zero-order input or infusion,
  the rate columns are dropped.

- drop:

  Other columns written `=DROP` (e.g. character columns).

- theta_init:

  Named initial values of the structural parameters (names as in the
  catalogue column `parameters`); default: typical values of the
  library.

- theta_fix:

  Names of structural parameters whose `$THETA` is fixed (`FIX`) at its
  initial value (`theta_init`, otherwise the typical value of the
  library), e.g. `"FM"` for a parent-metabolite structure. Their ETA is
  kept.

- omega:

  Variance of the ETAs: one value for all, or a named vector by
  parameter (missing parameters keep 0.09).

- iiv:

  Names of the parameters that keep an interindividual variability; the
  ETAs of the other parameters are written `$OMEGA 0 FIX`. `NULL`
  (default): every parameter has an ETA. Fewer ETAs often help when the
  structure has many parameters and the data are limited (e.g.
  `iiv = c("CL", "V1", "KA")`).

- error:

  `"combined"` (default), `"proportional"` or `"additive"`; the absent
  component is fixed to 0.

- sigma:

  Named initial residual variances `c(prop = , add = )`.

- method:

  `"FOCEI"` (default), `"FOCE"`, `"IMP"`, `"SAEM"` or `"SAEM_IMP"`
  (SAEM, then an IMP step with `EONLY=1` that gives the objective
  function, the marginal likelihood, and the individual OFVs);
  `$COVARIANCE` is written for FOCE and FOCEI. FOCE, FOCEI and IMP are
  written with `NOABORT`: NONMEM goes on when the individual Hessian of
  one subject is not positive definite (frequent with lag times).

- tol:

  Relative tolerance of the ODE solver (`ADVAN13 TOL=`), a whole number
  from 1 to 15 (default 9, as in the library). A larger value (e.g. 12)
  can help with discontinuous inputs such as the gallbladder emptying of
  the enterohepatic structures.

- npde:

  Logical. NPDE in the `sdtab` table (300 simulations of the model per
  subject; set `FALSE` to save time).

- simulate:

  Logical. Write a simulation control stream
  (`$SIMULATION (sim_seed) ONLYSIM SUBPROBLEMS=nsub`, `REP = IREP`,
  table `simtab`) instead of an estimation control stream.

- nsub, sim_seed:

  Number of replicates and seed, with `simulate = TRUE`.

- overwrite:

  Logical. Replace an existing `output_file`.

- verbose:

  Logical. Print a message when the file is written.

## Value

An object of class `nm_ctl` (the lines of the control stream), invisibly
when `output_file` is given.

## Details

Choose the structure by its run name in the catalogue of the library
(`nm_sim_library()$catalogue`, column `run`, description in column
`description`), e.g. `"po_savic_2cpt"`.

The dataset must contain `ID`, `TIME`, `AMT`, `DV` and `EVID` or `MDV`;
its columns are written in `$INPUT` in their order. Some structures need
more:

- a rate column, read as `RATE`, for a modelled zero-order input
  (`RATE = -2` for a duration D1 or DZO, `-1` for a rate K0) or an
  infusion: structures `po_d1_*`, `po_k0_*`, `po_seq_*`, `po_mixed_*`
  (second dose record), `iv_*` (infusion, except bolus), `ivpo_*`;

- `CMT` for the dose split between two compartments (`po_mixed_*`: the
  same dose in compartment 1 and in compartment 2 with `RATE = -2`;
  `po_dualka_*`: compartments 1 and 2; the fractions are `F1 = FR` and
  `F2 = 1 - FR`) and for the IV then oral design (`ivpo_*`: IV in
  compartment 2, oral in compartment 1);

- `DVID` for parent-metabolite structures (1 parent, 2 metabolite);

- `DOSE` (dose amount on every record) for the Savic and Weibull input
  functions, written for a single dose at time 0.

Parent-metabolite structures: when only the parent and the metabolite
are measured (no dose of metabolite), the fraction metabolised `FM` and
the metabolite volume `VM` cannot be estimated separately (only their
ratio is identifiable): fix one of them, e.g. `theta_fix = "FM"`, or
bring external information.

Other structures assume as in the library a single dose at time 0
(enterohepatic recirculation: gallbladder emptied at 4 h and 10 h).
Units: dose mg, time h, volume L, concentration mg/L (default initial
values of the library).

## See also

[`nm_sim_library()`](https://nskoch.github.io/nmpilot/reference/nm_sim_library.md)
(catalogue of the structures, simulated datasets),
[`nm_write_ctl()`](https://nskoch.github.io/nmpilot/reference/nm_write_ctl.md),
[`nm_run()`](https://nskoch.github.io/nmpilot/reference/nm_run.md).

## Examples

``` r
d <- tempfile("libctl"); dir.create(d)
lib <- nm_sim_library(d, models = c("po_savic_2cpt", "po_mixed_1cpt"), verbose = FALSE)
# estimation, on the dataset written by nm_sim_library()
ctl <- nm_write_lib_ctl("po_savic_2cpt", data = file.path(d, "sim_lib.csv"))
ctl
#> $PROBLEM po_savic_2cpt: PO transit absorption, Savic model with continuous NN (MTT, NN) + KA, 2-cpt, linear elimination
#> ; Written by nm_write_lib_ctl() (nmpilot): structure po_savic_2cpt of nm_sim_library()
#> ; Units: dose mg, time h, volume L, concentration mg/L
#> $INPUT ID TIME AMT RD1=DROP RIV=DROP RK0=DROP DV MDV EVID CMT DOSE
#> $DATA sim_lib.csv IGNORE=@
#> $SUBROUTINES ADVAN13 TOL=9
#> $MODEL
#>   COMP=(DEPOT,DEFDOSE)
#>   COMP=(CENTRAL,DEFOBS)
#>   COMP=(PERIPH1)
#> 
#> $PK
#>   TVCL   = THETA(1)
#>   CL     = TVCL*EXP(ETA(1))
#>   TVV1   = THETA(2)
#>   V1     = TVV1*EXP(ETA(2))
#>   TVQ2   = THETA(3)
#>   Q2     = TVQ2*EXP(ETA(3))
#>   TVV2   = THETA(4)
#>   V2     = TVV2*EXP(ETA(4))
#>   TVMTT  = THETA(5)
#>   MTT    = TVMTT*EXP(ETA(5))
#>   TVNN   = THETA(6)
#>   NN     = TVNN*EXP(ETA(6))
#>   TVKA   = THETA(7)
#>   KA     = TVKA*EXP(ETA(7))
#>   F1     = 0      ; dose enters through the transit input function
#>   PODOS  = DOSE
#>   KTRS   = (NN + 1)/MTT
#>   LNFAC  = LOG(2.5066283) + (NN + 0.5)*LOG(NN) - NN
#> 
#> $DES
#>   CP = A(2)/V1
#>   INPT = 0
#>   IF (T.GT.0) INPT = EXP(LOG(PODOS) + LOG(KTRS) + NN*LOG(KTRS*T) - KTRS*T - LNFAC)
#>   DADT(1) = INPT - KA*A(1)
#>   DADT(2) = KA*A(1) - CL*CP - Q2/V1*A(2) + Q2/V2*A(3)
#>   DADT(3) = Q2/V1*A(2) - Q2/V2*A(3)
#> 
#> $ERROR
#>   IPRED = A(2)/V1
#>   W     = SQRT(IPRED**2*SIGMA(1,1) + SIGMA(2,2))
#>   IF (W.EQ.0) W = 1
#>   IRES  = DV - IPRED
#>   IWRES = IRES/W
#>   Y     = IPRED*(1 + EPS(1)) + EPS(2)
#> 
#> $THETA (0, 3)   ; CL (L/h)
#> $THETA (0, 20)   ; V1 (L)
#> $THETA (0, 30)   ; Q2 (L/h)
#> $THETA (0, 40)   ; V2 (L)
#> $THETA (0, 1.5)   ; MTT (h)
#> $THETA (0, 3.5)   ; NN (-)
#> $THETA (0, 1)   ; KA (1/h)
#> $OMEGA 0.09       ; IIV CL
#> $OMEGA 0.09       ; IIV V1
#> $OMEGA 0.09       ; IIV Q2
#> $OMEGA 0.09       ; IIV V2
#> $OMEGA 0.09       ; IIV MTT
#> $OMEGA 0.09       ; IIV NN
#> $OMEGA 0.09       ; IIV KA
#> $SIGMA 0.0225     ; proportional error (15 %)
#> $SIGMA 0.0025     ; additive error (SD 0.05 mg/L)
#> 
#> $ESTIMATION METHOD=COND INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
#> $COVARIANCE PRINT=E MATRIX=S
#> 
#> $TABLE ID TIME AMT EVID MDV CMT DV PRED IPRED RES IRES WRES IWRES CWRES NPDE ESAMPLE=300 SEED=12345 NOAPPEND NOPRINT ONEHEADER FILE=sdtab
#> $TABLE ID CL V1 Q2 V2 MTT NN KA ETA1 ETA2 ETA3 ETA4 ETA5 ETA6 ETA7 FIRSTONLY NOPRINT NOAPPEND ONEHEADER FILE=patab
# simulation, other initial values, proportional error
nm_write_lib_ctl("po_mixed_1cpt", file.path(d, "sim_mixed.ctl"),
                 data = file.path(d, "sim_split.csv"), theta_init = c(FR = 0.4),
                 error = "proportional", simulate = TRUE, nsub = 50)
#> Control stream written: /tmp/Rtmp07sNo8/libctl18a72bc78574/sim_mixed.ctl
unlink(d, recursive = TRUE)
```
