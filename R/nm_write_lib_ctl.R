# =============================================================================
# nm_write_lib_ctl.R
# Estimation or simulation control stream, for the user's dataset, of any of
# the 109 structures of nm_sim_library().
# =============================================================================

# Columns of the library datasets read as RATE by some structures.
.nm_lib_rate_names <- c("RATE", "RD1", "RIV", "RK0", "RSPL")

# Data items each structure needs besides ID, TIME, AMT, DV and EVID/MDV.
.nm_lib_needs <- function(run, parts) {
  list(rate = !is.null(parts$rate_col),
       cmt  = grepl("^(po_mixed|po_dualka|ivpo)_", run),
       dvid = isTRUE(parts$metab),
       dose = grepl("^(po_savic|po_weibull)_", run))
}

#' Write a control stream for a structure of the simulation library
#'
#' Writes an estimation control stream (default) or a simulation control
#' stream, for your own dataset, for any of the 109 PK structures of
#' [nm_sim_library()]: first-order, zero-order (duration or rate), transit,
#' Savic, Weibull, saturable, sequential, mixed and dual absorption, lag
#' times, enterohepatic recirculation, IV bolus and infusion, IV then oral
#' dose in the same subject; linear, Michaelis-Menten, mixed,
#' auto-induction, TMDD (QSS), peripheral elimination, saturable protein
#' binding, parent-metabolite; 1, 2 or 3 compartments. The model code
#' (`$MODEL`, `$PK`, `$DES`, `$ERROR`) is the code of the library, run with
#' NONMEM 7.6 for the 109 structures. For the standard models, and for
#' covariates, MU referencing, IOV or BLQ data, use [nm_write_ctl()].
#'
#' Choose the structure by its run name in the catalogue of the library
#' (`nm_sim_library()$catalogue`, column `run`, description in column
#' `description`), e.g. `"po_savic_2cpt"`.
#'
#' The dataset must contain `ID`, `TIME`, `AMT`, `DV` and `EVID` or `MDV`;
#' its columns are written in `$INPUT` in their order. Some structures need
#' more:
#' * a rate column, read as `RATE`, for a modelled zero-order input
#'   (`RATE = -2` for a duration D1 or DZO, `-1` for a rate K0) or an
#'   infusion: structures `po_d1_*`, `po_k0_*`, `po_seq_*`, `po_mixed_*`
#'   (second dose record), `iv_*` (infusion, except bolus), `ivpo_*`;
#' * `CMT` for the dose split between two compartments (`po_mixed_*`: the
#'   same dose in compartment 1 and in compartment 2 with `RATE = -2`;
#'   `po_dualka_*`: compartments 1 and 2; the fractions are `F1 = FR` and
#'   `F2 = 1 - FR`) and for the IV then oral design (`ivpo_*`: IV in
#'   compartment 2, oral in compartment 1);
#' * `DVID` for parent-metabolite structures (1 parent, 2 metabolite);
#' * `DOSE` (dose amount on every record) for the Savic and Weibull input
#'   functions, written for a single dose at time 0.
#'
#' Parent-metabolite structures: when only the parent and the metabolite are
#' measured (no dose of metabolite), the fraction metabolised `FM` and the
#' metabolite volume `VM` cannot be estimated separately (only their ratio
#' is identifiable): fix one of them, e.g. `theta_fix = "FM"`, or bring
#' external information.
#'
#' Other structures assume as in the library a single dose at time 0
#' (enterohepatic recirculation: gallbladder emptied at 4 h and 10 h).
#' Units: dose mg, time h, volume L, concentration mg/L (default initial
#' values of the library).
#'
#' @param structure Run name of a structure of [nm_sim_library()], e.g.
#'   `"po_ka_alag_2cpt"`.
#' @param output_file File to write; `NULL` returns the lines only.
#' @param data Path of the dataset (its first line gives the columns of
#'   `$INPUT`), or a character vector of column names.
#' @param data_name Name written in `$DATA` (default: file name of `data`).
#' @param rate Column read as `RATE`. Default: the column `RATE`, otherwise
#'   the column used by the library dataset of the structure (`RD1`, `RIV`,
#'   `RK0`, `RSPL`). For a structure without zero-order input or infusion,
#'   the rate columns are dropped.
#' @param drop Other columns written `=DROP` (e.g. character columns).
#' @param theta_init Named initial values of the structural parameters
#'   (names as in the catalogue column `parameters`); default: typical
#'   values of the library.
#' @param theta_fix Names of structural parameters whose `$THETA` is fixed
#'   (`FIX`) at its initial value (`theta_init`, otherwise the typical value
#'   of the library), e.g. `"FM"` for a parent-metabolite structure. Their
#'   ETA is kept.
#' @param omega Variance of the ETAs: one value for all, or a named vector
#'   by parameter (missing parameters keep 0.09).
#' @param iiv Names of the parameters that keep an interindividual
#'   variability; the ETAs of the other parameters are written
#'   `$OMEGA 0 FIX`. `NULL` (default): every parameter has an ETA. Fewer
#'   ETAs often help when the structure has many parameters and the data are
#'   limited (e.g. `iiv = c("CL", "V1", "KA")`).
#' @param error `"combined"` (default), `"proportional"` or `"additive"`;
#'   the absent component is fixed to 0.
#' @param sigma Named initial residual variances `c(prop = , add = )`.
#' @param method `"FOCEI"` (default), `"FOCE"`, `"IMP"`, `"SAEM"` or
#'   `"SAEM_IMP"` (SAEM, then an IMP step with `EONLY=1` that gives the
#'   objective function, the marginal likelihood, and the individual OFVs);
#'   `$COVARIANCE` is written for FOCE and FOCEI. FOCE, FOCEI and IMP are
#'   written with `NOABORT`: NONMEM goes on when the individual Hessian of
#'   one subject is not positive definite (frequent with lag times).
#' @param tol Relative tolerance of the ODE solver (`ADVAN13 TOL=`), a whole
#'   number from 1 to 15 (default 9, as in the library). A larger value
#'   (e.g. 12) can help with discontinuous inputs such as the gallbladder
#'   emptying of the enterohepatic structures.
#' @param npde Logical. NPDE in the `sdtab` table (300 simulations of the
#'   model per subject; set `FALSE` to save time).
#' @param simulate Logical. Write a simulation control stream
#'   (`$SIMULATION (sim_seed) ONLYSIM SUBPROBLEMS=nsub`, `REP = IREP`,
#'   table `simtab`) instead of an estimation control stream.
#' @param nsub,sim_seed Number of replicates and seed, with
#'   `simulate = TRUE`.
#' @param overwrite Logical. Replace an existing `output_file`.
#' @param verbose Logical. Print a message when the file is written.
#'
#' @return An object of class `nm_ctl` (the lines of the control stream),
#'   invisibly when `output_file` is given.
#'
#' @seealso [nm_sim_library()] (catalogue of the structures, simulated
#'   datasets), [nm_write_ctl()], [nm_run()].
#'
#' @examples
#' d <- tempfile("libctl"); dir.create(d)
#' lib <- nm_sim_library(d, models = c("po_savic_2cpt", "po_mixed_1cpt"), verbose = FALSE)
#' # estimation, on the dataset written by nm_sim_library()
#' ctl <- nm_write_lib_ctl("po_savic_2cpt", data = file.path(d, "sim_lib.csv"))
#' ctl
#' # simulation, other initial values, proportional error
#' nm_write_lib_ctl("po_mixed_1cpt", file.path(d, "sim_mixed.ctl"),
#'                  data = file.path(d, "sim_split.csv"), theta_init = c(FR = 0.4),
#'                  error = "proportional", simulate = TRUE, nsub = 50)
#' unlink(d, recursive = TRUE)
#' @export
nm_write_lib_ctl <- function(structure,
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
                             verbose = TRUE) {
  error <- match.arg(error); method <- match.arg(method)
  g <- .nm_sim_g

  # ---- structure ------------------------------------------------------------------
  tv <- .nm_sim_tv_default()
  s <- list(tv = tv, doses = 100, n_per_dose = 1L, times = c(0, 1), nsub = 1L,
            seed = 1L, omega = 0.09, sigma = c(prop = 0.0225, add = 0.0025), t_po2 = 168)
  models <- .nm_sim_build(s)
  if (!is.character(structure) || length(structure) != 1L || is.na(structure))
    stop("`structure` must be one run name of nm_sim_library()$catalogue.")
  if (!structure %in% names(models)) {
    near <- agrep(structure, names(models), max.distance = 0.2, value = TRUE)
    stop("Unknown `structure` '", structure, "'.",
         if (length(near)) paste0(" Did you mean: ", paste(head(near, 5), collapse = ", "), "?"),
         " See nm_sim_library()$catalogue$run.")
  }
  pt <- models[[structure]]$parts
  pars <- pt$pars

  # ---- arguments ------------------------------------------------------------------------
  for (a in c("npde", "simulate", "overwrite", "verbose"))
    if (!is.logical(get(a)) || length(get(a)) != 1L || is.na(get(a)))
      stop("`", a, "` must be TRUE or FALSE.")
  nsub <- as.integer(nsub); sim_seed <- as.integer(sim_seed)
  if (length(nsub) != 1L || is.na(nsub) || nsub < 1L) stop("`nsub` must be a positive integer.")
  if (length(sim_seed) != 1L || is.na(sim_seed) || sim_seed < 1L)
    stop("`sim_seed` must be a positive integer.")
  if (!is.null(theta_init)) {
    if (!is.numeric(theta_init) || is.null(names(theta_init)) || any(!nzchar(names(theta_init))))
      stop("`theta_init` must be a named numeric vector.")
    bad <- setdiff(names(theta_init), pars)
    if (length(bad)) stop("`theta_init`: parameter(s) not in ", structure, ": ",
                          paste(bad, collapse = ", "), ". Parameters: ",
                          paste(pars, collapse = ", "), ".")
    if (any(!is.finite(theta_init) | theta_init <= 0)) stop("`theta_init` values must be positive.")
    lg <- intersect(names(theta_init), .nm_sim_logit)
    if (length(lg) && any(theta_init[lg] >= 1)) stop("Fractions (", paste(lg, collapse = ", "),
                                                     ") must be below 1.")
    for (p in names(theta_init)) tv[[p]][1] <- theta_init[[p]]
  }
  if (!is.null(theta_fix)) {
    if (!is.character(theta_fix) || anyNA(theta_fix))
      stop("`theta_fix` must be a character vector of parameter names.")
    bad <- setdiff(theta_fix, pars)
    if (length(bad)) stop("`theta_fix`: parameter(s) not in ", structure, ": ",
                          paste(bad, collapse = ", "), ". Parameters: ",
                          paste(pars, collapse = ", "), ".")
    if (simulate) message("`theta_fix` has no effect on a simulation control stream.")
  }
  om <- stats::setNames(rep(0.09, length(pars)), pars)
  if (!is.numeric(omega) || any(!is.finite(omega) | omega < 0))
    stop("`omega` must be non-negative variance(s).")
  if (is.null(names(omega))) {
    if (length(omega) != 1L) stop("`omega` must be one value or a named vector.")
    om[] <- omega
  } else {
    bad <- setdiff(names(omega), pars)
    if (length(bad)) stop("`omega`: parameter(s) not in ", structure, ": ", paste(bad, collapse = ", "), ".")
    om[names(omega)] <- omega
  }
  if (!is.null(iiv)) {
    if (!is.character(iiv) || anyNA(iiv))
      stop("`iiv` must be a character vector of parameter names (or NULL for all).")
    bad <- setdiff(iiv, pars)
    if (length(bad)) stop("`iiv`: parameter(s) not in ", structure, ": ",
                          paste(bad, collapse = ", "), ". Parameters: ",
                          paste(pars, collapse = ", "), ".")
  }
  no_iiv <- if (is.null(iiv)) character(0) else setdiff(pars, iiv)
  tol <- suppressWarnings(as.integer(tol))
  if (length(tol) != 1L || is.na(tol) || tol < 1L || tol > 15L)
    stop("`tol` must be a whole number from 1 to 15.")
  if (is.null(names(sigma)) || !all(c("prop", "add") %in% names(sigma)) ||
      any(!is.finite(sigma[c("prop", "add")]) | sigma[c("prop", "add")] < 0))
    stop("`sigma` must be a named vector c(prop = , add = ) of non-negative variances.")
  if (error == "combined" && any(sigma[c("prop", "add")] <= 0))
    stop("With error = \"combined\", both `sigma` values must be positive.")

  # ---- dataset and $INPUT -----------------------------------------------------------
  if (missing(data) || is.null(data)) stop("`data` (path of the dataset, or its column names) is needed.")
  headers <- .nm_ctl_headers(data)
  if (!length(headers)) stop("No column names found in `data`.")
  if (is.null(data_name))
    data_name <- if (length(data) == 1L && file.exists(data)) basename(data) else "data.csv"
  ignore_char <- .nm_ctl_ignore_char(headers, default = "@")
  hu <- toupper(headers)
  hu[1] <- if (nchar(hu[1]) >= 2L && substring(hu[1], 2L) == "ID" && !hu[1] %in% "ID") "ID" else hu[1]
  need <- .nm_lib_needs(structure, pt)
  miss <- setdiff(c("ID", "TIME", "AMT", "DV"), hu)
  if (!any(c("EVID", "MDV") %in% hu)) miss <- c(miss, "EVID or MDV")
  if (need$cmt && !"CMT" %in% hu) miss <- c(miss, "CMT")
  if (need$dvid && !"DVID" %in% hu) miss <- c(miss, "DVID")
  if (need$dose && !"DOSE" %in% hu) miss <- c(miss, "DOSE")
  if (need$rate) {
    if (is.null(rate)) rate <- if ("RATE" %in% hu) headers[hu == "RATE"][1] else
      if (pt$rate_col %in% headers) pt$rate_col else NULL
    if (is.null(rate)) miss <- c(miss, paste0("a rate column (RATE or `rate`; ",
                                              pt$rate_col, " in the library dataset)"))
  } else if (!is.null(rate)) {
    stop("Structure ", structure, " has no zero-order input or infusion: do not give `rate`.")
  }
  if (length(miss)) stop("Columns needed by ", structure, " missing from `data`: ",
                         paste(miss, collapse = ", "), ". See ?nm_write_lib_ctl.")
  if (!is.null(rate) && !rate %in% headers) stop("`rate`: column '", rate, "' is not in `data`.")
  if (!is.null(drop) && length(setdiff(drop, headers)))
    stop("`drop`: column(s) not in `data`: ", paste(setdiff(drop, headers), collapse = ", "), ".")
  labs <- vapply(seq_along(headers), function(k) {
    h <- headers[k]
    if (!is.null(rate) && h == rate) return("RATE")
    if (toupper(h) %in% .nm_lib_rate_names || h %in% drop) return(paste0(h, "=DROP"))
    if (k == 1L && hu[1] == "ID") return("ID")
    h
  }, character(1))
  input_line <- paste("$INPUT", paste(labs, collapse = " "))
  data_line <- sprintf("$DATA %s IGNORE=%s", data_name, ignore_char)
  present <- function(x) x %in% labs

  # ---- $ERROR -----------------------------------------------------------------------------
  w_lines <- if (pt$metab) c(
    "  IF (DVID.EQ.2) THEN", "    W = SQRT(IPRED**2*SIGMA(3,3) + SIGMA(4,4))",
    "  ELSE", "    W = SQRT(IPRED**2*SIGMA(1,1) + SIGMA(2,2))", "  ENDIF") else
    "  W     = SQRT(IPRED**2*SIGMA(1,1) + SIGMA(2,2))"
  err_lines <- c(w_lines, "  IF (W.EQ.0) W = 1", "  IRES  = DV - IPRED", "  IWRES = IRES/W",
                 .nm_sim_y_lines(pt$metab), if (simulate) "  REP   = IREP")

  # ---- $THETA, $OMEGA, $SIGMA -------------------------------------------------------------
  th <- vapply(pars, function(p) {
    v <- g(tv[[p]][1]); u <- tv[[p]][2]
    if (p %in% theta_fix && !simulate) paste0("$THETA ", v, " FIX   ; ", p, " (", u, ")") else
    if (p %in% .nm_sim_logit) paste0("$THETA (0, ", v, ", 1)   ; ", p, " (", u, ")")
    else paste0("$THETA (0, ", v, ")   ; ", p, " (", u, ")")
  }, character(1), USE.NAMES = FALSE)
  omg <- ifelse(pars %in% no_iiv,
                paste0("$OMEGA 0 FIX       ; IIV ", pars, " (none)"),
                paste0("$OMEGA ", vapply(om, g, character(1)), "       ; IIV ", pars))
  sg <- function(type, label) {
    if (type == "prop") {
      if (error == "additive") return(paste0("$SIGMA 0 FIX     ; ", label, "proportional error (absent)"))
      paste0("$SIGMA ", g(sigma[["prop"]]), "     ; ", label, "proportional error",
             if (!nzchar(label)) paste0(" (", g(round(100 * sqrt(sigma[["prop"]]), 1)), " %)"))
    } else {
      if (error == "proportional") return(paste0("$SIGMA 0 FIX     ; ", label, "additive error (absent)"))
      paste0("$SIGMA ", g(sigma[["add"]]), "     ; ", label, "additive error",
             if (!nzchar(label)) paste0(" (SD ", g(signif(sqrt(sigma[["add"]]), 3)), " mg/L)"))
    }
  }
  sig <- c(sg("prop", ""), sg("add", ""),
           if (pt$metab) c(sg("prop", "metabolite, "), sg("add", "metabolite, ")))

  # ---- $ESTIMATION / $SIMULATION, $TABLE --------------------------------------------------
  base_cl <- " MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT"
  if (simulate) {
    est <- sprintf("$SIMULATION (%d) ONLYSIM SUBPROBLEMS=%d", sim_seed, nsub)
    cov <- NULL
  } else {
    est <- switch(method,
      "FOCE"  = paste0("$ESTIMATION METHOD=COND", base_cl),
      "FOCEI" = paste0("$ESTIMATION METHOD=COND INTERACTION", base_cl),
      "IMP"   = "$ESTIMATION METHOD=IMP INTERACTION PRINT=5 ISAMPLE=300 NITER=50 NOABORT",
      "SAEM"  = "$ESTIMATION METHOD=SAEM INTERACTION PRINT=50 NBURN=2000 NITER=1000 ISAMPLE=2",
      "SAEM_IMP" = c("$ESTIMATION METHOD=SAEM INTERACTION PRINT=50 NBURN=2000 NITER=1000 ISAMPLE=2",
                     "$ESTIMATION METHOD=IMP INTERACTION EONLY=1 NITER=5 ISAMPLE=3000 PRINT=1 NOABORT"))
    cov <- if (method %in% c("FOCE", "FOCEI")) "$COVARIANCE PRINT=E MATRIX=S" else NULL
  }
  items <- c("ID", "TIME", intersect(c("AMT", "EVID", "MDV", "CMT"), labs),
             if (present("DVID")) "DVID", if (present("PER")) "PER", "DV")
  sdtab <- if (simulate)
    paste("$TABLE", paste(c("REP", items, "PRED", "IPRED"), collapse = " "),
          "NOPRINT NOAPPEND ONEHEADERALL FILE=simtab") else
    paste(c("$TABLE", items, "PRED", "IPRED", "RES", "IRES", "WRES", "IWRES", "CWRES",
            if (npde) c("NPDE", "ESAMPLE=300 SEED=12345"),
            "NOAPPEND NOPRINT ONEHEADER FILE=sdtab"), collapse = " ")
  patab <- paste("$TABLE ID", paste(pars, collapse = " "),
                 paste0("ETA", seq_along(pars), collapse = " "),
                 "FIRSTONLY NOPRINT NOAPPEND ONEHEADER FILE=patab")

  lines <- c(
    paste0("$PROBLEM ", structure, ": ", pt$desc, if (simulate) " (simulation)" else ""),
    paste0("; Written by nm_write_lib_ctl() (nmpilot): structure ", structure,
           " of nm_sim_library()"),
    "; Units: dose mg, time h, volume L, concentration mg/L",
    input_line, data_line,
    sub("ADVAN13 TOL=9", paste0("ADVAN13 TOL=", tol),
        .nm_sim_body(pt$comps, pars, pt$pk_extra, pt$des, pt$err), fixed = TRUE),
    err_lines, "",
    th, omg, sig, "",
    est, cov, "",
    sdtab, patab)
  .nm_ctl_output(lines, file = output_file, overwrite = overwrite, verbose = verbose)
}
