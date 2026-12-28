# =============================================================================
# nm_sim_library.R
# Library of simulation control streams: 109 PK structures (absorption,
# disposition, elimination), the matching datasets and a catalogue, with an
# optional launch through nm_run() and plots of the mean simulated profiles.
# =============================================================================


# =============================================================================
# Internal helpers: settings and typical values
# =============================================================================

# Typical values of every structural parameter: value and unit.
.nm_sim_tv_default <- function() {
  list(
    CL = c(3, "L/h"), V1 = c(20, "L"), Q2 = c(30, "L/h"), V2 = c(40, "L"),
    Q3 = c(5, "L/h"), V3 = c(400, "L"), KA = c(1, "1/h"), D1 = c(2, "h"),
    KTR = c(3, "1/h"), VMAX = c(6, "mg/h"), KM = c(2, "mg/L"),
    TLAG = c(0.5, "h"), K0 = c(50, "mg/h"),
    DZO = c(1, "h"), FR = c(0.6, "fraction"), KA2 = c(1, "1/h"),
    TLAG2 = c(3, "h"), MTT = c(1.5, "h"), NN = c(3.5, "-"),
    WBTD = c(1.5, "h"), WBSH = c(2, "-"), VMXA = c(100, "mg/h"),
    KMA = c(100, "mg"), CLB = c(1, "L/h"), KEMP = c(4, "1/h"),
    CLL = c(1.5, "L/h"), VMXL = c(3, "mg/h"), CL0 = c(3, "L/h"),
    KENZ = c(0.3, "1/h"), EMAX = c(2, "-"), EC50 = c(2, "mg/L"),
    KINT = c(0.5, "1/h"), KSS = c(1, "mg/L"), KDEG = c(0.2, "1/h"),
    RBASE = c(2, "mg/L"), CLP = c(3, "L/h"),
    CLU = c(33, "L/h"), BMAX = c(10, "mg/L"), KD = c(1, "mg/L"),
    FM = c(0.5, "fraction"), CLM = c(5, "L/h"), VM = c(30, "L"),
    FBIO = c(0.6, "fraction")
  )
}
.nm_sim_logit <- c("FR", "FM", "FBIO")

.nm_sim_g <- function(x) sprintf("%g", as.numeric(x))
.nm_sim_lpad <- function(x, w) sprintf(paste0("%-", w, "s"), x)


# =============================================================================
# Internal helpers: datasets
# =============================================================================

.nm_sim_inputs <- list(
  sim.csv       = c("ID", "TIME", "AMT", "RD1", "RIV", "DV", "MDV", "EVID", "CMT", "DOSE"),
  sim_lib.csv   = c("ID", "TIME", "AMT", "RD1", "RIV", "RK0", "DV", "MDV", "EVID", "CMT", "DOSE"),
  sim_split.csv = c("ID", "TIME", "AMT", "RSPL", "DV", "MDV", "EVID", "CMT", "DOSE"),
  sim_metab.csv = c("ID", "TIME", "AMT", "RIV", "DV", "MDV", "EVID", "CMT", "DVID", "DOSE"),
  sim_ivpo.csv  = c("ID", "TIME", "AMT", "RATE", "DV", "MDV", "EVID", "CMT", "DOSE", "PER")
)
.nm_sim_rate_cols <- c("RD1", "RIV", "RK0", "RSPL", "RATE")

# Lines of one dataset (header included). Each subject has observation
# records at `times` and dose records at the dose times (0, ii, 2 ii, ... for
# n_doses doses); at equal times the observation comes first (trough). With
# a single dose the records are those of the library: pre-dose observation
# at 0, dose at 0, observations.
.nm_sim_dataset <- function(name, s) {
  g <- .nm_sim_g
  row <- function(...) paste(c(...), collapse = ",")
  ids <- seq_len(length(s$doses) * s$n_per_dose)
  dose <- rep(s$doses, each = s$n_per_dose)
  n_doses <- if (is.null(s$n_doses)) 1L else s$n_doses
  ii <- if (is.null(s$ii)) 24 else s$ii
  dose_t <- (seq_len(n_doses) - 1L) * ii
  if (name == "sim_ivpo.csv") {
    obs_t <- g(s$times[-1])
    rec <- function(id, d)
      c(row(id, 0, 0, 0, 0, 0, 0, 0, d, 1),
        row(id, 0, d, g(d / 2), 0, 1, 1, 2, d, 1),
        vapply(obs_t, function(t) row(id, t, 0, 0, 0, 0, 0, 0, d, 1), ""),
        row(id, s$t_po2, 0, 0, 0, 0, 0, 0, d, 2),
        row(id, s$t_po2, d, 0, 0, 1, 1, 1, d, 2),
        vapply(g(s$t_po2 + s$times[-1]), function(t) row(id, t, 0, 0, 0, 0, 0, 0, d, 2), ""))
  } else {
    obs_rec <- switch(name,
      sim.csv       = function(id, t, d) row(id, t, 0, 0, 0, 0, 0, 0, 0, d),
      sim_lib.csv   = function(id, t, d) row(id, t, 0, 0, 0, 0, 0, 0, 0, 0, d),
      sim_split.csv = function(id, t, d) row(id, t, 0, 0, 0, 0, 0, 0, d),
      sim_metab.csv = function(id, t, d) c(row(id, t, 0, 0, 0, 0, 0, 0, 1, d),
                                           row(id, t, 0, 0, 0, 0, 0, 0, 2, d)))
    dose_rec <- switch(name,
      sim.csv       = function(id, t, d) row(id, t, d, -2, g(d / 2), 0, 1, 1, 1, d),
      sim_lib.csv   = function(id, t, d) row(id, t, d, -2, g(d / 2), -1, 0, 1, 1, 1, d),
      sim_split.csv = function(id, t, d) c(row(id, t, d, 0, 0, 1, 1, 1, d),
                                           row(id, t, d, -2, 0, 1, 1, 2, d)),
      sim_metab.csv = function(id, t, d) row(id, t, d, g(d / 2), 0, 1, 1, 1, 0, d))
    ev_t <- c(s$times, dose_t)
    ev_dose <- c(rep(FALSE, length(s$times)), rep(TRUE, length(dose_t)))
    o <- order(ev_t, ev_dose)
    ev_t <- ev_t[o]; ev_dose <- ev_dose[o]
    rec <- function(id, d)
      unlist(lapply(seq_along(ev_t), function(k)
        if (ev_dose[k]) dose_rec(id, g(ev_t[k]), d) else obs_rec(id, g(ev_t[k]), d)))
  }
  c(paste(.nm_sim_inputs[[name]], collapse = ","),
    unlist(lapply(seq_along(ids), function(i) rec(ids[i], dose[i]))))
}

# Structures written for a single dose at time 0 only: Savic and Weibull
# input functions (DOSE), enterohepatic recirculation (gallbladder emptied at
# 4 h and 10 h) and the IV then oral design.
.nm_sim_single_dose_only <- function(run) grepl("^(po_savic|po_weibull|po_ehc|ivpo)_", run)


# =============================================================================
# Internal helpers: control streams
# =============================================================================

.nm_sim_input_line <- function(data, rate_col) {
  cols <- .nm_sim_inputs[[data]]
  rc <- if (is.null(rate_col)) "" else rate_col
  out <- ifelse(cols %in% .nm_sim_rate_cols,
                ifelse(cols == rc, "RATE", paste0(cols, "=DROP")), cols)
  paste("$INPUT", paste(out, collapse = " "))
}

# $SUBROUTINES to the first lines of $ERROR (IPRED), shared by
# nm_sim_library() and nm_write_lib_ctl().
.nm_sim_body <- function(comps, pars, pk_extra, des, err) {
  lpad <- .nm_sim_lpad
  L <- c("$SUBROUTINES ADVAN13 TOL=9", "$MODEL")
  for (cp in comps) {
    opt <- if (nzchar(cp[2])) paste0(",", gsub(" ", ",", cp[2])) else ""
    L <- c(L, paste0("  COMP=(", cp[1], opt, ")"))
  }
  L <- c(L, "", "$PK")
  for (i in seq_along(pars)) {
    p <- pars[i]
    if (p %in% .nm_sim_logit) {
      L <- c(L, paste0("  TV", lpad(p, 5), "= THETA(", i, ")"),
             paste0("  LG", lpad(p, 5), "= LOG(TV", p, "/(1 - TV", p, ")) + ETA(", i, ")"),
             paste0("  ", lpad(p, 7), "= EXP(LG", p, ")/(1 + EXP(LG", p, "))"))
    } else {
      L <- c(L, paste0("  TV", lpad(p, 5), "= THETA(", i, ")"),
             paste0("  ", lpad(p, 7), "= TV", p, "*EXP(ETA(", i, "))"))
    }
  }
  c(L, if (length(pk_extra)) paste0("  ", pk_extra),
    "", "$DES", paste0("  ", des), "", "$ERROR", paste0("  ", err))
}

# Y with the combined residual error (EPS(3) and EPS(4) for the metabolite).
.nm_sim_y_lines <- function(metab) {
  if (metab) c("  IF (DVID.EQ.2) THEN", "    Y = IPRED*(1 + EPS(3)) + EPS(4)",
               "  ELSE", "    Y = IPRED*(1 + EPS(1)) + EPS(2)", "  ENDIF")
  else "  Y     = IPRED*(1 + EPS(1)) + EPS(2)"
}

# Lines of one control stream.
.nm_sim_ctl_lines <- function(run, desc, data, rate_col, comps, pars, pk_extra, des,
                              err, metab, s) {
  g <- .nm_sim_g
  L <- c(paste("$PROBLEM", desc),
         "; Simulation only: typical values = $THETA, IIV = $OMEGA, residual = $SIGMA",
         "; Units: dose mg, time h, volume L, concentration mg/L",
         .nm_sim_input_line(data, rate_col),
         paste0("$DATA ", data, " IGNORE=@"),
         .nm_sim_body(comps, pars, pk_extra, des, err),
         .nm_sim_y_lines(metab),
         "  REP   = IREP", "")
  for (p in pars) {
    v <- g(s$tv[[p]][1]); u <- s$tv[[p]][2]
    L <- c(L, if (p %in% .nm_sim_logit) paste0("$THETA (0, ", v, ", 1)   ; ", p, " (", u, ")")
              else paste0("$THETA (0, ", v, ")   ; ", p, " (", u, ")"))
  }
  L <- c(L, paste0("$OMEGA ", g(s$omega), "       ; IIV ", pars),
         paste0("$SIGMA ", g(s$sigma[["prop"]]), "     ; proportional error (",
                g(round(100 * sqrt(s$sigma[["prop"]]), 1)), " %)"),
         paste0("$SIGMA ", g(s$sigma[["add"]]), "     ; additive error (SD ",
                g(signif(sqrt(s$sigma[["add"]]), 3)), " mg/L)"))
  if (metab) {
    L <- c(L, paste0("$SIGMA ", g(s$sigma[["prop"]]), "     ; metabolite, proportional error"),
           paste0("$SIGMA ", g(s$sigma[["add"]]), "     ; metabolite, additive error"))
  }
  extra <- if (metab) " DVID" else if (data == "sim_ivpo.csv") " PER" else ""
  c(L, "", paste0("$SIMULATION (", s$seed, ") ONLYSIM SUBPROBLEMS=", s$nsub),
    paste0("$TABLE REP ID TIME DOSE EVID MDV", extra,
           " IPRED DV NOPRINT NOAPPEND ONEHEADERALL FILE=", run, ".tab"))
}

.nm_sim_disp_pars <- function(n) c("V1", if (n >= 2) c("Q2", "V2"), if (n >= 3) c("Q3", "V3"))

# Peripheral compartments from index `first`; flow = "amount" (exchange driven
# by A(cen)/V1) or "free" (driven by the free concentration CF).
.nm_sim_disposition <- function(n, cen, first, flow = "amount") {
  qv <- list(c("Q2", "V2"), c("Q3", "V3"))
  comps <- list(); cen_terms <- character(); lines <- character()
  for (k in seq_len(n - 1)) {
    Q <- qv[[k]][1]; V <- qv[[k]][2]; p <- first + k - 1
    comps[[k]] <- c(paste0("PERIPH", k), "")
    out <- if (flow == "amount") paste0(Q, "/V1*A(", cen, ")") else paste0(Q, "*CF")
    cen_terms <- c(cen_terms, paste("-", out), paste0("+ ", Q, "/", V, "*A(", p, ")"))
    lines <- c(lines, paste0("DADT(", p, ") = ", out, " - ", Q, "/", V, "*A(", p, ")"))
  }
  list(comps = comps, cen_terms = cen_terms, lines = lines)
}

.nm_sim_pre_comps <- function(pre) {
  comps <- lapply(seq_along(pre), function(i) c(pre[i], if (i == 1) "DEFDOSE" else ""))
  c(comps, list(c("CENTRAL", if (length(pre)) "DEFOBS" else "DEFDOSE DEFOBS")))
}

.nm_sim_transit_des <- function(k) {
  d <- "DADT(1) = -KTR*A(1)"
  for (i in seq_len(k)) {
    out <- if (i == k) "KA" else "KTR"
    d <- c(d, paste0("DADT(", i + 1, ") = KTR*A(", i, ") - ", out, "*A(", i + 1, ")"))
  }
  d
}

# All the models: named list of list(lines, data, meta).
.nm_sim_build <- function(s) {
  g <- .nm_sim_g
  models <- list()

  add <- function(run, desc, data, rate_col, comps, pars, pk_extra, des, err, meta,
                  metab = FALSE) {
    meta$run <- run
    meta$description <- desc
    meta$dataset <- data
    meta$n_compartments_ode <- length(comps)
    meta$parameters <- paste(vapply(pars, function(p)
      paste0(p, "=", g(s$tv[[p]][1]), " ", s$tv[[p]][2]), ""), collapse = "; ")
    meta$table <- paste0(run, ".reg/", run, ".tab")
    models[[run]] <<- list(
      lines = .nm_sim_ctl_lines(run, desc, data, rate_col, comps, pars, pk_extra, des,
                                err, metab, s),
      data = data, meta = meta,
      parts = list(desc = desc, data = data, rate_col = rate_col, comps = comps,
                   pars = pars, pk_extra = pk_extra, des = des, err = err, metab = metab))
  }
  meta_row <- function(point, family, route, absorption, n, elimination, special = "",
                       n_transit = 0, plot_group = family) {
    list(point = point, family = family, route = route, absorption = absorption,
         n_transit = n_transit, n_cpt = n, elimination = elimination,
         special = special, plot_group = paste(route, "|", plot_group))
  }
  simple <- function(run, desc, n, data = "sim_lib.csv", rate_col = NULL,
                     pre = character(), pre_des = character(), inflow = "",
                     in_pars = character(), elim = "CL*CP", el_pars = "CL",
                     pk_extra = character(), meta) {
    comps <- .nm_sim_pre_comps(pre)
    cen <- length(comps)
    dsp <- .nm_sim_disposition(n, cen, cen + 1)
    comps <- c(comps, dsp$comps)
    terms <- c(if (nzchar(inflow)) inflow, paste("-", elim), dsp$cen_terms)
    des <- c(paste0("CP = A(", cen, ")/V1"), pre_des,
             paste0("DADT(", cen, ") = ", paste(terms, collapse = " ")), dsp$lines)
    add(run, desc, data, rate_col, comps, c(el_pars, .nm_sim_disp_pars(n), in_pars),
        pk_extra, des, paste0("IPRED = A(", cen, ")/V1"), meta)
  }
  mm_e <- "VMAX*CP/(KM+CP)"; mm_p <- c("VMAX", "KM")
  d1_note <- "; zero-order input into CENTRAL: RATE = column RD1 (-2)"
  tdes <- .nm_sim_transit_des

  for (n in 1:3) {
    # ---- set 0: first-order, zero-order, transit, IV infusion (sim.csv) -------
    simple(paste0("po_ka_", n, "cpt"), paste0("PO first-order absorption (KA), ", n, "-cpt, linear elimination"),
           n, data = "sim.csv", pre = "DEPOT", pre_des = "DADT(1) = -KA*A(1)", inflow = "KA*A(1)",
           in_pars = "KA", meta = meta_row(0, "KA", "PO", "first-order", n, "linear"))
    simple(paste0("po_ka_mm_", n, "cpt"), paste0("PO first-order absorption (KA), ", n, "-cpt, Michaelis-Menten elimination"),
           n, data = "sim.csv", pre = "DEPOT", pre_des = "DADT(1) = -KA*A(1)", inflow = "KA*A(1)",
           in_pars = "KA", elim = mm_e, el_pars = mm_p,
           meta = meta_row(0, "KA + MM", "PO", "first-order", n, "Michaelis-Menten"))
    simple(paste0("po_d1_", n, "cpt"), paste0("PO zero-order absorption (D1), ", n, "-cpt, linear elimination"),
           n, data = "sim.csv", rate_col = "RD1", in_pars = "D1", pk_extra = d1_note,
           meta = meta_row(0, "D1", "PO", "zero-order (D1)", n, "linear"))
    for (k in 1:3) {
      simple(paste0("po_tr", k, "_", n, "cpt"),
             paste0("PO depot + ", k, " transit cpt (KTR) + KA, ", n, "-cpt, linear elimination"),
             n, data = "sim.csv", pre = c("DEPOT", paste0("TRANS", seq_len(k))),
             pre_des = tdes(k), inflow = paste0("KA*A(", k + 1, ")"), in_pars = c("KTR", "KA"),
             meta = meta_row(0, paste(k, "transit + KA"), "PO", paste(k, "transit + KA"), n, "linear",
                             n_transit = k))
    }
    simple(paste0("iv_", n, "cpt"), paste0("IV 2-h infusion, ", n, "-cpt, linear elimination"),
           n, data = "sim.csv", rate_col = "RIV",
           meta = meta_row(0, "IV infusion", "IV", "infusion 2 h", n, "linear"))
    simple(paste0("iv_mm_", n, "cpt"), paste0("IV 2-h infusion, ", n, "-cpt, Michaelis-Menten elimination"),
           n, data = "sim.csv", rate_col = "RIV", elim = mm_e, el_pars = mm_p,
           meta = meta_row(0, "IV infusion + MM", "IV", "infusion 2 h", n, "Michaelis-Menten"))

    # ---- set 1: Michaelis-Menten with zero-order and transit input ------------
    simple(paste0("po_d1_mm_", n, "cpt"), paste0("PO zero-order absorption (D1), ", n, "-cpt, Michaelis-Menten elimination"),
           n, rate_col = "RD1", in_pars = "D1", elim = mm_e, el_pars = mm_p, pk_extra = d1_note,
           meta = meta_row(1, "D1 + MM", "PO", "zero-order (D1)", n, "Michaelis-Menten"))
    for (k in 1:3) {
      simple(paste0("po_tr", k, "_mm_", n, "cpt"),
             paste0("PO depot + ", k, " transit cpt (KTR) + KA, ", n, "-cpt, Michaelis-Menten elimination"),
             n, pre = c("DEPOT", paste0("TRANS", seq_len(k))), pre_des = tdes(k),
             inflow = paste0("KA*A(", k + 1, ")"), in_pars = c("KTR", "KA"), elim = mm_e, el_pars = mm_p,
             meta = meta_row(1, paste(k, "transit + KA + MM"), "PO", paste(k, "transit + KA"), n,
                             "Michaelis-Menten", n_transit = k))
    }

    # ---- set 2: IV bolus, lag time, zero-order rate K0 -------------------------
    simple(paste0("iv_bolus_", n, "cpt"), paste0("IV bolus, ", n, "-cpt, linear elimination"), n,
           meta = meta_row(2, "IV bolus", "IV", "bolus", n, "linear"))
    simple(paste0("iv_bolus_mm_", n, "cpt"), paste0("IV bolus, ", n, "-cpt, Michaelis-Menten elimination"), n,
           elim = mm_e, el_pars = mm_p,
           meta = meta_row(2, "IV bolus + MM", "IV", "bolus", n, "Michaelis-Menten"))
    simple(paste0("po_ka_alag_", n, "cpt"),
           paste0("PO first-order absorption with lag time (KA, ALAG), ", n, "-cpt, linear elimination"),
           n, pre = "DEPOT", pre_des = "DADT(1) = -KA*A(1)", inflow = "KA*A(1)",
           in_pars = c("KA", "TLAG"), pk_extra = "ALAG1  = TLAG",
           meta = meta_row(2, "KA + lag", "PO", "first-order + lag", n, "linear"))
    simple(paste0("po_k0_", n, "cpt"),
           paste0("PO zero-order absorption, rate estimated (K0), ", n, "-cpt, linear elimination"),
           n, rate_col = "RK0", in_pars = "K0",
           pk_extra = "R1     = K0     ; zero-order rate into CENTRAL: RATE = column RK0 (-1)",
           meta = meta_row(2, "K0", "PO", "zero-order (K0 rate)", n, "linear"))

    # ---- set 3: absorption ------------------------------------------------------
    simple(paste0("po_d1_alag_", n, "cpt"),
           paste0("PO zero-order absorption (D1) with lag time, ", n, "-cpt, linear elimination"),
           n, rate_col = "RD1", in_pars = c("D1", "TLAG"), pk_extra = "ALAG1  = TLAG",
           meta = meta_row(3, "D1 + lag", "PO", "zero-order (D1) + lag", n, "linear"))
    simple(paste0("po_seq_", n, "cpt"),
           paste0("PO sequential zero-order (DZO) then first-order (KA) absorption, ", n, "-cpt, linear elimination"),
           n, rate_col = "RD1", pre = "DEPOT", pre_des = "DADT(1) = -KA*A(1)", inflow = "KA*A(1)",
           in_pars = c("DZO", "KA"), pk_extra = "D1     = DZO    ; zero-order input into DEPOT: RATE = column RD1 (-2)",
           meta = meta_row(3, "zero-order then KA", "PO", "sequential zero-order -> first-order", n, "linear"))
    simple(paste0("po_mixed_", n, "cpt"),
           paste0("PO parallel first-order (FR, KA) and zero-order (1-FR, DZO) absorption, ", n, "-cpt, linear elimination"),
           n, data = "sim_split.csv", rate_col = "RSPL", pre = "DEPOT",
           pre_des = "DADT(1) = -KA*A(1)", inflow = "KA*A(1)", in_pars = c("KA", "DZO", "FR"),
           pk_extra = c("F1     = FR", "F2     = 1 - FR",
                        "D2     = DZO    ; zero-order part into CENTRAL (2nd dose record, RSPL = -2)"),
           meta = meta_row(3, "mixed first/zero-order", "PO", "parallel first-order + zero-order", n, "linear"))
    simple(paste0("po_dualka_", n, "cpt"),
           paste0("PO two parallel first-order absorptions (KA; KA2 with lag), ", n, "-cpt, linear elimination"),
           n, data = "sim_split.csv", pre = c("DEPOT1", "DEPOT2"),
           pre_des = c("DADT(1) = -KA*A(1)", "DADT(2) = -KA2*A(2)"), inflow = "KA*A(1) + KA2*A(2)",
           in_pars = c("KA", "KA2", "TLAG2", "FR"),
           pk_extra = c("F1     = FR", "F2     = 1 - FR", "ALAG2  = TLAG2"),
           meta = meta_row(3, "dual first-order", "PO", "two parallel first-order (double peak)", n, "linear"))
    simple(paste0("po_savic_", n, "cpt"),
           paste0("PO transit absorption, Savic model with continuous NN (MTT, NN) + KA, ", n, "-cpt, linear elimination"),
           n, pre = "DEPOT",
           pre_des = c("INPT = 0",
                       "IF (T.GT.0) INPT = EXP(LOG(PODOS) + LOG(KTRS) + NN*LOG(KTRS*T) - KTRS*T - LNFAC)",
                       "DADT(1) = INPT - KA*A(1)"),
           inflow = "KA*A(1)", in_pars = c("MTT", "NN", "KA"),
           pk_extra = c("F1     = 0      ; dose enters through the transit input function",
                        "PODOS  = DOSE", "KTRS   = (NN + 1)/MTT",
                        "LNFAC  = LOG(2.5066283) + (NN + 0.5)*LOG(NN) - NN"),
           meta = meta_row(3, "Savic transit", "PO", "transit (Savic, continuous NN) + KA", n, "linear"))
    simple(paste0("po_weibull_", n, "cpt"),
           paste0("PO Weibull absorption (WBTD scale, WBSH shape), ", n, "-cpt, linear elimination"),
           n, pre = "DEPOT",
           pre_des = c("WINP = 0",
                       "IF (T.GT.0) WINP = PODOS*(WBSH/WBTD)*(T/WBTD)**(WBSH - 1)*EXP(-(T/WBTD)**WBSH)",
                       "DADT(1) = 0"),
           inflow = "WINP", in_pars = c("WBTD", "WBSH"),
           pk_extra = c("F1     = 0      ; dose enters through the Weibull input function", "PODOS  = DOSE"),
           meta = meta_row(3, "Weibull", "PO", "Weibull", n, "linear"))
    simple(paste0("po_satabs_", n, "cpt"),
           paste0("PO saturable absorption (VMXA, KMA), ", n, "-cpt, linear elimination"),
           n, pre = "DEPOT", pre_des = "DADT(1) = -VMXA*A(1)/(KMA + A(1))",
           inflow = "VMXA*A(1)/(KMA + A(1))", in_pars = c("VMXA", "KMA"),
           meta = meta_row(3, "saturable absorption", "PO", "saturable (Michaelis-Menten) absorption", n, "linear"))
    # enterohepatic recirculation: gallbladder emptied at meals (4 h and 10 h).
    # The emptying rate GBE is switched in $PK with MPAST() at the model event
    # times MTIME(), so that the ODE solver restarts at each switch, rather than
    # by tests on T inside $DES.
    gb <- n + 2
    dsp <- .nm_sim_disposition(n, 2, 3)
    add(paste0("po_ehc_", n, "cpt"),
        paste0("PO first-order absorption with enterohepatic recirculation (meals at 4 h and 10 h), ",
               n, "-cpt, linear elimination"),
        "sim_lib.csv", NULL, c(.nm_sim_pre_comps("DEPOT"), dsp$comps, list(c("GALLBL", ""))),
        c("CL", .nm_sim_disp_pars(n), "KA", "CLB", "KEMP"),
        c("MTIME(1) = 4", "MTIME(2) = 4.5", "MTIME(3) = 10", "MTIME(4) = 10.5",
          "GBE = 0",
          "IF (MPAST(1).EQ.1.AND.MPAST(2).EQ.0) GBE = KEMP",
          "IF (MPAST(3).EQ.1.AND.MPAST(4).EQ.0) GBE = KEMP"),
        c("CP = A(2)/V1",
          paste0("DADT(1) = -KA*A(1) + GBE*A(", gb, ")"),
          paste0("DADT(2) = ", paste(c("KA*A(1)", "- CL*CP", "- CLB*CP", dsp$cen_terms), collapse = " ")),
          dsp$lines, paste0("DADT(", gb, ") = CLB*CP - GBE*A(", gb, ")")),
        "IPRED = A(2)/V1",
        meta_row(3, "enterohepatic", "PO", "first-order + enterohepatic recirculation", n,
                 "linear", special = "gallbladder emptying at 4 h and 10 h"))
    # IV then oral in the same subject
    simple(paste0("ivpo_", n, "cpt"),
           paste0("IV 2-h infusion (day 1) then PO first-order (day 8) in the same subject, F estimated, ",
                  n, "-cpt, linear elimination"),
           n, data = "sim_ivpo.csv", rate_col = "RATE", pre = "DEPOT",
           pre_des = "DADT(1) = -KA*A(1)", inflow = "KA*A(1)", in_pars = c("KA", "FBIO"),
           pk_extra = "F1     = FBIO",
           meta = meta_row(3, "IV + PO (bioavailability)", "IV+PO", "infusion 2 h + first-order", n,
                           "linear", special = "2 periods (PER), oral dose at 168 h"))
  }

  # ---- set 3: elimination and disposition, oral first-order and IV infusion ---
  for (route in c("PO", "IV")) {
    po <- route == "PO"
    pre <- if (po) "DEPOT" else character()
    pdes <- if (po) "DADT(1) = -KA*A(1)" else character()
    inflow <- if (po) "KA*A(1)" else ""
    inp <- if (po) "KA" else character()
    rc <- if (po) NULL else "RIV"
    alab <- if (po) "first-order" else "infusion 2 h"
    tg <- if (po) "po_ka" else "iv"
    cen <- length(pre) + 1
    cen_eq <- function(terms) paste0("DADT(", cen, ") = ",
                                     paste(c(if (nzchar(inflow)) inflow, terms), collapse = " "))
    for (n in 1:3) {
      dp <- .nm_sim_disp_pars(n)
      simple(paste0(tg, "_linmm_", n, "cpt"),
             paste0(route, " ", alab, ", ", n, "-cpt, parallel linear (CLL) + Michaelis-Menten elimination"),
             n, rate_col = rc, pre = pre, pre_des = pdes, inflow = inflow, in_pars = inp,
             elim = "CLL*CP + VMXL*CP/(KM + CP)", el_pars = c("CLL", "VMXL", "KM"),
             meta = meta_row(3, "linear + MM", route, alab, n, "linear + Michaelis-Menten"))
      # auto-induction: enzyme pool (1 at baseline) induced by the concentration
      dsp <- .nm_sim_disposition(n, cen, cen + 1)
      comps <- c(.nm_sim_pre_comps(pre), dsp$comps)
      enz <- length(comps) + 1
      add(paste0(tg, "_autoind_", n, "cpt"),
          paste0(route, " ", alab, ", ", n, "-cpt, time-varying clearance by auto-induction (enzyme turnover)"),
          "sim_lib.csv", rc, c(comps, list(c("ENZYME", ""))),
          c("CL0", dp, inp, "KENZ", "EMAX", "EC50"),
          paste0("A_0(", enz, ") = 1   ; enzyme pool at baseline"),
          c(paste0("CP = A(", cen, ")/V1"), pdes,
            cen_eq(c(paste0("- CL0*A(", enz, ")*CP"), dsp$cen_terms)), dsp$lines,
            paste0("DADT(", enz, ") = KENZ*(1 + EMAX*CP/(EC50 + CP)) - KENZ*A(", enz, ")")),
          paste0("IPRED = A(", cen, ")/V1"),
          meta_row(3, "auto-induction", route, alab, n, "auto-induction (CL = CL0 x enzyme)"))
      # TMDD, quasi-steady-state approximation; free concentration observed
      dsp <- .nm_sim_disposition(n, cen, cen + 1, flow = "free")
      comps <- c(.nm_sim_pre_comps(pre), dsp$comps)
      tgt <- length(comps) + 1
      add(paste0(tg, "_tmdd_", n, "cpt"),
          paste0(route, " ", alab, ", ", n, "-cpt, target-mediated drug disposition (QSS), free concentration"),
          "sim_lib.csv", rc, c(comps, list(c("TARGET", ""))),
          c("CL", dp, inp, "KINT", "KSS", "KDEG", "RBASE"),
          c("KSYN = RBASE*KDEG", paste0("A_0(", tgt, ") = RBASE   ; total target at baseline (mg/L)")),
          c(paste0("CTOT = A(", cen, ")/V1"), paste0("BQ = CTOT - A(", tgt, ") - KSS"),
            "CF = 0.5*(BQ + SQRT(BQ*BQ + 4*KSS*CTOT))", pdes,
            cen_eq(c("- CL*CF", "- KINT*(CTOT - CF)*V1", dsp$cen_terms)), dsp$lines,
            paste0("DADT(", tgt, ") = KSYN - KDEG*A(", tgt, ") - (KINT - KDEG)*(CTOT - CF)")),
          c(paste0("CTE = A(", cen, ")/V1"), paste0("BQE = CTE - A(", tgt, ") - KSS"),
            "IPRED = 0.5*(BQE + SQRT(BQE*BQE + 4*KSS*CTE))   ; free concentration"),
          meta_row(3, "TMDD (QSS)", route, alab, n, "linear + target-mediated (QSS)",
                   special = "free concentration observed; target state in mg/L"))
      # elimination from the first peripheral compartment (2 and 3 compartments)
      if (n >= 2) {
        dsp <- .nm_sim_disposition(n, cen, cen + 1)
        dsp$lines[1] <- paste0(dsp$lines[1], " - CLP/V2*A(", cen + 1, ")")
        add(paste0(tg, "_periphel_", n, "cpt"),
            paste0(route, " ", alab, ", ", n, "-cpt, elimination from the first peripheral compartment (CLP)"),
            "sim_lib.csv", rc, c(.nm_sim_pre_comps(pre), dsp$comps), c("CLP", dp, inp),
            character(), c(paste0("CP = A(", cen, ")/V1"), pdes, cen_eq(dsp$cen_terms), dsp$lines),
            paste0("IPRED = A(", cen, ")/V1"),
            meta_row(3, "peripheral elimination", route, alab, n, "linear, from peripheral compartment"))
      }
      # saturable protein binding: elimination of unbound drug, total observed
      dsp <- .nm_sim_disposition(n, cen, cen + 1)
      add(paste0(tg, "_satbind_", n, "cpt"),
          paste0(route, " ", alab, ", ", n,
                 "-cpt, saturable protein binding (BMAX, KD), unbound clearance CLU, total concentration"),
          "sim_lib.csv", rc, c(.nm_sim_pre_comps(pre), dsp$comps), c("CLU", dp, inp, "BMAX", "KD"),
          character(),
          c(paste0("CP = A(", cen, ")/V1"), "BB = CP - BMAX - KD",
            "CU = 0.5*(BB + SQRT(BB*BB + 4*KD*CP))", pdes,
            cen_eq(c("- CLU*CU", dsp$cen_terms)), dsp$lines),
          paste0("IPRED = A(", cen, ")/V1   ; total concentration"),
          meta_row(3, "saturable binding", route, alab, n, "linear on unbound concentration",
                   special = "distribution driven by total concentration"))
      # parent-metabolite
      dsp <- .nm_sim_disposition(n, cen, cen + 1)
      comps <- c(.nm_sim_pre_comps(pre), dsp$comps)
      met <- length(comps) + 1
      add(paste0(tg, "_metab_", n, "cpt"),
          paste0(route, " ", alab, ", ", n,
                 "-cpt parent + 1-cpt metabolite (FM, CLM, VM), parent DVID 1, metabolite DVID 2"),
          "sim_metab.csv", rc, c(comps, list(c("METAB", ""))),
          c("CL", dp, inp, "FM", "CLM", "VM"), character(),
          c(paste0("CP = A(", cen, ")/V1"), pdes, cen_eq(c("- CL*CP", dsp$cen_terms)), dsp$lines,
            paste0("DADT(", met, ") = FM*CL*CP - CLM/VM*A(", met, ")")),
          c(paste0("IPRED = A(", cen, ")/V1"), paste0("IF (DVID.EQ.2) IPRED = A(", met, ")/VM")),
          meta_row(3, "parent-metabolite", route, alab, n, "linear (fraction FM to metabolite)",
                   special = "2 observation types (DVID)"), metab = TRUE)
    }
  }
  models
}

.nm_sim_cat_cols <- c("run", "point", "route", "family", "absorption", "n_transit", "n_cpt",
                      "elimination", "special", "dataset", "n_compartments_ode", "parameters",
                      "plot_group", "table", "description")

.nm_sim_catalogue <- function(models) {
  df <- do.call(rbind, lapply(models, function(m)
    as.data.frame(m$meta[.nm_sim_cat_cols], stringsAsFactors = FALSE)))
  df <- df[order(df$point > 0, df$run, method = "radix"), ]
  rownames(df) <- NULL
  df
}

# Write `lines` to `path` unless an identical file exists; a different file is
# replaced only with overwrite = TRUE. Returns "written", "identical" or NA.
.nm_sim_write <- function(lines, path, eol, overwrite) {
  txt <- paste0(paste(lines, collapse = eol), eol)
  if (file.exists(path)) {
    old <- readChar(path, file.info(path)$size, useBytes = TRUE)
    if (identical(old, txt)) return("identical")
    if (!isTRUE(overwrite)) return(NA_character_)
  }
  con <- file(path, "wb")
  on.exit(close(con))
  writeChar(txt, con, eos = NULL, useBytes = TRUE)
  "written"
}


# =============================================================================
# Internal helpers: results
# =============================================================================

# NONMEM table with ONEHEADERALL or one header per subproblem.
.nm_sim_read_tab <- function(file) {
  x <- readLines(file, warn = FALSE)
  x <- x[!grepl("^\\s*TABLE NO", x)]
  is_hdr <- grepl("^\\s*[A-Za-z]", x)
  hdr <- x[is_hdr][1]
  utils::read.table(text = c(hdr, x[!is_hdr]), header = TRUE)
}

# Mean simulated concentrations by run, dose, time (and DVID / period).
.nm_sim_means <- function(x, dv = "DV") {
  cat_df <- x$catalogue
  out <- lapply(seq_len(nrow(cat_df)), function(i) {
    f <- file.path(x$output_dir, cat_df$table[i])
    if (!file.exists(f)) return(NULL)
    d <- .nm_sim_read_tab(f)
    d <- d[d$MDV == 0, , drop = FALSE]
    if (!"DVID" %in% names(d)) d$DVID <- 1
    if (!"PER" %in% names(d)) d$PER <- 0
    d$val <- d[[dv]]
    a <- stats::aggregate(val ~ DOSE + TIME + DVID + PER, data = d, FUN = mean)
    names(a)[names(a) == "val"] <- "mean_dv"
    a$n <- stats::aggregate(val ~ DOSE + TIME + DVID + PER, data = d, FUN = length)$val
    a$run <- cat_df$run[i]
    a
  })
  out <- do.call(rbind, out)
  if (is.null(out)) return(NULL)
  out <- merge(out, cat_df[, c("run", "route", "family", "n_cpt", "plot_group")], by = "run")
  # time after the dose of the period: first time of each period
  out$tad <- out$TIME - stats::ave(out$TIME, paste(out$run, out$PER), FUN = min)
  sfx <- ifelse(grepl("metab", out$run) & out$DVID == 1, " | parent",
         ifelse(grepl("metab", out$run) & out$DVID == 2, " | metabolite",
         ifelse(out$PER == 1, " | period 1: IV infusion",
         ifelse(out$PER == 2, " | period 2: oral", ""))))
  out$graph <- paste0(out$plot_group, sfx)
  out$series <- paste0(out$n_cpt, "-cpt")
  out <- out[order(out$graph, out$run, out$DVID, out$DOSE, out$TIME), ]
  rownames(out) <- NULL
  out
}


# =============================================================================
# Exported functions
# =============================================================================

#' Library of PK simulation control streams
#'
#' Writes a library of NONMEM simulation control streams (`$SIMULATION
#' ONLYSIM`, `$DES` with `ADVAN13 TOL=9`) covering 109 PK structures, the
#' datasets they read and a catalogue describing every model; optionally
#' runs them with [nm_run()]. The mean simulated profiles are drawn by
#' `plot()` and returned by `summary()`.
#'
#' The library has 1-, 2- and 3-compartment versions of:
#' * set 0: first-order absorption (linear or Michaelis-Menten elimination),
#'   zero-order absorption with modelled duration (D1), 1 to 3 transit
#'   compartments + KA, 2-h IV infusion (linear or Michaelis-Menten);
#' * set 1: D1 and transit absorption with Michaelis-Menten elimination;
#' * set 2: IV bolus (linear or Michaelis-Menten), first-order absorption
#'   with lag time, zero-order absorption with modelled rate (K0);
#' * set 3: zero-order absorption with lag time, sequential zero-order then
#'   first-order absorption, parallel first-order and zero-order absorption,
#'   two parallel first-order absorptions (double peak), Savic transit model
#'   with a continuous number of compartments, Weibull absorption, saturable
#'   absorption, enterohepatic recirculation (gallbladder emptied at 4 h and
#'   10 h); and, after oral first-order absorption and after a 2-h infusion,
#'   parallel linear and Michaelis-Menten elimination, auto-induction
#'   (enzyme turnover), target-mediated drug disposition (quasi-steady-state
#'   approximation), elimination from a peripheral compartment, saturable
#'   protein binding, parent and metabolite; IV infusion (day 1) then oral
#'   dose (day 8) in the same subject.
#'
#' Every structural parameter has an exponential IIV (logit IIV for the
#' fractions `FR`, `FM`, `FBIO`), all with the variance `omega`; the residual
#' error is combined. Parameters shared by several models have the same
#' typical values (e.g. `VMAX/KM = CL`), so that the profiles can be
#' compared. The design has `n_per_dose` subjects per dose, one dose at time
#' 0 (or `n_doses` doses every `ii` hours) and observations at `times`.
#'
#' Datasets written (only those used by the selected models): `sim.csv`
#' (set 0), `sim_lib.csv`, `sim_split.csv` (dose split between two
#' compartments), `sim_metab.csv` (parent `DVID = 1` and metabolite
#' `DVID = 2`) and `sim_ivpo.csv` (two periods, `PER`). The catalogue
#' `catalogue_models.csv` gives, for each model: run name, set (`point`),
#' route, family, absorption, number of transit and disposition compartments,
#' elimination, particular features, dataset, number of ODE compartments,
#' typical values, plot group, table file and description.
#'
#' A file that already exists with the same content is left as it is; a
#' different one is replaced only with `overwrite = TRUE`. Line endings are
#' those of the platform (CRLF on Windows). A run already terminated is
#' skipped by [nm_run()]: after changing a model, delete its `<run>.reg`
#' folder.
#'
#' @param output_dir Folder where the files are written (created if needed).
#'   `NULL`: nothing is written, the object describes the library.
#' @param models Run names (e.g. `"po_savic_2cpt"`) or family names (column
#'   `family` of the catalogue, e.g. `"Savic transit"`) of the models to
#'   write; `NULL` (default) for all.
#' @param params Named numeric vector of typical values replacing the
#'   defaults (names as in the catalogue column `parameters`).
#' @param doses Doses (mg), one group of `n_per_dose` subjects per dose.
#' @param n_per_dose Number of subjects per dose.
#' @param times Observation times (h), from 0; the first one is a pre-dose
#'   sample. With a single dose, they must be below 168 h (oral dose of the
#'   IV + oral design). With repeated doses, they are counted from the first
#'   dose; an observation at a dose time is taken before the dose (trough).
#' @param nsub Number of simulated replicates (`SUBPROBLEMS`).
#' @param seed Seed of `$SIMULATION` (the same for every model).
#' @param n_doses Number of doses per subject (default 1). With more than one
#'   dose, the doses are given at 0, `ii`, 2 `ii`... Not available for the
#'   structures written for a single dose at time 0: Savic and Weibull input
#'   functions (`po_savic_*`, `po_weibull_*`), enterohepatic recirculation
#'   (`po_ehc_*`) and the IV then oral design (`ivpo_*`), which give an error.
#'   For Michaelis-Menten elimination, keep the dosing rate (dose/`ii`) below
#'   `VMAX`, otherwise the drug accumulates without limit.
#' @param ii Interval between doses (h), with `n_doses > 1` (default 24).
#' @param omega Variance of every ETA.
#' @param sigma Named vector `c(prop = , add = )` of residual variances.
#' @param write Logical. Write the files (default `TRUE` when `output_dir`
#'   is given). With `FALSE`, an existing library is described (e.g. to plot
#'   results in a new R session); its catalogue file is used when present.
#' @param overwrite Logical. Replace files whose content differs.
#' @param run Logical. Launch the models with [nm_run()] (`clean = TRUE`).
#' @param nmfe_path Path to the nmfe launcher (needed with `run = TRUE`).
#' @param n_cores Passed to [nm_run()].
#' @param verbose Logical. Print progress messages.
#'
#' @return An object of class `nm_sim_library`: a list with `catalogue`
#'   (data frame, one row per model), `output_dir`, `settings`, `files`
#'   (status of each written file: `"written"` or `"identical"`) and
#'   `run_log` (the [nm_run()] log, or `NULL`).
#'
#' @seealso [nm_write_lib_ctl()] (estimation or simulation control stream of
#'   a structure of the library for your own dataset), [nm_write_ctl()]
#'   (`simulate = TRUE`), [nm_run()].
#'
#' @examples
#' lib <- nm_sim_library()                  # the 109 models, nothing written
#' lib
#' head(lib$catalogue[, c("run", "family", "n_cpt")])
#'
#' d <- file.path(tempdir(), "simlib")
#' lib <- nm_sim_library(d, models = c("Savic transit", "iv_bolus_2cpt"),
#'                       params = c(MTT = 2), verbose = FALSE)
#' list.files(d)
#' \dontrun{
#' lib <- nm_sim_library("C:/nm76g64/run/sim_models", run = TRUE,
#'                       nmfe_path = "C:/nm76g64/run/nmfe76.bat", n_cores = "auto")
#' plot(lib, group = "PO | Savic transit")      # one group
#' figs <- plot(lib, type = "log")              # every group, log scale
#' head(summary(lib))                           # mean concentrations
#' }
#' @export
nm_sim_library <- function(output_dir = NULL,
                           models = NULL,
                           params = NULL,
                           doses = c(10, 100, 250, 500),
                           n_per_dose = 10L,
                           times = c(0, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10,
                                     12, 14, 16, 18, 20, 24),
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
                           verbose = TRUE) {
  # ---- checks ---------------------------------------------------------------------
  tv <- .nm_sim_tv_default()
  if (!is.null(params)) {
    if (!is.numeric(params) || is.null(names(params)) || any(!nzchar(names(params))))
      stop("`params` must be a named numeric vector.")
    bad <- setdiff(names(params), names(tv))
    if (length(bad)) stop("`params`: unknown parameter(s) ", paste(bad, collapse = ", "),
                          ". Known: ", paste(names(tv), collapse = ", "), ".")
    if (any(!is.finite(params) | params <= 0)) stop("`params` values must be positive.")
    lg <- intersect(names(params), .nm_sim_logit)
    if (length(lg) && any(params[lg] >= 1)) stop("Fractions (", paste(lg, collapse = ", "),
                                                 ") must be below 1.")
    for (p in names(params)) tv[[p]][1] <- params[[p]]
  }
  if (!is.numeric(doses) || !length(doses) || any(!is.finite(doses) | doses <= 0))
    stop("`doses` must be positive numbers.")
  n_per_dose <- as.integer(n_per_dose); nsub <- as.integer(nsub); seed <- as.integer(seed)
  if (length(n_per_dose) != 1L || is.na(n_per_dose) || n_per_dose < 1L)
    stop("`n_per_dose` must be a positive integer.")
  if (length(nsub) != 1L || is.na(nsub) || nsub < 1L) stop("`nsub` must be a positive integer.")
  if (length(seed) != 1L || is.na(seed) || seed < 1L) stop("`seed` must be a positive integer.")
  n_doses <- as.integer(n_doses)
  if (length(n_doses) != 1L || is.na(n_doses) || n_doses < 1L)
    stop("`n_doses` must be a positive integer.")
  if (!is.numeric(ii) || length(ii) != 1L || !is.finite(ii) || ii <= 0)
    stop("`ii` must be a positive number (hours).")
  if (!is.numeric(times) || length(times) < 2L || times[1] != 0 || is.unsorted(times, strictly = TRUE))
    stop("`times` must increase from 0.")
  if (n_doses == 1L && max(times) >= 168)
    stop("`times` must stay below 168 h (oral dose of the IV + oral design) with a single dose.")
  if (!is.numeric(omega) || length(omega) != 1L || !is.finite(omega) || omega < 0)
    stop("`omega` must be a non-negative number.")
  if (is.null(names(sigma)) || !all(c("prop", "add") %in% names(sigma)) ||
      any(!is.finite(sigma[c("prop", "add")]) | sigma[c("prop", "add")] < 0))
    stop("`sigma` must be a named vector c(prop = , add = ) of non-negative variances.")
  settings <- list(tv = tv, doses = doses, n_per_dose = n_per_dose, times = times,
                   nsub = nsub, seed = seed, omega = omega, sigma = sigma, t_po2 = 168,
                   n_doses = n_doses, ii = ii)

  # ---- models ------------------------------------------------------------------------
  all_models <- .nm_sim_build(settings)
  cat_all <- .nm_sim_catalogue(all_models)
  if (!is.null(models)) {
    sel <- cat_all$run %in% models | cat_all$family %in% models
    unknown <- setdiff(models, c(cat_all$run, cat_all$family))
    if (length(unknown))
      stop("`models`: unknown run or family name(s): ", paste(unknown, collapse = ", "),
           ". See nm_sim_library()$catalogue.")
    cat_df <- cat_all[sel, , drop = FALSE]
  } else {
    cat_df <- cat_all
  }
  rownames(cat_df) <- NULL
  if (n_doses > 1L) {
    single <- cat_df$run[.nm_sim_single_dose_only(cat_df$run)]
    if (length(single))
      stop("Repeated doses (n_doses > 1) are not available for ",
           paste(single, collapse = ", "),
           ": these structures are written for a single dose at time 0 (Savic and ",
           "Weibull input functions, enterohepatic recirculation, IV then oral design). ",
           "Leave them out of `models`.")
  }

  res <- structure(list(catalogue = cat_df, output_dir = output_dir, settings = settings,
                        files = NULL, run_log = NULL), class = "nm_sim_library")
  if (is.null(output_dir)) return(res)
  res$output_dir <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)

  # ---- existing library, nothing written ------------------------------------------
  if (!isTRUE(write)) {
    cf <- file.path(output_dir, "catalogue_models.csv")
    if (file.exists(cf)) {
      cat_file <- utils::read.csv(cf, stringsAsFactors = FALSE)
      if (!is.null(models))
        cat_file <- cat_file[cat_file$run %in% models | cat_file$family %in% models, , drop = FALSE]
      rownames(cat_file) <- NULL
      res$catalogue <- cat_file
    }
    return(res)
  }

  # ---- write ---------------------------------------------------------------------------
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  eol <- if (.Platform$OS.type == "windows") "\r\n" else "\n"
  status <- character()
  for (d in unique(cat_df$dataset))
    status[d] <- .nm_sim_write(.nm_sim_dataset(d, settings), file.path(output_dir, d), eol, overwrite)
  for (r in cat_df$run)
    status[paste0(r, ".ctl")] <- .nm_sim_write(all_models[[r]]$lines,
                                               file.path(output_dir, paste0(r, ".ctl")), eol, overwrite)
  differ <- names(status)[is.na(status)]
  if (length(differ))
    stop("These files exist with a different content (use overwrite = TRUE to replace them): ",
         paste(differ, collapse = ", "), ".")
  # catalogue: merged with the models of an existing catalogue of the folder
  cf <- file.path(output_dir, "catalogue_models.csv")
  cat_out <- cat_df
  if (file.exists(cf)) {
    old <- utils::read.csv(cf, stringsAsFactors = FALSE)
    if (all(.nm_sim_cat_cols %in% names(old))) {
      cat_out <- rbind(old[!old$run %in% cat_df$run, .nm_sim_cat_cols, drop = FALSE], cat_df)
      cat_out <- cat_out[order(cat_out$point > 0, cat_out$run, method = "radix"), ]
    }
  }
  utils::write.csv(cat_out, cf, row.names = FALSE)
  res$files <- status
  if (verbose)
    message(sum(grepl("\\.ctl$", names(status))), " control stream(s) and ",
            sum(!grepl("\\.ctl$", names(status))), " dataset(s) in ", output_dir,
            " (", sum(status == "written"), " written, ", sum(status == "identical"),
            " unchanged); catalogue: catalogue_models.csv")

  # ---- run ------------------------------------------------------------------------------
  if (isTRUE(run)) {
    if (is.null(nmfe_path)) stop("`nmfe_path` is needed with run = TRUE.")
    res$run_log <- nm_run(ctl = paste0(cat_df$run, ".ctl"), nmfe_path = nmfe_path,
                          analysis_dir = output_dir, n_cores = n_cores, clean = TRUE,
                          verbose = verbose)
  }
  res
}

#' @export
print.nm_sim_library <- function(x, ...) {
  cd <- x$catalogue
  cat("NONMEM simulation library:", nrow(cd), "model(s)\n")
  tab <- table(cd$route)
  cat("  Routes:", paste(names(tab), tab, sep = " ", collapse = ", "), "\n")
  cat("  Families:", length(unique(cd$family)), "; plot groups:", length(unique(cd$plot_group)), "\n")
  if (is.null(x$output_dir)) {
    cat("  Not written (output_dir = NULL).\n")
  } else {
    n_tab <- sum(file.exists(file.path(x$output_dir, cd$table)))
    cat("  Folder:", x$output_dir, "\n")
    cat("  Simulation tables present:", n_tab, "of", nrow(cd), "\n")
  }
  if (!is.null(x$run_log)) {
    ok <- sum(x$run_log$run_ok %in% TRUE)
    cat("  Runs: ", ok, " finished, ", nrow(x$run_log) - ok, " not finished\n", sep = "")
  }
  invisible(x)
}

#' @describeIn nm_sim_library Mean simulated concentration by model, dose and
#'   time (and observation type or period): a data frame with `run`, `DOSE`,
#'   `TIME`, `DVID`, `PER`, `mean_dv`, `n`, `tad` (time after the dose of the
#'   period), `graph` and `series`. Models without a table are left out.
#' @param object,x An `nm_sim_library` object.
#' @param dv Column averaged: `"DV"` (default, with IIV and residual error)
#'   or `"IPRED"`.
#' @param ... Not used.
#' @export
summary.nm_sim_library <- function(object, dv = c("DV", "IPRED"), ...) {
  dv <- match.arg(dv)
  if (is.null(object$output_dir)) stop("The library has no output_dir: nothing to read.")
  m <- .nm_sim_means(object, dv)
  if (is.null(m)) stop("No simulation table found in ", object$output_dir, ".")
  m
}

#' @describeIn nm_sim_library Mean simulated profiles, one panel per dose and
#'   one curve per number of compartments (at most 5 curves per figure).
#'   Parent and metabolite, and the two periods of the IV + oral design, are
#'   drawn in separate figures. Returns one ggplot (with `group`) or a named
#'   list of ggplots.
#' @param group Name of a figure (`plot_group` of the catalogue, followed for
#'   the special cases by `" | parent"`, `" | metabolite"`, `" | period 1: IV
#'   infusion"` or `" | period 2: oral"`). `NULL`: all figures.
#' @param type `"linear"` or `"log"` concentration axis.
#' @export
plot.nm_sim_library <- function(x, group = NULL, type = c("linear", "log"),
                                dv = c("DV", "IPRED"), ...) {
  type <- match.arg(type); dv <- match.arg(dv)
  m <- summary.nm_sim_library(x, dv = dv)
  m$dose_lab <- factor(paste(m$DOSE, "mg"), levels = paste(sort(unique(m$DOSE)), "mg"))
  graphs <- unique(m$graph)
  if (!is.null(group)) {
    if (!all(group %in% graphs))
      stop("Unknown `group`: ", paste(setdiff(group, graphs), collapse = ", "),
           ". Available: ", paste(graphs, collapse = "; "), ".")
    graphs <- group
  }
  one <- function(gname) {
    d <- m[m$graph == gname, , drop = FALSE]
    if (length(unique(d$series)) > 5L) stop("More than 5 curves in ", gname, ".")
    if (type == "log") d <- d[d$mean_dv > 0, , drop = FALSE]
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$tad, y = .data$mean_dv, colour = .data$series)) +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::facet_wrap(~ dose_lab, nrow = 1, scales = "free_y") +
      ggplot2::labs(title = paste0(gname, if (type == "log") " (log scale)" else ""),
                    x = "Time after dose (h)",
                    y = paste0("Mean simulated ", if (dv == "DV") "concentration" else "IPRED", " (mg/L)"),
                    colour = NULL) +
      ggplot2::theme_bw() +
      ggplot2::theme(legend.position = "top")
    if (type == "log") p <- p + ggplot2::scale_y_log10()
    p
  }
  if (length(graphs) == 1L) return(one(graphs))
  stats::setNames(lapply(graphs, one), graphs)
}
