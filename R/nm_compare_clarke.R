# =============================================================================
# nm_compare_clarke.R
# Corrected Clarke test for nm_compare() (Brueck, Fermanian and Min 2023)
# Part of the nmpilot package
# =============================================================================
#
# With estimated parameters, the number B of subjects with d_i > 0 is not
# Binomial(N, 1/2) under the null hypothesis of Clarke's test: the signs of the
# d_i become dependent through the estimates. Brueck, Fermanian and Min (2023,
# Corollary 4.2) give
#   (B - N/2) / sqrt(N) -> N(0, s2),
#   s2 = Var( 1{d_i > 0} + h_1 . s_1(X_i) + h_2 . s_2(X_i) ),
# where s_m(X_i) = -N H_m^-1 g_m,i is the influence of subject i on the
# estimates of run m (g_m,i: gradient of the iOFV of subject i, H_m: Hessian
# of the total OFV, both for the objective that NONMEM minimised) and h_m the
# derivative of P(d > 0) with respect to the parameters of run m, estimated
# with a Gaussian kernel.
#
# Gradients and Hessian are computed numerically from NONMEM runs with
# MAXEVAL=0 at perturbed parameter values: 1 + 4k + k(k-1)/2 runs per model,
# k = number of estimated parameters. The models must be regular (smooth
# objective, positive definite Hessian at the estimates): the correction does
# not apply to a zero-order input or to a lag time whose objective has kinks.

# ---- Pure computations (no NONMEM) -------------------------------------------

# Numerical Hessian of the total OFV from MAXEVAL=0 runs (step hH):
#   f0: OFV at the estimates; fp, fm: OFV at p +/- hH_j (length k);
#   fpp: k x k matrix, fpp[i, j] = OFV at p + hH_i + hH_j (i < j).
# Diagonal by central second differences, off-diagonal by forward differences.
# pd = FALSE when the Hessian is not positive definite (the test is then not
# computed); min_eig_ratio = smallest / largest eigenvalue on the scale of the
# steps.
.nm_cc_hessian <- function(f0, fp, fm, fpp, hH) {
  k <- length(hH)
  H <- diag((fp - 2 * f0 + fm) / hH^2, k)
  if (k > 1L) for (i in seq_len(k - 1L)) for (j in (i + 1L):k)
    H[i, j] <- H[j, i] <- (fpp[i, j] - fp[i] - fp[j] + f0) / (hH[i] * hH[j])
  if (!all(is.finite(H))) return(list(H = H, pd = FALSE, min_eig_ratio = NA_real_))
  ev <- eigen(H * outer(hH, hH), symmetric = TRUE, only.values = TRUE)$values
  list(H = H, pd = all(is.finite(ev)) && all(ev > 0),
       min_eig_ratio = if (all(is.finite(ev))) min(ev) / max(ev) else NA_real_)
}

# Individual gradients of the iOFV (central differences; N x k matrices of the
# iOFV at p + h_j and p - h_j) and influence functions s_i = -N H^-1 g_i
.nm_cc_influence <- function(iofv_p, iofv_m, h, H) {
  g <- sweep(iofv_p - iofv_m, 2, 2 * h, "/")
  list(g = g, s = -nrow(g) * g %*% solve(H))
}

# Corrected Clarke statistic. d: individual log-likelihood ratios (positive:
# run 2 better); s1, s2: influence functions (N x k1, N x k2); d1, d2:
# gradients of d_i with respect to the parameters of run 1 (g_1/2) and run 2
# (-g_2/2); corr: correction for the number of parameters (as in the Clarke
# test); bw_mult: kernel bandwidth as a multiple of Silverman's rule.
.nm_cc_statistic <- function(d, s1, s2, d1, d2, corr = 0, bw_mult = 0.5) {
  N <- length(d); dc <- d - corr / N
  phi <- as.numeric(dc > 0); B <- sum(phi)
  sc <- min(stats::sd(dc), stats::IQR(dc) / 1.34)
  if (!is.finite(sc) || sc <= 0) sc <- stats::sd(dc)
  b <- bw_mult * 1.06 * sc * N^(-1 / 5)
  w <- stats::dnorm(dc / b) / b
  u <- phi + drop(s1 %*% colMeans(w * d1)) + drop(s2 %*% colMeans(w * d2))
  s2v <- mean((u - mean(u))^2)
  Tc <- (B - N / 2) / sqrt(N * s2v)
  data.frame(B = B, N = N, var_ratio = 4 * s2v, statistic = Tc,
             p = 2 * stats::pnorm(-abs(Tc)), bandwidth = b)
}

# ---- Control streams ----------------------------------------------------------

.nm_cc_fmt <- function(x) sprintf("%.10g", x)

# Estimated parameters of a run, from its .ext file (final row, fixed flags):
# THETA and diagonal OMEGA/SIGMA elements that are not fixed.
.nm_cc_ext <- function(ext_file) {
  e <- .nm_parse_ext(ext_file)
  if (is.null(e) || !isTRUE(e$final_row_available))
    stop("No final estimates in ", ext_file, call. = FALSE)
  r <- e$raw
  diag_ok <- grepl("^THETA", r$raw_name) |
    vapply(regmatches(r$raw_name, regexec("^(?:OMEGA|SIGMA)\\(([0-9]+),([0-9]+)\\)$", r$raw_name)),
           function(m) length(m) == 3L && m[2] == m[3], logical(1))
  offd <- !diag_ok & grepl("^(OMEGA|SIGMA)", r$raw_name)
  if (any(offd & !r$fixed & abs(r$value) > 0))
    stop("Estimated off-diagonal OMEGA/SIGMA elements in ", basename(ext_file),
         ": the corrected Clarke test supports diagonal OMEGA and SIGMA only.", call. = FALSE)
  r <- r[diag_ok, , drop = FALSE]
  list(all = r, est = r$raw_name[!r$fixed])
}

# Control stream evaluating the model at the parameter vector `p` (named as in
# the .ext file, all THETA and diagonal OMEGA/SIGMA) with MAXEVAL=0.
#   lines: original control stream; data_file: $DATA file name to use;
#   cov: add $COVARIANCE MATRIX=R (check of the numerical Hessian);
#   keep_est: keep the $ESTIMATION records of the control stream (refits of
#   the bootstrap) instead of a single MAXEVAL=0 evaluation.
.nm_cc_ctl <- function(lines, p, data_file, cov = FALSE, keep_est = FALSE) {
  rec <- function(r) grep(paste0("^\\s*\\$", r), lines, ignore.case = TRUE)
  for (r in c("MSFI", "PRIOR", "SIM", "NONP"))
    if (length(rec(r))) stop("The corrected Clarke test does not handle a control stream with $",
                             r, ".", call. = FALSE)
  for (r in c("OMEGA", "SIGMA")) {
    txt <- .nm_ctl_records_text(lines, r)
    if (any(grepl("\\b(BLOCK|SAME)\\b", txt, ignore.case = TRUE)))
      stop("$", r, " BLOCK or SAME: the corrected Clarke test supports diagonal ",
           "OMEGA and SIGMA only.", call. = FALSE)
  }
  est <- rec("EST")
  if (!length(est)) stop("No $ESTIMATION record.", call. = FALSE)
  new_est <- NULL
  if (!keep_est) {
  # first $ESTIMATION record (the minimised objective), with its continuation lines
  ctrl <- grep("^\\s*\\$", lines); e_end <- c(ctrl[ctrl > est[1]], length(lines) + 1L)[1] - 1L
  e_txt <- toupper(paste(sub(";.*$", "", lines[est[1]:e_end]), collapse = " "))
  meth <- regmatches(e_txt, regexec("\\bMETH(?:OD)?\\s*=\\s*([A-Z0-9]+)", e_txt))[[1]]
  meth <- if (length(meth) == 2L) meth[2] else "0"
  if (!meth %in% c("0", "ZERO", "1", "COND", "CONDITIONAL"))
    stop("The first $ESTIMATION uses METHOD=", meth, ": the corrected Clarke test needs the ",
         "gradient of a FO, FOCE or Laplace objective.", call. = FALSE)
  opts <- c("INTERACTION", "INTER", "LAPLACIAN", "LAPLACE", "LIKELIHOOD", "-2LL", "-2LOGLIKELIHOOD",
            "NUMERICAL", "SLOW", "CENTERING")
  keep <- opts[vapply(opts, function(o) grepl(paste0("(^|\\s)", o, "(\\s|$)"), e_txt), logical(1))]
  new_est <- paste("$ESTIMATION", paste0("METHOD=", meth), paste(keep, collapse = " "),
                   "MAXEVAL=0 PRINT=1 NOABORT")
  }

  th <- .nm_ctl_theta_parse(lines)
  n_th <- sum(grepl("^THETA", names(p)))
  if (nrow(th) != n_th)
    stop(sprintf("%d $THETA initial values in the control stream, %d THETA in the .ext file.",
                 nrow(th), n_th), call. = FALSE)
  theta_lines <- vapply(seq_len(n_th), function(j) {
    v <- p[[sprintf("THETA%d", j)]]
    lo <- th$lower[j]; up <- th$upper[j]
    if (isTRUE(th$fixed[j])) return(paste(.nm_cc_fmt(v), "FIX"))
    if ((is.finite(lo) && v <= lo) || (is.finite(up) && v >= up))
      stop(sprintf("THETA%d = %s is outside or on its bounds: model not regular at this point.",
                   j, .nm_cc_fmt(v)), call. = FALSE)
    if (!is.finite(lo) && !is.finite(up)) .nm_cc_fmt(v)
    else sprintf("(%s, %s%s)", if (is.finite(lo)) .nm_cc_fmt(lo) else "-INF", .nm_cc_fmt(v),
                 if (is.finite(up)) paste0(", ", .nm_cc_fmt(up)) else "")
  }, "")
  rand_lines <- function(r) {
    nm <- names(p)[startsWith(names(p), r)]
    if (!length(nm)) return(character(0))
    i <- as.integer(sub("^[A-Z]+\\(([0-9]+),.*$", "\\1", nm))
    nm <- nm[order(i)]
    c(paste0("$", r), vapply(nm, function(n)
      if (isTRUE(attr(p, "fixed")[[n]])) paste(.nm_cc_fmt(p[[n]]), "FIX") else .nm_cc_fmt(p[[n]]), ""))
  }
  block <- c("$THETA", theta_lines, rand_lines("OMEGA"), rand_lines("SIGMA"), new_est,
             if (cov) "$COVARIANCE MATRIX=R UNCONDITIONAL")
  # drop the parameter, estimation, covariance and table records, and insert
  # the new block where the first of them was
  is_hdr <- grepl("^\\s*\\$", lines)
  rec_no <- cumsum(is_hdr)
  drop_rec <- if (keep_est) "THETA|OMEGA|SIGMA|COV|TAB|SCAT" else "THETA|OMEGA|SIGMA|EST|COV|TAB|SCAT"
  drop_hdr <- is_hdr & grepl(paste0("^\\s*\\$(", drop_rec, ")"), lines, ignore.case = TRUE)
  drop <- rec_no %in% rec_no[drop_hdr] & rec_no > 0
  at <- which(drop)[1]
  out <- c(lines[seq_len(at - 1L)][!drop[seq_len(at - 1L)]], block,
           lines[at:length(lines)][!drop[at:length(lines)]])
  d <- grep("^\\s*\\$DATA", out, ignore.case = TRUE)[1]
  out[d] <- .nm_patch_data_line(out[d], data_file)
  out
}

# ---- Runs ---------------------------------------------------------------------

# Control stream and .ext of a run given as a directory or a prefix
.nm_cc_run_files <- function(path, ctl = NULL) {
  if (dir.exists(path)) {
    ext <- list.files(path, pattern = "\\.ext$", full.names = TRUE)
    if (length(ext) != 1L)
      stop(sprintf("%d .ext files in %s: give the run as a prefix.", length(ext), path), call. = FALSE)
    base <- tools::file_path_sans_ext(basename(ext))
    dir <- path
  } else {
    dir <- dirname(path); base <- tools::file_path_sans_ext(basename(path))
    ext <- file.path(dir, paste0(base, ".ext"))
  }
  if (is.null(ctl)) {
    cand <- file.path(dir, paste0(base, c(".ctl", ".mod")))
    ctl <- cand[file.exists(cand)][1]
  }
  if (is.na(ctl) || !file.exists(ctl)) stop("No control stream found for run ", path,
                                             " (give it with clarke_ctl).", call. = FALSE)
  if (!file.exists(ext)) stop("No .ext file for run ", path, call. = FALSE)
  list(ctl = normalizePath(ctl, winslash = "/"), ext = normalizePath(ext, winslash = "/"), base = base)
}

# iOFV (ID, OBJ) of a finished MAXEVAL=0 run, NULL if missing; the run is in
# dir/sub (sub = "<name>.reg" for the MAXEVAL=0 runs of the analytic test)
.nm_cc_phi <- function(dir, name, sub = name) {
  f <- file.path(dir, sub, paste0(name, ".phi"))
  if (!file.exists(f) || file.size(f) == 0) return(NULL)
  x <- tryCatch(suppressWarnings(.nm_cmp_read_phi(f)), error = function(e) NULL)
  if (is.null(x) || !all(c("ID", "OBJ") %in% names(x))) return(NULL)
  x[order(x$ID), c("ID", "OBJ")]
}

# Read the R matrix check: 2 x inverse of the covariance matrix (MATRIX=R) of the base run
.nm_cc_R_from_cov <- function(dir, name, par, sub = name) {
  f <- file.path(dir, sub, paste0(name, ".cov"))
  if (!file.exists(f)) return(NULL)
  m <- tryCatch(.nm_cmp_read_phi(f), error = function(e) NULL)
  if (is.null(m) || !"NAME" %in% names(m)) return(NULL)
  rn <- gsub("\\s", "", m$NAME); rownames(m) <- rn
  if (!all(par %in% rn) || !all(par %in% names(m))) return(NULL)
  cv <- as.matrix(m[par, par])
  if (inherits(try(solve(cv), silent = TRUE), "try-error")) return(NULL)
  2 * solve(cv)
}

# Corrected Clarke test for the two runs of nm_compare().
#   runs: run paths; ids: subject IDs used by the tests; d: d_i (same order);
#   k_corr: named corrections (none, AIC, BIC) as in .nm_cmp_tests().
# Returns list(table = rows to add to the test table, details = per-model checks).
.nm_cc_compute <- function(runs, ids, d, corr, labels, nmfe_path, ctl = NULL, work_dir = NULL,
                           n_cores = 1L, rel_step = 0.005, rel_step_H = 0.02, bw_mult = 0.5,
                           verbose = TRUE) {
  say <- function(...) if (isTRUE(verbose)) message(...)
  if (is.null(nmfe_path) || !file.exists(nmfe_path))
    stop("clarke_corrected = TRUE needs a valid nmfe_path.", call. = FALSE)
  f <- lapply(1:2, function(m) .nm_cc_run_files(runs[m], if (is.null(ctl)) NULL else ctl[m]))
  if (is.null(work_dir))
    work_dir <- file.path(dirname(dirname(f[[1]]$ext)),
                          paste0("clarke_", f[[1]]$base, "_vs_", f[[2]]$base))
  if (grepl(" ", work_dir))
    stop("work_dir must not contain spaces (NONMEM): ", work_dir, call. = FALSE)
  dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)

  jobs <- list(); P <- list(); h <- list(); hH <- list(); nm <- list()
  for (m in 1:2) {
    e <- .nm_cc_ext(f[[m]]$ext)
    lines <- .nm_read_lines(f[[m]]$ctl)
    data_src <- .nm_extract_data_path(f[[m]]$ctl)
    if (!file.exists(data_src)) stop("Data file not found: ", data_src, call. = FALSE)
    data_name <- sprintf("data_run%d_%s", m, basename(data_src))
    file.copy(data_src, file.path(work_dir, data_name), overwrite = TRUE)
    p_all <- stats::setNames(e$all$value, e$all$raw_name)
    attr(p_all, "fixed") <- stats::setNames(as.list(e$all$fixed), e$all$raw_name)
    est <- e$est; k <- length(est)
    P[[m]] <- p_all[est]
    h[[m]] <- rel_step * ifelse(P[[m]] == 0, 1, abs(P[[m]]))
    hH[[m]] <- rel_step_H * ifelse(P[[m]] == 0, 1, abs(P[[m]]))
    pre <- sprintf("r%d", m)
    add <- function(name, q, cov = FALSE) {
      pp <- p_all; pp[names(q)] <- q; attr(pp, "fixed") <- attr(p_all, "fixed")
      jobs[[length(jobs) + 1L]] <<- list(name = name,
                                         ctl = .nm_cc_ctl(lines, pp, file.path("..", data_name), cov))
    }
    add(paste0(pre, "_0"), P[[m]], cov = TRUE)
    for (j in seq_len(k)) for (sg in c(1, -1)) {
      s <- if (sg > 0) "p" else "m"
      q <- P[[m]]; q[j] <- q[j] + sg * h[[m]][j];  add(sprintf("%s_g%s%d", pre, s, j), q)
      q <- P[[m]]; q[j] <- q[j] + sg * hH[[m]][j]; add(sprintf("%s_h%s%d", pre, s, j), q)
    }
    if (k > 1L) for (i in seq_len(k - 1L)) for (j in (i + 1L):k) {
      q <- P[[m]]; q[i] <- q[i] + hH[[m]][i]; q[j] <- q[j] + hH[[m]][j]
      add(sprintf("%s_x%d_%d", pre, i, j), q)
    }
    nm[[m]] <- est
  }

  # each MAXEVAL=0 run in its own <name>.reg directory (WFN convention)
  reg <- function(x) paste0(x, ".reg")
  prep <- function(job, slot = 1L) {
    rdir <- file.path(work_dir, reg(job$name))
    if (!is.null(.nm_cc_phi(work_dir, job$name, reg(job$name)))) return(NULL)      # resume
    dir.create(rdir, showWarnings = FALSE)
    writeLines(job$ctl, file.path(rdir, paste0(job$name, ".ctl")))
    list(dir = rdir, name = job$name)
  }
  say(sprintf("Corrected Clarke test: %d MAXEVAL=0 runs in %s", length(jobs), work_dir))
  n_cores <- .nm_resolve_cores(n_cores)
  if (n_cores > 1L) {
    .nm_run_queue(jobs, nmfe_path, n_cores, prepare = prep, verbose = verbose,
                  label = "MAXEVAL=0 runs")
  } else {
    for (jb in jobs) { s <- prep(jb); if (!is.null(s)) .nm_launch(nmfe_path, s$dir, s$name) }
  }

  infl <- list(); chk <- list()
  for (m in 1:2) {
    pre <- sprintf("r%d", m); k <- length(P[[m]])
    get <- function(x) {
      ph <- .nm_cc_phi(work_dir, paste0(pre, x), reg(paste0(pre, x)))
      if (is.null(ph)) stop("MAXEVAL=0 run ", pre, x, " failed or has no .phi (see ", work_dir, ").",
                            call. = FALSE)
      v <- ph$OBJ[match(ids, ph$ID)]
      if (anyNA(v)) stop("Subjects missing from run ", pre, x, call. = FALSE)
      v
    }
    base <- get("_0")
    gp <- sapply(seq_len(k), function(j) get(sprintf("_gp%d", j)))
    gm <- sapply(seq_len(k), function(j) get(sprintf("_gm%d", j)))
    fp <- vapply(seq_len(k), function(j) sum(get(sprintf("_hp%d", j))), 0)
    fm <- vapply(seq_len(k), function(j) sum(get(sprintf("_hm%d", j))), 0)
    fpp <- matrix(NA_real_, k, k)
    if (k > 1L) for (i in seq_len(k - 1L)) for (j in (i + 1L):k) fpp[i, j] <- sum(get(sprintf("_x%d_%d", i, j)))
    Hn <- .nm_cc_hessian(sum(base), fp, fm, fpp, hH[[m]])
    gp <- matrix(gp, ncol = k); gm <- matrix(gm, ncol = k)
    R_nm <- .nm_cc_R_from_cov(work_dir, paste0(pre, "_0"), nm[[m]], reg(paste0(pre, "_0")))
    chk[[m]] <- data.frame(run = labels[m], n_par = k, hessian_pd = Hn$pd,
                           min_eig_ratio = Hn$min_eig_ratio,
                           ratio_to_nonmem_R = if (is.null(R_nm)) NA_real_ else stats::median(diag(Hn$H) / diag(R_nm)),
                           stringsAsFactors = FALSE)
    infl[[m]] <- if (Hn$pd) .nm_cc_influence(gp, gm, h[[m]], Hn$H) else NULL
  }
  details <- do.call(rbind, chk)
  rows <- lapply(names(corr), function(cn) {
    if (is.null(infl[[1]]) || is.null(infl[[2]])) {
      st <- data.frame(B = sum(d - corr[[cn]] / length(d) > 0), var_ratio = NA_real_, p = NA_real_)
    } else {
      st <- .nm_cc_statistic(d, infl[[1]]$s, infl[[2]]$s, infl[[1]]$g / 2, -infl[[2]]$g / 2,
                             corr = corr[[cn]], bw_mult = bw_mult)
    }
    data.frame(test = "Clarke (corrected)", correction = cn, statistic = st$B, p = st$p,
               var_ratio = st$var_ratio, stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)
  if (!all(details$hessian_pd))
    warning("Corrected Clarke test not computed: the numerical Hessian of ",
            paste(details$run[!details$hessian_pd], collapse = " and "),
            " is not positive definite (model not regular at its estimates, e.g. lag time, ",
            "zero-order input, or a local optimum).", call. = FALSE)
  list(table = tab, details = details, influence = infl, parameters = P, work_dir = work_dir, bw_mult = bw_mult,
       rel_step = rel_step, rel_step_H = rel_step_H)
}


# ---- Bootstrap estimator (resampling of subjects with re-estimation) ------------

# Status of the first estimation step of a .lst: "successful", "rounding_errors",
# "terminated" or NA (no .lst or no status). The last step (e.g. IMP with
# EONLY=1) always "completes" and says nothing about the minimisation.
.nm_cc_first_status <- function(lst) {
  if (!file.exists(lst)) return(NA_character_)
  L <- toupper(.nm_read_lines(lst))
  i <- grep(paste0("MINIMIZATION (SUCCESSFUL|TERMINATED|ABORTED)|OPTIMIZATION (WAS )?(COMPLETED|NOT COMPLETED)",
                  "|(STOCHASTIC|STATISTICAL) PORTION (WAS )?(COMPLETED|NOT COMPLETED)"), L)
  if (!length(i)) return(NA_character_)
  near <- paste(L[i[1]:min(length(L), i[1] + 3L)], collapse = " ")
  if (grepl("SUCCESSFUL", L[i[1]]) || (grepl("COMPLETED", L[i[1]]) && !grepl("NOT COMPLETED", L[i[1]])))
    "successful" else if (grepl("ROUNDING ERRORS", near)) "rounding_errors" else "terminated"
}

# Variance of Clarke's count from bootstrap counts Bstar (Brueck, Fermanian and
# Min 2023, Section 6): s2 = sum((B* - B)^2) / (N M), centred on the original B.
.nm_cc_boot_stat <- function(B, Bstar, N) {
  Bstar <- Bstar[is.finite(Bstar)]; M <- length(Bstar)
  if (M < 2L) return(data.frame(B = B, M = M, var_ratio = NA_real_, p = NA_real_, p_percentile = NA_real_))
  s2 <- sum((Bstar - B)^2) / (N * M)
  Tc <- (B - N / 2) / sqrt(N * s2)
  data.frame(B = B, M = M, var_ratio = 4 * s2, p = 2 * stats::pnorm(-abs(Tc)),
             p_percentile = mean(abs(Bstar - B) >= abs(B - N / 2)))
}

# Bootstrap of Clarke's count: n_boot resamples of the subjects (same draw for
# both runs, new IDs 1..N), each run refitted from its final estimates with its
# own $ESTIMATION records; the count of each resample uses the iOFV of the last
# table of the .phi files, as the original test. A resample is kept when both
# refits end with a successful minimisation or with rounding errors (first
# estimation step) and give an iOFV for every subject. Each resample is written
# to boot_counts.csv as soon as it is complete, and its runs are deleted unless
# keep_runs = TRUE; an interrupted computation resumes from that file.
.nm_cc_boot <- function(runs, d, corr, labels, nmfe_path, ctl = NULL, work_dir = NULL,
                        n_boot = 500L, seed = 2026L, n_cores = 1L, sep = ",",
                        accept_rounding = TRUE, keep_runs = FALSE, verbose = TRUE) {
  say <- function(...) if (isTRUE(verbose)) message(...)
  if (is.null(nmfe_path) || !file.exists(nmfe_path))
    stop("The bootstrap of the Clarke test needs a valid nmfe_path.", call. = FALSE)
  f <- lapply(1:2, function(m) .nm_cc_run_files(runs[m], if (is.null(ctl)) NULL else ctl[m]))
  if (is.null(work_dir))
    work_dir <- file.path(dirname(dirname(f[[1]]$ext)),
                          paste0("clarke_boot_", f[[1]]$base, "_vs_", f[[2]]$base))
  if (grepl(" ", work_dir))
    stop("work_dir must not contain spaces (NONMEM): ", work_dir, call. = FALSE)
  dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)
  mod <- lapply(1:2, function(m) {
    e <- .nm_cc_ext(f[[m]]$ext)
    lines <- .nm_read_lines(f[[m]]$ctl)
    p_all <- stats::setNames(e$all$value, e$all$raw_name)
    attr(p_all, "fixed") <- stats::setNames(as.list(e$all$fixed), e$all$raw_name)
    ctl_b <- .nm_cc_ctl(lines, p_all, "boot.csv", keep_est = TRUE)
    data_src <- .nm_extract_data_path(f[[m]]$ctl)
    if (!file.exists(data_src)) stop("Data file not found: ", data_src, call. = FALSE)
    inp <- .nm_extract_input_names(f[[m]]$ctl)
    id_idx <- .nm_col_index(inp, "ID")
    if (is.na(id_idx)) stop("No ID column in $INPUT of ", f[[m]]$ctl, call. = FALSE)
    raw <- .nm_read_data(data_src, .nm_data_comment_char(lines), sep = sep, id_idx = id_idx)
    list(ctl = ctl_b, raw = raw)
  })
  ids <- unique(mod[[1]]$raw$id)
  if (!setequal(ids, unique(mod[[2]]$raw$id)))
    stop("The data files of the two runs do not contain the same subjects.", call. = FALSE)
  N <- length(ids)
  if (N != length(d))
    warning(sprintf("%d subjects in the data, %d with iOFV in both runs.", N, length(d)), call. = FALSE)
  set.seed(seed)
  plan <- lapply(seq_len(n_boot), function(b) sample(ids, N, replace = TRUE))
  out_csv <- file.path(work_dir, "boot_counts.csv")
  done <- if (file.exists(out_csv)) utils::read.csv(out_csv)$resample else integer(0)
  ok_status <- c("successful", if (accept_rounding) "rounding_errors")
  name <- function(b, m) sprintf("b%04d_r%d", b, m)
  collect <- function(b) {
    st <- vapply(1:2, function(m) .nm_cc_first_status(file.path(work_dir, name(b, m),
                                                               paste0(name(b, m), ".lst"))), "")
    ph <- lapply(1:2, function(m) .nm_cc_phi(work_dir, name(b, m)))
    acc <- st %in% ok_status & !vapply(ph, is.null, TRUE)
    row <- data.frame(resample = b, status_1 = st[1], status_2 = st[2], accepted = all(acc))
    for (cn in names(corr)) row[[paste0("B_", cn)]] <- NA_real_
    if (all(acc)) {
      a <- ph[[1]]$OBJ[match(seq_len(N), ph[[1]]$ID)]; z <- ph[[2]]$OBJ[match(seq_len(N), ph[[2]]$ID)]
      if (!anyNA(a) && !anyNA(z)) {
        db <- (a - z) / 2
        for (cn in names(corr)) row[[paste0("B_", cn)]] <- sum(db - corr[[cn]] / N > 0)
      } else row$accepted <- FALSE
    }
    utils::write.table(row, out_csv, sep = ",", row.names = FALSE, append = file.exists(out_csv),
                       col.names = !file.exists(out_csv))
    if (!isTRUE(keep_runs)) unlink(file.path(work_dir, c(name(b, 1), name(b, 2))), recursive = TRUE)
  }
  todo <- setdiff(seq_len(n_boot), done)
  say(sprintf("Bootstrap of the Clarke test: %d resamples (%d to run, 2 refits each) in %s",
              n_boot, length(todo), work_dir))
  prep <- function(job, slot = 1L) {
    nm <- name(job$b, job$m); rdir <- file.path(work_dir, nm)
    dir.create(rdir, showWarnings = FALSE)
    writeLines(mod[[job$m]]$ctl, file.path(rdir, paste0(nm, ".ctl")))
    .nm_write_replicate(mod[[job$m]]$raw, plan[[job$b]], file.path(rdir, "boot.csv"), sep = sep)
    list(dir = rdir, name = nm)
  }
  jobs <- unlist(lapply(todo, function(b) list(list(b = b, m = 1L), list(b = b, m = 2L))),
                 recursive = FALSE)
  n_cores <- .nm_resolve_cores(n_cores)
  if (length(jobs)) {
    if (n_cores > 1L) {
      fin <- new.env()
      .nm_run_queue(jobs, nmfe_path, n_cores, prepare = prep, verbose = verbose,
                    label = "bootstrap refits",
                    finish = function(job, slot, st, secs) {
                      key <- as.character(job$b)
                      fin[[key]] <- c(fin[[key]], job$m)
                      if (all(1:2 %in% fin[[key]])) collect(job$b)
                    })
    } else {
      for (b in todo) {
        for (m in 1:2) { s <- prep(list(b = b, m = m)); suppressWarnings(.nm_launch(nmfe_path, s$dir, s$name)) }
        collect(b)
        say(sprintf("  resample %d/%d", b, n_boot))
      }
    }
  }
  res <- utils::read.csv(out_csv)
  res <- res[!duplicated(res$resample, fromLast = TRUE), , drop = FALSE]
  tab <- do.call(rbind, lapply(names(corr), function(cn) {
    B <- sum(d - corr[[cn]] / length(d) > 0)
    st <- .nm_cc_boot_stat(B, res[[paste0("B_", cn)]][res$accepted], length(d))
    data.frame(test = "Clarke (bootstrap)", correction = cn, statistic = B, p = st$p,
               var_ratio = st$var_ratio, n_resamples = st$M, p_percentile = st$p_percentile,
               stringsAsFactors = FALSE)
  }))
  n_acc <- sum(res$accepted)
  if (n_acc < n_boot)
    say(sprintf("Bootstrap: %d of %d resamples kept (both refits accepted).", n_acc, n_boot))
  list(table = tab, counts = res, work_dir = work_dir, n_boot = n_boot, seed = seed)
}
