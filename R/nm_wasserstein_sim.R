# =============================================================================
# nm_wasserstein_sim.R
# Test of W by simulation of the base model (parametric bootstrap):
# control streams that simulate and estimate again, reader of their outputs.
# =============================================================================

# Final estimates of a run, all elements (also the fixed ones): last table of
# the .ext file.
.nm_ws_estimates <- function(ext) {
  lines <- .nm_read_lines(ext)
  starts <- grep("^TABLE NO\\.", lines)
  if (length(starts)) lines <- lines[(max(starts) + 1L):length(lines)]
  df <- tryCatch(utils::read.table(text = lines, header = TRUE, check.names = FALSE),
                 error = function(e) NULL)
  fin <- if (is.null(df) || !"ITERATION" %in% names(df)) NULL else
    df[df$ITERATION == -1000000000, , drop = FALSE]
  if (is.null(fin) || !nrow(fin))
    stop("No final estimates (ITERATION -1000000000) in ", ext, call. = FALSE)
  v <- suppressWarnings(as.numeric(unlist(fin[1, ])))
  names(v) <- names(fin)
  v
}

.nm_ws_num <- function(x) sprintf("%.8g", x)

# $THETA: the initial values are replaced where they are written, with the
# bounds, FIX, labels and comments kept.
.nm_ws_set_theta <- function(lines, est) {
  th <- .nm_ctl_theta_parse(lines)
  if (!nrow(th)) return(lines)
  if (anyDuplicated(th[, c("line", "start")]))
    stop("Repeated THETAs, (...)xN, are not supported: write them one by one.", call. = FALSE)
  val <- est[paste0("THETA", th$theta)]
  if (anyNA(val)) stop("The .ext file and $THETA do not have the same number of THETAs.", call. = FALSE)
  for (i in rev(seq_len(nrow(th)))) {
    v <- val[[i]]; lo <- th$lower[i]; up <- th$upper[i]
    if (th$fixed[i]) tok <- paste(.nm_ws_num(v), "FIX")
    else {
      # NM-TRAN refuses an initial estimate equal to 0 or to a bound
      eps <- 1e-4 * max(abs(v), 1e-4)
      if (!is.na(lo) && v <= lo) v <- lo + eps
      if (!is.na(up) && v >= up) v <- up - eps
      if (v == 0) v <- eps
      tok <- if (is.na(lo) && is.na(up)) .nm_ws_num(v)
             else sprintf("(%s, %s%s)", if (is.na(lo)) "-INF" else .nm_ws_num(lo), .nm_ws_num(v),
                          if (is.na(up)) "" else paste0(", ", .nm_ws_num(up)))
    }
    l <- lines[th$line[i]]
    lines[th$line[i]] <- paste0(substr(l, 1L, th$start[i] - 1L), tok,
                                substr(l, th$end[i] + 1L, nchar(l)))
  }
  lines
}

# $OMEGA and $SIGMA: each record is written again with the final estimates
# (same structure, FIX kept); SAME records are not changed.
.nm_ws_set_random <- function(lines, rec, est) {
  p <- .nm_ctl_random_parse(lines, rec)$eta
  if (!length(p) || !nrow(p)) return(lines)
  el <- function(i, j) {
    v <- est[sprintf("%s(%d,%d)", rec, max(i, j), min(i, j))]
    if (is.na(v)) stop("The .ext file and $", rec, " do not match.", call. = FALSE)
    v[[1]]
  }
  starts <- grep(paste0("^\\s*\\$", substr(rec, 1, 3), "[A-Z]*"), lines, ignore.case = TRUE)
  ctrl <- grep("^\\s*\\$[A-Za-z]", lines)
  out <- lines; k <- 0L; new <- vector("list", length(starts)); last <- integer(length(starts))
  for (s in seq_along(starts)) {
    nxt <- ctrl[ctrl > starts[s]]
    e <- if (length(nxt)) nxt[1] - 1L else length(lines)
    last[s] <- e
    code <- sub(";.*$", "", lines[starts[s]:e])
    txt <- toupper(paste(code, collapse = " "))
    n <- nrow(.nm_ctl_random_parse(lines[starts[s]:e], rec)$eta)
    if (grepl("\\bSAME\\b", txt)) {
      m <- regmatches(txt, regexec("\\bSAME\\s*\\(\\s*([0-9]+)\\s*\\)", txt))[[1]]
      b <- regmatches(txt, regexec("\\bBLOCK\\s*\\(\\s*([0-9]+)\\s*\\)", txt))[[1]]
      size <- if (length(b) == 2L) as.integer(b[2]) else prev
      k <- k + size * (if (length(m) == 2L) as.integer(m[2]) else 1L)
      new[[s]] <- lines[starts[s]:e]
      next
    }
    id <- k + seq_len(n); k <- k + n; prev <- n
    row <- p[match(id, p$eta), ]
    com <- ifelse(is.na(row$omega_comment), "", paste0(" ;", row$omega_comment))
    fixed <- row$omega_fixed
    pos <- function(v) if (v > 0) v else 1e-6
    if (grepl("\\bBLOCK\\b", txt)) {
      new[[s]] <- c(sprintf("$%s BLOCK(%d)%s", rec, n, if (any(fixed)) " FIX" else ""),
                    vapply(seq_len(n), function(i) paste0("  ", paste(vapply(seq_len(i), function(j) {
                      v <- el(id[i], id[j]); .nm_ws_num(if (i == j && !any(fixed)) pos(v) else v)
                    }, ""), collapse = " "), com[i]), ""))
    } else {
      new[[s]] <- c(paste0("$", rec),
                    vapply(seq_len(n), function(i) {
                      v <- el(id[i], id[i])
                      paste0("  ", if (fixed[i]) paste(.nm_ws_num(v), "FIX") else .nm_ws_num(pos(v)), com[i])
                    }, ""))
    }
  }
  for (s in rev(seq_along(starts)))
    out <- c(out[seq_len(starts[s] - 1L)], new[[s]],
             if (last[s] < length(out)) out[(last[s] + 1L):length(out)])
  out
}

#' Control streams that simulate and estimate again the base model
#'
#' Writes the control streams of the test by simulation of
#' [nm_wasserstein()] (`sims`). NONMEM simulates the study `n_sim` times with
#' the final estimates of the run, the same subjects, doses and sampling times
#' and no covariate effect other than those of the model, and estimates the
#' model again on each simulated data set. The estimated ETA of these data
#' sets show what `W` is when the covariate has no effect, with the same
#' shrinkage and the same bias of the estimation method as in the study.
#'
#' The new control streams are copies of the one of the run, with the final
#' estimates as initial estimates (bounds, `FIX` and structure of `$OMEGA` and
#' `$SIGMA` kept) and the record
#' \preformatted{$SIMULATION (seed) SUBPROBLEMS=n}
#' before `$ESTIMATION`. `$COVARIANCE` and `$TABLE` are removed. Each run holds
#' `n` simulated data sets, in the same `.phi` and `.ext` files. The original
#' run is not modified.
#'
#' The computing time is about `n_sim` times the one of the run, divided by the
#' number of runs made at the same time: give `n_files` the number of cores and
#' use `n_cores` in [nm_run()].
#'
#' @param run Run directory (e.g. `"run1.reg"`) or path prefix (`"dir/run1"`),
#'   with its `.ctl`, `.ext` and `.phi` files.
#' @param n_sim Number of simulated data sets (default 99). The smallest
#'   p-value is `1 / (n_sim + 1)`.
#' @param n_files Number of control streams over which the `n_sim` data sets
#'   are spread (default 1).
#' @param output_dir Directory of the new control streams. Default: the analysis
#'   directory (parent of a `.reg`/`.nm7` run directory, otherwise the directory
#'   of the control stream), so that the `$DATA` path stays valid.
#' @param name Name of the new runs. Default `"<run>_wsim"`; with `n_files > 1`,
#'   followed by the file number.
#' @param seed Seed of the simulation in NONMEM (default 2025); each file has
#'   its own.
#' @return Invisibly, the paths of the control streams written.
#' @details The model must be estimated by FO, FOCE or Laplace. Not supported:
#'   several `$PROBLEM`, `$MIX`, `$PRIOR`, `$MSFI`, an existing `$SIMULATION`,
#'   likelihood models and M3 censoring (`F_FLAG`, `LIKELIHOOD`), `$OMEGA` or
#'   `$SIGMA` written as standard deviations, correlations or Cholesky factors,
#'   and `MAXEVAL=0`. `Y` must be the simulated observation.
#' @examples
#' ex <- system.file("extdata", "example", package = "nmpilot")
#' p <- nm_wasserstein_sim_ctl(file.path(ex, "run1.reg"), n_sim = 100, n_files = 4,
#'                             output_dir = tempdir())
#' basename(p)
#' cat(tail(readLines(p[1]), 20), sep = "\n")
#' @seealso [nm_wasserstein()], [nm_run()], [nm_eta_draws_ctl()]
#' @export
nm_wasserstein_sim_ctl <- function(run, n_sim = 99L, n_files = 1L, output_dir = NULL,
                                   name = NULL, seed = 2025L) {
  int <- function(x, nm) {
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x != round(x) || x < 1)
      stop("`", nm, "` must be an integer, 1 or more.", call. = FALSE)
    as.integer(x)
  }
  n_sim <- int(n_sim, "n_sim"); n_files <- int(n_files, "n_files"); seed <- int(seed, "seed")
  if (n_files > n_sim) stop("`n_files` must not exceed `n_sim`.", call. = FALSE)
  if (!is.character(run) || length(run) != 1L || is.na(run))
    stop("`run` must be one run directory or path prefix.", call. = FALSE)
  f <- .nm_w_run_files(sub("\\.(ctl|mod)$", "", run, ignore.case = TRUE))
  if (is.na(f$ctl)) stop("No control stream found for run: ", run, call. = FALSE)
  if (is.na(f$ext)) stop("No .ext file (final estimates) found for run: ", run, call. = FALSE)
  lines <- .nm_read_lines(f$ctl)
  code <- toupper(.nm_ctl_strip_comments(lines))
  has <- function(pat) any(grepl(pat, code, perl = TRUE))
  no <- function(...) stop(..., call. = FALSE)
  if (sum(grepl("^\\s*\\$PROB", code)) > 1L) no("Control streams with several $PROBLEM are not supported.")
  if (has("^\\s*\\$MIX")) no("Mixture models ($MIX) are not supported.")
  if (has("^\\s*\\$(PRIOR|THETAP|OMEGAP|SIGMAP|MSF)")) no("$PRIOR and $MSFI are not supported.")
  if (has("^\\s*\\$SIM")) no("The control stream already has a $SIMULATION record.")
  if (has("\\bF_FLAG\\b|\\b-2LL\\b|\\b(LIKE|LIKELIHOOD)\\b"))
    no("Likelihood models and censored data (F_FLAG, LIKELIHOOD) are not supported.")
  if (!has("^\\s*\\$EST")) no("No $ESTIMATION record in ", f$ctl)
  if (.nm_ob_est_options(lines)$other)
    no("The model must be estimated by FO, FOCE or Laplace only (no SAEM, IMP, ITS or BAYES step).")
  est_txt <- .nm_ctl_records_text(lines, "EST[A-Z]*")
  if (any(grepl("\\bMAX[A-Z]*\\s*=\\s*0\\b", est_txt)))
    no("MAXEVAL=0: the model is not estimated by this run.")
  rnd <- paste(c(.nm_ctl_records_text(lines, "OMEGA"), .nm_ctl_records_text(lines, "SIGMA")), collapse = " ")
  if (grepl("\\b(SD|STANDARD|CORR?E?L?A?T?I?O?N?|CHOLESKY|VALUES)\\b|\\)\\s*X\\s*[0-9]", rnd, perl = TRUE))
    no("$OMEGA and $SIGMA must be written as variances and covariances (no SD, CORRELATION, ",
       "CHOLESKY, VALUES or repetition).")

  est <- .nm_ws_estimates(f$ext)
  for (r in c("COV", "TAB")) lines <- .nm_strip_record(lines, r)
  lines <- .nm_ws_set_theta(lines, est)
  for (r in c("OMEGA", "SIGMA")) lines <- .nm_ws_set_random(lines, r, est)
  rec <- cumsum(grepl("^\\s*\\$[A-Za-z]", lines))
  in_est <- rec > 0 & grepl("^\\s*\\$EST", lines[match(rec, rec)], ignore.case = TRUE)
  lines[in_est] <- gsub("\\b(MSFO?|FILE)\\s*=\\s*\\S+", "", lines[in_est], ignore.case = TRUE, perl = TRUE)
  first <- which(in_est)[1]

  if (is.null(name)) name <- paste0(f$stem, "_wsim")
  if (is.null(output_dir)) {
    d <- dirname(f$ctl)
    output_dir <- if (grepl("\\.(reg|nm7)$", d, ignore.case = TRUE)) dirname(d) else d
  }
  n <- rep(n_sim %/% n_files, n_files) + (seq_len(n_files) <= n_sim %% n_files)
  path <- file.path(output_dir, paste0(name, if (n_files > 1L) seq_len(n_files), ".ctl"))
  old <- path[file.exists(path)]
  if (any(normalizePath(old) == normalizePath(f$ctl)))
    no("The new control stream would replace the original one: change `name`.")
  for (j in seq_len(n_files))
    writeLines(append(lines, c(
      "; ---- nmpilot: simulation with the final estimates, then estimation ----",
      sprintf("$SIMULATION (%d) SUBPROBLEMS=%d", seed + j - 1L, n[j])), after = first - 1L), path[j])
  invisible(path)
}

# Tables of a .phi or .ext file, one per simulated data set (last table of each
# subproblem: with several estimation steps, the last step).
.nm_ws_tables <- function(file) {
  lines <- .nm_read_lines(file)
  starts <- grep("^TABLE NO\\.", lines)
  sub_no <- suppressWarnings(as.integer(sub(".*Subproblem=([0-9]+).*", "\\1", lines[starts])))
  ends <- c(starts[-1] - 1L, length(lines))
  keep <- which(!duplicated(sub_no, fromLast = TRUE) & !is.na(sub_no))
  out <- lapply(keep, function(i) {
    l <- lines[(starts[i] + 1L):ends[i]]
    tryCatch(utils::read.table(text = l[nzchar(trimws(l))], header = TRUE, check.names = FALSE),
             error = function(e) NULL)
  })
  names(out) <- sub_no[keep]
  out
}

# Standardized ETA: estimated ETA divided by the standard deviation expected
# from OMEGA and from the conditional variance (ETC) of the subject.
.nm_ws_standardize <- function(eta, etc, omega) eta / sqrt(pmax(omega - etc, 1e-3 * omega))

# Standardized ETA(k) of the simulated data sets: list of data.frames (ID, z).
# `dirs`: directories of the runs of nm_wasserstein_sim_ctl().
.nm_ws_read <- function(dirs, k) {
  out <- list(); bad <- 0L
  for (d in dirs) {
    f <- .nm_w_run_files(d)
    if (is.na(f$ext)) stop("No .ext file in ", d, call. = FALSE)
    if (is.na(f$ctl) || !any(grepl("^\\s*\\$SIM", .nm_read_lines(f$ctl), ignore.case = TRUE)))
      stop("Not a run of nm_wasserstein_sim_ctl() (no $SIMULATION record): ", d, call. = FALSE)
    asked <- .nm_ctl_strip_comments(.nm_read_lines(f$ctl))
    asked <- regmatches(asked, regexec("SUBPROBLEMS\\s*=\\s*([0-9]+)", asked, ignore.case = TRUE))
    asked <- as.integer(unlist(lapply(asked, `[`, 2)))
    asked <- asked[!is.na(asked)][1]
    phi <- .nm_ws_tables(f$phi); ext <- .nm_ws_tables(f$ext)
    got <- 0L
    for (s in intersect(names(phi), names(ext))) {
      p <- phi[[s]]; e <- ext[[s]]
      cols <- c("ID", sprintf("ETA(%d)", k), sprintf("ETC(%d,%d)", k, k))
      om_col <- sprintf("OMEGA(%d,%d)", k, k)
      if (is.null(p) || is.null(e) || !all(cols %in% names(p)) || !om_col %in% names(e)) next
      om <- suppressWarnings(as.numeric(e[[om_col]][e$ITERATION == -1000000000]))
      eta <- suppressWarnings(as.numeric(p[[cols[2]]])); etc <- suppressWarnings(as.numeric(p[[cols[3]]]))
      if (length(om) != 1L || !is.finite(om) || om <= 0 || any(!is.finite(c(eta, etc)))) next
      out[[length(out) + 1L]] <- data.frame(ID = as.numeric(p$ID), z = .nm_ws_standardize(eta, etc, om))
      got <- got + 1L
    }
    bad <- bad + max(0L, asked - got, na.rm = TRUE)
  }
  list(sets = out, failed = bad)
}

# Directories of the simulation runs of one run: `<run>_wsim*.reg` beside it.
.nm_ws_find <- function(f) {
  up <- if (grepl("\\.(reg|nm7)$", f$dir, ignore.case = TRUE)) dirname(f$dir) else f$dir
  d <- list.dirs(up, recursive = FALSE)
  s <- tolower(sub("\\.(reg|nm7)$", "", basename(d), ignore.case = TRUE))
  stem <- paste0(tolower(f$stem), "_wsim")
  ok <- startsWith(s, stem) & grepl("^[0-9]*$", substring(s, nchar(stem) + 1L))
  sort(d[ok])
}

# Sum of W over all the pairs of groups (W for two groups).
.nm_ws_stat <- function(z, id, ids) {
  x <- lapply(ids, function(i) z[id %in% i])
  p <- utils::combn(length(ids), 2)
  sum(vapply(seq_len(ncol(p)), function(j) .nm_w1(x[[p[1, j]]], x[[p[2, j]]]), numeric(1)))
}

# Observed W of the standardized ETA, its values in the simulated data sets and
# p = (number of simulated W >= observed W + 1) / (number of data sets + 1).
.nm_ws_test <- function(obs, sets, ids) {
  w <- .nm_ws_stat(obs$z, obs$ID, ids)
  s <- vapply(sets, function(d) .nm_ws_stat(d$z, d$ID, ids), numeric(1))
  list(W = w, p = (sum(s >= w - 1e-12) + 1) / (length(s) + 1), sim = s,
       n_groups = length(ids), n = sum(obs$ID %in% unlist(ids)))
}
