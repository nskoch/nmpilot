# =============================================================================
# nm_benchmark.R
# Check a computer before giving it NONMEM runs: is the OFV of the example
# project reproduced, and how many simultaneous runs give the best throughput?
#
# The example model (run2) is estimated in a few seconds, less than the time
# nmfe needs to compile it. For the timings, the subjects of the example data
# set are therefore copied `copies` times (new IDs): the maximum likelihood
# estimates do not change and the OFV is multiplied by `copies`, so that every
# timed run can still be checked against the OFV shipped with the package.
# =============================================================================

# Numbers of simultaneous runs tried by default.
.nm_bench_levels <- function(logical, physical) {
  x <- c(1L, 4L, 6L, 8L, 12L, 16L, 24L, 32L, 48L, 64L, physical, logical)
  if (logical < 4L) x <- c(x, 2L)
  as.integer(sort(unique(x[x <= logical])))
}

# Example data set with every subject repeated `copies` times (new IDs).
.nm_bench_data <- function(lines, copies) {
  head <- lines[1]
  body <- lines[-1]
  body <- body[nzchar(trimws(body))]
  id <- as.integer(sub(",.*$", "", body))
  rest <- sub("^[^,]*", "", body)
  shift <- max(id)
  c(head, unlist(lapply(seq_len(copies) - 1L, function(k) paste0(id + k * shift, rest))))
}

# Seconds spent by NONMEM itself (estimation, covariance, tables), without
# NM-TRAN and the compilation; NA when the .lst has no such line.
.nm_bench_nonmem_seconds <- function(lst_file) {
  x <- grep("^\\s*Elapsed .* time in seconds:", .nm_read_lst_lines(lst_file), value = TRUE)
  v <- suppressWarnings(as.numeric(sub("^.*seconds:\\s*", "", x)))
  v <- v[!is.na(v)]
  if (length(v)) sum(v) else NA_real_
}

# Smallest number of runs whose throughput is at least 95 % of the best one.
.nm_bench_recommend <- function(timings, threshold = 0.95) {
  ok <- timings[timings$ok & !is.na(timings$runs_per_hour), , drop = FALSE]
  if (!nrow(ok)) return(NA_integer_)
  min(ok$n_cores[ok$runs_per_hour >= threshold * max(ok$runs_per_hour)])
}

#' Test a computer before giving it NONMEM runs
#'
#' Runs the final model of the example project of the package (`run2`) to
#' answer two questions about a computer: does NONMEM give the expected
#' objective function value (OFV), and how many simultaneous runs give the
#' best throughput? The answer to the second one is a value for the `n_cores`
#' argument of [nm_run()], [nm_bootstrap()], [nm_jackknife()] and
#' [nm_profile()].
#'
#' @param nmfe_path Full path to the nmfe launcher
#'   (e.g. `"C:/nm76g64/run/nmfe76.bat"`).
#' @param n_cores Numbers of simultaneous runs to time, as a vector of whole
#'   numbers. `NULL` (default): 1, 4, 6, 8, 12, 16..., the physical cores and
#'   the logical cores, up to the number of logical cores.
#' @param reps Number of runs per core for each value of `n_cores` (default
#'   2: 12 simultaneous runs are timed on 24 runs).
#' @param copies Number of times the 60 subjects of the example are repeated
#'   in the timed runs (default 10, 600 subjects). With `copies = 1` a run
#'   takes a few seconds and mostly measures the compilation of the model.
#' @param work_dir Folder where the runs are made. `NULL` (default): a
#'   temporary folder. Give a local folder, not a synchronised one. The runs
#'   are made in a new subfolder `nm_benchmark_<date>`.
#' @param output_file Path of a `.csv` file for the timings, with the name of
#'   the computer, to compare several computers; `NULL` (default): no file.
#' @param overwrite Overwrite an existing `output_file`.
#' @param keep Keep the run folders (default `FALSE`). They are always kept
#'   when a run fails or gives another OFV.
#' @param verbose Print the progress.
#'
#' @details
#' The check runs the example as it is: the OFV must be within 0.01 of the
#' value shipped with the package (NONMEM 7.6). If it is not, the timings are
#' not made.
#'
#' In the timed runs, the subjects of the example are repeated `copies` times
#' with new IDs. The estimates stay the same and the OFV is multiplied by
#' `copies`, which is checked for every run (within 0.01 per copy).
#'
#' `n_recommended` is the smallest number of simultaneous runs that reaches
#' 95 % of the best throughput. Going beyond the physical cores can increase
#' the throughput, but every run is then slower: it is useful for many
#' independent runs (bootstrap, jackknife), not for a single one. With much
#' larger data sets than the example, the memory can be the limit instead.
#' Close the other programs before the test.
#'
#' @return An object of class `nm_benchmark`, a list with:
#'   \describe{
#'     \item{computer}{One-row data frame: name, operating system, R and
#'       nmpilot versions, logical and physical cores.}
#'     \item{check}{One-row data frame: `ofv`, `ofv_expected`, `ok`,
#'       `seconds`.}
#'     \item{timings}{One row per value of `n_cores`: `n_runs`, `n_failed`
#'       (runs without the expected OFV), `ok`, `wall_s` (total time),
#'       `run_s` (median time of a run, compilation included), `nonmem_s`
#'       (median time of NONMEM alone, from the `.lst`) and `runs_per_hour`.}
#'     \item{n_recommended}{Recommended `n_cores` (`NA` if no value could be
#'       timed).}
#'     \item{copies, nmfe_path, work_dir, output_file}{Settings; `work_dir`
#'       is `NA` when the run folders were removed.}
#'   }
#' @seealso [nm_cores()], [nm_run()]
#' @examples
#' \dontrun{
#' b <- nm_benchmark("C:/nm76g64/run/nmfe76.bat")
#' b
#' b$n_recommended
#' }
#' @export
nm_benchmark <- function(nmfe_path, n_cores = NULL, reps = 2, copies = 10,
                         work_dir = NULL, output_file = NULL, overwrite = FALSE,
                         keep = FALSE, verbose = TRUE) {
  # --- checks ----------------------------------------------------------------
  if (missing(nmfe_path) || !is.character(nmfe_path) || length(nmfe_path) != 1L)
    stop("nmfe_path must be the path of the nmfe launcher.", call. = FALSE)
  if (!file.exists(nmfe_path))
    stop("nmfe launcher not found: ", nmfe_path, call. = FALSE)
  whole <- function(x) is.numeric(x) && length(x) >= 1L && !anyNA(x) &&
    all(is.finite(x)) && all(x >= 1) && all(x == round(x))
  if (!whole(reps) || length(reps) != 1L)
    stop("reps must be a whole number >= 1.", call. = FALSE)
  if (!whole(copies) || length(copies) != 1L || copies > 100)
    stop("copies must be a whole number between 1 and 100.", call. = FALSE)
  cores <- nm_cores(verbose = FALSE)
  if (is.null(n_cores)) {
    n_cores <- .nm_bench_levels(cores$logical, cores$physical)
  } else {
    if (!whole(n_cores))
      stop("n_cores must be a vector of whole numbers >= 1.", call. = FALSE)
    n_cores <- sort(unique(as.integer(n_cores)))
    if (max(n_cores) > cores$logical)
      warning(sprintf("n_cores = %d exceeds the %d logical cores of this computer.",
                      max(n_cores), cores$logical), call. = FALSE)
  }
  if (!is.null(output_file)) {
    if (file.exists(output_file) && !overwrite)
      stop("File already exists: ", output_file, " (use overwrite = TRUE).", call. = FALSE)
    if (!dir.exists(dirname(output_file)))
      stop("Folder not found: ", dirname(output_file), call. = FALSE)
  }
  if (is.null(work_dir)) {
    work_dir <- tempdir()
  } else {
    if (!dir.exists(work_dir)) stop("Folder not found: ", work_dir, call. = FALSE)
    .nm_warn_synced_dir(normalizePath(work_dir, winslash = "/"))
  }
  nmfe_path <- normalizePath(nmfe_path, winslash = "/")
  root <- tempfile(format(Sys.time(), "nm_benchmark_%Y%m%d_%H%M%S_"),
                   tmpdir = normalizePath(work_dir, winslash = "/"))
  dir.create(root)
  say <- function(...) if (verbose) message(...)

  # --- example project -------------------------------------------------------
  ex <- system.file("extdata", "example", package = "nmpilot")
  ctl <- readLines(file.path(ex, "run2.ctl"), warn = FALSE)
  dat <- readLines(file.path(ex, "example_data.csv"), warn = FALSE)
  ofv_ref <- .nm_lst_ofv(file.path(ex, "run2.reg", "run2.lst"))
  # the data file is copied next to each control stream: relative $DATA, no
  # question of spaces or length in the path
  ctl <- sub("^\\$DATA\\s+\\S+", "$DATA bench.csv", ctl)

  # One series of `n` runs, at most `k` at a time
  series <- function(tag, n, k, copies) {
    d <- .nm_bench_data(dat, copies)
    names <- sprintf("%s_%03d", tag, seq_len(n))
    dirs <- file.path(root, paste0(names, ".reg"))
    for (i in seq_len(n)) {            # written before the clock starts
      dir.create(dirs[i])
      writeLines(ctl, file.path(dirs[i], paste0(names[i], ".ctl")))
      writeLines(d, file.path(dirs[i], "bench.csv"))
    }
    secs <- rep(NA_real_, n)
    t0 <- Sys.time()
    .nm_run_queue(as.list(seq_len(n)), nmfe_path, k,
                  prepare = function(i, slot) list(dir = dirs[i], name = names[i]),
                  finish = function(i, slot, status, seconds) secs[i] <<- seconds,
                  poll = 0.25, verbose = FALSE)
    wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    lst <- file.path(dirs, paste0(names, ".lst"))
    ofv <- vapply(lst, .nm_lst_ofv, numeric(1), USE.NAMES = FALSE)
    ok <- !is.na(ofv) & abs(ofv - copies * ofv_ref) <= 0.01 * copies + 1e-6
    nonmem <- vapply(lst, .nm_bench_nonmem_seconds, numeric(1), USE.NAMES = FALSE)
    if (all(ok) && !keep) unlink(dirs, recursive = TRUE, force = TRUE)
    list(wall = wall, seconds = secs, nonmem = nonmem, ofv = ofv, ok = ok)
  }

  # --- 1. same OFV as expected? ----------------------------------------------
  say(sprintf("1. Checking the OFV of the example (expected %.3f)", ofv_ref))
  s <- series("check", 1L, 1L, 1L)
  check <- data.frame(ofv = s$ofv, ofv_expected = ofv_ref, ok = s$ok, seconds = s$seconds)
  say(sprintf("   OFV = %s: %s", if (is.na(s$ofv)) "none" else sprintf("%.3f", s$ofv),
              if (s$ok) "OK" else "NOT the expected value"))

  # --- 2. timings ------------------------------------------------------------
  timings <- NULL
  if (check$ok) {
    say(sprintf("2. Timing %d subjects per run, %d run(s) per core",
                60L * as.integer(copies), as.integer(reps)))
    for (k in n_cores) {
      n <- as.integer(k * reps)
      s <- series(sprintf("n%02d", k), n, k, as.integer(copies))
      row <- data.frame(n_cores = k, n_runs = n, n_failed = sum(!s$ok), ok = all(s$ok),
                        wall_s = s$wall, run_s = stats::median(s$seconds),
                        nonmem_s = stats::median(s$nonmem),
                        runs_per_hour = 3600 * n / s$wall)
      timings <- rbind(timings, row)
      say(sprintf("   %2d at a time: %5.0f s for %d runs, %.0f runs per hour%s", k, s$wall, n,
                  row$runs_per_hour,
                  if (row$ok) "" else sprintf(" - %d WITHOUT the expected OFV", row$n_failed)))
    }
  } else {
    say("   Timings not made. Look at the .lst and .log files in ", root)
  }

  all_ok <- check$ok && all(timings$ok)
  if (all_ok && !keep) unlink(root, recursive = TRUE, force = TRUE)
  si <- Sys.info()
  out <- list(
    computer = data.frame(computer = si[["nodename"]],
                          os = paste(si[["sysname"]], si[["release"]]),
                          r_version = as.character(getRversion()),
                          nmpilot_version = as.character(utils::packageVersion("nmpilot")),
                          logical_cores = cores$logical, physical_cores = cores$physical),
    check = check, timings = timings,
    n_recommended = if (is.null(timings)) NA_integer_ else .nm_bench_recommend(timings),
    copies = as.integer(copies), nmfe_path = nmfe_path,
    work_dir = if (dir.exists(root)) root else NA_character_,
    output_file = if (is.null(output_file) || is.null(timings)) NA_character_ else output_file)
  class(out) <- "nm_benchmark"
  if (!is.na(out$output_file))
    utils::write.csv(cbind(out$computer, date = format(Sys.time(), "%Y-%m-%d %H:%M"),
                           copies = out$copies, timings, n_recommended = out$n_recommended),
                     output_file, row.names = FALSE)
  out
}

#' @export
print.nm_benchmark <- function(x, ...) {
  p <- x$computer
  cat(sprintf("NONMEM benchmark of %s (%d physical, %d logical cores)\n",
              p$computer, p$physical_cores, p$logical_cores))
  cat(sprintf("OFV of the example: %s, expected %.3f: %s\n",
              if (is.na(x$check$ofv)) "none" else sprintf("%.3f", x$check$ofv),
              x$check$ofv_expected, if (x$check$ok) "OK" else "NOT OK"))
  if (!is.null(x$timings)) {
    t <- x$timings
    base <- t$runs_per_hour[1]
    show <- data.frame(n_cores = t$n_cores, runs = t$n_runs, failed = t$n_failed,
                       run_s = round(t$run_s, 1), nonmem_s = round(t$nonmem_s, 1),
                       runs_per_hour = round(t$runs_per_hour),
                       gain = sprintf("x%.2f", t$runs_per_hour / base))
    cat(sprintf("\nThroughput (%d subjects per run; gain relative to n_cores = %d):\n",
                60L * x$copies, t$n_cores[1]))
    print(show, row.names = FALSE)
    if (is.na(x$n_recommended)) {
      cat("\nNo recommendation: some runs failed for every n_cores.\n")
    } else {
      cat(sprintf("\nRecommended: n_cores = %d", x$n_recommended))
      if (x$n_recommended > p$physical_cores)
        cat(" (more than the physical cores: for many independent runs)")
      cat("\n")
    }
  }
  if (!is.na(x$work_dir)) cat("Run folders kept in", x$work_dir, "\n")
  if (!is.na(x$output_file)) cat("Timings written to", x$output_file, "\n")
  invisible(x)
}
