# =============================================================================
# nm_wasserstein.R
# Distribution-based covariate assessment with the Wasserstein distance.
#
# Implements the method of:
#   Simon N, Hulot JS, von Fabeck K. Distribution-based covariate assessment
#   using Wasserstein distance in population pharmacokinetic models.
#   Front Pharmacol. 2026;17:1804989. doi:10.3389/fphar.2026.1804989
#
# For each run and each covariate, the empirical Bayes estimates (EBE) of one
# ETA are split into two groups of subjects (levels of a categorical
# covariate, or extreme quartiles Q1 / Q4 of a continuous one) and compared
# with the 1-Wasserstein distance W and a permutation test. A covariate that
# is well accounted for by the model leaves no residual distributional signal
# in the ETA. A Wasserstein-based R2 compares the overall size of the ETA
# distribution (its distance to 0) with a reference run.
# =============================================================================


# ---- Wasserstein distance (order 1, one dimension) --------------------------

# W1 between two samples: area between their empirical distribution functions,
#   W1 = integral |F_x(t) - F_y(t)| dt
# equal to the quantile-function form integral_0^1 |Fx^-1(u) - Fy^-1(u)| du.
.nm_w1 <- function(x, y) {
  x <- sort(x[is.finite(x)])
  y <- sort(y[is.finite(y)])
  if (!length(x) || !length(y)) return(NA_real_)
  z <- sort(unique(c(x, y)))
  if (length(z) < 2L) return(0)
  fx <- findInterval(z, x) / length(x)
  fy <- findInterval(z, y) / length(y)
  sum(abs(fx - fy)[-length(z)] * diff(z))
}

# W1 between a sample and a point mass at 0 (mean absolute value).
.nm_w1_to_zero <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  mean(abs(x))
}

# Permutation test of W1 between two groups.
#   p = (number of permuted W >= observed W + 1) / (n_perm + 1)
.nm_w_perm <- function(x, y, n_perm = 10000L, seed = NULL) {
  x <- as.numeric(x); y <- as.numeric(y)
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 2L || length(y) < 2L)
    return(list(W = NA_real_, p = NA_real_))
  w_obs <- .nm_w1(x, y)
  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv())
            else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    set.seed(seed)
  }
  pooled <- c(x, y)
  nx <- length(x)
  w_perm <- vapply(seq_len(n_perm), function(i) {
    s <- sample(pooled)
    .nm_w1(s[seq_len(nx)], s[-seq_len(nx)])
  }, numeric(1))
  list(W = w_obs, p = (sum(w_perm >= w_obs) + 1) / (n_perm + 1))
}

# Global test over G >= 3 groups: the statistic is the sum of W1 over all pairs
# of groups, and one permutation of the group labels gives one p-value, so that
# no correction for multiple comparisons is needed. `g`: group of each value.
#   p = (number of permuted sums >= observed sum + 1) / (n_perm + 1)
.nm_w_global <- function(x, g, n_perm = 10000L, seed = NULL) {
  x <- as.numeric(x)
  ok <- is.finite(x) & !is.na(g)
  x <- x[ok]; g <- as.integer(factor(g[ok]))
  size <- tabulate(g)
  if (length(size) < 3L || any(size < 2L))
    return(list(W = NA_real_, p = NA_real_, n_groups = length(size), n = length(x)))
  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv())
            else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    set.seed(seed)
  }
  n <- length(x)
  o <- order(x); step <- diff(x[o]); lab <- g[o]
  pairs <- utils::combn(length(size), 2)
  # One column of `m` per set of labels, in the order of the sorted values.
  stat <- function(m) {
    ecdf <- lapply(seq_along(size), function(k)
      apply(m == k, 2, cumsum)[-n, , drop = FALSE] / size[k])
    w <- 0
    for (j in seq_len(ncol(pairs)))
      w <- w + colSums(abs(ecdf[[pairs[1, j]]] - ecdf[[pairs[2, j]]]) * step)
    w
  }
  obs <- stat(matrix(lab, n))
  above <- 0; done <- 0L
  while (done < n_perm) {                    # by blocks, to limit the memory used
    b <- min(1000L, n_perm - done)
    m <- vapply(seq_len(b), function(i) sample(lab), integer(n))
    above <- above + sum(stat(m) >= obs - 1e-12)
    done <- done + b
  }
  list(W = obs, p = (above + 1) / (n_perm + 1), n_groups = length(size), n = n)
}

# Test on random draws of the ETA from the conditional distribution of each
# subject. `x`: matrix subjects x draws; `g`: group of each subject (NA: not
# used). The statistic is the mean over the draws of W (two groups) or of the
# sum of W over all the pairs of groups; the subjects are permuted with all
# their draws. Averaging the draws of each subject first would bring the
# shrinkage back: W is averaged, not the draws.
#   p = (number of permuted statistics >= observed one + 1) / (n_perm + 1)
.nm_w_draws <- function(x, g, n_perm = 10000L, seed = NULL) {
  ok <- !is.na(g)
  x <- x[ok, , drop = FALSE]; g <- as.integer(factor(g[ok]))
  n <- nrow(x); size <- tabulate(g)
  if (length(size) < 2L || any(size < 2L))
    return(list(W = NA_real_, p = NA_real_, n_groups = length(size), n = n))
  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv())
            else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    set.seed(seed)
  }
  pairs <- utils::combn(length(size), 2)
  ord <- apply(x, 2, order)                  # one sort per draw, for all the permutations
  step <- vapply(seq_len(ncol(x)), function(d) diff(x[ord[, d], d]), numeric(n - 1L))
  # One column of `m` per set of labels, in the order of the subjects.
  stat <- function(m) {
    w <- 0
    for (d in seq_len(ncol(x))) {
      md <- m[ord[, d], , drop = FALSE]
      ecdf <- lapply(seq_along(size), function(k)
        matrix(cumsum(md == k), n)[-n, , drop = FALSE])
      for (k in seq_along(size))             # cumsum over the columns: restart at each one
        ecdf[[k]] <- (ecdf[[k]] - rep((seq_len(ncol(m)) - 1) * size[k], each = n - 1L)) / size[k]
      for (j in seq_len(ncol(pairs)))
        w <- w + colSums(abs(ecdf[[pairs[1, j]]] - ecdf[[pairs[2, j]]]) * step[, d])
    }
    w / ncol(x)
  }
  obs <- stat(matrix(g, n))
  above <- 0; done <- 0L
  while (done < n_perm) {                    # by blocks, to limit the memory used
    b <- min(1000L, n_perm - done)
    m <- vapply(seq_len(b), function(i) sample(g), integer(n))
    above <- above + sum(stat(m) >= obs - 1e-12)
    done <- done + b
  }
  list(W = obs, p = (above + 1) / (n_perm + 1), n_groups = length(size), n = n)
}

# Eta-shrinkage (%) of a group of subjects, from the conditional variances of
# the .phi file (ETC): 100 * (1 - sqrt(1 - mean(ETC) / OMEGA)). Same scale as
# 1 - sd(EBE)/sqrt(OMEGA), but it measures the information of the data only: a
# group whose true ETA are more dispersed does not change it.
.nm_w_group_shrinkage <- function(etc, omega) {
  etc <- etc[is.finite(etc)]
  if (!length(etc) || !is.finite(omega) || omega <= 0) return(NA_real_)
  100 * (1 - sqrt(max(0, 1 - mean(etc) / omega)))
}


# ---- Inputs -------------------------------------------------------------------

# Locate the files of one run: a run directory (.reg/.nm7/any) or a path prefix.
.nm_w_run_files <- function(run) {
  if (dir.exists(run)) {
    d <- run
    phi <- list.files(d, pattern = "(?i)\\.phi$", full.names = TRUE)
    if (!length(phi)) stop("No .phi file in run directory: ", run, call. = FALSE)
    stem <- tools::file_path_sans_ext(basename(phi[1]))
    if (length(phi) > 1L) {
      dstem <- tools::file_path_sans_ext(basename(d))
      hit <- phi[tolower(tools::file_path_sans_ext(basename(phi))) == tolower(dstem)]
      if (length(hit)) { phi <- hit; stem <- dstem }
    }
    phi <- phi[1]
  } else {
    phi <- paste0(run, ".phi")
    if (!file.exists(phi)) stop("Run not found (no directory and no ", phi, ").", call. = FALSE)
    d <- dirname(run); stem <- basename(run)
  }
  pick <- function(ext) {
    f <- file.path(d, paste0(stem, ".", ext))
    if (file.exists(f)) return(f)
    g <- list.files(d, pattern = paste0("(?i)\\.", ext, "$"), full.names = TRUE)
    if (length(g) == 1L) g else NA_character_
  }
  list(dir = d, stem = stem, phi = phi, ext = pick("ext"), ctl = pick("ctl"),
       ets = pick("ets"))
}

# Read a NONMEM .phi file; with several TABLE blocks, the last one is kept.
# `eta_table = TRUE`: the last block with ETA columns. The blocks of the SAEM
# steps that draw the ETA hold PHI columns (conditional means) instead.
.nm_w_read_phi <- function(file, eta_table = FALSE) {
  lines <- .nm_read_lines(file)
  starts <- grep("^TABLE NO\\.", lines)
  if (eta_table && length(starts) > 1L) {
    last <- rev(which(grepl("ETA(1)", lines[starts + 1L], fixed = TRUE)))[1]
    if (!is.na(last) && last < length(starts)) {
      lines <- lines[seq_len(starts[last + 1L] - 1L)]
      starts <- starts[seq_len(last)]
    }
  }
  if (length(starts)) lines <- lines[(max(starts) + 1L):length(lines)]
  lines <- lines[nzchar(trimws(lines))]
  df <- utils::read.table(text = lines, header = TRUE, check.names = FALSE,
                          stringsAsFactors = FALSE)
  if (!"ID" %in% names(df)) stop("No ID column in .phi file: ", file, call. = FALSE)
  df
}

# Draws of ETA(k) from a NONMEM .ets file (ETASAMPLES=1): matrix with one row
# per subject (row names: ID) and one column per draw. The last TABLE block is
# used.
.nm_w_read_ets <- function(file, k) {
  lines <- .nm_read_lines(file)
  starts <- grep("^TABLE NO\\.", lines)
  if (length(starts)) lines <- lines[(max(starts) + 1L):length(lines)]
  lines <- lines[nzchar(trimws(lines))]
  df <- tryCatch(utils::read.table(text = lines, header = TRUE, check.names = FALSE),
                 error = function(e) NULL)
  col <- sprintf("ETA(%d)", k)
  if (is.null(df) || !all(c("ID", "SAMPLE", col) %in% names(df)))
    stop("Columns ID, SAMPLE and ", col, " not found in ", file, call. = FALSE)
  ids <- unique(df$ID); draw <- sort(unique(df$SAMPLE))
  x <- matrix(NA_real_, length(ids), length(draw), dimnames = list(ids, NULL))
  x[cbind(match(df$ID, ids), match(df$SAMPLE, draw))] <- as.numeric(df[[col]])
  if (nrow(df) != length(x) || any(!is.finite(x)))
    stop("Incomplete draws (not the same number for every subject) in ", file, call. = FALSE)
  x
}

# Diagonal OMEGA(k,k) from the final row of a .ext file (NA if unavailable).
.nm_w_omega <- function(ext, k) {
  if (is.na(ext) || !file.exists(ext)) return(NA_real_)
  lines <- .nm_read_lines(ext)
  starts <- grep("^TABLE NO\\.", lines)
  if (length(starts)) lines <- lines[(max(starts) + 1L):length(lines)]
  df <- tryCatch(utils::read.table(text = lines, header = TRUE, check.names = FALSE),
                 error = function(e) NULL)
  if (is.null(df)) return(NA_real_)
  col <- sprintf("OMEGA(%d,%d)", k, k)
  fin <- df[df$ITERATION == -1000000000, , drop = FALSE]
  if (!nrow(fin) || !col %in% names(fin)) return(NA_real_)
  as.numeric(fin[[col]][1])
}

# ETA index from "ETA(2)", "ETA2", 2 or a PK parameter name ("CL").
.nm_w_eta_index <- function(eta, ctl) {
  if (is.numeric(eta)) return(as.integer(eta))
  e <- toupper(gsub("\\s", "", eta))
  if (grepl("^ETA\\(?[0-9]+\\)?$", e)) return(as.integer(gsub("\\D", "", e)))
  if (is.na(ctl)) stop("eta = '", eta, "' needs the run's .ctl to identify the ETA; ",
                       "none was found. Use eta = \"ETA(n)\" instead.", call. = FALSE)
  m <- nm_identify_parameters(ctl, likely_pk_only = FALSE)$mapping_detail_all
  m <- m[m$element_type == "ETA" & toupper(m$pk_parameter) == e, , drop = FALSE]
  if (!nrow(m)) stop("No ETA is linked to parameter '", eta, "' in ", ctl, call. = FALSE)
  d <- if ("depth" %in% names(m)) m$depth else rep(0, nrow(m))
  as.integer(m$index[order(d)][1])
}

# Covariates: one row per subject (first record of each ID).
.nm_w_covariates <- function(data, ctl) {
  if (is.null(data)) {
    if (is.na(ctl)) stop("`data` is needed: no .ctl found to locate the data set.", call. = FALSE)
    data <- .nm_extract_data_path(ctl)
    if (!file.exists(data))
      stop("Data set referenced by $DATA not found: ", data,
           ". Supply it with `data =`.", call. = FALSE)
  }
  if (is.character(data)) {
    data <- utils::read.csv(data, na.strings = c(".", "", "NA"), check.names = FALSE,
                            stringsAsFactors = FALSE, comment.char = "")
    first <- names(data)[1]
    data <- data[!grepl("^[#@;A-Za-z]", as.character(data[[first]])) |
                   suppressWarnings(!is.na(as.numeric(data[[first]]))), , drop = FALSE]
    names(data) <- sub("^[#@;]+", "", names(data))
  }
  data <- as.data.frame(data)
  if (!"ID" %in% names(data)) stop("The covariate data has no ID column.", call. = FALSE)
  data$ID <- suppressWarnings(as.numeric(data$ID))
  data <- data[!is.na(data$ID), , drop = FALSE]
  data[!duplicated(data$ID), , drop = FALSE]
}

# Two groups of subject IDs for one covariate.
# Categorical (non-numeric, or at most `max_levels` distinct values): every
# level is compared with the reference (first) level. Continuous: quartiles
# are defined once on the subjects of the covariate data; `continuous =
# "extremes"` compares Q4 with Q1, `"pairwise"` compares every pair of
# quartiles (6 comparisons).
.nm_w_groups <- function(cov, covariate, max_levels, continuous = "extremes") {
  v <- cov[[covariate]]
  ok <- !is.na(v)
  ids <- cov$ID[ok]; v <- v[ok]
  num <- suppressWarnings(as.numeric(v))
  categorical <- any(is.na(num)) || length(unique(v)) <= max_levels
  if (categorical) {
    lv <- sort(unique(v))
    if (length(lv) < 2L) return(list())
    lapply(lv[-1], function(l) list(
      covariate = covariate, type = "categorical",
      comparison = paste0(l, " vs ", lv[1]),
      group_1 = ids[v == l], group_0 = ids[v == lv[1]],
      label_1 = paste0(covariate, " = ", l), label_0 = paste0(covariate, " = ", lv[1])))
  } else {
    q <- dplyr::ntile(num, 4)
    qlab <- c("Q1 (low)", "Q2", "Q3", "Q4 (high)")
    pairs <- if (continuous == "pairwise") utils::combn(4, 2) else matrix(c(1, 4), 2)
    lapply(seq_len(ncol(pairs)), function(j) {
      a <- pairs[1, j]; b <- pairs[2, j]
      list(covariate = covariate, type = "continuous",
           comparison = paste0("Q", b, " vs Q", a),
           group_1 = ids[q == b], group_0 = ids[q == a],
           label_1 = qlab[b], label_0 = qlab[a])
    })
  }
}


# ---- Control stream of the draws ------------------------------------------------

#' Control stream that makes NONMEM draw the ETA of each subject
#'
#' Writes a copy of a control stream with two more estimation steps, which
#' draw ETA values from the conditional distribution of each subject at the
#' final estimates of the run. The draws (`.ets` file) are the input of
#' [nm_wasserstein()] with `draws = TRUE`, which compares groups of subjects
#' whose sampling differs.
#'
#' The two records added after the last `$ESTIMATION` are
#' \preformatted{$ESTIMATION METHOD=SAEM INTERACTION NBURN=200 NITER=0 EONLY=1 ISAMPLE=2 MASSRESET=1 ...
#' $ESTIMATION METHOD=SAEM INTERACTION NBURN=0 NITER=0 EONLY=1 ISAMPLE=10 MASSRESET=0 ETASAMPLES=1}
#' With `EONLY=1` the population parameters keep the values of the first
#' estimation. The first record lets the chains settle; the second one writes
#' the draws. `$COVARIANCE` and `$TABLE` are removed: the new run only serves
#' for the draws, and the original run is not modified.
#'
#' The model is estimated again by the new run, from the same initial
#' estimates; check that its objective function is that of the original run.
#'
#' @param run Run directory (e.g. `"run1.reg"`), path prefix (`"dir/run1"`) or
#'   control stream (`"dir/run1.ctl"`).
#' @param output_dir Directory of the new control stream. Default: the analysis
#'   directory (parent of a `.reg`/`.nm7` run directory, otherwise the directory
#'   of the control stream), so that the `$DATA` path stays valid.
#' @param name Name of the new run. Default `"<run>_ets"`.
#' @param n_draws Number of draws per subject (default 10, the number used in
#'   the simulations quoted in [nm_wasserstein()]).
#' @param n_burn Number of burn-in iterations of the first added step
#'   (default 200).
#' @param seed Seed of the draws in NONMEM (default 2025).
#' @return Invisibly, the path of the control stream written.
#' @details `ETASAMPLES` needs NONMEM 7.4 or later; the function was checked
#'   with NONMEM 7.6, `METHOD=1 INTERACTION` and a closed-form model. The base
#'   model must be estimated by FO, FOCE or Laplace. Mixture models (`$MIX`) are
#'   not supported.
#' @examples
#' ex <- system.file("extdata", "example", package = "nmpilot")
#' p <- nm_eta_draws_ctl(file.path(ex, "run1.reg"), output_dir = tempdir())
#' grep("EST", readLines(p), value = TRUE)
#' @seealso [nm_wasserstein()], [nm_run()]
#' @export
nm_eta_draws_ctl <- function(run, output_dir = NULL, name = NULL, n_draws = 10L,
                             n_burn = 200L, seed = 2025L) {
  int <- function(x, nm, min) {
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x != round(x) || x < min)
      stop("`", nm, "` must be an integer, ", min, " or more.", call. = FALSE)
    as.integer(x)
  }
  n_draws <- int(n_draws, "n_draws", 2L); n_burn <- int(n_burn, "n_burn", 1L)
  seed <- int(seed, "seed", 1L)
  if (!is.character(run) || length(run) != 1L || is.na(run))
    stop("`run` must be one run directory, path prefix or control stream.", call. = FALSE)
  if (dir.exists(run)) {
    f <- .nm_w_run_files(run)
    ctl <- f$ctl; stem <- f$stem
  } else {
    ctl <- c(run, paste0(run, c(".ctl", ".mod")))
    ctl <- ctl[file.exists(ctl)][1]
    stem <- tools::file_path_sans_ext(basename(ctl))
  }
  if (is.na(ctl)) stop("No control stream found for run: ", run, call. = FALSE)
  lines <- .nm_read_lines(ctl)
  code <- .nm_ctl_strip_comments(lines)
  if (any(grepl("^\\s*\\$MIX", code, ignore.case = TRUE)))
    stop("Mixture models ($MIX) are not supported.", call. = FALSE)
  if (sum(grepl("^\\s*\\$PROB", code, ignore.case = TRUE)) > 1L)
    stop("Control streams with several $PROBLEM are not supported.", call. = FALSE)
  if (!any(grepl("^\\s*\\$EST", code, ignore.case = TRUE)))
    stop("No $ESTIMATION record in ", ctl, call. = FALSE)
  est <- .nm_ob_est_options(lines)
  if (est$other)
    stop("The base model must be estimated by FO, FOCE or Laplace only (no SAEM, IMP, ITS or BAYES step).",
         call. = FALSE)

  for (r in c("COV", "TAB")) lines <- .nm_strip_record(lines, r)
  rec <- grep("^\\s*\\$[A-Za-z]", lines)
  last <- max(grep("^\\s*\\$EST", lines, ignore.case = TRUE))
  end <- rec[rec > last][1]
  end <- if (is.na(end)) length(lines) else end - 1L
  while (end > last && !nzchar(trimws(lines[end]))) end <- end - 1L
  step <- paste(c("$ESTIMATION METHOD=SAEM", if (est$inter) "INTERACTION",
                  if (grepl("LAPLACIAN", est$text)) "NOLAPLACIAN"), collapse = " ")
  lines <- append(lines, c(
    "; ---- nmpilot: draws of the ETA at the final estimates (.ets file) ----",
    sprintf("%s NBURN=%d NITER=0 EONLY=1 ISAMPLE=2 MASSRESET=1 CTYPE=0 PRINT=100 SEED=%d",
            step, n_burn, seed),
    sprintf("%s NBURN=0 NITER=0 EONLY=1 ISAMPLE=%d MASSRESET=0 ETASAMPLES=1", step, n_draws)),
    after = end)

  if (is.null(name)) name <- paste0(stem, "_ets")
  if (is.null(output_dir)) {
    d <- dirname(ctl)
    output_dir <- if (grepl("\\.(reg|nm7)$", d, ignore.case = TRUE)) dirname(d) else d
  }
  path <- file.path(output_dir, paste0(name, ".ctl"))
  if (file.exists(path) && normalizePath(path) == normalizePath(ctl))
    stop("The new control stream would replace the original one: change `name`.", call. = FALSE)
  writeLines(lines, path)
  invisible(path)
}


# ---- Main function --------------------------------------------------------------

#' Distribution-based covariate assessment with the Wasserstein distance
#'
#' Implements the method of Simon, Hulot and von Fabeck (2026). For each run
#' and each covariate, the empirical Bayes estimates of one ETA (read from the
#' `.phi` file) are split into two groups of subjects and compared with the
#' 1-Wasserstein distance `W` and a permutation test, together with a Welch
#' t-test for reference. A covariate that the model accounts for leaves no
#' residual distributional signal in the ETA: comparing a base and a final
#' model shows whether the signal has been removed. A Wasserstein-based R2
#' (`R2W`) compares the distance of each run's ETA distribution to 0 with the
#' one of a reference run.
#'
#' @param runs Character vector of run directories (`.reg`, `.nm7` or any
#'   directory holding the `.phi` file) or run path prefixes. Names, if any,
#'   are used as labels; otherwise the run names are used.
#' @param covariates Character vector of covariate columns of the data set.
#' @param eta The ETA to analyse: a PK parameter name (e.g. `"CL"`, identified
#'   from the control stream with [nm_identify_parameters()]), `"ETA(n)"` or
#'   an integer index.
#' @param data Covariate data: a data.frame or the path of a CSV file with an
#'   `ID` column (one row per subject is kept, the first one). If `NULL`
#'   (default), the data set named in `$DATA` of the first run's control
#'   stream is read.
#' @param ref Reference run for `R2W`: index or label (default 1).
#' @param n_perm Number of permutations (default 10000).
#' @param seed Random seed for the permutation tests (default 2025). Each test
#'   uses `seed + k`, so results are reproducible and independent of the
#'   order of the other tests. The user's random state is restored.
#' @param max_levels A numeric covariate with at most this many distinct
#'   values is treated as categorical (default 5).
#' @param continuous How continuous covariates are split into quartiles
#'   (defined once on the subjects of the covariate data): `"extremes"`
#'   (default) compares the highest quartile Q4 with the lowest Q1;
#'   `"pairwise"` compares every pair of quartiles (6 comparisons), as in the
#'   pairwise analysis of the original article. Adjusted p-values
#'   (`p_W_adj`, `p_t_adj`) use the Bonferroni correction over the
#'   comparisons of the same covariate within a run.
#' @param max_shrink_diff Largest difference of eta-shrinkage between two
#'   compared groups, in percentage points (default 10); above it, a warning
#'   is given. See the section on unequal shrinkage. `Inf` turns it off.
#' @param draws If `TRUE`, `W` is tested on the random draws of the ETA that
#'   NONMEM wrote in the `.ets` file of each run, instead of the estimated ETA
#'   (default `FALSE`). Categorical covariates only. See the section on the
#'   correction by draws and [nm_eta_draws_ctl()].
#' @param sims `TRUE`, or the directories of the runs of
#'   [nm_wasserstein_sim_ctl()]: `W` is compared with its values in data sets
#'   simulated by the base model, instead of permutations (default `NULL`: no).
#'   With `TRUE`, the runs `<run>_wsim*` beside each run are used. Categorical
#'   covariates only. See the section on the test by simulation.
#'
#' @section Unequal shrinkage between groups:
#' The test compares the distributions of the *estimated* ETA. Shrinkage
#' narrows them, so two groups with the same true ETA but a different amount
#' of information per subject (for instance rich and sparse sampling) have
#' different distributions of estimates, and the test rejects although the
#' covariate has no effect. The shrinkage of each group is therefore given
#' (`shrink_1`, `shrink_0`), computed from the conditional variances of the
#' `.phi` file (`ETC`) as `1 - sqrt(1 - mean(ETC)/OMEGA)`, on the scale of the
#' usual eta-shrinkage. The default limit of 10 points comes from simulations
#' (one compartment, oral dose, 30 % IIV, 25 or 75 subjects per group): the
#' false positive rate of the test was 5 to 8 % for a difference of 6 points
#' and 9 to 20 % for 12 points; it already reached 14 % for 8 points with 75
#' subjects per group, so the absence of a warning is not a guarantee. With
#' few subjects per quartile and sparse sampling, the limit can also be
#' exceeded by chance. A warning calls for caution; it does not correct the
#' p-value.
#'
#' @section Correction by draws (`draws = TRUE`):
#' For groups of subjects (sex, study, centre...) whose sampling differs, the
#' test can be done on random draws of the ETA from the conditional
#' distribution of each subject, instead of the estimated ETA. A subject with
#' little information gets dispersed draws, so that the groups have comparable
#' distributions when the covariate has no effect (Lavielle and Ribba, 2016).
#' NONMEM makes the draws: write the control stream with
#' [nm_eta_draws_ctl()], run it with [nm_run()], and give that run to
#' `nm_wasserstein()`. `W` is then the mean of the distances of the draws, and
#' the subjects are permuted with all their draws.
#'
#' In simulations without covariate effect (one compartment, oral dose, two
#' groups, 50 or 150 subjects, 1000 data sets per situation, NONMEM 7.6), the
#' false positive rate was 42 to 100 % with the estimated ETA and 0.4 to 2.9 %
#' with the draws, for a level of 5 %. With three groups of 50 subjects (rich,
#' medium and sparse sampling, 500 data sets, NONMEM 7.6), it was 99.8 % and
#' 2.4 % (global test). In further simulations without NONMEM, it was 0.7 to
#' 4.5 % with three or four groups, and 0 to 3.8 % with two groups of unequal
#' sizes (80/20 %), rich and sparse.
#'
#' The test on draws is not valid at the 5 % level when the smaller group has
#' the richer sampling: with 30 subjects with rich sampling and 120 with medium
#' sampling (1000 data sets, NONMEM 7.6), the false positive rate was 9.2 %
#' (95 % confidence interval 7.6 to 11.2 %). A warning is given when the
#' smaller of two groups (less than a third of their subjects) has the lower
#' shrinkage, by more than `max_shrink_diff` points. In that case, require
#' p < 0.01: 3.7 % of the data sets without effect were below this limit.
#'
#' The draws cannot restore information
#' that the data do not hold: with very sparse sampling in one group, the test
#' has little power.
#'
#' The correction is limited to categorical covariates. For a continuous
#' covariate, a quadratic or spline regression of the estimated ETA on the
#' covariate kept its level with unequal sampling in the same simulations, with
#' a power at least close to that of the corrected test.
#'
#' @section Test by simulation (`sims`):
#' Part of the false positives comes from the estimation method: FOCE-I is
#' slightly biased with few samples per subject, and groups with different
#' sampling then differ without any covariate effect. The test by simulation
#' compares the study with data sets simulated by the base model, with the same
#' subjects and sampling times, and estimated in the same way: the shrinkage
#' and the bias are the same on both sides. Write the control streams with
#' [nm_wasserstein_sim_ctl()], run them with [nm_run()], then call
#' `nm_wasserstein()` on the base run with `sims = TRUE`.
#'
#' `W` is computed on the standardized ETA, `ETA / sqrt(OMEGA - ETC)`, whose
#' expected standard deviation is 1 for every subject; it is thus in standard
#' deviations and cannot be compared with the `W` of the other tests.
#'
#' The false positive rate was measured with NONMEM 7.6 (FOCE-I, one
#' compartment, 150 subjects, no covariate effect, 1000 data sets per situation)
#' for a level of 5 %: 5.5 % (95 % CI 3.6 to 7.9) with three groups of 50 (rich,
#' medium and sparse sampling), and 6.7 % (4.6 to 9.2) with 30 subjects with
#' rich and 120 with medium sampling, where the test on draws gave 9.2 %. In
#' these measures, each data set was simulated once and the threshold was taken
#' over all of them, instead of `n_sim` simulations per data set. Other models
#' and smaller studies were not checked.
#'
#' In simulations without NONMEM (same model, two to four groups), the rate was
#' 3.8 to 6.8 %. Compared with the test on draws, the power was higher
#' for a doubled standard deviation (40 and 26 %) and for an effect in a
#' sparsely sampled group (50 and 19 %), but lower for a 30 % higher clearance
#' in a small group with rich sampling (37 %, and 74 % for the test on draws at
#' p < 0.01).
#'
#' The test assumes that the base model is right apart from the covariate: check
#' it first (goodness of fit, VPC).
#'
#' @return An object of class `nm_wasserstein`, a list with:
#'   \describe{
#'     \item{`tests`}{one row per run x covariate comparison: `run`,
#'       `covariate`, `type`, `comparison`, `n_1`, `n_0`, `W`, `p_W`,
#'       `t_stat`, `p_t`, and the Bonferroni-adjusted `p_W_adj` and `p_t_adj`
#'       (equal to `p_W` and `p_t` when a covariate gives a single
#'       comparison), then the eta-shrinkage of each group in percent,
#'       `shrink_1` and `shrink_0` (`NA` without `ETC` in the `.phi` file or
#'       without `.ext`).}
#'     \item{`global`}{one row per run x covariate with at least three groups
#'       (quartiles with `continuous = "pairwise"`, categorical covariate with
#'       three levels or more), otherwise `NULL`: `run`, `covariate`,
#'       `n_groups`, `n`, `W_sum` (sum of `W` over all the pairs of groups),
#'       `p_W_global` (a single permutation test of this sum, which needs no
#'       Bonferroni correction), and the lowest and highest eta-shrinkage of
#'       the groups, `shrink_min` and `shrink_max`. With `draws = TRUE`, `W`,
#'       `p_W`, `W_sum` and `p_W_global` come from the draws; the t-test,
#'       the shrinkage and `r2w` always come from the estimated ETA. With
#'       `sims`, `W` and `W_sum` come from the standardized ETA and the
#'       p-values from the simulated data sets.}
#'     \item{`sims`}{with `sims`, the `W` of each simulated data set: `run`,
#'       `covariate`, `comparison` (`"global"` for `W_sum`), `data_set`, `W`;
#'       otherwise `NULL`.}
#'     \item{`r2w`}{one row per run: `run`, `eta`, `n`, `W_to_zero`, `R2W`
#'       (`1 - W_to_zero / W_to_zero[ref]`), `omega` and `shrinkage_pct`
#'       (eta-shrinkage `1 - sd(EBE)/sqrt(omega)`, when the `.ext` is found).
#'       A large difference in shrinkage between runs can make the ETA
#'       distribution narrower without any real gain.}
#'     \item{`data`}{the EBE (or the draws, or the standardized ETA) merged with the comparison groups (long format),
#'       used by [plot.nm_wasserstein()].}
#'     \item{`settings`}{the arguments used.}
#'   }
#'
#' @references Simon N, Hulot JS, von Fabeck K. Distribution-based covariate
#'   assessment using Wasserstein distance in population pharmacokinetic
#'   models. *Front Pharmacol.* 2026;17:1804989.
#'   \doi{10.3389/fphar.2026.1804989}
#'
#'   Lavielle M, Ribba B. Enhanced method for diagnosing pharmacometric models:
#'   random sampling from conditional distributions. *Pharm Res.*
#'   2016;33:2979-2988. \doi{10.1007/s11095-016-2020-3}
#'
#' @examples
#' \dontrun{
#' w <- nm_wasserstein(
#'   runs       = c(BASE = "C:/nm76g64/run/mtx/base.reg",
#'                  FINAL = "C:/nm76g64/run/mtx/final.reg"),
#'   covariates = c("CLCR", "CT01"),
#'   eta        = "CL"
#' )
#' w                      # tests and R2W
#' plot(w)                # ECDF of the ETA by group, per run and covariate
#' plot(w, type = "r2w")  # Wasserstein-based R2
#'
#' # All pairs of CLCR quartiles, with Bonferroni-adjusted p-values
#' wp <- nm_wasserstein(c(BASE = "base.reg", FINAL = "final.reg"),
#'                      covariates = "CLCR", eta = "CL", continuous = "pairwise")
#' wp$tests
#'
#' # Two studies with different sampling: test on draws made by NONMEM
#' ctl <- nm_eta_draws_ctl("C:/study/base.reg")      # writes base_ets.ctl
#' nm_run(basename(ctl), nmfe_path = "C:/nm760/run/nmfe76.bat", analysis_dir = "C:/study")
#' nm_wasserstein("C:/study/base_ets.reg", covariates = "STUDY", draws = TRUE)
#'
#' # The same comparison, tested by simulation of the base model (99 data sets)
#' ctl <- nm_wasserstein_sim_ctl("C:/study/base.reg", n_sim = 99, n_files = 6)
#' nm_run(basename(ctl), nmfe_path = "C:/nm760/run/nmfe76.bat",
#'        analysis_dir = "C:/study", n_cores = 6)
#' nm_wasserstein("C:/study/base.reg", covariates = "STUDY", sims = TRUE)
#' }
#' @seealso [nm_eta_draws_ctl()], [nm_wasserstein_sim_ctl()],
#'   [nm_identify_parameters()], [nm_compare()]
#' @export
nm_wasserstein <- function(runs, covariates, eta = "CL", data = NULL, ref = 1,
                           n_perm = 10000L, seed = 2025L, max_levels = 5L,
                           continuous = c("extremes", "pairwise"),
                           max_shrink_diff = 10, draws = FALSE, sims = NULL) {
  continuous <- match.arg(continuous)
  simul <- !is.null(sims) && !identical(sims, FALSE)
  if (simul && !isTRUE(sims) && (!is.character(sims) || !length(sims) || anyNA(sims)))
    stop("`sims` must be TRUE or the directories of the simulation runs.", call. = FALSE)
  if (simul && isTRUE(draws)) stop("Use `draws` or `sims`, not both.", call. = FALSE)
  if (!is.logical(draws) || length(draws) != 1L || is.na(draws))
    stop("`draws` must be TRUE or FALSE.", call. = FALSE)
  if (!is.numeric(max_shrink_diff) || length(max_shrink_diff) != 1L ||
      is.na(max_shrink_diff) || max_shrink_diff < 0)
    stop("`max_shrink_diff` must be a single number, 0 or more.", call. = FALSE)
  if (!length(runs)) stop("`runs` is empty.", call. = FALSE)
  if (!length(covariates)) stop("`covariates` is empty.", call. = FALSE)
  n_perm <- as.integer(n_perm)
  if (is.na(n_perm) || n_perm < 1L) stop("`n_perm` must be a positive integer.", call. = FALSE)

  files <- lapply(runs, .nm_w_run_files)
  labels <- names(runs)
  if (is.null(labels)) labels <- rep("", length(runs))
  labels[!nzchar(labels)] <- vapply(files[!nzchar(labels)], `[[`, "", "stem")
  if (anyDuplicated(labels)) stop("Run labels must be unique: ", paste(labels, collapse = ", "),
                                  ". Name the `runs` vector.", call. = FALSE)

  cov <- .nm_w_covariates(data, files[[1]]$ctl)
  miss <- setdiff(covariates, names(cov))
  if (length(miss)) stop("Covariate(s) not found in the data: ", paste(miss, collapse = ", "),
                         call. = FALSE)
  groups <- unlist(lapply(covariates, function(cv) .nm_w_groups(cov, cv, max_levels, continuous)),
                   recursive = FALSE)
  if (!length(groups)) stop("No covariate defines two groups of subjects.", call. = FALSE)

  if (draws || simul) {
    cont <- unique(vapply(Filter(function(g) g$type == "continuous", groups), `[[`, "", "covariate"))
    if (length(cont))
      stop(if (draws) "`draws = TRUE`" else "`sims`", " is for categorical covariates only. For ",
           paste(cont, collapse = ", "),
           ", use a quadratic or spline regression of the ETA on the covariate. ",
           "See ?nm_wasserstein.", call. = FALSE)
  }
  if (simul) {
    if (!isTRUE(sims) && length(runs) > 1L)
      stop("With several runs, use `sims = TRUE`: the simulation runs are found beside each run.",
           call. = FALSE)
    sim_dirs <- if (isTRUE(sims)) lapply(files, .nm_ws_find) else list(sims)
    none <- lengths(sim_dirs) == 0L
    if (any(none))
      stop("No simulation run (<run>_wsim*) beside run(s): ", paste(labels[none], collapse = ", "),
           ". Write the control streams with nm_wasserstein_sim_ctl() and run them first.", call. = FALSE)
  }
  if (draws) {
    no_ets <- is.na(vapply(files, `[[`, "", "ets"))
    if (any(no_ets))
      stop("No .ets file (draws of the ETA) for run(s): ", paste(labels[no_ets], collapse = ", "),
           ". Write the control stream with nm_eta_draws_ctl() and run it first.", call. = FALSE)
  }

  ebe <- vector("list", length(runs)); r2 <- vector("list", length(runs))
  drawn <- vector("list", length(runs)); simd <- vector("list", length(runs))
  for (i in seq_along(runs)) {
    f <- files[[i]]
    k <- .nm_w_eta_index(eta, f$ctl)
    # Run written by nm_eta_draws_ctl(): the estimated ETA are in an earlier table.
    phi <- .nm_w_read_phi(f$phi, eta_table = !is.na(f$ets))
    col <- grep(sprintf("^ETA\\(%d\\)$", k), names(phi), value = TRUE)
    if (!length(col)) stop("ETA(", k, ") not found in ", f$phi, call. = FALSE)
    e <- data.frame(run = labels[i], ID = as.numeric(phi$ID),
                    ETA = as.numeric(phi[[col]]), stringsAsFactors = FALSE)
    etc <- sprintf("ETC(%d,%d)", k, k)
    e$ETC <- if (etc %in% names(phi)) as.numeric(phi[[etc]]) else NA_real_
    ebe[[i]] <- e
    if (draws) drawn[[i]] <- .nm_w_read_ets(f$ets, k)
    om <- .nm_w_omega(f$ext, k)
    r2[[i]] <- data.frame(run = labels[i], eta = sprintf("ETA(%d)", k),
                          n = sum(is.finite(e$ETA)),
                          W_to_zero = .nm_w1_to_zero(e$ETA), omega = om,
                          shrinkage_pct = if (is.finite(om) && om > 0)
                            100 * (1 - stats::sd(e$ETA, na.rm = TRUE) / sqrt(om)) else NA_real_,
                          stringsAsFactors = FALSE)
    if (simul) {
      if (!is.finite(om) || om <= 0 || anyNA(e$ETC))
        stop("The test by simulation needs OMEGA (.ext file) and the ETC columns of the .phi file: ",
             labels[i], call. = FALSE)
      simd[[i]] <- .nm_ws_read(sim_dirs[[i]], k)
      n_ok <- length(simd[[i]]$sets)
      if (n_ok < 19L && n_ok + simd[[i]]$failed >= 19L || !n_ok)
        stop("Only ", n_ok, " simulated data set(s) could be read for run ", labels[i], ".", call. = FALSE)
      if (simd[[i]]$failed > 0.05 * (n_ok + simd[[i]]$failed))
        warning(simd[[i]]$failed, " simulated data sets out of ", n_ok + simd[[i]]$failed,
                " have no usable estimation (run ", labels[i], ").", call. = FALSE)
      if (any(vapply(simd[[i]]$sets, function(d) !setequal(d$ID, e$ID), logical(1))))
        stop("The subjects of the simulated data sets are not those of run ", labels[i], ".", call. = FALSE)
      ebe[[i]]$z <- .nm_ws_standardize(e$ETA, e$ETC, om)
    }
  }
  r2w <- do.call(rbind, r2)
  ref_i <- if (is.numeric(ref)) as.integer(ref) else match(ref, labels)
  if (is.na(ref_i) || ref_i < 1L || ref_i > length(labels))
    stop("`ref` must be a run index or label.", call. = FALSE)
  r2w$R2W <- 1 - r2w$W_to_zero / r2w$W_to_zero[ref_i]
  r2w <- r2w[, c("run", "eta", "n", "W_to_zero", "R2W", "omega", "shrinkage_pct")]

  tests <- list(); long <- list(); k <- 0L; sim_w <- list()
  for (i in seq_along(runs)) for (g in seq_along(groups)) {
    gr <- groups[[g]]
    e <- ebe[[i]]
    x1 <- e$ETA[e$ID %in% gr$group_1]
    x0 <- e$ETA[e$ID %in% gr$group_0]
    sd_g <- seed + (i - 1L) * length(groups) + g
    if (draws) {
      id <- as.numeric(rownames(drawn[[i]]))
      ws <- .nm_w_draws(drawn[[i]], ifelse(id %in% gr$group_1, 1L, ifelse(id %in% gr$group_0, 2L, NA)),
                        n_perm = n_perm, seed = sd_g)
    } else if (simul) {
      ws <- .nm_ws_test(e, simd[[i]]$sets, list(gr$group_1, gr$group_0))
      sim_w[[length(sim_w) + 1L]] <- data.frame(
        run = labels[i], covariate = gr$covariate, comparison = gr$comparison,
        data_set = seq_along(ws$sim), W = ws$sim, stringsAsFactors = FALSE)
    } else ws <- .nm_w_perm(x1, x0, n_perm = n_perm, seed = sd_g)
    tt <- tryCatch(stats::t.test(x1, x0), error = function(err) NULL)
    k <- k + 1L
    tests[[k]] <- data.frame(
      run = labels[i], covariate = gr$covariate, type = gr$type,
      comparison = gr$comparison, n_1 = sum(is.finite(x1)), n_0 = sum(is.finite(x0)),
      W = ws$W, p_W = ws$p,
      t_stat = if (is.null(tt)) NA_real_ else unname(tt$statistic),
      p_t = if (is.null(tt)) NA_real_ else tt$p.value,
      shrink_1 = .nm_w_group_shrinkage(e$ETC[e$ID %in% gr$group_1], r2w$omega[i]),
      shrink_0 = .nm_w_group_shrinkage(e$ETC[e$ID %in% gr$group_0], r2w$omega[i]),
      stringsAsFactors = FALSE)
    if (draws) {                             # ECDF plot: all the draws of each group
      x1 <- as.vector(drawn[[i]][id %in% gr$group_1, ])
      x0 <- as.vector(drawn[[i]][id %in% gr$group_0, ])
    } else if (simul) {                      # ECDF plot: standardized ETA
      x1 <- e$z[e$ID %in% gr$group_1]; x0 <- e$z[e$ID %in% gr$group_0]
    }
    long[[k]] <- rbind(
      data.frame(run = labels[i], covariate = gr$covariate, comparison = gr$comparison,
                 group = gr$label_1, ETA = x1, stringsAsFactors = FALSE),
      data.frame(run = labels[i], covariate = gr$covariate, comparison = gr$comparison,
                 group = gr$label_0, ETA = x0, stringsAsFactors = FALSE))
  }
  tests <- do.call(rbind, tests); rownames(tests) <- NULL
  # Bonferroni over the comparisons of one covariate within one run.
  m <- stats::ave(seq_len(nrow(tests)), tests$run, tests$covariate, FUN = length)
  tests$p_W_adj <- pmin(1, tests$p_W * m)
  tests$p_t_adj <- pmin(1, tests$p_t * m)
  tests <- tests[, c(setdiff(names(tests), c("shrink_1", "shrink_0")), "shrink_1", "shrink_0")]
  long <- do.call(rbind, long); rownames(long) <- NULL
  long$run <- factor(long$run, levels = labels)

  # Global test of the covariates with at least three groups.
  global <- list()
  gcov <- vapply(groups, `[[`, "", "covariate")
  for (i in seq_along(runs)) for (cv in unique(gcov)) {
    gs <- groups[gcov == cv]
    ids <- c(lapply(gs, `[[`, "group_1"), lapply(gs, `[[`, "group_0"))
    ids <- ids[!duplicated(c(vapply(gs, `[[`, "", "label_1"), vapply(gs, `[[`, "", "label_0")))]
    if (length(ids) < 3L) next
    e <- ebe[[i]]
    lab <- rep(NA_integer_, nrow(e))
    for (j in seq_along(ids)) lab[e$ID %in% ids[[j]]] <- j
    k <- k + 1L                              # seeds after those of the tests above
    wg <- if (draws) {
      id <- as.numeric(rownames(drawn[[i]]))
      .nm_w_draws(drawn[[i]], lab[match(id, e$ID)], n_perm = n_perm, seed = seed + k)
    } else if (simul) {
      ws <- .nm_ws_test(e, simd[[i]]$sets, ids)
      sim_w[[length(sim_w) + 1L]] <- data.frame(
        run = labels[i], covariate = cv, comparison = "global",
        data_set = seq_along(ws$sim), W = ws$sim, stringsAsFactors = FALSE)
      ws
    } else .nm_w_global(e$ETA, lab, n_perm = n_perm, seed = seed + k)
    sh <- vapply(seq_along(ids), function(j)
      .nm_w_group_shrinkage(e$ETC[lab %in% j], r2w$omega[i]), numeric(1))
    global[[length(global) + 1L]] <- data.frame(
      run = labels[i], covariate = cv, n_groups = wg$n_groups, n = wg$n,
      W_sum = wg$W, p_W_global = wg$p,
      shrink_min = if (all(is.na(sh))) NA_real_ else min(sh, na.rm = TRUE),
      shrink_max = if (all(is.na(sh))) NA_real_ else max(sh, na.rm = TRUE),
      stringsAsFactors = FALSE)
  }
  global <- if (length(global)) do.call(rbind, global) else NULL

  # The draws and the simulation correct the test for unequal shrinkage: no warning with them.
  uneven <- if (draws || simul) character(0) else .nm_w_uneven(tests, global, max_shrink_diff)
  if (length(uneven))
    warning("Unequal eta-shrinkage between the groups compared (more than ",
            max_shrink_diff, " points): ", paste(uneven, collapse = "; "),
            ". The estimated ETA can then differ between groups without any ",
            "covariate effect: a small p-value is not evidence of an effect. ",
            "For a categorical covariate, the test can be done on draws of the ETA: ",
            "see nm_eta_draws_ctl() and `draws = TRUE`, or nm_wasserstein_sim_ctl() and `sims`.",
            call. = FALSE)
  small <- if (draws) .nm_w_small_rich(tests, max_shrink_diff) else character(0)
  if (length(small))
    warning("The smaller group has the lower eta-shrinkage: ", paste(small, collapse = "; "),
            ". Even on the draws, the false positive rate is then above the level ",
            "(about 9 % for 5 % in simulations with NONMEM): require p < 0.01, or use the ",
            "test by simulation, nm_wasserstein_sim_ctl() and `sims`.", call. = FALSE)

  structure(list(
    tests = tests, global = global, r2w = r2w, data = long,
    sims = if (simul) do.call(rbind, sim_w) else NULL,
    settings = list(runs = stats::setNames(unname(unlist(runs)), labels),
                    covariates = covariates, eta = eta, ref = labels[ref_i],
                    n_perm = n_perm, seed = seed, max_levels = max_levels,
                    continuous = continuous, max_shrink_diff = max_shrink_diff,
                    draws = draws,
                    n_draws = if (draws) min(vapply(drawn, ncol, 1L)) else NA_integer_,
                    n_sim = if (simul) min(vapply(simd, function(d) length(d$sets), 1L)) else NA_integer_)),
    class = "nm_wasserstein")
}


# Comparisons whose smaller group (less than a third of the subjects) has the
# lower shrinkage, by more than `limit` points: the test on draws is then
# liberal (about 9 % for 5 %).
.nm_w_small_rich <- function(tests, limit) {
  d <- ifelse(tests$n_1 < tests$n_0, tests$shrink_0 - tests$shrink_1, tests$shrink_1 - tests$shrink_0)
  i <- which(d > limit & pmin(tests$n_1, tests$n_0) < (tests$n_1 + tests$n_0) / 3)
  sprintf("%s, %s %s (%d and %d subjects)", tests$run[i], tests$covariate[i],
          tests$comparison[i], tests$n_1[i], tests$n_0[i])
}

# Comparisons whose groups differ in shrinkage by more than `limit` points.
.nm_w_uneven <- function(tests, global, limit) {
  d <- abs(tests$shrink_1 - tests$shrink_0)
  i <- which(d > limit)
  out <- sprintf("%s, %s %s (%.0f %% and %.0f %%)", tests$run[i], tests$covariate[i],
                 tests$comparison[i], tests$shrink_1[i], tests$shrink_0[i])
  if (!is.null(global)) {
    # A pair of levels not compared above (categorical covariate) is reported here.
    j <- which(global$shrink_max - global$shrink_min > limit &
                 !paste(global$run, global$covariate) %in% paste(tests$run[i], tests$covariate[i]))
    out <- c(out, sprintf("%s, %s (%.0f %% to %.0f %% over the groups)", global$run[j],
                          global$covariate[j], global$shrink_min[j], global$shrink_max[j]))
  }
  out
}


# ---- S3 methods -------------------------------------------------------------------

.nm_w_fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "< 0.001",
                                                         formatC(p, format = "f", digits = 3)))

#' @param x An `nm_wasserstein` object.
#' @param ... Ignored.
#' @rdname nm_wasserstein
#' @export
print.nm_wasserstein <- function(x, ...) {
  simul <- isTRUE(is.finite(x$settings$n_sim))
  cat("Wasserstein covariate assessment (", if (simul) paste(x$settings$n_sim, "simulated data sets") else
    paste(x$settings$n_perm, "permutations"), ")\n", sep = "")
  cat("ETA: ", paste(unique(x$r2w$eta), collapse = ", "), " | reference run: ",
      x$settings$ref, "\n", sep = "")
  draws <- isTRUE(x$settings$draws)
  if (draws) cat("W and p_W: mean over ", x$settings$n_draws, " draws of the ETA per subject (.ets file); ",
                 "t-test, shrinkage and R2W: estimated ETA\n", sep = "")
  if (simul) cat("W: standardized ETA (in standard deviations), compared with data sets simulated by the base ",
                 "model; t-test, shrinkage and R2W: estimated ETA\n", sep = "")
  cat("\n")
  t <- x$tests
  t$W <- signif(t$W, 3); t$t_stat <- round(t$t_stat, 2)
  adj <- any(t$p_W_adj != t$p_W, na.rm = TRUE)
  t$p_W <- .nm_w_fmt_p(t$p_W); t$p_t <- .nm_w_fmt_p(t$p_t)
  t$p_W_adj <- .nm_w_fmt_p(t$p_W_adj); t$p_t_adj <- .nm_w_fmt_p(t$p_t_adj)
  if (!adj) t$p_W_adj <- t$p_t_adj <- NULL
  shrink <- any(is.finite(c(t$shrink_1, t$shrink_0)))
  if (shrink) { t$shrink_1 <- round(t$shrink_1, 1); t$shrink_0 <- round(t$shrink_0, 1) }
  else t$shrink_1 <- t$shrink_0 <- NULL
  print(t, row.names = FALSE)
  if (adj) cat("p_W_adj, p_t_adj: Bonferroni over the comparisons of each covariate.\n")
  if (shrink) cat("shrink_1, shrink_0: eta-shrinkage (%) of the two groups compared.\n")
  if (!is.null(x$global)) {
    cat("\nGlobal test (sum of W over all the pairs of groups, one ",
        if (simul) "test by simulation" else "permutation test", "):\n", sep = "")
    g <- x$global
    g$W_sum <- signif(g$W_sum, 3); g$p_W_global <- .nm_w_fmt_p(g$p_W_global)
    g$shrink_min <- round(g$shrink_min, 1); g$shrink_max <- round(g$shrink_max, 1)
    print(g, row.names = FALSE)
  }
  uneven <- if (draws || simul) character(0) else .nm_w_uneven(x$tests, x$global, x$settings$max_shrink_diff)
  if (length(uneven))
    cat("\nCaution, unequal eta-shrinkage between groups (more than ",
        x$settings$max_shrink_diff, " points):\n", paste0("  ", uneven, "\n"),
        "A small p-value may come from the shrinkage, not from the covariate.\n", sep = "")
  cat("\nWasserstein-based R2 (R2W = 1 - W/W_ref, W = distance of the ETA to 0):\n")
  r <- x$r2w
  r$W_to_zero <- signif(r$W_to_zero, 3); r$R2W <- round(r$R2W, 3)
  r$omega <- signif(r$omega, 3); r$shrinkage_pct <- round(r$shrinkage_pct, 1)
  print(r, row.names = FALSE)
  invisible(x)
}

#' Plots for `nm_wasserstein` objects
#'
#' @param x An `nm_wasserstein` object.
#' @param type `"ecdf"` (default): empirical cumulative distribution of the
#'   ETA in the two groups, one panel per run and comparison, annotated with
#'   W, its p-value, t and its p-value. `"r2w"`: bar chart of the
#'   Wasserstein-based R2 per run.
#' @param covariate Optional covariate(s) to show (ECDF plot only).
#' @param ... Ignored.
#' @return A ggplot object.
#' @export
plot.nm_wasserstein <- function(x, type = c("ecdf", "r2w"), covariate = NULL, ...) {
  type <- match.arg(type)
  if (type == "r2w") {
    d <- x$r2w
    d$run <- factor(d$run, levels = d$run)
    return(ggplot2::ggplot(d, ggplot2::aes(x = .data$run, y = .data$R2W)) +
      ggplot2::geom_col(fill = "gray60", colour = "black", linewidth = 0.3) +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.4) +
      ggplot2::scale_y_continuous(labels = function(v) paste0(round(100 * v), "%")) +
      ggplot2::labs(title = "Wasserstein-based R2",
                    subtitle = paste0("R2W = 1 - W / W_ref, reference run: ", x$settings$ref),
                    x = "Run", y = "R2W") +
      ggplot2::theme_bw(base_size = 11))
  }
  d <- x$data
  tt <- x$tests
  if (!is.null(covariate)) {
    d <- d[d$covariate %in% covariate, , drop = FALSE]
    tt <- tt[tt$covariate %in% covariate, , drop = FALSE]
    if (!nrow(d)) stop("No data for covariate(s): ", paste(covariate, collapse = ", "), call. = FALSE)
  }
  d$panel <- paste0(d$covariate, " (", d$comparison, ")")
  tt$panel <- paste0(tt$covariate, " (", tt$comparison, ")")
  lev <- unique(tt$panel)                  # panels in the order of the tests
  d$panel <- factor(d$panel, levels = lev); tt$panel <- factor(tt$panel, levels = lev)
  plab <- function(nm, p) ifelse(!is.na(p) & p < 0.001, paste0(nm, " < 0.001"),
                                 paste0(nm, " = ", .nm_w_fmt_p(p)))
  tt$label <- paste0("W = ", signif(tt$W, 3), ", ", plab("p W", tt$p_W),
                     ifelse(!is.na(tt$p_W_adj) & tt$p_W_adj != tt$p_W,
                            paste0(" (adj. ", .nm_w_fmt_p(tt$p_W_adj), ")"), ""),
                     "\nt = ", round(tt$t_stat, 2), ", ", plab("p t", tt$p_t))
  tt$run <- factor(tt$run, levels = levels(d$run))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$ETA, colour = .data$group)) +
    ggplot2::stat_ecdf(geom = "step", linewidth = 1) +
    ggplot2::geom_label(data = tt, ggplot2::aes(x = Inf, y = 0, label = .data$label),
                        inherit.aes = FALSE, hjust = 1.02, vjust = -0.1, size = 2.8,
                        fill = "white") +
    ggplot2::facet_grid(panel ~ run) +
    ggplot2::labs(x = paste0(if (isTRUE(is.finite(x$settings$n_sim))) "Standardized individual deviation (" else
                               "Individual deviation (", unique(x$r2w$eta)[1], ")"),
                  y = "Empirical cumulative distribution", colour = "Group") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}
