compare_dirs <- function() {
  root <- tempfile("cmp")
  a <- file.path(root, "runA"); b <- file.path(root, "runB")
  dir.create(a, recursive = TRUE); dir.create(b)
  write_sdtab(file.path(a, "sdtab1"))
  write_sdtab(file.path(b, "sdtab1"), shift = 0.1)
  c(a, b)
}

test_that("nm_compare pairs observations and computes deltas", {
  d <- compare_dirs()
  cmp <- nm_compare(d[1], d[2], labels = c("A", "B"))
  expect_s3_class(cmp, "nm_compare")
  expect_named(cmp, c("data_obs", "data_subj", "metrics", "meta", "tests", "parameters",
                      "etas", "covariate_tests", "covariates", "run_info"), ignore.order = TRUE)
  expect_null(cmp$tests)          # no .phi in these fixtures
  expect_equal(nrow(cmp$data_obs), 6L)
  expect_equal(cmp$data_obs$dCWRES, rep(0.1, 6), tolerance = 1e-6)
  expect_equal(nrow(cmp$data_subj), 2L)
  m <- cmp$metrics
  expect_equal(m$run1[m$metric == "Mean |CWRES|"], 0.8 / 3, tolerance = 1e-6)
})

test_that("plot.nm_compare returns plots", {
  d <- compare_dirs()
  cmp <- nm_compare(d[1], d[2])
  p <- plot(cmp)
  expect_true(inherits(p, "ggplot") || is.list(p))
  expect_output(print(cmp))
})

test_that("Vuong and Clarke tests on individual contributions", {
  set.seed(1)
  subj <- data.frame(ID = 1:40, iOFV_1 = rnorm(40, 10, 3))
  subj$iOFV_2 <- subj$iOFV_1 - rnorm(40, 1, 2)          # run 2 better on average
  t <- nmpilot:::.nm_cmp_tests(subj, k = c(5, 6), ofv = c(sum(subj$iOFV_1), sum(subj$iOFV_2)),
                               n_obs = 200, nested = TRUE, n_boot = 500, seed = 1,
                               labels = c("A", "B"))
  d <- (subj$iOFV_1 - subj$iOFV_2) / 2
  z_aic <- (sum(d) - 1) / (sqrt(40) * sqrt(mean((d - mean(d))^2)))
  v <- t$table[t$table$test == "Vuong" & t$table$correction == "AIC", ]
  expect_equal(v$statistic, round(z_aic, 3))
  cl <- t$table[t$table$test == "Clarke" & t$table$correction == "BIC", ]
  expect_equal(cl$statistic, sum(d - log(40) / 2 / 40 > 0))
  expect_true("LRT (nested)" %in% t$table$test)
  expect_equal(t$bootstrap$n_boot, 500)
  expect_true(t$bootstrap$p_run2_better > 0.9)
  # influence: removing the subjects with the largest gains reverses dOFV
  di <- subj$iOFV_2 - subj$iOFV_1
  n <- t$influence$n_reverse
  s <- sort(di)
  expect_gte(sum(di) - sum(s[seq_len(n)]), 0)
  expect_lt(sum(di) - sum(s[seq_len(n - 1)]), 0)
})

test_that("nm_compare on the example runs (base vs final)", {
  ex <- system.file("extdata", "example", package = "nmpilot")
  cmp <- nm_compare(file.path(ex, "run1.reg"), file.path(ex, "run2.reg"),
                    labels = c("base", "final"), nested = TRUE,
                    covariates = c("WT", "GENO"), n_boot = 300)
  expect_equal(cmp$meta$n_par, c(8, 10))
  tt <- cmp$tests$table
  expect_true(all(tt$favours[tt$test %in% c("Vuong", "Clarke")] == "final"))
  expect_equal(nrow(cmp$covariate_tests), 2L)
  p <- cmp$parameters
  expect_true(all(c("CL_GENO", "CL_WT") %in% p$name))
  expect_lt(p$ratio[p$type == "OMEGA" & p$name == "CL"], 0.6)
  expect_setequal(unique(cmp$etas$parameter), c("CL", "V", "KA"))
  expect_true(is.finite(cmp$run_info[[1]]$cond) && cmp$run_info[[1]]$cond > 1)
  s <- summary(cmp)
  expect_s3_class(s, "nm_compare_summary")
  expect_equal(s$favours[s$criterion == "AIC"], "final")
  expect_output(print(s), "Decision criteria")
  expect_output(print(cmp), "Vuong")
  pl <- plot(cmp, type = c("gain_map", "overlay_gof", "bootstrap", "parameters",
                            "eta_scatter", "iofv_covariate"), n_band = 20)
  expect_true(all(vapply(pl, inherits, logical(1), "ggplot")))
  expect_true(all(c("gain_map", "overlay_gof", "iofv_covariate_WT") %in% names(pl)))
  expect_warning(p1 <- plot(cmp, which = "parameters"), "`which` is deprecated")
  expect_s3_class(p1, "ggplot")
})

# ---- Corrected Clarke test (Brueck, Fermanian and Min 2023) --------------------

test_that("corrected Clarke statistic reduces to the binomial one without influence", {
  set.seed(2)
  d <- rnorm(200)
  z <- matrix(0, 200, 2)
  st <- nmpilot:::.nm_cc_statistic(d, z, z, z, z, corr = 0, bw_mult = 0.5)
  B <- sum(d > 0)
  expect_equal(st$B, B)
  expect_equal(st$var_ratio, 4 * mean(d > 0) * (1 - mean(d > 0)), tolerance = 1e-12)
  expect_equal(st$statistic, (B - 100) / sqrt(200 * mean(d > 0) * (1 - mean(d > 0))), tolerance = 1e-10)
  # the correction for the number of parameters shifts d_i by corr / N
  st2 <- nmpilot:::.nm_cc_statistic(d, z, z, z, z, corr = 20, bw_mult = 0.5)
  expect_equal(st2$B, sum(d - 0.1 > 0))
})

test_that("numerical Hessian and influence functions of a quadratic objective", {
  A <- matrix(c(4, 1, 1, 3), 2)                    # OFV(p) = (p - p0)' A (p - p0)
  p0 <- c(2, 5); f <- function(p) drop(t(p - p0) %*% A %*% (p - p0))
  hH <- 0.02 * abs(p0)
  fp <- sapply(1:2, function(j) { q <- p0; q[j] <- q[j] + hH[j]; f(q) })
  fm <- sapply(1:2, function(j) { q <- p0; q[j] <- q[j] - hH[j]; f(q) })
  fpp <- matrix(NA, 2, 2); fpp[1, 2] <- f(p0 + hH)
  H <- nmpilot:::.nm_cc_hessian(f(p0), fp, fm, fpp, hH)
  expect_true(H$pd)
  expect_equal(H$H, 2 * A, tolerance = 1e-8)
  expect_false(nmpilot:::.nm_cc_hessian(0, c(-1, 1), c(-1, 1), matrix(c(NA, NA, 0, NA), 2), c(1, 1))$pd)
  g <- matrix(c(1, -1, 2, 0), 2)                   # 2 subjects x 2 parameters
  inf <- nmpilot:::.nm_cc_influence(g + 0.5, g - 0.5, c(0.5, 0.5), 2 * A)
  expect_equal(inf$g, matrix(1, 2, 2))
  expect_equal(inf$s, -2 * inf$g %*% solve(2 * A))
})

test_that("control streams of the MAXEVAL=0 runs", {
  ctl <- c("$PROBLEM test", "$INPUT ID TIME AMT DV", "$DATA ../data.csv IGNORE=@",
           "$SUBROUTINES ADVAN2 TRANS2", "$PK", " CL = THETA(1)*EXP(ETA(1))",
           " V = THETA(2)", " KA = THETA(3)",
           "$ERROR", " Y = F*(1 + EPS(1))",
           "$THETA (0, 5) ; CL", " (0, 50, 500) ; V", " 1.5 FIX ; KA",
           "$OMEGA 0.1", "$SIGMA 0.04",
           "$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 NOABORT",
           "$ESTIMATION METHOD=IMP EONLY=1 NITER=5", "$COVARIANCE", "$TABLE ID DV FILE=sdtab1")
  p <- c(THETA1 = 4.2, THETA2 = 61.5, THETA3 = 1.5, `OMEGA(1,1)` = 0.08, `SIGMA(1,1)` = 0.035)
  attr(p, "fixed") <- list(THETA1 = FALSE, THETA2 = FALSE, THETA3 = TRUE,
                           `OMEGA(1,1)` = FALSE, `SIGMA(1,1)` = FALSE)
  out <- nmpilot:::.nm_cc_ctl(ctl, p, "../d.csv", cov = TRUE)
  expect_true(any(grepl("^\\(0, 4.2\\)$", out)))
  expect_true(any(grepl("^\\(0, 61.5, 500\\)$", out)))
  expect_true(any(grepl("^1.5 FIX$", out)))
  expect_true(any(out == "0.08") && any(out == "0.035"))
  est <- grep("^\\$EST", out, value = TRUE)
  expect_length(est, 1L)
  expect_match(est, "METHOD=1 INTERACTION MAXEVAL=0")
  expect_false(any(grepl("^\\$TABLE|IMP", out)))
  expect_true(any(grepl("^\\$COVARIANCE MATRIX=R", out)))
  expect_match(grep("^\\$DATA", out, value = TRUE), "^\\$DATA \\.\\./d\\.csv IGNORE=@")
  expect_true(which(out == "$THETA") > grep("^\\$ERROR", out))
  # unsupported settings stop with a message
  expect_error(nmpilot:::.nm_cc_ctl(sub("^\\$OMEGA 0.1", "$OMEGA BLOCK(1) 0.1", ctl), p, "d.csv"), "diagonal")
  expect_error(nmpilot:::.nm_cc_ctl(sub("METHOD=1 INTERACTION MAXEVAL=9999", "METHOD=SAEM", ctl), p, "d.csv"),
               "SAEM")
  p2 <- p; p2[["THETA2"]] <- 500
  expect_error(nmpilot:::.nm_cc_ctl(ctl, p2, "d.csv"), "bounds")
})

# Fake NONMEM (R script) for the corrected Clarke tests: reads $THETA/$OMEGA/$SIGMA
# of the control stream and the DV of each subject in its $DATA file, and writes a
# .phi with iOFV_i = 10 + i + DV_i + w_i * sum_j (p_j - p0_j)^2 / p0_j^2
# + 0.3 * w_i^2 * (p_1 - p0_1) / p0_1, and a .lst reporting a successful minimisation.
cc_fixture <- function() {
  root <- tempfile("cc"); dir.create(root)
  fake <- file.path(root, "fake_nmfe")
  # Full path to Rscript: under R CMD check, a bare "Rscript" (#!/usr/bin/env)
  # stops with "'Rscript' should not be used without a path".
  writeLines(c(paste0("#!", file.path(R.home("bin"), "Rscript")),
               "a <- commandArgs(TRUE); ctl <- readLines(a[1]); base <- sub('\\\\.ctl$', '', a[1])",
               "i0 <- which(ctl == '$THETA'); e <- grep('^\\\\$EST', ctl)[1]",
               "v <- ctl[(i0 + 1):(e - 1)]; v <- v[!grepl('^\\\\$', v)]",
               "v <- sub('^\\\\((.*)\\\\)$', '\\\\1', sub(' FIX$', '', v))",
               "p <- sapply(strsplit(v, ','), function(z) as.numeric(z[min(2, length(z))]))",
               "df <- strsplit(sub('^\\\\$DATA\\\\s+', '', grep('^\\\\$DATA', ctl, value = TRUE)), '\\\\s+')[[1]][1]",
               "dl <- readLines(df); dl <- dl[grepl('^[0-9]', dl)]; f <- strsplit(dl, ',')",
               "id <- as.integer(sapply(f, `[`, 1)); dv <- as.numeric(sapply(f, `[`, 4))",
               "ids <- sort(unique(id)); dvi <- dv[match(ids, id)]",
               "p0 <- c(4, 50, 0.1, 0.04); w <- c(1, 2, 3, 0.5, 1.5, 2.5)[ids]",
               "obj <- 10 + ids + dvi + w * sum((p - p0)^2 / p0^2) + 0.3 * w^2 * (p[1] - p0[1]) / p0[1]",
               "writeLines(c('TABLE NO.     1', ' SUBJECT_NO   ID   OBJ',",
               "  sprintf(' %d %d %.10E', seq_along(ids), ids, obj)), paste0(base, '.phi'))",
               "writeLines(c('0MINIMIZATION SUCCESSFUL', '#OBJV:  1.0'), paste0(base, '.lst'))"), fake)
  Sys.chmod(fake, "0755")
  writeLines(c("ID,TIME,AMT,DV", sprintf("%d,1,0,%s", 1:6, c(0, 0, 0, 0, 0, 0))), file.path(root, "data.csv"))
  writeLines(c("ID,TIME,AMT,DV", sprintf("%d,1,0,%s", 1:6, c(-2, 2, -2, 2, -1, 1))), file.path(root, "data2.csv"))
  mk <- function(name, phi_obj, data) {
    d <- file.path(root, name); dir.create(d)
    writeLines(c("$PROBLEM x", "$INPUT ID TIME AMT DV", paste0("$DATA ../", data, " IGNORE=@"), "$PRED", " Y = THETA(1)",
                 "$THETA (0, 4)", " (0, 50)", "$OMEGA 0.1", "$SIGMA 0.04",
                 "$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999"), file.path(d, paste0(name, ".ctl")))
    write_ext(file.path(d, paste0(name, ".ext")),
              sprintf("%13s%13s%13s%13s%13s%13s", "ITERATION", "THETA1", "THETA2", "OMEGA(1,1)",
                      "SIGMA(1,1)", "OBJ"),
              c(ext_row(-1000000000, c(4, 50, 0.1, 0.04, sum(phi_obj))),
                ext_row(-1000000006, c(0, 0, 0, 0, 0))))
    writeLines(c("TABLE NO.     1", " SUBJECT_NO   ID   OBJ",
                 sprintf(" %d %d %.6E", 1:6, 1:6, phi_obj)), file.path(d, paste0(name, ".phi")))
    writeLines(c("TABLE NO.  1", "ID TIME DV PRED CWRES",
                 sprintf("%d 1 %.2f %.2f %.2f", 1:6, 1:6, 1:6 + 0.1, 0.1)), file.path(d, "sdtab1"))
    d
  }
  list(root = root, fake = fake,
       r1 = mk("run1", 10 + 1:6, "data.csv"),
       r2 = mk("run2", 10 + 1:6 + c(-2, 2, -2, 2, -1, 1), "data2.csv"))
}

test_that("nm_compare(clarke_corrected = TRUE) with a fake NONMEM (quadratic iOFV)", {
  skip_on_os("windows")
  skip_on_cran()
  fx <- cc_fixture(); root <- fx$root; fake <- fx$fake; r1 <- fx$r1; r2 <- fx$r2
  expect_warning(
    cmp <- nm_compare(r1, r2, labels = c("A", "B"), n_boot = 50, clarke_corrected = TRUE,
                      nmfe_path = fake, clarke_options = list(work_dir = file.path(root, "cc"),
                                                              verbose = FALSE)),
    NA)
  cc <- cmp$tests$clarke_corrected
  expect_true(all(cc$details$hessian_pd))
  expect_equal(cc$details$n_par, c(4L, 4L))
  ct <- cmp$tests$table[cmp$tests$table$test == "Clarke (corrected)", ]
  expect_equal(nrow(ct), 3L)
  # exact derivatives of the fake iOFV at the estimates
  w <- c(1, 2, 3, 0.5, 1.5, 2.5); p0 <- c(4, 50, 0.1, 0.04)
  g <- cc$influence[[1]]$g
  expect_equal(g[, 1], 0.3 * w^2 / 4, tolerance = 1e-6)
  expect_equal(unname(g[, 2:4]), matrix(0, 6, 3), tolerance = 1e-6)
  H <- 2 * sum(w) * diag(1 / p0^2)
  expect_equal(unname(cc$influence[[1]]$s), -6 * g %*% solve(H), tolerance = 1e-5)
  expect_true(all(is.finite(ct$p)) && all(is.finite(ct$var_ratio)))
  expect_equal(length(list.dirs(file.path(root, "cc"), recursive = FALSE)), 2 * (1 + 4 * 4 + 6))
  # resume: no new run, same result
  cmp2 <- nm_compare(r1, r2, labels = c("A", "B"), n_boot = 50, clarke_corrected = TRUE,
                     nmfe_path = fake, clarke_options = list(work_dir = file.path(root, "cc"),
                                                             verbose = FALSE))
  expect_equal(cmp2$tests$table, cmp$tests$table)
  expect_output(print(cmp), "Corrected Clarke")
  expect_error(nm_compare(r1, r2, clarke_corrected = TRUE, nmfe_path = file.path(root, "none")),
               "nmfe_path")
  expect_error(nm_compare(r1, r2, clarke_corrected = "jackknife", nmfe_path = fake), "must be FALSE")
})

test_that("bootstrap of Clarke's count with re-estimation (fake NONMEM)", {
  skip_on_os("windows")
  skip_on_cran()
  fx <- cc_fixture()
  bdir <- file.path(fx$root, "boot")
  cmp <- nm_compare(fx$r1, fx$r2, labels = c("A", "B"), n_boot = 50, clarke_corrected = "bootstrap",
                    nmfe_path = fx$fake,
                    clarke_options = list(boot_dir = bdir, n_boot = 20, seed = 1, verbose = FALSE))
  bt <- cmp$tests$clarke_bootstrap
  expect_equal(nrow(bt$counts), 20L)
  expect_true(all(bt$counts$accepted))
  expect_length(list.dirs(bdir, recursive = FALSE), 0L)          # refits deleted (keep_runs = FALSE)
  tb <- cmp$tests$table[cmp$tests$table$test == "Clarke (bootstrap)", ]
  expect_equal(nrow(tb), 3L)
  expect_true(all(tb$n_resamples == 20) && all(is.finite(tb$var_ratio)))
  # B* of each resample = number of resampled subjects with DV_1 - DV_2 > 0 (fake iOFV)
  set.seed(1); ids <- as.character(1:6)
  plan <- lapply(1:20, function(b) sample(ids, 6, replace = TRUE))
  dd <- c(2, -2, 2, -2, 1, -1)
  expect_equal(bt$counts$B_none, vapply(plan, function(s) sum(dd[as.integer(s)] / 2 > 0), 0))
  v <- sum((bt$counts$B_none - 3)^2) / (6 * 20)
  expect_equal(tb$var_ratio[tb$correction == "none"], 4 * v)
  # resume: same table without new refits
  cmp2 <- nm_compare(fx$r1, fx$r2, labels = c("A", "B"), n_boot = 50, clarke_corrected = "bootstrap",
                     nmfe_path = fx$fake,
                     clarke_options = list(boot_dir = bdir, n_boot = 20, seed = 1, verbose = FALSE))
  expect_equal(cmp2$tests$table, cmp$tests$table)
  expect_output(print(cmp), "Bootstrap of Clarke: 20 of 20")
})
