# Test of W by simulation of the base model (synthetic data, no NONMEM)

ws_phi <- function(eta, etc, id, sub) c(
  sprintf("TABLE NO. %5d: First Order Conditional Estimation with Interaction: Problem=1 Subproblem=%d Superproblem1=0", sub, sub),
  " SUBJECT_NO   ID   ETA(1)  ETA(2)  ETC(1,1)  ETC(2,1)  ETC(2,2)  OBJ",
  sprintf("%12d %12d %12.5E 0 %12.5E 0 0.01 1.5", seq_along(id), id, eta, etc))
ws_ext <- function(om, sub) c(
  sprintf("TABLE NO. %5d: First Order Conditional Estimation with Interaction: Problem=1 Subproblem=%d Superproblem1=0", sub, sub),
  " ITERATION THETA1 THETA2 SIGMA(1,1) OMEGA(1,1) OMEGA(2,1) OMEGA(2,2) OBJ",
  sprintf(" 0 4 40 0.04 0.1 0 0.1 120"),
  sprintf(" -1000000000 5 50 0.04 %.5E 0 0.04 100", om))

ws_study <- function(n = 60, n_sim = c(20, 19), seed = 5) {
  set.seed(seed)
  root <- tempfile("wsim"); dir.create(root)
  cov <- data.frame(ID = 100 + seq_len(n), GRP = rep(0:1, length.out = n),
                    STUDY = rep(c("A", "C", "B"), length.out = n), ALB = stats::rnorm(n, 40, 5))
  etc <- ifelse(cov$GRP == 1, 0.07, 0.001)
  ctl <- c("$PROBLEM x", "$INPUT ID TIME DV GRP ALB", "$DATA ../cov.csv IGNORE=@",
           "$PK", "  CL = THETA(1)*EXP(ETA(1))", "  V = THETA(2)*EXP(ETA(2))",
           "$ERROR", "  Y = F*(1+EPS(1))", "$THETA (0,4) ; CL", " (0,40) ; V",
           "$OMEGA 0.1 0.1", "$SIGMA 0.05", "$ESTIMATION METHOD=1 INTER MAXEVAL=999 MSFO=msf1", "$COV",
           "$TABLE ID TIME FILE=sdtab")
  draw <- function(om) stats::rnorm(n, 0, sqrt(om - etc))
  put <- function(d, phi, ext, ctl) {
    d <- file.path(root, d); dir.create(d); s <- sub("\\.reg$", "", basename(d))
    writeLines(phi, file.path(d, paste0(s, ".phi"))); writeLines(ext, file.path(d, paste0(s, ".ext")))
    writeLines(ctl, file.path(d, paste0(s, ".ctl"))); d
  }
  eta <- draw(0.09); base <- put("base.reg", ws_phi(eta, etc, cov$ID, 0), ws_ext(0.09, 0), ctl)
  p <- nm_wasserstein_sim_ctl(base, n_sim = sum(n_sim), n_files = length(n_sim))
  sets <- list()
  for (j in seq_along(n_sim)) {
    phi <- ext <- character()
    for (k in seq_len(n_sim[j])) {
      om <- stats::runif(1, 0.085, 0.1); x <- draw(om)
      phi <- c(phi, ws_phi(x, etc, cov$ID, k)); ext <- c(ext, ws_ext(om, k))
      sets[[length(sets) + 1]] <- signif(x, 6) / sqrt(signif(om, 6) - etc)
    }
    put(sprintf("base_wsim%d.reg", j), phi, ext, readLines(p[j]))
  }
  list(root = root, base = base, cov = cov, z = signif(eta, 6) / sqrt(0.09 - etc), sets = sets, ctl = p)
}

test_that("nm_wasserstein_sim_ctl writes the final estimates and the simulation record", {
  s <- ws_study()
  expect_equal(basename(s$ctl), c("base_wsim1.ctl", "base_wsim2.ctl"))
  l <- lapply(s$ctl, readLines)
  expect_true(any(grepl("^\\$SIMULATION \\(2025\\) SUBPROBLEMS=20$", l[[1]])))
  expect_true(any(grepl("^\\$SIMULATION \\(2026\\) SUBPROBLEMS=19$", l[[2]])))
  expect_true(any(grepl("$THETA (0, 5) ; CL", l[[1]], fixed = TRUE)))
  expect_false(any(grepl("MSFO|\\$COV|\\$TABLE", l[[1]])))
  expect_lt(grep("^\\$SIM", l[[1]]), grep("^\\$EST", l[[1]]))
  om <- nm_identify_parameters(s$ctl[1], likely_pk_only = FALSE)
  expect_s3_class(om, "nm_parameter_map")
})

test_that("bounds, FIX, blocks, SAME and labels are kept", {
  d <- file.path(tempfile("wsim"), "m.reg"); dir.create(d, recursive = TRUE)
  ctl <- c("$PROBLEM x", "$INPUT ID TIME DV", "$DATA a.csv", "$PRED", "  Y = THETA(1)+ETA(1)+EPS(1)",
           "$THETA (0, 1, 10) ; A", "(-5 2 5) 3 FIX ; B and C", "$THETA (0.5 FIX) (-1,0.2)",
           "$OMEGA BLOCK(2) ; block", "0.1 ; IIV1", "0.01 0.2 ; IIV2", "$OMEGA 0 FIX", " 0.3 ; IIV4",
           "$OMEGA BLOCK(1) 0.04 ; IOV", "$OMEGA BLOCK(1) SAME", "$SIGMA 1 FIX", "$EST METHOD=1 MAXEVALS=99")
  writeLines(ctl, file.path(d, "m.ctl")); writeLines("x", file.path(d, "m.phi"))
  tri <- function(m, r) { o <- character(); v <- numeric(); for (i in seq_len(nrow(m))) for (j in seq_len(i)) {
    o <- c(o, sprintf("%s(%d,%d)", r, i, j)); v <- c(v, m[i, j]) }; stats::setNames(v, o) }
  O <- diag(c(0.15, 0.25, 0, 0.35, 0.05, 0.05)); O[2, 1] <- 0.02
  v <- c(THETA1 = 10, THETA2 = -1.5, THETA3 = 3, THETA4 = 0.5, THETA5 = 0, tri(matrix(1), "SIGMA"), tri(O, "OMEGA"))
  writeLines(c("TABLE NO. 1: x: Problem=1 Subproblem=0", paste(c("ITERATION", names(v), "OBJ"), collapse = " "),
               paste(c(-1000000000, v, 12), collapse = " ")), file.path(d, "m.ext"))
  l <- readLines(nm_wasserstein_sim_ctl(d, n_sim = 20))
  th <- nmpilot:::.nm_ctl_theta_parse(l)
  expect_equal(th$fixed, c(FALSE, FALSE, TRUE, TRUE, FALSE))
  expect_equal(th$initial[2:4], c(-1.5, 3, 0.5))
  expect_true(th$initial[1] < 10 && th$initial[1] > 9.9)      # estimate on its upper bound
  expect_true(th$initial[5] != 0 && abs(th$initial[5]) < 1e-3)  # 0 is refused by NM-TRAN
  expect_equal(th$lower, c(0, -5, NA, NA, -1)); expect_equal(th$upper, c(10, 5, NA, NA, NA))
  r <- nmpilot:::.nm_ctl_random_parse(l, "OMEGA")
  expect_equal(r$eta$omega_initial, c(0.15, 0.25, 0, 0.35, 0.05, NA))
  expect_equal(r$eta$omega_fixed[1:5], c(FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_equal(r$elements$initial[r$elements$element_type == "covariance"], 0.02)
  expect_true(any(grepl("BLOCK(1) SAME", l, fixed = TRUE)))
  expect_equal(sum(grepl("IIV4", l)), 1L)
})

test_that("nm_wasserstein_sim_ctl refuses what it cannot simulate", {
  s <- ws_study(n_sim = 20); f <- file.path(s$base, "base.ctl"); ctl <- readLines(f)
  try_ctl <- function(x) { writeLines(x, f); nm_wasserstein_sim_ctl(s$base, output_dir = tempdir()) }
  expect_error(try_ctl(c(ctl, "$SIM (1)")), "SIMULATION")
  expect_error(try_ctl(c(ctl, "$PRIOR NWPRI")), "PRIOR")
  expect_error(try_ctl(sub("Y = F.*", "F_FLAG=1", ctl)), "Likelihood")
  expect_error(try_ctl(sub("METHOD=1", "METHOD=SAEM", ctl)), "FOCE")
  expect_error(try_ctl(sub("MAXEVAL=999", "MAXEVAL=0", ctl)), "MAXEVAL=0")
  expect_error(try_ctl(sub("$SIGMA 0.05", "$SIGMA 0.2 SD", ctl, fixed = TRUE)), "variances")
  writeLines(ctl, f)
  expect_error(nm_wasserstein_sim_ctl(s$base, n_sim = 5, n_files = 6), "n_files")
  expect_error(nm_wasserstein_sim_ctl(s$base, n_sim = 2.5), "integer")
  expect_error(nm_wasserstein_sim_ctl(s$base, name = "base", output_dir = s$base), "replace")
  file.remove(file.path(s$base, "base.ext"))
  expect_error(nm_wasserstein_sim_ctl(s$base), "ext")
})

test_that("nm_wasserstein(sims =): values, messages and plot", {
  s <- ws_study(); g <- s$cov$GRP; st <- s$cov$STUDY
  expect_silent(w <- nm_wasserstein(s$base, c("GRP", "STUDY"), data = s$cov, sims = TRUE))
  stat <- function(z) nmpilot:::.nm_w1(z[g == 1], z[g == 0])
  sim <- vapply(s$sets, stat, 1)
  expect_equal(w$settings$n_sim, 39L)
  expect_equal(w$tests$W[1], stat(s$z), tolerance = 1e-5)
  expect_equal(w$sims$W[w$sims$covariate == "GRP"], sim, tolerance = 1e-5)
  expect_equal(w$tests$p_W[1], (1 + sum(sim >= stat(s$z))) / 40)
  three <- function(z) sum(utils::combn(c("A", "B", "C"), 2, function(p)
    nmpilot:::.nm_w1(z[st == p[1]], z[st == p[2]])))
  sg <- vapply(s$sets, three, 1)
  expect_equal(w$global$W_sum, three(s$z), tolerance = 1e-5)
  expect_equal(w$global$p_W_global, (1 + sum(sg >= three(s$z))) / 40)
  expect_equal(w$global$n_groups, 3L); expect_equal(w$global$n, 60)
  out <- utils::capture.output(print(w))
  expect_true(any(grepl("39 simulated data sets", out)))
  expect_false(any(grepl("Caution|permutation", out)))
  expect_s3_class(ggplot2::ggplot_build(plot(w))$plot, "ggplot")
  # directories given by hand, in any order
  d <- file.path(s$root, c("base_wsim2.reg", "base_wsim1.reg"))
  expect_equal(nm_wasserstein(s$base, "GRP", data = s$cov, sims = d)$tests$p_W, w$tests$p_W[1])
  # a true difference is found
  f <- file.path(s$base, "base.phi"); p <- readLines(f)
  writeLines(ws_phi(s$z * sqrt(0.09 - ifelse(g == 1, 0.07, 0.001)) + 0.3 * (g == 1),
                    ifelse(g == 1, 0.07, 0.001), s$cov$ID, 0), f)
  expect_equal(nm_wasserstein(s$base, "GRP", data = s$cov, sims = TRUE)$tests$p_W, 1 / 40)
  writeLines(p, f)
  # without `sims`, nothing changes, and the warning names the solution
  expect_warning(w0 <- nm_wasserstein(s$base, "GRP", data = s$cov, n_perm = 100), "nm_wasserstein_sim_ctl")
  expect_null(w0$sims)
})

test_that("nm_wasserstein(sims =) checks the simulation runs", {
  s <- ws_study()
  expect_error(nm_wasserstein(s$base, "ALB", data = s$cov, sims = TRUE), "categorical")
  expect_error(nm_wasserstein(s$base, "GRP", data = s$cov, sims = TRUE, draws = TRUE), "not both")
  expect_error(nm_wasserstein(s$base, "GRP", data = s$cov, sims = 3), "directories")
  expect_error(nm_wasserstein(s$base, "GRP", data = s$cov, sims = s$base), "SIMULATION")
  f <- file.path(s$root, "base_wsim1.reg", "base_wsim1.ext"); e <- readLines(f)
  writeLines(sub("^ -1000000000 5 50 0.04 \\S+", " -1000000000 5 50 0.04 NaN", e), f)
  expect_error(nm_wasserstein(s$base, "GRP", data = s$cov[1:60, ], sims = file.path(s$root, "base_wsim1.reg")), "Only 0")
  i <- grep("-1000000000", e)[1:5]
  e2 <- e; e2[i] <- sub("^( -1000000000 5 50 0.04) \\S+", "\\1 NaN", e2[i]); writeLines(e2, f)
  expect_warning(w <- nm_wasserstein(s$base, "GRP", data = s$cov, sims = TRUE), "5 simulated data sets out of 39")
  expect_equal(w$settings$n_sim, 34L)
  unlink(file.path(s$root, c("base_wsim1.reg", "base_wsim2.reg")), recursive = TRUE)
  expect_error(nm_wasserstein(s$base, "GRP", data = s$cov, sims = TRUE), "nm_wasserstein_sim_ctl")
})
