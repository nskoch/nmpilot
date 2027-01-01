# Independent W1: integral of |Qx(u) - Qy(u)| over (0, 1), the quantile form
# used by transport::wasserstein1d for p = 1.
w1_quantile <- function(x, y) {
  x <- sort(x); y <- sort(y); n <- length(x); m <- length(y)
  u <- sort(unique(c(0, seq_len(n) / n, seq_len(m) / m)))
  mid <- (utils::head(u, -1) + utils::tail(u, -1)) / 2
  sum(abs(x[pmin(n, ceiling(mid * n))] - y[pmin(m, ceiling(mid * m))]) * diff(u))
}

wass_study <- function() {
  set.seed(11)
  root <- tempfile("wass")
  dir.create(file.path(root, "base.reg"), recursive = TRUE)
  dir.create(file.path(root, "final.reg"))
  n <- 60
  cov <- data.frame(ID = 1:n, CLCR = round(stats::rnorm(n, 90, 30)),
                    CT01 = stats::rbinom(n, 1, 0.4))
  eta_base <- 0.006 * (cov$CLCR - 90) + 0.5 * cov$CT01 + stats::rnorm(n, 0, 0.2)
  eta_final <- stats::rnorm(n, 0, 0.2)
  write_phi <- function(e, f) writeLines(c(
    "TABLE NO.     1: First Order Conditional Estimation with Interaction",
    " SUBJECT_NO   ID           ETA(1)       ETA(2)       OBJ",
    sprintf("%12d%13.4E%13.5E%13.5E%13.5E", 1:n, cov$ID, e, stats::rnorm(n, 0, 0.1), 10)), f)
  write_phi(eta_base, file.path(root, "base.reg", "base.phi"))
  write_phi(eta_final, file.path(root, "final.reg", "final.phi"))
  # .ext with OMEGA(1,1) for the shrinkage, and a .ctl naming ETA(1) as CL
  for (r in c("base", "final")) {
    writeLines(c("TABLE NO.     1: First Order",
                 " ITERATION    THETA1       OMEGA(1,1)   OMEGA(2,1)   OMEGA(2,2)   OBJ",
                 ext_row(-1000000000, c(5, 0.09, 0, 0.01, 100))),
               file.path(root, paste0(r, ".reg"), paste0(r, ".ext")))
    writeLines(c("$INPUT ID TIME DV CLCR CT01", "$DATA ../cov.csv IGNORE=@",
                 "$THETA (0,5)", "$OMEGA 0.09", " 0.01", "$PK",
                 "  CL = THETA(1)*EXP(ETA(1))", "  V = 50*EXP(ETA(2))"),
               file.path(root, paste0(r, ".reg"), paste0(r, ".ctl")))
  }
  utils::write.csv(cov, file.path(root, "cov.csv"), row.names = FALSE)
  list(root = root, cov = cov, eta_base = eta_base, eta_final = eta_final)
}

test_that("W1 matches exact formulas", {
  set.seed(3)
  for (i in 1:50) {
    x <- stats::rnorm(sample(3:30, 1)); y <- stats::rexp(sample(3:30, 1))
    expect_equal(nmpilot:::.nm_w1(x, y), w1_quantile(x, y), tolerance = 1e-12)
  }
  x <- stats::rnorm(20); y <- stats::rnorm(20, 1)
  expect_equal(nmpilot:::.nm_w1(x, y), mean(abs(sort(x) - sort(y))), tolerance = 1e-12)
  expect_equal(nmpilot:::.nm_w1_to_zero(x), nmpilot:::.nm_w1(x, rep(0, 20)), tolerance = 1e-12)
  expect_equal(nmpilot:::.nm_w1(x, x), 0)
})

test_that("W1 matches transport::wasserstein1d when available", {
  skip_if_not_installed("transport")
  set.seed(4)
  x <- stats::rnorm(17); y <- stats::rgamma(23, 2)
  expect_equal(nmpilot:::.nm_w1(x, y), transport::wasserstein1d(x, y, p = 1), tolerance = 1e-10)
})

test_that("the permutation test is reproducible and keeps the user's random state", {
  set.seed(99); before <- stats::runif(1); set.seed(99)
  a <- nmpilot:::.nm_w_perm(1:10 + 0.5, 1:12, n_perm = 200, seed = 1)
  after <- stats::runif(1)
  expect_identical(before, after)
  b <- nmpilot:::.nm_w_perm(1:10 + 0.5, 1:12, n_perm = 200, seed = 1)
  expect_identical(a, b)
  expect_gte(a$p, 1 / 201); expect_lte(a$p, 1)
})

test_that("nm_wasserstein reproduces the method of the published script", {
  s <- wass_study()
  w <- nm_wasserstein(c(BASE = file.path(s$root, "base.reg"), FINAL = file.path(s$root, "final.reg")),
                      covariates = c("CLCR", "CT01"), eta = "ETA(1)",
                      data = file.path(s$root, "cov.csv"), n_perm = 500)
  expect_s3_class(w, "nm_wasserstein")
  expect_equal(nrow(w$tests), 4L)

  # Groups as in the script: CT01 1 vs 0; CLCR Q4 vs Q1 (quartiles on subjects)
  q <- dplyr::ntile(s$cov$CLCR, 4)
  b <- w$tests[w$tests$run == "BASE", ]
  x1 <- s$eta_base[s$cov$CT01 == 1]; x0 <- s$eta_base[s$cov$CT01 == 0]
  expect_equal(b$W[b$covariate == "CT01"], w1_quantile(x1, x0), tolerance = 1e-4)
  expect_equal(b$t_stat[b$covariate == "CT01"], unname(stats::t.test(x1, x0)$statistic), tolerance = 1e-3)
  x4 <- s$eta_base[q == 4]; xq1 <- s$eta_base[q == 1]
  expect_equal(b$W[b$covariate == "CLCR"], w1_quantile(x4, xq1), tolerance = 1e-4)
  expect_equal(b$comparison[b$covariate == "CLCR"], "Q4 vs Q1")

  # Strong residual signal in BASE, none in FINAL
  expect_lt(max(b$p_W), 0.01)

  # R2W = 1 - mean|ETA_final| / mean|ETA_base|
  expect_equal(w$r2w$R2W[1], 0)
  expect_equal(w$r2w$R2W[2], 1 - mean(abs(s$eta_final)) / mean(abs(s$eta_base)), tolerance = 1e-4)
  # Shrinkage from OMEGA(1,1) = 0.09
  expect_equal(w$r2w$shrinkage_pct[2], 100 * (1 - stats::sd(s$eta_final) / 0.3), tolerance = 1e-3)
})

test_that("ETA by parameter name, data from $DATA, labels from run names", {
  s <- wass_study()
  w <- nm_wasserstein(file.path(s$root, c("base.reg", "final.reg")),
                      covariates = "CT01", eta = "CL", n_perm = 100)
  expect_equal(unique(w$r2w$eta), "ETA(1)")
  expect_equal(w$r2w$run, c("base", "final"))
  w2 <- nm_wasserstein(file.path(s$root, c("base.reg", "final.reg")),
                       covariates = "CT01", eta = "V", n_perm = 100, ref = "final")
  expect_equal(unique(w2$r2w$eta), "ETA(2)")
  expect_equal(w2$r2w$R2W[2], 0)
})

test_that("print and plot methods", {
  s <- wass_study()
  w <- nm_wasserstein(file.path(s$root, c("base.reg", "final.reg")),
                      covariates = c("CLCR", "CT01"), eta = "CL", n_perm = 100)
  expect_output(print(w), "Wasserstein")
  expect_s3_class(plot(w), "ggplot")
  expect_s3_class(plot(w, covariate = "CT01"), "ggplot")
  expect_s3_class(plot(w, type = "r2w"), "ggplot")
})

test_that("nm_wasserstein checks its inputs", {
  s <- wass_study()
  runs <- file.path(s$root, c("base.reg", "final.reg"))
  expect_error(nm_wasserstein(runs, "AGE", n_perm = 10), "not found in the data")
  expect_error(nm_wasserstein(runs, "CT01", eta = "KA", n_perm = 10), "No ETA is linked")
  expect_error(nm_wasserstein(runs, "CT01", n_perm = 0), "n_perm")
  expect_error(nm_wasserstein(file.path(s$root, "none"), "CT01"), "Run not found")
  expect_error(nm_wasserstein(runs, "CT01", ref = "X", n_perm = 10), "ref")
})

test_that("pairwise quartile comparisons with Bonferroni adjustment", {
  s <- wass_study()
  runs <- file.path(s$root, c("base.reg", "final.reg"))
  w <- nm_wasserstein(runs, covariates = c("CLCR", "CT01"), eta = "CL",
                      continuous = "pairwise", n_perm = 200)
  cl <- w$tests[w$tests$covariate == "CLCR" & w$tests$run == "base", ]
  expect_equal(cl$comparison, c("Q2 vs Q1", "Q3 vs Q1", "Q4 vs Q1",
                                "Q3 vs Q2", "Q4 vs Q2", "Q4 vs Q3"))
  expect_equal(cl$p_W_adj, pmin(1, cl$p_W * 6))
  expect_equal(cl$p_t_adj, pmin(1, cl$p_t * 6))
  ct <- w$tests[w$tests$covariate == "CT01", ]
  expect_equal(ct$p_W_adj, ct$p_W)                # single comparison: no adjustment
  # Q4 vs Q1 identical to the default analysis
  q <- dplyr::ntile(s$cov$CLCR, 4)
  expect_equal(cl$W[cl$comparison == "Q4 vs Q1"],
               w1_quantile(s$eta_base[q == 4], s$eta_base[q == 1]), tolerance = 1e-4)
  expect_s3_class(plot(w, covariate = "CLCR"), "ggplot")
  expect_output(print(w), "Bonferroni")
  expect_error(nm_wasserstein(runs, "CLCR", continuous = "deciles", n_perm = 10))
})

# Same study with ETC(1,1) in the .phi files, chosen per subject.
wass_study_etc <- function(etc) {
  s <- wass_study()
  for (r in c("base", "final")) {
    f <- file.path(s$root, paste0(r, ".reg"), paste0(r, ".phi"))
    l <- readLines(f)
    l[2] <- sub("OBJ", "ETC(1,1)     OBJ", l[2], fixed = TRUE)
    b <- strsplit(trimws(l[-(1:2)]), " +")
    l[-(1:2)] <- vapply(seq_along(b), function(i)
      paste(c(b[[i]][1:4], format(etc[i], digits = 15), b[[i]][5]), collapse = "  "), "")
    writeLines(l, f)
  }
  s
}

test_that("the global test is the sum of W over the pairs of groups", {
  set.seed(8)
  x <- stats::rnorm(43); g <- rep(1:4, length.out = 43)
  x[5] <- x[6]                                   # ties between groups
  w <- nmpilot:::.nm_w_global(x, g, n_perm = 1500, seed = 2)
  p <- utils::combn(4, 2)
  direct <- function(g) sum(apply(p, 2, function(k) w1_quantile(x[g == k[1]], x[g == k[2]])))
  expect_equal(w$W, direct(g), tolerance = 1e-12)
  # p-value identical to the one computed directly with the same permutations
  o <- order(x)
  set.seed(2)
  perm <- replicate(1500, { h <- g; h[o] <- sample(g[o]); direct(h) })
  expect_equal(w$p, (sum(perm >= w$W - 1e-12) + 1) / 1501)
  # random state of the user kept; invariant to the names of the groups
  set.seed(99); before <- stats::runif(1); set.seed(99)
  w2 <- nmpilot:::.nm_w_global(x, letters[g], n_perm = 1500, seed = 2)
  expect_identical(before, stats::runif(1))
  expect_equal(w2, w)
  expect_true(is.na(nmpilot:::.nm_w_global(x[1:10], rep(1:2, 5), 10)$p))
})

test_that("nm_wasserstein gives the global test for three groups or more", {
  s <- wass_study()
  runs <- file.path(s$root, c("base.reg", "final.reg"))
  w <- nm_wasserstein(runs, c("CLCR", "CT01"), n_perm = 200, continuous = "pairwise")
  expect_equal(w$global$covariate, c("CLCR", "CLCR"))
  b <- w$tests$run == "base" & w$tests$covariate == "CLCR"
  expect_equal(w$global$W_sum[1], sum(w$tests$W[b]), tolerance = 1e-10)
  expect_lt(w$global$p_W_global[1], 0.01)
  expect_output(print(w), "Global test")
  # default analysis: two groups only, no global test
  expect_null(nm_wasserstein(runs, c("CLCR", "CT01"), n_perm = 50)$global)
  # categorical covariate with three levels: all the pairs, not only the reference
  d <- s$cov; d$GRP <- rep(1:3, 20)
  w3 <- nm_wasserstein(runs, "GRP", data = d, n_perm = 100)
  expect_equal(nrow(w3$tests[w3$tests$run == "base", ]), 2L)
  e <- s$eta_base
  expect_equal(w3$global$W_sum[1],
               w1_quantile(e[d$GRP == 1], e[d$GRP == 2]) + w1_quantile(e[d$GRP == 1], e[d$GRP == 3]) +
                 w1_quantile(e[d$GRP == 2], e[d$GRP == 3]), tolerance = 1e-4)
})

test_that("shrinkage of each group and warning when it differs", {
  ct <- wass_study()$cov$CT01
  # OMEGA(1,1) = 0.09: ETC of 36 % of OMEGA gives 20 %, 75 % of OMEGA gives 50 %
  s <- wass_study_etc(ifelse(ct == 1, 0.75, 0.36) * 0.09)
  runs <- file.path(s$root, c("base.reg", "final.reg"))
  expect_warning(w <- nm_wasserstein(runs, "CT01", n_perm = 50), "Unequal eta-shrinkage")
  expect_equal(w$tests$shrink_1, c(50, 50), tolerance = 1e-6)
  expect_equal(w$tests$shrink_0, c(20, 20), tolerance = 1e-6)
  expect_output(print(w), "Caution, unequal eta-shrinkage")
  expect_no_warning(nm_wasserstein(runs, "CT01", n_perm = 50, max_shrink_diff = 31))
  expect_no_warning(nm_wasserstein(runs, "CT01", n_perm = 50, max_shrink_diff = Inf))
  expect_error(nm_wasserstein(runs, "CT01", n_perm = 50, max_shrink_diff = -1), "max_shrink_diff")
  # levels 2 and 3 differ from each other, not from the reference level 1
  d <- s$cov; d$GRP <- rep(1:3, 20)
  s3 <- wass_study_etc(c(0.5, 0.42, 0.58)[d$GRP] * 0.09)
  r3 <- file.path(s3$root, "base.reg")
  expect_warning(nm_wasserstein(r3, "GRP", data = d, n_perm = 50), "over the groups")
  # same shrinkage: no warning
  s2 <- wass_study_etc(rep(0.5 * 0.09, 60))
  expect_no_warning(nm_wasserstein(file.path(s2$root, "base.reg"), "CT01", n_perm = 50))
  # no ETC in the .phi file: shrinkage unknown, no warning
  s0 <- wass_study()
  expect_no_warning(w0 <- nm_wasserstein(file.path(s0$root, "base.reg"), "CT01", n_perm = 50))
  expect_true(all(is.na(w0$tests$shrink_1)))
  expect_output(print(w0), "Wasserstein")
})

test_that("on the example runs, the ETC-based shrinkage is close to the usual one", {
  ex <- system.file("extdata", "example", package = "nmpilot")
  w <- nm_wasserstein(file.path(ex, "run2.reg"), "WT", n_perm = 50, continuous = "pairwise")
  sh <- unique(c(w$tests$shrink_1, w$tests$shrink_0))
  expect_length(sh, 4L)
  expect_lt(abs(mean(sh) - w$r2w$shrinkage_pct), 5)
})

# ---- Test on draws of the ETA ------------------------------------------------

# One run with the files of a FOCE estimation followed by the two SAEM steps of
# nm_eta_draws_ctl(): PHI/PHC blocks in the .phi, several tables in the .ext.
# No covariate effect; group 1 (and "C" for STUDY) is sparsely sampled, so that
# its estimated ETA are shrunk.
draws_study <- function(n = 60, n_draws = 10, seed = 21) {
  set.seed(seed)
  root <- tempfile("draws"); d <- file.path(root, "base_ets.reg")
  dir.create(d, recursive = TRUE)
  cov <- data.frame(ID = 100 + seq_len(n), GRP = rep(0:1, length.out = n),
                    STUDY = rep(c("A", "C", "B", "C"), length.out = n),
                    ALB = round(stats::rnorm(n, 40, 5), 2))
  om <- 0.09; etc <- ifelse(cov$GRP == 1, 0.07, 0.001)
  ebe <- stats::rnorm(n, 0, sqrt(om - etc))
  x <- matrix(ebe + stats::rnorm(n * n_draws, 0, sqrt(rep(etc, n_draws))), n)
  tab <- function(i, what) sprintf("TABLE NO. %5d: %s: Problem=1 Subproblem=0", i, what)
  phi <- sprintf("%12d %12d %12.5E %12.5E %12.5E %12.5E %12.5E %12.5f", seq_len(n), cov$ID,
                 ebe, 0, etc, 0, 0.01, 1)
  saem <- sub(" 0.00000E", " 9.00000E", phi)
  writeLines(c(tab(1, "First Order Conditional Estimation with Interaction"),
               " SUBJECT_NO   ID   ETA(1)  ETA(2)  ETC(1,1)  ETC(2,1)  ETC(2,2)  OBJ", phi,
               tab(2, "SAEM"), " SUBJECT_NO   ID   PHI(1)  PHI(2)  PHC(1,1)  PHC(2,1)  PHC(2,2)  SAEMOBJ", saem,
               tab(3, "SAEM"), " SUBJECT_NO   ID   PHI(1)  PHI(2)  PHC(1,1)  PHC(2,1)  PHC(2,2)  SAEMOBJ", saem),
             file.path(d, "base_ets.phi"))
  writeLines(c(tab(3, "SAEM"), " SUBJECT_NO   ID           SAMPLE       ETA(1)       ETA(2)",
               sprintf("%13d%13d%9d     %12.5E %12.5E", rep(seq_len(n), each = n_draws),
                       rep(cov$ID, each = n_draws), rep(seq_len(n_draws), n), as.vector(t(x)), 0)),
             file.path(d, "base_ets.ets"))
  ext <- function(i) c(tab(i, "x"), " ITERATION THETA1 OMEGA(1,1) OMEGA(2,1) OMEGA(2,2) OBJ",
                       ext_row(-1000000000, c(5, om, 0, 0.04, 100)))
  writeLines(c(ext(1), ext(2), ext(3)), file.path(d, "base_ets.ext"))
  writeLines(c("$INPUT ID TIME DV GRP ALB", "$DATA ../cov.csv IGNORE=@", "$THETA (0,5)",
               "$OMEGA 0.09", " 0.04", "$PK", "  CL = THETA(1)*EXP(ETA(1))", "  V = 50*EXP(ETA(2))"),
             file.path(d, "base_ets.ctl"))
  list(run = d, cov = cov, ebe = ebe, x = signif(x, 6))
}

test_that("the statistic of the draws is the mean of W over the draws", {
  s <- draws_study()
  g <- s$cov$GRP
  w <- nmpilot:::.nm_w_draws(s$x, g, n_perm = 199, seed = 5)
  ref <- mean(apply(s$x, 2, function(v) w1_quantile(v[g == 1], v[g == 0])))
  expect_equal(w$W, ref, tolerance = 1e-10)
  # permutation p-value recomputed with the plain W1 function
  set.seed(5)
  m <- vapply(1:199, function(i) sample(as.integer(factor(g))), integer(length(g)))
  perm <- apply(m, 2, function(l) mean(apply(s$x, 2, function(v)
    nmpilot:::.nm_w1(v[l == 1], v[l == 2]))))
  expect_equal(w$p, (sum(perm >= ref - 1e-12) + 1) / 200)
  # three groups: sum over the pairs; one draw: same statistic as the global test
  st <- s$cov$STUDY
  w3 <- nmpilot:::.nm_w_draws(s$x, st, n_perm = 50, seed = 1)
  p <- utils::combn(c("A", "B", "C"), 2)
  expect_equal(w3$W, mean(apply(s$x, 2, function(v)
    sum(apply(p, 2, function(q) w1_quantile(v[st == q[1]], v[st == q[2]]))))), tolerance = 1e-10)
  expect_equal(w3$n_groups, 3L)
  one <- nmpilot:::.nm_w_draws(s$x[, 1, drop = FALSE], st, 2000, seed = 2)
  glo <- nmpilot:::.nm_w_global(s$x[, 1], st, 2000, seed = 2)
  expect_equal(one$W, glo$W, tolerance = 1e-10)
  expect_lt(abs(one$p - glo$p), 0.05)        # the permutations are not the same
  # tied values, unused subjects, a group that is too small
  expect_equal(nmpilot:::.nm_w_draws(matrix(0, 10, 3), rep(1:2, 5), 20, 1)$p, 1)
  g2 <- g; g2[1:10] <- NA
  expect_equal(nmpilot:::.nm_w_draws(s$x, g2, 20, 1)$n, 50L)
  expect_true(is.na(nmpilot:::.nm_w_draws(s$x, c(1, rep(0, 59)), 20, 1)$p))
})

test_that("without the draws, unequal shrinkage gives a warning naming the solution", {
  s <- draws_study()
  expect_warning(w <- nm_wasserstein(s$run, "GRP", data = s$cov, n_perm = 500), "nm_eta_draws_ctl")
  expect_false(w$settings$draws)
  g <- s$cov$GRP                             # estimated ETA, first table of the .phi
  expect_equal(w$tests$W, w1_quantile(s$ebe[g == 1], s$ebe[g == 0]), tolerance = 1e-4)
})

test_that("nm_wasserstein(draws = TRUE): values, messages and plot", {
  s <- draws_study()
  expect_silent(w <- nm_wasserstein(s$run, c("GRP", "STUDY"), data = s$cov, n_perm = 500, draws = TRUE))
  g <- s$cov$GRP
  expect_equal(w$tests$W[1], mean(apply(s$x, 2, function(v) w1_quantile(v[g == 1], v[g == 0]))),
               tolerance = 1e-5)
  expect_gt(w$tests$p_W[1], 0.05)
  expect_equal(w$global$n_groups, 3L)
  expect_true(is.finite(w$global$p_W_global))
  # estimated ETA (first table of the .phi) for the t-test, the shrinkage and R2W
  expect_equal(w$r2w$W_to_zero, mean(abs(s$ebe)), tolerance = 1e-4)
  expect_equal(w$tests$p_t[1], stats::t.test(s$ebe[g == 1], s$ebe[g == 0])$p.value, tolerance = 1e-3)
  expect_gt(w$tests$shrink_1[1], 40)
  expect_equal(nrow(w$data[w$data$covariate == "GRP", ]), 600)
  expect_equal(w$settings$n_draws, 10L)
  expect_output(print(w), "10 draws")
  expect_false(any(grepl("Caution", utils::capture.output(print(w)))))
  expect_s3_class(ggplot2::ggplot_build(plot(w))$plot, "ggplot")
  # order of the covariate data and of the .ets does not matter
  expect_equal(nm_wasserstein(s$run, "GRP", data = s$cov[rev(seq_len(60)), ], n_perm = 500,
                              draws = TRUE)$tests$W, w$tests$W[1])
})

test_that("warning on the draws when the smaller group has the lower shrinkage", {
  s <- draws_study(); g <- s$cov$GRP
  s$cov$RICH <- ifelse(cumsum(g == 0) <= 10 & g == 0, 1, ifelse(g == 1, 0, NA))    # 10 rich, 30 sparse
  s$cov$POOR <- ifelse(cumsum(g == 1) <= 10 & g == 1, 1, ifelse(g == 0, 0, NA))    # 10 sparse, 30 rich
  expect_warning(nm_wasserstein(s$run, "RICH", data = s$cov, n_perm = 200, draws = TRUE), "smaller group")
  expect_no_warning(nm_wasserstein(s$run, "POOR", data = s$cov, n_perm = 200, draws = TRUE))
})

test_that("nm_wasserstein(draws = TRUE) refuses what it cannot test", {
  s <- draws_study()
  expect_error(nm_wasserstein(s$run, c("GRP", "ALB"), data = s$cov, draws = TRUE), "ALB.*quadratic")
  expect_error(nm_wasserstein(s$run, "GRP", data = s$cov, draws = NA), "TRUE or FALSE")
  f <- file.path(s$run, "base_ets.ets"); x <- readLines(f)
  writeLines(x[-length(x)], f)
  expect_error(nm_wasserstein(s$run, "GRP", data = s$cov, draws = TRUE), "Incomplete draws")
  writeLines(sub("SAMPLE", "OTHER", x), f)
  expect_error(nm_wasserstein(s$run, "GRP", data = s$cov, draws = TRUE), "SAMPLE")
  unlink(f)
  expect_error(nm_wasserstein(s$run, "GRP", data = s$cov, draws = TRUE), "nm_eta_draws_ctl")
})

test_that("the draws keep the level of the test when the shrinkage differs", {
  skip_on_cran()
  p <- vapply(1:60, function(i) {
    s <- draws_study(seed = 1000 + i); g <- s$cov$GRP
    c(nmpilot:::.nm_w_perm(s$ebe[g == 1], s$ebe[g == 0], 199, seed = i)$p,
      nmpilot:::.nm_w_draws(s$x, g, 199, seed = i)$p)
  }, numeric(2))
  expect_gt(mean(p[1, ] < 0.05), 0.5)
  expect_lt(mean(p[2, ] < 0.05), 0.15)
})

test_that("nm_eta_draws_ctl adds the two SAEM steps", {
  ex <- system.file("extdata", "example", package = "nmpilot")
  out <- tempfile("o"); dir.create(out)
  p <- nm_eta_draws_ctl(file.path(ex, "run1.reg"), output_dir = out)
  expect_equal(basename(p), "run1_ets.ctl")
  a <- readLines(file.path(ex, "run1.reg", "run1.ctl")); b <- readLines(p)
  est <- grep("^\\$EST", b, value = TRUE)
  expect_length(est, sum(grepl("^\\$EST", a)) + 2L)
  expect_match(est[length(est) - 1L], "METHOD=SAEM INTERACTION NBURN=200 NITER=0 EONLY=1 ISAMPLE=2 MASSRESET=1")
  expect_match(est[length(est)], "NBURN=0 NITER=0 EONLY=1 ISAMPLE=10 MASSRESET=0 ETASAMPLES=1$")
  expect_false(any(grepl("^\\$(TAB|COV)", b)))
  # nothing else changes
  keep <- nmpilot:::.nm_strip_record(nmpilot:::.nm_strip_record(a, "TAB"), "COV")
  expect_equal(setdiff(b, keep), setdiff(b, a))
  expect_true(all(keep %in% b))
  # a path to the .ctl, a prefix, other settings
  f <- file.path(out, "m1.ctl"); file.copy(file.path(ex, "run1.reg", "run1.ctl"), f)
  q <- nm_eta_draws_ctl(f, name = "d1", n_draws = 20, n_burn = 500, seed = 7)
  expect_equal(normalizePath(q), normalizePath(file.path(out, "d1.ctl")))
  expect_true(any(grepl("NBURN=500.*SEED=7", readLines(q))) && any(grepl("ISAMPLE=20 ", readLines(q))))
  expect_equal(readLines(nm_eta_draws_ctl(file.path(out, "m1"))), b)
  expect_error(nm_eta_draws_ctl(f, name = "m1"), "replace the original")
  expect_error(nm_eta_draws_ctl(f, n_draws = 1), "2 or more")
  expect_error(nm_eta_draws_ctl(file.path(out, "none")), "No control stream")
  x <- readLines(f)
  bad <- function(l) { writeLines(l, file.path(out, "bad.ctl")); nm_eta_draws_ctl(file.path(out, "bad.ctl")) }
  expect_error(bad(c(x, "$EST METHOD=IMP NITER=5")), "FOCE or Laplace only")
  expect_error(bad(c(x, "$MIX", "NSPOP=2")), "MIX")
  expect_error(bad(x[!grepl("^\\$EST", x)]), "No \\$ESTIMATION")
})
