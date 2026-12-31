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
