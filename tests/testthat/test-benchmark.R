# nm_benchmark(): a fake nmfe (R script) counts the subjects of the data file
# and writes the OFV of the example multiplied by the number of copies.

bench_nmfe <- function(root, ofv = -1224.035, fail_from = Inf) {
  r <- file.path(root, "fake.R")
  writeLines(c(
    "a <- commandArgs(TRUE)",
    "ctl <- readLines(a[1])",
    "f <- sub('^\\\\$DATA\\\\s+(\\\\S+).*$', '\\\\1', grep('^\\\\$DATA', ctl, value = TRUE))",
    "d <- readLines(f)[-1]",
    "n <- length(unique(sub(',.*$', '', d)))",
    "stopifnot(length(d) == 10 * n)",
    sprintf("o <- %s * n / 60", format(ofv, digits = 10)),
    sprintf("if (n >= %s) o <- o + 5", if (is.finite(fail_from)) fail_from else "Inf"),
    "Sys.sleep(0.3)",
    "writeLines(c('0MINIMIZATION SUCCESSFUL',",
    "  ' Elapsed estimation  time in seconds:     1.50',",
    "  ' Elapsed covariance  time in seconds:     0.50',",
    "  sprintf(' #OBJV:********     %.3f       ********', o)), a[2])"), r)
  rs <- file.path(R.home("bin"), "Rscript")
  if (.Platform$OS.type == "windows") {
    f <- file.path(root, "fake.bat")
    writeLines(c("@echo off", sprintf("\"%s\" \"%s\" %%1 %%2",
                                      normalizePath(rs, winslash = "\\", mustWork = FALSE),
                                      normalizePath(r, winslash = "\\"))), f)
  } else {
    f <- file.path(root, "fake.sh")
    writeLines(c("#!/bin/sh", sprintf("\"%s\" \"%s\" \"$1\" \"$2\"", rs, r)), f)
    Sys.chmod(f, "755")
  }
  f
}

test_that("the numbers of runs tried follow the cores", {
  lev <- nmpilot:::.nm_bench_levels
  expect_equal(lev(12L, 6L), c(1L, 4L, 6L, 8L, 12L))
  expect_equal(lev(8L, 4L), c(1L, 4L, 6L, 8L))
  expect_equal(lev(20L, 14L), c(1L, 4L, 6L, 8L, 12L, 14L, 16L, 20L))
  expect_equal(lev(2L, 2L), 1:2)
  expect_equal(lev(1L, 1L), 1L)
})

test_that("subjects are repeated with new IDs and unchanged records", {
  x <- c("#ID,TIME,DV", "1,0,.", "1,1,5", "2,0,.", "2,1,4", "")
  y <- nmpilot:::.nm_bench_data(x, 3)
  expect_equal(y[1:5], x[1:5])
  expect_equal(y[6:9], c("3,0,.", "3,1,5", "4,0,.", "4,1,4"))
  expect_equal(length(y), 13L)
})

test_that("the smallest number of runs within 5 % of the best is recommended", {
  rec <- nmpilot:::.nm_bench_recommend
  t <- data.frame(n_cores = c(1, 6, 12), runs_per_hour = c(100, 500, 520), ok = TRUE)
  expect_equal(rec(t), 6)
  t$runs_per_hour[3] <- 600
  expect_equal(rec(t), 12)
  t$ok[3] <- FALSE
  expect_equal(rec(t), 6)
  t$ok <- FALSE
  expect_true(is.na(rec(t)))
})

test_that("nm_benchmark checks the OFV, times the runs and writes the file", {
  skip_on_cran()
  root <- tempfile("bench dir"); dir.create(root)
  f <- file.path(root, "bench.csv")
  b <- suppressWarnings(nm_benchmark(bench_nmfe(root), n_cores = c(2, 1), reps = 2,
                                     copies = 3, work_dir = root, output_file = f,
                                     verbose = FALSE))
  expect_s3_class(b, "nm_benchmark")
  expect_true(b$check$ok)
  expect_equal(b$check$ofv, -1224.035)
  expect_equal(b$timings$n_cores, 1:2)
  expect_equal(b$timings$n_runs, c(2L, 4L))
  expect_true(all(b$timings$ok))
  expect_equal(b$timings$nonmem_s, c(2, 2))
  expect_true(all(b$timings$wall_s > 0.3))
  expect_true(b$n_recommended %in% 1:2)
  # run folders removed, results written
  expect_true(is.na(b$work_dir))
  expect_length(list.files(root, "^nm_benchmark_"), 0L)
  expect_equal(nrow(utils::read.csv(f)), 2L)
  expect_output(print(b), "Recommended: n_cores")
  expect_error(nm_benchmark(bench_nmfe(root), output_file = f), "already exists")
})

test_that("a wrong OFV stops the test before the timings and keeps the folders", {
  skip_on_cran()
  root <- tempfile("bench"); dir.create(root)
  b <- nm_benchmark(bench_nmfe(root, ofv = -1200), n_cores = 1, work_dir = root,
                    verbose = FALSE)
  expect_false(b$check$ok)
  expect_null(b$timings)
  expect_true(is.na(b$n_recommended))
  expect_true(dir.exists(b$work_dir))
  expect_output(print(b), "NOT OK")
})

test_that("a timed run with another OFV is reported as failed", {
  skip_on_cran()
  root <- tempfile("bench"); dir.create(root)
  b <- nm_benchmark(bench_nmfe(root, fail_from = 120), n_cores = 1, reps = 1, copies = 2,
                    work_dir = root, verbose = FALSE)
  expect_true(b$check$ok)
  expect_equal(b$timings$n_failed, 1L)
  expect_true(is.na(b$n_recommended))
  expect_true(dir.exists(b$work_dir))
  expect_output(print(b), "No recommendation")
})

test_that("arguments are checked", {
  root <- tempfile("bench"); dir.create(root)
  nm <- file.path(root, "nmfe"); writeLines("", nm)
  expect_error(nm_benchmark(), "nmfe_path")
  expect_error(nm_benchmark(file.path(root, "none.bat")), "not found")
  expect_error(nm_benchmark(nm, n_cores = 0), "n_cores")
  expect_error(nm_benchmark(nm, n_cores = c(1, NA)), "n_cores")
  expect_error(nm_benchmark(nm, reps = 1.5), "reps")
  expect_error(nm_benchmark(nm, copies = 0), "copies")
  expect_error(nm_benchmark(nm, work_dir = file.path(root, "none")), "Folder not found")
})
