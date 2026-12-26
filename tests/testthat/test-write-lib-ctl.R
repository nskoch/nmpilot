# Tests of nm_write_lib_ctl(): estimation or simulation control streams for
# the structures of nm_sim_library()

lib_dir <- function() {
  d <- tempfile("libctl"); dir.create(d)
  nm_sim_library(d, verbose = FALSE)
  d
}

test_that("every structure gives an estimation control stream without static error", {
  d <- lib_dir(); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  cd <- utils::read.csv(file.path(d, "catalogue_models.csv"), stringsAsFactors = FALSE)
  expect_equal(nrow(cd), 109L)
  for (i in seq_len(nrow(cd))) {
    x <- nm_write_lib_ctl(cd$run[i], data = file.path(d, cd$dataset[i]), verbose = FALSE)
    expect_s3_class(x, "nm_ctl")
    expect_true("$ESTIMATION METHOD=COND INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT" %in% x,
                info = cd$run[i])
    expect_true("$COVARIANCE PRINT=E MATRIX=S" %in% x, info = cd$run[i])
    expect_false(any(grepl("SIMULATION|IREP", x)), info = cd$run[i])
    expect_false(any(nm_ctl_check(x)$level == "ERROR"), info = cd$run[i])
  }
})

test_that("simulation mode keeps the model code and $INPUT of the library", {
  d <- lib_dir(); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  cd <- utils::read.csv(file.path(d, "catalogue_models.csv"), stringsAsFactors = FALSE)
  w_line <- "^  (IF \\(W|IRES|IWRES)|^    W = |^  W     ="
  for (i in seq_len(nrow(cd))) {
    r <- cd$run[i]
    s <- unclass(nm_write_lib_ctl(r, data = file.path(d, cd$dataset[i]), simulate = TRUE,
                                  nsub = 100, sim_seed = 20261212, verbose = FALSE))
    ref <- readLines(file.path(d, paste0(r, ".ctl")))
    blk <- function(z) z[grep("^\\$SUBROUTINES", z):(grep("^\\$SIMULATION", z) - 1L)]
    s1 <- blk(s); s1 <- s1[!grepl(w_line, s1)]
    if (grepl("metab", r)) s1 <- s1[-(which(s1 == "  IF (DVID.EQ.2) THEN")[1] + 0:2)]
    expect_identical(s1, blk(ref), info = r)
    expect_identical(grep("^\\$INPUT", s, value = TRUE), grep("^\\$INPUT", ref, value = TRUE), info = r)
    expect_true("$SIMULATION (20261212) ONLYSIM SUBPROBLEMS=100" %in% s, info = r)
  }
})

test_that("initial values, IIV, residual error, method and tables follow the arguments", {
  d <- lib_dir(); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  x <- nm_write_lib_ctl("po_mixed_1cpt", data = file.path(d, "sim_split.csv"),
                        theta_init = c(FR = 0.4, KA = 2), omega = c(CL = 0.2),
                        error = "proportional", method = "FOCE", npde = FALSE, verbose = FALSE)
  expect_true(all(c("$THETA (0, 0.4, 1)   ; FR (fraction)", "$THETA (0, 2)   ; KA (1/h)",
                    "$OMEGA 0.2       ; IIV CL", "$OMEGA 0.09       ; IIV V1",
                    "$SIGMA 0 FIX     ; additive error (absent)",
                    "$ESTIMATION METHOD=COND MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT") %in% x))
  expect_true("$INPUT ID TIME AMT RATE DV MDV EVID CMT DOSE" %in% x)
  expect_false(any(grepl("NPDE", x)))
  expect_true(any(grepl("^\\$TABLE ID CL V1 KA DZO FR ETA1 ETA2 ETA3 ETA4 ETA5 FIRSTONLY", x)))
  y <- nm_write_lib_ctl("po_ka_1cpt", data = file.path(d, "sim.csv"), error = "additive",
                        method = "SAEM", verbose = FALSE)
  expect_true("$SIGMA 0 FIX     ; proportional error (absent)" %in% y)
  expect_false(any(grepl("COVARIANCE", y)))
  expect_true("$INPUT ID TIME AMT RD1=DROP RIV=DROP DV MDV EVID CMT DOSE" %in% y)
  # rate column given explicitly, $DATA name
  z <- nm_write_lib_ctl("po_d1_1cpt", data = file.path(d, "sim.csv"), rate = "RD1",
                        data_name = "../data/sim.csv", verbose = FALSE)
  expect_true(all(c("$INPUT ID TIME AMT RATE RIV=DROP DV MDV EVID CMT DOSE",
                    "$DATA ../data/sim.csv IGNORE=@") %in% z))
  # file writing
  f <- file.path(d, "est.ctl")
  nm_write_lib_ctl("iv_tmdd_2cpt", f, data = file.path(d, "sim_lib.csv"), verbose = FALSE)
  expect_true(file.exists(f))
  expect_error(nm_write_lib_ctl("iv_tmdd_2cpt", f, data = file.path(d, "sim_lib.csv")), "already exists")
})

test_that("needed columns and wrong arguments are reported", {
  cols <- c("ID", "TIME", "AMT", "DV", "MDV", "EVID")
  expect_error(nm_write_lib_ctl("po_savic_2", data = cols), "Did you mean")
  expect_error(nm_write_lib_ctl("po_ka_metab_1cpt", data = cols), "DVID")
  expect_error(nm_write_lib_ctl("po_dualka_1cpt", data = cols), "CMT")
  expect_error(nm_write_lib_ctl("po_weibull_1cpt", data = cols), "DOSE")
  expect_error(nm_write_lib_ctl("po_d1_1cpt", data = cols), "rate column")
  expect_error(nm_write_lib_ctl("po_ka_1cpt", data = c("ID", "TIME", "AMT", "DV")), "EVID or MDV")
  expect_error(nm_write_lib_ctl("po_ka_1cpt", data = cols, rate = "RATE"), "do not give `rate`")
  expect_error(nm_write_lib_ctl("po_ka_1cpt", data = cols, theta_init = c(XX = 1)), "not in po_ka_1cpt")
  expect_error(nm_write_lib_ctl("po_mixed_1cpt", data = c(cols, "CMT", "RATE"),
                                theta_init = c(FR = 1.5)), "below 1")
  expect_error(nm_write_lib_ctl("po_ka_1cpt", data = cols, sigma = c(prop = 0, add = 0.1)), "positive")
  expect_error(nm_write_lib_ctl("po_ka_1cpt"), "`data`")
  x <- nm_write_lib_ctl("po_ka_1cpt", data = c("#ID", cols[-1], "NAME"), drop = "NAME",
                        verbose = FALSE)
  expect_true(all(c("$INPUT ID TIME AMT DV MDV EVID NAME=DROP", "$DATA data.csv IGNORE=#") %in% x))
})

test_that("theta_fix fixes a THETA at its initial value", {
  cols <- c("ID", "TIME", "AMT", "RIV", "DV", "MDV", "EVID", "CMT", "DVID", "DOSE")
  x <- nm_write_lib_ctl("iv_metab_1cpt", data = cols, theta_fix = "FM", verbose = FALSE)
  expect_true("$THETA 0.5 FIX   ; FM (fraction)" %in% x)
  expect_true("$THETA (0, 30)   ; VM (L)" %in% x)
  expect_false(any(nm_ctl_check(x)$level == "ERROR"))
  y <- nm_write_lib_ctl("iv_metab_1cpt", data = cols, theta_fix = "FM",
                        theta_init = c(FM = 0.3), verbose = FALSE)
  expect_true("$THETA 0.3 FIX   ; FM (fraction)" %in% y)
  expect_error(nm_write_lib_ctl("iv_metab_1cpt", data = cols, theta_fix = "XX"), "not in iv_metab_1cpt")
  expect_message(z <- nm_write_lib_ctl("iv_metab_1cpt", data = cols, theta_fix = "FM",
                                       simulate = TRUE, verbose = FALSE), "no effect")
  expect_false(any(grepl("FIX", z)))
})

test_that("iiv, tol and SAEM_IMP are written as documented", {
  cols <- c("ID", "TIME", "AMT", "RD1", "RIV", "RK0", "DV", "MDV", "EVID", "CMT", "DOSE")
  x <- nm_write_lib_ctl("po_ehc_2cpt", data = cols, iiv = c("CL", "V1", "KA"),
                        method = "SAEM_IMP", tol = 12, verbose = FALSE)
  expect_true("$SUBROUTINES ADVAN13 TOL=12" %in% x)
  expect_true("$OMEGA 0.09       ; IIV CL" %in% x)
  expect_true("$OMEGA 0 FIX       ; IIV KEMP (none)" %in% x)
  expect_equal(sum(grepl("^\\$OMEGA 0 FIX", x)), 4L)
  est <- grep("^\\$ESTIMATION", x, value = TRUE)
  expect_length(est, 2L)
  expect_match(est[1], "METHOD=SAEM")
  expect_match(est[2], "METHOD=IMP .*EONLY=1")
  expect_false(any(grepl("^\\$COVARIANCE", x)))
  expect_false(any(nm_ctl_check(x)$level == "ERROR"))
  # defaults unchanged
  y <- nm_write_lib_ctl("po_ehc_2cpt", data = cols, verbose = FALSE)
  expect_true("$SUBROUTINES ADVAN13 TOL=9" %in% y)
  expect_false(any(grepl("^\\$OMEGA 0 FIX", y)))
  expect_error(nm_write_lib_ctl("po_ehc_2cpt", data = cols, iiv = "XX"), "not in po_ehc_2cpt")
  expect_error(nm_write_lib_ctl("po_ehc_2cpt", data = cols, tol = 30), "from 1 to 15")
  expect_error(nm_write_lib_ctl("po_ehc_2cpt", data = cols, iiv = NA_character_), "character")
})
