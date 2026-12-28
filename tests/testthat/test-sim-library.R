# Tests of nm_sim_library() and of the simulate / lag options of nm_write_ctl()

test_that("the library describes 109 models with a complete catalogue", {
  lib <- nm_sim_library()
  cd <- lib$catalogue
  expect_s3_class(lib, "nm_sim_library")
  expect_equal(nrow(cd), 109L)
  expect_false(anyDuplicated(cd$run) > 0)
  expect_equal(as.vector(table(cd$point)), c(24L, 12L, 12L, 61L))
  expect_true(all(c("run", "family", "n_cpt", "dataset", "parameters", "plot_group", "table")
                  %in% names(cd)))
  expect_true(max(table(cd$plot_group)) <= 5L)
  expect_setequal(unique(cd$dataset),
                  c("sim.csv", "sim_lib.csv", "sim_split.csv", "sim_metab.csv", "sim_ivpo.csv"))
})

test_that("written control streams are consistent and pass the static checks", {
  d <- tempfile("simlib"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  lib <- nm_sim_library(d, verbose = FALSE)
  ctl <- file.path(d, paste0(lib$catalogue$run, ".ctl"))
  expect_true(all(file.exists(ctl)))
  expect_true(all(file.exists(file.path(d, unique(lib$catalogue$dataset)))))
  expect_true(file.exists(file.path(d, "catalogue_models.csv")))
  for (f in ctl) {
    x <- readLines(f)
    expect_true(any(grepl("^\\$SIMULATION \\(20261212\\) ONLYSIM SUBPROBLEMS=100$", x)), info = f)
    expect_equal(sum(grepl("^\\$THETA", x)), sum(grepl("^\\$OMEGA", x)), info = f)
    ch <- nm_ctl_check(f)
    expect_false(any(ch$level == "ERROR"), info = f)
  }
  # an RATE item with KA is expected in the IV + oral design only
  warn <- vapply(ctl, function(f) any(nm_ctl_check(f)$level == "WARNING"), logical(1))
  expect_setequal(basename(ctl[warn]), paste0("ivpo_", 1:3, "cpt.ctl"))
})

test_that("reference control streams are reproduced exactly", {
  d <- tempfile("simlib"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  nm_sim_library(d, models = c("po_ka_2cpt", "po_savic_2cpt", "iv_tmdd_2cpt"), verbose = FALSE)
  x <- readLines(file.path(d, "po_ka_2cpt.ctl"))
  expect_equal(x[c(1, 4, 5, 6)],
               c("$PROBLEM PO first-order absorption (KA), 2-cpt, linear elimination",
                 "$INPUT ID TIME AMT RD1=DROP RIV=DROP DV MDV EVID CMT DOSE",
                 "$DATA sim.csv IGNORE=@", "$SUBROUTINES ADVAN13 TOL=9"))
  expect_true("  DADT(2) = KA*A(1) - CL*CP - Q2/V1*A(2) + Q2/V2*A(3)" %in% x)
  expect_true("$THETA (0, 30)   ; Q2 (L/h)" %in% x)
  s <- readLines(file.path(d, "po_savic_2cpt.ctl"))
  expect_true("  F1     = 0      ; dose enters through the transit input function" %in% s)
  t <- readLines(file.path(d, "iv_tmdd_2cpt.ctl"))
  expect_true("  A_0(3) = RBASE   ; total target at baseline (mg/L)" %in% t)
  expect_false(any(grepl("\\bR0\\b", t)))   # R0 is a reserved NONMEM name
  # dataset: 40 subjects, 22 records each
  dat <- utils::read.csv(file.path(d, "sim.csv"))
  expect_equal(nrow(dat), 40L * 21L)
  expect_equal(sort(unique(dat$DOSE)), c(10, 100, 250, 500))
})

test_that("selection, parameters, rewriting and overwrite behave as documented", {
  d <- tempfile("simlib"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  lib <- nm_sim_library(d, models = c("Savic transit", "iv_bolus_2cpt"), params = c(MTT = 2),
                        verbose = FALSE)
  expect_setequal(lib$catalogue$run, c(paste0("po_savic_", 1:3, "cpt"), "iv_bolus_2cpt"))
  expect_true("$THETA (0, 2)   ; MTT (h)" %in% readLines(file.path(d, "po_savic_1cpt.ctl")))
  expect_true(all(lib$files == "written"))
  again <- nm_sim_library(d, models = c("Savic transit", "iv_bolus_2cpt"), params = c(MTT = 2),
                          verbose = FALSE)
  expect_true(all(again$files == "identical"))
  expect_error(nm_sim_library(d, models = "Savic transit", verbose = FALSE), "different content")
  ok <- nm_sim_library(d, models = "Savic transit", overwrite = TRUE, verbose = FALSE)
  expect_true(all(ok$files[grepl("savic", names(ok$files))] == "written"))
  # catalogue keeps the other models of the folder
  expect_true("iv_bolus_2cpt" %in% utils::read.csv(file.path(d, "catalogue_models.csv"))$run)
  expect_error(nm_sim_library(models = "nothing"), "unknown run or family")
  expect_error(nm_sim_library(params = c(XX = 1)), "unknown parameter")
  expect_error(nm_sim_library(params = c(FR = 1.2)), "below 1")
  expect_error(nm_sim_library(times = c(0, 200)), "below 168")
  expect_error(nm_sim_library(d, run = TRUE, models = "iv_bolus_2cpt", verbose = FALSE),
               "nmfe_path")
})

test_that("summary() and plot() read the simulation tables", {
  d <- tempfile("simlib"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  lib <- nm_sim_library(d, models = c("KA", "po_ka_metab_1cpt"), verbose = FALSE)
  fake_tab <- function(run, dvid = FALSE) {
    dir.create(file.path(d, paste0(run, ".reg")))
    g <- expand.grid(REP = 1:2, ID = 1:2, TIME = c(0, 1, 2, 4))
    g$DOSE <- ifelse(g$ID == 1, 10, 100); g$EVID <- 0; g$MDV <- 0
    if (dvid) g <- rbind(transform(g, DVID = 1), transform(g, DVID = 2))
    g$IPRED <- g$DOSE / 20 * exp(-0.1 * g$TIME) * (g$TIME > 0)
    g$DV <- g$IPRED
    con <- file.path(d, paste0(run, ".reg"), paste0(run, ".tab"))
    writeLines(c("TABLE NO.     1", paste(names(g), collapse = " "),
                 apply(g, 1, function(r) paste(format(r, scientific = TRUE), collapse = " "))), con)
  }
  for (r in paste0("po_ka_", 1:3, "cpt")) fake_tab(r)
  fake_tab("po_ka_metab_1cpt", dvid = TRUE)
  m <- summary(lib)
  expect_true(all(c("run", "DOSE", "TIME", "mean_dv", "n", "tad", "graph", "series") %in% names(m)))
  expect_equal(unique(m$n), 2L)   # 2 replicates x 1 subject per dose
  expect_setequal(unique(m$graph), c("PO | KA", "PO | parent-metabolite | parent",
                                     "PO | parent-metabolite | metabolite"))
  p <- plot(lib, group = "PO | KA", type = "log")
  expect_s3_class(p, "ggplot")
  all_p <- plot(lib)
  expect_type(all_p, "list")
  expect_length(all_p, 3L)
  expect_error(plot(lib, group = "nope"), "Unknown `group`")
  # reloading the library of the folder without writing
  lib2 <- nm_sim_library(d, write = FALSE)
  expect_equal(nrow(lib2$catalogue), 4L)
  expect_output(print(lib2), "Simulation tables present: 4 of 4")
})

test_that("nm_write_ctl() writes a lag time and a simulation control stream", {
  x <- nm_write_ctl(lag = TRUE, error = "combined", simulate = TRUE, nsub = 50,
                    sim_seed = 99, verbose = FALSE)
  expect_true("ALAG1 = ALAG   ; absorption lag time (dose compartment)" %in% x)
  expect_true("  (0, 0.5)  ; ALAG" %in% x)
  expect_true("$SIMULATION (99) ONLYSIM SUBPROBLEMS=50" %in% x)
  expect_true("  REP   = IREP" %in% x)
  expect_false(any(grepl("^\\$ESTIMATION|^\\$COVARIANCE|NPDE|CWRES", x)))
  expect_true(any(grepl("^\\$TABLE REP ID TIME .* PRED IPRED .*FILE=simtab$", x)))
  expect_false(any(nm_ctl_check(x)$level == "ERROR"))
  # zero-order input with a lag time (ODE)
  z <- nm_write_ctl(absorption = "zero-order-d1", lag = TRUE, cpts = 2, dynamics = "ode",
                    verbose = FALSE)
  expect_true(all(c("D1 = DUR   ; modelled zero-order duration (DUR = THETA)",
                    "ALAG1 = ALAG   ; absorption lag time (dose compartment)") %in% z))
  # unchanged without the new arguments
  y <- nm_write_ctl(verbose = FALSE)
  expect_false(any(grepl("ALAG|SIMULATION|REP", y)))
  expect_true(any(grepl("^\\$ESTIMATION", y)))
  expect_error(nm_write_ctl(route = "IV", lag = TRUE), "lag = TRUE")
  expect_error(nm_write_ctl(absorption = "transit", lag = TRUE), "lag = TRUE")
  expect_error(nm_write_ctl(simulate = TRUE, nsub = 0), "nsub")
  expect_error(nm_write_ctl(lag = NA), "lag")
})

test_that("repeated doses are written in time order and refused where not supported", {
  d <- tempfile("simlib_md")
  on.exit(unlink(d, recursive = TRUE))
  lib <- nm_sim_library(d, models = c("po_tr1_mm_3cpt", "po_ka_metab_1cpt", "po_mixed_1cpt"),
                        doses = c(25, 125), n_per_dose = 1L, times = c(0, 1, 24, 48, 200),
                        n_doses = 3L, ii = 24, verbose = FALSE)
  expect_equal(lib$settings$n_doses, 3L)
  x <- read.csv(file.path(d, "sim_lib.csv"))
  s1 <- x[x$ID == 1, ]
  expect_equal(s1$TIME, c(0, 0, 1, 24, 24, 48, 48, 200))
  expect_equal(s1$EVID, c(0, 1, 0, 0, 1, 0, 1, 0))          # trough before each dose
  expect_equal(sum(x$EVID == 1), 6L)
  m <- read.csv(file.path(d, "sim_metab.csv"))
  expect_equal(sum(m$EVID == 1), 6L)
  expect_equal(nrow(m), 2L * (2L * 5L + 3L))
  sp <- read.csv(file.path(d, "sim_split.csv"))
  expect_equal(sum(sp$EVID == 1), 2L * 3L * 2L)             # two records per dose
  expect_error(nm_sim_library(models = "po_savic_1cpt", n_doses = 2L), "single dose")
  expect_error(nm_sim_library(n_doses = 2L), "po_ehc_1cpt")
  expect_error(nm_sim_library(n_doses = 0L), "n_doses")
  expect_error(nm_sim_library(n_doses = 2L, ii = -1, models = "po_ka_1cpt"), "ii")
  expect_error(nm_sim_library(times = c(0, 200)), "168 h")
  expect_silent(nm_sim_library(models = "po_ka_1cpt", times = c(0, 200), n_doses = 2L))
})

test_that("gallbladder emptying is switched in $PK with MPAST, not by T in $DES", {
  lib <- nm_sim_library(models = "po_ehc_2cpt", verbose = FALSE)
  d <- tempfile("simlib_ehc"); on.exit(unlink(d, recursive = TRUE))
  nm_sim_library(d, models = "po_ehc_2cpt", verbose = FALSE)
  x <- readLines(file.path(d, "po_ehc_2cpt.ctl"))
  pk <- x[seq(grep("^\\$PK", x), grep("^\\$DES", x) - 1L)]
  des <- x[seq(grep("^\\$DES", x), grep("^\\$ERROR", x) - 1L)]
  expect_true(any(grepl("MPAST\\(1\\)\\.EQ\\.1\\.AND\\.MPAST\\(2\\)\\.EQ\\.0", pk)))
  expect_true(any(grepl("MTIME\\(4\\) = 10.5", pk)))
  expect_false(any(grepl("T\\.GE\\.|GBE = KEMP", des)))
  expect_false(any(nm_ctl_check(x)$level == "ERROR"))
})
