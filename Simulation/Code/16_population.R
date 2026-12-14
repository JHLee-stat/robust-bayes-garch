# --------------------------- SECTION 3.4, TABLE 6 ----------------------------
# Read moments from a separate long Gaussian path at each true theta.
# The bundled CSVs reproduce the reference values reported in Table 6.
POPULATION_KEPT <- 100000000L
POPULATION_BURN <- 100000L
POPULATION_SEEDS <- c(theta1 = 2026111501L, theta2 = 2026111502L)
POPULATION_REFERENCE_DIR <- file.path(SIMULATION_CODE_DIR, "reference")

# Compile and run the population simulator when requested.
regenerate_population_moments <- function(out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  run_cpp <- function() {
    compiler <- unname(Sys.which(c("g++", "c++")))
    compiler <- compiler[nzchar(compiler)]
    if (!length(compiler)) stop("A C++17 compiler is required to regenerate Table 6 moments.", call. = FALSE)
    exe <- file.path(out_dir, if (.Platform$OS.type == "windows") "population.exe" else "population")
    cpp <- file.path(POPULATION_REFERENCE_DIR, "pci_population_reference.cpp")
    status <- system2(compiler[1L], c("-O3", "-std=c++17", shQuote(cpp), "-o", shQuote(exe)))
    if (status != 0L) stop("Compilation of the population simulator failed.", call. = FALSE)
    for (setting in names(PAPER_THETAS)) {
      prefix <- file.path(out_dir, setting)
      theta <- PAPER_THETAS[[setting]]
      counts <- sprintf("%d", c(POPULATION_KEPT, POPULATION_BURN, POPULATION_KEPT, POPULATION_SEEDS[setting]))
      status <- system2(exe, c(shQuote(prefix), as.character(theta), counts))
      if (status != 0L) stop("Population simulation failed for ", setting, ".", call. = FALSE)
    }
  }
  if (.Platform$OS.type == "windows" && !nzchar(Sys.which("g++")) &&
      requireNamespace("pkgbuild", quietly = TRUE)) {
    pkgbuild::with_build_tools(run_cpp())
  } else {
    run_cpp()
  }
  invisible(out_dir)
}

run_population_coverage <- function(regenerate = FALSE) {
  moments_dir <- POPULATION_REFERENCE_DIR
  if (regenerate) moments_dir <- regenerate_population_moments(file.path(RUN_DIR, "population"))

  # M0 and M1 store the flattened moment matrices at gamma / 2 and gamma.
  read_moments <- function(setting) {
    row <- fread(file.path(moments_dir, paste0(setting, "_blocks.csv")))
    if (nrow(row) != 1L || !isTRUE(row$n == POPULATION_KEPT)) {
      stop("Unexpected population reference size for ", setting, ".", call. = FALSE)
    }
    indices <- as.vector(t(outer(0:2, 0:2, paste0)))
    lapply(0:1, function(k) {
      columns <- paste0("M", k, "_", indices)
      matrix(unlist(row[, ..columns], use.names = FALSE), 3L, byrow = TRUE,
             dimnames = list(PARAMETERS, PARAMETERS))
    })
  }

  values <- lapply(setNames(names(PAPER_THETAS), names(PAPER_THETAS)), function(setting) {
    M <- read_moments(setting)
    c(list(M_gamma_half = M[[1L]], M_gamma = M[[2L]]),
      gaussian_dpd_covariances(M[[1L]], M[[2L]], COVERAGE_GAMMA))
  })
  # Evaluate the limiting coverage of the unadjusted interval using V_P / V_F.
  summary <- rbindlist(lapply(names(values), function(setting) {
    matrices <- values[[setting]]
    Vp <- diag(matrices$V_P)
    Vf <- diag(matrices$V_F)
    sqrt_ratio <- sqrt(Vp / Vf)
    data.table(theta_id = setting, parameter = PARAMETERS, gamma = COVERAGE_GAMMA,
               kept = POPULATION_KEPT, burn_in = POPULATION_BURN, Vp_jj = Vp, Vf_jj = Vf,
               ratio = Vp / Vf, sqrt_ratio = sqrt_ratio,
               coverage = 2 * pnorm(qnorm(0.975) * sqrt_ratio) - 1)
  }))
  saveRDS(values, file.path(RUN_DIR, "population_matrices.rds"))
  fwrite(summary, file.path(CSV_DIR, "population_summary.csv"))
  write_population_table(summary)
  message("Section 3.4: Table 6 from ", if (regenerate) "new" else "saved", " Gaussian path moments.")
  invisible(summary)
}
