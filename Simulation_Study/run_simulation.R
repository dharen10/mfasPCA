# Simulation study for multivariate functional areal spatial PCA.
# Open Simulation.Rproj in RStudio, edit the settings below and source this file.

# Simulation settings

# Short demonstration run (default)
# Reduce the number of replicates or configurations if computation
# is too time-consuming.

n_sim     <- 2L
n_perm    <- 99L
scenarios <- "B"
weights   <- c(3L, 8L)
sizes     <- "large"

# Manuscript simulation settings
# Comment out the settings above and uncomment the following lines
# to run the study using the manuscript settings.
# This may require substantial computation time.

# n_sim     <- 100L
# n_perm    <- 1999L
# scenarios <- c("A", "B", "C")
# weights   <- c(3L, 8L)
# sizes     <- c("large", "small")


# Common simulation parameters

alpha <-  0.05
seed  <-  20261025L
rhoG  <-  0.8
rhoL  <- -0.8

# Scenarios:
# A: Interior signals
# B: Boundary signals
# C: Boundary signals with a common mean
# D: Abrupt-switch signals
# E: Spatial spillover

# Spatial weights:
# 3: Radial distance
# 8: Shared boundary

# Spatial designs:
# "large": 94 regions and 101 grid points
# "small": 16 regions and 17 grid points
# Select both designs for all supplementary simulation tables.

# Reduced permutation counts are intended for demonstration
# and execution testing, not for reproducing the inferential
# evidence reported in the manuscript.


# Local parallelisation
# Reserve two physical cores where possible and limit the
# default to four workers to reduce memory usage.

n_cores <- parallel::detectCores(logical = FALSE)
if (is.na(n_cores) || n_cores < 1) n_cores <- 1L

n_workers <- min(4L, max(1L, n_cores - 2L))

# For sequential execution or computers with limited memory:
# n_workers <- 1L

# Load the scientific functions in their own environment.
load_simulation_functions <- function(root) {
  m <- new.env(parent = asNamespace("stats"))
  for (file in c("Spatial_Weights.R", "Simulation_Design_and_Fitting.R",
                 "Permutation_Tests.R", "Evaluation.R")) {
    sys.source(file.path(root, file), envir = m)
  }
  m
}

# Use one numerical-library thread per worker, where supported.
initialise_worker <- function(root, libpaths) {
  .libPaths(libpaths)
  for (p in c("mgcv", "funData", "fda")) {
    if (!requireNamespace(p, quietly = TRUE)) stop("Install package: ", p)
  }
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    RhpcBLASctl::blas_set_num_threads(1L)
    RhpcBLASctl::omp_set_num_threads(1L)
  }
  m <- load_simulation_functions(root)
  assign("simulation_modules", m, envir = .GlobalEnv)
  assign("simulation_helper", m$e4f_helper(file.path(root, "Functions.R")),
         envir = .GlobalEnv)
  invisible(NULL)
}


# Simulate and analyse one dataset. The same curves are used for all five fits.
run_replicate <- function(task, design, settings,
                          m = get("simulation_modules", envir = .GlobalEnv),
                          helper = get("simulation_helper", envir = .GlobalEnv)) {
  started <- proc.time()[[3L]]
  warnings <- character()
  stage <- "Data generation"
  record <- list(identity = task$identity, rng = list(data = task$seed), methods = list())

  result <- tryCatch(withCallingHandlers({
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    assign(".Random.seed", task$seed, envir = .GlobalEnv)
    dat <- m$e4f_generate(design, task$identity$scenario,
                         settings$rhoG, settings$rhoL)
    record$t <- dat$t
    record$factors <- list(ZG = dat$ZG, ZL = dat$ZL)
    record$example <- dat$Y[[1L]][seq_len(min(10L, design$n)), , drop = FALSE]

    # Fit the three mfasPCA and two STPCA specifications.
    stage <- "Model fitting"
    fits <- m$e4f_fit_all(dat, design, helper, settings$eta, settings$kmax_bic)

    # Give each method a separate permutation substream. The four permutation
    # procedures within a method use the same regional permutations.
    stream <- task$seed
    for (method in m$e4f_methods()) {
      stage <- method
      stream <- parallel::nextRNGSubStream(stream)
      record$rng[[method]] <- stream
      assign(".Random.seed", stream, envir = .GlobalEnv)
      fit <- fits[[method]]
      per <- m$e4p_run(fit, settings$n_perm, settings$alpha, settings$tail_max)
      mor <- m$e4m_evaluate(fit, dat, design, pair = c(2L, 3L), centre = TRUE)
      ev  <- m$e4e_evaluate(fit, dat, per, mor, settings$eta)

      # Keep the observed spectra, p-values and diagnostic tables. The large
      # permutation arrays are no longer needed after evaluation.
      per$spectra <- per$permutations <- NULL
      per$legacy$omnibus_permuted <- NULL
      per$legacy$sides <- lapply(per$legacy$sides, function(s) {
        s$permuted <- NULL
        s
      })
      per$full$sides <- lapply(per$full$sides, function(s) {
        s$omnibus_permuted <- s$component_permuted <- s$tail_permuted <- NULL
        s
      })
      record$methods[[method]] <- list(values = fit$values, blocks = fit$blocks,
        ksmooth = fit$ksmooth, univariate = fit$univariate,
        evaluation = ev, permutation = per, moran = mor)
    }
    # All five fits share the same record of the preliminary selection criteria.
    record$selection_evidence <- fits[[1L]]$selection
    record$status <- "success"

    # Compare the joint fit with separate variable-wise spatial fits using the
    # same preliminary blocks. Independently check these blocks on the first
    # replicate of each configuration.
    stage <- "Variable-wise fasPCA"
    before <- get(".Random.seed", envir = .GlobalEnv)
    record$extension <- tryCatch(
      m$e4u_run(fits, dat, design, helper, m$e4u_controls(),
                force = task$identity$replicate == 1L),
      error = function(e) list(status = "failed", error = conditionMessage(e)))
    if (!identical(before, get(".Random.seed", envir = .GlobalEnv))) {
      assign(".Random.seed", before, envir = .GlobalEnv)
      record$extension$status <- "failed"
      record$extension$rng_error <- "The variable-wise comparison advanced the random-number state."
    }
    record
  }, warning = function(w) {
    warnings <<- c(warnings, paste(stage, conditionMessage(w), sep = ": "))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    record$status <- "failed"
    record$error <- list(stage = stage, message = conditionMessage(e))
    record
  })
  result$warnings <- warnings
  result$elapsed_seconds <- proc.time()[[3L]] - started
  result
}


# Run the selected configurations and save their replicate-level results.
run_simulation <- function(root, settings, workers) {
  if (getRversion() < "4.1.0") stop("Use R 4.1.0 or later.")
  packages <- c("mgcv", "funData", "fda")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install the required packages: ", paste(missing, collapse = ", "))

  for (name in c("n_sim", "n_perm", "seed")) {
    x <- settings[[name]]
    if (length(x) != 1L || !is.numeric(x) || !is.finite(x) || x < 1 ||
        x > .Machine$integer.max || x != floor(x)) stop("Invalid setting: ", name)
  }
  if (length(settings$alpha) != 1L || !is.finite(settings$alpha) ||
      settings$alpha <= 0 || settings$alpha >= 1) stop("alpha must be between zero and one.")
  if (length(workers) != 1L || !is.numeric(workers) || !is.finite(workers) ||
      workers < 1 || workers > .Machine$integer.max || workers != floor(workers))
    stop("n_workers must be a positive integer.")
  workers <- as.integer(min(workers, settings$n_sim))
  if (length(settings$rhoG) != 1L || length(settings$rhoL) != 1L ||
      !is.finite(settings$rhoG) || !is.finite(settings$rhoL) ||
      settings$rhoG < 0 || settings$rhoG >= 1 || settings$rhoL > 0 || settings$rhoL <= -1)
    stop("Choose 0 <= rhoG < 1 and -1 < rhoL <= 0.")
  if (!length(settings$scenarios) || anyNA(settings$scenarios) ||
      anyDuplicated(settings$scenarios) || any(!settings$scenarios %in% names(settings$scenario_map)))
    stop("Choose distinct scenarios from A, B, C, D and E.")
  if (!length(settings$weights)) stop("Select at least one geographical weight matrix.")

  m <- load_simulation_functions(root)
  helper <- m$e4f_helper(file.path(root, "Functions.R"))
  inputs <- as.list(setNames(file.path(root, "Data", c("weights.rds", "geometry_weights_truth.rds",
                   "W_bnd_94.rds", "W_bnd_16.rds")), c("weights", "geometry", "boundary94", "boundary16")))
  designs <- m$e4w_load_designs(geographical = settings$weights, files = inputs,
               sizes = settings$sizes, small_radial_cutoff_m = 120000,
               keep_geometry = FALSE)
  for (design in designs) m$e4w_check_sar(design,
    data.frame(rhoG = settings$rhoG, rhoL = settings$rhoL))

  # Keep the caller's random-number state and numerical-library settings.
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)

  thread_vars <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                   "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS")
  old_threads <- Sys.getenv(thread_vars, unset = NA_character_)
  do.call(Sys.setenv, as.list(setNames(rep("1", length(thread_vars)), thread_vars)))
  on.exit({
    for (v in thread_vars) {
      if (is.na(old_threads[[v]])) Sys.unsetenv(v)
      else do.call(Sys.setenv, setNames(list(old_threads[[v]]), v))
    }
  }, add = TRUE)
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    old_blas <- RhpcBLASctl::blas_get_num_procs()
    old_omp  <- RhpcBLASctl::omp_get_max_threads()
    RhpcBLASctl::blas_set_num_threads(1L)
    RhpcBLASctl::omp_set_num_threads(1L)
    on.exit({
      if (length(old_blas) == 1L && is.finite(old_blas) && old_blas > 0)
        RhpcBLASctl::blas_set_num_threads(old_blas)
      if (length(old_omp) == 1L && is.finite(old_omp) && old_omp > 0)
        RhpcBLASctl::omp_set_num_threads(old_omp)
    }, add = TRUE)
  } else message("RhpcBLASctl is not installed; numerical-library thread limits are best effort.")

  # Give each design/scenario/replicate its own stream before fitting any model.
  # The fixed catalogue order keeps streams unchanged when selecting fewer
  # scenarios, fewer designs, more replicates or a different number of workers.
  all_cells <- expand.grid(scenario = unname(settings$scenario_map),
                           design_id = m$e4w_catalogue()$id, stringsAsFactors = FALSE)
  all_ids <- paste(all_cells$design_id, all_cells$scenario, sep = "__")
  configurations <- expand.grid(scenario_label = settings$scenarios,
                                 design_id = names(designs), stringsAsFactors = FALSE)
  configurations$scenario <- unname(settings$scenario_map[configurations$scenario_label])
  configurations$config_id <- paste(configurations$design_id, configurations$scenario, sep = "__")
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(settings$seed)
  stream <- get(".Random.seed", envir = .GlobalEnv)
  streams <- matrix(vector("list", length(all_ids) * settings$n_sim), nrow = length(all_ids),
                    dimnames = list(all_ids, NULL))
  for (r in seq_len(settings$n_sim)) {
    for (k in seq_along(all_ids)) {
      streams[[k, r]] <- stream
      stream <- parallel::nextRNGStream(stream)
    }
  }

  outdir <- file.path(root, "Results", paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  if (dir.exists(outdir)) stop("Results folder already exists. Run again with a new start time.")
  if (!dir.create(outdir, recursive = TRUE)) stop("Could not create the results folder.")
  configurations$file <- paste0(configurations$config_id, ".rds")
  saveRDS(list(settings = settings, workers = workers, configurations = configurations,
               designs = designs, session = utils::sessionInfo()), file.path(outdir, "settings.rds"))
  writeLines(capture.output(utils::sessionInfo()), file.path(outdir, "Session_Info.txt"))

  # PSOCK workers support local execution on Windows, macOS and Linux.
  cl <- NULL
  if (workers > 1L) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, "load_simulation_functions", envir = environment(run_simulation))
    parallel::clusterCall(cl, initialise_worker, root, .libPaths())
    saveRDS(parallel::clusterCall(cl, utils::sessionInfo), file.path(outdir, "Worker_Sessions.rds"))
  }

  total <- nrow(configurations) * settings$n_sim
  done <- 0L
  started <- Sys.time()
  message("Running ", total, " datasets with ", workers, " worker(s).")
  bar <- utils::txtProgressBar(min = 0, max = total, style = 3)
  on.exit(close(bar), add = TRUE)

  for (i in seq_len(nrow(configurations))) {
    cfg <- configurations[i, ]
    design <- designs[[cfg$design_id]]
    cat("\nScenario ", cfg$scenario_label, " | ", design$id, " | n = ", design$n,
        ", T = ", design$T, "\n", sep = "")
    tasks <- lapply(seq_len(settings$n_sim), function(r) {
      list(identity = list(task_id = paste0(cfg$config_id, "__", r),
        config_id = cfg$config_id, design_id = design$id, scenario = cfg$scenario,
        scenario_label = cfg$scenario_label, replicate = r,
        rhoG = settings$rhoG, rhoL = settings$rhoL, n = design$n, T = design$T,
        size = design$size), seed = streams[[match(cfg$config_id, all_ids), r]])
    })
    records <- vector("list", settings$n_sim)

    # Update the bar after each replicate in serial mode, or each batch in
    # parallel mode. Only the main process writes results and prints progress.
    for (first in seq.int(1L, settings$n_sim, by = workers)) {
      ix <- seq.int(first, min(first + workers - 1L, settings$n_sim))
      cat("Running replicate(s) ", paste(unique(range(ix)), collapse = "-"),
          " of ", settings$n_sim, "\n", sep = "")
      batch <- if (is.null(cl)) {
        lapply(tasks[ix], run_replicate, design = design, settings = settings, m = m, helper = helper)
      } else {
        parallel::parLapply(cl, tasks[ix], run_replicate, design = design, settings = settings)
      }
      records[ix] <- batch
      done <- done + length(ix)
      utils::setTxtProgressBar(bar, done)
      elapsed <- as.numeric(difftime(Sys.time(), started, units = "mins"))
      cat(sprintf("\n%d/%d datasets processed (%.1f min).\n", done, total, elapsed))
    }
    saveRDS(records, file.path(outdir, cfg$file))
    ok <- vapply(records, function(x) identical(x$status, "success") &&
      identical(x$extension$status, "success"), logical(1))
    cat(sprintf("%d/%d successful in this configuration. Results saved.\n", sum(ok), length(ok)))
    n_warn <- sum(vapply(records, function(x) length(x$warnings) + length(x$extension$warnings), integer(1)))
    if (n_warn > 0L) message(n_warn, " warning(s) recorded in the saved results.")
    if (any(!ok)) {
      for (r in records[!ok]) {
        e <- if (!is.null(r$error)) paste(r$error$stage, r$error$message, sep = ": ") else
          paste(c(r$extension$error, r$extension$rng_error, r$extension$existing_error,
                  r$extension$comparator$error), collapse = "; ")
        message(r$identity$task_id, ": ", e)
      }
      stop("Some replicates failed. Their records and earlier results are saved in ", outdir)
    }
  }
  message("\nSimulation finished. Results: ", outdir)
  invisible(outdir)
}


# The fitting rules and method labels are fixed to those used in the study.
settings <- list(n_sim = n_sim, n_perm = n_perm, alpha = alpha, seed = seed,
                 scenarios = scenarios, weights = weights, sizes = sizes,
                 rhoG = rhoG, rhoL = rhoL, eta = 0.99, kmax_bic = 15L, tail_max = 20L,
                 scenario_map = c(A = "A_interior", B = "B_boundary", C = "D_boundary_mean",
                                  D = "C_switch", E = "E_spillover"))

# Run from the repository folder. The RStudio project sets this directory.
results_dir <- run_simulation(normalizePath(".", mustWork = TRUE), settings, n_workers)
