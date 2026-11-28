# Summarise one completed simulation run and reproduce the manuscript tables
# and figures. This file reads evaluated results; it does not fit any models.

method_labels <- c(mfasPCA_k15 = "mfasPCA", STPCA_BIC = "STPCA (BIC)",
                   mfasPCA_PVE = "BIC smoothing; 99% retention",
                   mfasPCA_BIC = "BIC smoothing; BIC retention",
                   STPCA_Kfix = "STPCA (fixed)", fasPCA_variablewise = "fasPCA")
primary_methods <- c("mfasPCA_k15", "STPCA_BIC")
tuning_methods <- c("mfasPCA_k15", "mfasPCA_PVE", "mfasPCA_BIC")
accuracy_metrics <- c("R_pos1", "R_neg1", "cosG", "cosL", "winG", "winL",
                      "mvRMSE_paper", "bvRMSE_paper")
metric_labels <- setNames(c("R+(1)", "R-(1)", "C_G", "C_L", "L_G", "L_L",
                            "Multivariate Moran RMSE", "Bivariate Moran RMSE"),
                          accuracy_metrics)
signs <- c("positive", "negative")
budgets <- c(1L, 2L, 3L, 5L)

# Select a single run. Never combine records from different runs automatically.
read_simulation <- function(run_dir = NULL) {
  if (is.null(run_dir) || !nzchar(run_dir)) {
    dirs <- list.dirs("Results", recursive = FALSE, full.names = TRUE)
    dirs <- dirs[grepl("^run_[0-9]{8}_[0-9]{6}$", basename(dirs)) &
                   file.exists(file.path(dirs, "settings.rds"))]
    if (!length(dirs)) stop("No saved simulation run. Source run_simulation.R first.")
    run_dir <- tail(sort(dirs), 1L)
  }
  run_dir <- normalizePath(run_dir, mustWork = TRUE)
  info <- readRDS(file.path(run_dir, "settings.rds"))
  configs <- info$configurations
  if (!nrow(configs) || anyDuplicated(configs$config_id) || anyDuplicated(configs$file))
    stop("Invalid saved configuration list.")
  missing <- configs$file[!file.exists(file.path(run_dir, configs$file))]
  if (length(missing)) stop("Selected run is incomplete: ", paste(missing, collapse = ", "),
                           ". Select a completed run in the report parameters.")
  list(directory = run_dir, info = info)
}

# The reported Monte Carlo uncertainty is based on finite replicate-level
# values. A missing value is not a zero; MCSE is undefined for a single value.
summarise_values <- function(x) {
  N <- length(x); x <- x[is.finite(x)]; n <- length(x)
  q <- if (n) unname(quantile(x, c(.025, .25, .5, .75, .975), type = 7)) else rep(NA_real_, 5)
  c(N = N, n = n, mean = if (n) mean(x) else NA_real_,
    mcse = if (n > 1L) sd(x) / sqrt(n) else NA_real_,
    median = q[3], q025 = q[1], q25 = q[2], q75 = q[4], q975 = q[5],
    min = if (n) min(x) else NA_real_, max = if (n) max(x) else NA_real_)
}
fmt <- function(x, digits = 3L) ifelse(is.finite(x), formatC(x, digits = digits, format = "f"), "NA")
coverage_note <- function(s) if (s["n"] < s["N"]) paste0(" [", s["n"], "/", s["N"], "]") else ""
mean_cell <- function(x, digits = 3L, mcse = FALSE) {
  s <- summarise_values(x)
  paste0(fmt(s["mean"], digits), if (mcse) paste0(" (", fmt(s["mcse"], digits), ")") else "",
         coverage_note(s))
}
median_range <- function(x) {
  s <- summarise_values(x)
  paste0(format(s["median"], trim = TRUE), " [", s["min"], ", ", s["max"], "]", coverage_note(s))
}
count_distribution <- function(x) {
  z <- table(x[is.finite(x)])
  if (!length(z)) return("NA")
  paste0(paste(names(z), as.integer(z), sep = ": ", collapse = "; "),
         coverage_note(summarise_values(x)))
}

# Wilson interval for a Monte Carlo rejection frequency, using the number of
# defined decisions rather than counting unavailable diagnostics as failures.
rejection_summary <- function(x) {
  if (any(!is.na(x) & !x %in% c(0, 1))) stop("Invalid rejection indicators.")
  N <- length(x); x <- x[!is.na(x)]; n <- length(x); a <- sum(x)
  if (!n) return(c(N = N, n = 0, rejections = NA, lower = NA, upper = NA))
  p <- a / n; z <- 1.9599639845
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z / (1 + z^2 / n) * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
  c(N = N, n = n, rejections = a, lower = max(0, centre - half), upper = min(1, centre + half))
}
rejection_cell <- function(x) {
  s <- rejection_summary(x)
  if (!s["n"]) return(paste0("NA (0/", s["N"], " available)"))
  paste0(s["rejections"], "/", s["n"], coverage_note(s))
}
wilson_cell <- function(x) {
  s <- rejection_summary(x)
  if (!s["n"]) return("NA")
  paste(fmt(100 * s[c("lower", "upper")], 1), collapse = "–")
}

# Table S22: conditional randomisation variance of Moran's I for a centred
# vector and fixed zero-diagonal weights (Cliff and Ord, 1981; Supplement S9).
# This is a descriptive diagnostic, not an additional permutation test.
factor_association <- function(z, W) {
  n <- length(z)
  if (n <= 3L || !identical(dim(W), c(n, n)) || any(!is.finite(W)) ||
      any(!is.finite(z)) || any(diag(W) != 0) ||
      max(abs(W - t(W))) > 1e-10 || abs(sum(W) - 1) > 1e-10)
    stop("Invalid inputs for the generating-factor diagnostic.")
  z <- z - mean(z); Q <- sum(z^2)
  if (Q <= 0 || !is.finite(Q)) return(c(I_sym = NA_real_, D_L = NA_real_))
  S0 <- sum(W); S1 <- sum((W + t(W))^2) / 2
  S2 <- sum((rowSums(W) + colSums(W))^2)
  b2 <- n * sum(z^4) / Q^2
  I <- n * sum(z * as.numeric(W %*% z)) / (S0 * Q)
  E <- -1 / (n - 1)
  E2 <- (n * ((n^2 - 3*n + 3) * S1 - n * S2 + 3*S0^2) -
         b2 * ((n^2 - n) * S1 - 2*n * S2 + 6*S0^2)) /
    ((n - 1) * (n - 2) * (n - 3) * S0^2)
  variance <- E2 - E^2
  # A negative variance beyond floating-point error indicates invalid inputs.
  tol <- 100 * .Machine$double.eps * max(1, abs(E2))
  if (variance < -tol) stop("Negative conditional Moran variance.")
  c(I_sym = I, D_L = if (variance > tol) (E - I) / sqrt(variance) else NA_real_)
}

# Read and check each configuration before using it. A partially completed or
# failed run is not silently reported as a smaller successful experiment.
read_configuration <- function(run, i) {
  cfg <- run$info$configurations[i, , drop = FALSE]
  d <- run$info$designs[[cfg$design_id]]
  s <- run$info$settings
  records <- readRDS(file.path(run$directory, cfg$file))
  if (length(records) != s$n_sim) stop("Unexpected replicate count: ", cfg$config_id)
  for (j in seq_along(records)) {
    r <- records[[j]]; id <- r$identity
    if (!identical(r$status, "success") || !identical(r$extension$status, "success"))
      stop("Failed replicate in ", cfg$config_id, ": ", j)
    if (!identical(id$config_id, cfg$config_id) || !identical(id$design_id, cfg$design_id) ||
        !identical(id$scenario, cfg$scenario) || !identical(id$scenario_label, cfg$scenario_label) ||
        id$replicate != j || id$n != d$n || id$T != d$T || id$size != d$size ||
        id$rhoG != s$rhoG || id$rhoL != s$rhoL ||
        !setequal(names(r$methods), setdiff(names(method_labels), "fasPCA_variablewise")))
      stop("Inconsistent replicate identity or methods: ", cfg$config_id, ": ", j)
    for (f in r$methods) {
      if (f$permutation$B != s$n_perm || f$permutation$alpha != s$alpha ||
          !all(accuracy_metrics %in% names(f$evaluation$metrics)) ||
          !identical(f$moran$t, r$t) || length(r$t) != d$T)
        stop("Inconsistent saved method settings or grid.")
      if (!length(f$values) || !all(is.finite(f$values))) stop("Missing or non-finite fitted spectrum.")
      # The saved leading-score evaluations assume decreasing algebraic order.
      # Do not silently relabel already evaluated scores if that order fails.
      if (any(diff(f$values) > 0)) stop("Unexpected eigenvalue order in saved fit.")
    }
  }
  list(records = records, design = d, cfg = cfg)
}

# Extract the original evaluated quantities, retaining the same replicate order
# for every method and contrast. Leading-component measures are undefined when
# that sign is absent. Equal-budget projection recovery has its own zero-span
# convention and is read separately from the matched fasPCA evaluation.
extract_configuration <- function(cell) {
  r <- cell$records; d <- cell$design; cfg <- cell$cfg
  N <- length(r)
  weight <- sub("_.*$", "", d$id)
  id <- data.frame(Design = paste0(d$n, ", ", d$T), Weight = weight,
                   Scenario = cfg$scenario_label, stringsAsFactors = FALSE)
  metric <- function(m, key) vapply(r, function(a) {
    f <- a$methods[[m]]
    if ((key %in% c("R_pos1", "cosG", "winG") && !any(f$values > 0)) ||
        (key %in% c("R_neg1", "cosL", "winL") && !any(f$values < 0))) return(NA_real_)
    unname(f$evaluation$metrics[[key]])
  }, 0.0)
  block <- function(m, j) vapply(r, function(a) as.numeric(a$methods[[m]]$blocks[j]), 0.0)
  select_row <- function(tab, take, field) {
    if (sum(take) != 1L || !field %in% names(tab)) stop("Expected one saved evaluation row.")
    as.numeric(tab[[field]][take])
  }
  recovery <- function(m, sg, k, field = "recovery") vapply(r, function(a) {
    tab <- a$extension$common_recovery
    select_row(tab, tab$method == m & tab$rule == "total_budget" & tab$sign == sg & tab$budget == k, field)
  }, 0.0)
  separate <- function(sg, field = "recovery") vapply(r, function(a) {
    tab <- a$extension$comparator$natural
    select_row(tab, tab$sign == sg, field)
  }, 0.0)
  individual <- function(sg, j) vapply(r, function(a) {
    tab <- a$extension$comparator$individual
    select_row(tab, tab$sign == sg & tab$variable == j, "recovery")
  }, 0.0)
  cpve <- function(m, sg, k) vapply(r, function(a) {
    side <- a$methods[[m]]$evaluation$cpve[[sg]]
    if (!side$count || k > side$count) NA_real_ else if (k == 0) 0 else side$curve$percent[k]
  }, 0.0)
  selected_cpve <- function(m, sg, rule) vapply(r, function(a) {
    tab <- a$methods[[m]]$evaluation$selected_cpve[[sg]]
    select_row(tab, tab$rule == rule, "percent")
  }, 0.0)
  omni <- function(m, sg, field) vapply(r, function(a) {
    tab <- a$methods[[m]]$permutation$full$omnibus
    select_row(tab, tab$sign == sg, field)
  }, 0.0)
  status <- function(m) lapply(r, function(a) a$methods[[m]]$permutation$full$status)
  available <- function(m) vapply(status(m), `[[`, logical(1), "available")
  eligible <- function(m, sg) vapply(status(m), function(a) as.numeric(a$observed_counts[[sg]]), 0.0)
  rank_reject <- function(m, sg, family) vapply(r, function(a) {
    full <- a$methods[[m]]$permutation$full
    if (!isTRUE(full$status$available)) return(NA_real_)
    # A numerically available family with zero eligible ranks has no rejection.
    as.numeric(any(full$sides[[sg]][[family]]$reject))
  }, 0.0)
  J <- function(m, sg, rule) metric(m, paste0(if (sg == "positive") "Jpos_" else "Jneg_", rule))
  selected_recovery <- function(m, sg, rule) metric(m, paste0(if (sg == "positive") "Rpos_" else "Rneg_", rule))
  # Use saved full fitted/oracle curves; the 'paper' field is centred for all
  # five Stage 2 methods because the runner explicitly requests centre = TRUE.
  profiles <- function(m, type) {
    fits <- lapply(r, function(a) a$methods[[m]]$moran)
    for (f in fits) if (length(f$variants$paper[[type]]) != d$T || length(f$oracle[[type]]) != d$T)
      stop("Unexpected profile length.")
    list(t = r[[1]]$t,
         fit = do.call(cbind, lapply(fits, function(f) f$variants$paper[[type]])),
         oracle = do.call(cbind, lapply(fits, function(f) f$oracle[[type]])))
  }
  list(id = id, N = N, n = d$n, T = d$T, metric = metric, block = block,
       recovery = recovery, separate = separate, individual = individual, cpve = cpve,
       selected_cpve = selected_cpve, omni = omni, available = available, eligible = eligible,
       rank_reject = rank_reject, J = J, selected_recovery = selected_recovery,
       profiles = profiles, factor = vapply(r, function(a) factor_association(a$factors$ZL, d$W_sym),
                                           c(I_sym = 0.0, D_L = 0.0)),
       warnings = sum(vapply(r, function(a) length(a$warnings) + length(a$extension$warnings), 0L)),
       records = r, status = status)
}

# Small helper for manuscript-style tables. Retain the configuration and its
# actual replicate count in every row, even when some quantities are undefined.
report_row <- function(x, ...) data.frame(x$id, N = x$N, ..., check.names = FALSE, stringsAsFactors = FALSE)
metric_cells <- function(x, m, keys = accuracy_metrics, mcse = TRUE, digits = 4L) {
  setNames(as.list(vapply(keys, function(k) mean_cell(x$metric(m, k), digits, mcse), "")),
           unname(metric_labels[keys]))
}
paired_cells <- function(x, m, keys = accuracy_metrics, digits = 4L) {
  setNames(as.list(vapply(keys, function(k) mean_cell(x$metric("mfasPCA_k15", k) - x$metric(m, k), digits, TRUE), "")),
           unname(metric_labels[keys]))
}
cpve_cells <- function(x, m, sg, mcse = TRUE) {
  setNames(as.list(vapply(budgets, function(k) mean_cell(x$cpve(m, sg, k), 2, mcse), "")),
           paste0("K=", budgets))
}
median_cell <- function(x) {
  s <- summarise_values(x)
  paste0(format(s["median"], trim = TRUE), coverage_note(s))
}

# Produce the tables for one configuration. The supplementary numbering is
# exactly that of Sections S1–S9; the Polish application is not included.
configuration_tables <- function(x) {
  m <- primary_methods[1]; b <- primary_methods[2]; f <- "fasPCA_variablewise"; kfix <- "STPCA_Kfix"
  table <- list()
  rows <- function(items, FUN) do.call(rbind, lapply(items, FUN))
  by_sign <- function(methods, FUN) rows(methods, function(a) rows(signs, function(sg) FUN(a, sg)))
  rr <- function(...) report_row(x, ...)
  if (x$n == 94L && x$T == 101L) {
    table$Table2 <- rows(signs, function(sg) rr(Sign = sg,
      mfasPCA = mean_cell(x$recovery(m, sg, 1)),
      `STPCA (BIC)` = mean_cell(x$recovery(b, sg, 1)),
      fasPCA = mean_cell(x$recovery(f, sg, 1)),
      `mfasPCA minus fasPCA (MCSE)` = mean_cell(x$recovery(m, sg, 1) - x$recovery(f, sg, 1), 3, TRUE),
      `Variable-wise score span` = mean_cell(x$separate(sg))))
    table$Table3 <- rows(primary_methods, function(a) do.call(rr, c(list(Method = method_labels[[a]]),
      metric_cells(x, a, c("cosG", "cosL", "winG", "winL", "mvRMSE_paper"), FALSE, 3),
      list(`Median total` = median_cell(x$metric(a, "p"))))))
    table$S1 <- rows(seq_len(length(x$records[[1]]$methods[[m]]$blocks)),
      function(j) rr(Variable = j, `Median [min, max]` = median_range(x$block(m, j))))
    table$S2 <- rows(primary_methods, function(a) {
      s <- summarise_values(x$metric(a, "p"))
      rr(Method = method_labels[[a]], Mean = s["mean"], Median = s["median"],
         Minimum = s["min"], Maximum = s["max"], Available = s["n"])
    })
    table$S3 <- rows(accuracy_metrics, function(key) {
      s <- summarise_values(x$metric(m, key) - x$metric(b, key))
      rr(Measure = metric_labels[[key]], Mean = s["mean"], MCSE = s["mcse"], Median = s["median"],
         `2.5th pct.` = s["q025"], `97.5th pct.` = s["q975"], `Pairs available` = s["n"])
    })
    table$S4 <- rows(primary_methods, function(a) rr(Method = method_labels[[a]],
      Multivariate = mean_cell(x$metric(a, "mvRMSE_paper"), 4, TRUE),
      Bivariate = mean_cell(x$metric(a, "bvRMSE_paper"), 4, TRUE)))
    table$S5 <- by_sign(c(primary_methods, f), function(a, sg) do.call(rr,
      c(list(Method = method_labels[[a]], Sign = sg), setNames(as.list(vapply(budgets,
        function(k) mean_cell(x$recovery(a, sg, k), 3, TRUE), "")), paste0("K=", budgets)))))
    table$S6 <- rows(signs, function(sg) rr(Sign = sg,
      `Minus one fasPCA score (MCSE)` = mean_cell(x$recovery(m, sg, 1) - x$recovery(f, sg, 1), 4, TRUE),
      `Minus variable-wise span (MCSE)` = mean_cell(x$recovery(m, sg, 1) - x$separate(sg), 4, TRUE),
      `Span count median [range]` = median_range(x$separate(sg, "actual_components")),
      `Span rank median [range]` = median_range(x$separate(sg, "numerical_rank"))))
    table$S7 <- rows(signs, function(sg) rows(seq_len(length(x$records[[1]]$methods[[m]]$blocks)),
      function(j) rr(Sign = sg, Variable = j, Mean = mean_cell(x$individual(sg, j), 3))))
    table$S8 <- by_sign(primary_methods, function(a, sg) do.call(rr, c(list(Method = method_labels[[a]], Sign = sg),
      cpve_cells(x, a, sg), list(J99 = median_cell(x$J(a, sg, "99"))))))
    table$S9 <- by_sign(primary_methods, function(a, sg) {
      decision <- x$omni(a, sg, "reject")
      rr(Method = method_labels[[a]], Sign = sg, `Mean statistic` = mean_cell(x$omni(a, sg, "statistic")),
         `Median raw p` = median_cell(x$omni(a, sg, "p_raw")), `Median Holm p` = median_cell(x$omni(a, sg, "p_holm")),
         Rejections = rejection_cell(decision), `95% Wilson interval (%)` = wilson_cell(decision))
    })
    table$S10 <- rows(signs, function(sg) {
      s <- summarise_values(x$omni(m, sg, "reject") - x$omni(b, sg, "reject"))
      rr(Sign = sg, `Mean difference` = s["mean"], `Paired MCSE` = s["mcse"], `Pairs available` = s["n"])
    })
    table$S11 <- rows(primary_methods, function(a) rr(Method = method_labels[[a]],
      `Componentwise available` = paste0(sum(x$available(a)), "/", x$N),
      `Complete-tail available` = paste0(sum(x$available(a)), "/", x$N),
      `Observed positive counts` = median_range(x$eligible(a, "positive")),
      `Observed negative counts` = median_range(x$eligible(a, "negative"))))
    table$S12 <- by_sign(primary_methods, function(a, sg) rr(Method = method_labels[[a]], Sign = sg,
      Median = median_cell(x$J(a, sg, "test")), `Selected count: replicates` = count_distribution(x$J(a, sg, "test"))))
    table$S13 <- by_sign(primary_methods, function(a, sg) rr(Method = method_labels[[a]], Sign = sg,
      `Stopping recovery` = mean_cell(x$selected_recovery(a, sg, "Jtest")),
      `Stopping CPVE (%)` = mean_cell(x$selected_cpve(a, sg, "legacy_Jtest"), 2),
      `99% recovery` = mean_cell(x$selected_recovery(a, sg, "J99")),
      `99% CPVE (%)` = mean_cell(x$selected_cpve(a, sg, "original_J99"), 2)))
    tune_label <- function(a) if (a == m) "Fixed smoothing; 99% retention" else method_labels[[a]]
    table$S14 <- rows(tuning_methods, function(a) do.call(rr, c(list(Setting = tune_label(a)),
      metric_cells(x, a, accuracy_metrics[1:7], FALSE, 3), list(`Median p` = median_cell(x$metric(a, "p"))))))
    table$S15 <- by_sign(tuning_methods, function(a, sg) do.call(rr, c(list(Setting = tune_label(a), Sign = sg),
      cpve_cells(x, a, sg, FALSE), list(J99 = median_cell(x$J(a, sg, "99"))))))
    table$S16 <- rows(tuning_methods, function(a) rr(Setting = tune_label(a),
      `Positive rejections` = rejection_cell(x$omni(a, "positive", "reject")),
      `Negative rejections` = rejection_cell(x$omni(a, "negative", "reject")),
      `Positive stopping median [range]` = median_range(x$J(a, "positive", "test")),
      `Negative stopping median [range]` = median_range(x$J(a, "negative", "test")),
      `Each rank family available` = paste0(sum(x$available(a)), "/", x$N)))
    table$S17 <- do.call(rr, metric_cells(x, kfix))
    table$S18 <- do.call(rr, paired_cells(x, kfix))
    table$S19 <- rr(`Positive rejections` = rejection_cell(x$omni(kfix, "positive", "reject")),
      `Positive 95% Wilson (%)` = wilson_cell(x$omni(kfix, "positive", "reject")),
      `Negative rejections` = rejection_cell(x$omni(kfix, "negative", "reject")),
      `Negative 95% Wilson (%)` = wilson_cell(x$omni(kfix, "negative", "reject")),
      `Each rank family available` = paste0(sum(x$available(kfix)), "/", x$N))
  } else if (x$n == 16L && x$T == 17L) {
    table$S20 <- rows(c(primary_methods, kfix), function(a) do.call(rr, c(list(Method = method_labels[[a]]),
      metric_cells(x, a, accuracy_metrics[c(1:4, 7:8)]), list(`Median total` = median_cell(x$metric(a, "p"))))))
    pair <- function(a, FUN) paste(vapply(signs, function(sg) FUN(a, sg), ""), collapse = "; ")
    table$S21 <- rows(c(primary_methods, kfix), function(a) rr(Method = method_labels[[a]],
      `Omnibus (+; -)` = pair(a, function(a, sg) rejection_cell(x$omni(a, sg, "reject"))),
      `Componentwise (+; -)` = pair(a, function(a, sg) rejection_cell(x$rank_reject(a, sg, "component"))),
      `Complete-tail (+; -)` = pair(a, function(a, sg) rejection_cell(x$rank_reject(a, sg, "tail"))),
      `Positive stopping median [range]; zeros` = paste(median_range(x$J(a, "positive", "test")), sum(x$J(a, "positive", "test") == 0, na.rm = TRUE), sep = "; "),
      `Negative stopping median [range]; zeros` = paste(median_range(x$J(a, "negative", "test")), sum(x$J(a, "negative", "test") == 0, na.rm = TRUE), sep = "; "),
      `Each rank family available` = paste0(sum(x$available(a)), "/", x$N)))
  }
  table$S22 <- rr(`I_sym(Z_L)` = mean_cell(x$factor["I_sym", ], 4, TRUE),
                  D_L = mean_cell(x$factor["D_L", ], 4, TRUE))
  table
}

# Replicate-level inputs for Figure 1. The comparison is with STPCA (BIC),
# unlike the paired difference in manuscript Table 2.
paired_figure_data <- function(x) {
  do.call(rbind, lapply(accuracy_metrics[1:6], function(k) {
    a <- x$metric("mfasPCA_k15", k); b <- x$metric("STPCA_BIC", k)
    data.frame(x$id, Replicate = seq_len(x$N), metric = k,
               mfasPCA = a, STPCA_BIC = b, difference = a - b)
  }))
}

# Pointwise summaries for Figure 2, with a common saved latent oracle.
# The bands are empirical quantile ranges across replicates, not confidence bands.
moran_figure_data <- function(x) {
  do.call(rbind, lapply(c("bv", "mv"), function(type) {
    a <- x$profiles("mfasPCA_k15", type); b <- x$profiles("STPCA_BIC", type)
    if (!identical(a$t, b$t) || !identical(a$oracle, b$oracle))
      stop("Methods do not share the same latent oracle.")
    do.call(rbind, lapply(primary_methods, function(m) {
      z <- if (m == "mfasPCA_k15") a else b
      do.call(rbind, lapply(seq_along(z$t), function(i) {
        s <- summarise_values(z$fit[i, ]); o <- summarise_values(z$oracle[i, ])
        data.frame(x$id, method = m, type = type, t = z$t[i], N = x$N,
                   n = s["n"], mean = s["mean"], mcse = s["mcse"],
                   q025 = s["q025"], q975 = s["q975"],
                   oracle_mean = o["mean"], oracle_n = o["n"])
      }))
    }))
  }))
}

# Retain the details needed to interpret requested versus realised recovery
# budgets, undefined results and withheld diagnostics in the generated report.
recovery_details <- function(x) {
  do.call(rbind, lapply(seq_len(x$N), function(i) {
    a <- x$records[[i]]$extension
    data.frame(x$id, Replicate = i, a$common_recovery, check.names = FALSE)
  }))
}
diagnostic_details <- function(x) {
  do.call(rbind, lapply(names(x$records[[1]]$methods), function(m) {
    do.call(rbind, lapply(seq_len(x$N), function(i) {
      f <- x$records[[i]]$methods[[m]]
      s <- f$permutation$full$status
      data.frame(x$id, Replicate = i, Method = method_labels[[m]],
        available = s$available, state = s$state, reason = s$reason,
        positive_eligible = s$observed_counts[["positive"]],
        negative_eligible = s$observed_counts[["negative"]],
        positive_present = any(f$values > 0), negative_present = any(f$values < 0))
    }))
  }))
}

# Read one configuration at a time to keep memory usage modest. The numbered
# tables include all selected geographical configurations of the relevant size.
# Figures use only the manuscript scenarios and weights.
collect_report <- function(run) {
  tables <- setNames(vector("list", 24L), c("Table2", "Table3", paste0("S", 1:22)))
  f1 <- f2 <- recovery <- spans <- diagnostics <- factors <- coverage <- list()
  for (i in seq_len(nrow(run$info$configurations))) {
    x <- extract_configuration(read_configuration(run, i))
    cat("Summarising ", x$id$Design, " | ", x$id$Weight, " | Scenario ", x$id$Scenario, "\n", sep = "")
    cell_tables <- configuration_tables(x)
    for (nm in names(cell_tables)) tables[[nm]] <- rbind(tables[[nm]], cell_tables[[nm]])
    coverage[[i]] <- report_row(x, Warnings = x$warnings)
    recovery[[i]] <- recovery_details(x)
    spans[[i]] <- do.call(rbind, lapply(seq_len(x$N), function(j)
      data.frame(x$id, Replicate = j, x$records[[j]]$extension$comparator$natural,
                 check.names = FALSE)))
    diagnostics[[i]] <- diagnostic_details(x)
    factors[[i]] <- data.frame(x$id, Replicate = seq_len(x$N), t(x$factor))
    if (x$n == 94L && x$T == 101L && x$id$Weight %in% c("W3", "W8") &&
        x$id$Scenario %in% c("A", "B", "C")) {
      f1[[length(f1) + 1L]] <- paired_figure_data(x)
      if (x$id$Scenario == "B") f2[[length(f2) + 1L]] <- moran_figure_data(x)
    }
  }
  bind <- function(z) if (length(z)) do.call(rbind, z) else data.frame()
  # Arrange weight groups and scenarios as in the manuscript.
  arrange <- function(z) {
    if (!is.null(z) && nrow(z)) {
      z <- z[order(match(z$Design, c("94, 101", "16, 17")), z$Weight, z$Scenario), , drop = FALSE]
      rownames(z) <- NULL
    }
    z
  }
  list(tables = lapply(tables, arrange), paired = bind(f1), moran = bind(f2),
       coverage = arrange(bind(coverage)), recovery = bind(recovery), spans = bind(spans),
       diagnostics = bind(diagnostics), factors = bind(factors))
}

# Supplementary evidence behind the common-budget recovery table.
# The observed score count and numerical rank need not equal the requested budget.
recovery_budget_summary <- function(details) {
  keys <- c("Design", "Weight", "Scenario", "method", "sign", "budget")
  groups <- split(seq_len(nrow(details)), do.call(paste, c(details[keys], sep = "|")))
  do.call(rbind, lapply(groups, function(ii) {
    z <- details[ii, , drop = FALSE]
    a <- summarise_values(z$actual_components); r <- summarise_values(z$numerical_rank)
    v <- summarise_values(z$recovery)
    data.frame(z[1, keys, drop = FALSE], N = nrow(z), available = v["n"],
               recovery_mean = v["mean"], recovery_mcse = v["mcse"],
               count_mean = a["mean"], count_min = a["min"], count_max = a["max"],
               rank_mean = r["mean"], rank_min = r["min"], rank_max = r["max"])
  }))
}

# Type-7 quartiles and the most extreme observations inside the 1.5-IQR fences.
# This matches the boxplot convention used in the publication figure.
box_statistics <- function(f1) {
  cases <- unique(f1[c("Scenario", "Weight")])
  cases <- cases[order(cases$Scenario, cases$Weight), , drop = FALSE]
  cases$group_index <- seq_len(nrow(cases))
  f1$group_index <- match(paste(f1$Scenario, f1$Weight), paste(cases$Scenario, cases$Weight))
  rows <- lapply(seq_len(nrow(cases)), function(g) {
    do.call(rbind, lapply(accuracy_metrics[1:6], function(k) {
      v <- f1$difference[f1$group_index == g & f1$metric == k]
      s <- summarise_values(v); v <- v[is.finite(v)]
      iq <- s["q75"] - s["q25"]
      inside <- v >= s["q25"] - 1.5 * iq & v <= s["q75"] + 1.5 * iq
      data.frame(cases[g, , drop = FALSE], metric = k, N = s["N"], n = s["n"],
                 mean = s["mean"], mcse = s["mcse"], q25 = s["q25"],
                 median = s["median"], q75 = s["q75"],
                 whisker_low = if (any(inside)) min(v[inside]) else NA_real_,
                 whisker_high = if (any(inside)) max(v[inside]) else NA_real_,
                 n_outliers = if (length(v)) sum(!inside) else NA_integer_)
    }))
  })
  list(data = f1, cases = cases, summary = do.call(rbind, rows))
}

# Reuse the publication figure geometry, with dynamic groups, plotting ranges
# and empirical summaries. The original data filters and fixed replicate count
# are replaced by the selected run's actual coverage.
write_figures <- function(report, outdir, dpi = 600L, font_family = "sans") {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  files <- list()
  weights <- c(W3 = "Radial-distance weights", W8 = "Shared-boundary weights")
  methods <- method_labels[primary_methods]
  profile_types <- c(bv = "Bivariate", mv = "Multivariate")
  metrics <- accuracy_metrics[1:6]
  metric_rows <- c("Regional-factor recovery", "Multivariate loading cosine", "Within-window loading energy")
  f2 <- report$moran
  if (nrow(f2)) f2$weight_code <- f2$Weight
  if (nrow(report$paired)) {
    box <- box_statistics(report$paired)
    f1 <- box$data; cases <- box$cases; paired_summary <- box$summary
    n_cases <- nrow(cases)
    case_labels <- paste(cases$Scenario, c(W3 = "RD", W8 = "SB")[cases$Weight], sep = "  |  ")
    limits1 <- lapply(1:3, function(r) {
      v <- f1$difference[f1$metric %in% metrics[(2*r-1):(2*r)]]
      lim <- range(c(0, v[is.finite(v)]))
      lim + c(-1, 1) * max(diff(lim) * .045, .004)
    })
  }
  if (nrow(f2)) {
    v <- unlist(f2[c("mean", "oracle_mean", "q025", "q975")])
    lim <- range(c(0, v[is.finite(v)]))
    limits2 <- lim + c(-1, 1) * max(.045 * diff(lim), .004)
  }
  ink <- "#202020"; rule <- "#A0A0A0"; grid_col <- "#E8E8E8"
  # Blue/orange distinguish the methods; line types also work in greyscale.
  moran_cols <- c(mfasPCA_k15 = "#1D4867", STPCA_BIC = "#C65D20")
  moran_lty <- c(mfasPCA_k15 = "solid", STPCA_BIC = "dotdash")
  moran_fills <- setNames(grDevices::adjustcolor(moran_cols, alpha.f = .15),
                         names(moran_cols))
  # Figure 1 only: stronger fills and distinct scenario colours (A, B, C).
  # Colours distinguish scenarios, not comparative performance.
  fills <- c("#A6C8E0", "#D2AEC8", "#E8C58A")
  edges <- c("#1D4867", "#622056", "#956016")
  # Helpers use physical millimetres in a top-origin page coordinate system.
  page <- function(width, height) {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(width = grid::unit(width, "mm"),
      height = grid::unit(height, "mm"), xscale = c(0, width), yscale = c(height, 0),
      gp = grid::gpar(fontfamily = font_family, col = ink)))
  }
  label <- function(text, x, y, size = 9, face = "plain", just = "centre", rot = 0) {
    grid::grid.text(text, x = x, y = y, default.units = "native", just = just, rot = rot,
      gp = grid::gpar(fontsize = size, fontface = face, col = ink))
  }
  segment <- function(x, y, colour = ink, lwd = .6, lty = 1) {
    grid::grid.lines(x, y, default.units = "native",
                    gp = grid::gpar(col = colour, lwd = lwd, lty = lty))
  }
  # Native page scales are top-origin; viewport locations themselves use physical
  # bottom-origin units, so convert top explicitly inside the panel helper below.
  panel_at <- function(left, top, width, height, xlim, ylim, page_height) {
    grid::pushViewport(grid::viewport(x = grid::unit(left, "mm"),
      y = grid::unit(page_height - top, "mm"), width = grid::unit(width, "mm"),
      height = grid::unit(height, "mm"), just = c("left", "top"),
      xscale = xlim, yscale = ylim, clip = "on"))
  }
  axis_x <- function(left, bottom, width, xlim, ticks, tick_labels, size = 8.2) {
    for (i in seq_along(ticks)) {
      xx <- left + width * (ticks[i] - xlim[1]) / diff(xlim)
      segment(c(xx, xx), c(bottom, bottom + 1.2), rule, .55)
      label(tick_labels[i], xx, bottom + 3.7, size)
    }
  }
  draw1 <- function() {
    W <- 175; H <- 198; left <- 25; gap <- 9; pw <- (W - left - 6 - gap) / 2
    ph <- 40; tops <- c(23, 80, 137)
    ylim <- c(.5, n_cases + .7)
    group_y <- rev(seq_len(n_cases))
    page(W, H)
    label("Positive component", left + pw / 2, 6, 10, "bold")
    label("Negative component", left + pw + gap + pw / 2, 6, 10, "bold")
    for (r in 1:3) {
      top <- tops[r]; bottom <- top + ph; xlim <- limits1[[r]]
      ticks <- pretty(xlim, n = if (r == 1) 4 else 5)
      ticks <- ticks[ticks >= xlim[1] & ticks <= xlim[2]]
      label(metric_rows[r], 3, top - 8, 9.7, "bold", "left")
      for (g in seq_len(n_cases)) {
        yy <- top + ph * (ylim[2] - group_y[g]) / diff(ylim)

        parts <- strsplit(case_labels[g], "  |  ", fixed = TRUE)[[1L]]

        label(parts[1], left - 19, yy, 8.1, just = "centre")
        label("|",      left - 13, yy, 8.1, just = "centre")
        label(parts[2], left - 9,  yy, 8.1, just = "left")
      }
      for (sg in 1:2) {
        px <- left + (sg - 1) * (pw + gap)
        metric <- metrics[(r - 1) * 2 + sg]
        label(paste0("(", letters[(r - 1) * 2 + sg], ")"), px + 1, top - 2.5,
              8.5, "bold", "left")
        panel_at(px, top, pw, ph, xlim, ylim, H)
        grid::grid.rect(gp = grid::gpar(fill = "white", col = rule, lwd = .6))
        for (xx in ticks[ticks != 0]) segment(rep(xx, 2), ylim, grid_col, .45)
        for (yy in seq_len(n_cases - 1L) + .5) segment(xlim, rep(yy, 2), "#F0F0F0", .45)
        segment(c(0, 0), ylim, "#454545", 1.05, "dashed")
        for (g in seq_len(n_cases)) {
          z <- paired_summary[paired_summary$metric == metric & paired_summary$group_index == g, ]
          v <- f1$difference[f1$metric == metric & f1$group_index == g]
          yy <- group_y[g]; si <- match(cases$Scenario[g], c("A", "B", "C"))
          v <- v[is.finite(v)]
          if (!length(v)) {
            grid::grid.text("NA", x = mean(xlim), y = yy, default.units = "native",
                            gp = grid::gpar(col = "#777777", fontsize = 7))
            next
          }
          segment(c(z$whisker_low, z$whisker_high), rep(yy, 2), edges[si], .85)
          for (xx in c(z$whisker_low, z$whisker_high))
            segment(rep(xx, 2), yy + c(-.14, .14), edges[si], .85)
          grid::grid.rect(x = (z$q25 + z$q75) / 2, y = yy,
            width = z$q75 - z$q25, height = .46, default.units = "native",
            gp = grid::gpar(fill = fills[si], col = edges[si], lwd = .9))
          segment(rep(z$median, 2), yy + c(-.23, .23), edges[si], 1.0)
          out <- v[v < z$whisker_low | v > z$whisker_high]
          if (length(out)) grid::grid.points(out, rep(yy, length(out)), pch = 16,
            default.units = "native", size = grid::unit(.85, "mm"),
            gp = grid::gpar(col = edges[si]))
          grid::grid.points(z$mean, yy, pch = 18, default.units = "native",
            size = grid::unit(2.0, "mm"), gp = grid::gpar(col = "black", fill = "black"))
        }
        grid::popViewport()
        tick_labels <- sprintf(if (r == 1) "%.2f" else "%.1f", ticks)
        # Preserve the original precision unless it would duplicate labels.
        if (anyDuplicated(tick_labels))
          tick_labels <- format(ticks, digits = 8, trim = TRUE, scientific = FALSE)
        axis_x(px, bottom, pw, xlim, ticks, tick_labels)
      }
    }
    label("mfasPCA \u2212 STPCA (BIC)",
          left + (2 * pw + gap) / 2, 189, 9)
    grid::popViewport()
  }

  draw2 <- function() {
    W <- 175; H <- 160; left <- 17; gap <- 7; pw <- (W - left - 3 - gap) / 2
    ph <- 43; tops <- c(23, 86)
    page(W, H)
    label(weights[1], left + pw / 2, 6, 10, "bold")
    label(weights[2], left + pw + gap + pw / 2, 6, 10, "bold")
    label("Functional Moran's I", 3.3, 76, 9.2, rot = 90)
    ticks_y <- pretty(limits2, n = 6)
    ticks_y <- ticks_y[ticks_y >= limits2[1] & ticks_y <= limits2[2]]
    ticks_x <- c(0, .25, .5, .75, 1)
    tick_labels_y <- sprintf("%.1f", ticks_y)
    if (anyDuplicated(tick_labels_y))
      tick_labels_y <- format(ticks_y, digits = 8, trim = TRUE, scientific = FALSE)
    for (r in 1:2) {
      top <- tops[r]; bottom <- top + ph
      label(paste0(profile_types[r], " Moran's I"), left, top - 8, 9.7, "bold", "left")
      for (j in 1:2) {
        px <- left + (j - 1) * (pw + gap)
        z <- f2[f2$weight_code == names(weights)[j] &
                  f2$type == names(profile_types)[r], , drop = FALSE]
        curves <- lapply(names(methods), function(m) {
          a <- z[z$method == m, , drop = FALSE]
          a[order(a$t), , drop = FALSE]
        })
        names(curves) <- names(methods)
        label(paste0("(", letters[(r - 1) * 2 + j], ")"), px + 1, top - 2.5, 8.5, "bold", "left")
        panel_at(px, top, pw, ph, c(0, 1), limits2, H)
        grid::grid.rect(gp = grid::gpar(fill = "white", col = rule, lwd = .6))
        for (yy in ticks_y) segment(c(0, 1), rep(yy, 2), grid_col, .45)
        if (!nrow(z)) {
          grid::grid.text("Not selected", gp = grid::gpar(col = "#777777", fontsize = 9))
        } else {
          # Both empirical ranges are retained. Fixed drawing order and low
          # opacity allow overlap; faint boundaries identify their full extent.
          for (m in rev(names(methods))) {
            a <- curves[[m]]
            # Draw contiguous finite ranges only; do not bridge undefined points.
            ok <- is.finite(a$q025) & is.finite(a$q975)
            groups <- split(which(ok), cumsum(!ok)[ok])
            for (ii in groups) if (length(ii) > 1L)
              grid::grid.polygon(x = c(a$t[ii], rev(a$t[ii])),
                y = c(a$q025[ii], rev(a$q975[ii])), default.units = "native",
                gp = grid::gpar(fill = moran_fills[m], col = NA))
          }
          for (m in names(methods)) {
            a <- curves[[m]]
            for (bound in c("q025", "q975"))
              segment(a$t, a[[bound]], grDevices::adjustcolor(moran_cols[m], alpha.f = .35),
                      .4, moran_lty[m])
          }
          segment(c(0, 1), c(0, 0), "#656565", .8, "dotted")
          for (m in names(methods)) {
            a <- curves[[m]]
            segment(a$t, a$mean, moran_cols[m], 1.25, moran_lty[m])
          }
          # The equality check above permits a single common oracle per panel.
          a <- curves[[1]]
          segment(a$t, a$oracle_mean, "black", 1.1, "dashed")
        }
        grid::popViewport()
        axis_x(px, bottom, pw, c(0, 1), ticks_x, c("0", "0.25", "0.50", "0.75", "1"))
        if (j == 1) for (k in seq_along(ticks_y)) {
          yy <- ticks_y[k]
          py <- top + ph * (limits2[2] - yy) / diff(limits2)
          segment(c(px - 1, px), rep(py, 2), rule, .55)
          label(tick_labels_y[k], px - 2, py, 8.2, just = "right")
        }
      }
    }
    label("Functional domain", left + (2 * pw + gap) / 2, 139, 9)
    for (i in 1:2) {
      x <- c(22, 72)[i]; m <- names(methods)[i]
      grid::grid.rect(x = x + 4, y = 147, width = 8, height = 3.2,
        default.units = "native", gp = grid::gpar(fill = moran_fills[m], col = NA))
      segment(c(x, x + 8), c(147, 147), moran_cols[m], 1.25, moran_lty[m])
      label(methods[i], x + 10, 147, 8.2, just = "left")
    }
    segment(c(121, 129), c(147, 147), "black", 1.1, "dashed")
    label("Mean latent oracle", 131, 147, 8.2, just = "left")
    label("Shading: pointwise empirical 95% ranges (not confidence bands)",
          W / 2, 155, 8)
    grid::popViewport()
  }


  # Direct vector PDF and high-resolution PNG. The PDF uses Cairo where
  # available; the standard PDF device is a portable fallback.
  save_both <- function(name, height, draw) {
    pdf_file <- file.path(outdir, paste0(name, ".pdf"))
    png_file <- file.path(outdir, paste0(name, ".png"))
    if (capabilities("cairo")) {
      grDevices::cairo_pdf(pdf_file, width = 175 / 25.4, height = height / 25.4,
                           family = font_family, onefile = FALSE, bg = "white")
    } else {
      grDevices::pdf(pdf_file, width = 175 / 25.4, height = height / 25.4,
                     family = font_family, onefile = FALSE, bg = "white", version = "1.4")
    }
    tryCatch(draw(), finally = grDevices::dev.off())
    if (capabilities("png")) {
      if (capabilities("cairo")) {
        grDevices::png(png_file, width = 175, height = height, units = "mm", res = dpi,
                       type = "cairo", bg = "white")
      } else {
        grDevices::png(png_file, width = 175, height = height, units = "mm", res = dpi, bg = "white")
      }
      tryCatch(draw(), finally = grDevices::dev.off())
      return(png_file)
    }
    message("PNG graphics unavailable; vector PDF retained.")
    NULL
  }
  if (nrow(report$paired)) {
    files$Figure1 <- save_both("Figure1_Paired_Differences", 198, draw1)
    utils::write.csv(f1, file.path(outdir, "Figure1_Paired_Replicates.csv"), row.names = FALSE)
    utils::write.csv(paired_summary, file.path(outdir, "Figure1_Boxplot_Statistics.csv"), row.names = FALSE)
  }
  if (nrow(f2)) {
    files$Figure2 <- save_both("Figure2_Moran_Profiles", 160, draw2)
    utils::write.csv(f2, file.path(outdir, "Figure2_Moran_Summary.csv"), row.names = FALSE)
  }
  files
}

# Write the same tables that appear in the knitted document. The original RDS
# records remain the full-precision numerical source for any further analysis.
write_tables <- function(report, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(report$tables)) {
    tab <- report$tables[[nm]]
    if (!is.null(tab) && nrow(tab)) utils::write.csv(tab, file.path(outdir, paste0(nm, ".csv")), row.names = FALSE)
  }
  utils::write.csv(report$coverage, file.path(outdir, "Simulation_Coverage.csv"), row.names = FALSE)
  utils::write.csv(report$recovery, file.path(outdir, "Recovery_Budgets.csv"), row.names = FALSE)
  utils::write.csv(recovery_budget_summary(report$recovery),
                   file.path(outdir, "Recovery_Budget_Summary.csv"), row.names = FALSE)
  utils::write.csv(report$spans, file.path(outdir, "Variable_Wise_Spans.csv"), row.names = FALSE)
  utils::write.csv(report$diagnostics, file.path(outdir, "Diagnostic_Availability.csv"), row.names = FALSE)
  utils::write.csv(report$factors, file.path(outdir, "Generating_Factor_Diagnostics.csv"), row.names = FALSE)
  invisible(NULL)
}
