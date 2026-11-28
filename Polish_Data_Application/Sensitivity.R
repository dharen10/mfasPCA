# Alternative preliminary retention and smoothing settings.
# mfasPCA fixes pve = 0.99 and nbasis = 15 in its call to PACE_S.
# Local function environments allow PACE_S to receive the requested settings
# without editing the authoritative function bodies or global definitions.
# The first eigen() call in .PACE_S is for the quadrature matrix V.
# Capture this spectrum to verify the strict positive-mass retention rule.
# The R Markdown checks the baseline against the unmodified estimator.

fit_sensitivity <- function(XS, W, pve, nbasis) {
  stopifnot(length(pve) == 1L, pve > 0, pve < 1,
            length(nbasis) == 1L, nbasis %in% c(10L, 12L, 15L))
  target_pve <- pve
  target_nb <- nbasis
  fit_fun <- mfasPCA
  pace_fun <- get("PACE_S", envir = environment(fit_fun), inherits = TRUE)
  core_fun <- get(".PACE_S", envir = environment(pace_fun), inherits = TRUE)
  fit_scope <- new.env(parent = environment(fit_fun))
  retention <- list()
  fit_scope$PACE_S <- function(funDataObject, W, predData = NULL,
                              nbasis = 15, pve = 0.99, npc = NULL,
                              makePD = FALSE, cov.weight.type = "none") {
    local_pace <- pace_fun
    pace_scope <- new.env(parent = environment(pace_fun))
    full_preliminary <- NULL
    pace_scope$.PACE_S <- function(...) {
      local_core <- core_fun
      core_scope <- new.env(parent = environment(core_fun))
      # Review the first-eigen assumption if .PACE_S changes.
      core_scope$eigen <- function(x, ...) {
        ans <- base::eigen(x, ...)
        if (is.null(full_preliminary)) full_preliminary <<- ans$values
        ans
      }
      environment(local_core) <- core_scope
      stopifnot(identical(body(local_core), body(core_fun)))
      local_core(...)
    }
    environment(local_pace) <- pace_scope
    stopifnot(identical(body(local_pace), body(pace_fun)))
    ans <- local_pace(funDataObject = funDataObject, W = W,
                      predData = predData, nbasis = target_nb,
                      pve = target_pve, npc = npc, makePD = makePD,
                      cov.weight.type = cov.weight.type)
    positive_values <- pmax(full_preliminary, 0)
    total <- sum(positive_values)
    npc_actual <- ncol(ans$scores)
    stopifnot(length(positive_values) == ncol(funDataObject@X),
              is.finite(total), total > 0, npc_actual > 0L,
              all(is.finite(ans$scores)), all(is.finite(ans$values)),
              all(ans$values > 0))
    cpve <- cumsum(positive_values) / total
    minimal_npc <- which(cpve > target_pve)[1L]
    achieved <- cpve[npc_actual]
    prior <- if (npc_actual == 1L) 0 else cpve[npc_actual - 1L]
    pass <- isTRUE(achieved > target_pve) && identical(npc_actual, minimal_npc)
    retention[[length(retention) + 1L]] <<- data.frame(
      variable = length(retention) + 1L, p_j = npc_actual,
      pve_target = target_pve, pve_achieved = achieved,
      pve_previous = prior, positive_preliminary_rank = sum(positive_values > 0),
      nbasis = target_nb, PASS = pass)
    if (!pass) stop("A requested preliminary retention threshold was not achieved.")
    ans
  }
  environment(fit_fun) <- fit_scope
  stopifnot(identical(body(fit_fun), body(mfasPCA)))
  warnings <- character()
  ans <- withCallingHandlers(fit_fun(XS, W, J = Inf, fit = TRUE),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      # The requested full spectrum is capped at the retained dimension.
      if (!grepl("^Function mfasPCA: total number of univariate basis functions is smaller than given J", conditionMessage(w)))
        stop("Unexpected fit warning: ", conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  report <- do.call(rbind, retention)
  stopifnot(nrow(report) == length(XS), all(report$PASS),
            identical(as.integer(ans$MaxP), as.integer(report$p_j)),
            length(ans$values) == sum(ans$MaxP),
            ncol(ans$X) == sum(ans$MaxP),
            all(is.finite(ans$values)), all(is.finite(ans$X)),
            all(is.finite(ans$scores)))
  # The fitted object itself has exactly the authoritative return structure.
  list(fit = ans, retention = report, warnings = warnings)
}
