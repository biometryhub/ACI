################################################################################
## aci-utils.R - foundations: conditions, linear algebra, observation contract
################################################################################


#' Signal a classed aci error (internal)
#'
#' Raises an error whose condition object carries the supplied subclasses ahead
#' of `aci_error`, so callers can handle failures programmatically.
#'
#' @param class Character vector of condition subclasses to prepend.
#' @param msg 1-length character message.
#' @param ... Further named fields stored on the condition object.
#' @returns Never returns; called for the condition it raises.
#' @noRd
aci_abort <- function(class, msg, ...) {
  stop(structure(class = c(class, "aci_error", "error", "condition"),
                 list(message = msg, call = sys.call(-1), ...)))
}


#' Signal a classed aci warning (internal)
#'
#' Raises a warning whose condition object carries the supplied subclasses ahead
#' of `aci_warning`.
#'
#' @param class Character vector of condition subclasses to prepend.
#' @param msg 1-length character message.
#' @param ... Further named fields stored on the condition object.
#' @returns Invisibly `NULL`; called for the condition it raises.
#' @noRd
aci_warn <- function(class, msg, ...) {
  warning(structure(class = c(class, "aci_warning", "warning", "condition"),
                    list(message = msg, call = sys.call(-1), ...)))
}


#' Default value for `NULL` (internal)
#'
#' @param a Value to use when it is not `NULL`.
#' @param b Fallback value used when `a` is `NULL`.
#' @returns `a` unless it is `NULL`, otherwise `b`.
#' @noRd
`%||%` <- function(a, b) if (is.null(a)) b else a


#' Symmetric part of a square matrix (internal)
#'
#' Called once or twice per step inside the recursions, so the transpose goes
#' straight to `t.default()`: every caller passes a plain numeric matrix, which
#' is the method the generic dispatches to anyway.
#'
#' @param R Square numeric matrix.
#' @returns The symmetric part `(R + t(R)) / 2`.
#' @noRd
sym <- function(R) (R + t.default(R)) / 2


#' Cholesky factor without regularization (internal)
#'
#' Validates that a matrix is finite, square, symmetric and positive definite,
#' and returns its Cholesky factor.
#'
#' @param R Square numeric matrix.
#' @param where 1-length character naming the matrix in error messages.
#' @returns Upper-triangular Cholesky factor of `R`.
#' @noRd
.strict_chol <- function(R, where = "covariance") {
  R <- as.matrix(R)
  if (!is.numeric(R) || nrow(R) < 1L || nrow(R) != ncol(R) ||
      any(!is.finite(R)))
    aci_abort("aci_error_spd",
              sprintf("Matrix (%s) must be finite, numeric, square, and non-empty.", where))
  if (max(abs(R - t(R))) > 1e-12 * max(1, max(abs(R))))
    aci_abort("aci_error_spd", sprintf("Matrix (%s) must be symmetric.", where))
  R <- sym(R)
  ch <- tryCatch(chol(R), error = function(e) NULL)
  if (is.null(ch))
    aci_abort("aci_error_spd",
              sprintf("Matrix (%s) must be positive definite.", where))
  ch
}


#' Cholesky factor with optional diagonal adjustment
#'
#' Symmetrises a square numeric matrix and attempts a Cholesky factorisation.
#' If it fails, adds progressively larger positive values to the diagonal,
#' from `1e-12` to `1e-6` times the mean diagonal entry. The multiplier uses
#' a scale of 1 if the mean diagonal entry is non-positive or not finite.
#' Raises an error if none of these adjustments permits the factorisation.
#'
#' @param R Symmetric covariance matrix.
#' @param where Context label used in numerical error messages.
#' @returns Upper-triangular Cholesky factor of the symmetrised matrix,
#'   possibly with a positive value added to its diagonal.
#'
#' @seealso [spd_floor()]
#'
#' @examples
#' safe_chol(matrix(c(2, 0.5, 0.5, 1), 2, 2))
#'
#' @export
safe_chol <- function(R, where = "covariance") {
  R <- as.matrix(R)
  if (nrow(R) < 1L || nrow(R) != ncol(R) || any(!is.finite(R)))
    aci_abort("aci_error_spd", sprintf("Matrix (%s) must be finite, square, and non-empty.", where))
  R <- sym(R)
  ch <- tryCatch(chol(R), error = function(e) NULL)
  if (!is.null(ch)) return(ch)
  l <- nrow(R); base <- sum(diag(R)) / max(l, 1)
  if (!is.finite(base) || base <= 0) base <- 1
  for (eta in 10^seq(-12, -6)) {
    ch <- tryCatch(chol(R + eta * base * diag(l)), error = function(e) NULL)
    if (!is.null(ch)) return(ch)
  }
  aci_abort("aci_error_spd", sprintf(
    "Matrix (%s) is not positive definite even after jitter ladder; min eig = %.3e.",
    where, tryCatch(min(eigen(R, symmetric = TRUE, only.values = TRUE)$values),
                    error = function(e) NA_real_)))
}


#' Adjust a matrix to be positive definite
#'
#' Symmetrises `R` and returns that matrix unchanged if its Cholesky
#' factorisation succeeds. Otherwise, computes its eigenvalues, raises any
#' below `max(eps * max(abs(eigenvalues), 1e-300), 1e-300)` to that threshold,
#' and reconstructs the matrix. This covariance adjustment changes the
#' numerical result. It does not establish the accuracy of a covariance update.
#'
#' @param R Symmetric matrix.
#' @param eps Positive multiplier in the eigenvalue threshold.
#' @returns A symmetric positive-definite matrix of the same dimension as `R`.
#'
#' @seealso [safe_chol()]
#'
#' @examples
#' spd_floor(matrix(c(1, 2, 2, 1), 2, 2))
#'
#' @export
spd_floor <- function(R, eps = 1e-12) {
  R <- as.matrix(R)
  if (nrow(R) < 1L || nrow(R) != ncol(R) || any(!is.finite(R)) ||
      length(eps) != 1L || !is.finite(eps) || eps <= 0)
    aci_abort("aci_error_spd", "spd_floor() needs a finite non-empty square matrix and eps > 0.")
  R <- sym(R)
  ok <- tryCatch({ chol(R); TRUE }, error = function(e) FALSE)
  if (ok) return(R)
  e <- eigen(R, symmetric = TRUE)
  fl <- max(eps * max(abs(e$values), 1e-300), 1e-300)
  sym(e$vectors %*% (pmax(e$values, fl) * t(e$vectors)))
}


#' `spd_floor()` of the symmetric part, without the guarded entry (internal)
#'
#' Symmetrises a matrix and tests its Cholesky factorisation. If the matrix
#' is not finite or the factorisation fails, delegates to [spd_floor()] for
#' its input checks and eigenvalue adjustment.
#'
#' @param R Square numeric matrix.
#' @returns `spd_floor(sym(R))`.
#' @noRd
.sym_floor <- function(R) {
  S <- (R + t.default(R)) / 2
  ## Finiteness is screened explicitly: some LAPACK builds complete dpotrf on
  ## non-finite input without signalling (see .cov_guard).
  if (any(!is.finite(S)) ||
      is.null(tryCatch(chol.default(S), error = function(e) NULL)))
    spd_floor(S) else S
}


# =========================================================================
# covariance policy: resolution, recording, guards
# =========================================================================

#' Resolve the covariance policy for one call (internal)
#'
#' `NULL` reads `getOption("aci.regularize")`, the pattern [lag_table()]
#' already uses for `aci.default_tol`. The resolved value, never the option,
#' is what a result records, so a saved result stays self-describing when the
#' option later changes.
#'
#' @param regularize `NULL`, `"none"` or `"floor"`.
#' @returns `"none"` or `"floor"`.
#' @noRd
.aci_regularize <- function(regularize = NULL) {
  x <- regularize %||% getOption("aci.regularize", "none")
  if (!is.character(x) || length(x) != 1L || is.na(x) ||
      !x %in% c("none", "floor"))
    aci_abort("aci_error_dims", "regularize must be \"none\" or \"floor\".")
  x
}


#' Per-run regularisation recorder (internal)
#'
#' One environment per public call. `j` is set once per outer grid step by the
#' kernel, so the guards need no index argument in the hot loop; everything
#' else is touched only when a covariance adjustment is recorded.
#'
#' @param policy `"none"` or `"floor"`.
#' @param tgrid Numeric time grid of the run.
#' @returns An environment.
#' @noRd
.aci_reg_new <- function(policy, tgrid) {
  e <- new.env(parent = emptyenv())
  e$policy <- policy
  e$strict <- identical(policy, "none")
  e$tgrid <- tgrid
  e$j <- NA_integer_
  e$n <- 0L
  e$sites <- list()
  ## Latch for `.aci_reg_report()`. One public call shares one recorder across
  ## its filter, smoother, table and metric work, so the latch is what makes
  ## the report once per call instead of once per kernel.
  e$warned <- FALSE
  ## Latch for `.aci_step_ratio_warn()`, on the same grounds.
  e$step_warned <- FALSE
  e
}


#' Recorder for one kernel, created or inherited (internal)
#'
#' Internal kernels take their policy in one argument that is either the
#' user-facing `"none"`/`"floor"`/`NULL`, or a recorder a caller has already
#' created. Passing the recorder is how one public call shares a single record
#' across the filter, the smoother and the metric it feeds.
#'
#' @param regularize `NULL`, a policy string, or a recorder.
#' @param tgrid Numeric time grid used when a recorder must be created.
#' @returns An environment from `.aci_reg_new()`.
#' @noRd
.aci_reg_for <- function(regularize, tgrid) {
  if (is.environment(regularize)) return(regularize)
  .aci_reg_new(.aci_regularize(regularize), tgrid)
}


#' Start a recorder from a supplied path's record (internal)
#'
#' A function given a previously computed filter copies that filter's recorded
#' covariance adjustments into its own record. The recorded policy becomes
#' `"floor"`. The `strict` flag still determines whether new invalid covariance
#' updates cause an error. A path with no recorded adjustments leaves the
#' recorder unchanged. Call this helper on a fresh recorder
#' only: a recorder shared with the code that built the path already holds
#' its events.
#'
#' @param rec A recorder from `.aci_reg_new()`.
#' @param reg A frozen record from `.aci_reg_freeze()`, or `NULL`.
#' @returns `rec`, invisibly.
#' @noRd
.aci_reg_carry <- function(rec, reg) {
  if (!isTRUE(reg$fired)) return(invisible(rec))
  rec$policy <- "floor"
  for (i in seq_len(nrow(reg$sites))) {
    s <- as.list(reg$sites[i, , drop = FALSE])
    rec$sites[[s$site]] <- s
  }
  rec$n <- rec$n + as.integer(reg$n_events)
  invisible(rec)
}


#' Empty site table for a run with no covariance adjustments (internal)
#'
#' Built once at load and reused to avoid constructing an identical empty
#' data frame on every call.
#'
#' @noRd
.ACI_REG_NO_SITES <- data.frame(
  site = character(0), role = character(0), n = integer(0),
  first_index = integer(0), first_time = numeric(0),
  worst_value = numeric(0), stringsAsFactors = FALSE)


#' Freeze a recorder into the `meta$regularization` contract (internal)
#'
#' Always returns a list, so functions reading the result need not test for
#' an absent record.
#'
#' @param rec A recorder from `.aci_reg_new()`.
#' @returns A list with `policy`, `fired`, `n_events`, `eps` and `sites`.
#' @noRd
.aci_reg_freeze <- function(rec) {
  if (!length(rec$sites))
    return(list(policy = rec$policy, fired = FALSE, n_events = 0L,
                eps = 1e-12, sites = .ACI_REG_NO_SITES))
  sites <- do.call(rbind, lapply(rec$sites, function(s)
    data.frame(site = s$site, role = s$role, n = s$n,
               first_index = s$first_index, first_time = s$first_time,
               worst_value = s$worst_value, stringsAsFactors = FALSE)))
  rownames(sites) <- NULL
  list(policy = rec$policy, fired = rec$n > 0L, n_events = rec$n,
       eps = 1e-12, sites = sites)
}


#' Warn once about covariance adjustments, then return their record (internal)
#'
#' Warns when a covariance has been adjusted, including in the backward
#' smoother, where the explicit filter's stiffness warning does not apply.
#' One public call may run a filter, a smoother and a lag table. The shared
#' recorder ensures that it warns once and names the first adjustment.
#' The warning omits a count because later computations in the same call may
#' add events. `meta$regularization` on the returned object records them all.
#'
#' `.aci_reg_freeze()` itself stays silent, so a caller that only wants the
#' frozen record can take it without signalling.
#'
#' @param rec A recorder from `.aci_reg_new()`.
#' @returns The value of `.aci_reg_freeze(rec)`.
#' @noRd
.aci_reg_report <- function(rec) {
  if (rec$n > 0L && !isTRUE(rec$warned)) {
    rec$warned <- TRUE
    first <- rec$sites[[1L]]
    aci_warn(
      "aci_warn_regularized",
      sprintf(paste(
        "regularize = \"floor\" projected a covariance update back into the",
        "positive-definite cone (first at %s, index %d, time %g). The",
        "returned moments and every quantity derived from them are",
        "regularized, not validated; meta$regularization records every event",
        "of this call."),
        first$site, first$first_index, first$first_time))
  }
  .aci_reg_freeze(rec)
}


#' Print a result's covariance adjustment summary (internal)
#'
#' Prints only when an adjustment was recorded. One helper keeps the four
#' print methods reporting it in the same words.
#'
#' @param reg A frozen record from `.aci_reg_freeze()`, or `NULL`.
#' @returns Invisibly `NULL`; called for the line it prints.
#' @noRd
.aci_reg_cat <- function(reg) {
  if (isTRUE(reg$fired))
    cat(sprintf(paste0("  regularized: %d floor event(s) under ",
                       "regularize = \"floor\"; see meta$regularization\n"),
                reg$n_events))
  invisible(NULL)
}


#' Record one covariance adjustment (internal)
#'
#' @param rec Recorder.
#' @param site Short site id.
#' @param index Grid index.
#' @param time Grid time.
#' @param value Offending value.
#' @returns Invisibly `NULL`.
#' @noRd
.aci_reg_note <- function(rec, site, index, time, value) {
  rec$n <- rec$n + 1L
  s <- rec$sites[[site]]
  if (is.null(s))
    s <- list(site = site, role = .ACI_COV_SITES[[site]]$role, n = 0L,
              first_index = index, first_time = time, worst_value = value)
  s$n <- s$n + 1L
  if (is.finite(value) &&
      (!is.finite(s$worst_value) || value < s$worst_value))
    s$worst_value <- value
  rec$sites[[site]] <- s
  invisible(NULL)
}


#' Warn once when the hidden-noise step ratio exceeds one (internal)
#'
#' The step ratio is the largest eigenvalue of `Q Rf^-1 dt`, with `Rf` the
#' filter covariance at the interval start and `Q` the hidden noise covariance
#' given the observed increment. The full leading-order Theorem 3 factor is
#' `I - (A + Q Rf^-1) dt`, where `A = Ly - gyx Gi Lx` includes the drift.
#' The noise ratio alone therefore does not locate the factor's sign change.
#' A ratio above 1 warns of a step that can make the smoothed covariance exceed
#' the filter covariance. A ratio at or below 1 does not rule that out.
#' The latch lives on the recorder, as for `.aci_reg_report()`, and one public
#' call warns once, for the first interval a kernel reports. Only at index 1 is
#' the filter covariance the prior, and only there does the message name it.
#'
#' @param rec A recorder from `.aci_reg_new()`.
#' @param ratio Step ratio at the interval, above 1.
#' @param index Interval index.
#' @returns Invisibly `NULL`; called for the warning it raises.
#' @noRd
.aci_step_ratio_warn <- function(rec, ratio, index) {
  if (isTRUE(rec$step_warned)) return(invisible(NULL))
  rec$step_warned <- TRUE
  time <- rec$tgrid[index]
  advice <- if (index == 1L) paste(
    "Reduce dt, or use a prior variance of at least one step of hidden",
    "noise.") else "Reduce dt."
  aci_warn(
    "aci_warn_leading_order",
    sprintf(paste(
      "The Theorem 3 step ratio exceeds 1 at index %d (time %g): one",
      "step of hidden noise is %.3g times the filter variance there.",
      "The smoothed covariance at and before that index can exceed the",
      "filter covariance. %s"),
      index, time, ratio, advice),
    ratio = ratio, index = index, time = time)
  invisible(NULL)
}


#' First interval left out of the step ratio (internal)
#'
#' After a filter covariance is adjusted, later updates depend on the changed
#' value. The step ratio is therefore omitted from that interval onward.
#' `aci_warn_regularized` reports the covariance adjustment instead. The
#' index is the earliest event at a filter site, read from the recorder for a
#' filter formed in this call and from the record on a filter formed earlier.
#'
#' @param rec A recorder from `.aci_reg_new()`.
#' @param filt The filter path the Theorem 3 updates are formed from.
#' @returns The first interval index left out, or `Inf`.
#' @noRd
.aci_ratio_end <- function(rec, filt) {
  own <- vapply(rec$sites, function(s) as.numeric(s$first_index), 0)
  own <- own[startsWith(names(own) %||% character(0), "filter_")]
  reg <- filt$meta$regularization$sites
  old <- if (is.null(reg)) numeric(0) else
    reg$first_index[startsWith(reg$site, "filter_")]
  min(own, old, Inf, na.rm = TRUE)
}


#' Site register: role and prose used in errors and records (internal)
#'
#' Keyed by the short site id passed at each guarded call site, so the wording
#' of a covariance failure lives in one place and a later release can refine
#' the policy per role without touching the kernels.
#'
#' @noRd
.ACI_COV_SITES <- list(
  filter_explicit      = list(role = "filter covariance",
                              where = "explicit Riccati step"),
  filter_implicit_q    = list(role = "filter covariance",
                              where = "implicit predicted noise term"),
  filter_implicit_p    = list(role = "filter covariance",
                              where = "implicit predicted covariance"),
  filter_implicit_info = list(role = "implicit information matrix",
                              where = "implicit information-matrix inverse"),
  filter_implicit_r    = list(role = "filter covariance",
                              where = "implicit posterior covariance"),
  smoother_backward    = list(role = "smoother covariance",
                              where = "backward Riccati step"),
  smoother_filter_cov  = list(role = "filter covariance",
                              where = "backward smoother's filtered-covariance inverse"),
  smoother_onelag      = list(role = "one-lag smoothed covariance",
                              where = "Theorem 3 one-lag statistics"),
  smoother_window      = list(role = "fixed-lag smoothed covariance",
                              where = "fixed-lag sum of Theorem 3 updates"),
  onelag_filter_cov    = list(role = "filter covariance",
                              where = "Theorem 3 auxiliary matrices"),
  likelihood_innov     = list(role = "innovation covariance",
                              where = "predictive log-likelihood"),
  metric_reference     = list(role = "reference covariance",
                              where = "relative-entropy denominator")
)


#' Stop when a covariance is not finite or positive definite (internal)
#'
#' Name the quantity, say what it became, say where, then give the remedies -
#' the shape `aciR`'s `.aci_stop_covariance()` uses - plus the sentence this
#' package needs and `aciR` does not: how to get the previous behaviour back.
#'
#' @param site Short site id, a name of `.ACI_COV_SITES`.
#' @param index Grid index at which the covariance failed.
#' @param time Grid time at `index`.
#' @param value Offending value: the smallest eigenvalue on the matrix path,
#'   the variance itself on the scalar path.
#' @returns Never returns; called for the condition it raises.
#' @noRd
.aci_stop_cov <- function(site, index, time, value) {
  info <- .ACI_COV_SITES[[site]]
  aci_abort(
    c("aci_error_covariance_not_spd", "aci_error_spd"),
    sprintf(paste0(
      "The %s must stay finite and positive definite; it reached %s at ",
      "index %d (time %g), in the %s. The realised observation-noise Gram ",
      "was accepted against the constructor's relative-conditioning contract ",
      "at every step of this record, so this is ",
      "integration instability on a valid observation model: reduce dt or ",
      "raise nsub. stepper = \"implicit\" preserves positivity in the ",
      "forward filter only; the smoother's backward pass is explicit under ",
      "either stepper. To keep the previous behaviour, call with ",
      "regularize = \"floor\"; every floored step is then recorded in the ",
      "result's meta$regularization. Flooring changes the numerical ",
      "covariance; it does not establish that the step resolves the ",
      "dynamics."),
      info$role, format(value), index, time, info$where),
    site = site, role = info$role, index = index, time = time, value = value)
}


#' Handle a failed covariance factorisation (internal)
#'
#' Called after a factorisation or finiteness check has failed. Stops under
#' `"none"`. Under `"floor"`, records the event before the caller attempts
#' the covariance adjustment.
#'
#' @param S Symmetric matrix that failed its Cholesky factorisation.
#' @param rec Recorder.
#' @param site Short site id.
#' @returns Invisibly `NULL` under `"floor"`; never returns under `"none"`.
#' @noRd
.cov_guard_event <- function(S, rec, site) {
  lam <- tryCatch(min(eigen(S, symmetric = TRUE, only.values = TRUE)$values),
                  error = function(e) NA_real_)
  tt <- rec$tgrid[rec$j]
  if (isTRUE(rec$strict)) .aci_stop_cov(site, rec$j, tt, lam)
  .aci_reg_note(rec, site, rec$j, tt, lam)
  invisible(NULL)
}


#' Guarded symmetric covariance update, matrix path (internal)
#'
#' Returns the symmetric part unchanged when it is finite and admits a
#' Cholesky factor. Otherwise, stops or attempts a covariance adjustment,
#' according to the recorder's setting.
#'
#' @param R Square numeric matrix, freshly formed by the caller.
#' @param rec Recorder from `.aci_reg_new()`.
#' @param site Short site id.
#' @returns The symmetric part of `R`, possibly with adjusted eigenvalues
#'   under `regularize = "floor"`.
#' @noRd
.cov_guard <- function(R, rec, site) {
  S <- (R + t.default(R)) / 2
  ## Finiteness is screened explicitly instead of being delegated to
  ## chol.default(): newer LAPACK builds (the R 4.6 CI toolchain) complete
  ## dpotrf on non-finite input without signalling, which would return the
  ## poisoned matrix through the fast path.
  if (all(is.finite(S)) &&
      !is.null(tryCatch(chol.default(S), error = function(e) NULL))) return(S)
  .cov_guard_event(S, rec, site)
  spd_floor(S)
}


#' Guarded variance update, scalar path (internal)
#'
#' Called by the scalar recursions after a variance fails the finiteness or
#' positivity check. Non-finite values always cause an error. A finite
#' non-positive value causes an error under `"none"` and is raised to a
#' positive threshold under `"floor"`.
#'
#' @param value One variance.
#' @param rec Recorder.
#' @param site Short site id.
#' @returns `value` when positive, or the adjusted variance under
#'   `regularize = "floor"`.
#' @noRd
.cov_guard_scalar <- function(value, rec, site) {
  tt <- rec$tgrid[rec$j]
  ## A non-finite variance is not recoverable by regularisation, so it aborts
  ## under both policies.
  if (!is.finite(value))
    aci_abort(c("aci_error_covariance_not_spd", "aci_error_spd"),
              sprintf(paste0("The %s became %s at index %d (time %g). ",
                             "The realised observation-noise Gram was ",
                             "accepted against the constructor's ",
                             "relative-conditioning contract at every step ",
                             "of this record, so this is integration ",
                             "instability on a valid observation model; it ",
                             "is not recoverable by regularisation. Reduce ",
                             "dt or raise nsub."),
                      .ACI_COV_SITES[[site]]$role, format(value), rec$j, tt),
              site = site, role = .ACI_COV_SITES[[site]]$role,
              index = rec$j, time = tt, value = value)
  if (value > 0) return(value)
  if (isTRUE(rec$strict)) .aci_stop_cov(site, rec$j, tt, value)
  .aci_reg_note(rec, site, rec$j, tt, value)
  max(1e-12 * max(abs(value), 1e-300), 1e-300)
}


#' Guarded Cholesky of a reference covariance (internal)
#'
#' Replaces `.chol_or_floor()` at the metric and likelihood call sites, and
#' returns the same `list(R = , ch = )` shape.
#'
#' @param R Square numeric matrix.
#' @param rec Recorder.
#' @param site Short site id.
#' @returns A list with the possibly adjusted `R` and its Cholesky factor `ch`.
#' @noRd
.cov_guard_chol <- function(R, rec, site) {
  ch <- tryCatch(chol(R), error = function(e) NULL)
  if (!is.null(ch)) return(list(R = R, ch = ch))
  .cov_guard_event(R, rec, site)
  Rf <- spd_floor(R)
  list(R = Rf, ch = chol(Rf))
}


#' Cholesky factor for a linear solve under the covariance setting (internal)
#'
#' Attempts the factorisation without adjustment. If it fails, stops under
#' `"none"`. Under `"floor"`, records the event and calls [safe_chol()] to
#' try adding progressively larger positive values to the diagonal.
#'
#' @param R Square numeric matrix.
#' @param rec Recorder.
#' @param site Short site id.
#' @param where 1-length character naming the system in error messages.
#' @returns The upper-triangular Cholesky factor used by `chol_solve()`.
#' @noRd
.cov_guard_factor <- function(R, rec, site, where) {
  S <- sym(as.matrix(R))
  ## finiteness screened explicitly; LAPACK may complete on non-finite input
  ## (see .cov_guard)
  ch <- if (all(is.finite(S)))
    tryCatch(chol.default(S), error = function(e) NULL) else NULL
  if (!is.null(ch)) return(ch)
  .cov_guard_event(S, rec, site)
  safe_chol(R, where)
}


#' Solve a symmetric positive-definite system by Cholesky (internal)
#'
#' @param R Symmetric positive-definite matrix, the left-hand side.
#' @param B Numeric matrix or vector, the right-hand side.
#' @param where 1-length character naming the system in error messages.
#' @param rec Optional recorder. Supplied at the four recursion call sites, so
#'   that diagonal adjustment is attempted only under `regularize = "floor"`.
#'   `NULL` everywhere else keeps [safe_chol()]'s behaviour unchanged.
#' @param site Short site id, required when `rec` is supplied.
#' @returns The solution of `R x = B`.
#' @noRd
chol_solve <- function(R, B, where = "solve", rec = NULL, site = NULL) {
  ch <- if (is.null(rec)) safe_chol(R, where) else
    .cov_guard_factor(R, rec, site, where)
  backsolve(ch, forwardsolve(t(ch), B))
}


#' Log-determinant via the Cholesky factor (internal)
#'
#' @param R Symmetric positive-definite matrix.
#' @param where 1-length character naming the matrix in error messages.
#' @returns 1-length numeric, the log-determinant of `R`.
#' @noRd
logdet_chol <- function(R, where = "logdet") 2 * sum(log(diag(safe_chol(R, where))))


#' Observation weights restricted to target variables (internal)
#'
#' Inverts the target block of the observed noise covariance per unit time,
#' giving zero filter weight to the innovations of the remaining channels.
#'
#' @param gxx Square numeric matrix of observed noise covariance per unit time.
#' @param idxA Integer vector of target row/column indices within `gxx`.
#' @returns A matrix of the same dimension as `gxx`, zero outside the target
#'   block and equal to the inverse of the target block inside it.
#' @noRd
masked_ginv <- function(gxx, idxA) {
  gxx <- as.matrix(gxx)
  if (!is.numeric(gxx) || nrow(gxx) < 1L || nrow(gxx) != ncol(gxx) ||
      any(!is.finite(gxx)))
    aci_abort("aci_error_dims", "gxx must be a finite non-empty square matrix.")
  k <- nrow(gxx); M <- matrix(0, k, k)
  if (!is.numeric(idxA) || any(!is.finite(idxA)) ||
      any(idxA != floor(idxA)) || any(idxA < 1L) || any(idxA > k) ||
      anyDuplicated(idxA))
    aci_abort("aci_error_dims", "idxA contains invalid Gram-matrix indices.")
  if (length(idxA) == 0) return(M)
  idxA <- as.integer(idxA)
  M[idxA, idxA] <- chol_solve(gxx[idxA, idxA, drop = FALSE],
                              diag(length(idxA)), "masked Gram")
  M
}


#' Observed trajectory on a uniform time grid
#'
#' Constructs the observation record used by the package. Every observed
#' variable must have a finite value at every time, and the times must be
#' strictly increasing and uniformly spaced. The record is treated as free
#' of measurement error. The function rejects `noise_free = FALSE`, but
#' cannot detect undeclared measurement error in the supplied values.
#'
#' Observation error is outside this interface's scope. Section 2.1 and the
#' Discussion of andreou2026cir also leave it to future work. The model's
#' process noise describes randomness in the dynamics and does not replace
#' a model for measurement error. Interpolation onto a uniform grid neither
#' removes that error nor creates additional independent observations.
#'
#' @param t Numeric vector of observation times, strictly increasing and
#'   uniformly spaced.
#' @param x Numeric matrix of observations with one row per time and at least
#'   one column, or a vector coerced to a single column.
#' @param noise_free Logical declaration that the observations are treated as
#'   free of measurement error. Must be `TRUE`.
#' @param names Optional character vector of unique, non-empty column names,
#'   one per observed channel.
#' @returns An object of class `obs_traj`: a list with the time vector `t`, the
#'   observation matrix `x`, the step `dt`, the observed dimension `k` and the
#'   flag `noise_free`.
#'
#' @seealso [as_obs()], [aci_filter()]
#'
#' @examples
#' observed_trajectory(t = seq(0, 1, by = 0.1),
#'                     x = matrix(rnorm(11), ncol = 1))
#'
#' @export
observed_trajectory <- function(t, x, noise_free = TRUE, names = NULL) {
  x <- as.matrix(x)
  if (!is.numeric(t) || !is.numeric(x))
    aci_abort("aci_error_obs_contract", "t and x must be numeric.")
  if (length(t) != nrow(x))
    aci_abort("aci_error_dims", "length(t) must equal nrow(x).")
  if (ncol(x) < 1L)
    aci_abort("aci_error_dims", "x must contain at least one observed column.")
  if (any(!is.finite(t)) || any(!is.finite(x)))
    aci_abort("aci_error_obs_contract", "Non-finite values in observations.")
  dtv <- diff(t)
  if (length(dtv) < 1 || any(dtv <= 0))
    aci_abort("aci_error_obs_contract", "t must be strictly increasing.")
  if (max(abs(dtv - dtv[1])) > 1e-8 * max(abs(dtv[1]), 1e-12))
    aci_abort("aci_error_obs_contract",
      paste("Observations must lie on a uniform time grid. Resample or subset",
            "the record onto one before constructing the trajectory;",
            "interpolation onto a uniform grid does not create independent",
            "observations and does not remove observation error."))
  if (!isTRUE(noise_free))
    aci_abort("aci_error_obs_contract",
      paste("This release takes the observed path as noise-free",
            "(noise_free = TRUE); observation error is outside its scope.",
            "The model's process diffusion is not sensor variance and cannot",
            "stand in for it."))
  if (!is.null(names)) {
    if (!is.character(names) || length(names) != ncol(x) || anyNA(names) ||
        any(!nzchar(names)) || anyDuplicated(names))
      aci_abort("aci_error_dims", "names must contain one unique non-empty name per observed column.")
    colnames(x) <- names
  }
  structure(list(t = as.numeric(t), x = x, dt = dtv[1], k = ncol(x),
                 noise_free = TRUE),
            class = "obs_traj")
}


#' Coerce to an observed trajectory
#'
#' Generic converting the supported observation representations to an
#' `obs_traj` object.
#'
#' @param x Object to coerce: an `obs_traj`, a numeric matrix, or a simulation
#'   of class `aci_sim`.
#' @param ... Arguments passed to methods.
#' @returns An object of class `obs_traj`; see [observed_trajectory()].
#'
#' @seealso [observed_trajectory()]
#'
#' @examples
#' m <- aci_dyad_model()
#' sim <- simulate(m, seed = 1, t_end = 2, dt = 0.01)
#' ob <- as_obs(sim)
#' as_obs(sim)
#'
#' @export
as_obs <- function(x, ...) UseMethod("as_obs")


#' @describeIn as_obs Returns an existing `obs_traj` unchanged, without
#'   revalidating its fields. To change the observations, build a new record
#'   with [observed_trajectory()] instead of modifying an existing object.
#' @export
as_obs.obs_traj <- function(x, ...) x


#' @describeIn as_obs Builds a uniform grid from `dt` and `t0` for a matrix of
#'   observations.
#' @param dt Positive 1-length numeric step used to build the time grid.
#' @param t0 1-length numeric time of the first observation.
#' @export
as_obs.matrix <- function(x, dt = 1, t0 = 0, ...) {
  if (length(list(...)))
    aci_abort("aci_error_dims", "Unused arguments were supplied while coercing a matrix observation.")
  if (!is.numeric(dt) || length(dt) != 1L || !is.finite(dt) || dt <= 0 ||
      !is.numeric(t0) || length(t0) != 1L || !is.finite(t0))
    aci_abort("aci_error_obs_contract",
              "dt must be one finite positive value and t0 one finite value.")
  observed_trajectory(t0 + dt * (seq_len(nrow(x)) - 1), x)
}


#' @describeIn as_obs Extracts the observation component of a simulation.
#' @export
as_obs.aci_sim <- function(x, ...) x$obs


#' Print an observed trajectory
#'
#' @param x An `obs_traj` object.
#' @param ... Ignored, for consistency with the generic.
#' @returns `x`, invisibly; called for the printed output.
#' @export
print.obs_traj <- function(x, ...) {
  cat(sprintf("<obs_traj> k = %d, N+1 = %d, dt = %g, span [%g, %g]\n",
              x$k, length(x$t), x$dt, x$t[1], x$t[length(x$t)]))
  invisible(x)
}


#' Coerce an observed trajectory to a data frame
#'
#' @param x An `obs_traj` object.
#' @param ... Ignored, for consistency with the generic.
#' @returns A data frame in long form with columns `t`, `var` and `value`.
#' @export
as.data.frame.obs_traj <- function(x, ...) {
  nm <- colnames(x$x) %||% paste0("x", seq_len(x$k))
  data.frame(t = rep(x$t, x$k), var = rep(nm, each = length(x$t)),
             value = as.vector(x$x))
}
