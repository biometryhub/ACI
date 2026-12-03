################################################################################
## aci-realiser-cache.R - one realisation of a closure model per grid
################################################################################

# A model supplied as coefficient closures is realised on the observed grid by
# .realise_cgns_grid_once(), one closure call per grid point per coefficient.
# Library models can evaluate whole arrays through a constructor-supplied
# function. For other models, the cache lets the filter, smoother, online
# smoother and range reuse coefficients already evaluated for the same model,
# observation times and observed values.
#
# The key is the model object, observation times and values. identical() compares
# the closures' formals and bodies and requires the same enclosing
# environments, so two models built from the same expressions in different
# calls do not collide. What identical() cannot see is a value the closures
# read from their environment that moved after the realisation was stored,
# so a hit is confirmed by re-evaluating the coefficients at three grid
# points, the first, the middle and the last, and comparing bit for bit with
# the stored arrays there. Storing an entry evaluates no closure, so the
# generic route keeps its contract of one evaluation per grid point. A
# captured value that changes the coefficients at a probe point invalidates
# the entry. A change visible only away from those points is not detected.
# Model coefficients must remain fixed deterministic functions: rebuild the
# model after changing a parameter instead of modifying its environment.
# Disabling the cache does not remove that requirement.

.realise_cache <- new.env(parent = emptyenv())
.realise_cache$entries <- list()
.realise_cache_size <- 4L


#' The probe indices of a grid (internal)
#'
#' @param n1 Number of grid points.
#' @returns The first, middle and last index, without repeats.
#' @noRd
.realise_probe_index <- function(n1) unique(c(1L, (n1 + 1L) %/% 2L, n1))


#' Evaluate the coefficients at the probe points of a grid (internal)
#'
#' @param model A `cgns_model`.
#' @param obs An `obs_traj`.
#' @returns One plain numeric vector per probe point, the coefficients in the
#'   order `Lx`, `fx`, `Ly`, `fy`, `gxx`, `gyy`, `gyx`, column-major.
#' @noRd
.realise_probe_eval <- function(model, obs) {
  lapply(.realise_probe_index(length(obs$t)), function(j) {
    co <- eval_coefs(model, obs$t[j], obs$x[j, ])
    c(as.vector(co$Lx), as.vector(co$fx), as.vector(co$Ly), as.vector(co$fy),
      as.vector(co$gxx), as.vector(co$gyy), as.vector(co$gyx))
  })
}


#' Read the probe points back from realised arrays (internal)
#'
#' The same vectors as `.realise_probe_eval()` would produce, taken from the
#' arrays a realisation stored, so that storing an entry evaluates no closure.
#'
#' @param full Realised coefficient arrays.
#' @param n1 Number of grid points.
#' @returns One plain numeric vector per probe point.
#' @noRd
.realise_probe_stored <- function(full, n1) {
  lapply(.realise_probe_index(n1), function(j) {
    c(as.vector(full$Lx[, , j]), as.vector(full$fx[j, ]),
      as.vector(full$Ly[, , j]), as.vector(full$fy[j, ]),
      as.vector(full$gxx[, , j]), as.vector(full$gyy[, , j]),
      as.vector(full$gyx[, , j]))
  })
}


#' Empty the realisation cache (internal)
#'
#' @returns `NULL`, invisibly.
#' @noRd
.realise_cache_clear <- function() {
  .realise_cache$entries <- list()
  invisible(NULL)
}


#' Realise a closure model on a grid, reusing a stored realisation (internal)
#'
#' Returns the arrays `.realise_cgns_grid_once()` would return for this model
#' and observations. When the model, times and observed values match a stored
#' entry and its coefficients still match at the probe points, the
#' stored arrays are returned without re-evaluating the entire grid. Otherwise
#' the grid is realised afresh and the result stored, displacing the least
#' recently used entry once `.realise_cache_size` are held. The option
#' `aci.realiser_cache` set to `FALSE` bypasses the cache entirely.
#'
#' The probe is the first, middle and last grid point, compared bit for bit.
#' It detects a captured parameter whose change shows at any of those three
#' points; a change visible only away from all three is not detected. That
#' probe does not validate arbitrary changes to a function's environment.
#' Coefficients must remain fixed deterministic functions for the model's
#' lifetime: rebuild the model with [aci_model()] after changing a parameter.
#'
#' @param model A `cgns_model`.
#' @param obs An `obs_traj` with the model's observed dimension.
#' @returns Realised coefficient arrays, as from `.realise_cgns_grid_once()`,
#'   carrying the unconditioned precision path as the attribute `gxx_weight`
#'   whenever the cache is in use.
#' @noRd
.realise_cgns_grid_cached <- function(model, obs) {
  if (!isTRUE(getOption("aci.realiser_cache", TRUE)))
    return(.realise_cgns_grid_once(model, obs))
  entries <- .realise_cache$entries
  for (i in seq_along(entries)) {
    e <- entries[[i]]
    same <- identical(e$model, model) && identical(e$t, obs$t) &&
      identical(e$x, obs$x)
    if (!same) next
    if (identical(.realise_probe_eval(model, obs), e$probes)) {
      .realise_cache$entries <- c(list(e), entries[-i])
      return(e$full)
    }
    entries <- entries[-i]
    break
  }
  full <- .realise_cgns_grid_once(model, obs)
  ## The unconditioned precision path is a pure function of these arrays, so
  ## it is realised once with them; the conditioned routes derive their own.
  attr(full, "gxx_weight") <- .compiled_precision_path(
    full$gxx, length(obs$t) - 1L, tgrid = obs$t
  )
  entry <- list(model = model, t = obs$t, x = obs$x,
                probes = .realise_probe_stored(full, length(obs$t)),
                full = full)
  kept <- c(list(entry), entries)
  .realise_cache$entries <- utils::head(kept, .realise_cache_size)
  full
}
