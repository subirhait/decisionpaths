#' Describe Decision Paths
#'
#' Computes per-unit path descriptors from a \code{decision_path} object,
#' including dosage, switching rate, onset, duration, and longest run.
#' Returns a flat tibble with one row per unit, so that all descriptors are
#' directly accessible as columns (e.g. \code{desc$dosage}).
#'
#' Descriptors are computed on the unit's schedule-aligned path (see
#' \code{\link{dp_build}}). A scheduled wave is missing when the unit has no
#' row at that time or its decision is \code{NA}. The \code{gaps} argument sets
#' how missing waves enter the switching rate and the longest run:
#' \code{"skip"} treats the observed decisions as consecutive, so
#' \code{1-NA-1} is one run of length 2; \code{"break"} uses only transitions
#' between adjacent scheduled waves that are both observed, so \code{1-NA-1}
#' has no observed transition and two runs of length 1.
#'
#' Whether a unit was ever assigned is classified as \code{"assigned"} (at
#' least one observed decision = 1), \code{"never"} (every at-risk wave
#' observed and all decisions 0), \code{"unknown"} (no observed 1 but at
#' least one missing at-risk wave), or \code{"not_at_risk"} (no at-risk wave
#' at all). Waves where the unit was not at risk (see \code{eligible} in
#' \code{\link{dp_build}}) do not make a unit unknown. Units that are not at
#' risk in any wave are left out of every share of units in
#' \code{\link{dp_equity}} and \code{\link{dp_sensitivity}}.
#'
#' @param x A \code{decision_path} object from \code{\link{dp_build}}.
#' @param by Optional character string naming a group variable. Defaults to
#'   \code{x$group_var} if set in \code{\link{dp_build}}. The unit's group
#'   value is stored in the \code{group} column.
#' @param gaps How missing scheduled waves are handled: \code{"skip"}
#'   (default) or \code{"break"}. See Details.
#'
#' @return A tibble of class \code{dp_describe} with one row per unit and
#'   columns:
#' \describe{
#'   \item{id}{Unit identifier (column name matches original data).}
#'   \item{n_periods}{Number of rows (waves present in the data) for this
#'     unit.}
#'   \item{n_at_risk}{Number of scheduled waves at which the unit was at risk
#'     (all of them unless \code{eligible} was given to \code{\link{dp_build}}).}
#'   \item{n_observed}{Number of at-risk waves with an observed decision.}
#'   \item{n_missing}{Number of at-risk waves without an observed decision.}
#'   \item{ever_status}{\code{"assigned"}, \code{"never"},
#'     \code{"unknown"}, or \code{"not_at_risk"}; see Details.}
#'   \item{treatment_count}{Number of waves with decision = 1.}
#'   \item{dosage}{Proportion of non-missing waves with decision = 1.}
#'   \item{switching_rate}{Share of counted transitions in which the decision
#'     changed (NA if there is no transition to count; see \code{gaps}).}
#'   \item{onset}{Time of the first observed decision = 1, in the class of the
#'     time column (NA if none observed).}
#'   \item{duration}{Number of observed waves with decision = 1.}
#'   \item{longest_run}{Length of the longest uninterrupted run of
#'     decision = 1 (see \code{gaps}).}
#'   \item{path}{Schedule-aligned decision sequence, e.g. \code{"0-1-NA-0"}.}
#'   \item{group}{Group value (NA if no group variable supplied).}
#' }
#'
#' @examples
#' dat <- data.frame(
#'   id       = c(1, 1, 2, 2),
#'   time     = c(1, 2, 1, 2),
#'   decision = c(0, 1, 1, 0)
#' )
#' dp   <- dp_build(dat, id, time, decision)
#' desc <- dp_describe(dp)
#' desc$dosage
#' desc$path
#'
#' # A missing middle wave: does it break the run?
#' dat2 <- data.frame(id = 1, time = 1:3, decision = c(1, NA, 1))
#' dp2  <- dp_build(dat2, id, time, decision)
#' dp_describe(dp2, gaps = "skip")$longest_run
#' dp_describe(dp2, gaps = "break")$longest_run
#'
#' @export
dp_describe <- function(x, by = NULL, gaps = c("skip", "break")) {

  if (!inherits(x, "decision_path")) {
    cli::cli_abort(
      "{.arg x} must be a {.cls decision_path} object from {.fn dp_build}."
    )
  }
  gaps <- .dp_check_gaps(gaps)

  grp_var <- if (!is.null(by)) by else x$group_var
  gr      <- .dp_grid(x)
  M       <- gr$M
  sched   <- gr$schedule
  grp     <- .dp_unit_group(x, grp_var)
  rows    <- lapply(seq_len(nrow(M)), function(i) M[i, ])

  stats <- do.call(rbind, lapply(rows, .dp_switch_stats, gaps = gaps))

  onset_idx <- vapply(rows, function(g) {
    w <- which(g == 1L)
    if (length(w) == 0L) NA_integer_ else w[1L]
  }, integer(1))

  longest_run <- vapply(rows, function(g) {
    v <- if (gaps == "skip") g[!is.na(g)] else ifelse(is.na(g), -1L, g)
    if (length(v) == 0L) return(0L)
    r <- rle(v)
    runs1 <- r$lengths[r$values == 1L]
    if (length(runs1) == 0L) 0L else as.integer(max(runs1))
  }, integer(1))

  n_obs  <- as.integer(stats[, "n"])
  n_ones <- as.numeric(stats[, "k"])
  n_elig <- as.integer(rowSums(gr$eligible))
  n_miss <- as.integer(rowSums(gr$eligible & is.na(M)))
  ever   <- ifelse(n_elig == 0L, "not_at_risk",
            ifelse(n_ones > 0, "assigned",
                   ifelse(n_miss == 0L, "never", "unknown")))

  out <- tibble::tibble(
    id              = gr$ids,
    n_periods       = as.integer(rowSums(gr$present)),
    n_at_risk       = n_elig,
    n_observed      = n_obs,
    n_missing       = n_miss,
    ever_status     = ever,
    treatment_count = n_ones,
    dosage          = ifelse(n_obs > 0L, n_ones / pmax(n_obs, 1L), NA_real_),
    switching_rate  = unname(stats[, "rate"]),
    onset           = sched[onset_idx],
    duration        = n_ones,
    longest_run     = longest_run,
    path            = unname(x$path_strings %||% apply(M, 1L, function(g) {
      .dp_path_string(g)
    })),
    group           = grp
  )

  names(out)[names(out) == "id"] <- x$id_var
  attr(out, "group_var") <- if (!is.null(grp_var) && grp_var %in% names(x$paths)) grp_var else NULL
  attr(out, "gaps") <- gaps
  class(out) <- c("dp_describe", class(out))
  out
}


#' @export
print.dp_describe <- function(x, ...) {
  cli::cli_h2("Decision Path Descriptors")
  st <- table(factor(x$ever_status,
                     levels = c("assigned", "never", "unknown", "not_at_risk")))
  cli::cli_verbatim(c(
    sprintf("Units              : %d", nrow(x)),
    sprintf("Ever assigned      : %d assigned, %d never, %d unknown",
            st[["assigned"]], st[["never"]], st[["unknown"]]),
    if (st[["not_at_risk"]] > 0)
      sprintf("Not at risk        : %d unit(s) with no at-risk wave", st[["not_at_risk"]]),
    sprintf("Mean dosage        : %.3f", mean(x$dosage, na.rm = TRUE)),
    sprintf("Mean switching rate: %.3f (gaps = \"%s\")",
            mean(x$switching_rate, na.rm = TRUE), attr(x, "gaps") %||% "skip"),
    sprintf("Mean duration      : %.3f", mean(x$duration, na.rm = TRUE)),
    sprintf("Unique paths       : %d", length(unique(x$path)))
  ))
  if ("group" %in% names(x) && !all(is.na(x$group))) {
    cli::cli_h3("Mean dosage by group:")
    grp_means <- tapply(x$dosage, x$group, mean, na.rm = TRUE)
    print(round(sort(grp_means, decreasing = TRUE), 3))
  }
  invisible(x)
}

#' @export
summary.dp_describe <- function(object, ...) print(object, ...)
