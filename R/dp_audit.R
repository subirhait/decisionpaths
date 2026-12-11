#' Run a Decision Path Audit
#'
#' Produces an integrated audit summary: decision prevalence over time, path
#' descriptors, the Decision Reliability Index (DRI) with chance-corrected
#' persistence, Shannon path entropy, and optional subgroup equity
#' diagnostics.
#'
#' @param x A \code{decision_path} object from \code{\link{dp_build}}.
#' @param group Optional character string naming a group variable for
#'   stratified DRI and equity diagnostics. Defaults to the group variable
#'   supplied to \code{\link{dp_build}}. The variable must exist in the
#'   original data passed to \code{dp_build}. If the variable is not found
#'   in the path data, a warning is issued and equity diagnostics are skipped.
#' @param ci,R,conf Passed to \code{\link{dp_dri}} to request cluster-bootstrap
#'   intervals for the DRI and persistence.
#' @param gaps How missing scheduled waves are handled: \code{"skip"}
#'   (default) or \code{"break"}. Passed to \code{\link{dp_describe}},
#'   \code{\link{dp_dri}}, and \code{\link{dp_equity}}.
#' @param wave_benchmark,n_sim Passed to \code{\link{dp_dri}} to request the
#'   wave-adjusted persistence benchmark.
#'
#' @return An object of class \code{dp_audit}, a named list with components:
#' \describe{
#'   \item{prevalence}{Tibble with one row per scheduled wave: units with an
#'     observed decision (\code{n}), at-risk units missing
#'     (\code{n_missing}), units not at risk (\code{n_not_at_risk}), the
#'     share assigned among observed units (\code{prevalence}), and bounds on
#'     the share assigned among all at-risk units (\code{prev_lower} counts
#'     every missing unit as not assigned, \code{prev_upper} as assigned).}
#'   \item{descriptors}{Output of \code{\link{dp_describe}}.}
#'   \item{initiation}{Output of \code{\link{dp_initiation}}.}
#'   \item{dri}{Output of \code{\link{dp_dri}}.}
#'   \item{entropy}{Output of \code{\link{dp_entropy}}.}
#'   \item{equity}{Output of \code{\link{dp_equity}}, or \code{NULL} if no
#'     group variable is supplied or found.}
#'   \item{group}{The group variable name used (or \code{NULL}).}
#' }
#'
#' @examples
#' dat <- data.frame(
#'   id       = c(1, 1, 1, 2, 2, 2),
#'   time     = c(1, 2, 3, 1, 2, 3),
#'   decision = c(0, 1, 1, 1, 1, 0)
#' )
#' dp  <- dp_build(dat, id, time, decision)
#' aud <- dp_audit(dp)
#' print(aud)
#'
#' @export
dp_audit <- function(x, group = NULL, ci = FALSE, R = 999L, conf = 0.95,
                     gaps = c("skip", "break"), wave_benchmark = FALSE,
                     n_sim = 1000L) {

  if (!inherits(x, "decision_path")) {
    cli::cli_abort(
      "{.arg x} must be a {.cls decision_path} object from {.fn dp_build}."
    )
  }

  # ── Validate group variable ───────────────────────────────────────────────
  gaps <- .dp_check_gaps(gaps)
  if (is.null(group)) group <- x$group_var
  grp <- NULL
  if (!is.null(group)) {
    if (!is.character(group) || length(group) != 1L) {
      cli::cli_abort("{.arg group} must be a single character string.")
    }
    if (group %in% names(x$paths)) {
      grp <- group
    } else {
      cli::cli_warn(c(
        "!" = "Group variable {.val {group}} not found in path data.",
        "i" = "Equity diagnostics will be skipped.",
        "i" = "Supply the group variable via {.arg group} in {.fn dp_build} to enable equity analysis."
      ))
    }
  }

  # ── Step 1: Prevalence over time ──────────────────────────────────────────
  gr <- .dp_grid(x)
  n_obs_w  <- colSums(!is.na(gr$M))
  n_pos_w  <- colSums(gr$M, na.rm = TRUE)
  n_miss_w <- colSums(gr$eligible & is.na(gr$M))
  n_risk_w <- n_obs_w + n_miss_w
  prevalence <- tibble::tibble(
    time       = gr$schedule,
    n          = as.integer(n_obs_w),
    n_missing  = as.integer(n_miss_w),
    n_not_at_risk = as.integer(colSums(!gr$eligible)),
    prevalence = ifelse(n_obs_w > 0, n_pos_w / pmax(n_obs_w, 1), NA_real_),
    prev_lower = ifelse(n_risk_w > 0, n_pos_w / pmax(n_risk_w, 1), NA_real_),
    prev_upper = ifelse(n_risk_w > 0, (n_pos_w + n_miss_w) / pmax(n_risk_w, 1), NA_real_)
  )
  names(prevalence)[1L] <- x$time_var

  # ── Step 2: Path descriptors ──────────────────────────────────────────────
  desc <- dp_describe(x, by = grp, gaps = gaps)
  ini  <- dp_initiation(x, by = grp)

  # ── Step 3: Decision Reliability Index ───────────────────────────────────
  dri <- dp_dri(x, by = grp, ci = ci, R = R, conf = conf, gaps = gaps,
                wave_benchmark = wave_benchmark, n_sim = n_sim)

  # ── Step 4: Entropy ───────────────────────────────────────────────────────
  ent <- dp_entropy(x, by = grp)

  # ── Step 5: Equity diagnostics (only if group found) ─────────────────────
  eq <- if (!is.null(grp)) {
    tryCatch(
      dp_equity(x, group = grp, gaps = gaps),
      error = function(e) {
        cli::cli_warn(c(
          "!" = "Equity diagnostics failed: {conditionMessage(e)}",
          "i" = "Returning NULL for equity component."
        ))
        NULL
      }
    )
  } else {
    NULL
  }

  # ── Assemble output ───────────────────────────────────────────────────────
  structure(
    list(
      prevalence  = prevalence,
      descriptors = desc,
      initiation  = ini,
      dri         = dri,
      entropy     = ent,
      equity      = eq,
      group       = grp
    ),
    class = c("dp_audit", "list")
  )
}


#' @export
print.dp_audit <- function(x, ...) {
  cli::cli_h1("Longitudinal Treatment Path Audit")

  cli::cli_h2("Step 1 \u2014 Prevalence Over Time")
  print(x$prevalence, n = Inf)

  cli::cli_h2("Step 2 \u2014 Path Descriptors and Initiation")
  print(x$descriptors)
  if (!is.null(x$initiation)) print(x$initiation)

  cli::cli_h2("Step 3 \u2014 Decision Reliability Index")
  print(x$dri)

  cli::cli_h2("Step 4 \u2014 Entropy")
  print(x$entropy)

  if (!is.null(x$equity)) {
    cli::cli_h2("Step 5 \u2014 Equity Diagnostics")
    print(x$equity)
  } else if (!is.null(x$group)) {
    cli::cli_inform(c("i" = "Equity diagnostics not available."))
  }

  invisible(x)
}

#' @export
summary.dp_audit <- function(object, ...) {
  cli::cli_h1("Longitudinal Treatment Path Audit \u2014 Summary")
  cli::cli_ul(c(
    "Units        : {nrow(object$descriptors)}",
    "DRI          : {round(object$dri$DRI, 3)}",
    "Persistence  : {round(object$dri$persistence, 3)}",
    "Entropy H    : {round(object$entropy$entropy, 3)} bits",
    "Unique paths : {object$entropy$n_unique_paths}",
    "Group        : {if (is.null(object$group)) 'none' else object$group}",
    "Equity       : {if (is.null(object$equity)) 'not computed' else 'computed'}"
  ))
  invisible(object)
}
