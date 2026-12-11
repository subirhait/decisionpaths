#' Compare Decision-Path Descriptors Across Groups
#'
#' Summarizes decision exposure and stability by group and compares each
#' group with a reference group using standardized mean differences (SMDs).
#'
#' The SMD for a metric is the difference in group means divided by the
#' square root of the average of the two group variances. Onset is averaged
#' only over units with an observed decision = 1 (Date onsets are compared in
#' days).
#'
#' \strong{Ever assigned.} Each unit is \code{assigned} (an observed
#' decision = 1), \code{never} (all at-risk waves observed, all 0),
#' \code{unknown} (no observed 1 but at least one missing at-risk wave), or
#' \code{not_at_risk} (no at-risk wave; see \code{\link{dp_describe}}). A
#' unit with missing waves cannot be counted as never assigned. Units not at
#' risk in any wave are left out of the shares: the denominator is
#' \code{n_eligible}, the units with at least one at-risk wave, as in
#' \code{\link{dp_sensitivity}}. Over the scheduled audit window, the share of the group
#' ever assigned therefore lies between \code{prop_ever_lower} (all unknown
#' units never assigned) and \code{prop_ever_upper} (all unknown units
#' assigned). \code{prop_ever_known} is the share among units whose status is
#' known; it equals the group share only if status is missing at random.
#'
#' @param x A \code{decision_path} object from \code{\link{dp_build}}.
#' @param group Character string naming the grouping variable. Defaults to
#'   the group variable supplied to \code{\link{dp_build}}.
#' @param ref Optional reference level. Defaults to the first group level
#'   (the first factor level, or the first value in sorted order).
#' @param gaps How missing scheduled waves are handled in switching rates:
#'   \code{"skip"} (default) or \code{"break"}. See \code{\link{dp_describe}}.
#'
#' @return A list of class \code{dp_equity} with components:
#' \describe{
#'   \item{summary}{Tibble with one row per group: number of units
#'     (\code{n}); units with at least one at-risk wave
#'     (\code{n_eligible}, the denominator of the shares) and with none
#'     (\code{n_not_at_risk}); counts \code{n_assigned},
#'     \code{n_never}, and \code{n_unknown}; \code{prop_ever_lower},
#'     \code{prop_ever_upper}, and \code{prop_ever_known}; mean dosage,
#'     switching rate, onset, and duration; the DRI; and chance-corrected
#'     persistence (see \code{\link{dp_dri}}).}
#'   \item{smd_table}{Tibble of comparisons with the reference group: metric,
#'     group and reference means, difference, and SMD.}
#'   \item{ref_level}{The reference level used.}
#'   \item{group_var}{The grouping variable name.}
#' }
#'
#' @examples
#' dat <- data.frame(
#'   id       = rep(1:6, each = 3),
#'   time     = rep(1:3, times = 6),
#'   decision = c(0, 1, 1,  1, 1, 0,  0, 0, 0,
#'                1, 1, 1,  0, 1, 0,  1, 0, 1),
#'   ses      = rep(c("Low", "High"), each = 9)
#' )
#' dp <- dp_build(dat, id, time, decision, group = ses)
#' eq <- dp_equity(dp, group = "ses", ref = "Low")
#' eq$summary
#' eq$smd_table
#'
#' @export
dp_equity <- function(x, group = NULL, ref = NULL, gaps = c("skip", "break")) {

  if (!inherits(x, "decision_path")) {
    cli::cli_abort(
      "{.arg x} must be a {.cls decision_path} object from {.fn dp_build}."
    )
  }

  gaps <- .dp_check_gaps(gaps)
  if (is.null(group)) group <- x$group_var
  if (is.null(group)) {
    cli::cli_abort(c(
      "No grouping variable supplied.",
      "i" = "Pass {.arg group}, or set {.arg group} in {.fn dp_build}."
    ))
  }
  if (!is.character(group) || length(group) != 1L) {
    cli::cli_abort("{.arg group} must be a single character string.")
  }
  if (!group %in% names(x$paths)) {
    cli::cli_abort("Group variable {.var {group}} not found in the path data.")
  }

  desc <- dp_describe(x, by = group, gaps = gaps)
  desc <- desc[!is.na(desc$group), ]

  raw_vals <- x$paths[[group]]
  levs <- if (is.factor(raw_vals)) {
    intersect(levels(raw_vals), as.character(unique(desc$group)))
  } else {
    sort(unique(as.character(desc$group)))
  }
  if (length(levs) < 2L) {
    cli::cli_abort("{.var {group}} must have at least two observed groups.")
  }
  if (is.null(ref)) ref <- levs[1L]
  ref <- as.character(ref)
  if (!ref %in% levs) {
    cli::cli_abort("Reference level {.val {ref}} not found in {.var {group}}.")
  }

  g_chr <- as.character(desc$group)
  .m <- function(v) { m <- mean(v, na.rm = TRUE); if (is.nan(m)) NA_real_ else m }

  dri <- dp_dri(x, by = group, gaps = gaps)$by_group
  is_date <- inherits(desc$onset, "Date")
  dri_g <- as.character(dri[[group]])

  summ <- do.call(rbind, lapply(levs, function(g) {
    sub <- desc[g_chr == g, ]
    st  <- sub$ever_status
    n_el <- sum(st != "not_at_risk")
    n_as <- sum(st == "assigned"); n_nv <- sum(st == "never")
    n_uk <- sum(st == "unknown")
    data.frame(
      group          = g,
      n              = nrow(sub),
      n_eligible     = n_el,
      n_not_at_risk  = nrow(sub) - n_el,
      n_assigned     = n_as,
      n_never        = n_nv,
      n_unknown      = n_uk,
      prop_ever_lower = if (n_el > 0) n_as / n_el else NA_real_,
      prop_ever_upper = if (n_el > 0) (n_as + n_uk) / n_el else NA_real_,
      prop_ever_known = if (n_as + n_nv > 0) n_as / (n_as + n_nv) else NA_real_,
      mean_dosage    = .m(sub$dosage),
      mean_switching = .m(sub$switching_rate),
      mean_onset     = .m(as.numeric(sub$onset)),
      mean_duration  = .m(sub$duration),
      DRI            = dri$DRI[dri_g == g],
      persistence    = dri$persistence[dri_g == g],
      stringsAsFactors = FALSE
    )
  }))
  if (is_date) summ$mean_onset <- as.Date(summ$mean_onset, origin = "1970-01-01")
  names(summ)[1L] <- group
  summ <- tibble::as_tibble(summ)

  metrics <- c("dosage", "switching_rate", "onset", "duration")
  ref_sub <- desc[g_chr == ref, ]
  smd <- do.call(rbind, lapply(setdiff(levs, ref), function(g) {
    sub <- desc[g_chr == g, ]
    do.call(rbind, lapply(metrics, function(m) {
      a  <- as.numeric(sub[[m]]);     a <- a[!is.na(a)]
      b  <- as.numeric(ref_sub[[m]]); b <- b[!is.na(b)]
      ma <- if (length(a)) mean(a) else NA_real_
      mb <- if (length(b)) mean(b) else NA_real_
      va <- if (length(a) > 1L) stats::var(a) else NA_real_
      vb <- if (length(b) > 1L) stats::var(b) else NA_real_
      sd <- sqrt((va + vb) / 2)
      data.frame(
        comparison = paste(g, "vs", ref),
        metric     = m,
        mean_group = ma,
        mean_ref   = mb,
        difference = ma - mb,
        smd        = if (is.na(sd) || sd == 0) NA_real_ else (ma - mb) / sd,
        stringsAsFactors = FALSE
      )
    }))
  }))

  structure(
    list(
      summary   = summ,
      smd_table = tibble::as_tibble(smd),
      ref_level = ref,
      group_var = group
    ),
    class = c("dp_equity", "list")
  )
}


#' @export
print.dp_equity <- function(x, ...) {
  cli::cli_h2("Equity Diagnostics by {x$group_var}")
  print(x$summary, n = Inf, width = Inf)
  if ("n_not_at_risk" %in% names(x$summary) && any(x$summary$n_not_at_risk > 0)) {
    cli::cli_alert_info(
      "{sum(x$summary$n_not_at_risk)} unit(s) are not at risk in any wave and are left out of the shares ever assigned."
    )
  }
  if (any(x$summary$n_unknown > 0)) {
    cli::cli_alert_info(
      "{sum(x$summary$n_unknown)} unit(s) have missing waves and no observed assignment; the share ever assigned is bounded by prop_ever_lower and prop_ever_upper."
    )
  }
  cli::cli_h3("Standardized mean differences (reference: {x$ref_level})")
  print(x$smd_table, n = Inf)
  invisible(x)
}
