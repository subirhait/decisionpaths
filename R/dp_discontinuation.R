#' Time to Treatment Discontinuation
#'
#' Estimates how long units stay on treatment once they start: the share
#' still on treatment a given number of periods after their first observed
#' treated period. This is the persistence curve of pharmacoepidemiology
#' (Kaplan-Meier on time since start), adapted to person-period data with
#' unknown periods.
#'
#' Time 0 is a unit's first observed treated, at-risk period. The unit
#' discontinues at time \eqn{t} when the period \eqn{t} after the start
#' begins a run of more than \code{grace} consecutive observed untreated
#' periods. Shorter runs of untreated periods between treated ones are
#' bridged and count as time on treatment, as with a permissible gap. A
#' period that is not at risk (see \code{eligible} in \code{\link{dp_build}})
#' or the end of the schedule censors the unit after its last period known
#' to be on treatment.
#'
#' An unknown period is handled by \code{unknown}. \code{"censor"} (the
#' default) stops follow-up there, which is unbiased only if unknown
#' periods are unrelated to stopping. \code{"stop"} treats it as untreated
#' and \code{"continue"} as treated. These are three sensitivity scenarios,
#' not bounds: each changes which units remain in the risk set, so the
#' three curves need not be ordered, and the true curve need not lie
#' between any two of them. Report all three when unknown periods are
#' common.
#'
#' A unit treated in its first at-risk period may have started before
#' entry, so its time on treatment is longer than observed;
#' \code{new_users = TRUE} drops such units. Units whose first observed
#' treated period follows an unknown period may also have started earlier;
#' they are counted in the attribute \code{n_uncertain_start}.
#'
#' With \eqn{d_t} discontinuations among \eqn{n_t} units still followed at
#' time \eqn{t}, the share on treatment is \eqn{S_t = \prod_{s \le t}(1 -
#' d_s / n_s)}, with Greenwood intervals on the log(-log) scale. Where no
#' unit is still followed (\eqn{n_t = 0}), \eqn{S_t} is not estimable and
#' is \code{NA}, rather than carried forward: the data say nothing about
#' persistence beyond the last period anyone was followed. A group with no
#' starters therefore has \code{NA} throughout, not a persistence of 1.
#'
#' @param x A \code{decision_path} object from \code{\link{dp_build}}.
#' @param by Optional group variable name. Defaults to \code{x$group_var}.
#' @param grace Number of consecutive untreated periods allowed without
#'   counting as discontinuation. Default 0.
#' @param unknown How unknown periods are handled: \code{"censor"},
#'   \code{"stop"}, or \code{"continue"}.
#' @param new_users Logical. Drop units treated in their first at-risk
#'   period? Default \code{FALSE}.
#' @param conf Confidence level for pointwise intervals. Default 0.95.
#'
#' @return A tibble of class \code{dp_discontinuation} with one row per
#'   group and time since start (1, 2, ... periods): \code{n_risk},
#'   \code{n_event} (discontinuations), \code{n_censor}, \code{on_treatment}
#'   (the share still on treatment), \code{lower}, and \code{upper}.
#'   Attributes give the number of starters, \code{n_uncertain_start},
#'   \code{n_censored_unknown} (units censored at an unknown period),
#'   \code{grace}, \code{unknown}, and \code{conf}.
#'
#' @references
#' Andrade, S. E., Kahler, K. H., Frech, F., & Chan, K. A. (2006). Methods
#' for evaluation of medication adherence and persistence using automated
#' databases. \emph{Pharmacoepidemiology and Drug Safety}, 15(8), 565--574.
#' \doi{10.1002/pds.1230}
#'
#' @examples
#' dat <- data.frame(
#'   id   = rep(1:5, each = 6),
#'   wk   = rep(1:6, 5),
#'   rx   = c(1, 1, 0, 0, 0, 0,   0, 1, 1, 1, 1, 1,   1, 0, 1, 1, 0, 0,
#'            1, 1, NA, NA, 1, 1,  0, 0, 1, 1, 1, 0)
#' )
#' dp <- dp_build(dat, id, wk, rx)
#' dp_discontinuation(dp)
#' dp_discontinuation(dp, grace = 1)
#' dp_discontinuation(dp, unknown = "stop")
#'
#' @export
dp_discontinuation <- function(x, by = NULL, grace = 0,
                               unknown = c("censor", "stop", "continue"),
                               new_users = FALSE, conf = 0.95) {
  if (!inherits(x, "decision_path")) {
    cli::cli_abort("{.arg x} must be a {.cls decision_path} object from {.fn dp_build}.")
  }
  unknown <- match.arg(unknown)
  if (!is.numeric(grace) || length(grace) != 1L || grace < 0 || grace != round(grace)) {
    cli::cli_abort("{.arg grace} must be a whole number of periods, 0 or more.")
  }
  if (!is.numeric(conf) || length(conf) != 1L || conf <= 0 || conf >= 1) {
    cli::cli_abort("{.arg conf} must be a single number between 0 and 1.")
  }
  grp_var <- if (!is.null(by)) by else x$group_var
  gr <- .dp_grid(x)
  M  <- gr$M; E <- gr$eligible; Tn <- ncol(M)
  grp <- .dp_unit_group(x, grp_var)

  n <- nrow(M)
  start <- time <- rep(NA_integer_, n)
  event <- prevalent <- uncertain <- cens_unknown <- rep(FALSE, n)
  for (i in seq_len(n)) {
    at <- which(E[i, ])
    if (!length(at)) next
    tr <- at[!is.na(M[i, at]) & M[i, at] == 1L]
    if (!length(tr)) next
    s <- tr[1L]
    start[i] <- s
    prevalent[i] <- s == at[1L]
    uncertain[i] <- any(is.na(M[i, at[at < s]]))
    run0 <- NA_integer_
    last_on <- s
    done <- FALSE
    if (s < Tn) for (j in (s + 1L):Tn) {
      if (!E[i, j]) break
      v <- M[i, j]
      if (is.na(v)) {
        if (unknown == "censor") { cens_unknown[i] <- TRUE; break }
        v <- if (unknown == "stop") 0L else 1L
      }
      if (v == 1L) {
        run0 <- NA_integer_
        last_on <- j
      } else {
        if (is.na(run0)) run0 <- j
        if (j - run0 + 1L > grace) {
          time[i] <- run0 - s; event[i] <- TRUE; done <- TRUE
          break
        }
      }
    }
    if (!done) {
      # censored after the last period known to be on treatment; untreated
      # periods of an unfinished run are not yet known to be a stop
      time[i] <- (if (is.na(run0)) last_on else run0 - 1L) - s
    }
  }
  keep <- !is.na(start)
  if (new_users) keep <- keep & !prevalent

  z <- stats::qnorm(1 - (1 - conf) / 2)
  horizon <- max(1L, Tn - 1L)
  .km <- function(sel) {
    tt <- seq_len(horizon)
    n_t <- vapply(tt, function(t) sum(sel & time >= t), numeric(1))
    d_t <- vapply(tt, function(t) sum(sel & event & time == t), numeric(1))
    c_t <- vapply(tt, function(t) sum(sel & !event & time == t), numeric(1))
    S <- cumprod(ifelse(n_t > 0, 1 - d_t / pmax(n_t, 1), 1))
    gw <- cumsum(ifelse(n_t > d_t & n_t > 0, d_t / (n_t * pmax(n_t - d_t, 1)), 0))
    se <- ifelse(S > 0 & S < 1 & gw > 0, sqrt(gw) / abs(log(S)), NA_real_)
    lw <- up <- S
    ok <- !is.na(se)
    lw[ok] <- S[ok]^exp(z * se[ok])
    up[ok] <- S[ok]^exp(-z * se[ok])
    # no unit followed this long (or no starter at all): not estimable
    na <- n_t == 0
    S[na] <- NA_real_; lw[na] <- NA_real_; up[na] <- NA_real_
    data.frame(time_since_start = tt, n_risk = n_t, n_event = d_t,
               n_censor = c_t, on_treatment = S, lower = lw, upper = up)
  }

  has_grp <- !is.null(grp_var) && grp_var %in% names(x$paths)
  levels_g <- if (has_grp) {
    g0 <- x$paths[[grp_var]]
    if (is.factor(g0)) intersect(levels(g0), unique(as.character(grp[!is.na(grp)])))
    else sort(unique(as.character(grp[!is.na(grp)])))
  } else "all"
  res <- do.call(rbind, lapply(levels_g, function(g) {
    sel <- keep & (if (has_grp) (!is.na(grp) & as.character(grp) == g) else TRUE)
    tb <- .km(sel); tb$group <- g; tb
  }))
  res <- tibble::as_tibble(res[, c("group", "time_since_start", "n_risk", "n_event",
                                   "n_censor", "on_treatment", "lower", "upper")])
  if (has_grp) names(res)[1L] <- grp_var
  attr(res, "group_var") <- if (has_grp) grp_var else NULL
  attr(res, "n_starters") <- sum(keep)
  attr(res, "n_prevalent") <- sum(!is.na(start) & prevalent)
  attr(res, "n_uncertain_start") <- sum(keep & uncertain)
  attr(res, "n_censored_unknown") <- sum(keep & cens_unknown)
  attr(res, "grace") <- grace
  attr(res, "unknown") <- unknown
  attr(res, "new_users") <- new_users
  attr(res, "conf") <- conf
  class(res) <- c("dp_discontinuation", class(res))
  res
}


#' @export
print.dp_discontinuation <- function(x, ...) {
  cli::cli_h2("Time to discontinuation (grace = {attr(x, 'grace')} period(s), unknown periods: {attr(x, 'unknown')})")
  gv  <- attr(x, "group_var")
  key <- if (is.null(gv)) rep("all", nrow(x)) else as.character(x[[gv]])
  lines <- vapply(unique(key), function(g) {
    r  <- which(key == g)
    rs <- r[!is.na(x$on_treatment[r])]
    if (!length(rs)) {
      return(sprintf("%-12s not estimable: no starters in this group", g))
    }
    last <- rs[length(rs)]
    med <- rs[x$on_treatment[rs] <= 0.5][1]
    sprintf("%-12s on treatment after %d period(s): %.3f (%.3f to %.3f); median %s; %d stops%s",
            g, x$time_since_start[last], x$on_treatment[last],
            x$lower[last], x$upper[last],
            if (is.na(med)) "not reached" else paste(x$time_since_start[med], "period(s)"),
            sum(x$n_event[r]),
            if (last < r[length(r)]) "; no one followed longer" else "")
  }, character(1))
  cli::cli_verbatim(lines)
  cli::cli_alert_info("{attr(x, 'n_starters')} starter(s); {attr(x, 'n_uncertain_start')} with an unknown period before their first observed treated period.")
  nc <- attr(x, "n_censored_unknown")
  if (!is.null(nc) && nc > 0) {
    cli::cli_alert_info("{nc} unit(s) censored at an unknown period. Compare the scenarios {.code unknown = \"stop\"} and {.code unknown = \"continue\"}.")
  }
  invisible(x)
}


#' @export
plot.dp_discontinuation <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Install {.pkg ggplot2} to plot.")
  }
  gv <- attr(x, "group_var")
  df <- as.data.frame(unclass(x))
  df$grp <- if (is.null(gv)) "all" else as.character(df[[gv]])
  df <- df[!is.na(df$on_treatment), , drop = FALSE]
  if (!nrow(df)) cli::cli_abort("Nothing to plot: no group has starters.")
  start <- unique(df[, "grp", drop = FALSE])
  start <- cbind(start, time_since_start = 0, on_treatment = 1, lower = 1, upper = 1)
  df <- rbind(df[, names(start)], start)
  df <- df[order(df$grp, df$time_since_start), ]
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$time_since_start, y = .data$on_treatment,
                                        colour = .data$grp, fill = .data$grp)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                         alpha = 0.15, colour = NA) +
    ggplot2::geom_step(linewidth = 0.8) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Periods since first treated period", y = "Share still on treatment",
                  colour = gv %||% NULL, fill = gv %||% NULL) +
    .dp_theme()
  if (is.null(gv)) p <- p + ggplot2::theme(legend.position = "none")
  p
}
