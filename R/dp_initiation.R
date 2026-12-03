#' Cumulative Incidence of Treatment Initiation
#'
#' Estimates the share of units that have started the decision (first
#' observed decision = 1) by each scheduled wave, allowing for staggered
#' entry, end of follow-up, and missing waves. This is the discrete-time
#' Kaplan-Meier estimator applied to time to first assignment.
#'
#' A unit enters the risk set at its first at-risk wave (see \code{eligible}
#' in \code{\link{dp_build}}) and stays in it until its first observed
#' decision = 1 (an initiation) or until it is censored. A unit is censored
#' after its last observed at-risk wave when the next scheduled wave is not
#' observed, either because follow-up ended or because the decision is
#' missing. A unit whose first at-risk wave is missing is left out. Later
#' observed waves of a unit censored at a gap are not used. The estimate is
#' unbiased only if censoring is unrelated to the chance of initiation. When
#' gaps or dropout are informative the bias can go either way, so the
#' ever-treated bounds of \code{\link{dp_equity}} should be reported beside
#' it. The attributes \code{n_first_missing}, \code{n_censored_gap}, and
#' \code{n_return_after_gap} count the units affected.
#'
#' With hazard \eqn{h_j = d_j / n_j} at wave \eqn{j} (initiations over units
#' at risk), the cumulative incidence is \eqn{F_j = 1 - \prod_{s \le j}(1 -
#' h_s)}. Pointwise intervals use Greenwood's variance on the log(-log)
#' scale of \eqn{1 - F_j}.
#'
#' Two cautions. A unit treated in its first at-risk period may have started
#' within that period or may already have been on treatment at entry; the
#' data cannot tell these apart. When the second is possible,
#' \code{new_users = TRUE} drops such units, as in a new-user design. And if follow-up can end by death, treating death as censoring
#' estimates initiation in a world without death and overstates the share
#' who would start; competing risks need a different estimator.
#'
#' @param x A \code{decision_path} object from \code{\link{dp_build}}.
#' @param by Optional group variable name. Defaults to \code{x$group_var}.
#' @param new_users Logical. Drop units with decision = 1 at their first
#'   at-risk wave? Default \code{FALSE}.
#' @param conf Confidence level for pointwise intervals. Default 0.95.
#'
#' @return A tibble of class \code{dp_initiation} with one row per group
#'   and scheduled wave: \code{group}, \code{time}, \code{n_risk},
#'   \code{n_event}, \code{n_censor}, \code{hazard}, \code{cum_inc},
#'   \code{lower}, and \code{upper}. Attributes record the group variable,
#'   the number of prevalent users (\code{n_prevalent}), units left out
#'   because their first at-risk wave is missing (\code{n_first_missing}),
#'   units censored at a missing wave before any initiation
#'   (\code{n_censored_gap}), those of them with a later observed at-risk
#'   wave (\code{n_return_after_gap}), and \code{conf}.
#'
#' @references
#' Greenwood, M. (1926). \emph{The natural duration of cancer}. Reports on
#' Public Health and Medical Subjects, 33. HMSO.
#'
#' Kaplan, E. L., & Meier, P. (1958). Nonparametric estimation from
#' incomplete observations. \emph{Journal of the American Statistical
#' Association}, 53(282), 457--481. \doi{10.1080/01621459.1958.10501452}
#'
#' @examples
#' dat <- data.frame(
#'   id       = rep(1:4, each = 4),
#'   week     = rep(1:4, 4),
#'   start    = c(0, 0, 1, 1,  0, 1, 1, 0,  0, 0, NA, NA,  0, 0, 0, 0),
#'   arm      = rep(c("A", "B"), each = 8)
#' )
#' dp <- dp_build(dat, id, week, start, group = arm)
#' dp_initiation(dp)
#'
#' @export
dp_initiation <- function(x, by = NULL, new_users = FALSE, conf = 0.95) {

  if (!inherits(x, "decision_path")) {
    cli::cli_abort(
      "{.arg x} must be a {.cls decision_path} object from {.fn dp_build}."
    )
  }
  if (!is.numeric(conf) || length(conf) != 1L || conf <= 0 || conf >= 1) {
    cli::cli_abort("{.arg conf} must be a single number between 0 and 1.")
  }
  grp_var <- if (!is.null(by)) by else x$group_var
  gr  <- .dp_grid(x)
  M   <- gr$M
  E   <- gr$eligible
  Tn  <- ncol(M)
  grp <- .dp_unit_group(x, grp_var)

  # per unit: entry wave, event wave, censoring wave
  ent <- ev <- cen <- rep(NA_integer_, nrow(M))
  first_missing <- gap_cens <- returned <- rep(FALSE, nrow(M))
  for (i in seq_len(nrow(M))) {
    at <- which(E[i, ])
    if (length(at) == 0L) next
    e0 <- at[1L]
    if (is.na(M[i, e0])) {               # first at-risk wave unobserved
      first_missing[i] <- TRUE
      next
    }
    ent[i] <- e0
    last <- e0 - 1L
    for (j in e0:Tn) {
      if (!E[i, j]) break
      if (is.na(M[i, j])) {
        gap_cens[i] <- TRUE
        if (j < Tn) {
          later <- (j + 1L):Tn
          returned[i] <- any(E[i, later] & !is.na(M[i, later]))
        }
        break
      }
      if (M[i, j] == 1L) { ev[i] <- j; break }
      last <- j
    }
    if (is.na(ev[i])) cen[i] <- last
  }
  prevalent <- !is.na(ev) & ev == ent
  n_prev <- sum(prevalent)
  keep <- !is.na(ent)
  if (new_users) keep <- keep & !prevalent

  z <- stats::qnorm(1 - (1 - conf) / 2)
  .km <- function(sel) {
    out <- vector("list", Tn)
    S <- 1; gw <- 0
    for (j in seq_len(Tn)) {
      at_risk <- sel & ent <= j & ((!is.na(ev) & ev >= j) | (!is.na(cen) & cen >= j))
      n_j <- sum(at_risk)
      d_j <- sum(sel & !is.na(ev) & ev == j)
      c_j <- sum(sel & !is.na(cen) & cen == j)
      h <- if (n_j > 0) d_j / n_j else NA_real_
      if (n_j > 0) {
        S <- S * (1 - h)
        if (n_j > d_j) gw <- gw + d_j / (n_j * (n_j - d_j))
      }
      if (S > 0 && S < 1 && gw > 0) {
        se <- sqrt(gw) / abs(log(S))
        lo_S <- S^exp(z * se); hi_S <- S^exp(-z * se)
        lw <- 1 - hi_S; up <- 1 - lo_S
      } else {
        lw <- up <- 1 - S
      }
      out[[j]] <- data.frame(time_idx = j, n_risk = n_j, n_event = d_j,
                             n_censor = c_j, hazard = h, cum_inc = 1 - S,
                             lower = lw, upper = up)
    }
    do.call(rbind, out)
  }

  has_grp <- !is.null(grp_var) && grp_var %in% names(x$paths)
  levels_g <- if (has_grp) {
    g0 <- x$paths[[grp_var]]
    if (is.factor(g0)) intersect(levels(g0), unique(as.character(grp[!is.na(grp)])))
    else sort(unique(as.character(grp[!is.na(grp)])))
  } else "all"

  res <- do.call(rbind, lapply(levels_g, function(g) {
    sel <- keep & (if (has_grp) (!is.na(grp) & as.character(grp) == g) else TRUE)
    tb <- .km(sel)
    tb$group <- g
    tb
  }))
  res$time <- gr$schedule[res$time_idx]
  res <- tibble::as_tibble(res[, c("group", "time", "n_risk", "n_event",
                                   "n_censor", "hazard", "cum_inc",
                                   "lower", "upper")])
  if (has_grp) names(res)[1L] <- grp_var
  attr(res, "group_var") <- if (has_grp) grp_var else NULL
  attr(res, "n_prevalent") <- n_prev
  attr(res, "n_first_missing") <- sum(first_missing)
  attr(res, "n_censored_gap") <- sum(keep & gap_cens)
  attr(res, "n_return_after_gap") <- sum(keep & gap_cens & returned)
  attr(res, "new_users") <- new_users
  attr(res, "conf") <- conf
  class(res) <- c("dp_initiation", class(res))
  res
}


#' @export
print.dp_initiation <- function(x, ...) {
  cli::cli_h2("Cumulative incidence of initiation")
  gv  <- attr(x, "group_var")
  key <- if (is.null(gv)) rep("all", nrow(x)) else as.character(x[[gv]])
  last <- tapply(seq_len(nrow(x)), key, function(r) r[length(r)])
  lines <- vapply(names(last), function(g) {
    r <- last[[g]]
    sprintf("%-12s %.3f (%.3f to %.3f) by %s; %d initiations",
            g, x$cum_inc[r], x$lower[r], x$upper[r], format(x$time[r]),
            sum(x$n_event[key == g]))
  }, character(1))
  cli::cli_verbatim(lines)
  np <- attr(x, "n_prevalent")
  if (isTRUE(attr(x, "new_users"))) {
    cli::cli_alert_info("{np} prevalent user(s) excluded (new-user design).")
  } else if (np > 0) {
    cli::cli_alert_info("{np} unit(s) were treated in their first at-risk period. If that treatment could have begun before entry, use {.code new_users = TRUE} to drop them.")
  }
  nf <- attr(x, "n_first_missing"); ng <- attr(x, "n_censored_gap")
  nr <- attr(x, "n_return_after_gap")
  if (!is.null(nf) && nf > 0) {
    cli::cli_alert_info("{nf} unit(s) left out because their first at-risk wave is missing.")
  }
  if (!is.null(ng) && ng > 0) {
    cli::cli_alert_info("{ng} unit(s) censored at a missing wave before any initiation; {nr} of them have later observed waves that are not used. If gaps are informative, report the ever-treated bounds from {.fn dp_equity}.")
  }
  invisible(x)
}


#' @export
plot.dp_initiation <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Install {.pkg ggplot2} to plot.")
  }
  gv <- attr(x, "group_var")
  df <- as.data.frame(unclass(x))
  df$grp <- if (is.null(gv)) "all" else as.character(df[[gv]])
  df$t <- as.numeric(df$time)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$t, y = .data$cum_inc,
                                        colour = .data$grp, fill = .data$grp)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                         alpha = 0.15, colour = NA) +
    ggplot2::geom_step(linewidth = 0.8) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Wave", y = "Cumulative incidence of initiation",
                  colour = gv %||% NULL, fill = gv %||% NULL) +
    .dp_theme()
  if (is.null(gv)) p <- p + ggplot2::theme(legend.position = "none")
  p
}
