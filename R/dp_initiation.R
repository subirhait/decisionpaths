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
#' scale of \eqn{1 - F_j}. At waves before any unit of the group has
#' entered the risk set, or after the risk set has emptied, \eqn{F_j} is
#' not estimable and is \code{NA}; a group in which no unit contributes an
#' evaluable at-risk wave is \code{NA} throughout, not zero.
#'
#' Two cautions. A unit treated in its first at-risk period may have started
#' within that period or may already have been on treatment at entry; the
#' data cannot tell these apart. When the second is possible,
#' \code{new_users = TRUE} drops such units, as in a new-user design.
#' And if follow-up can end by death, treating death as censoring estimates
#' initiation in a world without death and overstates the share who would
#' start. Pass the deaths (or other events that end the chance of
#' initiation) as \code{competing}.
#'
#' \strong{Competing events.} With \code{competing}, the estimate is the
#' Aalen-Johansen cumulative incidence of initiation: the share who have
#' started by wave \eqn{j} when some units leave by a competing event
#' first. With \eqn{S_{j-1}} the share still at risk of either event,
#' \eqn{F_j = F_{j-1} + S_{j-1} d_j / n_j} and \eqn{S_j = S_{j-1}(1 -
#' (d_j + c_j) / n_j)}, where \eqn{c_j} counts competing events. A
#' competing event at wave \eqn{j} ends the unit's follow-up at \eqn{j},
#' even if its decision at \eqn{j} is missing or it is marked not at risk
#' there; an observed decision = 1 at the same wave counts as an
#' initiation. A competing event after a missing wave is not used, because
#' the unit was censored at the gap. Variances are the infinitesimal
#' jackknife (the derivative of the estimate with respect to each unit's
#' weight), as in the \pkg{survival} package, and intervals use the
#' log(-log) scale of \eqn{1 - F_j}. The column \code{cum_competing} gives
#' the cumulative incidence of the competing event.
#'
#' @param x A \code{decision_path} object from \code{\link{dp_build}}.
#' @param by Optional group variable name. Defaults to \code{x$group_var}.
#' @param new_users Logical. Drop units with decision = 1 at their first
#'   at-risk wave? Default \code{FALSE}.
#' @param conf Confidence level for pointwise intervals. Default 0.95.
#' @param competing Optional data frame of competing events, such as deaths,
#'   with one row per unit that had one: a column named like the id column
#'   of \code{x} and a column named like its time column, giving the
#'   scheduled wave of the event. Units without a row had none.
#'
#' @return A tibble of class \code{dp_initiation} with one row per group
#'   and scheduled wave: \code{group}, \code{time}, \code{n_risk},
#'   \code{n_event}, \code{n_censor}, \code{hazard}, \code{cum_inc},
#'   \code{lower}, and \code{upper}. Attributes record the group variable,
#'   the number of prevalent users (\code{n_prevalent}), units left out
#'   because their first at-risk wave is missing (\code{n_first_missing}),
#'   units censored at a missing wave before any initiation
#'   (\code{n_censored_gap}), those of them with a later observed at-risk
#'   wave (\code{n_return_after_gap}), and \code{conf}. With
#'   \code{competing}, the tibble also has \code{n_competing} and
#'   \code{cum_competing}, and the attribute \code{competing} is
#'   \code{TRUE}.
#'
#' @references
#' Greenwood, M. (1926). \emph{The natural duration of cancer}. Reports on
#' Public Health and Medical Subjects, 33. HMSO.
#'
#' Aalen, O. O., & Johansen, S. (1978). An empirical transition matrix for
#' non-homogeneous Markov chains based on censored observations.
#' \emph{Scandinavian Journal of Statistics}, 5(3), 141--150.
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
#' # unit 3 died during week 3
#' deaths <- data.frame(id = 3, week = 3)
#' dp_initiation(dp, competing = deaths)
#'
#' @export
dp_initiation <- function(x, by = NULL, new_users = FALSE, conf = 0.95,
                          competing = NULL) {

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
  cmp_at <- .dp_competing_waves(x, competing, gr)
  has_cmp <- !is.null(competing)

  # per unit: entry wave, initiation wave, censoring wave, competing wave
  ent <- ev <- cen <- cmp <- rep(NA_integer_, nrow(M))
  first_missing <- gap_cens <- returned <- rep(FALSE, nrow(M))
  for (i in seq_len(nrow(M))) {
    at <- which(E[i, ])
    ci <- cmp_at[i]
    if (length(at) == 0L) next
    e0 <- at[1L]
    if (!is.na(ci) && ci < e0) next     # left before entering the risk set
    if (is.na(M[i, e0]) && !(!is.na(ci) && ci == e0)) {
      first_missing[i] <- TRUE          # first at-risk wave unobserved
      next
    }
    ent[i] <- e0
    last <- e0 - 1L
    for (j in e0:Tn) {
      if (!is.na(ci) && j == ci) {
        if (E[i, j] && !is.na(M[i, j]) && M[i, j] == 1L) ev[i] <- j else cmp[i] <- j
        break
      }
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
    if (is.na(ev[i]) && is.na(cmp[i])) cen[i] <- last
  }
  prevalent <- !is.na(ev) & ev == ent
  n_prev <- sum(prevalent)
  keep <- !is.na(ent)
  if (new_users) keep <- keep & !prevalent
  exit <- ifelse(!is.na(ev), ev, ifelse(!is.na(cmp), cmp, cen))

  z <- stats::qnorm(1 - (1 - conf) / 2)
  .est <- function(sel) {
    # at-risk, initiation, and competing indicators: units x waves
    wv <- seq_len(Tn)
    R  <- outer(ent, wv, "<=") & outer(exit, wv, ">=")
    D1 <- outer(ev, wv, "==")
    D2 <- outer(cmp, wv, "==")
    R[is.na(R)] <- FALSE;   R[!sel, ] <- FALSE
    D1[is.na(D1)] <- FALSE; D1[!sel, ] <- FALSE
    D2[is.na(D2)] <- FALSE; D2[!sel, ] <- FALSE
    n_j  <- colSums(R); d1 <- colSums(D1); d2 <- colSums(D2)
    c_j  <- vapply(wv, function(j) sum(sel & !is.na(cen) & cen == j), numeric(1))
    est  <- .dp_aj(n_j, d1, d2)
    if (!has_cmp) {
      # Kaplan-Meier with Greenwood's variance (no competing events)
      S <- 1 - est$F1
      gw <- cumsum(ifelse(n_j > d1 & n_j > 0, d1 / (n_j * pmax(n_j - d1, 1)), 0))
      se_ll <- ifelse(S > 0 & S < 1 & gw > 0, sqrt(gw) / abs(log(S)), NA_real_)
    } else {
      # infinitesimal jackknife: derivative of F1 with respect to unit weights
      G <- .dp_aj_gradient(n_j, d1, d2)
      infl <- (R * 1) %*% t(G$dN) + (D1 * 1) %*% t(G$dD1) + (D2 * 1) %*% t(G$dD2)
      se_F <- sqrt(colSums(infl^2))
      S <- 1 - est$F1
      se_ll <- ifelse(S > 0 & S < 1 & se_F > 0, se_F / (S * abs(log(S))), NA_real_)
    }
    lw <- up <- est$F1
    ok <- !is.na(se_ll)
    lw[ok] <- 1 - S[ok]^exp(-z * se_ll[ok])
    up[ok] <- 1 - S[ok]^exp(z * se_ll[ok])
    # waves before anyone enters the risk set, or after the risk set has
    # emptied, carry no information: NA, not a carried-forward value
    sup <- cumsum(n_j > 0) > 0 & rev(cumsum(rev(n_j > 0))) > 0
    F1 <- est$F1; F2 <- est$F2
    F1[!sup] <- NA_real_; F2[!sup] <- NA_real_
    lw[!sup] <- NA_real_; up[!sup] <- NA_real_
    out <- data.frame(time_idx = wv, n_risk = n_j, n_event = d1,
                      n_censor = c_j, hazard = ifelse(n_j > 0, d1 / pmax(n_j, 1), NA_real_),
                      cum_inc = F1, lower = lw, upper = up)
    if (has_cmp) {
      out$n_competing   <- d2
      out$cum_competing <- F2
    }
    out
  }

  has_grp <- !is.null(grp_var) && grp_var %in% names(x$paths)
  levels_g <- if (has_grp) {
    g0 <- x$paths[[grp_var]]
    if (is.factor(g0)) intersect(levels(g0), unique(as.character(grp[!is.na(grp)])))
    else sort(unique(as.character(grp[!is.na(grp)])))
  } else "all"

  res <- do.call(rbind, lapply(levels_g, function(g) {
    sel <- keep & (if (has_grp) (!is.na(grp) & as.character(grp) == g) else TRUE)
    tb <- .est(sel)
    tb$group <- g
    tb
  }))
  res$time <- gr$schedule[res$time_idx]
  cols <- c("group", "time", "n_risk", "n_event", "n_censor", "hazard",
            "cum_inc", "lower", "upper")
  if (has_cmp) cols <- c(cols, "n_competing", "cum_competing")
  res <- tibble::as_tibble(res[, cols])
  if (has_grp) names(res)[1L] <- grp_var
  attr(res, "group_var") <- if (has_grp) grp_var else NULL
  attr(res, "n_prevalent") <- n_prev
  attr(res, "n_first_missing") <- sum(first_missing)
  attr(res, "n_censored_gap") <- sum(keep & gap_cens)
  attr(res, "n_return_after_gap") <- sum(keep & gap_cens & returned)
  attr(res, "new_users") <- new_users
  attr(res, "competing") <- has_cmp
  attr(res, "conf") <- conf
  class(res) <- c("dp_initiation", class(res))
  res
}


# Wave index (on the schedule) of each unit's competing event; NA if none.
.dp_competing_waves <- function(x, competing, gr) {
  out <- rep(NA_integer_, length(gr$ids))
  if (is.null(competing)) return(out)
  competing <- as.data.frame(competing)
  need <- c(x$id_var, x$time_var)
  miss <- setdiff(need, names(competing))
  if (length(miss)) {
    cli::cli_abort(c(
      "{.arg competing} must have columns {.var {need}}.",
      "x" = "Missing: {.var {miss}}."
    ))
  }
  if (anyNA(competing[, need])) {
    cli::cli_abort("{.arg competing} must not have missing ids or times.")
  }
  if (anyDuplicated(competing[[x$id_var]])) {
    cli::cli_abort("{.arg competing} must have at most one row per unit.")
  }
  w <- match(as.numeric(competing[[x$time_var]]), as.numeric(gr$schedule))
  if (anyNA(w)) {
    cli::cli_abort("{sum(is.na(w))} competing event time(s) are not scheduled waves.")
  }
  u <- match(competing[[x$id_var]], gr$ids)
  if (anyNA(u)) {
    cli::cli_abort("{sum(is.na(u))} unit(s) in {.arg competing} are not in {.arg x}.")
  }
  out[u] <- w
  out
}

# Aalen-Johansen cumulative incidences from counts at risk (n), initiations
# (d1), and competing events (d2) per wave. Without competing events, F1 is
# one minus the Kaplan-Meier estimate.
.dp_aj <- function(n, d1, d2) {
  Tn <- length(n)
  F1 <- F2 <- numeric(Tn)
  S <- 1; a1 <- 0; a2 <- 0
  for (j in seq_len(Tn)) {
    if (n[j] > 0) {
      a1 <- a1 + S * d1[j] / n[j]
      a2 <- a2 + S * d2[j] / n[j]
      S  <- S * (1 - (d1[j] + d2[j]) / n[j])
    }
    F1[j] <- a1; F2[j] <- a2
  }
  list(F1 = F1, F2 = F2)
}

# Jacobian of F1 (waves x waves) with respect to the weighted counts.
.dp_aj_gradient <- function(n, d1, d2) {
  Tn <- length(n)
  dN <- dD1 <- dD2 <- matrix(0, Tn, Tn)
  for (j in seq_len(Tn)) {
    if (n[j] <= 0) next
    h <- 1e-4 * max(1, n[j])
    e <- replace(numeric(Tn), j, h)
    dN[, j]  <- (.dp_aj(n + e, d1, d2)$F1 - .dp_aj(n - e, d1, d2)$F1) / (2 * h)
    dD1[, j] <- (.dp_aj(n, d1 + e, d2)$F1 - .dp_aj(n, d1 - e, d2)$F1) / (2 * h)
    dD2[, j] <- (.dp_aj(n, d1, d2 + e)$F1 - .dp_aj(n, d1, d2 - e)$F1) / (2 * h)
  }
  list(dN = dN, dD1 = dD1, dD2 = dD2)
}


#' @export
print.dp_initiation <- function(x, ...) {
  cli::cli_h2(if (isTRUE(attr(x, "competing"))) "Cumulative incidence of initiation (Aalen-Johansen, competing events)" else "Cumulative incidence of initiation")
  gv  <- attr(x, "group_var")
  key <- if (is.null(gv)) rep("all", nrow(x)) else as.character(x[[gv]])
  last <- tapply(seq_len(nrow(x)), key, function(r) {
    r <- r[!is.na(x$cum_inc[r])]
    if (length(r)) r[length(r)] else NA_integer_
  })
  lines <- vapply(names(last), function(g) {
    r <- last[[g]]
    if (is.na(r)) {
      return(sprintf("%-12s not estimable: no unit with an evaluable at-risk wave", g))
    }
    txt <- sprintf("%-12s %.3f (%.3f to %.3f) by %s; %d initiations",
            g, x$cum_inc[r], x$lower[r], x$upper[r], format(x$time[r]),
            sum(x$n_event[key == g]))
    if (isTRUE(attr(x, "competing"))) {
      txt <- paste0(txt, sprintf("; %d competing events (cumulative %.3f)",
                                 sum(x$n_competing[key == g]), x$cum_competing[r]))
    }
    txt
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
  df <- df[!is.na(df$cum_inc), , drop = FALSE]
  if (!nrow(df)) cli::cli_abort("Nothing to plot: no group has an evaluable at-risk wave.")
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
