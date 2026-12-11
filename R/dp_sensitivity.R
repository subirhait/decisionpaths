#' Tipping-Point Sensitivity Analysis for Unknown Periods
#'
#' The bounds of \code{\link{dp_audit}} and \code{\link{dp_equity}} allow
#' every unknown period to be untreated or treated. They are often wide.
#' \code{dp_sensitivity()} fills the space between them with one parameter
#' and asks how large a departure from "unknown periods look like known
#' ones" would be needed to change a conclusion.
#'
#' An unknown period is an at-risk period with no observed decision (see
#' \code{\link{dp_build}}). In wave \eqn{j} and group \eqn{g}, it is taken to
#' be treated with probability \eqn{p_{gj}(\delta)}, where
#' \deqn{\mathrm{logit}\, p_{gj}(\delta) = \mathrm{logit}\, \hat p_{gj} +
#' \log \delta}
#' and \eqn{\hat p_{gj} = (n^{+}_{gj} + 0.5) / (n^{obs}_{gj} + 1)} is the
#' observed share treated in that wave and group, with a continuity
#' correction so that it is never 0 or 1. So \eqn{\delta = 1} uses this
#' corrected share, which is close to but not exactly the raw observed
#' proportion in small cells. \eqn{\delta} is an odds ratio:
#' the odds of treatment in an unknown period relative to a known period in
#' the same wave and group. \eqn{\delta = 1} says unknown periods are like
#' known ones (missing at random within wave and group), \eqn{\delta \to 0}
#' gives the lower bound, and \eqn{\delta \to \infty} the upper bound. The
#' estimates are expected values given \eqn{\delta}; no random imputation is
#' involved.
#'
#' Two measures are available. \code{"prevalence"} is the share of at-risk
#' units treated in a wave, \eqn{(n^{+} + n^{?} p) / n^{risk}}.
#' \code{"ever"} is the share of units treated at least once in the audit
#' window: a unit with an observed treated period counts 1, a unit whose
#' at-risk periods are all observed and untreated counts 0, and any other
#' unit counts \eqn{1 - \prod_j (1 - p_{gj})} over its unknown periods.
#' Units with no at-risk period are left out of the denominator, as in
#' \code{\link{dp_equity}}.
#' This product assumes that, given \eqn{\delta}, a unit's unknown periods
#' are treated independently of one another. Treatment in one period often
#' makes treatment in the next more likely, so for \code{"ever"} the grid
#' also gives \code{lower_dependence} and \code{upper_dependence}: the
#' smallest and largest share ever treated under any dependence between a
#' unit's unknown periods with the same \eqn{p_{gj}}. For one unit these
#' are \eqn{\max_j p_{gj}} and \eqn{\min(1, \sum_j p_{gj})} (the
#' Fr\'echet bounds for the probability of a union). For a contrast, the
#' columns combine the two terms so that the interval is widest.
#'
#' A \code{contrast} compares two quantities, each with its own
#' \eqn{\delta}: a group against the reference group (\code{"group"}), or
#' wave \code{to} against wave \code{from} (\code{"time"}). The grid holds
#' the contrast for every pair of values in \code{delta}, and
#' \code{tipping} reports where the contrast crosses zero along four
#' paths. The first, \code{"opposite directions"}, moves both terms against
#' the contrast at once: for a positive contrast the first term uses
#' \eqn{1/\delta} and the reference term \eqn{\delta}, for \eqn{\delta
#' \ge 1} (and the reverse for a negative contrast). Its tipping
#' \eqn{\delta} is the smallest such departure, in both groups or waves,
#' that removes the contrast. The other paths set both \eqn{\delta}s equal,
#' vary only the first term (the reference held at 1), or vary only the
#' reference term. A contrast need not be monotone in \eqn{\delta}, so
#' each path is scanned on a grid of 481 values of \eqn{\log\delta} from
#' -12 to 12, every sign change detected between neighbouring grid values
#' is refined by root finding, and each is reported (one row per detected
#' crossing, numbered in \code{crossing}); a path can cross zero more than
#' once. Two crossings closer together than the grid spacing (0.05 on the
#' log scale), or crossings outside the search range, are not detected. A tipping point
#' far from 1 means a conclusion holds unless unknown periods differ
#' strongly from known ones. The column \code{status} says
#' \code{"crossing"}, \code{"no crossing in range"} (the contrast keeps its
#' sign), \code{"zero throughout range"} (for example, two identical
#' groups), or, for the opposite-directions path, \code{"zero at delta =
#' 1"}. For \code{"ever"}, tipping points come from the independence
#' estimate (column \code{basis}); the dependence bounds can include zero
#' at less extreme \eqn{\delta}. \code{dependence_tipping_delta} gives,
#' for each path, the \eqn{\delta} nearest 1 at which the dependence
#' bounds of the contrast first include zero (1 if they already do, as
#' reported in \code{dependence_interval_has_zero_at_1}).
#'
#' If a group has unknown periods in a wave with no observed decision,
#' \eqn{\hat p_{gj}} is 0.5 by the continuity correction alone. That is an
#' assumption, not a value anchored to records; such cells are listed in
#' \code{unanchored} and flagged when printed.
#'
#' @param x A \code{decision_path} object from \code{\link{dp_build}}.
#' @param measure \code{"prevalence"} (share treated in a wave) or
#'   \code{"ever"} (share ever treated in the audit window).
#' @param contrast \code{"none"}, \code{"group"}, or \code{"time"}.
#' @param group Group variable name. Defaults to \code{x$group_var}. Needed
#'   for \code{contrast = "group"}; otherwise optional, and \eqn{\hat p} is
#'   then computed within groups.
#' @param ref Reference group for \code{contrast = "group"}. Defaults to the
#'   first level.
#' @param at Wave for \code{measure = "prevalence"} with \code{contrast =
#'   "group"}. Defaults to the last scheduled wave.
#' @param from,to Waves compared when \code{contrast = "time"} (the change
#'   is \code{to} minus \code{from}). Default: first and last scheduled
#'   waves.
#' @param delta Positive odds ratios to evaluate. \code{0} and \code{Inf}
#'   are allowed and give the bounds. Default \code{2^seq(-4, 4, by =
#'   0.25)}.
#'
#' @return A list of class \code{dp_sensitivity} with \code{grid} (a tibble
#'   of estimates; for a contrast, one row per comparison and pair
#'   \code{delta_1}, \code{delta_0}; for \code{"ever"}, also
#'   \code{lower_dependence} and \code{upper_dependence}), \code{tipping}
#'   (for a contrast: one row per comparison, path, and crossing, with the
#'   tipping \eqn{\delta}, the number of crossings on that path, the
#'   contrast at \eqn{\delta = 1}, and the bounds of the contrast),
#'   \code{unanchored} (group-wave cells whose baseline probability is not
#'   based on any observed decision), and the settings.
#'
#' @references
#' Ratitch, B., O'Kelly, M., & Tosiello, R. (2013). Missing data in clinical
#' trials: from clinical assumptions to statistical analysis using
#' pattern mixture models. \emph{Pharmaceutical Statistics}, 12(6),
#' 337--347. \doi{10.1002/pst.1549}
#'
#' @examples
#' dat <- data.frame(
#'   id   = rep(1:8, each = 3),
#'   wave = rep(1:3, 8),
#'   rx   = c(0, 1, NA,  0, 0, 0,  1, NA, NA,  0, 0, 1,
#'            0, NA, NA, 1, 1, 0,  0, 0, NA,  0, 1, 1),
#'   sex  = rep(c("F", "M"), each = 12)
#' )
#' dp <- dp_build(dat, id, wave, rx, group = sex)
#' s <- dp_sensitivity(dp, measure = "ever", contrast = "group")
#' s
#'
#' @export
dp_sensitivity <- function(x,
                           measure  = c("prevalence", "ever"),
                           contrast = c("none", "group", "time"),
                           group    = NULL,
                           ref      = NULL,
                           at       = NULL,
                           from     = NULL,
                           to       = NULL,
                           delta    = 2^seq(-4, 4, by = 0.25)) {
  if (!inherits(x, "decision_path")) {
    cli::cli_abort("{.arg x} must be a {.cls decision_path} object from {.fn dp_build}.")
  }
  measure  <- match.arg(measure)
  contrast <- match.arg(contrast)
  if (!is.numeric(delta) || !length(delta) || anyNA(delta) || any(delta < 0)) {
    cli::cli_abort("{.arg delta} must be non-negative numbers (0 and Inf allowed).")
  }
  delta <- sort(unique(delta))
  if (measure == "ever" && contrast == "time") {
    cli::cli_abort("{.code contrast = \"time\"} needs {.code measure = \"prevalence\"}.")
  }

  gr <- .dp_grid(x)
  M  <- gr$M; E <- gr$eligible; Tn <- ncol(M)
  sched <- gr$schedule
  gvar <- if (!is.null(group)) group else x$group_var
  if (!is.null(gvar) && !gvar %in% names(x$paths)) {
    cli::cli_abort("Group variable {.var {gvar}} not found in the path data.")
  }
  if (contrast == "group" && is.null(gvar)) {
    cli::cli_abort("{.code contrast = \"group\"} needs a group variable.")
  }
  g_unit <- if (is.null(gvar)) rep("all", nrow(M)) else as.character(.dp_unit_group(x, gvar))
  levs <- if (is.null(gvar)) "all" else {
    g0 <- x$paths[[gvar]]
    if (is.factor(g0)) intersect(levels(g0), unique(g_unit[!is.na(g_unit)]))
    else sort(unique(g_unit[!is.na(g_unit)]))
  }

  obs <- E & !is.na(M)
  unk <- E & is.na(M)
  pos <- obs & M == 1L; pos[is.na(pos)] <- FALSE

  # observed share per group and wave, with a continuity correction
  p_hat <- matrix(vapply(levs, function(g) {
    r <- !is.na(g_unit) & g_unit == g
    (colSums(pos[r, , drop = FALSE]) + 0.5) / (colSums(obs[r, , drop = FALSE]) + 1)
  }, numeric(Tn)), nrow = length(levs), ncol = Tn, byrow = TRUE)
  rownames(p_hat) <- levs
  unanch <- do.call(rbind, lapply(seq_along(levs), function(gi) {
    r <- !is.na(g_unit) & g_unit == levs[gi]
    no <- colSums(obs[r, , drop = FALSE]); nu <- colSums(unk[r, , drop = FALSE])
    k <- which(no == 0 & nu > 0)
    if (!length(k)) return(NULL)
    data.frame(group = levs[gi], time = sched[k], n_unknown = nu[k], baseline_p = 0.5)
  }))
  if (is.null(unanch)) {
    unanch <- data.frame(group = character(0), time = sched[0], n_unknown = numeric(0),
                         baseline_p = numeric(0))
  }
  unanch <- tibble::as_tibble(unanch)
  if (!is.null(gvar)) names(unanch)[1L] <- gvar else unanch$group <- NULL
  .p <- function(g, d) {
    if (d == 0) return(rep(0, Tn))
    if (is.infinite(d)) return(rep(1, Tn))
    stats::plogis(stats::qlogis(p_hat[g, ]) + log(d))
  }

  .wave_idx <- function(w, arg) {
    if (is.null(w)) return(NULL)
    k <- match(as.numeric(w), as.numeric(sched))
    if (length(k) != 1L || is.na(k)) cli::cli_abort("{.arg {arg}} must be one scheduled wave.")
    k
  }

  # measure for one set of units (rows), with delta d, at wave k if needed
  .prev <- function(rows, d, k) {
    tot <- 0; den <- 0
    for (g in unique(g_unit[rows])) {
      r <- rows & g_unit == g
      p <- .p(g, d)[k]
      tot <- tot + sum(pos[r, k]) + sum(unk[r, k]) * p
      den <- den + sum(obs[r, k]) + sum(unk[r, k])
    }
    if (den == 0) NA_real_ else tot / den
  }
  # share ever treated: independent periods, and the dependence (Frechet) bounds
  .ever3 <- function(rows, d) {
    est <- lo <- hi <- numeric(0)
    for (g in unique(g_unit[rows])) {
      r <- which(rows & g_unit == g)
      r <- r[rowSums(E[r, , drop = FALSE]) > 0]
      if (!length(r)) next
      p  <- .p(g, d)
      U  <- unk[r, , drop = FALSE]
      tp <- rowSums(pos[r, , drop = FALSE]) > 0
      lq <- pmax(log1p(-p), -745)                 # log P(untreated), finite
      q  <- exp(as.vector(U %*% lq))
      pmx <- apply(U * matrix(p, nrow(U), Tn, byrow = TRUE), 1, max)
      psm <- pmin(1, as.vector(U %*% p))
      est <- c(est, ifelse(tp, 1, 1 - q))
      lo  <- c(lo,  ifelse(tp, 1, pmx))
      hi  <- c(hi,  ifelse(tp, 1, psm))
    }
    if (!length(est)) return(c(NA_real_, NA_real_, NA_real_))
    c(mean(est), mean(lo), mean(hi))
  }
  .ever <- function(rows, d) .ever3(rows, d)[1L]
  .m <- function(rows, d, k = NULL) if (measure == "prevalence") .prev(rows, d, k) else .ever(rows, d)
  all_rows <- !is.na(g_unit)

  if (contrast == "none") {
    if (measure == "prevalence") {
      grid <- do.call(rbind, lapply(levs, function(g) {
        rows <- all_rows & g_unit == g
        do.call(rbind, lapply(seq_len(Tn), function(k) {
          data.frame(group = g, time = sched[k], delta = delta,
                     estimate = vapply(delta, function(d) .prev(rows, d, k), numeric(1)))
        }))
      }))
    } else {
      grid <- do.call(rbind, lapply(levs, function(g) {
        rows <- all_rows & g_unit == g
        v <- vapply(delta, function(d) .ever3(rows, d), numeric(3))
        data.frame(group = g, delta = delta, estimate = v[1, ],
                   lower_dependence = v[2, ], upper_dependence = v[3, ])
      }))
    }
    if (!is.null(gvar)) names(grid)[1L] <- gvar else grid$group <- NULL
    return(structure(list(grid = tibble::as_tibble(grid), tipping = NULL,
                          unanchored = unanch,
                          measure = measure, contrast = contrast,
                          group_var = gvar, delta = delta),
                     class = "dp_sensitivity"))
  }

  # contrasts: list of (label, f1(d), f0(d))
  if (contrast == "group") {
    if (length(levs) < 2L) cli::cli_abort("{.var {gvar}} must have at least two groups.")
    if (is.null(ref)) ref <- levs[1L]
    ref <- as.character(ref)
    if (!ref %in% levs) cli::cli_abort("Reference level {.val {ref}} not found in {.var {gvar}}.")
    k <- if (measure == "prevalence") (.wave_idx(at, "at") %||% Tn) else NULL
    comps <- lapply(setdiff(levs, ref), function(g) list(
      label = paste(g, "-", ref),
      f1 = function(d) .m(all_rows & g_unit == g, d, k),
      f0 = function(d) .m(all_rows & g_unit == ref, d, k),
      r1 = all_rows & g_unit == g, r0 = all_rows & g_unit == ref))
  } else {
    k0 <- .wave_idx(from, "from") %||% 1L
    k1 <- .wave_idx(to, "to") %||% Tn
    if (k0 == k1) cli::cli_abort("{.arg from} and {.arg to} must differ.")
    comps <- list(list(
      label = paste(format(sched[k1]), "-", format(sched[k0])),
      f1 = function(d) .prev(all_rows, d, k1),
      f0 = function(d) .prev(all_rows, d, k0)))
  }

  grid <- do.call(rbind, lapply(comps, function(cm) {
    gg <- expand.grid(i1 = seq_along(delta), i0 = seq_along(delta))
    if (measure == "ever") {
      v1 <- vapply(delta, function(d) .ever3(cm$r1, d), numeric(3))
      v0 <- vapply(delta, function(d) .ever3(cm$r0, d), numeric(3))
      return(data.frame(comparison = cm$label, delta_1 = delta[gg$i1], delta_0 = delta[gg$i0],
                        estimate = v1[1, gg$i1] - v0[1, gg$i0],
                        lower_dependence = v1[2, gg$i1] - v0[3, gg$i0],
                        upper_dependence = v1[3, gg$i1] - v0[2, gg$i0]))
    }
    v1 <- vapply(delta, cm$f1, numeric(1))
    v0 <- vapply(delta, cm$f0, numeric(1))
    data.frame(comparison = cm$label, delta_1 = delta[gg$i1], delta_0 = delta[gg$i0],
               estimate = v1[gg$i1] - v0[gg$i0])
  }))

  # Sign changes of fun on log(delta) in [lo, hi], refined by uniroot.
  # Returns the crossings and a status. A run of exact zeros between values
  # of opposite sign counts as one crossing (its midpoint); a zero touched
  # without a change of sign is not a crossing.
  basis <- if (measure == "ever") "independence estimate" else "expected share"
  tipping <- do.call(rbind, lapply(comps, function(cm) {
    at1 <- unname(cm$f1(1) - cm$f0(1))
    s <- if (is.na(at1) || at1 >= 0) 1 else -1
    paths <- list(
      "opposite directions"           = list(f = function(d) cm$f1(d^(-s)) - cm$f0(d^s), lo = 0),
      "both deltas equal"             = list(f = function(d) cm$f1(d) - cm$f0(d), lo = -12),
      "first varied, reference at 1"  = list(f = function(d) cm$f1(d) - cm$f0(1), lo = -12),
      "reference varied, first at 1"  = list(f = function(d) cm$f1(1) - cm$f0(d), lo = -12))
    dep1 <- if (measure == "ever") {
      a <- .ever3(cm$r1, 1); b <- .ever3(cm$r0, 1)
      (a[2] - b[3]) <= 0 && 0 <= (a[3] - b[2])
    } else NA
    # dependence-bound edge that moves toward zero: lower edge for a positive
    # contrast, upper edge for a negative one
    .dep_edge <- function(d1, d0) {
      a <- .ever3(cm$r1, d1); b <- .ever3(cm$r0, d0)
      if (s > 0) a[2] - b[3] else a[3] - b[2]
    }
    dep_paths <- list(
      "opposite directions"          = function(d) .dep_edge(d^(-s), d^s),
      "both deltas equal"            = function(d) .dep_edge(d, d),
      "first varied, reference at 1" = function(d) .dep_edge(d, 1),
      "reference varied, first at 1" = function(d) .dep_edge(1, d))
    do.call(rbind, lapply(names(paths), function(nm) {
      rr <- .dp_roots(paths[[nm]]$f, lo = paths[[nm]]$lo)
      r <- rr$roots
      st <- rr$status
      if (nm == "opposite directions") {
        r <- r[r > 1]
        if (st == "crossing" && !length(r)) st <- "no crossing in range"
        if (!is.na(at1) && abs(at1) < 1e-12 && st != "zero throughout range") {
          r <- numeric(0); st <- "zero at delta = 1"
        }
      }
      # first delta (nearest 1 on the log scale) at which the dependence
      # bounds of the contrast include zero
      dtip <- NA_real_
      if (measure == "ever") {
        lo_nm <- if (nm == "opposite directions") 0 else -12
        dtip <- .dp_first_hit(function(d) {
          e <- dep_paths[[nm]](d)
          !is.na(e) && (if (s > 0) e <= 0 else e >= 0)
        }, lo = lo_nm)
      }
      data.frame(comparison = cm$label, path = nm, status = st,
                 tipping_delta = if (length(r)) r else NA_real_,
                 crossing = if (length(r)) seq_along(r) else NA_integer_,
                 n_crossings = length(r),
                 basis = basis,
                 estimate_at_1 = at1,
                 dependence_interval_has_zero_at_1 = dep1,
                 dependence_tipping_delta = dtip,
                 bound_lower = unname(cm$f1(0) - cm$f0(Inf)),
                 bound_upper = unname(cm$f1(Inf) - cm$f0(0)))
    }))
  }))

  structure(list(grid = tibble::as_tibble(grid), tipping = tibble::as_tibble(tipping),
                 unanchored = unanch,
                 measure = measure, contrast = contrast, group_var = gvar,
                 ref = if (contrast == "group") ref else NULL, delta = delta),
            class = "dp_sensitivity")
}


#' @export
print.dp_sensitivity <- function(x, ...) {
  what <- if (x$measure == "prevalence") "share treated in a wave" else "share ever treated"
  cli::cli_h2("Tipping-point sensitivity: {what}")
  cli::cli_text("delta = odds of treatment in an unknown period relative to a known period in the same wave and group; delta = 1: unknown periods like known ones.")
  ua <- x$unanchored
  if (!is.null(ua) && nrow(ua) > 0) {
    cli::cli_alert_warning("{nrow(ua)} group-wave cell(s) have unknown periods but no observed decision; there the baseline probability is 0.5 by assumption, not from records (see {.code $unanchored}).")
  }
  if (is.null(x$tipping)) {
    one <- x$grid[abs(x$grid$delta - 1) < 1e-12, ]
    if (nrow(one)) {
      cli::cli_text("Estimates at delta = 1:")
      print(one, n = 20)
    } else {
      print(x$grid, n = 20)
    }
    return(invisible(x))
  }
  tp <- x$tipping
  if (x$measure == "ever") {
    cli::cli_text("Tipping points use the independence estimate. The dependence bounds can include zero sooner.")
  }
  for (cmp in unique(tp$comparison)) {
    r <- tp[tp$comparison == cmp, ]
    cli::cli_h3(cmp)
    cli::cli_verbatim(c(
      sprintf("At delta = 1  : %+.3f", r$estimate_at_1[1]),
      sprintf("Bounds        : %+.3f to %+.3f", r$bound_lower[1], r$bound_upper[1]),
      if (x$measure == "ever") sprintf("Dependence bounds include 0 at delta = 1: %s",
                                       if (isTRUE(r$dependence_interval_has_zero_at_1[1])) "yes" else "no"),
      if (x$measure == "ever") vapply(unique(r$path), function(p) {
        v <- r$dependence_tipping_delta[r$path == p][1]
        sprintf("Dependence bounds first include 0 at delta: %s (%s)",
                if (is.na(v)) "none in range" else format(signif(v, 3)), p)
      }, character(1)),
      vapply(unique(r$path), function(p) {
        rp <- r[r$path == p, ]
        txt <- switch(rp$status[1],
          "crossing" = paste(format(signif(rp$tipping_delta, 3)), collapse = ", "),
          "zero throughout range" = "contrast is zero throughout the search range",
          "zero at delta = 1" = "contrast is already zero at delta = 1",
          "not computable" = "not computable",
          "none in range")
        sprintf("Tipping delta : %s (%s)", txt, p)
      }, character(1))
    ))
  }
  invisible(x)
}


#' @export
plot.dp_sensitivity <- function(x, comparison = NULL, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Install {.pkg ggplot2} to plot.")
  }
  g <- as.data.frame(x$grid)
  g <- g[is.finite(g$estimate) &
           (if ("delta" %in% names(g)) g$delta > 0 & is.finite(g$delta) else
              g$delta_1 > 0 & is.finite(g$delta_1) & g$delta_0 > 0 & is.finite(g$delta_0)), ]
  if (is.null(x$tipping)) {
    col <- if (!is.null(x$group_var)) x$group_var else NULL
    g$grp <- if (is.null(col)) "all" else as.character(g[[col]])
    p <- ggplot2::ggplot(g, ggplot2::aes(x = .data$delta, y = .data$estimate,
                                         colour = .data$grp)) +
      ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
      ggplot2::scale_x_log10() +
      ggplot2::labs(x = "delta (odds ratio, unknown vs known periods)",
                    y = if (x$measure == "prevalence") "Share treated" else "Share ever treated",
                    colour = col) +
      .dp_theme()
    if ("time" %in% names(g)) p <- p + ggplot2::facet_wrap(~ time)
    if (is.null(col)) p <- p + ggplot2::theme(legend.position = "none")
    return(p)
  }
  if (is.null(comparison)) comparison <- unique(g$comparison)[1L]
  g <- g[g$comparison == comparison, ]
  lim <- max(abs(g$estimate))
  ggplot2::ggplot(g, ggplot2::aes(x = .data$delta_1, y = .data$delta_0, z = .data$estimate)) +
    ggplot2::geom_raster(ggplot2::aes(fill = .data$estimate)) +
    (if (min(g$estimate) < 0 && max(g$estimate) > 0)
      ggplot2::geom_contour(breaks = 0, colour = "black", linewidth = 0.7)) +
    ggplot2::geom_point(data = data.frame(delta_1 = 1, delta_0 = 1, estimate = 0),
                        shape = 3, size = 3) +
    ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                                  midpoint = 0, limits = c(-lim, lim)) +
    ggplot2::labs(x = "delta, first term", y = "delta, reference term",
                  fill = comparison,
                  title = if (min(g$estimate) < 0 && max(g$estimate) > 0)
                    "Contrast by delta (black line: contrast = 0)" else
                    "Contrast by delta (no sign change in this range)") +
    .dp_theme()
}


.dp_roots <- function(fun, lo = -12, hi = 12, n = 481, tol = 1e-12) {
  u <- seq(lo, hi, length.out = n)
  v <- vapply(exp(u), fun, numeric(1))
  ok <- !is.na(v)
  if (!any(ok)) return(list(roots = numeric(0), status = "not computable"))
  sg <- ifelse(abs(v) < tol, 0, sign(v))
  if (all(sg[ok] == 0)) return(list(roots = numeric(0), status = "zero throughout range"))
  nz <- which(ok & sg != 0)
  out <- numeric(0)
  if (length(nz) > 1L) for (k in seq_len(length(nz) - 1L)) {
    i <- nz[k]; j <- nz[k + 1L]
    if (sg[i] == sg[j]) next
    if (j == i + 1L) {
      out <- c(out, stats::uniroot(function(z) fun(exp(z)), c(u[i], u[j]), tol = 1e-9)$root)
    } else {
      out <- c(out, (u[i + 1L] + u[j - 1L]) / 2)   # run of zeros between them
    }
  }
  list(roots = sort(unique(exp(out))),
       status = if (length(out)) "crossing" else "no crossing in range")
}

# Nearest delta to 1 (on the log scale) at which pred() first holds,
# searching outward from 1 over [lo, hi]; refined by bisection.
.dp_first_hit <- function(pred, lo = -12, hi = 12, n = 481) {
  best <- NA_real_
  for (side in c(1, -1)) {
    end <- if (side > 0) hi else lo
    if ((side > 0 && end <= 0) || (side < 0 && end >= 0)) next
    u <- seq(0, end, length.out = ceiling(n / 2))
    h <- vapply(u, function(z) isTRUE(pred(exp(z))), logical(1))
    k <- which(h)[1]
    if (is.na(k)) next
    if (k == 1L) return(1)
    a <- u[k - 1L]; b <- u[k]
    for (it in 1:60) { m <- (a + b) / 2; if (isTRUE(pred(exp(m)))) b <- m else a <- m }
    z <- (a + b) / 2
    if (is.na(best) || abs(z) < abs(log(best))) best <- exp(z)
  }
  best
}
