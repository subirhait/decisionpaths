#' Decision Reliability Index (DRI) and Chance-Corrected Persistence
#'
#' Summarizes how stable decisions are over time. The Decision Reliability
#' Index (DRI) is a descriptive temporal-stability index: one minus the mean
#' per-unit switching rate. It is not a reliability coefficient in the
#' psychometric (true-score) sense.
#'
#' Because a unit that is almost always (or almost never) assigned cannot
#' switch often, the DRI is high whenever dosage is near 0 or 1, whatever the
#' decision process. \code{dp_dri()} therefore also reports a
#' chance-corrected \emph{persistence} index,
#' \deqn{P = 1 - \frac{\sum_i S_i}{\sum_i E_i},}{P = 1 - sum(S_i) / sum(E_i),}
#' where \eqn{S_i} is the observed number of switches for unit \eqn{i} and
#' \eqn{E_i = 2 k_i (n_i - k_i) / n_i} is the expected number of switches if
#' the unit's own \eqn{k_i} assignments among its \eqn{n_i} waves were
#' placed in random order (the expected number of runs minus one; Wald and
#' Wolfowitz, 1940). \eqn{P = 0} means decisions switch as often as a random
#' ordering of the same assignments would; \eqn{P > 0} means assignments are
#' clustered in time beyond what dosage implies; \eqn{P < 0} means more
#' alternation than chance. Units that never vary (\eqn{E_i = 0}) carry no
#' information about ordering and do not enter \eqn{P}.
#'
#' Missing scheduled waves are handled as set by \code{gaps} (see
#' \code{\link{dp_describe}}). With \code{gaps = "break"}, only transitions
#' between adjacent scheduled waves that are both observed count, and the
#' expected number of switches is summed over the observed segments. Units
#' with no countable transition are excluded.
#'
#' \strong{Wave-adjusted benchmark.} The persistence index compares each unit
#' with a random reordering of its own assignments. If everyone follows a
#' common rollout (for example, all units \code{0-0-0-1-1-1}), persistence is
#' high because of the schedule, not because of anything specific to units.
#' With \code{wave_benchmark = TRUE}, \code{dp_dri()} also compares observed
#' switching with a null model that fixes both each unit's number of
#' assignments and the number assigned at each wave: all units x waves
#' matrices with those totals are taken as equally likely, and are sampled by
#' curveball trades (Strona et al., 2014). The wave-adjusted persistence is
#' \eqn{1 - S / E_0[S]}{1 - S / E0[S]}, where \eqn{S} is the observed total of
#' switches and \eqn{E_0[S]}{E0[S]} its mean under the null; the one-sided
#' Monte Carlo p-value is the share of null draws with at most \eqn{S}
#' switches. The null draws are successive states of a Markov chain after a
#' burn-in, so they are correlated rather than independent exact samples;
#' the p-value is therefore approximate, not an exact conditional test, and
#' a larger \code{n_sim} gives a more reliable value. Positive values mean assignments cluster within units beyond
#' what unit dosage and the common schedule imply. The benchmark uses units
#' observed at every scheduled wave, and units assigned at none or all of the
#' waves carry no ordering information. When the two sets of totals leave no
#' room to reorder assignments (as in the common-rollout example), no
#' variation is detected in the null draws, the estimate is \code{NA}, and
#' the result says so.
#'
#' @param x A \code{decision_path} object from \code{\link{dp_build}}.
#' @param by Optional character string naming a group variable for stratified
#'   output. Defaults to \code{x$group_var}.
#' @param ci Logical. If \code{TRUE}, compute percentile confidence
#'   intervals for the DRI and persistence by resampling units (a cluster
#'   bootstrap). Group intervals resample units within each group. Default
#'   \code{FALSE}. Call \code{set.seed()} first for reproducible intervals.
#' @param R Integer. Number of bootstrap resamples. Default 999.
#' @param conf Confidence level. Default 0.95.
#' @param gaps How missing scheduled waves are handled: \code{"skip"}
#'   (default) or \code{"break"}. See \code{\link{dp_describe}}.
#' @param wave_benchmark Logical. Compute the wave-adjusted persistence
#'   benchmark? Default \code{FALSE}. Call \code{set.seed()} first for
#'   reproducible results.
#' @param n_sim Number of null draws for the wave-adjusted benchmark.
#'   Default 1000.
#'
#' @return A list of class \code{dp_dri} with components:
#' \describe{
#'   \item{group}{Group variable name used (NA if none).}
#'   \item{mean_switching_rate}{Mean per-unit switching rate.}
#'   \item{DRI}{Decision Reliability Index = 1 - mean_switching_rate.}
#'   \item{persistence}{Chance-corrected persistence index (see Details).}
#'   \item{n_units}{Number of units with a defined switching rate.}
#'   \item{unit_dri}{Per-unit tibble with the number of non-missing waves,
#'     observed and expected switches, switching rate, and group.}
#'   \item{by_group}{By-group summary tibble (NULL if no group).}
#'   \item{ci}{Tibble of bootstrap intervals (NULL if \code{ci = FALSE}).}
#'   \item{wave}{List with the wave-adjusted benchmark (NULL unless
#'     \code{wave_benchmark = TRUE}): \code{persistence_wave},
#'     \code{persistence_unit} (the within-unit index on the same units),
#'     observed and expected switches, \code{p_value}, the numbers of units
#'     used, excluded, and informative, \code{informative}, and a
#'     \code{note}.}
#'   \item{gaps}{The \code{gaps} setting used.}
#'   \item{group_var}{Group variable name.}
#' }
#'
#' @references
#' Strona, G., Nappo, D., Boccacci, F., Fattorini, S., & San-Miguel-Ayanz, J.
#' (2014). A fast and unbiased procedure to randomize ecological binary
#' matrices with fixed row and column totals. \emph{Nature Communications},
#' 5, 4114. \doi{10.1038/ncomms5114}
#'
#' Wald, A., & Wolfowitz, J. (1940). On a test whether two samples are from
#' the same population. \emph{The Annals of Mathematical Statistics}, 11(2),
#' 147--162. \doi{10.1214/aoms/1177731909}
#'
#' @examples
#' dat <- data.frame(
#'   id       = c(1, 1, 1, 2, 2, 2),
#'   time     = c(1, 2, 3, 1, 2, 3),
#'   decision = c(0, 1, 1, 1, 1, 0)
#' )
#' dp  <- dp_build(dat, id, time, decision)
#' dri <- dp_dri(dp)
#' dri$DRI
#' dri$persistence
#'
#' # A common rollout: high within-unit persistence, nothing beyond the schedule
#' roll <- data.frame(id = rep(1:20, each = 6), time = rep(1:6, 20),
#'                    decision = rep(c(0, 0, 0, 1, 1, 1), 20))
#' set.seed(1)
#' r <- dp_dri(dp_build(roll, id, time, decision), wave_benchmark = TRUE,
#'             n_sim = 200)
#' r$persistence
#' r$wave$persistence_wave
#' r$wave$note
#'
#' @export
dp_dri <- function(x, by = NULL, ci = FALSE, R = 999L, conf = 0.95,
                   gaps = c("skip", "break"), wave_benchmark = FALSE,
                   n_sim = 1000L) {

  if (!inherits(x, "decision_path")) {
    cli::cli_abort(
      "{.arg x} must be a {.cls decision_path} object from {.fn dp_build}."
    )
  }
  if (!is.logical(ci) || length(ci) != 1L || is.na(ci)) {
    cli::cli_abort("{.arg ci} must be TRUE or FALSE.")
  }
  if (ci) {
    if (!is.numeric(R) || length(R) != 1L || R < 2) {
      cli::cli_abort("{.arg R} must be a single number of at least 2.")
    }
    if (!is.numeric(conf) || length(conf) != 1L || conf <= 0 || conf >= 1) {
      cli::cli_abort("{.arg conf} must be a single number between 0 and 1.")
    }
  }

  gaps <- .dp_check_gaps(gaps)
  if (!is.logical(wave_benchmark) || length(wave_benchmark) != 1L || is.na(wave_benchmark)) {
    cli::cli_abort("{.arg wave_benchmark} must be TRUE or FALSE.")
  }
  if (wave_benchmark && (!is.numeric(n_sim) || length(n_sim) != 1L || n_sim < 10)) {
    cli::cli_abort("{.arg n_sim} must be a single number of at least 10.")
  }

  grp_var <- if (!is.null(by)) by else x$group_var
  has_grp <- !is.null(grp_var) && grp_var %in% names(x$paths)

  gr    <- .dp_grid(x)
  stats <- do.call(rbind, lapply(seq_len(nrow(gr$M)), function(i) {
    .dp_switch_stats(gr$M[i, ], gaps = gaps)
  }))

  unit_tbl <- tibble::tibble(
    id                = gr$ids,
    n_obs             = as.integer(stats[, "n"]),
    n_transitions     = as.integer(stats[, "pairs"]),
    switches          = stats[, "switches"],
    expected_switches = stats[, "expected"],
    switching_rate    = stats[, "rate"],
    group             = .dp_unit_group(x, grp_var)
  )
  names(unit_tbl)[names(unit_tbl) == "id"] <- x$id_var

  .summ <- function(tb) {
    msr <- mean(tb$switching_rate, na.rm = TRUE)
    if (is.nan(msr)) msr <- NA_real_
    c(mean_switching_rate = msr,
      DRI = 1 - msr,
      persistence = .dp_persistence(tb$switches, tb$expected_switches),
      n = sum(!is.na(tb$switching_rate)))
  }

  overall <- .summ(unit_tbl)

  by_group <- NULL
  grp_vals <- NULL
  if (has_grp) {
    grp_vals <- unique(unit_tbl$group[!is.na(unit_tbl$group)])
    by_group <- do.call(rbind, lapply(grp_vals, function(g) {
      s <- .summ(unit_tbl[!is.na(unit_tbl$group) & unit_tbl$group == g, ])
      data.frame(
        group               = g,
        n                   = as.integer(s[["n"]]),
        mean_switching_rate = s[["mean_switching_rate"]],
        DRI                 = s[["DRI"]],
        persistence         = s[["persistence"]],
        stringsAsFactors    = FALSE
      )
    }))
    names(by_group)[names(by_group) == "group"] <- grp_var
    by_group <- tibble::as_tibble(by_group)
  }

  # ── Cluster bootstrap ───────────────────────────────────────────────────
  ci_tbl <- NULL
  if (ci) {
    R     <- as.integer(R)
    alpha <- (1 - conf) / 2
    valid <- unit_tbl[!is.na(unit_tbl$switching_rate), ]

    .boot <- function(tb) {
      n <- nrow(tb)
      if (n == 0L) return(matrix(NA_real_, R, 2L))
      t(vapply(seq_len(R), function(r) {
        s <- .summ(tb[sample.int(n, n, replace = TRUE), ])
        c(s[["DRI"]], s[["persistence"]])
      }, numeric(2)))
    }
    .row <- function(level, est, draws) {
      tibble::tibble(
        level     = as.character(level),
        statistic = c("DRI", "persistence"),
        estimate  = est,
        lower     = apply(draws, 2, stats::quantile, probs = alpha,
                          na.rm = TRUE, names = FALSE),
        upper     = apply(draws, 2, stats::quantile, probs = 1 - alpha,
                          na.rm = TRUE, names = FALSE)
      )
    }

    rows <- list(.row("overall",
                      c(overall[["DRI"]], overall[["persistence"]]),
                      .boot(valid)))
    if (has_grp) {
      for (g in grp_vals) {
        sub <- valid[!is.na(valid$group) & valid$group == g, ]
        bg  <- by_group[by_group[[grp_var]] == g, ]
        rows[[length(rows) + 1L]] <- .row(g, c(bg$DRI, bg$persistence),
                                          .boot(sub))
      }
    }
    ci_tbl <- do.call(rbind, rows)
    attr(ci_tbl, "conf") <- conf
    attr(ci_tbl, "R")    <- R
  }

  wave <- NULL
  if (wave_benchmark) {
    wave <- .dp_wave_benchmark(gr$M, n_sim = as.integer(n_sim))
  }

  structure(
    list(
      group               = if (has_grp) grp_var else NA_character_,
      mean_switching_rate = overall[["mean_switching_rate"]],
      DRI                 = overall[["DRI"]],
      persistence         = overall[["persistence"]],
      n_units             = as.integer(overall[["n"]]),
      unit_dri            = unit_tbl,
      by_group            = by_group,
      ci                  = ci_tbl,
      wave                = wave,
      gaps                = gaps,
      group_var           = if (has_grp) grp_var else NULL
    ),
    class = c("dp_dri", "list")
  )
}


#' @export
print.dp_dri <- function(x, ...) {
  cli::cli_h2("Decision Reliability Index (DRI)")
  cli::cli_verbatim(c(
    sprintf("Units               : %d", x$n_units),
    sprintf("Mean switching rate : %.3f", x$mean_switching_rate),
    sprintf("DRI                 : %.3f", x$DRI),
    sprintf("Persistence         : %.3f (0 = chance-level ordering)", x$persistence),
    sprintf("Gaps                : %s", x$gaps %||% "skip")
  ))
  if (!is.null(x$wave)) {
    w <- x$wave
    cli::cli_h3("Wave-adjusted benchmark (unit and wave totals fixed)")
    cli::cli_verbatim(c(
      sprintf("Complete units      : %d used, %d excluded (missing waves), %d vary over time",
              w$n_units, w$n_excluded, w$n_informative),
      sprintf("Persistence (unit)  : %.3f", w$persistence_unit),
      sprintf("Persistence (wave)  : %s", if (is.na(w$persistence_wave)) "NA" else sprintf("%.3f", w$persistence_wave)),
      sprintf("Monte Carlo p-value : %s (%d draws)", if (is.na(w$p_value)) "NA" else format.pval(w$p_value, digits = 3), w$n_sim)
    ))
    if (!is.na(w$note)) cli::cli_alert_info(w$note)
  }
  if (!is.null(x$by_group)) {
    cli::cli_h3("By group:")
    print(x$by_group, n = Inf)
  }
  if (!is.null(x$ci)) {
    cli::cli_h3(
      "{round(100 * attr(x$ci, 'conf'))}% cluster-bootstrap intervals ({attr(x$ci, 'R')} resamples):"
    )
    print(x$ci, n = Inf)
  }
  invisible(x)
}

#' @export
summary.dp_dri <- function(object, ...) print(object, ...)
