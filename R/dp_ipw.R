#' Share Treated per Wave with Inverse-Probability Weights for Observation
#'
#' The observed share treated in a wave is unbiased only if periods with a
#' recorded decision are like those without. \code{dp_ipw()} relaxes this
#' to missingness at random given covariates: it models the chance that an
#' at-risk period is observed and weights each observed period by the
#' inverse of that chance.
#'
#' For every at-risk unit and wave, a logistic regression of \emph{observed}
#' (a decision is recorded) on the right-hand side of \code{formula} gives
#' \eqn{\hat\pi_{ij}}. The weighted share treated in wave \eqn{j} is
#' \deqn{\hat p_j = \frac{\sum_i R_{ij} y_{ij} / \hat\pi_{ij}}{\sum_i
#' R_{ij} / \hat\pi_{ij}},}
#' where \eqn{R_{ij} = 1} when the decision is observed. It is consistent
#' when observation depends only on the covariates in the model, not on the
#' unrecorded treatment itself. If that is in doubt, use
#' \code{\link{dp_sensitivity}} and report the bounds, which the output
#' also contains.
#'
#' Covariates come from \code{covariates}, joined by unit (and by wave when
#' it has a time column). Two derived variables can also be used in
#' \code{formula}: \code{.wave}, the wave as a factor, and
#' \code{.prior_treated}, 1 if the unit had an observed treated period
#' earlier in the schedule and 0 otherwise.
#'
#' Two conditions matter. Every at-risk period must have a real chance of
#' being recorded (positivity): fitted probabilities near 0 give huge
#' weights and unstable estimates. And the observation model must be
#' correct. The attribute \code{diagnostics} reports the smallest fitted
#' probability, how many are below 0.05, quantiles of the weights, whether
#' the model converged, and any warnings from the fit; the print method
#' flags problems. \code{trim} caps large weights, at the cost of some
#' bias.
#'
#' Intervals come from a bootstrap that resamples units and refits the
#' observation model in each replicate. Set \code{B = 0} to skip it.
#'
#' @param x A \code{decision_path} object from \code{\link{dp_build}}.
#' @param formula One-sided formula for the observation model, such as
#'   \code{~ age + sex + .wave}.
#' @param covariates Optional data frame with a column named like the id
#'   column of \code{x} (unit-level covariates), and optionally a column
#'   named like its time column (covariates that change by wave).
#' @param by Optional group variable name. Defaults to \code{x$group_var}.
#' @param B Bootstrap replicates for the intervals. Default 200; 0 skips.
#' @param conf Confidence level. Default 0.95.
#' @param trim Optional upper limit for the weights; larger weights are set
#'   to it. Default \code{NULL} (no trimming).
#'
#' @return A tibble of class \code{dp_ipw} with one row per group and wave:
#'   \code{n_risk}, \code{n_observed}, \code{observed_share},
#'   \code{ipw_share}, \code{lower}, \code{upper}, \code{bound_lower}, and
#'   \code{bound_upper}. The attribute \code{model} holds the fitted
#'   \code{glm}; \code{max_weight} the largest weight used;
#'   \code{diagnostics} the positivity and fit checks described above.
#'
#' @references
#' Robins, J. M., Rotnitzky, A., & Zhao, L. P. (1995). Analysis of
#' semiparametric regression models for repeated outcomes in the presence
#' of missing data. \emph{Journal of the American Statistical Association},
#' 90(429), 106--121. \doi{10.1080/01621459.1995.10476493}
#'
#' @examples
#' set.seed(1)
#' n <- 60
#' dat <- data.frame(id = rep(1:n, each = 4), wave = rep(1:4, n))
#' sev <- rep(stats::rbinom(n, 1, 0.5), each = 4)
#' dat$rx <- stats::rbinom(nrow(dat), 1, 0.2 + 0.4 * sev)
#' dat$rx[stats::runif(nrow(dat)) < 0.1 + 0.4 * sev] <- NA
#' dp  <- dp_build(dat, id, wave, rx)
#' cov <- data.frame(id = 1:n, severe = sev[seq(1, 4 * n, by = 4)])
#' dp_ipw(dp, ~ severe, covariates = cov, B = 50)
#'
#' @export
dp_ipw <- function(x, formula, covariates = NULL, by = NULL, B = 200,
                   conf = 0.95, trim = NULL) {
  if (!inherits(x, "decision_path")) {
    cli::cli_abort("{.arg x} must be a {.cls decision_path} object from {.fn dp_build}.")
  }
  if (!inherits(formula, "formula") || length(formula) != 2L) {
    cli::cli_abort("{.arg formula} must be a one-sided formula, such as {.code ~ age + .wave}.")
  }
  if (!is.numeric(B) || length(B) != 1L || B < 0) cli::cli_abort("{.arg B} must be 0 or more.")
  if (!is.numeric(conf) || length(conf) != 1L || conf <= 0 || conf >= 1) {
    cli::cli_abort("{.arg conf} must be a single number between 0 and 1.")
  }
  if (!is.null(trim) && (!is.numeric(trim) || length(trim) != 1L || trim <= 1)) {
    cli::cli_abort("{.arg trim} must be a single number above 1.")
  }

  grp_var <- if (!is.null(by)) by else x$group_var
  gr <- .dp_grid(x)
  M <- gr$M; E <- gr$eligible; Tn <- ncol(M); n <- nrow(M)
  grp <- .dp_unit_group(x, grp_var)
  has_grp <- !is.null(grp_var) && grp_var %in% names(x$paths)
  g_unit <- if (has_grp) as.character(grp) else rep("all", n)

  # at-risk unit-waves
  idx <- which(E, arr.ind = TRUE)
  idx <- idx[order(idx[, 1], idx[, 2]), , drop = FALSE]
  prior <- t(apply(M, 1, function(g) {
    v <- !is.na(g) & g == 1L
    c(0L, as.integer(cumsum(v)[-length(v)] > 0))
  }))
  if (Tn == 1L) prior <- matrix(0L, n, 1)
  dat <- data.frame(.unit = idx[, 1], .k = idx[, 2],
                    .obs = as.integer(!is.na(M[idx])),
                    .y = M[idx],
                    .grp = g_unit[idx[, 1]],
                    .wave = factor(idx[, 2]),
                    .prior_treated = prior[idx])
  dat[[x$id_var]] <- gr$ids[dat$.unit]
  dat[[x$time_var]] <- gr$schedule[dat$.k]

  if (!is.null(covariates)) {
    covariates <- as.data.frame(covariates)
    if (!x$id_var %in% names(covariates)) {
      cli::cli_abort("{.arg covariates} needs a column {.var {x$id_var}}.")
    }
    keys <- if (x$time_var %in% names(covariates)) c(x$id_var, x$time_var) else x$id_var
    if (anyDuplicated(covariates[, keys, drop = FALSE])) {
      cli::cli_abort("{.arg covariates} must have one row per {.var {keys}}.")
    }
    extra <- setdiff(names(covariates), names(dat))
    dat <- merge(dat, covariates[, c(keys, extra), drop = FALSE], by = keys,
                 all.x = TRUE, sort = FALSE)
    dat <- dat[order(dat$.unit, dat$.k), ]
  }
  vars <- all.vars(formula)
  miss <- setdiff(vars, names(dat))
  if (length(miss)) cli::cli_abort("Variable(s) {.var {miss}} not found in {.arg covariates}.")
  cc <- stats::complete.cases(dat[, vars, drop = FALSE])
  if (!all(cc)) {
    cli::cli_abort("{sum(!cc)} at-risk unit-wave(s) have missing covariates in the observation model.")
  }
  fml <- stats::update(formula, .obs ~ .)
  levs <- sort(unique(g_unit[!is.na(g_unit)]))
  if (has_grp && is.factor(x$paths[[grp_var]])) {
    levs <- intersect(levels(x$paths[[grp_var]]), levs)
  }

  .fit <- function(d, quiet = TRUE) {
    warns <- character(0)
    m <- withCallingHandlers(
      stats::glm(fml, family = stats::binomial(), data = d),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        if (quiet) invokeRestart("muffleWarning")
      })
    pi <- stats::fitted(m)
    w <- ifelse(d$.obs == 1L, 1 / pi, 0)
    if (!is.null(trim)) w <- pmin(w, trim)
    est <- do.call(rbind, lapply(levs, function(g) {
      s <- d$.grp == g & !is.na(d$.grp)
      vapply(seq_len(Tn), function(k) {
        r <- s & d$.k == k & d$.obs == 1L
        if (!any(r)) NA_real_ else sum(w[r] * d$.y[r]) / sum(w[r])
      }, numeric(1))
    }))
    list(model = m, est = est, maxw = max(w), pi = pi, w = w[d$.obs == 1L],
         warnings = unique(warns), converged = isTRUE(m$converged))
  }
  main <- .fit(dat, quiet = TRUE)
  diag <- list(
    min_prob_observed = min(main$pi),
    n_prob_below_0.05 = sum(main$pi < 0.05),
    weights = stats::quantile(main$w, c(0, 0.5, 0.9, 0.99, 1), names = TRUE),
    converged = main$converged,
    warnings = main$warnings)

  lo <- up <- matrix(NA_real_, length(levs), Tn)
  if (B > 0) {
    rows_by_unit <- split(seq_len(nrow(dat)), dat$.unit)
    units <- as.integer(names(rows_by_unit))
    reps <- array(NA_real_, c(length(levs), Tn, B))
    for (b in seq_len(B)) {
      pick <- sample(units, length(units), replace = TRUE)
      rr <- unlist(rows_by_unit[as.character(pick)], use.names = FALSE)
      reps[, , b] <- tryCatch(.fit(dat[rr, , drop = FALSE])$est,
                              error = function(e) matrix(NA_real_, length(levs), Tn))
    }
    a <- (1 - conf) / 2
    lo <- apply(reps, c(1, 2), stats::quantile, probs = a, na.rm = TRUE)
    up <- apply(reps, c(1, 2), stats::quantile, probs = 1 - a, na.rm = TRUE)
    if (length(levs) == 1L) { lo <- matrix(lo, 1); up <- matrix(up, 1) }
  }

  res <- do.call(rbind, lapply(seq_along(levs), function(gi) {
    g <- levs[gi]
    s <- dat$.grp == g & !is.na(dat$.grp)
    n_risk <- tabulate(dat$.k[s], Tn)
    n_obs  <- tabulate(dat$.k[s & dat$.obs == 1L], Tn)
    n_pos  <- tabulate(dat$.k[s & dat$.obs == 1L & dat$.y == 1L], Tn)
    data.frame(group = g, time = gr$schedule, n_risk = n_risk, n_observed = n_obs,
               observed_share = ifelse(n_obs > 0, n_pos / pmax(n_obs, 1), NA_real_),
               ipw_share = main$est[gi, ], lower = lo[gi, ], upper = up[gi, ],
               bound_lower = ifelse(n_risk > 0, n_pos / pmax(n_risk, 1), NA_real_),
               bound_upper = ifelse(n_risk > 0, (n_pos + n_risk - n_obs) / pmax(n_risk, 1), NA_real_))
  }))
  res <- tibble::as_tibble(res)
  if (has_grp) names(res)[1L] <- grp_var else res$group <- NULL
  attr(res, "group_var") <- if (has_grp) grp_var else NULL
  attr(res, "model") <- main$model
  attr(res, "max_weight") <- main$maxw
  attr(res, "diagnostics") <- diag
  attr(res, "formula") <- formula
  attr(res, "B") <- B
  attr(res, "conf") <- conf
  class(res) <- c("dp_ipw", class(res))
  res
}


#' @export
print.dp_ipw <- function(x, ...) {
  cli::cli_h2("Share treated per wave, weighted for observation")
  cli::cli_text("Observation model: {.code {deparse(attr(x, 'formula'))}}; largest weight {format(signif(attr(x, 'max_weight'), 3))}.")
  y <- x
  attr(y, "model") <- NULL
  class(y) <- setdiff(class(y), "dp_ipw")
  print(y, n = Inf)
  dg <- attr(x, "diagnostics")
  if (!is.null(dg)) {
    if (dg$min_prob_observed < 0.05) {
      cli::cli_alert_warning("{dg$n_prob_below_0.05} at-risk period(s) have a fitted probability of being recorded below 0.05 (smallest {format(signif(dg$min_prob_observed, 2))}). Weights may be unstable; consider {.arg trim} or a simpler model.")
    }
    if (!isTRUE(dg$converged)) cli::cli_alert_warning("The observation model did not converge.")
    for (w in dg$warnings) cli::cli_alert_warning("Model fit: {w}")
  }
  cli::cli_alert_info("Valid if observation depends only on the modelled covariates and the model is correct. Bounds (bound_lower, bound_upper) hold without that assumption.")
  invisible(x)
}


#' @export
plot.dp_ipw <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("Install {.pkg ggplot2} to plot.")
  }
  gv <- attr(x, "group_var")
  df <- as.data.frame(unclass(x))
  df$grp <- if (is.null(gv)) "all" else as.character(df[[gv]])
  df$t <- as.numeric(df$time)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$t)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$bound_lower, ymax = .data$bound_upper),
                         fill = "grey85") +
    ggplot2::geom_line(ggplot2::aes(y = .data$observed_share), linetype = 2, colour = "grey40") +
    ggplot2::geom_line(ggplot2::aes(y = .data$ipw_share), colour = "#1f4e79", linewidth = 0.8) +
    ggplot2::labs(x = "Wave", y = "Share treated",
                  caption = "Solid: weighted; dashed: observed; grey: bounds") +
    .dp_theme()
  if (!all(is.na(df$lower))) {
    p <- p + ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                                    width = 0.15, colour = "#1f4e79")
  }
  if (!is.null(gv)) p <- p + ggplot2::facet_wrap(~ grp)
  p
}
