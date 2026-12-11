# =========================================================
# Internal helpers shared by dp_describe(), dp_dri(), dp_equity()
# =========================================================

# Schedule of a decision_path object (objects built before 0.2.1 have none).
.dp_schedule <- function(x) {
  if (!is.null(x$schedule)) x$schedule else x$times
}

# Units x scheduled-waves matrices: decisions (NA = missing or not at risk),
# row presence, and eligibility (FALSE = not at risk).
.dp_grid <- function(x) {
  paths <- x$paths
  sched <- .dp_schedule(x)
  ids   <- unique(paths[[x$id_var]])
  rows  <- match(paths[[x$id_var]], ids)
  cols  <- match(as.numeric(paths[[x$time_var]]), as.numeric(sched))
  M <- matrix(NA_integer_, length(ids), length(sched))
  M[cbind(rows, cols)] <- as.integer(paths[[x$decision_var]])
  P <- matrix(FALSE, length(ids), length(sched))
  P[cbind(rows, cols)] <- TRUE
  E <- matrix(TRUE, length(ids), length(sched))
  ev <- x$eligible_var
  if (!is.null(ev) && ev %in% names(paths)) {
    E[cbind(rows, cols)] <- as.logical(paths[[ev]])
    M[!E] <- NA_integer_
  }
  list(M = M, present = P, eligible = E, ids = ids, schedule = sched)
}

.dp_check_gaps <- function(gaps) {
  if (!is.character(gaps) || length(gaps) < 1L) {
    cli::cli_abort("{.arg gaps} must be {.val skip} or {.val break}.")
  }
  gaps <- gaps[1L]
  if (!gaps %in% c("skip", "break")) {
    cli::cli_abort("{.arg gaps} must be {.val skip} or {.val break}, not {.val {gaps}}.")
  }
  gaps
}

# One group value per unit: the first non-missing value in time order
# (paths are sorted by id and time in dp_build()). A unit whose group is
# missing at every row gets NA and is left out of group summaries. Warns if
# the group variable is not constant within units or is missing for units.
.dp_unit_group <- function(x, grp_var) {
  paths <- x$paths
  ids   <- unique(paths[[x$id_var]])
  if (is.null(grp_var) || is.na(grp_var) || !grp_var %in% names(paths)) {
    return(rep(NA, length(ids)))
  }
  gv <- paths[[grp_var]]
  if (all(is.na(gv))) {
    cli::cli_warn("Group variable {.var {grp_var}} is missing for every row; no unit has a group.")
    return(rep(NA, length(ids)))
  }
  f <- factor(paths[[x$id_var]], levels = ids)
  n_vals <- vapply(
    split(gv, f),
    function(g) length(unique(g[!is.na(g)])),
    integer(1)
  )
  if (any(n_vals > 1L)) {
    cli::cli_warn(c(
      "!" = "{.var {grp_var}} varies within {sum(n_vals > 1L)} unit(s).",
      "i" = "The first non-missing value is used for each unit (a baseline grouping)."
    ))
  }
  ok  <- !is.na(gv)
  pos <- match(ids, paths[[x$id_var]][ok])
  out <- gv[ok][pos]
  if (anyNA(pos)) {
    cli::cli_warn(c(
      "!" = "{.var {grp_var}} is missing at every row for {sum(is.na(pos))} unit(s).",
      "i" = "They are left out of group summaries."
    ))
  }
  out
}

# Switching statistics for one unit's schedule-aligned decision vector g
# (NA = missing wave).
#
# gaps = "skip":  observed decisions are treated as consecutive, ignoring
#                 missing waves between them.
# gaps = "break": only pairs of adjacent scheduled waves that are both
#                 observed count as transitions; a missing wave splits the
#                 path into separate segments.
#
# The expected number of switches is the mean under a random ordering of the
# unit's own decisions within each segment (Wald and Wolfowitz runs count
# minus one): sum over segments of 2 k (n - k) / n.
.dp_switch_stats <- function(g, gaps = "skip") {
  obs <- !is.na(g)
  n   <- sum(obs)
  k   <- sum(g[obs] == 1L)
  .seg_e <- function(d) {
    m <- length(d)
    if (m < 2L) return(0)
    kk <- sum(d == 1L)
    2 * kk * (m - kk) / m
  }
  if (gaps == "skip") {
    d <- g[obs]
    pairs <- n - 1L
    if (pairs < 1L) {
      return(c(n = n, k = k, switches = NA_real_, expected = NA_real_,
               pairs = 0, rate = NA_real_))
    }
    s <- sum(d[-1L] != d[-n])
    e <- .seg_e(d)
  } else {
    Tn  <- length(g)
    adj <- if (Tn > 1L) obs[-1L] & obs[-Tn] else logical(0)
    pairs <- sum(adj)
    if (pairs < 1L) {
      return(c(n = n, k = k, switches = NA_real_, expected = NA_real_,
               pairs = 0, rate = NA_real_))
    }
    s  <- sum(g[-1L][adj] != g[-Tn][adj])
    r  <- rle(obs)
    en <- cumsum(r$lengths)
    st <- en - r$lengths + 1L
    e  <- 0
    for (j in which(r$values & r$lengths >= 2L)) e <- e + .seg_e(g[st[j]:en[j]])
  }
  c(n = n, k = k, switches = s, expected = e, pairs = pairs, rate = s / pairs)
}

# Pooled chance-corrected persistence: 1 - sum(observed) / sum(expected),
# over units whose expected number of switches is positive.
.dp_persistence <- function(switches, expected) {
  ok <- !is.na(switches) & !is.na(expected) & expected > 0
  if (!any(ok)) return(NA_real_)
  1 - sum(switches[ok]) / sum(expected[ok])
}

# Plug-in Shannon entropy (bits) and the Miller-Madow correction.
.dp_shannon <- function(strings) {
  strings <- strings[!is.na(strings) & nchar(strings) > 0L]
  if (length(strings) == 0L) {
    return(c(H = 0, H_mm = 0, k = 0, n = 0))
  }
  freq  <- table(strings)
  probs <- as.numeric(freq) / sum(freq)
  H     <- -sum(probs * log2(probs))
  k     <- length(freq)
  n     <- length(strings)
  c(H = H, H_mm = H + (k - 1) / (2 * n * log(2)), k = k, n = n)
}
