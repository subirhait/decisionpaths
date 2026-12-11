#' Build Person-Period Treatment Data from Episodes
#'
#' Converts treatment episodes (start and stop days, as in prescription,
#' dispensing, or administration records) and each patient's follow-up
#' window into a person-period panel that \code{\link{dp_build}} can read.
#'
#' Follow-up for patient \eqn{i} is the closed day interval
#' \eqn{[entry_i, exit_i]}. It is divided into periods of \code{period} days
#' starting at entry: period \eqn{k} covers days
#' \eqn{entry_i + (k-1)p} to \eqn{entry_i + kp - 1}. Overlapping episodes of
#' the same patient are merged first, so a day is never counted twice. A
#' period is \code{treated} when the treated days inside follow-up reach
#' \code{min_days}, or, when \code{min_share} is given, when they reach that
#' share of the followed days in the period (a period-level proportion of
#' days covered). Every patient gets the same number of rows.
#'
#' \strong{A last period cut short by exit.} When exit falls inside a period,
#' only its followed days are seen. With \code{partial_period =
#' "observed_days"} (the default) the period is classified from those days,
#' so \code{min_share} is a share of the followed days. That answers "was
#' the patient treated while followed?". If the question is about the whole
#' scheduled period and the exit was a loss to follow-up (\code{"missing"}
#' exit type), the days after exit are unknown, not untreated: with
#' \code{partial_period = "unknown_if_ambiguous"}, such a period is
#' \code{treated = 1} if the followed days already meet the threshold,
#' \code{0} if it could not be met even if every unfollowed day were
#' treated, and \code{NA} (unknown, still at risk) otherwise. The threshold
#' is then \code{min_days}, or \code{min_share} times the full period
#' length. Exits of type \code{"not_at_risk"} are unaffected, since there
#' the days after exit are not at risk.
#'
#' A \code{grace} period (a permissible gap) bridges short breaks between
#' episodes of the same patient: episodes separated by at most
#' \code{grace} untreated days are joined, and the days between them count
#' as treated. This is the usual way to allow for late refills when
#' episodes come from dispensing records. The default, 0, joins only
#' overlapping or adjacent episodes.
#'
#' Periods that start after a patient's exit need a decision about what
#' exit means. If follow-up ended by loss or withdrawal, treatment in those
#' periods is unknown: \code{after_exit = "missing"} (the default) leaves
#' \code{treated} as \code{NA} with \code{eligible = TRUE}, so a patient who
#' left early without treatment is "unknown", not "never treated", and is
#' censored in \code{\link{dp_initiation}}. If follow-up ended by death, by
#' the planned end of the study, or by becoming ineligible, the patient was
#' not at risk: \code{after_exit = "not_at_risk"} sets \code{eligible =
#' FALSE}. A column of \code{followup} may give the choice per patient
#' (\code{exit_type}).
#'
#' An episode with a missing start or stop day cannot be placed exactly. By
#' default (\code{missing_dates = "error"}) such episodes stop the function,
#' because dropping them would code the affected periods as untreated. With
#' \code{missing_dates = "unknown"}, the episode is taken to lie somewhere
#' between its known day (or the patient's entry, if the start is missing)
#' and its other known day (or exit, if the stop is missing). Periods in that
#' window that are not treated by a complete episode get \code{treated =
#' NA} and stay at risk, so the patient's status becomes unknown rather than
#' untreated.
#'
#' Days are integers. \code{Date} columns are converted to days; episodes
#' and follow-up must then both be dates or both be numbers.
#'
#' @param episodes Data frame with one row per treatment episode. Patients
#'   with no episode need no row here.
#' @param followup Data frame with one row per patient: id, entry, exit, and
#'   any patient-level columns to carry over (group, baseline covariates).
#' @param id,start,stop Column names (character) in \code{episodes} for the
#'   patient id and the first and last treated day (inclusive).
#' @param entry,exit Column names (character) in \code{followup} for the
#'   first and last day of follow-up (inclusive). The id column must have
#'   the same name in both data frames.
#' @param period Period length in days. Default 7.
#' @param min_days Minimum treated days for a period to count as treated.
#'   Default 1.
#' @param min_share Optional share (0 to 1] of the followed days in a period
#'   that must be treated. Overrides \code{min_days} when given.
#' @param n_periods Optional number of periods. Defaults to enough periods
#'   to cover the longest follow-up.
#' @param after_exit How periods after exit are coded: \code{"missing"}
#'   (default) or \code{"not_at_risk"}. Ignored when \code{exit_type} is
#'   given.
#' @param exit_type Optional column name (character) in \code{followup}
#'   holding \code{"missing"} or \code{"not_at_risk"} per patient, for
#'   cohorts where some exits are losses and others are deaths or planned
#'   ends.
#' @param grace Number of untreated days allowed between two episodes of the
#'   same patient before they count as separate. Default 0.
#' @param missing_dates What to do with episodes whose start or stop is
#'   missing: \code{"error"} (default) or \code{"unknown"}; see Details.
#' @param partial_period How a period cut short by a loss to follow-up is
#'   classified: \code{"observed_days"} (default) or
#'   \code{"unknown_if_ambiguous"}; see Details.
#'
#' @return A data frame with one row per patient and period: the id, any
#'   carried-over \code{followup} columns, \code{period} (1, 2, ...),
#'   \code{period_start} (first day of the period, in the input's class),
#'   \code{days_followed}, \code{days_treated}, \code{treated} (0/1;
#'   \code{NA} after exit), and \code{eligible} (logical; see
#'   \code{after_exit}).
#'
#' @examples
#' fu <- data.frame(pid = 1:3, entry = 0, exit = c(27, 27, 10),
#'                  arm = c("A", "B", "B"))
#' ep <- data.frame(pid = c(1, 1, 2), from = c(3, 15, 0), to = c(9, 16, 27))
#' pp <- dp_from_episodes(ep, fu, id = "pid", start = "from", stop = "to",
#'                        entry = "entry", exit = "exit", period = 7)
#' pp
#' dp <- dp_build(pp, pid, period, treated, group = arm, eligible = eligible)
#' dp$path_strings
#'
#' @export
dp_from_episodes <- function(episodes, followup, id, start, stop,
                             entry, exit, period = 7, min_days = 1,
                             min_share = NULL, n_periods = NULL,
                             after_exit = c("missing", "not_at_risk"),
                             exit_type = NULL, grace = 0,
                             missing_dates = c("error", "unknown"),
                             partial_period = c("observed_days", "unknown_if_ambiguous")) {
  after_exit <- match.arg(after_exit)
  missing_dates <- match.arg(missing_dates)
  partial_period <- match.arg(partial_period)

  episodes <- as.data.frame(episodes)
  followup <- as.data.frame(followup)
  .need <- function(df, cols, what) {
    miss <- setdiff(cols, names(df))
    if (length(miss)) {
      cli::cli_abort("Column(s) {.var {miss}} not found in {.arg {what}}.")
    }
  }
  for (a in list(id, start, stop, entry, exit)) {
    if (!is.character(a) || length(a) != 1L) {
      cli::cli_abort("Column names must be single character strings.")
    }
  }
  .need(episodes, c(id, start, stop), "episodes")
  .need(followup, c(id, entry, exit), "followup")
  if (anyDuplicated(followup[[id]])) {
    cli::cli_abort("{.arg followup} must have one row per {.var {id}}.")
  }
  if (!is.numeric(period) || length(period) != 1L || period < 1 || period != round(period)) {
    cli::cli_abort("{.arg period} must be a whole number of days, at least 1.")
  }
  if (!is.numeric(min_days) || length(min_days) != 1L || min_days < 1) {
    cli::cli_abort("{.arg min_days} must be at least 1.")
  }
  if (!is.numeric(grace) || length(grace) != 1L || is.na(grace) || grace < 0) {
    cli::cli_abort("{.arg grace} must be a single number of days, 0 or more.")
  }
  if (!is.null(min_share) &&
      (!is.numeric(min_share) || length(min_share) != 1L || min_share <= 0 || min_share > 1)) {
    cli::cli_abort("{.arg min_share} must be a single number in (0, 1].")
  }

  is_date <- inherits(followup[[entry]], "Date")
  if (is_date != inherits(followup[[exit]], "Date") ||
      (nrow(episodes) > 0L &&
       (is_date != inherits(episodes[[start]], "Date") ||
        is_date != inherits(episodes[[stop]], "Date")))) {
    cli::cli_abort("Entry, exit, start, and stop must all be dates or all be numbers.")
  }

  ent <- as.numeric(followup[[entry]])
  ext <- as.numeric(followup[[exit]])
  if (anyNA(ent) || anyNA(ext)) cli::cli_abort("Entry and exit must not be missing.")
  if (any(ext < ent)) cli::cli_abort("Exit is before entry for {sum(ext < ent)} patient(s).")

  if (anyNA(episodes[[id]])) cli::cli_abort("Episode ids must not be missing.")
  incomplete <- is.na(episodes[[start]]) | is.na(episodes[[stop]])
  if (any(incomplete) && missing_dates == "error") {
    cli::cli_abort(c(
      "{sum(incomplete)} episode(s) have a missing start or stop.",
      "i" = "Dropping them would code those periods as untreated.",
      "i" = "Fix the dates, or use {.code missing_dates = \"unknown\"} to mark the periods they could cover as unknown."
    ))
  }
  inc <- episodes[incomplete, , drop = FALSE]
  ep <- episodes[!incomplete, , drop = FALSE]
  s0 <- as.numeric(ep[[start]])
  s1 <- as.numeric(ep[[stop]])
  if (any(s1 < s0)) cli::cli_abort("Stop is before start for {sum(s1 < s0)} episode(s).")
  unknown <- setdiff(unique(c(ep[[id]], inc[[id]])), followup[[id]])
  if (length(unknown)) {
    cli::cli_abort("{length(unknown)} episode id(s) have no row in {.arg followup}.")
  }

  max_len <- max(ext - ent + 1)
  K <- if (is.null(n_periods)) ceiling(max_len / period) else as.integer(n_periods)
  if (K < 1L) cli::cli_abort("{.arg n_periods} must be at least 1.")

  # merged episodes per patient
  by_id <- split(data.frame(s0 = s0, s1 = s1), factor(ep[[id]], levels = followup[[id]]))
  merged <- lapply(by_id, function(e) {
    if (nrow(e) == 0L) return(e)
    e <- e[order(e$s0), , drop = FALSE]
    out_s <- e$s0[1L]; out_e <- e$s1[1L]; res <- NULL
    if (nrow(e) > 1L) {
      for (j in 2:nrow(e)) {
        if (e$s0[j] <= out_e + 1 + grace) {
          out_e <- max(out_e, e$s1[j])
        } else {
          res <- rbind(res, c(out_s, out_e)); out_s <- e$s0[j]; out_e <- e$s1[j]
        }
      }
    }
    res <- rbind(res, c(out_s, out_e))
    data.frame(s0 = res[, 1], s1 = res[, 2])
  })

  .overlap <- function(a0, a1, b0, b1) pmax(0, pmin(a1, b1) - pmax(a0, b0) + 1)

  n  <- nrow(followup)
  k  <- rep(seq_len(K), times = n)
  i  <- rep(seq_len(n), each = K)
  p0 <- ent[i] + (k - 1) * period
  p1 <- p0 + period - 1
  followed <- .overlap(p0, p1, ent[i], ext[i])
  treated_days <- numeric(length(k))
  for (r in seq_len(n)) {
    e <- merged[[r]]
    if (is.null(e) || nrow(e) == 0L) next
    rows <- which(i == r)
    lo <- pmax(p0[rows], ent[r]); hi <- pmin(p1[rows], ext[r])
    tot <- numeric(length(rows))
    for (j in seq_len(nrow(e))) tot <- tot + .overlap(lo, hi, e$s0[j], e$s1[j])
    treated_days[rows] <- ifelse(hi >= lo, tot, 0)
  }

  if (!is.null(exit_type)) {
    .need(followup, exit_type, "followup")
    et <- as.character(followup[[exit_type]])
    if (anyNA(et) || !all(et %in% c("missing", "not_at_risk"))) {
      cli::cli_abort("{.var {exit_type}} must hold only {.val missing} or {.val not_at_risk}.")
    }
  } else {
    et <- rep(after_exit, n)
  }
  after <- followed == 0
  eligible <- !(after & et[i] == "not_at_risk")
  treated <- if (is.null(min_share)) {
    as.integer(treated_days >= min_days)
  } else {
    as.integer(followed > 0 & treated_days / pmax(followed, 1) >= min_share)
  }
  n_partial_unknown <- 0L
  if (partial_period == "unknown_if_ambiguous") {
    # periods cut short by a loss: judge against the full scheduled period
    cut <- followed > 0 & followed < period & et[i] == "missing"
    need <- if (is.null(min_share)) min_days else min_share * period
    unfollowed <- period - followed
    met    <- treated_days >= need
    cannot <- treated_days + unfollowed < need
    treated[cut] <- ifelse(met[cut], 1L, ifelse(cannot[cut], 0L, NA_integer_))
    n_partial_unknown <- sum(cut & !met & !cannot)
  }
  n_unknown_periods <- 0L
  if (nrow(inc) > 0L) {
    for (q in seq_len(nrow(inc))) {
      r <- match(inc[[id]][q], followup[[id]])
      lo <- if (is.na(inc[[start]][q])) ent[r] else max(as.numeric(inc[[start]][q]), ent[r])
      hi <- if (is.na(inc[[stop]][q])) ext[r] else min(as.numeric(inc[[stop]][q]), ext[r])
      if (hi < lo) next
      rows <- which(i == r)
      hit <- rows[.overlap(p0[rows], p1[rows], lo, hi) > 0 & followed[rows] > 0 &
                    !is.na(treated[rows]) & treated[rows] == 0L]
      n_unknown_periods <- n_unknown_periods + length(hit)
      treated[hit] <- NA_integer_
    }
    cli::cli_inform(c("i" = "{nrow(inc)} episode(s) with a missing date made {n_unknown_periods} untreated period(s) unknown."))
  }
  treated[after] <- NA_integer_

  out <- followup[i, , drop = FALSE]
  rownames(out) <- NULL
  out$period        <- k
  out$period_start  <- if (is_date) as.Date(p0, origin = "1970-01-01") else p0
  out$days_followed <- followed
  out$days_treated  <- treated_days
  out$treated       <- treated
  out$eligible      <- eligible
  if (n_partial_unknown > 0L) {
    cli::cli_inform(c("i" = "{n_partial_unknown} period(s) cut short by a loss to follow-up could go either way and are coded unknown."))
  }
  out
}
