#' Build a Decision-Path Object from Panel Data
#'
#' Converts a longitudinal (panel) data frame into a \code{decision_path}
#' object, the core data structure used by all other functions in the package.
#' Supports unbalanced panels and optional outcome and group variables.
#'
#' Every unit is placed on a common \emph{schedule} of waves (by default, all
#' time points observed in the data). A scheduled wave is \emph{missing} for a
#' unit when the unit has no row at that time or its decision is \code{NA}.
#' Path strings are aligned to the schedule, with \code{"NA"} marking missing
#' waves and \code{"."} marking waves where the unit was not at risk, so a unit seen at waves 1 and 2 and a unit seen at waves 1 and 4 get
#' different paths (\code{"0-1-NA-NA"} and \code{"0-NA-NA-1"}).
#'
#' The decision column may be numeric (0/1), integer, logical, or
#' character/factor with values \code{"0"} and \code{"1"}. It is stored as
#' integer 0/1.
#'
#' @param data A data frame in long format (one row per unit-wave).
#' @param id Unquoted name of the unit identifier column.
#' @param time Unquoted name of the time/wave column (numeric, integer, or Date).
#'   Each unit may have at most one row per time point.
#' @param decision Unquoted name of the binary decision column: 0/1 numeric,
#'   logical, or character/factor \code{"0"}/\code{"1"}. Missing values are
#'   allowed.
#' @param outcome Optional. Unquoted name of the outcome column.
#' @param group Optional. Unquoted name of a grouping column for equity analysis.
#' @param decision_labels Character vector of length 2 labeling decision values
#'   0 and 1. Default \code{c("0", "1")}.
#' @param eligible Optional. Unquoted name of a logical (or 0/1) column that
#'   is \code{FALSE} when the unit is not at risk of the decision in that
#'   period: before study entry, after exit, death or loss to follow-up, or
#'   while ineligible for the treatment. Such periods are neither observed
#'   nor missing; they are left out of the unit's denominators, never count
#'   toward "never treated", and appear as \code{"."} in path strings.
#'   Scheduled periods with no row are treated as at risk but missing.
#' @param schedule Optional vector of scheduled time points (the audit
#'   window). Defaults to all distinct time values in the data. Every observed
#'   time must be in the schedule.
#'
#' @return An object of class \code{decision_path}, which is a list containing:
#' \describe{
#'   \item{paths}{A tibble with one row per unit-wave (cleaned and sorted).}
#'   \item{path_strings}{A named character vector of schedule-aligned decision
#'     sequences per unit (\code{"NA"} marks a missing wave).}
#'   \item{ids}{Unique unit identifiers.}
#'   \item{times}{Sorted unique observed time points.}
#'   \item{schedule}{Sorted scheduled time points.}
#'   \item{n_units}{Number of units.}
#'   \item{n_waves}{Number of scheduled waves.}
#'   \item{balanced}{Logical: TRUE if every unit has a row at every scheduled
#'     wave.}
#'   \item{complete}{Logical: TRUE if every unit has an observed (non-missing)
#'     decision at every scheduled wave.}
#'   \item{n_missing}{Number of at-risk unit-waves without an observed
#'     decision.}
#'   \item{n_ineligible}{Number of unit-waves marked not at risk.}
#'   \item{eligible_var}{Character or NULL name of the eligibility column.}
#'   \item{has_outcome}{Logical: TRUE if outcome was supplied.}
#'   \item{has_group}{Logical: TRUE if group was supplied.}
#'   \item{id_var}{Character name of the id column.}
#'   \item{time_var}{Character name of the time column.}
#'   \item{decision_var}{Character name of the decision column.}
#'   \item{outcome_var}{Character or NULL name of the outcome column.}
#'   \item{group_var}{Character or NULL name of the group column.}
#'   \item{decision_labels}{Character vector of length 2.}
#' }
#'
#' @examples
#' dat <- data.frame(
#'   id       = c(1, 1, 2, 2),
#'   time     = c(1, 2, 1, 2),
#'   decision = c(0, 1, 1, 0)
#' )
#' dp <- dp_build(dat, id, time, decision)
#' print(dp)
#'
#' @export
dp_build <- function(data,
                     id,
                     time,
                     decision,
                     outcome         = NULL,
                     group           = NULL,
                     eligible        = NULL,
                     decision_labels = c("0", "1"),
                     schedule        = NULL) {

  # ── 1. Capture variable names ──────────────────────────────────────────────
  id_quo       <- rlang::enquo(id)
  time_quo     <- rlang::enquo(time)
  decision_quo <- rlang::enquo(decision)
  outcome_quo  <- rlang::enquo(outcome)
  group_quo    <- rlang::enquo(group)
  elig_quo     <- rlang::enquo(eligible)

  id_var       <- rlang::as_name(id_quo)
  time_var     <- rlang::as_name(time_quo)
  decision_var <- rlang::as_name(decision_quo)

  has_outcome  <- !rlang::quo_is_null(outcome_quo) && !rlang::quo_is_missing(outcome_quo)
  has_group    <- !rlang::quo_is_null(group_quo)   && !rlang::quo_is_missing(group_quo)

  outcome_var  <- if (has_outcome) rlang::as_name(outcome_quo) else NULL
  group_var    <- if (has_group)   rlang::as_name(group_quo)   else NULL
  has_elig     <- !rlang::quo_is_null(elig_quo) && !rlang::quo_is_missing(elig_quo)
  elig_var     <- if (has_elig) rlang::as_name(elig_quo) else NULL

  # ── 2. Validate required columns ───────────────────────────────────────────
  required <- c(id_var, time_var, decision_var)
  missing_cols <- setdiff(required, names(data))
  if (length(missing_cols) > 0) {
    cli::cli_abort("Column(s) not found in data: {.var {missing_cols}}")
  }
  if (has_outcome && !outcome_var %in% names(data)) {
    cli::cli_abort("Outcome column {.var {outcome_var}} not found in data.")
  }
  if (has_elig && !elig_var %in% names(data)) {
    cli::cli_abort("Eligibility column {.var {elig_var}} not found in data.")
  }
  if (has_group && !group_var %in% names(data)) {
    cli::cli_abort("Group column {.var {group_var}} not found in data.")
  }

  # ── 3. Validate and normalize the binary decision ──────────────────────────
  data <- as.data.frame(data)
  data[[decision_var]] <- .dp_as_binary(data[[decision_var]], decision_var)
  if (has_elig) {
    ev <- data[[elig_var]]
    if (is.numeric(ev) && all(ev %in% c(0, 1))) ev <- ev == 1
    if (!is.logical(ev) || anyNA(ev)) {
      cli::cli_abort("{.var {elig_var}} must be logical (or 0/1) without missing values.")
    }
    data[[elig_var]] <- ev
  }


  # ── 3b. Validate id and time ───────────────────────────────────────────────
  if (anyNA(data[[id_var]]) || anyNA(data[[time_var]])) {
    cli::cli_abort(
      "Columns {.var {id_var}} and {.var {time_var}} must not contain missing values."
    )
  }
  if (!is.numeric(data[[time_var]]) && !inherits(data[[time_var]], "Date")) {
    cli::cli_abort("Column {.var {time_var}} must be numeric or a Date.")
  }
  dup <- duplicated(data[, c(id_var, time_var), drop = FALSE])
  if (any(dup)) {
    cli::cli_abort(c(
      "Found {sum(dup)} duplicated {.var {id_var}}-{.var {time_var}} row(s).",
      "i" = "Each unit must have at most one row per time point."
    ))
  }

  # ── 4. Sort panel ──────────────────────────────────────────────────────────
  data <- data[order(data[[id_var]], data[[time_var]]), ]

  # ── 5. Schedule and alignment check ────────────────────────────────────────
  obs_times <- sort(unique(data[[time_var]]))
  if (is.null(schedule)) {
    schedule <- obs_times
  } else {
    if (anyNA(schedule) || anyDuplicated(schedule)) {
      cli::cli_abort("{.arg schedule} must not contain missing or duplicated values.")
    }
    if (inherits(data[[time_var]], "Date") != inherits(schedule, "Date")) {
      cli::cli_abort("{.arg schedule} must have the same type as {.var {time_var}}.")
    }
    schedule <- sort(schedule)
    off <- setdiff(as.numeric(obs_times), as.numeric(schedule))
    if (length(off) > 0L) {
      cli::cli_abort(c(
        "{length(off)} observed time value(s) are not in {.arg schedule}.",
        "i" = "First: {.val {off[1]}}. Add them to the schedule or drop those rows."
      ))
    }
  }

  ids  <- unique(data[[id_var]])
  rows <- match(data[[id_var]], ids)
  cols <- match(as.numeric(data[[time_var]]), as.numeric(schedule))
  present <- matrix(FALSE, length(ids), length(schedule))
  present[cbind(rows, cols)] <- TRUE
  elig <- matrix(TRUE, length(ids), length(schedule))
  if (has_elig) {
    elig[cbind(rows, cols)] <- data[[elig_var]]
    # decisions recorded while not at risk carry no information
    data[[decision_var]][!data[[elig_var]]] <- NA_integer_
  }
  observed <- present
  observed[cbind(rows, cols)] <- !is.na(data[[decision_var]])

  balanced     <- all(present)
  complete     <- all(observed | !elig)
  n_missing    <- sum(!observed & elig)
  n_ineligible <- sum(!elig)
  if (!complete) {
    n_gap_units <- sum(rowSums(!observed & elig) > 0L)
    cli::cli_inform(c(
      "i" = "{n_gap_units} of {length(ids)} unit(s) lack an observed decision at one or more at-risk waves of the {length(schedule)}-wave schedule ({n_missing} unit-wave(s) in total).",
      "i" = "Use {.code gaps = \"break\"} in {.fn dp_describe}, {.fn dp_dri}, or {.fn dp_audit} so that missing waves break runs and transitions."
    ))
  }

  # ── 6. Build paths tibble ──────────────────────────────────────────────────
  keep_cols <- c(id_var, time_var, decision_var, outcome_var, group_var, elig_var)
  keep_cols <- keep_cols[!is.null(keep_cols)]
  paths     <- tibble::as_tibble(data[, keep_cols, drop = FALSE])

  # ── 7. Build schedule-aligned path strings (one per unit) ──────────────────
  grid <- matrix(NA_integer_, length(ids), length(schedule))
  grid[cbind(rows, cols)] <- data[[decision_var]]
  path_strings <- vapply(seq_along(ids), function(i) {
    .dp_path_string(grid[i, ], elig[i, ])
  }, character(1))
  names(path_strings) <- as.character(ids)

  # ── 8. Assemble and return object ──────────────────────────────────────────
  structure(
    list(
      paths           = paths,
      path_strings    = path_strings,
      ids             = ids,
      times           = obs_times,
      schedule        = schedule,
      n_units         = length(ids),
      n_waves         = length(schedule),
      balanced        = balanced,
      complete        = complete,
      n_missing       = n_missing,
      n_ineligible    = n_ineligible,
      eligible_var    = elig_var,
      has_outcome     = has_outcome,
      has_group       = has_group,
      id_var          = id_var,
      time_var        = time_var,
      decision_var    = decision_var,
      outcome_var     = outcome_var,
      group_var       = group_var,
      decision_labels = decision_labels
    ),
    class = "decision_path"
  )
}


#' @export
print.decision_path <- function(x, ...) {
  cli::cli_h2("Decision path object")
  lines <- c(
    sprintf("Units       : %d", x$n_units),
    sprintf("Rows        : %d", nrow(x$paths)),
    sprintf("Schedule    : %d wave(s)", x$n_waves),
    sprintf("Balanced    : %s", if (isTRUE(x$balanced)) "yes" else "no"),
    sprintf("Missing     : %d at-risk unit-wave(s)", if (is.null(x$n_missing)) 0L else x$n_missing),
    if (!is.null(x$eligible_var)) sprintf("Not at risk : %d unit-wave(s) (%s = FALSE)", x$n_ineligible, x$eligible_var),
    sprintf("Prevalence  : %.3f", mean(x$paths[[x$decision_var]], na.rm = TRUE))
  )
  if (x$has_group)   lines <- c(lines, sprintf("Group       : %s", x$group_var))
  if (x$has_outcome) lines <- c(lines, sprintf("Outcome     : %s", x$outcome_var))
  cli::cli_verbatim(lines)
  invisible(x)
}


# Normalize a binary decision vector to integer 0/1 (NA allowed).
.dp_as_binary <- function(v, name = "decision") {
  if (is.logical(v)) return(as.integer(v))
  if (is.factor(v) || is.character(v)) {
    ch  <- trimws(as.character(v))
    bad <- !is.na(ch) & !ch %in% c("0", "1")
    if (any(bad)) {
      cli::cli_abort(c(
        "Column {.var {name}} must be binary (0/1).",
        "x" = "Found value(s): {.val {unique(ch[bad])}}.",
        "i" = "Recode text labels such as \"Yes\"/\"No\" to 1/0 first."
      ))
    }
    return(as.integer(ch))
  }
  if (is.numeric(v)) {
    bad <- !is.na(v) & !v %in% c(0, 1)
    if (any(bad)) {
      cli::cli_abort(c(
        "Column {.var {name}} must be binary (0/1).",
        "x" = "Found value(s): {.val {unique(v[bad])}}."
      ))
    }
    return(as.integer(v))
  }
  cli::cli_abort("Column {.var {name}} must be numeric, logical, or character 0/1.")
}


# Schedule-aligned path string: "NA" = missing, "." = not at risk.
.dp_path_string <- function(g, e = rep(TRUE, length(g))) {
  tok <- ifelse(is.na(g), "NA", as.character(g))
  tok[!e] <- "."
  paste(tok, collapse = "-")
}
