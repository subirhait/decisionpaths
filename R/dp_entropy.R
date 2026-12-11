#' Compute Decision Path Entropy
#'
#' Computes Shannon entropy (H) of the distribution of whole decision paths
#' across units (Shannon, 1948). Entropy is measured in bits.
#'
#' The plug-in estimate is biased downward when the number of units is small
#' relative to the number of possible paths (\eqn{2^T} for \eqn{T} waves).
#' The Miller-Madow correction, \eqn{H + (K - 1) / (2 N \ln 2)} with
#' \eqn{K} observed distinct paths and \eqn{N} units, is reported alongside
#' it. Paths are aligned to the schedule, with \code{NA} marking missing
#' waves, so units with different missing-wave patterns count as different
#' paths.
#'
#' @param x A \code{decision_path} object from \code{\link{dp_build}}.
#' @param by Optional character string naming a group variable for stratified
#'   entropy. Defaults to \code{x$group_var}.
#' @param mutual_info Logical. Compute mutual information between path and
#'   group? Default \code{FALSE}. The plug-in estimate is biased upward when
#'   there are many distinct paths per unit, so treat small values with care.
#'
#' @return An object of class \code{dp_entropy}, a named list with:
#' \describe{
#'   \item{entropy}{Plug-in Shannon entropy H in bits.}
#'   \item{entropy_mm}{Miller-Madow bias-corrected entropy in bits.}
#'   \item{normalized_entropy}{H divided by log2(number of unique paths): an
#'     evenness index (1 = observed paths equally common), not entropy
#'     relative to all possible paths.}
#'   \item{n_units}{Number of units.}
#'   \item{path_frequencies}{Tibble of path strings, counts, and proportions.}
#'   \item{n_unique_paths}{Number of unique decision paths observed.}
#'   \item{by_group}{By-group entropy tibble (NULL if no group variable).}
#'   \item{mutual_info}{Mutual information in bits (NULL if not requested).}
#'   \item{group_var}{Group variable name used.}
#' }
#'
#' @references
#' Miller, G. A. (1955). Note on the bias of information estimates. In
#' H. Quastler (Ed.), \emph{Information theory in psychology: Problems and
#' methods} (pp. 95--100). Free Press.
#'
#' Shannon, C. E. (1948). A mathematical theory of communication.
#' \emph{Bell System Technical Journal}, 27(3), 379--423.
#' \doi{10.1002/j.1538-7305.1948.tb01338.x}
#'
#' @examples
#' dat <- data.frame(
#'   id       = c(1, 1, 2, 2),
#'   time     = c(1, 2, 1, 2),
#'   decision = c(0, 1, 1, 0)
#' )
#' dp  <- dp_build(dat, id, time, decision)
#' ent <- dp_entropy(dp)
#' print(ent)
#'
#' @export
dp_entropy <- function(x, by = NULL, mutual_info = FALSE) {

  if (!inherits(x, "decision_path")) {
    cli::cli_abort(
      "{.arg x} must be a {.cls decision_path} object from {.fn dp_build}."
    )
  }

  path_strings <- as.character(x$path_strings)
  grp_var      <- if (!is.null(by)) by else x$group_var

  # ── Overall entropy ───────────────────────────────────────────────────────
  sh       <- .dp_shannon(path_strings)
  H        <- as.numeric(sh[["H"]])
  H_mm     <- as.numeric(sh[["H_mm"]])
  n_unique <- as.integer(sh[["k"]])

  # Always a plain numeric double — never integer, never NA silently
  H_norm <- if (n_unique <= 1L) 0.0 else H / log2(as.numeric(n_unique))

  # ── Path frequency table ──────────────────────────────────────────────────
  freq_raw <- as.data.frame(
    table(path_string = path_strings),
    stringsAsFactors = FALSE
  )
  names(freq_raw)[names(freq_raw) == "Freq"] <- "count"
  freq_raw$proportion <- freq_raw$count / sum(freq_raw$count)
  freq_raw <- freq_raw[order(-freq_raw$count), ]
  path_frequencies <- tibble::as_tibble(freq_raw)

  # ── By-group entropy ──────────────────────────────────────────────────────
  by_group <- NULL
  mi       <- NULL

  if (!is.null(grp_var) && grp_var %in% names(x$paths)) {
    id_var  <- x$id_var
    paths   <- x$paths

    uid_vec <- names(x$path_strings)
    path_df <- data.frame(
      uid      = as.character(uid_vec),
      path_str = path_strings,
      stringsAsFactors = FALSE
    )
    names(path_df)[names(path_df) == "uid"] <- id_var

    ids_all             <- unique(paths[[id_var]])
    group_map           <- data.frame(ids_all, .dp_unit_group(x, grp_var),
                                      stringsAsFactors = FALSE)
    names(group_map)    <- c(id_var, grp_var)
    group_map[[id_var]] <- as.character(group_map[[id_var]])
    path_df             <- merge(path_df, group_map, by = id_var, all.x = TRUE)

    grp_vals <- unique(path_df[[grp_var]][!is.na(path_df[[grp_var]])])
    by_group <- do.call(rbind, lapply(grp_vals, function(g) {
      sub <- path_df[!is.na(path_df[[grp_var]]) &
                       path_df[[grp_var]] == g, ]
      sh_g <- .dp_shannon(sub$path_str)
      H_g  <- as.numeric(sh_g[["H"]])
      n_g  <- as.integer(sh_g[["k"]])
      data.frame(
        group              = g,
        n                  = nrow(sub),
        entropy            = H_g,
        entropy_mm         = as.numeric(sh_g[["H_mm"]]),
        n_unique_paths     = n_g,
        normalized_entropy = if (n_g <= 1L) 0.0
        else H_g / log2(as.numeric(n_g)),
        stringsAsFactors   = FALSE
      )
    }))
    names(by_group)[names(by_group) == "group"] <- grp_var
    by_group <- tibble::as_tibble(by_group)

    if (isTRUE(mutual_info)) {
      joint   <- table(path_df$path_str, path_df[[grp_var]])
      p_joint <- joint / sum(joint)
      p_path  <- rowSums(p_joint)
      p_grp   <- colSums(p_joint)
      mi_val  <- 0.0
      for (i in seq_len(nrow(p_joint))) {
        for (j in seq_len(ncol(p_joint))) {
          pij <- p_joint[i, j]
          if (pij > 0) {
            mi_val <- mi_val + pij * log2(pij / (p_path[i] * p_grp[j]))
          }
        }
      }
      mi <- unname(mi_val)
    }
  }

  structure(
    list(
      entropy            = H,
      entropy_mm         = H_mm,
      normalized_entropy = H_norm,
      n_units            = length(path_strings),
      complete           = if (is.null(x$complete)) x$balanced else x$complete,
      path_frequencies   = path_frequencies,
      n_unique_paths     = n_unique,
      by_group           = by_group,
      mutual_info        = mi,
      group_var          = grp_var
    ),
    class = c("dp_entropy", "list")
  )
}


#' @export
print.dp_entropy <- function(x, ...) {
  cli::cli_h2("Decision Path Entropy")
  cli::cli_text("Shannon entropy H   : {round(x$entropy,            3)} bits")
  cli::cli_text("Miller-Madow H      : {round(x$entropy_mm,         3)} bits")
  cli::cli_text("Normalized entropy  : {round(x$normalized_entropy, 3)}")
  cli::cli_text("Unique paths        : {x$n_unique_paths} of {x$n_units} units")
  if (isFALSE(x$complete)) {
    cli::cli_alert_info("Missing waves: paths with different missing-wave patterns count as different paths.")
  }
  if (!is.null(x$mutual_info)) {
    cli::cli_text(
      "Mutual information  : {round(x$mutual_info, 3)} bits"
    )
  }
  cli::cli_h3("Top 5 paths:")
  print(utils::head(x$path_frequencies, 5L))
  if (!is.null(x$by_group)) {
    cli::cli_h3("Entropy by group ({x$group_var}):")
    print(x$by_group, n = Inf)
  }
  invisible(x)
}

#' @export
summary.dp_entropy <- function(object, ...) print(object, ...)
