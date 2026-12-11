#' decisionpaths: Audit treatment initiation, persistence, and interruption
#'
#' Describes who receives a treatment, when they start, how persistently
#' they stay on it, and how these patterns differ across patient groups,
#' from person-period data with incomplete follow-up. Start with
#' \code{\link{dp_from_episodes}} (start-stop treatment records) or
#' \code{\link{dp_build}} (person-period data), then
#' \code{\link{dp_audit}} or the individual functions:
#' \code{\link{dp_describe}}, \code{\link{dp_initiation}},
#' \code{\link{dp_discontinuation}}, \code{\link{dp_dri}},
#' \code{\link{dp_entropy}}, and \code{\link{dp_equity}}. For unknown
#' periods, \code{\link{dp_sensitivity}} gives a tipping-point analysis
#' between the bounds and \code{\link{dp_ipw}} weights for missingness
#' that depends on covariates. See \code{vignette("decisionpaths")}.
#'
#' @keywords internal
#' @importFrom rlang .data
"_PACKAGE"
