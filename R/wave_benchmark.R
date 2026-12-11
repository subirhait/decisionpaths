# =========================================================
# Wave-adjusted persistence benchmark (internal)
# =========================================================
#
# Null model: every units x waves 0/1 matrix with the same unit totals
# (each unit's number of assignments) and the same wave totals (the number
# assigned at each wave) is equally likely. This keeps each unit's dosage
# and the common rollout schedule, and asks whether assignments are more
# clustered in time than those two margins imply.
#
# Matrices are drawn by a Markov chain of curveball trades (Strona et al.,
# 2014). Each sweep pairs units at random and performs one trade per pair:
# for the waves where exactly one unit of the pair is assigned, the
# assignments are shuffled while each unit keeps its own count. Every trade
# preserves both margins and leaves the uniform distribution on such
# matrices unchanged.

# Number of switches between adjacent waves, summed over units.
.dp_total_switches <- function(M) {
  if (ncol(M) < 2L) return(0)
  sum(M[, -1L, drop = FALSE] != M[, -ncol(M), drop = FALSE])
}

# One sweep of curveball trades over random disjoint pairs of rows.
.dp_curveball_sweep <- function(M) {
  n  <- nrow(M)
  Tn <- ncol(M)
  if (n < 2L || Tn < 2L) return(M)
  perm <- sample.int(n)
  m    <- n %/% 2L
  ia   <- perm[seq_len(m)]
  ib   <- perm[m + seq_len(m)]
  A    <- M[ia, , drop = FALSE]
  B    <- M[ib, , drop = FALSE]
  D    <- A != B
  a1   <- rowSums(A == 1L & D)

  # random rank of each differing position within its row
  U <- matrix(stats::runif(m * Tn), m, Tn)
  U[!D] <- 2
  key <- (row(U) - 1L) * 3 + U
  rk  <- integer(m * Tn)
  rk[order(key)] <- seq_len(m * Tn)
  rk  <- matrix(rk, m, Tn) - (row(U) - 1L) * Tn

  newA <- D & (rk <= a1)
  A[D] <- as.integer(newA[D])
  B[D] <- as.integer(!newA[D])
  M[ia, ] <- A
  M[ib, ] <- B
  M
}

# Wave-adjusted benchmark for a decision grid (units x scheduled waves).
.dp_wave_benchmark <- function(grid, n_sim = 1000L, burn = 100L) {
  complete <- rowSums(is.na(grid)) == 0L
  Mc <- grid[complete, , drop = FALSE]
  Tn <- ncol(Mc)
  k  <- rowSums(Mc)
  varies <- k > 0 & k < Tn
  Mi <- Mc[varies, , drop = FALSE]

  out <- list(
    persistence_wave = NA_real_,
    persistence_unit = NA_real_,
    observed_switches = NA_real_,
    expected_switches_wave = NA_real_,
    expected_switches_unit = NA_real_,
    sd_null = NA_real_,
    p_value = NA_real_,
    n_units = sum(complete),
    n_informative = sum(varies),
    n_excluded = sum(!complete),
    n_sim = as.integer(n_sim),
    informative = FALSE,
    note = NA_character_
  )

  if (nrow(Mi) < 2L || Tn < 2L) {
    out$note <- "Fewer than two complete units vary over time; the benchmark cannot be computed."
    return(out)
  }

  S_obs <- .dp_total_switches(Mi)
  ki    <- k[varies]
  E_u   <- sum(2 * ki * (Tn - ki) / Tn)

  M <- Mi
  for (b in seq_len(burn)) M <- .dp_curveball_sweep(M)
  S_null <- numeric(n_sim)
  for (r in seq_len(n_sim)) {
    M <- .dp_curveball_sweep(M)
    S_null[r] <- .dp_total_switches(M)
  }

  out$observed_switches      <- S_obs
  out$expected_switches_unit <- E_u
  out$persistence_unit       <- 1 - S_obs / E_u
  out$expected_switches_wave <- mean(S_null)
  out$sd_null                <- stats::sd(S_null)

  n_distinct <- length(unique(S_null))
  if (n_distinct == 1L) {
    out$note <- paste(
      "No variation in the number of switches was detected in the simulated",
      "null draws: the unit and wave totals appear to leave little or no room",
      "to reorder assignments, so persistence beyond the rollout cannot be",
      "assessed. (The draws come from a Markov chain and cannot prove that",
      "no other arrangement exists.)"
    )
    return(out)
  }

  out$informative      <- TRUE
  out$persistence_wave <- 1 - S_obs / mean(S_null)
  out$p_value          <- (1 + sum(S_null <= S_obs)) / (1 + n_sim)
  if (n_distinct < 5L) {
    out$note <- paste(
      "The margins allow very little variation in switching",
      sprintf("(%d distinct values in the null draws);", n_distinct),
      "treat the wave-adjusted estimate with caution."
    )
  }
  out
}
