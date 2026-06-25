# Scaled (compartment-style) simulator. NOT the path the app runs (the app uses
# the agent simulator in sim_agent.R); kept for reference/quick runs via
# run_simulation(mode = "scaled"). Bare kinetic constants here follow the same
# convention as the agent file: empirical calibration unless noted, and
# min(..., 0.85/0.7/0.8) caps are per-step-probability safeguards (rate*dt <= 1).
normalise_percentages <- function(values) {
  values <- pmax(as.numeric(values), 0)
  total <- sum(values)
  if (total <= 0) {
    return(rep(0.25, length(values)))
  }
  values / total
}

strategy_composition <- function(strategy, params) {
  if (strategy == "2s") {
    return(c(sA = 0.5, sB = 0.5, dAB = 0))
  }
  if (strategy == "dCAR") {
    return(c(sA = 0, sB = 0, dAB = 1))
  }
  normalise_percentages(c(params$v2_sA, params$v2_sB, params$v2_dAB)) |>
    stats::setNames(c("sA", "sB", "dAB"))
}

# Scaled-path recognition table: entry [effector type, tumour group] is the
# assumed match strength (0-1) for that CAR meeting that antigen profile. Rows
# sA/sB/dAB, columns A_high/B_high/AB_high/low_or_negative. Diagonal = full match
# (1.0); 0.82 = a single-CAR still binds well on a double-positive cell; 0.05 =
# near-off-target cross-reactivity; the low/negative column uses the
# antigen_negative_penalty (escape cells single-CAR products can't kill). These
# are ASSUMED cross-reactivity values, not measured — empirical calibration.
# (The agent path does not use this table; it computes phi from beta*alpha.)
match_matrix <- function(params) {
  penalty <- params$antigen_negative_penalty
  matrix(
    c(
      1.00, 0.05, 0.82, penalty,
      0.05, 1.00, 0.82, penalty,
      0.92, 0.92, 1.00, penalty
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(
      c("sA", "sB", "dAB"),
      c("A_high", "B_high", "AB_high", "low_or_negative")
    )
  )
}

stochastic_kill_count <- function(n, prob) {
  n <- max(n, 0)
  prob <- max(0, min(prob, 1))
  if (n <= 0 || prob <= 0) return(0)
  # Below 1e7 draws use an exact binomial; above it, a normal approximation
  # (same mean/sd) for speed — 1e7 is a performance threshold, not biological.
  if (n <= 1e7) {
    return(stats::rbinom(1, size = round(n), prob = prob))
  }
  expected <- n * prob
  sd <- sqrt(max(n * prob * (1 - prob), 1))
  max(0, min(n, stats::rnorm(1, expected, sd)))
}

initial_tumour_counts <- function(params, patient_multiplier) {
  fractions <- normalise_percentages(c(
    params$pct_A_high,
    params$pct_B_high,
    params$pct_AB_high,
    params$pct_low_negative
  ))
  stats::setNames(params$initial_tumour * patient_multiplier * fractions, c(
    "A_high", "B_high", "AB_high", "low_or_negative"
  ))
}

initial_cart_counts <- function(strategy, params, patient_multiplier) {
  composition <- strategy_composition(strategy, params)
  params$dose * patient_multiplier * composition
}

resource_fraction <- function(current, capacity) {
  if (capacity <= 0) return(0)
  max(0, min(1, 1 - current / capacity))
}

simulate_one_strategy <- function(strategy, patient_id, params) {
  times <- seq(0, params$horizon_days, by = params$dt_days)
  n_steps <- length(times)
  tumour <- initial_tumour_counts(params, stats::rlnorm(1, 0, 0.35))
  cart <- initial_cart_counts(strategy, params, stats::rlnorm(1, 0, 0.20))
  matches <- match_matrix(params)
  fold <- stats::runif(1, params$expansion_min, params$expansion_max)
  expansion_capacity <- max(sum(cart) * fold, sum(cart) + 1)
  rows <- vector("list", n_steps)
  cumulative_kills <- 0
  cumulative_aicd <- 0

  for (i in seq_along(times)) {
    time <- times[i]
    rows[[i]] <- data.frame(
      time = time,
      strategy = strategy,
      virtual_patient = patient_id,
      tumour_total = sum(tumour),
      tumour_A_high = tumour[["A_high"]],
      tumour_B_high = tumour[["B_high"]],
      tumour_AB_high = tumour[["AB_high"]],
      tumour_low_negative = tumour[["low_or_negative"]],
      cart_total = sum(cart),
      cart_sA = cart[["sA"]],
      cart_sB = cart[["sB"]],
      cart_dAB = cart[["dAB"]],
      kills = cumulative_kills,
      aicd_events = cumulative_aicd,
      clearance_flag = sum(tumour) <= params$clearance_threshold,
      stringsAsFactors = FALSE
    )

    if (i == n_steps) break

    target_availability <- sum(tumour) / (sum(tumour) + sum(cart) + 1)

    if (sum(tumour) > params$clearance_threshold && sum(cart) > 0) {
      pressure <- sum(cart) / (sum(cart) + sum(tumour) + 1)
      killed_by_group <- tumour * 0
      effector_stimulus <- cart * 0

      for (target in names(tumour)) {
        weighted_match <- sum(cart * matches[, target]) / (sum(cart) + 1)
        kill_prob <- params$base_kill_rate *
          params$dt_days *
          pressure *
          (weighted_match ^ params$match_sensitivity)
        kill_prob <- max(0, min(kill_prob, 0.85))
        killed_by_group[[target]] <- stochastic_kill_count(tumour[[target]], kill_prob)
      }

      for (effector in names(cart)) {
        effector_stimulus[[effector]] <- sum(tumour * matches[effector, ]) / (sum(tumour) + 1)
      }

      total_killed <- sum(killed_by_group)
      tumour <- pmax(tumour - killed_by_group, 0)
      cumulative_kills <- cumulative_kills + total_killed

      aicd <- cart * 0
      for (effector in names(cart)) {
        aicd_prob <- params$aicd_rate *
          params$dt_days *
          pressure *
          (effector_stimulus[[effector]] ^ params$match_sensitivity)
        aicd_prob <- max(0, min(aicd_prob, 0.7))
        aicd[[effector]] <- stochastic_kill_count(cart[[effector]], aicd_prob)
      }
      cart <- pmax(cart - aicd, 0)
      cumulative_aicd <- cumulative_aicd + sum(aicd)

      mitosis_gain <- cart * 0
      resource_room <- resource_fraction(sum(cart), expansion_capacity)
      for (effector in names(cart)) {
        mitosis_prob <- params$mitosis_strength *
          params$dt_days *
          6 *
          target_availability *
          resource_room *
          (effector_stimulus[[effector]] ^ params$match_sensitivity)
        mitosis_prob <- max(0, min(mitosis_prob, 0.8))
        mitosis_gain[[effector]] <- cart[[effector]] * mitosis_prob
      }
      cart <- cart + mitosis_gain
    }

    capacity_pressure <- min(1, sum(cart) / (expansion_capacity + 1))
    contraction_pressure <- 0.15 + 0.85 * (1 - target_availability) + 0.6 * capacity_pressure
    cart <- cart * exp(-params$contraction_rate * contraction_pressure * params$dt_days)
  }

  dplyr::bind_rows(rows)
}

run_scaled_simulation <- function(params, progress_callback = NULL) {
  set.seed(params$seed)
  strategies <- if (!is.null(params$strategies)) params$strategies else c("2s", "dCAR", "2v")
  total_runs <- length(strategies) * params$n_patients
  all_runs <- vector("list", length = total_runs)
  index <- 1
  for (patient_id in seq_len(params$n_patients)) {
    for (strategy in strategies) {
      all_runs[[index]] <- simulate_one_strategy(strategy, patient_id, params)
      if (is.function(progress_callback)) {
        progress_callback(
          completed = index,
          total = total_runs,
          patient_id = patient_id,
          strategy = strategy
        )
      }
      index <- index + 1
    }
  }
  dplyr::bind_rows(all_runs)
}

run_simulation <- function(params, mode = c("scaled", "agent"), progress_callback = NULL) {
  mode <- match.arg(mode)
  if (mode == "agent") {
    return(run_agent_simulation(params, progress_callback = progress_callback))
  }
  run_scaled_simulation(params, progress_callback = progress_callback)
}
