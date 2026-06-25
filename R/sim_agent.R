# Cell-cell agent simulator (the path the app uses).
#
# 1 agent = 1 real cell. No `weight` column: population totals are integer
# live-cell counts. Small populations (~3000 tumour, ~150 CAR-T; E:T ~1:20) keep
# the sim fast and the mechanics transparent (a contact kills ONE cell). The
# trade is that a small unweighted population cannot reach the realistic in-vivo
# E:T (~1:6000), so absolute counts are sim-cell counts, not real burdens; the
# strategy RANKING (dCAR > 2v > 2s) is the deliverable, not absolute P_clear.
#
# Convention for the bare numbers in this file:
#  - The kinetic shape coefficients (kill 0.15/0.7/0.6, AICD 0.25, contraction
#    0.1/0.65/0.55/0.35, age/45, lognormal sigmas 0.35/0.20, s-drift 0.003-0.018,
#    mitosis gain 4, kappa & max_contacts_per_effector) are EMPIRICAL CALIBRATION
#    constants for the small-population regime. They have no single literature
#    source; they are tuned so the simulated CAR-T kinetics
#    (rise -> peak -> contraction -> persistence) look realistic. This is not a
#    calibrated clinical predictor (see README).
#  - Bare min(..., 0.85)/0.9 caps are numerical SAFEGUARDS: per-step/contact
#    probabilities must stay <= 1.
#
# Loop structure (see README.md for rendered Mermaid version):
#
#   run_agent_simulation(params)            [driver]
#   |-- for patient_id in 1..n_patients      LOOP 1: virtual patients
#   |     draw shared scalars: tumour mult, dose mult, fold   (common random numbers)
#   |     save RNG state
#   |     |-- for strategy in strategies      LOOP 2: 2s / dCAR / 2v (subset)
#   |     |     restore RNG state  -> same disease, new effector mix
#   |     |     simulate_agent_one_strategy(...)
#   |     |       build targets (round(initial_tumour*mult)) + effectors (round(dose*mult))
#   |     |       expansion_capacity = round(n_eff * fold)  [cell-count ceiling]
#   |     |       |-- for i in 1..n_times        LOOP 3: time steps (seq(0,horizon,dt))
#   |     |       |     record_agent_state()  -> one results row (BEFORE mutating)
#   |     |       |     if last step: break
#   |     |       |     age effectors (if use_age_history)
#   |     |       |     |-- for contact in 1..n_contacts   LOOP 4: random meetings
#   |     |       |     |     n_contacts ~ Poisson(kappa*dt*n_eff*avail)  [capped n_eff*m*dt]
#   |     |       |     |     pick 1 effector + 1 target (uniform; all cells equal)
#   |     |       |     |     phi = recognition(beta*alpha); s drifts up
#   |     |       |     |     TUMOUR FATE:  killed <- runif < toxicity_prob
#   |     |       |     |                    yes -> target alive = FALSE  (-1 cell)
#   |     |       |     |     EFFECTOR FATE (fate_draw = runif):
#   |     |       |     |                    < mitosis_prob           -> DIVIDE (+1 cell)
#   |     |       |     |                    < mitosis_prob + aicd_prob -> DIE (AICD, -1 cell)
#   |     |       |     |                    else                      -> SURVIVE
#   |     |       |     contraction: each live effector dies with prob 1-exp(-rate*pressure*dt)
#   |     |       bind_rows(rows)  -> per-(time, strategy, patient) table
#
# The three outer loops pair the comparison: each patient is run under every
# selected strategy with the SAME tumour/dose/expansion and a rewound RNG stream,
# so the between-strategy contrast is paired (paired-bootstrap CI on Outcomes tab).
sample_by_group <- function(groups, fractions, n) {
  groups <- as.character(groups)
  fractions <- normalise_percentages(fractions)
  sampled <- sample(groups, size = n, replace = TRUE, prob = fractions)
  factor(sampled, levels = groups)
}

sample_beta_value <- function(params, shape1_name, shape2_name) {
  shape1 <- max(as.numeric(params[[shape1_name]]), 0.01)
  shape2 <- max(as.numeric(params[[shape2_name]]), 0.01)
  stats::rbeta(1, shape1, shape2)
}

# One tumour cell: antigen group + Beta-drawn alphaA/alphaB intensity. Born once,
# fixed for life (only `alive` changes, when a contact kills it).
sample_target_agent <- function(group, params) {
  if (group == "A_high") {
    alpha_a <- sample_beta_value(params, "dist_A_high_alphaA_shape1", "dist_A_high_alphaA_shape2")
    alpha_b <- sample_beta_value(params, "dist_A_high_alphaB_shape1", "dist_A_high_alphaB_shape2")
  } else if (group == "B_high") {
    alpha_a <- sample_beta_value(params, "dist_B_high_alphaA_shape1", "dist_B_high_alphaA_shape2")
    alpha_b <- sample_beta_value(params, "dist_B_high_alphaB_shape1", "dist_B_high_alphaB_shape2")
  } else if (group == "AB_high") {
    alpha_a <- sample_beta_value(params, "dist_AB_high_alphaA_shape1", "dist_AB_high_alphaA_shape2")
    alpha_b <- sample_beta_value(params, "dist_AB_high_alphaB_shape1", "dist_AB_high_alphaB_shape2")
  } else {
    alpha_a <- sample_beta_value(params, "dist_low_negative_alphaA_shape1", "dist_low_negative_alphaA_shape2")
    alpha_b <- sample_beta_value(params, "dist_low_negative_alphaB_shape1", "dist_low_negative_alphaB_shape2")
  }

  data.frame(
    group = group,
    alphaA = alpha_a,
    alphaB = alpha_b,
    alive = TRUE,
    stringsAsFactors = FALSE
  )
}

# One CAR-T effector cell: type (sA/sB/dAB) + Beta-drawn betaA/betaB receptor
# expression + differentiation s + clone_id. beta is fixed for life (inherited by
# daughters); s drifts up on engagement.
sample_effector_agent <- function(type, clone_id, params) {
  if (type == "sA") {
    beta_a <- sample_beta_value(params, "dist_sA_betaA_shape1", "dist_sA_betaA_shape2")
    beta_b <- 0
  } else if (type == "sB") {
    beta_a <- 0
    beta_b <- sample_beta_value(params, "dist_sB_betaB_shape1", "dist_sB_betaB_shape2")
  } else {
    beta_a <- sample_beta_value(params, "dist_dAB_betaA_shape1", "dist_dAB_betaA_shape2")
    beta_b <- sample_beta_value(params, "dist_dAB_betaB_shape1", "dist_dAB_betaB_shape2")
  }

  data.frame(
    type = type,
    betaA = beta_a,
    betaB = beta_b,
    s = sample_beta_value(params, "dist_s_shape1", "dist_s_shape2"),
    clone_id = clone_id,
    alive = TRUE,
    age_days = 0,
    generation = 0,
    contacts = 0,
    last_division_time = -1,
    stringsAsFactors = FALSE
  )
}

# Build the tumour population: round(initial_tumour * patient_multiplier) cells,
# split across the four antigen groups by patient %, each with Beta-drawn alpha.
make_target_agents <- function(params, patient_multiplier) {
  groups <- c("A_high", "B_high", "AB_high", "low_or_negative")
  fractions <- normalise_percentages(c(
    params$pct_A_high,
    params$pct_B_high,
    params$pct_AB_high,
    params$pct_low_negative
  ))
  n_agents <- max(1, round(params$initial_tumour * patient_multiplier))
  sampled_groups <- sample_by_group(groups, fractions, n_agents)
  agents <- lapply(seq_len(n_agents), function(i) {
    sample_target_agent(as.character(sampled_groups[i]), params)
  })
  dplyr::bind_rows(agents)
}

# Build the CAR-T effector population for one strategy: round(dose *
# patient_multiplier) cells typed sA/sB/dAB per strategy_composition().
make_effector_agents <- function(strategy, params, patient_multiplier) {
  types <- c("sA", "sB", "dAB")
  composition <- strategy_composition(strategy, params)
  n_agents <- max(1, round(params$dose * patient_multiplier))
  sampled_types <- sample_by_group(types, composition, n_agents)
  agents <- lapply(seq_len(n_agents), function(i) {
    sample_effector_agent(as.character(sampled_types[i]), clone_id = i, params)
  })
  dplyr::bind_rows(agents)
}

# Recognition strength phi for one effector<->target pair: OR-logic combination of
# the A and B channels (g(u) = u^match_sensitivity). Inlined in the contact loop
# for speed; this standalone version is kept for clarity/testing.
agent_phi <- function(effector, target, params) {
  u_a <- effector$betaA * target$alphaA
  u_b <- effector$betaB * target$alphaB
  g_a <- u_a ^ params$match_sensitivity
  g_b <- u_b ^ params$match_sensitivity
  1 - (1 - g_a) * (1 - g_b)
}

# Pick one live cell uniformly (all cells are equal — no mass weighting).
sample_agent_index <- function(indices) {
  if (length(indices) == 1) {
    return(indices[[1]])
  }
  sample(indices, 1)
}

agent_target_group_counts <- function(targets) {
  groups <- c("A_high", "B_high", "AB_high", "low_or_negative")
  live <- targets[targets$alive, , drop = FALSE]
  counts <- stats::setNames(rep(0L, length(groups)), groups)
  if (nrow(live) > 0) {
    grouped <- table(live$group)
    counts[names(grouped)] <- as.integer(grouped)
  }
  counts
}

agent_effector_type_counts <- function(effectors) {
  types <- c("sA", "sB", "dAB")
  live <- effectors[effectors$alive, , drop = FALSE]
  counts <- stats::setNames(rep(0L, length(types)), types)
  if (nrow(live) > 0) {
    grouped <- table(live$type)
    counts[names(grouped)] <- as.integer(grouped)
  }
  counts
}

clone_diversity <- function(effectors) {
  live <- effectors[effectors$alive, , drop = FALSE]
  if (nrow(live) == 0L) return(c(H = 0, D = 0))
  p <- as.numeric(table(live$clone_id)) / nrow(live)
  p <- p[p > 0]
  c(H = -sum(p * log(p)), D = 1 - sum(p^2))
}

cross_phenotype_counts <- function(targets, threshold) {
  groups <- c("ApBp", "ApBm", "AmBp", "AmBm")
  counts <- stats::setNames(rep(0L, length(groups)), groups)
  live <- targets[targets$alive, , drop = FALSE]
  if (nrow(live) == 0L) return(counts)
  A_pos <- live$alphaA > threshold
  B_pos <- live$alphaB > threshold
  counts[["ApBp"]] <- sum(A_pos & B_pos)
  counts[["ApBm"]] <- sum(A_pos & !B_pos)
  counts[["AmBp"]] <- sum(!A_pos & B_pos)
  counts[["AmBm"]] <- sum(!A_pos & !B_pos)
  counts
}

# Snapshot the current agent populations into one results-row: live tumour cells
# by group, live CAR-T cells by type, mean differentiation, clone diversity,
# residual cross-phenotype, and cumulative kill/AICD cell counts. One row / step.
record_agent_state <- function(time, strategy, patient_id, targets, effectors,
                                kills, aicd_events, threshold, antigen_threshold = 0.1) {
  tumour <- agent_target_group_counts(targets)
  cart <- agent_effector_type_counts(effectors)
  live_eff <- effectors$alive
  mean_ds <- if (any(live_eff)) {
    mean(effectors$s[live_eff])
  } else {
    NA_real_
  }
  div <- clone_diversity(effectors)
  cross <- cross_phenotype_counts(targets, antigen_threshold)
  data.frame(
    time = time,
    strategy = strategy,
    virtual_patient = patient_id,
    tumour_total = sum(tumour),
    tumour_A_high = tumour[["A_high"]],
    tumour_B_high = tumour[["B_high"]],
    tumour_AB_high = tumour[["AB_high"]],
    tumour_low_negative = tumour[["low_or_negative"]],
    tumour_ApBp = cross[["ApBp"]],
    tumour_ApBm = cross[["ApBm"]],
    tumour_AmBp = cross[["AmBp"]],
    tumour_AmBm = cross[["AmBm"]],
    cart_total = sum(cart),
    cart_sA = cart[["sA"]],
    cart_sB = cart[["sB"]],
    cart_dAB = cart[["dAB"]],
    mean_ds = mean_ds,
    clone_h = div[["H"]],
    clone_d = div[["D"]],
    kills = kills,
    aicd_events = aicd_events,
    clearance_flag = sum(tumour) <= threshold,
    stringsAsFactors = FALSE
  )
}

# True mitosis: the parent is retained and one daughter cell is added (a 2x
# lineage expansion). The daughter inherits the parent's clone_id and betaA/betaB
# (clonal), bumps s, and (in age mode) resets age/contacts/generation. Division is
# refused at the expansion_capacity ceiling (cell-count bound, replaces the old
# fixed agent cap). No fractional weighting — a daughter is one full cell.
split_agent_if_needed <- function(effectors, row_index, time, use_age_history = TRUE, capacity = Inf) {
  if (nrow(effectors) >= capacity || !isTRUE(effectors$alive[row_index])) {
    return(effectors)
  }
  daughter <- effectors[row_index, , drop = FALSE]
  daughter$clone_id <- effectors$clone_id[row_index]
  daughter$s <- min(1, daughter$s + stats::runif(1, 0.01, 0.04))
  if (isTRUE(use_age_history)) {
    daughter$age_days <- 0
    daughter$generation <- effectors$generation[row_index] + 1
    daughter$contacts <- 0
    daughter$last_division_time <- time
    effectors$last_division_time[row_index] <- time
  }
  dplyr::bind_rows(effectors, daughter)
}

# Simulate ONE strategy for ONE virtual patient over the full time horizon.
# Steps through time; at each step runs a Poisson batch of one-on-one contacts
# where kill / division / AICD are decided, then a stochastic end-of-step
# contraction death. Returns a data.frame of per-step snapshots (integer counts).
simulate_agent_one_strategy <- function(strategy, patient_id, params,
                                         patient_multiplier_tumour = NULL,
                                         patient_multiplier_cart = NULL,
                                         patient_fold = NULL,
                                         progress_callback = NULL,
                                         progress_base = 0,
                                         progress_total = 1) {
  # Common-random-numbers support: when run_agent_simulation passes the shared
  # patient-level scalars, the same virtual patient (tumour count, dose count,
  # expansion fold) is reused across 2s/dCAR/2v so the between-strategy contrast
  # is paired. When called standalone, the scalars are drawn here.
  times <- seq(0, params$horizon_days, by = params$dt_days)
  mult_tumour <- if (is.null(patient_multiplier_tumour)) stats::rlnorm(1, 0, 0.35) else patient_multiplier_tumour
  mult_cart <- if (is.null(patient_multiplier_cart)) stats::rlnorm(1, 0, 0.20) else patient_multiplier_cart
  fold <- if (is.null(patient_fold)) stats::runif(1, params$expansion_min, params$expansion_max) else patient_fold
  antigen_threshold <- if (is.null(params$antigen_positive_threshold)) 0.1 else params$antigen_positive_threshold
  targets <- make_target_agents(params, mult_tumour)
  effectors <- make_effector_agents(strategy, params, mult_cart)
  n_eff_founders <- nrow(effectors)
  expansion_capacity <- max(round(n_eff_founders * fold), n_eff_founders + 1)
  rows <- vector("list", length(times))
  cumulative_kills <- 0L
  cumulative_aicd <- 0L

  # ---- Time-step loop: one snapshot per step, then advance dynamics by dt. ----
  for (i in seq_along(times)) {
    time <- times[i]
    if (is.function(progress_callback)) {
      step_fraction <- if (length(times) <= 1L) 1 else (i - 1) / (length(times) - 1)
      progress_callback(
        completed = progress_base + step_fraction,
        total = progress_total,
        patient_id = patient_id,
        strategy = strategy,
        time = time,
        horizon = max(times)
      )
    }
    # Record the current state BEFORE mutating it (so t=0 is the initial state).
    rows[[i]] <- record_agent_state(
      time, strategy, patient_id, targets, effectors,
      cumulative_kills, cumulative_aicd, params$clearance_threshold, antigen_threshold
    )
    if (i == length(times)) break

    if (isTRUE(params$use_age_history)) {
      live_eff_for_age <- which(effectors$alive)
      if (length(live_eff_for_age) > 0) {
        effectors$age_days[live_eff_for_age] <- effectors$age_days[live_eff_for_age] + params$dt_days
      }
    }

    live_tgt_idx <- which(targets$alive)
    live_eff_idx <- which(effectors$alive)
    if (length(live_tgt_idx) > 0 && length(live_eff_idx) > 0) {
      n_eff_live <- length(live_eff_idx)
      n_tgt_live <- length(live_tgt_idx)
      # Per-step contact budget: mass-action / frequency-dependent encounter
      # process, drawn Poisson, capped by a per-effector serial-kill ceiling.
      # Each live effector attempts kappa contacts/day; the fraction that are
      # tumour encounters is the target availability (count fraction
      # n_tgt/(n_eff+n_tgt)), so the rate falls to zero as tumour is cleared.
      # mean_contacts = kappa*dt*n_eff*avail is dt-invariant (scales with dt) and
      # stochastic in event count. Cap = n_eff*m*dt (m = max_contacts_per_effector,
      # a per-cell serial-kill ceiling; also bounds runtime). Empirical calibration.
      kappa <- if (is.null(params$kappa)) 5 else params$kappa
      m <- if (is.null(params$max_contacts_per_effector)) 10 else params$max_contacts_per_effector
      target_availability_step <- n_tgt_live / (n_eff_live + n_tgt_live + 1)
      mean_contacts <- kappa * params$dt_days * n_eff_live * target_availability_step
      per_effector_cap <- n_eff_live * m * params$dt_days
      n_contacts <- min(stats::rpois(1, mean_contacts), per_effector_cap)
      ms <- params$match_sensitivity
      # Contact loop: each iteration is one uniform effector<->target meeting;
      # kill, division and AICD fates are all resolved here (stochastic draws).
      # live_eff_idx / live_tgt_idx and n_eff_live / n_tgt_live are maintained
      # incrementally (daughters append at the new max, deaths filter in place).
      for (contact_id in seq_len(n_contacts)) {
        if (length(live_tgt_idx) == 0L || length(live_eff_idx) == 0L) break

        # Pick one live effector and one live target (uniform; all cells equal).
        e_i <- sample_agent_index(live_eff_idx)
        t_i <- sample_agent_index(live_tgt_idx)
        # Recognition strength phi: OR-logic combination of the A and B channels,
        # each raised to match_sensitivity (g(u) = u^ms).
        u_a <- effectors$betaA[e_i] * targets$alphaA[t_i]
        u_b <- effectors$betaB[e_i] * targets$alphaB[t_i]
        phi <- 1 - (1 - u_a^ms) * (1 - u_b^ms)
        if (isTRUE(params$use_age_history)) {
          effectors$contacts[e_i] <- effectors$contacts[e_i] + 1
        }
        # Engagement pushes the effector toward more differentiated (higher s).
        # 0.003-0.018 is the empirical per-engagement s-increment (calibration).
        effectors$s[e_i] <- min(1, effectors$s[e_i] + phi * stats::runif(1, 0.003, 0.018) * (1 + effectors$s[e_i]))
        denom <- n_eff_live + n_tgt_live + 1
        pressure <- n_eff_live / denom
        target_availability <- n_tgt_live / denom
        # Per-contact kill probability: 0.15 tonic floor + pressure, times phi,
        # times (0.7 + 0.6*s) so more differentiated cells kill harder. 0.15/0.7/0.6
        # are empirical shape coefficients (see header); 0.85 caps the per-step prob.
        toxicity_prob <- max(0, min(params$base_kill_rate * (0.15 + pressure) * phi * (0.7 + 0.6 * effectors$s[e_i]), 0.85))

        # ---- Tumour cell fate: killed or survives this contact (one cell). ----
        killed <- stats::runif(1) < toxicity_prob
        if (killed) {
          targets$alive[t_i] <- FALSE                  # tumour cell dies
          cumulative_kills <- cumulative_kills + 1L
          live_tgt_idx <- live_tgt_idx[live_tgt_idx != t_i]
          n_tgt_live <- n_tgt_live - 1L
        }

        resource_room <- resource_fraction(n_eff_live, expansion_capacity)
        division_readiness <- if (isTRUE(params$use_age_history)) {
          min(1, max(0, (time - effectors$last_division_time[e_i]) / max(1, params$dt_days)))
        } else {
          1
        }
        # Division probability: needs antigen, free capacity, low s (stem-like) and recognition.
        # The leading 4 is an empirical gain so mitosis can compete with kill/AICD.
        mitosis_prob <- max(0, min(params$mitosis_strength * 4 * target_availability * resource_room * division_readiness * (1 - effectors$s[e_i]) * phi, 0.85))
        # AICD splits by target outcome: q_K after a kill (full activation) and
        # q_M after a miss (half intensity), sharing the q_apo(s) shape (0.25+s).
        # The kill is already drawn above, so the branch is known here. 0.15/0.25 empirical.
        aicd_shape <- params$aicd_rate * 0.15 * (0.25 + effectors$s[e_i]) * phi
        aicd_prob <- if (killed) {
          max(0, min(aicd_shape, 0.85))
        } else {
          max(0, min(0.5 * aicd_shape, 0.85))
        }
        # Safeguard: keep the combined mitosis+AICD probability <= 0.9 per contact
        # by rescaling both proportionally (leaves at least 10% to survive untouched).
        if (mitosis_prob + aicd_prob > 0.9) {
          scale <- 0.9 / (mitosis_prob + aicd_prob)
          mitosis_prob <- mitosis_prob * scale
          aicd_prob <- aicd_prob * scale
        }

        # ---- Effector fate: divide / die (AICD) / survive this contact. ----
        fate_draw <- stats::runif(1)
        if (fate_draw < mitosis_prob) {
          # Division: add one daughter cell (parent retained, +1 cell).
          n_before <- nrow(effectors)
          effectors <- split_agent_if_needed(effectors, e_i, time,
                                             use_age_history = isTRUE(params$use_age_history),
                                             capacity = expansion_capacity)
          if (nrow(effectors) > n_before) {
            daughter_idx <- nrow(effectors)
            live_eff_idx <- c(live_eff_idx, daughter_idx)
            n_eff_live <- n_eff_live + 1L
          }
        } else if (fate_draw < mitosis_prob + aicd_prob) {
          # AICD: the effector dies (exhaustion, -1 cell).
          cumulative_aicd <- cumulative_aicd + 1L
          effectors$alive[e_i] <- FALSE
          live_eff_idx <- live_eff_idx[live_eff_idx != e_i]
          n_eff_live <- n_eff_live - 1L
        }
      }
    }

    # ---- End-of-step contraction: each live effector dies with probability ----
    # ---- 1 - exp(-rate * pressure * dt), driven by target scarcity, capacity, age. ----
    # (v1 applied exponential weight decay; with discrete cells the equivalent is
    # a per-cell Bernoulli death with the same pressure shape — stochastic loss.)
    live_effectors <- which(effectors$alive)
    if (length(live_effectors) > 0) {
      live_targets <- which(targets$alive)
      n_tgt <- length(live_targets)
      n_eff <- length(live_effectors)
      target_availability <- n_tgt / (n_tgt + n_eff + 1)
      capacity_pressure <- min(1, n_eff / (expansion_capacity + 1))
      age_pressure <- if (isTRUE(params$use_age_history)) {
        # /45: empirical lifespan scale — age pressure saturates around 45 days.
        pmin(effectors$age_days[live_effectors] / 45, 1)
      } else {
        rep(0, n_eff)
      }
      # Contraction pressure = tonic floor (0.1) + target-scarcity (0.65)
      # + crowding/capacity (0.55) + age (0.35). All empirical.
      contraction_pressure <- 0.1 + 0.65 * (1 - target_availability) + 0.55 * capacity_pressure + 0.35 * age_pressure
      p_die <- 1 - exp(-params$contraction_rate * contraction_pressure * params$dt_days)
      dies <- stats::runif(n_eff) < p_die
      effectors$alive[live_effectors[dies]] <- FALSE
    }
  }

  dplyr::bind_rows(rows)
}

# Top-level driver of the cell-cell simulator (the path the app uses). Three
# nested loops: patients -> strategies -> time (the time loop lives in
# simulate_agent_one_strategy). Returns one row per (time, strategy, patient).
run_agent_simulation <- function(params, progress_callback = NULL) {
  set.seed(params$seed)
  strategies <- if (!is.null(params$strategies)) params$strategies else c("2s", "dCAR", "2v")
  total_runs <- length(strategies) * params$n_patients
  all_runs <- vector("list", length = total_runs)
  index <- 1
  for (patient_id in seq_len(params$n_patients)) {
    # Common random numbers: the patient-level scalars are drawn ONCE per patient
    # and reused for all three strategies, so each virtual patient is simulated
    # under 2s, dCAR and 2v with the same tumour count, dose count and expansion
    # fold. This makes the between-strategy contrast Delta P_clear a paired
    # quantity (shared patient variability cancels) and validates the
    # paired-bootstrap CI.
    # Inter-patient scatter (lognormal multipliers, empirical sigmas): tumour
    # count varies more (sd 0.35) than infused dose (sd 0.20) across patients.
    patient_multiplier_tumour <- stats::rlnorm(1, 0, 0.35)
    patient_multiplier_cart <- stats::rlnorm(1, 0, 0.20)
    patient_fold <- stats::runif(1, params$expansion_min, params$expansion_max)
    # Capture the RNG stream after the shared draws. Restoring it before each
    # strategy makes the per-cell sampling start from the same point, so the
    # tumour (identical multiplier + identical stream) is the same disease across
    # strategies, and the strategy-dependent effector draws are as correlated as
    # their differing compositions allow.
    seed_state <- .Random.seed
    for (strategy in strategies) {
      assign(".Random.seed", seed_state, envir = .GlobalEnv)
      all_runs[[index]] <- simulate_agent_one_strategy(
        strategy, patient_id, params,
        patient_multiplier_tumour = patient_multiplier_tumour,
        patient_multiplier_cart = patient_multiplier_cart,
        patient_fold = patient_fold,
        progress_callback = progress_callback,
        progress_base = index - 1,
        progress_total = total_runs
      )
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
