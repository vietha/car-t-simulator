default_data_paths <- function() {
  root <- normalizePath(file.path("..", "misg2026-car-t", "supplementary", "data"), mustWork = FALSE)
  list(
    expansion = file.path(root, "expansion_kinetics", "Mueller2018_kinetic_parameters.csv"),
    product_fitness = file.path(root, "product_fitness", "Locke2020_product_fitness.csv"),
    tumour_burden = file.path(root, "tumour_burden", "Park2018_marrow_blasts.csv"),
    efficacy = file.path(root, "single_antigen_efficacy", "efficacy_single_antigen.csv"),
    antigen_density = file.path(root, "antigen_expression", "Majzner2020_cd19_density.csv")
  )
}

safe_read_csv <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

distribution_default_parameters <- function(preset = "default") {
  values <- c(
    dist_A_high_alphaA_shape1 = 8,
    dist_A_high_alphaA_shape2 = 2,
    dist_A_high_alphaB_shape1 = 1.5,
    dist_A_high_alphaB_shape2 = 10,
    dist_B_high_alphaA_shape1 = 1.5,
    dist_B_high_alphaA_shape2 = 10,
    dist_B_high_alphaB_shape1 = 8,
    dist_B_high_alphaB_shape2 = 2,
    dist_AB_high_alphaA_shape1 = 7,
    dist_AB_high_alphaA_shape2 = 2,
    dist_AB_high_alphaB_shape1 = 7,
    dist_AB_high_alphaB_shape2 = 2,
    dist_low_negative_alphaA_shape1 = 1.2,
    dist_low_negative_alphaA_shape2 = 12,
    dist_low_negative_alphaB_shape1 = 1.2,
    dist_low_negative_alphaB_shape2 = 12,
    dist_sA_betaA_shape1 = 8,
    dist_sA_betaA_shape2 = 2,
    dist_sB_betaB_shape1 = 8,
    dist_sB_betaB_shape2 = 2,
    dist_dAB_betaA_shape1 = 7,
    dist_dAB_betaA_shape2 = 3,
    dist_dAB_betaB_shape1 = 7,
    dist_dAB_betaB_shape2 = 3,
    dist_s_shape1 = 2,
    dist_s_shape2 = 4
  )

  if (preset == "sharp") {
    values[c(
      "dist_A_high_alphaA_shape1", "dist_B_high_alphaB_shape1",
      "dist_AB_high_alphaA_shape1", "dist_AB_high_alphaB_shape1",
      "dist_sA_betaA_shape1", "dist_sB_betaB_shape1",
      "dist_dAB_betaA_shape1", "dist_dAB_betaB_shape1"
    )] <- c(14, 14, 12, 12, 14, 14, 10, 10)
    values[c(
      "dist_A_high_alphaB_shape2", "dist_B_high_alphaA_shape2",
      "dist_low_negative_alphaA_shape2", "dist_low_negative_alphaB_shape2"
    )] <- c(18, 18, 18, 18)
  } else if (preset == "heterogeneous") {
    values[] <- pmax(values * 0.45, 1.05)
  } else if (preset == "weak_car") {
    values[c(
      "dist_sA_betaA_shape1", "dist_sB_betaB_shape1",
      "dist_dAB_betaA_shape1", "dist_dAB_betaB_shape1"
    )] <- c(3, 3, 3, 3)
    values[c(
      "dist_sA_betaA_shape2", "dist_sB_betaB_shape2",
      "dist_dAB_betaA_shape2", "dist_dAB_betaB_shape2"
    )] <- c(6, 6, 6, 6)
  }

  values
}

distribution_parameter_names <- function() {
  names(distribution_default_parameters())
}

load_default_parameters <- function() {
  paths <- default_data_paths()
  expansion <- safe_read_csv(paths$expansion)
  fitness <- safe_read_csv(paths$product_fitness)
  burden <- safe_read_csv(paths$tumour_burden)
  efficacy <- safe_read_csv(paths$efficacy)
  antigen <- safe_read_csv(paths$antigen_density)

  time_to_peak <- 10
  if (!is.null(expansion) && all(c("cohort", "parameter", "median") %in% names(expansion))) {
    tmax <- expansion[expansion$cohort == "CR/CRi" & expansion$parameter == "Tmax", "median"]
    if (length(tmax) && !is.na(tmax[1])) {
      time_to_peak <- round(tmax[1])
    }
  }

  doubling_responder <- 1.6
  doubling_nonresponder <- 2.1
  if (!is.null(fitness) && all(c("cohort", "parameter", "value") %in% names(fitness))) {
    responder <- fitness[fitness$cohort == "responders" & fitness$parameter == "product doubling time", "value"]
    nonresponder <- fitness[fitness$cohort == "non-responders" & fitness$parameter == "product doubling time", "value"]
    if (length(responder) && !is.na(responder[1])) doubling_responder <- responder[1]
    if (length(nonresponder) && !is.na(nonresponder[1])) doubling_nonresponder <- nonresponder[1]
  }

  high_burden_median <- 63
  if (!is.null(burden) && all(c("metric", "value") %in% names(burden))) {
    median_blast <- burden[burden$metric == "median bone marrow blast fraction", "value"]
    if (length(median_blast) && !is.na(median_blast[1])) high_burden_median <- median_blast[1]
  }

  orr <- 0.8
  if (!is.null(efficacy) && "orr" %in% names(efficacy)) {
    values <- suppressWarnings(as.numeric(efficacy$orr))
    if (any(!is.na(values))) orr <- round(mean(values, na.rm = TRUE), 2)
  }

  antigen_threshold <- 1000
  if (!is.null(antigen) && "molecules_per_cell" %in% names(antigen)) {
    values <- suppressWarnings(as.numeric(antigen$molecules_per_cell))
    if (any(!is.na(values))) antigen_threshold <- round(min(values, na.rm = TRUE))
  }

  c(list(
    seed = 2026,
    use_age_history = FALSE,
    n_patients = 10,
    horizon_days = 120,
    dt_days = 1,
    initial_tumour = 3000,
    pct_A_high = 25,
    pct_B_high = 25,
    pct_AB_high = 35,
    pct_low_negative = 15,
    dose = 150,
    v2_sA = 30,
    v2_sB = 30,
    v2_dAB = 40,
    expansion_min = 30,
    expansion_max = 80,
    time_to_peak = time_to_peak,
    contraction_rate = 0.03,
    base_kill_rate = 0.6,
    match_sensitivity = 1.4,
    aicd_rate = 0.03,
    mitosis_strength = 0.08,
    # Contact-process parameters (see README "Contact budget"). kappa is the
    # per-effector-per-day contact rate when targets are abundant; the realised
    # per-step contact count is Poisson(kappa * dt * n_eff * target_availability),
    # then capped at n_eff * max_contacts_per_effector * dt_days. The cap is a
    # per-effector serial-kill ceiling (each cell can form at most ~m synapses per
    # day, set by synapse dwell + migration + post-kill refractory timescales) and
    # also bounds runtime. Default 10 contacts/effector/day; it rarely binds at the
    # default kappa = 5 and binds only when kappa is raised toward/above it.
    # Empirical calibration for the small-population (cell-cell) regime.
    kappa = 6,
    max_contacts_per_effector = 10,
    antigen_negative_penalty = 0.08,
    antigen_positive_threshold = 0.1,
    clearance_threshold = 10,
    doubling_responder = doubling_responder,
    doubling_nonresponder = doubling_nonresponder,
    high_burden_median = high_burden_median,
    orr = orr,
    antigen_threshold = antigen_threshold,
    data_paths = paths
  ), as.list(distribution_default_parameters()))
}

default_parameter_table <- function(defaults) {
  data.frame(
    parameter = c(
      "Dose", "Initial tumour burden", "Clinical Tmax reference", "Expansion capacity fold", "Responder doubling time",
      "Non-responder doubling time", "B-ALL high-burden marrow blasts",
      "Single-antigen ORR", "CD19 density threshold"
    ),
    value = c(
      format(defaults$dose, big.mark = ",", scientific = FALSE),
      format(defaults$initial_tumour, big.mark = ",", scientific = FALSE),
      paste(defaults$time_to_peak, "days; reference only"),
      paste0(defaults$expansion_min, "-", defaults$expansion_max, "x"),
      paste(defaults$doubling_responder, "days"),
      paste(defaults$doubling_nonresponder, "days"),
      paste0(defaults$high_burden_median, "%"),
      paste0(round(defaults$orr * 100), "%"),
      paste0("~", format(defaults$antigen_threshold, big.mark = ","), " molecules/cell")
    ),
    source = c(
      "Cell-cell model: number of infused CAR-T cells (1 agent = 1 cell)",
      "Cell-cell model: number of tumour cells (1 agent = 1 cell); E:T ~1:20",
      "Mueller2018_kinetic_parameters.csv; not used as a switch",
      "Resource/carrying-capacity scale for emergent expansion (cell units)",
      "Locke2020_product_fitness.csv",
      "Locke2020_product_fitness.csv",
      "Park2018_marrow_blasts.csv",
      "efficacy_single_antigen.csv",
      "Majzner2020_cd19_density.csv"
    ),
    stringsAsFactors = FALSE
  )
}
