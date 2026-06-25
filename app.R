library(shiny)
library(bslib)
library(ggplot2)
library(dplyr)
library(tidyr)
library(DT)
library(plotly)

source("R/defaults.R")
source("R/sim_scaled.R")
source("R/sim_agent.R")
source("R/plots.R")

defaults <- load_default_parameters()
distribution_names <- distribution_parameter_names()

collect_params <- function(input) {
  base_params <- list(
    seed = input$seed,
    use_age_history = isTRUE(input$use_age_history),
    n_patients = input$n_patients,
    horizon_days = input$horizon_days,
    dt_days = input$dt_days,
    initial_tumour = input$initial_tumour,
    pct_A_high = input$pct_A_high,
    pct_B_high = input$pct_B_high,
    pct_AB_high = input$pct_AB_high,
    pct_low_negative = input$pct_low_negative,
    dose = input$dose,
    v2_sA = input$v2_sA,
    v2_sB = input$v2_sB,
    v2_dAB = input$v2_dAB,
    expansion_min = input$expansion_min,
    expansion_max = input$expansion_max,
    contraction_rate = input$contraction_rate,
    base_kill_rate = input$base_kill_rate,
    match_sensitivity = input$match_sensitivity,
    aicd_rate = input$aicd_rate,
    mitosis_strength = input$mitosis_strength,
    kappa = if (!is.null(input$kappa)) input$kappa else defaults$kappa,
    max_contacts_per_effector = if (!is.null(input$max_contacts_per_effector)) input$max_contacts_per_effector else defaults$max_contacts_per_effector,
    antigen_negative_penalty = if (!is.null(input$antigen_negative_penalty)) input$antigen_negative_penalty else defaults$antigen_negative_penalty,
    antigen_positive_threshold = if (!is.null(input$antigen_positive_threshold)) input$antigen_positive_threshold else 0.1,
    clearance_threshold = if (!is.null(input$clearance_threshold)) input$clearance_threshold else defaults$clearance_threshold
  )
  distribution_params <- stats::setNames(
    lapply(distribution_names, function(name) as.numeric(input[[name]])),
    distribution_names
  )
  c(base_params, distribution_params)
}

input_card <- function(title, ...) {
  card(
    card_header(title),
    ...
  )
}

# Small clickable "?" badge placed inline in an input label; clicking opens a
# modal (registered in the server) explaining that input.
help_input <- function(id) {
  actionLink(id, "?", class = "help-badge", title = "What does this input mean?")
}

# Registry of help text shown in the modal when a "?" is clicked. Keys must
# match the help_input id (without the "help_" prefix passed there).
input_help <- list(
  n_patients = list(title = "Virtual patients",
    body = "Number of independent virtual patients simulated. Each patient is run under all three strategies (2s, dCAR, 2v) using common random numbers, so the strategy comparison is paired. More patients give tighter confidence intervals (Wilson CI, paired bootstrap) but longer runtime. The default is 30 for interactivity; raise to ~100 for a final comparison."),
  horizon_days = list(title = "Time horizon (days)",
    body = "Simulated follow-up duration in days. Quick view ~60, longer response ~120, persistence/relapse ~180-365. High tumour burden often needs more than 60 days to evaluate partial control or delayed clearance. Clearance is assessed at this horizon."),
  dt_days = list(title = "Time step (days)",
    body = "Time step of the time-step approximation of the contact process. Smaller dt gives finer dynamics but a slower run; larger dt is faster but coarser. The per-step contact budget is Poisson(kappa * dt * n_effectors * target_availability), so its mean scales with dt and the TOTAL contacts over a fixed horizon are stable across dt choices (dt-invariant) - unlike a fixed per-step count, changing dt no longer silently changes the kinetics."),
  initial_tumour = list(title = "Initial tumour burden (cells)",
    body = "Starting number of tumour cells. One agent = one cell (cell-cell model), so this is the actual simulated population size and does affect runtime (more cells = slower). Varied per virtual patient by a lognormal multiplier. The model adds no intrinsic tumour growth. Note the E:T ratio is ~1:20 at defaults, a deliberate simplification of the in-vivo ~1:6000 — absolute counts are sim-cell counts, not real burdens."),
  pct_A_high = list(title = "% A-high",
    body = "Percentage of tumour in the A-high group (high antigen A). Group percentages are population mixture fractions; within each group alphaA and alphaB are independent per-cell expression intensities in [0,1] and do not need to sum to 100."),
  pct_B_high = list(title = "% B-high",
    body = "Percentage of tumour in the B-high group (high antigen B). See % A-high: these are mixture fractions, not intensities."),
  pct_AB_high = list(title = "% A+B-high",
    body = "Percentage of tumour in the AB-high group (both antigens high). See % A-high: mixture fraction of the population."),
  pct_low_negative = list(title = "% low/negative escape",
    body = "Percentage of tumour in the low/negative group (low or absent both antigens). These are the antigen-escape cells that single-antigen products cannot kill; raising this makes clearance harder and favours dual targeting."),
  dose = list(title = "Total CAR-T dose (cells)",
    body = "Number of infused CAR-T cells. One agent = one cell (cell-cell model), so this is the actual simulated effector population size. Varied per virtual patient by a lognormal multiplier. Held as the dose scale; dose-response is out of scope for the primary manufacturing-strategy comparison."),
  v2_sA = list(title = "2v % sA",
    body = "Composition of the 2v mixed product: percentage of A-only (sA) cells. Normalised with % sB and % dAB. Only the 2v strategy uses these sliders; 2s is fixed 50/50 sA/sB and dCAR is 100% dAB."),
  v2_sB = list(title = "2v % sB",
    body = "Composition of the 2v mixed product: percentage of B-only (sB) cells. See 2v % sA."),
  v2_dAB = list(title = "2v % dAB",
    body = "Composition of the 2v mixed product: percentage of dual-CAR (dAB) cells. Raising this makes 2v more like dCAR; lowering it makes 2v more like 2s."),
  expansion_min = list(title = "Minimum expansion capacity fold",
    body = "Lower bound of the per-patient expansion fold (a carrying-capacity scale). Drawn uniformly per patient together with the maximum. Controls the realised CAR-T peak size; higher = bigger expansion."),
  expansion_max = list(title = "Maximum expansion capacity fold",
    body = "Upper bound of the per-patient expansion fold. Must be at least the minimum. Together the min/max set the range of expansion potential across virtual patients."),
  contraction_rate = list(title = "Contraction / death rate",
    body = "Rate of the stochastic end-of-step CAR-T death (contraction). Each live effector dies with probability 1 - exp(-contraction_rate * pressure * dt), where pressure rises as tumour becomes scarce, capacity crowds, and cells age. This drives the rise -> peak -> contraction -> persistence -> decay kinetic shape once stimulation falls. Higher = faster CAR-T loss."),
  base_kill_rate = list(title = "Base target-toxicity / kill rate",
    body = "Scale of the lethality coefficient lambda(s) - the per-contact kill probability at full match. Higher -> faster, deeper tumour decline. Equation: toxicity = base_kill_rate * (0.15 + pressure) * phi * (0.7 + 0.6*s), clipped to 0.85."),
  match_sensitivity = list(title = "Match sensitivity",
    body = "Exponent in g(u) = u^match_sensitivity applied to each channel's matched product u = beta*alpha before combining channels under OR logic. Higher -> steeper, switch-like recognition (weak matches contribute little); lower (toward 1) recovers the bilinear baseline phi = 1 - (1-uA)(1-uB)."),
  aicd_rate = list(title = "AICD rate",
    body = "Scale of activation-induced cell death. Higher -> effectors die faster after engaging -> smaller/shorter expansion and earlier contraction. Split into q_K (after a kill, full intensity) and q_M (after a miss, half intensity), sharing the q_apo(s) shape."),
  mitosis_strength = list(title = "Mitosis / expansion strength",
    body = "Scale of contact-driven division p(s,phi). Higher -> more division -> a larger, earlier CAR-T peak. It scales with antigen availability, free expansion capacity, (1 - s) (stem-like cells divide more), and phi."),
  kappa = list(title = "Contact rate (kappa)",
    body = "Per-effector-per-day contact rate when targets are abundant. The per-step contact count is drawn Poisson(kappa * dt * n_effectors * target_availability), so the rate falls to zero as tumour is cleared and the total contacts over a fixed horizon are stable across dt (dt-invariant). It is then capped at n_effectors * max_contacts_per_effector * dt (a per-cell serial-kill ceiling). Default 5 reproduces the prior fixed 5-per-effector-per-step rule at dt = 1 day. Higher -> more encounters per step -> faster killing and expansion. Empirical calibration."),
  max_contacts_per_effector = list(title = "Max contacts per effector per day",
    body = "Per-effector serial-kill ceiling: each CAR-T cell can form at most this many contacts per day (set by synapse dwell time + migration + post-kill refractory). The per-step contact draw is capped at n_effectors * max_contacts_per_effector * dt_days, so a single cell cannot monopolise killing AND total contacts stay bounded for speed. Default 10 contacts/effector/day; it rarely binds at the default kappa = 5 (peak Poisson mean ~5/effector/day) and binds only when kappa is raised toward/above it. Unlike a fixed global cap, this ceiling is dt-invariant (it scales with dt). Biological/empirical calibration."),
  seed = list(title = "Random seed",
    body = "Random seed for reproducibility. The same seed plus the same inputs reproduces identical virtual patients and stochastic outcomes."),
  use_age_history = list(title = "Enable agent age/history modifiers",
    body = "When on, agents track and use age_days, generation, contacts and last_division_time: division gets a refractory (division_readiness) and contraction gets an age-pressure term. Off (default) is the baseline - differentiation status s alone, no chronological-age effects."),
  antigen_positive_threshold = list(title = "Antigen-positive threshold",
    body = "Alpha cut-off used ONLY to split residual tumour into A+ B+, A+ B-, A- B+, A- B- summaries (Outcomes tab). It does not affect the simulation dynamics - only the residual cross-phenotype readout."),
  beta = list(title = "Beta distribution shape parameters",
    body = "Each alpha/beta/s intensity is sampled from a Beta(shape1, shape2) distribution on [0,1]. Mean = shape1/(shape1+shape2): a larger shape1 relative to shape2 -> higher expression. Larger shapes overall -> a tighter distribution around the mean. sA has betaB fixed at 0; sB has betaA fixed at 0.")
)

beta_shape_inputs <- function(title, shape1_id, shape2_id) {
  div(
    class = "mb-2",
    tagList(strong(title), help_input("help_beta")),
    layout_columns(
      numericInput(shape1_id, "shape 1", value = defaults[[shape1_id]], min = 0.01, step = 0.1),
      numericInput(shape2_id, "shape 2", value = defaults[[shape2_id]], min = 0.01, step = 0.1),
      col_widths = c(6, 6)
    )
  )
}

distribution_preview_table <- function(params) {
  beta_mean <- function(shape1, shape2) {
    shape1 / (shape1 + shape2)
  }
  rows <- data.frame(
    variable = c(
      "A_high alphaA", "A_high alphaB",
      "B_high alphaA", "B_high alphaB",
      "AB_high alphaA", "AB_high alphaB",
      "low/negative alphaA", "low/negative alphaB",
      "sA betaA", "sA betaB",
      "sB betaA", "sB betaB",
      "dAB betaA", "dAB betaB",
      "s maturity"
    ),
    distribution = c(
      "Beta", "Beta", "Beta", "Beta", "Beta", "Beta", "Beta", "Beta",
      "Beta", "Fixed 0", "Fixed 0", "Beta", "Beta", "Beta", "Beta"
    ),
    mean = c(
      beta_mean(params$dist_A_high_alphaA_shape1, params$dist_A_high_alphaA_shape2),
      beta_mean(params$dist_A_high_alphaB_shape1, params$dist_A_high_alphaB_shape2),
      beta_mean(params$dist_B_high_alphaA_shape1, params$dist_B_high_alphaA_shape2),
      beta_mean(params$dist_B_high_alphaB_shape1, params$dist_B_high_alphaB_shape2),
      beta_mean(params$dist_AB_high_alphaA_shape1, params$dist_AB_high_alphaA_shape2),
      beta_mean(params$dist_AB_high_alphaB_shape1, params$dist_AB_high_alphaB_shape2),
      beta_mean(params$dist_low_negative_alphaA_shape1, params$dist_low_negative_alphaA_shape2),
      beta_mean(params$dist_low_negative_alphaB_shape1, params$dist_low_negative_alphaB_shape2),
      beta_mean(params$dist_sA_betaA_shape1, params$dist_sA_betaA_shape2),
      0,
      0,
      beta_mean(params$dist_sB_betaB_shape1, params$dist_sB_betaB_shape2),
      beta_mean(params$dist_dAB_betaA_shape1, params$dist_dAB_betaA_shape2),
      beta_mean(params$dist_dAB_betaB_shape1, params$dist_dAB_betaB_shape2),
      beta_mean(params$dist_s_shape1, params$dist_s_shape2)
    ),
    stringsAsFactors = FALSE
  )
  rows$mean <- round(rows$mean, 3)
  rows
}

ui <- page_sidebar(
  title = "Dual-Antigen CAR-T Strategy Simulator v.2",
  theme = bs_theme(version = 5, bootswatch = "flatly"),
  sidebar = sidebar(
    width = 340,
    input_card(
      "Run",
      actionButton("run", "Run simulation", class = "btn-primary"),
      actionButton("load_saved_data", "Load Saved Data", class = "btn-secondary w-100 mt-2")
    ),
    input_card(
      "CAR-T Kinetics",
      sliderInput("expansion_min", tagList("Minimum expansion capacity fold", help_input("help_expansion_min")), min = 1, max = 200, value = defaults$expansion_min),
      sliderInput("expansion_max", tagList("Maximum expansion capacity fold", help_input("help_expansion_max")), min = 1, max = 250, value = defaults$expansion_max),
      sliderInput("contraction_rate", tagList("Contraction / lifespan decay rate", help_input("help_contraction_rate")), min = 0, max = 0.3, value = defaults$contraction_rate, step = 0.005)
    ),
    input_card(
      "Contact / Outcome",
      sliderInput("base_kill_rate", tagList("Base target-toxicity / kill rate", help_input("help_base_kill_rate")), min = 0, max = 1, value = defaults$base_kill_rate, step = 0.01),
      sliderInput("match_sensitivity", tagList("Match sensitivity", help_input("help_match_sensitivity")), min = 0.1, max = 4, value = defaults$match_sensitivity, step = 0.1),
      sliderInput("aicd_rate", tagList("AICD rate", help_input("help_aicd_rate")), min = 0, max = 0.5, value = defaults$aicd_rate, step = 0.005),
      sliderInput("mitosis_strength", tagList("Mitosis / expansion strength", help_input("help_mitosis_strength")), min = 0, max = 0.5, value = defaults$mitosis_strength, step = 0.005),
      sliderInput("kappa", tagList("Contact rate (kappa)", help_input("help_kappa")), min = 0, max = 20, value = defaults$kappa, step = 0.5),
      sliderInput("max_contacts_per_effector", tagList("Max contacts per effector / day", help_input("help_max_contacts_per_effector")), min = 1, max = 30, value = defaults$max_contacts_per_effector, step = 1)
    )
  ),
  tags$head(
    tags$style(HTML("
      #sim_busy_overlay {
        display: none;
        position: fixed;
        inset: 0;
        z-index: 9999;
        background: rgba(247, 250, 248, 0.76);
        backdrop-filter: blur(2px);
        align-items: center;
        justify-content: center;
      }
      .sim-busy-box {
        min-width: 280px;
        max-width: 420px;
        padding: 22px;
        border-radius: 10px;
        background: #ffffff;
        border: 1px solid #d9e3de;
        box-shadow: 0 18px 44px rgba(23, 32, 28, 0.16);
        text-align: center;
      }
      .sim-spinner {
        width: 42px;
        height: 42px;
        margin: 0 auto 14px;
        border-radius: 50%;
        border: 5px solid #d9f2eb;
        border-top-color: #198f7a;
        animation: sim-spin 0.8s linear infinite;
      }
      .sim-busy-title {
        font-weight: 800;
        font-size: 18px;
        margin-bottom: 4px;
      }
      .sim-busy-copy {
        color: #5a6861;
        margin: 0;
      }
      .sim-busy-time {
        margin: 10px 0 0;
        color: #198f7a;
        font-weight: 700;
      }
      .sim-progress-wrap {
        margin-top: 14px;
        text-align: left;
      }
      .sim-progress-label {
        display: flex;
        justify-content: space-between;
        gap: 10px;
        color: #5a6861;
        font-size: 13px;
        font-weight: 700;
        margin-bottom: 6px;
      }
      .sim-progress-track {
        width: 100%;
        height: 12px;
        border-radius: 999px;
        background: #e9f2ef;
        overflow: hidden;
        border: 1px solid #d3e4de;
      }
      .sim-progress-bar {
        width: 0%;
        height: 100%;
        border-radius: inherit;
        background: linear-gradient(90deg, #198f7a, #32b69f);
        transition: width 0.25s ease;
      }
      .sim-progress-detail {
        margin: 8px 0 0;
        color: #5a6861;
        font-size: 13px;
      }
      @keyframes sim-spin {
        to { transform: rotate(360deg); }
      }
      /* Compact DataTables: smaller header, cell, and control fonts */
      table.dataTable { font-size: 0.82rem; }
      table.dataTable thead th { font-size: 0.8rem; }
      .dataTables_wrapper .dataTables_length,
      .dataTables_wrapper .dataTables_filter,
      .dataTables_wrapper .dataTables_info,
      .dataTables_wrapper .dataTables_paginate { font-size: 0.78rem; }
      /* Inline ? help badge shown next to each input label */
      a.help-badge {
        display: inline-block;
        width: 15px; height: 15px;
        margin-left: 6px;
        font-size: 10px; font-weight: 700;
        line-height: 15px; text-align: center;
        color: #6c757d; background: #e9ecef;
        border-radius: 50%;
        vertical-align: middle;
        text-decoration: none; cursor: pointer;
      }
      a.help-badge:hover { background: #cfe2d4; color: #198f7a; text-decoration: none; }
    ")),
    tags$script(HTML("
      let simBusyStartedAt = null;
      let simBusyTimer = null;

      function updateSimElapsed() {
        const elapsed = document.getElementById('sim_elapsed_seconds');
        if (!elapsed || simBusyStartedAt === null) return;
        const seconds = Math.max(0, Math.floor((Date.now() - simBusyStartedAt) / 1000));
        elapsed.textContent = seconds.toString();
      }

      function setSimulationBusy(isBusy) {
        const overlay = document.getElementById('sim_busy_overlay');
        const run = document.getElementById('run');
        const pct = document.getElementById('sim_progress_percent');
        const bar = document.getElementById('sim_progress_bar');
        const detail = document.getElementById('sim_progress_detail');
        if (overlay) overlay.style.display = isBusy ? 'flex' : 'none';
        if (run) {
          run.disabled = !!isBusy;
          run.classList.toggle('disabled', !!isBusy);
        }
        if (isBusy) {
          simBusyStartedAt = Date.now();
          if (pct) pct.textContent = '0%';
          if (bar) bar.style.width = '0%';
          if (detail) detail.textContent = 'Starting simulation...';
          updateSimElapsed();
          if (simBusyTimer) clearInterval(simBusyTimer);
          simBusyTimer = setInterval(updateSimElapsed, 250);
        } else {
          if (simBusyTimer) clearInterval(simBusyTimer);
          simBusyTimer = null;
          simBusyStartedAt = null;
        }
      }

      function setSimulationProgress(message) {
        const pctValue = Math.max(0, Math.min(100, Math.round(Number(message.percent || 0))));
        const pct = document.getElementById('sim_progress_percent');
        const bar = document.getElementById('sim_progress_bar');
        const detail = document.getElementById('sim_progress_detail');
        if (pct) pct.textContent = pctValue.toString() + '%';
        if (bar) bar.style.width = pctValue.toString() + '%';
        if (detail && message.detail) detail.textContent = message.detail;
      }

      Shiny.addCustomMessageHandler('simulation-busy', function(message) {
        setSimulationBusy(!!message.busy);
        if (message.percent !== undefined || message.detail) {
          setSimulationProgress(message);
        }
      });
      Shiny.addCustomMessageHandler('simulation-progress', function(message) {
        setSimulationProgress(message || {});
      });
      document.addEventListener('click', function(event) {
        if (event.target && event.target.id === 'wiz_run') {
          setSimulationBusy(true);
        }
      }, true);
    "))
  ),
  tags$div(
    id = "sim_busy_overlay",
    tags$div(
      class = "sim-busy-box",
      tags$div(class = "sim-spinner"),
      tags$div(class = "sim-busy-title", "Running simulation"),
      tags$p(class = "sim-busy-copy", "Generating virtual patients and comparing the selected strategies..."),
      tags$div(
        class = "sim-progress-wrap",
        tags$div(
          class = "sim-progress-label",
          tags$span("Progress"),
          tags$span(id = "sim_progress_percent", "0%")
        ),
        tags$div(
          class = "sim-progress-track",
          tags$div(id = "sim_progress_bar", class = "sim-progress-bar")
        ),
        tags$p(id = "sim_progress_detail", class = "sim-progress-detail", "Starting simulation...")
      ),
      tags$p(class = "sim-busy-time", tags$span(id = "sim_elapsed_seconds", "0"), " seconds elapsed")
    )
  ),
  navset_card_tab(
    nav_panel(
      "Simulation",
      navset_card_tab(
        id = "sim_plot_tabs",
        nav_panel(
          "Tumour burden",
          checkboxInput("tumour_log", "Log scale", value = FALSE),
          plotlyOutput("tumour_plot", height = 620)
        ),
        nav_panel(
          "CAR-T population",
          checkboxInput("cart_log", "Log scale", value = FALSE),
          plotlyOutput("cart_plot", height = 620)
        ),
        nav_panel(
          "Virtual patients",
          checkboxInput("vp_log", "Log scale", value = FALSE),
          plotlyOutput("vp_plot", height = 620)
        ),
        nav_panel(
          "Results",
          card(
            card_header("Clearance probability"),
            plotlyOutput("comparison_plot", height = 360)
          ),
          card(
            card_header("Strategy summary"),
            DTOutput("strategy_table")
          )
        ),
        nav_spacer(),
        nav_item(actionButton("show_raw_modal", "Show raw data", class = "btn-secondary btn-sm"))
      )
    ),
    nav_panel(
      "Outcomes",
      navset_card_tab(
        id = "outcome_plot_tabs",
        nav_panel(
          "Clearance (CI)",
          plotlyOutput("clearance_ci_plot", height = 460),
          p("Per-strategy clearance probability with 95% Wilson-score confidence interval. A non-overlapping pair of intervals suggests a real strategy difference; for a formal paired test see the ΔP_clear table below.", class = "text-muted small mb-0")
        ),
        nav_panel(
          "Kaplan–Meier",
          plotlyOutput("km_plot", height = 460),
          p("Cumulative clearance probability over time by strategy (Kaplan–Meier). Patients who have not cleared by the horizon are censored, so the curve flattens where no further clearance occurs.", class = "text-muted small mb-0")
        ),
        nav_panel(
          "Mean DS",
          plotlyOutput("mean_ds_plot", height = 460),
          p("Median effector differentiation status s over time per strategy (band = 10th–90th percentile across patients). s rises as cells differentiate from stem/memory-like (0) toward terminal (1); higher s means more cytotoxic per contact but less proliferation and more AICD.", class = "text-muted small mb-0")
        ),
        nav_panel(
          "Clonal H(t)",
          plotlyOutput("clone_h_plot", height = 460),
          p("Shannon diversity H(t) of the live effector clone distribution (median across patients, band = 10th–90th). A higher value means more founding clones are still represented; a steep drop signals the manufacturing route is collapsing the repertoire toward a few dominant clones.", class = "text-muted small mb-0")
        ),
        nav_panel(
          "Clonal D(t)",
          plotlyOutput("clone_d_plot", height = 460),
          p("Gini–Simpson diversity D(t) (1 − Σpₖ²), the probability two random live effectors come from different clones. Ranges 0–1; like H(t) it is a model-validation readout of how aggressively each strategy narrows the clonal repertoire.", class = "text-muted small mb-0")
        ),
        nav_panel(
          "Residual phenotype",
          plotlyOutput("residual_phenotype_plot", height = 460),
          p("Median residual tumour at the horizon split by A/B cross-phenotype (A⁺B⁺, A⁺B⁻, A⁻B⁺, A⁻B⁻, log scale). A large A⁻B⁻ bar indicates antigen-escape disease that no single-antigen product can clear, while A⁺B⁻/A⁻B⁺ residuals favour dual-targeting strategies.", class = "text-muted small mb-0")
        )
      ),
      layout_columns(
        card(
          card_header("Clearance summary with Wilson CI"),
          DTOutput("clearance_ci_table")
        ),
        card(
          card_header("Pairwise ΔP_clear (paired-bootstrap 95% CI)"),
          p("Each virtual patient is simulated under all three strategies (common random numbers), so the contrast is paired and patient-level variability cancels. 1000 bootstrap resamples; 'Significant?' = the CI excludes zero.", class = "text-muted small"),
          DTOutput("delta_ci_table")
        )
      )
    ),
    nav_panel(
      "Settings",
      accordion(
        id = "settings_accordion",
        open = "settings_run_agent",
        accordion_panel(
          "Run & Agent Settings",
          value = "settings_run_agent",
          layout_columns(
            card(
              card_header("Run Settings"),
              numericInput("seed", tagList("Random seed", help_input("help_seed")), value = defaults$seed, min = 1, step = 1),
              p("Use the same seed to reproduce the same virtual patients and stochastic outcomes.")
            ),
            card(
              card_header("Agent Internals"),
              checkboxInput("use_age_history", tagList("Enable agent age/history modifiers", help_input("help_use_age_history")), value = defaults$use_age_history),
              p("Default is off. When enabled, agent mode tracks and uses age_days, generation, contacts, and last_division_time. When disabled, s remains the maturity state, but chronological age/history does not affect division or lifespan pressure.")
            )
          ),
          numericInput("antigen_positive_threshold", tagList("Antigen-positive threshold (alpha cut-off for A+/B+ residual split)", help_input("help_antigen_positive_threshold")), value = defaults$antigen_positive_threshold, min = 0, max = 1, step = 0.05),
          p("Used only for the residual cross-phenotype breakdown (A+ B+, A+ B-, A- B+, A- B-). A target counts as antigen-positive for a channel when its alpha exceeds this value.")
        ),
        accordion_panel(
          "Distribution Presets",
          value = "settings_dist_presets",
          div(
            class = "d-flex flex-wrap gap-2",
            actionButton("dist_preset_default", "Default study model"),
            actionButton("dist_preset_sharp", "Sharper high/low expression"),
            actionButton("dist_preset_heterogeneous", "More heterogeneous expression"),
            actionButton("dist_preset_weak_car", "Weaker CAR expression")
          ),
          p("These settings affect the agent simulator by changing how alpha, beta, and s are sampled.")
        ),
        accordion_panel(
          "Tumour Alpha Vectors",
          value = "settings_tumour_alpha",
          p("Group percentages are population mixture fractions. AlphaA and alphaB are independent per-cell expression intensities and do not need to sum to 1."),
          beta_shape_inputs("A_high alphaA", "dist_A_high_alphaA_shape1", "dist_A_high_alphaA_shape2"),
          beta_shape_inputs("A_high alphaB", "dist_A_high_alphaB_shape1", "dist_A_high_alphaB_shape2"),
          beta_shape_inputs("B_high alphaA", "dist_B_high_alphaA_shape1", "dist_B_high_alphaA_shape2"),
          beta_shape_inputs("B_high alphaB", "dist_B_high_alphaB_shape1", "dist_B_high_alphaB_shape2"),
          beta_shape_inputs("AB_high alphaA", "dist_AB_high_alphaA_shape1", "dist_AB_high_alphaA_shape2"),
          beta_shape_inputs("AB_high alphaB", "dist_AB_high_alphaB_shape1", "dist_AB_high_alphaB_shape2"),
          beta_shape_inputs("low/negative alphaA", "dist_low_negative_alphaA_shape1", "dist_low_negative_alphaA_shape2"),
          beta_shape_inputs("low/negative alphaB", "dist_low_negative_alphaB_shape1", "dist_low_negative_alphaB_shape2")
        ),
        accordion_panel(
          "CAR-T Beta And Maturity",
          value = "settings_cart_beta",
          p("Product percentages are mixture fractions. BetaA and betaB are independent receptor-expression intensities; sA has betaB fixed at 0 and sB has betaA fixed at 0."),
          beta_shape_inputs("sA betaA", "dist_sA_betaA_shape1", "dist_sA_betaA_shape2"),
          p("sA betaB is fixed at 0."),
          beta_shape_inputs("sB betaB", "dist_sB_betaB_shape1", "dist_sB_betaB_shape2"),
          p("sB betaA is fixed at 0."),
          beta_shape_inputs("dAB betaA", "dist_dAB_betaA_shape1", "dist_dAB_betaA_shape2"),
          beta_shape_inputs("dAB betaB", "dist_dAB_betaB_shape1", "dist_dAB_betaB_shape2"),
          beta_shape_inputs("s maturity", "dist_s_shape1", "dist_s_shape2")
        ),
        accordion_panel(
          "Distribution Preview & Current Parameters",
          value = "settings_preview_params",
          layout_columns(
            card(
              card_header("Distribution Preview"),
              DTOutput("distribution_preview")
            ),
            card(
              card_header("Current Parameters"),
              DTOutput("current_params")
            )
          )
        ),
        accordion_panel(
          "CSV-derived defaults",
          value = "settings_csv_defaults",
          DTOutput("default_table")
        )
      )
    ),
    nav_panel(
      "Help",
      card(
        includeHTML(file.path("www", "help.html"))
      )
    )
  )
)

# ---------------------------------------------------------------------------
# Run history storage. Each simulation run is persisted under runs/ as a
# results CSV plus a key/value meta CSV (all input parameters + timing), with
# one row appended to runs/index.csv. The index drives the sidebar history list.
# ---------------------------------------------------------------------------

runs_dir <- function() file.path(getwd(), "runs")
runs_index_path <- function() file.path(runs_dir(), "index.csv")

ensure_runs_dir <- function() {
  d <- runs_dir()
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  invisible(d)
}

required_result_columns <- function() {
  c("time", "strategy", "virtual_patient", "tumour_total",
    "tumour_low_negative", "cart_total", "clearance_flag")
}

load_results_csv <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  tryCatch(
    {
      df <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
      missing <- setdiff(required_result_columns(), names(df))
      if (length(missing)) return(NULL)
      df$clearance_flag <- as.logical(df$clearance_flag)
      df
    },
    error = function(e) NULL
  )
}

scalar_to_text <- function(x) paste(format(x, scientific = FALSE, trim = TRUE), collapse = ",")

write_run <- function(results, params, started_at, finished_at, duration_seconds) {
  ensure_runs_dir()
  run_id <- paste0("run_", format(as.POSIXct(started_at), "%Y%m%d-%H%M%S"))
  base <- run_id
  k <- 1
  while (file.exists(file.path(runs_dir(), paste0(run_id, "_results.csv")))) {
    run_id <- paste0(base, "-", k); k <- k + 1
  }
  results_file <- file.path(runs_dir(), paste0(run_id, "_results.csv"))
  meta_file <- file.path(runs_dir(), paste0(run_id, "_meta.csv"))
  utils::write.csv(results, results_file, row.names = FALSE)
  meta <- c(as.list(params), list(
    started_at = started_at, finished_at = finished_at,
    duration_seconds = duration_seconds, run_id = run_id,
    n_rows = nrow(results)
  ))
  meta_df <- data.frame(key = names(meta), value = vapply(meta, scalar_to_text, character(1)),
                        stringsAsFactors = FALSE)
  utils::write.csv(meta_df, meta_file, row.names = FALSE)
  idx_row <- data.frame(
    run_id = run_id,
    started_at = started_at,
    finished_at = finished_at,
    duration_seconds = duration_seconds,
    n_patients = params$n_patients,
    horizon_days = params$horizon_days,
    dt_days = params$dt_days,
    initial_tumour = params$initial_tumour,
    dose = params$dose,
    seed = params$seed,
    results_file = basename(results_file),
    meta_file = basename(meta_file),
    stringsAsFactors = FALSE
  )
  index_path <- runs_index_path()
  if (file.exists(index_path)) {
    old <- utils::read.csv(index_path, stringsAsFactors = FALSE, check.names = FALSE)
    utils::write.csv(dplyr::bind_rows(old, idx_row), index_path, row.names = FALSE)
  } else {
    utils::write.csv(idx_row, index_path, row.names = FALSE)
  }
  run_id
}

read_runs_index <- function() {
  p <- runs_index_path()
  if (!file.exists(p)) return(NULL)
  idx <- utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(idx) == 0) return(NULL)
  idx[order(idx$started_at, decreasing = TRUE), , drop = FALSE]
}

run_choices <- function() {
  idx <- read_runs_index()
  if (is.null(idx)) return(setNames(character(0), character(0)))
  labels <- sprintf("%s  -  %dp  -  %dd  -  tumour %s",
                    idx$started_at, idx$n_patients, idx$horizon_days,
                    format(round(as.numeric(idx$initial_tumour)), big.mark = ",", scientific = FALSE))
  setNames(idx$run_id, labels)
}

load_run <- function(run_id) {
  idx <- read_runs_index()
  if (is.null(idx)) return(NULL)
  row <- idx[idx$run_id == run_id, , drop = FALSE]
  if (nrow(row) == 0) return(NULL)
  results <- load_results_csv(file.path(runs_dir(), row$results_file[1]))
  if (is.null(results)) return(NULL)
  meta_df <- utils::read.csv(file.path(runs_dir(), row$meta_file[1]), stringsAsFactors = FALSE, check.names = FALSE)
  meta <- stats::setNames(as.list(meta_df$value), meta_df$key)
  list(results = results, meta = meta, index_row = as.list(row))
}

delete_run <- function(run_id) {
  idx <- read_runs_index()
  if (is.null(idx)) return(invisible(NULL))
  row <- idx[idx$run_id == run_id, , drop = FALSE]
  if (nrow(row)) {
    try(unlink(file.path(runs_dir(), row$results_file[1])), silent = TRUE)
    try(unlink(file.path(runs_dir(), row$meta_file[1])), silent = TRUE)
  }
  idx <- idx[idx$run_id != run_id, , drop = FALSE]
  if (nrow(idx) == 0) {
    try(unlink(runs_index_path()), silent = TRUE)
  } else {
    utils::write.csv(idx, runs_index_path(), row.names = FALSE)
  }
  invisible(NULL)
}

server <- function(input, output, session) {
  simulation_results <- reactiveVal(NULL)

  # Auto-load the newest run on startup so the app opens with the last result set.
  startup_index <- read_runs_index()
  if (!is.null(startup_index)) {
    newest <- load_run(startup_index$run_id[1])
    if (!is.null(newest)) {
      simulation_results(newest$results)
      showNotification(sprintf("Loaded newest run %s (%d rows).", startup_index$run_id[1], nrow(newest$results)), type = "message", duration = 6)
    }
  }

  update_distribution_inputs <- function(preset) {
    values <- distribution_default_parameters(preset)
    for (name in names(values)) {
      updateNumericInput(session, name, value = values[[name]])
    }
  }

  # Register one modal-opening observer per input help ("?") badge.
  for (key in names(input_help)) {
    local({
      k <- key
      h <- input_help[[k]]
      observeEvent(input[[paste0("help_", k)]], {
        showModal(modalDialog(
          title = h$title,
          tags$p(h$body, style = "line-height:1.5;"),
          footer = modalButton("Close"),
          easyClose = TRUE
        ))
      }, ignoreInit = TRUE)
    })
  }

  # ---- Run wizard state -------------------------------------------------------
  # run_config: persistent store of the population + run settings that now live
  # in the wizard (they were removed from the sidebar). Seeded from defaults at
  # startup and updated on every Run, so reopening the wizard shows the last
  # configuration. wizard_step: current step 1/2/3. wizard_seed: snapshot of
  # run_config captured when the wizard opens, used to seed its inputs once.
  run_config <- reactiveVal(list(
    initial_tumour = defaults$initial_tumour,
    pct_A_high = defaults$pct_A_high, pct_B_high = defaults$pct_B_high,
    pct_AB_high = defaults$pct_AB_high, pct_low_negative = defaults$pct_low_negative,
    dose = defaults$dose, v2_sA = defaults$v2_sA, v2_sB = defaults$v2_sB, v2_dAB = defaults$v2_dAB,
    n_patients = defaults$n_patients, horizon_days = defaults$horizon_days, dt_days = defaults$dt_days,
    run_2s = TRUE, run_dCAR = TRUE, run_2v = TRUE
  ))
  wizard_step <- reactiveVal(1)
  wizard_seed <- reactiveVal(NULL)

  # Population-level params assembled from the WIZARD input IDs (not the sidebar).
  # Used by the live preview tables so they reflect what the user edits in the
  # wizard, not the sidebar behind the modal.
  wiz_population_params <- function(input) {
    list(
      initial_tumour = input$wiz_initial_tumour,
      pct_A_high = input$wiz_pct_A_high,
      pct_B_high = input$wiz_pct_B_high,
      pct_AB_high = input$wiz_pct_AB_high,
      pct_low_negative = input$wiz_pct_low_negative,
      dose = input$wiz_dose,
      v2_sA = input$wiz_v2_sA,
      v2_sB = input$wiz_v2_sB,
      v2_dAB = input$wiz_v2_dAB
    )
  }

  # Compact, read-only Bootstrap table from a data.frame of pre-formatted strings.
  preview_table <- function(df) {
    cols <- names(df)
    header_row <- tags$tr(
      tags$th(cols[[1]], style = "text-align:left;"),
      lapply(cols[-1], function(nm) tags$th(nm, style = "text-align:right;"))
    )
    body_rows <- lapply(seq_len(nrow(df)), function(i) {
      cells <- vapply(cols[-1], function(nm) as.character(df[i, nm]), character(1))
      tags$tr(
        tags$td(as.character(df[i, 1]), style = "text-align:left;"),
        lapply(cells, function(v) tags$td(v, style = "text-align:right;"))
      )
    })
    tags$table(
      class = "table table-sm table-borderless mb-0",
      tags$thead(header_row), tags$tbody(body_rows)
    )
  }

  fmt_int <- function(x) format(round(as.numeric(x)), big.mark = ",", scientific = FALSE)

  # Tumour preview: per-group % and absolute cells (patient_multiplier = 1).
  tumour_preview_df <- function(input) {
    p <- wiz_population_params(input)
    frac <- normalise_percentages(c(p$pct_A_high, p$pct_B_high, p$pct_AB_high, p$pct_low_negative))
    counts <- initial_tumour_counts(p, 1)
    data.frame(
      Group = c("A-high", "B-high", "AB-high", "low/negative"),
      `%` = sprintf("%.1f%%", 100 * frac),
      Cells = fmt_int(counts),
      stringsAsFactors = FALSE, check.names = FALSE
    )
  }

  # Effector preview for one strategy: sA/sB/dAB % and absolute cells (dose * comp).
  strategy_preview_df <- function(strategy, input) {
    p <- wiz_population_params(input)
    comp <- strategy_composition(strategy, p)
    counts <- initial_cart_counts(strategy, p, 1)
    data.frame(
      Type = c("sA", "sB", "dAB"),
      `%` = sprintf("%.0f%%", 100 * comp),
      Cells = vapply(fmt_int(counts), identity, character(1)),
      stringsAsFactors = FALSE, check.names = FALSE
    )
  }

  wizard_modal <- function() {
    modalDialog(
      title = "Run a new simulation",
      size = "l",
      easyClose = TRUE,
      uiOutput("wizard_step_css"),
      uiOutput("wizard_inputs"),
      footer = tagList(
        modalButton("Cancel"),
        uiOutput("wizard_nav")
      )
    )
  }
  # ---- end run wizard state --------------------------------------------------

  run_current_simulation <- function(params = NULL) {
    session$sendCustomMessage("simulation-busy", list(busy = TRUE))
    on.exit(session$sendCustomMessage("simulation-busy", list(busy = FALSE)), add = TRUE)

    if (is.null(params)) {
      # Direct (non-wizard) call: the population/run fields live in run_config
      # now, not the sidebar, so overlay them on the sidebar-sourced params.
      params <- collect_params(input)
      cfg <- run_config()
      for (nm in c("initial_tumour", "pct_A_high", "pct_B_high", "pct_AB_high",
                   "pct_low_negative", "dose", "v2_sA", "v2_sB", "v2_dAB",
                   "n_patients", "horizon_days", "dt_days")) {
        params[[nm]] <- cfg[[nm]]
      }
      sel <- c("2s", "dCAR", "2v")[c(cfg$run_2s, cfg$run_dCAR, cfg$run_2v)]
      params$strategies <- sel
    }
    if (!is.null(params$strategies) && length(params$strategies) < 1L) {
      showNotification("Select at least one strategy to simulate.", type = "error")
      return(invisible(NULL))
    }
    if (params$expansion_max < params$expansion_min) {
      showNotification("Maximum expansion fold must be at least the minimum expansion fold.", type = "error")
      return(invisible(NULL))
    }
    if (sum(c(params$pct_A_high, params$pct_B_high, params$pct_AB_high, params$pct_low_negative)) <= 0) {
      showNotification("Tumour composition percentages must sum to more than zero.", type = "error")
      return(invisible(NULL))
    }
    if (is.null(params$strategies) || "2v" %in% params$strategies) {
      if (sum(c(params$v2_sA, params$v2_sB, params$v2_dAB)) <= 0) {
        showNotification("2v composition percentages must sum to more than zero.", type = "error")
        return(invisible(NULL))
      }
    }

    selected_strategies <- if (!is.null(params$strategies)) params$strategies else c("2s", "dCAR", "2v")
    total_units <- max(1L, length(selected_strategies) * params$n_patients)
    session$sendCustomMessage("simulation-progress", list(
      percent = 0,
      detail = sprintf("0 of %d patient-strategy runs complete", total_units)
    ))

    started_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
    t_start <- Sys.time()
    withProgress(message = "Running CAR-T simulation", value = 0, {
      last_progress <- 0
      progress_callback <- function(completed, total, patient_id, strategy, time = NULL, horizon = NULL) {
        total <- max(1L, total)
        pct <- max(0, min(1, completed / total))
        complete_units <- min(total, floor(completed))
        if (!is.null(time) && !is.null(horizon) && completed < total) {
          detail <- sprintf(
            "%d of %d patient-strategy runs complete; running patient %s, %s, day %s of %s",
            complete_units, total, patient_id, strategy, signif(time, 3), signif(horizon, 3)
          )
        } else {
          detail <- sprintf(
            "%d of %d patient-strategy runs complete (patient %s, %s)",
            complete_units, total, patient_id, strategy
          )
        }
        session$sendCustomMessage("simulation-progress", list(
          percent = 100 * pct,
          detail = detail
        ))
        progress_value <- 0.95 * pct
        incProgress(max(0, progress_value - last_progress), detail = detail)
        last_progress <<- progress_value
        if (is.function(session$flushReact)) {
          try(session$flushReact(), silent = TRUE)
        }
      }

      results <- run_simulation(params, mode = "agent", progress_callback = progress_callback)
      session$sendCustomMessage("simulation-progress", list(
        percent = 100,
        detail = "Preparing plots and tables..."
      ))
      incProgress(max(0, 1 - last_progress), detail = "Preparing plots and tables")
      simulation_results(results)
      finished_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
      duration_seconds <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
      run_id <- write_run(results, params, started_at, finished_at, duration_seconds)
      showNotification(sprintf("Run saved (%.1f s).", duration_seconds), type = "message", duration = 5)
    })
  }

  observeEvent(input$run, {
    # "Run simulation" opens the wizard. Seed it from the persistent run_config
    # (last-used configuration, or defaults on first open).
    cfg <- run_config()
    wizard_seed(list(
      initial_tumour = cfg$initial_tumour,
      pct_A_high = cfg$pct_A_high, pct_B_high = cfg$pct_B_high,
      pct_AB_high = cfg$pct_AB_high, pct_low_negative = cfg$pct_low_negative,
      dose = cfg$dose, v2_sA = cfg$v2_sA, v2_sB = cfg$v2_sB, v2_dAB = cfg$v2_dAB,
      n_patients = cfg$n_patients, horizon_days = cfg$horizon_days, dt_days = cfg$dt_days,
      run_2s = cfg$run_2s, run_dCAR = cfg$run_dCAR, run_2v = cfg$run_2v
    ))
    wizard_step(1)
    showModal(wizard_modal())
  }, ignoreInit = FALSE)

  # All wizard inputs render once (depends only on the seed snapshot), so values
  # persist across Back/Next. Step visibility is toggled by a separate CSS block.
  output$wizard_inputs <- renderUI({
    req(wizard_seed())
    s <- wizard_seed()
    tagList(
      div(
        class = "wiz-step", id = "wiz_step_1",
        h6("Step 1 of 3 — Tumour population", class = "text-muted"),
        p("Set the tumour burden and the population mixture across the four antigen groups. Percentages are normalised to 100%.", class = "text-muted small"),
        numericInput("wiz_initial_tumour", "Initial tumour burden (cells)",
          value = s$initial_tumour, min = 1, step = 100),
        layout_columns(
          sliderInput("wiz_pct_A_high", "% A-high", min = 0, max = 100, value = s$pct_A_high),
          sliderInput("wiz_pct_B_high", "% B-high", min = 0, max = 100, value = s$pct_B_high),
          sliderInput("wiz_pct_AB_high", "% A+B-high", min = 0, max = 100, value = s$pct_AB_high),
          sliderInput("wiz_pct_low_negative", "% low/negative escape", min = 0, max = 100, value = s$pct_low_negative)
        ),
        card(card_header("Tumour population preview"), div(class = "p-2", uiOutput("wiz_tumour_preview")))
      ),
      div(
        class = "wiz-step", id = "wiz_step_2",
        h6("Step 2 of 3 — CAR-T strategies", class = "text-muted"),
        p("Total CAR-T dose and the 2v product mix. 2s is a fixed 50/50 single-CAR mix; dCAR is 100% dual-CAR. Tick which strategies to simulate.", class = "text-muted small"),
        numericInput("wiz_dose", "Total CAR-T dose (cells)", value = s$dose, min = 1, step = 10),
        layout_columns(
          sliderInput("wiz_v2_sA", "2v % sA", min = 0, max = 100, value = s$v2_sA),
          sliderInput("wiz_v2_sB", "2v % sB", min = 0, max = 100, value = s$v2_sB),
          sliderInput("wiz_v2_dAB", "2v % dAB", min = 0, max = 100, value = s$v2_dAB)
        ),
        layout_columns(
          card(card_header("2s — 50/50 single-CAR"),
            checkboxInput("wiz_run_2s", "Run this strategy", value = s$run_2s),
            div(class = "p-2", uiOutput("wiz_strat_preview_2s"))),
          card(card_header("dCAR — 100% dual-CAR"),
            checkboxInput("wiz_run_dCAR", "Run this strategy", value = s$run_dCAR),
            div(class = "p-2", uiOutput("wiz_strat_preview_dCAR"))),
          card(card_header("2v — your mix"),
            checkboxInput("wiz_run_2v", "Run this strategy", value = s$run_2v),
            div(class = "p-2", uiOutput("wiz_strat_preview_2v")))
        )
      ),
      div(
        class = "wiz-step", id = "wiz_step_3",
        h6("Step 3 of 3 — Review and run", class = "text-muted"),
        p("Set the simulation scope, review the populations that will be simulated, then run.", class = "text-muted small"),
        card(card_header("Simulation scope"),
          div(class = "p-2",
            layout_columns(
              numericInput("wiz_n_patients", "Virtual patients", value = s$n_patients, min = 1, max = 1000, step = 10),
              numericInput("wiz_horizon_days", "Time horizon (days)", value = s$horizon_days, min = 7, max = 365, step = 1),
              numericInput("wiz_dt_days", "Time step (days)", value = s$dt_days, min = 0.25, max = 7, step = 0.25)
            )
          )
        ),
        uiOutput("wiz_review")
      )
    )
  })

  # Re-renders on step change; contains no inputs, so toggling never resets values.
  output$wizard_step_css <- renderUI({
    step <- wizard_step()
    tags$style(HTML(sprintf(
      ".wiz-step { display: none; }\n#wiz_step_%d { display: block; }", step
    )))
  })

  output$wizard_nav <- renderUI({
    step <- wizard_step()
    back <- if (step > 1) actionButton("wiz_back", "Back", class = "btn-secondary me-2") else NULL
    nxt <- if (step < 3) actionButton("wiz_next", "Next", class = "btn-primary") else NULL
    run_btn <- if (step == 3) actionButton("wiz_run", "Run simulation", class = "btn-success") else NULL
    tagList(back, nxt, run_btn)
  })

  output$wiz_tumour_preview <- renderUI({
    req(input$wiz_initial_tumour)
    preview_table(tumour_preview_df(input))
  })

  output$wiz_strat_preview_2s <- renderUI({
    req(input$wiz_dose)
    preview_table(strategy_preview_df("2s", input))
  })
  output$wiz_strat_preview_dCAR <- renderUI({
    req(input$wiz_dose)
    preview_table(strategy_preview_df("dCAR", input))
  })
  output$wiz_strat_preview_2v <- renderUI({
    req(input$wiz_dose, input$wiz_v2_sA)
    preview_table(strategy_preview_df("2v", input))
  })

  output$wiz_review <- renderUI({
    selected <- c("2s", "dCAR", "2v")[as.logical(c(input$wiz_run_2s, input$wiz_run_dCAR, input$wiz_run_2v))]
    if (length(selected) < 1L) {
      return(p("No strategies selected. Go back to step 2 and tick at least one.", class = "text-danger"))
    }
    p <- wiz_population_params(input)
    rows <- lapply(selected, function(st) {
      comp <- strategy_composition(st, p)
      counts <- initial_cart_counts(st, p, 1)
      data.frame(
        Strategy = st,
        `sA %` = sprintf("%.0f", 100 * comp[["sA"]]),
        `sB %` = sprintf("%.0f", 100 * comp[["sB"]]),
        `dAB %` = sprintf("%.0f", 100 * comp[["dAB"]]),
        `sA cells` = fmt_int(counts[["sA"]]),
        `sB cells` = fmt_int(counts[["sB"]]),
        `dAB cells` = fmt_int(counts[["dAB"]]),
        check.names = FALSE, stringsAsFactors = FALSE
      )
    })
    strat_df <- do.call(rbind, rows)
    scope_df <- data.frame(
      Setting = c("Virtual patients", "Time horizon", "Time step"),
      Value = c(
        fmt_int(input$wiz_n_patients),
        sprintf("%s days", fmt_int(input$wiz_horizon_days)),
        sprintf("%s days", input$wiz_dt_days)
      ),
      stringsAsFactors = FALSE, check.names = FALSE
    )
    tagList(
      card(card_header("Run scope"), div(class = "p-2", preview_table(scope_df))),
      card(card_header("Tumour population"), div(class = "p-2", preview_table(tumour_preview_df(input)))),
      card(card_header(sprintf("Strategies to run (%d)", length(selected))),
        div(class = "p-2", preview_table(strat_df)))
    )
  })

  observeEvent(input$wiz_next, {
    wizard_step(min(wizard_step() + 1L, 3L))
  }, ignoreInit = TRUE)

  observeEvent(input$wiz_back, {
    wizard_step(max(wizard_step() - 1L, 1L))
  }, ignoreInit = TRUE)

  observeEvent(input$wiz_run, {
    selected <- c("2s", "dCAR", "2v")[as.logical(c(input$wiz_run_2s, input$wiz_run_dCAR, input$wiz_run_2v))]
    if (length(selected) < 1L) {
      showNotification("Select at least one strategy to simulate.", type = "error")
      return(invisible(NULL))
    }
    if (sum(c(input$wiz_pct_A_high, input$wiz_pct_B_high, input$wiz_pct_AB_high, input$wiz_pct_low_negative)) <= 0) {
      showNotification("Tumour composition percentages must sum to more than zero.", type = "error")
      return(invisible(NULL))
    }
    if ("2v" %in% selected && sum(c(input$wiz_v2_sA, input$wiz_v2_sB, input$wiz_v2_dAB)) <= 0) {
      showNotification("2v composition percentages must sum to more than zero.", type = "error")
      return(invisible(NULL))
    }

    p <- collect_params(input)
    p$initial_tumour <- input$wiz_initial_tumour
    p$pct_A_high <- input$wiz_pct_A_high
    p$pct_B_high <- input$wiz_pct_B_high
    p$pct_AB_high <- input$wiz_pct_AB_high
    p$pct_low_negative <- input$wiz_pct_low_negative
    p$dose <- input$wiz_dose
    p$v2_sA <- input$wiz_v2_sA
    p$v2_sB <- input$wiz_v2_sB
    p$v2_dAB <- input$wiz_v2_dAB
    p$n_patients <- input$wiz_n_patients
    p$horizon_days <- input$wiz_horizon_days
    p$dt_days <- input$wiz_dt_days
    p$strategies <- selected

    # Persist the wizard configuration so reopening shows the last-used values.
    run_config(list(
      initial_tumour = p$initial_tumour,
      pct_A_high = p$pct_A_high, pct_B_high = p$pct_B_high,
      pct_AB_high = p$pct_AB_high, pct_low_negative = p$pct_low_negative,
      dose = p$dose, v2_sA = p$v2_sA, v2_sB = p$v2_sB, v2_dAB = p$v2_dAB,
      n_patients = p$n_patients, horizon_days = p$horizon_days, dt_days = p$dt_days,
      run_2s = isTRUE(input$wiz_run_2s), run_dCAR = isTRUE(input$wiz_run_dCAR), run_2v = isTRUE(input$wiz_run_2v)
    ))

    removeModal()
    run_current_simulation(p)
  }, ignoreInit = TRUE)

  observeEvent(input$load_saved_data, {
    choices <- run_choices()
    showModal(modalDialog(
      title = "Load saved data",
      size = "m",
      easyClose = TRUE,
      if (length(choices) == 0L) {
        p("No saved runs yet. Run a simulation first - each run is saved automatically.", class = "text-muted")
      } else {
        tagList(
          p("Select a run to load (newest first):", class = "text-muted small"),
          selectInput("history_select", NULL, choices = choices)
        )
      },
      footer = tagList(
        modalButton("Cancel"),
        if (length(choices) > 0L) actionButton("history_load", "Load", class = "btn-primary")
      )
    ))
  })

  observeEvent(input$history_load, {
    req(input$history_select)
    run <- load_run(input$history_select)
    if (is.null(run)) {
      showNotification("Could not load that run (file may have been removed).", type = "error")
      return(invisible(NULL))
    }
    simulation_results(run$results)
    removeModal()
    dur <- suppressWarnings(as.numeric(run$meta$duration_seconds))
    showNotification(sprintf("Loaded %s - %d rows, %.1f s to compute.", input$history_select, nrow(run$results), dur), type = "message")
  }, ignoreInit = TRUE)

  observeEvent(input$dist_preset_default, {
    update_distribution_inputs("default")
  })

  observeEvent(input$dist_preset_sharp, {
    update_distribution_inputs("sharp")
  })

  observeEvent(input$dist_preset_heterogeneous, {
    update_distribution_inputs("heterogeneous")
  })

  observeEvent(input$dist_preset_weak_car, {
    update_distribution_inputs("weak_car")
  })

  output$tumour_plot <- renderPlotly({
    req(simulation_results())
    p <- plot_tumour_burden(simulation_results(), log_scale = input$tumour_log)
    ggplotly(p, tooltip = c("time", "tumour_median", "strategy"), dynamicTicks = TRUE) |>
      config(displaylogo = FALSE)
  })

  output$cart_plot <- renderPlotly({
    req(simulation_results())
    p <- plot_cart_expansion(simulation_results(), log_scale = input$cart_log)
    ggplotly(p, tooltip = c("time", "cart_median", "strategy"), dynamicTicks = TRUE) |>
      config(displaylogo = FALSE)
  })

  observeEvent(input$show_raw_modal, {
    showModal(modalDialog(
      title = "Raw simulation output",
      size = "l",
      easyClose = TRUE,
      DTOutput("raw_table_modal"),
      footer = modalButton("Close")
    ))
  })

  output$raw_table_modal <- renderDT({
    req(simulation_results())
    simulation_results() |>
      head(1000) |>
      mutate(across(where(is.numeric), ~ signif(.x, 4))) |>
      datatable(options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE)
  })

  output$comparison_plot <- renderPlotly({
    req(simulation_results())
    ggplotly(plot_strategy_comparison(simulation_results()),
             tooltip = c("strategy", "clearance_probability")) |>
      config(displaylogo = FALSE)
  })

  output$strategy_table <- renderDT({
    req(simulation_results())
    summarise_strategy(simulation_results()) |>
      mutate(
        clearance_probability = scales::percent(clearance_probability, accuracy = 1),
        median_time_to_clearance = signif(median_time_to_clearance, 3),
        median_observed_time_to_peak = signif(median_observed_time_to_peak, 3),
        median_peak_cart = signif(median_peak_cart, 3),
        median_residual_tumour = signif(median_residual_tumour, 3),
        median_low_negative = signif(median_low_negative, 3)
      ) |>
      datatable(
        options = list(pageLength = 5, dom = "t"),
        rownames = FALSE,
        colnames = c(
          "Clearance" = "clearance_probability",
          "t-clear (d)" = "median_time_to_clearance",
          "t-peak (d)" = "median_observed_time_to_peak",
          "Peak CAR-T" = "median_peak_cart",
          "Resid. tumour" = "median_residual_tumour",
          "Low/neg" = "median_low_negative"
        )
      )
  })

  output$vp_plot <- renderPlotly({
    req(simulation_results())
    p <- plot_virtual_patients(simulation_results(), log_scale = input$vp_log)
    ggplotly(p, tooltip = c("time", "tumour_total", "strategy", "virtual_patient"), dynamicTicks = TRUE) |>
      config(displaylogo = FALSE)
  })

  output$clearance_ci_plot <- renderPlotly({
    req(simulation_results())
    ggplotly(plot_clearance_ci(simulation_results()),
             tooltip = c("strategy", "p_clear", "ci_lower", "ci_upper")) |>
      config(displaylogo = FALSE)
  })

  output$clearance_ci_table <- renderDT({
    req(simulation_results())
    d <- clearance_ci_table(simulation_results()) |>
      mutate(
        p_clear = scales::percent(p_clear, accuracy = 0.1),
        ci = sprintf("%.1f%% – %.1f%%", 100 * ci_lower, 100 * ci_upper)
      ) |>
      select(strategy, n_patients, cleared, p_clear, ci)
    datatable(
      d,
      options = list(dom = "t", ordering = FALSE),
      rownames = FALSE, selection = "none",
      colnames = c("Strategy", "Patients", "Cleared", "P clear", "95% CI")
    ) |>
      formatStyle("strategy", fontWeight = "bold") |>
      formatStyle(c("n_patients", "cleared"), textAlign = "center") |>
      formatStyle("p_clear", textAlign = "center", color = "#198f7a", fontWeight = "bold")
  })

  output$delta_ci_table <- renderDT({
    req(simulation_results())
    d <- paired_bootstrap_delta(simulation_results(), n_boot = 1000) |>
      mutate(
        delta_p_clear = scales::percent(delta_p_clear, accuracy = 0.1),
        ci = sprintf("%.1f%% – %.1f%%", 100 * ci_lower, 100 * ci_upper),
        significant = ifelse(significant, "yes", "no")
      ) |>
      select(comparison, delta_p_clear, ci, significant)
    datatable(
      d,
      options = list(dom = "t", ordering = FALSE),
      rownames = FALSE, selection = "none",
      colnames = c("Contrast", "ΔP clear", "95% CI", "Significant?")
    ) |>
      formatStyle("comparison", fontWeight = "bold") |>
      formatStyle("delta_p_clear", textAlign = "center") |>
      formatStyle("significant", textAlign = "center",
                  backgroundColor = DT::styleEqual(c("yes", "no"), c("#d4edda", "#f1f3f5")),
                  color = DT::styleEqual(c("yes", "no"), c("#155724", "#6c757d")),
                  fontWeight = "bold")
  })

  output$km_plot <- renderPlotly({
    req(simulation_results())
    ggplotly(plot_kaplan_meier(simulation_results()),
             tooltip = c("time", "clearance", "strategy")) |>
      config(displaylogo = FALSE)
  })

  output$mean_ds_plot <- renderPlotly({
    req(simulation_results())
    ggplotly(plot_mean_ds(simulation_results()),
             tooltip = c("time", "median_ds", "strategy")) |>
      config(displaylogo = FALSE)
  })

  output$clone_h_plot <- renderPlotly({
    req(simulation_results())
    ggplotly(plot_clone_diversity(simulation_results(), "clone_h", "Shannon H(t)"),
             tooltip = c("time", "median_metric", "strategy")) |>
      config(displaylogo = FALSE)
  })

  output$clone_d_plot <- renderPlotly({
    req(simulation_results())
    ggplotly(plot_clone_diversity(simulation_results(), "clone_d", "Gini-Simpson D(t)"),
             tooltip = c("time", "median_metric", "strategy")) |>
      config(displaylogo = FALSE)
  })

  output$residual_phenotype_plot <- renderPlotly({
    req(simulation_results())
    ggplotly(plot_residual_phenotype(simulation_results()),
             tooltip = c("strategy", "phenotype", "cells")) |>
      config(displaylogo = FALSE)
  })

  output$default_table <- renderDT({
    datatable(default_parameter_table(defaults), options = list(pageLength = 10), rownames = FALSE)
  })

  output$current_params <- renderDT({
    params <- collect_params(input)
    # The population + run-scope fields live in run_config now (removed from the
    # sidebar), so overlay them here so this table reflects the actual run config.
    cfg <- run_config()
    for (nm in c("initial_tumour", "pct_A_high", "pct_B_high", "pct_AB_high",
                 "pct_low_negative", "dose", "v2_sA", "v2_sB", "v2_dAB",
                 "n_patients", "horizon_days", "dt_days")) {
      params[[nm]] <- cfg[[nm]]
    }
    params$strategies <- paste(c("2s", "dCAR", "2v")[c(cfg$run_2s, cfg$run_dCAR, cfg$run_2v)], collapse = ",")
    data.frame(
      parameter = names(params),
      value = vapply(params, function(x) paste(x, collapse = ", "), character(1)),
      row.names = NULL
    ) |>
      datatable(options = list(pageLength = 20), rownames = FALSE)
  })

  output$distribution_preview <- renderDT({
    params <- collect_params(input)
    distribution_preview_table(params) |>
      datatable(options = list(pageLength = 15), rownames = FALSE)
  })
}

shinyApp(ui, server)
