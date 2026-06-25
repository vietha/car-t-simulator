---
output:
  html_document: default
  word_document: default
---
# CAR-T Shiny Simulator

Exploratory R/Shiny app for comparing dual-antigen CAR-T manufacturing
strategies across a Monte Carlo of virtual patients:

- `2s`: two separate single-CAR products (sA + sB)
- `dCAR`: every cell carries dual A/B recognition (dAB)
- `2v`: mixed A-only, B-only, and dual A/B product

It implements the agent-based model specified in
`../misg2026-car-t/initial_proposal/pitch.tex` and the objectives in
`../REQUIREMENTS.md` and `../PLAN.md`. See `../TODO.md` for status.

## Model: cell-cell agent model (1 agent = 1 cell)

The app uses an **agent-based cell-cell model**: every simulated agent is one
real cell. There is no `weight` column and no representative-particle abstraction
— population totals are integer live-cell counts.

- **Small populations** per virtual patient: `initial_tumour` tumour cells and
  `dose` CAR-T cells (defaults 3000 and 150; E:T ≈ 1:20), each varied per patient
  by a lognormal multiplier. These are *actual cell counts*, so they affect
  runtime (more cells = slower) and are editable in the UI.
- **Per-cell heterogeneity is retained**: each tumour cell carries its own
  Beta-drawn `alphaA`/`alphaB`; each CAR-T cell carries its own `betaA`/`betaB`,
  differentiation `s`, and `clone_id`. Cell-to-cell heterogeneity — the point of
  the dual-antigen comparison — lives at the cell level.
- **Contacts are one cell meeting one cell.** A kill removes one tumour cell
  (not a chunk of mass); division adds one daughter cell (true mitosis, a 2×
  lineage); AICD and contraction remove one effector cell each. Clearance is
  judged on the integer tumour count: `clearance_flag = tumour_total <= clearance_threshold`
  (default 10 cells — an **MRD-negative-style threshold**, ~0.3% of the initial
  ~3000, not literal eradication; the last antigen-escape cells are slowly
  killable, so a small residual is the realistic "complete response" criterion).

**Why not a full per-cell model (10^8–10^11 cells)?** Infeasible interactively.
**Why not the prior representative-chunk model (weighted particles)?** Its
all-or-nothing chunk kill coupled chunk count to the kill-rate calibration
(absolute `P_clear` was chunk-count-sensitive) and the chunk/weight abstraction
was hard to explain. This cell-cell version is transparent — a contact is one
cell — and kills are fine-grained (1 cell), so the lumpiness bias is gone.

**The deliberate simplification (and its consequence):** a small *unweighted*
population cannot reach the realistic in-vivo effector:target ratio (~1:6000) —
that would need ~540,000 tumour cells per 90 effectors. At E:T ≈ 1:20 the
effectors are far more relatively abundant than in reality, so the **absolute
counts and `P_clear` are sim-cell-scale numbers, not real burdens**, and the
kinetic constants are calibrated for this regime. The **strategy *ranking***
(dCAR > 2v > 2s in residual tumour) is the robust deliverable; do not read
absolute `P_clear` as a clinical probability.

### Agent data structure

Each agent is one row of a data frame (`targets` = `initial_tumour` rows,
`effectors` = `dose` founders + daughters). The two populations share only
`alive` (the liveness flag the contact loop filters on); everything else is
type-specific. There is no `weight` column.

**Tumour target cell** (`sample_target_agent`), 4 columns:

| column   | range        | set when | meaning |
|----------|--------------|----------|---------|
| `group`  | factor       | birth    | antigen group: `A_high`, `B_high`, `AB_high`, `low_or_negative` |
| `alphaA` | [0,1] (Beta) | birth    | antigen-A intensity on this cell — fixed for life |
| `alphaB` | [0,1] (Beta) | birth    | antigen-B intensity on this cell — fixed for life |
| `alive`  | logical      | birth    | set `FALSE` when a contact kills it |

The target is passive: born with its antigen profile, it only ever waits to be
killed. `alphaA`/`alphaB` are never reassigned after construction.

**CAR-T effector cell** (`sample_effector_agent`), 10 columns:

| column               | range        | set when          | meaning |
|----------------------|--------------|-------------------|---------|
| `type`               | character    | birth             | `sA` (anti-A), `sB` (anti-B), or `dAB` (dual) |
| `betaA`              | [0,1] (Beta) | birth             | receptor strength for antigen A — fixed for life, inherited by daughters |
| `betaB`              | [0,1] (Beta) | birth             | receptor strength for antigen B — fixed for life |
| `s`                  | [0,1] (Beta) | birth, drifts up  | differentiation/exhaustion marker — the only antigen-driven evolving trait |
| `clone_id`           | integer      | birth             | clonal lineage id (daughters inherit the parent's id) |
| `alive`              | logical      | birth             | `FALSE` on AICD death or contraction death |
| `age_days`           | numeric      | birth (`0`)       | time since birth, +`dt_days` each step (if `use_age_history`) |
| `generation`         | integer      | birth (`0`)       | division-generation depth, +1 for daughters |
| `contacts`           | integer      | birth (`0`)       | engagement counter, +1 each contact (if `use_age_history`) |
| `last_division_time` | numeric      | birth (`-1`)      | time of last mitosis, gates division readiness |

The effector is the active cell, so it carries lineage and history. Of its
traits, only `s` and `contacts` are updated inside the contact loop; `betaA`/
`betaB` are lifelong-fixed identity (only read, never reassigned after birth).
Daughters produced by `split_agent_if_needed` copy the parent's `clone_id`,
`betaA`, `betaB` (clonal inheritance) but reset `age_days`, `contacts`, and
`last_division_time` — and are one full new cell (no fractional weighting).

### Documented consequences (limitations, not bugs)

- Population counts are **integer cell counts**; curves are count-driven with
  genuine 1-cell resolution (no lumpiness).
- **E:T ≈ 1:20 is a simplification of the in-vivo ~1:6000.** Absolute counts
  and `P_clear` are sim-cell-scale and calibration-dependent; the strategy
  *ranking* in residual tumour is the robust endpoint.
- The Poisson contact-count variance adds run-to-run noise proportional to the
  mean; late in a run (small populations) this is proportionally larger, so
  clearance-probability estimates may need more virtual patients to stabilise.
- Per-cell extensions from the pitch (serial killing, finite dwell time,
  additive target damage, swarming) are not represented.
- `R/sim_scaled.R` (a compartment fallback) is retained from the prior version
  but is **not updated to the cell-count semantics** and is not run by the app;
  treat it as a stale reference only.

Code: `R/sim_agent.R` (cell-cell model), `R/plots.R` (analysis + plots),
`R/defaults.R` (calibrated defaults), `app.R` (UI + server).

## Loop structure

The simulator is three nested loops (patients → strategies → time), with a
fourth inner contact loop where all the stochastic kill / divide / die
decisions happen. All logic lives in `run_agent_simulation` and
`simulate_agent_one_strategy` (`R/sim_agent.R`).

![Simulation loop structure](docs/loop_structure.png)

The contact loop always returns to the time-step loop through contraction and
the next step. Only the time-step loop's final-step branch goes to
`bind_rows(rows)`.

Inside one contact (the only place a cell's alive/dead state changes):

![Single-contact decision flow](docs/contact_decision.png)

### Contact budget

How many effector↔target meetings happen each time step is a **mass-action
encounter process over live-cell counts**, not a fixed count. Per step:

```r
target_availability <- n_tgt / (n_eff + n_tgt)
mean_contacts <- kappa * dt_days * n_eff * target_availability
n_contacts  <- min(rpois(1, mean_contacts), n_eff * max_contacts_per_effector * dt_days)
```

- **`kappa`** (default 5) — per-effector-per-day contact rate when targets are
  abundant. Each live effector attempts ~`kappa` encounters per day; the fraction
  that are tumour (vs. wasted effector–effector) encounters is the target
  availability, so the rate falls to zero as tumour is cleared.
- **Poisson draw** — the per-step event count is stochastic, as a discrete-time
  realisation of the `kappa`-driven Gillespie process in `PLAN.md` (an interval
  of a Poisson process holds a Poisson count).
- **`dt`-invariance** — `mean_contacts` scales with `dt_days`, so the total
  contacts over a fixed horizon are stable across `dt` choices.
- **`max_contacts_per_effector`** (default 10) — a **per-effector serial-kill
  ceiling**: each cell can form at most ~`m` contacts per day, set by synapse
  dwell time + migration + post-kill refractory. The cap is
  `n_eff * m * dt_days`. This is both biological and a runtime bound. The cap
  ratio `mean/cap = kappa*availability/m` is `dt`-independent, so *whether the
  cap binds* is stable across `dt`. At the default `kappa = 5` the peak Poisson
  mean is ~5 contacts/effector/day, so a ceiling of 10 rarely binds; it bites
  only when `kappa` is raised toward or above it. The inner loop also breaks
  early if either population is exhausted.
- **Population dependence** — the budget scales with the live **effector count**
  and falls with the live **target count** (via availability). It is recomputed
  every step from the current live counts, so it tracks the populations as they
  shrink and grow.

`kappa` and `max_contacts_per_effector` are empirical calibration constants for
the small-population (E:T ~1:20) regime (see header of `R/sim_agent.R`): tuned so
the rise → peak → contraction → persistence kinetics look realistic, not derived
from a measured encounter rate.

The three outer loops pair the comparison: the same virtual patient (same
tumour, dose multiplier, expansion fold, and rewound RNG stream) is run under
every selected strategy, so the between-strategy ΔP_clear contrast is paired
and patient-level variability cancels — which is what the paired-bootstrap CI
on the Outcomes tab tests.

## Run

From this folder:

```r
shiny::runApp(".")
```

Or from the repository root:

```r
shiny::runApp("challenge-3-car-t-therapy/shiny-simulator")
```

Requires: `shiny`, `bslib`, `ggplot2`, `dplyr`, `tidyr`, `DT`, `plotly`. The app
reads calibration CSVs from `../misg2026-car-t/supplementary/data/`, so run it
from `shiny-simulator/`.

## Tabs

- **Simulation** — interactive plotly plots (Tumour burden, CAR-T population,
  Virtual patients) and a **Results** subtab (clearance-probability bar +
  strategy summary). "Show raw data" (top-right of the tab strip) opens the
  per-step table in a modal.
- **Outcomes** — secondary analyses the spec requires: clearance probability
  with 95% Wilson CI, pairwise ΔP_clear with paired-bootstrap CI, Kaplan-Meier
  clearance, mean differentiation-status trajectory, clonal diversity H(t)/D(t),
  and residual tumour by A/B cross-phenotype. Each plot has an explanatory note.
- **Settings** — collapsible sections for run/agent settings, distribution
  presets, editable Beta distributions for `alpha`/`beta`/`s`, and a
  distribution preview.
- **Help** — full in-app documentation (strategies, model, recognition equation,
  contact chain, modelling notes/limitations, inputs, results, run history).

## Virtual-patient framework

Each run simulates `n_patients` (default 30) virtual patients, and **each
patient is simulated under all three strategies using common random numbers**:
the same tumour-burden multiplier, dose multiplier, and expansion fold are
reused for 2s/dCAR/2v, with the RNG stream restored before each strategy so the
tumour is the same disease across strategies. This makes the between-strategy
contrast ΔP_clear a paired quantity and validates the paired-bootstrap CI.

## Saved runs

Every run auto-saves to `runs/`:
- `run_<timestamp>_results.csv` — the full per-step time series.
- `run_<timestamp>_meta.csv` — all input parameters + start/finish time and
  duration.
- `runs/index.csv` — registry (one row per run).

The newest run auto-loads on app start. **Load Saved Data** (under Run) opens a
modal picker to reload any saved run; a notification confirms the load.

## Documented divergences from the strict pitch baseline

See Help -> "Modelling notes vs. the specification": contraction term
(extension, stochastic cell death), decoupled mitosis, true mitosis (+1 cell,
no daughter weighting), split AICD (`q_K`/`q_M`), common random numbers, and
the cell-cell (1 agent = 1 cell) population model (above).

## Notes

The model is for study-group exploration and order-of-magnitude comparison. It
is not a calibrated clinical prediction tool. See `../TODO.md` for open items
(mainly: sensitivity analysis, parameter importance/identifiability, a few
secondary metrics, and a consolidated limitations section).
