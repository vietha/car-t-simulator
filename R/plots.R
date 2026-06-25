strategy_colours <- c("2s" = "#c58a19", "dCAR" = "#198f7a", "2v" = "#326fb0")

# Shared ggplot theme with compact title / axis / legend fonts so plots read
# cleanly at the sizes used in the app.
sim_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 10, face = "bold"),
      axis.title = ggplot2::element_text(size = 9),
      axis.text = ggplot2::element_text(size = 8),
      legend.title = ggplot2::element_text(size = 9),
      legend.text = ggplot2::element_text(size = 8),
      strip.text = ggplot2::element_text(size = 9)
    )
}

summarise_time_series <- function(results) {
  results |>
    dplyr::group_by(strategy, time) |>
    dplyr::summarise(
      tumour_median = stats::median(tumour_total),
      tumour_lo = stats::quantile(tumour_total, 0.1),
      tumour_hi = stats::quantile(tumour_total, 0.9),
      cart_median = stats::median(cart_total),
      cart_lo = stats::quantile(cart_total, 0.1),
      cart_hi = stats::quantile(cart_total, 0.9),
      .groups = "drop"
    )
}

summarise_strategy <- function(results) {
  final_rows <- results |>
    dplyr::group_by(strategy, virtual_patient) |>
    dplyr::slice_max(time, n = 1, with_ties = FALSE) |>
    dplyr::ungroup()

  peak_rows <- results |>
    dplyr::group_by(strategy, virtual_patient) |>
    dplyr::summarise(
      peak_cart = max(cart_total),
      observed_time_to_peak = time[which.max(cart_total)][1],
      .groups = "drop"
    )

  cleared_rows <- results |>
    dplyr::filter(clearance_flag)
  clearance <- if (nrow(cleared_rows) > 0) {
    cleared_rows |>
      dplyr::group_by(strategy, virtual_patient) |>
      dplyr::summarise(time_to_clearance = min(time), .groups = "drop")
  } else {
    data.frame(strategy = character(), virtual_patient = integer(), time_to_clearance = numeric())
  }

  final_rows |>
    dplyr::left_join(peak_rows, by = c("strategy", "virtual_patient")) |>
    dplyr::left_join(clearance, by = c("strategy", "virtual_patient")) |>
    dplyr::group_by(strategy) |>
    dplyr::summarise(
      clearance_probability = mean(clearance_flag),
      median_time_to_clearance = ifelse(all(is.na(time_to_clearance)), NA_real_, stats::median(time_to_clearance, na.rm = TRUE)),
      median_observed_time_to_peak = stats::median(observed_time_to_peak),
      median_peak_cart = stats::median(peak_cart),
      median_residual_tumour = stats::median(tumour_total),
      median_low_negative = stats::median(tumour_low_negative),
      .groups = "drop"
    )
}

plot_tumour_burden <- function(results, log_scale = TRUE, vline = NULL) {
  summary <- summarise_time_series(results)
  p <- ggplot2::ggplot(summary, ggplot2::aes(x = time, colour = strategy, fill = strategy)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = pmax(tumour_lo, 1), ymax = pmax(tumour_hi, 1)), alpha = 0.14, colour = NA) +
    ggplot2::geom_line(ggplot2::aes(y = pmax(tumour_median, 1)), linewidth = 1.1) +
    ggplot2::scale_colour_manual(values = strategy_colours) +
    ggplot2::scale_fill_manual(values = strategy_colours) +
    ggplot2::labs(x = "Days after infusion", y = "Tumour cells", colour = "Strategy", fill = "Strategy") +
    sim_theme()
  if (!is.null(vline) && is.finite(vline)) {
    p <- p + ggplot2::geom_vline(xintercept = vline, linetype = "dashed", colour = "grey25")
  }
  if (log_scale) {
    p <- p + ggplot2::scale_y_log10(labels = scales::label_number())
  }
  p
}

plot_cart_expansion <- function(results, log_scale = TRUE, vline = NULL) {
  summary <- summarise_time_series(results)
  p <- ggplot2::ggplot(summary, ggplot2::aes(x = time, colour = strategy, fill = strategy)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = pmax(cart_lo, 1), ymax = pmax(cart_hi, 1)), alpha = 0.14, colour = NA) +
    ggplot2::geom_line(ggplot2::aes(y = pmax(cart_median, 1)), linewidth = 1.1) +
    ggplot2::scale_colour_manual(values = strategy_colours) +
    ggplot2::scale_fill_manual(values = strategy_colours) +
    ggplot2::labs(x = "Days after infusion", y = "CAR-T cells", colour = "Strategy", fill = "Strategy") +
    sim_theme()
  if (!is.null(vline) && is.finite(vline)) {
    p <- p + ggplot2::geom_vline(xintercept = vline, linetype = "dashed", colour = "grey25")
  }
  if (log_scale) {
    p <- p + ggplot2::scale_y_log10(labels = scales::label_number())
  }
  p
}

plot_strategy_comparison <- function(results) {
  summary <- summarise_strategy(results)
  summary$strategy <- factor(summary$strategy, levels = rev(summary$strategy))
  ggplot2::ggplot(summary, ggplot2::aes(x = clearance_probability, y = strategy, fill = strategy)) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::scale_fill_manual(values = strategy_colours) +
    ggplot2::scale_x_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(x = "Clearance probability", y = "Strategy", fill = "Strategy") +
    sim_theme() +
    ggplot2::theme(legend.position = "none")
}

plot_virtual_patients <- function(results, max_patients = 35, log_scale = TRUE, vline = NULL) {
  keep <- unique(results$virtual_patient)[seq_len(min(max_patients, length(unique(results$virtual_patient))))]
  filtered <- results[results$virtual_patient %in% keep, ]
  p <- ggplot2::ggplot(filtered, ggplot2::aes(x = time, y = pmax(tumour_total, 1), group = interaction(strategy, virtual_patient), colour = strategy)) +
    ggplot2::geom_line(alpha = 0.22) +
    ggplot2::scale_colour_manual(values = strategy_colours) +
    ggplot2::labs(x = "Days after infusion", y = "Tumour cells", colour = "Strategy") +
    sim_theme()
  if (!is.null(vline) && is.finite(vline)) {
    p <- p + ggplot2::geom_vline(xintercept = vline, linetype = "dashed", colour = "grey25")
  }
  if (log_scale) {
    p <- p + ggplot2::scale_y_log10(labels = scales::label_number())
  }
  p
}

# ---------------------------------------------------------------------------
# Secondary outcomes required by the proposal / REQUIREMENTS.md:
#   - clearance probability with Wilson-score CI (per strategy)
#   - pairwise Delta P_clear with paired-bootstrap CI (shared virtual patients)
#   - Kaplan-Meier of time-to-clearance by strategy
#   - mean differentiation status (s) trajectory
#   - clonal diversity H(t) (Shannon) and D(t) (Gini-Simpson) from clone_id
#   - residual tumour decomposed by A/B cross-phenotype
# The new columns (mean_ds, clone_h, clone_d, tumour_ApBp/ApBm/AmBp/AmBm) are
# absent from results saved before these were recorded, so each accessor guards
# on column presence and degrades to a placeholder message.
# ---------------------------------------------------------------------------

has_col <- function(results, col) {
  is.data.frame(results) && nrow(results) > 0L && col %in% names(results)
}

placeholder_plot <- function(message) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = message, size = 4) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::theme_void()
}

final_rows <- function(results) {
  results |>
    dplyr::group_by(strategy, virtual_patient) |>
    dplyr::slice_max(time, n = 1, with_ties = FALSE) |>
    dplyr::ungroup()
}

# Per-strategy snapshot at a chosen day: take each patient's last recorded state
# at or before that day and summarise (median across patients).
day_snapshot_table <- function(results, day) {
  if (is.null(results) || nrow(results) == 0L) return(data.frame())
  sub <- results[results$time <= day, , drop = FALSE]
  if (nrow(sub) == 0L) return(data.frame())
  # last recorded state per (strategy, patient) at or before `day`
  last_idx <- tapply(seq_len(nrow(sub)), paste(sub$strategy, sub$virtual_patient),
                     function(i) i[which.max(sub$time[i])])
  sub <- sub[as.integer(last_idx), , drop = FALSE]
  strategies <- unique(sub$strategy)
  has_mean_ds <- "mean_ds" %in% names(sub)
  has_clone_h <- "clone_h" %in% names(sub)
  has_clone_d <- "clone_d" %in% names(sub)
  do.call(rbind, lapply(strategies, function(st) {
    g <- sub[sub$strategy == st, , drop = FALSE]
    row <- data.frame(
      strategy = st,
      day = day,
      median_tumour = stats::median(g$tumour_total),
      median_cart = stats::median(g$cart_total),
      median_kills = stats::median(g$kills),
      median_aicd = stats::median(g$aicd_events),
      pct_cleared_by_day = mean(g$clearance_flag),
      check.names = FALSE
    )
    if (has_mean_ds) row$median_mean_ds <- stats::median(g$mean_ds, na.rm = TRUE)
    if (has_clone_h) row$median_clone_h <- stats::median(g$clone_h)
    if (has_clone_d) row$median_clone_d <- stats::median(g$clone_d)
    row
  }))
}

wilson_ci <- function(k, n, conf_level = 0.95) {
  if (is.null(n) || n == 0) return(c(estimate = NA_real_, lower = NA_real_, upper = NA_real_))
  z <- stats::qnorm((1 + conf_level) / 2)
  p <- k / n
  denom <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / denom
  half <- (z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / denom
  c(estimate = p, lower = max(0, centre - half), upper = min(1, centre + half))
}

clearance_ci_table <- function(results) {
  final_rows(results) |>
    dplyr::group_by(strategy) |>
    dplyr::summarise(
      n_patients = dplyr::n(),
      cleared = sum(clearance_flag),
      p_clear = mean(clearance_flag),
      ci_lower = wilson_ci(sum(clearance_flag), dplyr::n())[["lower"]],
      ci_upper = wilson_ci(sum(clearance_flag), dplyr::n())[["upper"]],
      .groups = "drop"
    )
}

plot_clearance_ci <- function(results) {
  summary <- clearance_ci_table(results)
  ggplot2::ggplot(summary, ggplot2::aes(x = strategy, y = p_clear, colour = strategy)) +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = ci_lower, ymax = ci_upper), size = 0.9, linewidth = 0.9) +
    ggplot2::scale_colour_manual(values = strategy_colours) +
    ggplot2::scale_y_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(
      x = "Strategy", y = "Clearance probability (95% Wilson CI)",
      colour = "Strategy", title = "P_clear with 95% Wilson-score CI"
    ) +
    sim_theme() +
    ggplot2::theme(legend.position = "none")
}

paired_bootstrap_delta <- function(results, n_boot = 1000, conf_level = 0.95) {
  wide <- final_rows(results) |>
    dplyr::select(strategy, virtual_patient, clearance_flag) |>
    tidyr::pivot_wider(names_from = strategy, values_from = clearance_flag)
  strategies <- setdiff(colnames(wide), "virtual_patient")
  strategies <- sort(strategies)
  n <- nrow(wide)
  pairs <- utils::combn(strategies, 2, simplify = FALSE)
  rows <- vector("list", length(pairs))
  for (i in seq_along(pairs)) {
    a <- pairs[[i]][1]
    b <- pairs[[i]][2]
    point <- mean(wide[[a]]) - mean(wide[[b]])
    if (n > 0 && n_boot > 0) {
      boot <- vapply(seq_len(n_boot), function(j) {
        idx <- sample.int(n, replace = TRUE)
        mean(wide[[a]][idx]) - mean(wide[[b]][idx])
      }, numeric(1))
      lo <- stats::quantile(boot, (1 - conf_level) / 2)
      hi <- stats::quantile(boot, 1 - (1 - conf_level) / 2)
    } else {
      lo <- NA_real_; hi <- NA_real_
    }
    rows[[i]] <- data.frame(
      comparison = paste0("ΔP_clear(", a, " - ", b, ")"),
      delta_p_clear = point,
      ci_lower = unname(lo),
      ci_upper = unname(hi),
      significant = unname(lo) > 0 | unname(hi) < 0,
      n_boot = n_boot,
      stringsAsFactors = FALSE
    )
  }
  dplyr::bind_rows(rows)
}

kaplan_meier_clearance <- function(times, events) {
  times <- as.numeric(times)
  events <- as.integer(events)
  ord <- order(times)
  times <- times[ord]
  events <- events[ord]
  event_times <- sort(unique(times[events == 1]))
  if (length(event_times) == 0L) {
    return(data.frame(time = c(0, max(times)), clearance = c(0, 0)))
  }
  n_at_risk <- vapply(event_times, function(t) sum(times >= t), integer(1))
  n_events <- vapply(event_times, function(t) sum(events[times == t]), integer(1))
  surv <- cumprod(1 - n_events / n_at_risk)
  clearance <- 1 - surv
  data.frame(time = c(0, event_times), clearance = c(0, clearance))
}

plot_kaplan_meier <- function(results) {
  horizon <- max(results$time)
  per_patient <- results |>
    dplyr::group_by(strategy, virtual_patient) |>
    dplyr::summarise(
      cleared = any(clearance_flag),
      time_to_clearance = if (any(clearance_flag)) min(.data$time[.data$clearance_flag]) else horizon,
      .groups = "drop"
    )
  km <- per_patient |>
    dplyr::group_by(strategy) |>
    dplyr::group_modify(~ kaplan_meier_clearance(.x$time_to_clearance, as.integer(.x$cleared))) |>
    dplyr::ungroup()
  ggplot2::ggplot(km, ggplot2::aes(x = time, y = clearance, colour = strategy)) +
    ggplot2::geom_step(linewidth = 1.1) +
    ggplot2::scale_colour_manual(values = strategy_colours) +
    ggplot2::scale_y_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(
      x = "Days after infusion", y = "Cumulative clearance probability",
      colour = "Strategy", title = "Kaplan-Meier clearance (censored at horizon)"
    ) +
    sim_theme()
}

plot_mean_ds <- function(results) {
  if (!has_col(results, "mean_ds")) return(placeholder_plot("mean_ds not recorded in this result set."))
  summary <- results |>
    dplyr::filter(is.finite(.data$mean_ds)) |>
    dplyr::group_by(strategy, time) |>
    dplyr::summarise(
      median_ds = stats::median(.data$mean_ds),
      lo = stats::quantile(.data$mean_ds, 0.1),
      hi = stats::quantile(.data$mean_ds, 0.9),
      .groups = "drop"
    )
  ggplot2::ggplot(summary, ggplot2::aes(x = time, y = median_ds, colour = strategy, fill = strategy)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.14, colour = NA) +
    ggplot2::geom_line(linewidth = 1.1) +
    ggplot2::scale_colour_manual(values = strategy_colours) +
    ggplot2::scale_fill_manual(values = strategy_colours) +
    ggplot2::labs(
      x = "Days after infusion", y = "Mean differentiation status s (median across patients)",
      colour = "Strategy", fill = "Strategy",
      title = "Effector differentiation-status trajectory"
    ) +
    sim_theme()
}

plot_clone_diversity <- function(results, metric = c("clone_h", "clone_d"),
                                 label = c("Shannon H(t)", "Gini-Simpson D(t)")) {
  metric <- match.arg(metric)
  label <- match.arg(label)
  if (!has_col(results, metric)) return(placeholder_plot(paste(metric, "not recorded in this result set.")))
  summary <- results |>
    dplyr::group_by(strategy, time) |>
    dplyr::summarise(
      median_metric = stats::median(.data[[metric]]),
      lo = stats::quantile(.data[[metric]], 0.1),
      hi = stats::quantile(.data[[metric]], 0.9),
      .groups = "drop"
    )
  ggplot2::ggplot(summary, ggplot2::aes(x = time, y = median_metric, colour = strategy, fill = strategy)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.14, colour = NA) +
    ggplot2::geom_line(linewidth = 1.1) +
    ggplot2::scale_colour_manual(values = strategy_colours) +
    ggplot2::scale_fill_manual(values = strategy_colours) +
    ggplot2::labs(
      x = "Days after infusion", y = label, colour = "Strategy", fill = "Strategy",
      title = paste("Clonal diversity:", label)
    ) +
    sim_theme()
}

plot_residual_phenotype <- function(results) {
  cols <- c("tumour_ApBp", "tumour_ApBm", "tumour_AmBp", "tumour_AmBm")
  if (!all(vapply(cols, function(c) has_col(results, c), logical(1)))) {
    return(placeholder_plot("Cross-phenotype residual columns not recorded in this result set."))
  }
  summary <- final_rows(results) |>
    dplyr::group_by(strategy) |>
    dplyr::summarise(
      `A+ B+` = stats::median(.data$tumour_ApBp),
      `A+ B-` = stats::median(.data$tumour_ApBm),
      `A- B+` = stats::median(.data$tumour_AmBp),
      `A- B-` = stats::median(.data$tumour_AmBm),
      .groups = "drop"
    ) |>
    tidyr::pivot_longer(-strategy, names_to = "phenotype", values_to = "cells")
  ggplot2::ggplot(summary, ggplot2::aes(x = strategy, y = pmax(cells, 1), fill = phenotype)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::scale_y_log10(labels = scales::label_number()) +
    ggplot2::labs(
      x = "Strategy", y = "Residual tumour cells (median across patients, log scale)",
      fill = "Antigen phenotype",
      title = "Residual tumour by A/B cross-phenotype at horizon"
    ) +
    sim_theme()
}
