make_quarterly_exposure <- function(
    data,
    prefix,
    max_lag = 39L
) {
  if (max_lag %% 3L != 0L) {
    stop("max_lag must be divisible by 3.")
  }

  # Find and numerically order monthly variables
  cols <- grep(
    paste0("^", prefix, "[0-9]+$"),
    names(data),
    value = TRUE
  )

  lags <- as.integer(sub(".*_month_", "", cols))
  ord <- order(lags)

  cols <- cols[ord]
  lags <- lags[ord]

  missing_lags <- setdiff(seq_len(max_lag), lags)

  if (length(missing_lags) > 0L) {
    stop(
      "Missing monthly lags: ",
      paste(missing_lags, collapse = ", ")
    )
  }

  # Keep months 1:max_lag in the correct order
  monthly <- as.matrix(
    data[cols[match(seq_len(max_lag), lags)]]
  )

  quarter_starts <- seq.int(
    from = 1L,
    to = max_lag,
    by = 3L
  )

  # Total number of events in each three-month block
  quarterly_total <- vapply(
    quarter_starts,
    function(start) {
      rowSums(
        monthly[, start:(start + 2L), drop = FALSE],
        na.rm = FALSE
      )
    },
    numeric(nrow(data))
  )

  # Number of months with at least one event: 0, 1, 2, or 3
  quarterly_persistence <- vapply(
    quarter_starts,
    function(start) {
      rowSums(
        monthly[, start:(start + 2L), drop = FALSE] > 0,
        na.rm = FALSE
      )
    },
    numeric(nrow(data))
  )

  block_names <- sprintf(
    "months_%02d_%02d",
    quarter_starts,
    quarter_starts + 2L
  )

  colnames(quarterly_total) <- block_names
  colnames(quarterly_persistence) <- block_names

  list(
    total = quarterly_total,

    # Recommended primary exposure
    log_total = log1p(quarterly_total),

    # Alternative persistence exposure, ranging from 0 to 3
    persistence = quarterly_persistence,

    # End: 2, 5, 8, ...
    lag = quarter_starts + 2L
  )
}

make_tensor_wce_data <- function(
    fit,
    effects,
    moderator_values = c(-1, 0, 1),
    lag_values,
    lag_display = lag_values,
    lag_variable = "L",
    reference_values = list(),
    conf_level = 0.95,
    unconditional = TRUE
) {
  required <- c("exposure", "by", "moderator")
  if (!inherits(fit, "gam")) stop("fit must inherit from class 'gam'.")
  if (!is.data.frame(effects) || !all(required %in% names(effects))) {
    stop("effects must contain: exposure, by, moderator.")
  }
  if (!is.numeric(moderator_values) || length(moderator_values) == 0L ||
      any(!is.finite(moderator_values))) {
    stop("moderator_values must be finite numeric values.")
  }
  if (!is.numeric(lag_values) || any(!is.finite(lag_values)) ||
      length(lag_values) == 0L) {
    stop("lag_values must contain finite numeric values.")
  }
  if (!is.numeric(lag_display) || any(!is.finite(lag_display)) ||
      length(lag_display) != length(lag_values)) {
    stop("lag_display must match lag_values.")
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("conf_level must be between 0 and 1.")
  }
  if (!is.logical(unconditional) || length(unconditional) != 1L ||
      is.na(unconditional)) {
    stop("unconditional must be TRUE or FALSE.")
  }

  effects <- as.data.frame(effects, stringsAsFactors = FALSE)
  effects[required] <- lapply(effects[required], as.character)
  if (nrow(effects) == 0L || anyNA(effects[required]) ||
      any(!nzchar(unlist(effects[required])))) {
    stop("effects must contain at least one complete mapping.")
  }

  model_frame <- stats::model.frame(fit)
  response <- attr(stats::terms(fit), "response")
  predictors <- names(model_frame)
  if (!is.null(response) && response > 0L) predictors <- predictors[-response]

  controlled <- unique(c(lag_variable, effects$by, effects$moderator))
  missing <- setdiff(controlled, predictors)
  if (length(missing)) {
    stop("Variables missing from model: ", paste(missing, collapse = ", "), ".")
  }
  if (!is.list(reference_values) ||
      (length(reference_values) > 0L &&
       (is.null(names(reference_values)) || any(!nzchar(names(reference_values))))) ||
      length(setdiff(names(reference_values), predictors))) {
    stop("reference_values must be a named list of model predictors.")
  }
  if (length(intersect(names(reference_values), controlled))) {
    stop("reference_values cannot override lag, exposure, or moderator variables.")
  }

  n_lags <- length(lag_values)
  newdata <- data.frame(row.names = seq_len(n_lags))
  for (variable in predictors) {
    observed <- model_frame[[variable]]
    newdata[[variable]] <- if (is.matrix(observed)) {
      rep(0, n_lags)
    } else if (is.factor(observed)) {
      factor(
        rep(levels(observed)[1], n_lags),
        levels = levels(observed),
        ordered = is.ordered(observed)
      )
    } else if (is.numeric(observed)) {
      rep(mean(observed, na.rm = TRUE), n_lags)
    } else {
      rep(observed[which(!is.na(observed))[1]], n_lags)
    }
  }

  for (variable in names(reference_values)) {
    observed <- model_frame[[variable]]
    value <- reference_values[[variable]]
    if (length(value) != 1L || is.na(value)) {
      stop("Each reference value must be one non-missing value.")
    }
    if (is.factor(observed) && !as.character(value) %in% levels(observed)) {
      stop("Invalid factor level for ", variable, ".")
    }
    newdata[[variable]] <- if (is.factor(observed)) {
      factor(
        rep(as.character(value), n_lags),
        levels = levels(observed),
        ordered = is.ordered(observed)
      )
    } else {
      rep(value, n_lags)
    }
  }
  newdata[[lag_variable]] <- lag_values
  for (variable in unique(c(effects$by, effects$moderator))) {
    newdata[[variable]] <- 0
  }

  coefficients <- stats::coef(fit)
  covariance <- stats::vcov(fit, unconditional = unconditional)
  critical <- stats::qnorm(1 - (1 - conf_level) / 2)
  results <- vector("list", nrow(effects) * length(moderator_values))
  result_index <- 0L

  for (effect_index in seq_len(nrow(effects))) {
    by_variable <- effects$by[effect_index]
    moderator_variable <- effects$moderator[effect_index]
    smooth_index <- which(vapply(
      fit$smooth,
      function(smooth) {
        identical(as.character(smooth$by), by_variable) &&
          length(smooth$term) == 2L &&
          setequal(as.character(smooth$term), c(lag_variable, moderator_variable))
      },
      logical(1)
    ))
    if (length(smooth_index) != 1L) {
      stop("Expected one tensor smooth for by = '", by_variable,
           "' and moderator = '", moderator_variable, "'.")
    }

    smooth <- fit$smooth[[smooth_index]]
    coefficient_index <- seq.int(smooth$first.para, smooth$last.para)

    for (moderator_value in moderator_values) {
      result_index <- result_index + 1L
      prediction_data <- newdata
      prediction_data[[by_variable]] <- 1
      prediction_data[[moderator_variable]] <- moderator_value

      design <- stats::predict(fit, newdata = prediction_data, type = "lpmatrix")[
        , coefficient_index, drop = FALSE
      ]
      estimate <- drop(design %*% coefficients[coefficient_index])
      variance <- rowSums(
        (design %*% covariance[coefficient_index, coefficient_index, drop = FALSE]) *
          design
      )
      se <- sqrt(pmax(variance, 0))

      results[[result_index]] <- data.frame(
        lag = lag_values,
        lag_display = lag_display,
        exposure = effects$exposure[effect_index],
        moderator_value = moderator_value,
        estimate = estimate,
        se = se,
        lower = estimate - critical * se,
        upper = estimate + critical * se,
        stringsAsFactors = FALSE
      )
    }
  }

  output <- do.call(rbind, results)
  rownames(output) <- NULL
  if (requireNamespace("tibble", quietly = TRUE)) tibble::as_tibble(output) else output
}

make_wce_data <- function(
    fit,
    effects,
    lag_values,
    lag_display = lag_values,
    lag_variable = "L",
    reference_values = list(),
    conf_level = 0.95,
    unconditional = TRUE
) {
  if (!inherits(fit, "gam")) {
    stop("fit must inherit from class 'gam'.")
  }

  required_effect_columns <- c("exposure", "by")
  if (!is.data.frame(effects) ||
      !all(required_effect_columns %in% names(effects))) {
    stop(
      "effects must be a data frame with columns: ",
      paste(required_effect_columns, collapse = ", "),
      "."
    )
  }

  effects <- as.data.frame(effects, stringsAsFactors = FALSE)
  effects[required_effect_columns] <- lapply(
    effects[required_effect_columns],
    as.character
  )

  if (nrow(effects) == 0L ||
      anyNA(effects[required_effect_columns]) ||
      any(!nzchar(unlist(effects[required_effect_columns])))) {
    stop("effects must contain at least one complete, non-empty mapping.")
  }
  if (anyDuplicated(effects$exposure)) {
    stop("effects$exposure must contain unique labels.")
  }
  if (anyDuplicated(effects$by)) {
    stop("effects$by must identify unique smooths.")
  }

  if (!is.numeric(lag_values) || length(lag_values) == 0L ||
      any(!is.finite(lag_values))) {
    stop("lag_values must contain finite numeric values.")
  }
  if (!is.numeric(lag_display) || any(!is.finite(lag_display)) ||
      length(lag_display) != length(lag_values)) {
    stop("lag_display must be finite numeric values matching lag_values.")
  }
  if (!is.character(lag_variable) || length(lag_variable) != 1L ||
      is.na(lag_variable) || !nzchar(lag_variable)) {
    stop("lag_variable must be one non-empty variable name.")
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("conf_level must be one number strictly between 0 and 1.")
  }
  if (!is.logical(unconditional) || length(unconditional) != 1L ||
      is.na(unconditional)) {
    stop("unconditional must be TRUE or FALSE.")
  }
  if (!is.list(reference_values)) {
    stop("reference_values must be a named list.")
  }
  if (length(reference_values) > 0L &&
      (is.null(names(reference_values)) ||
       anyNA(names(reference_values)) ||
       any(!nzchar(names(reference_values))))) {
    stop("reference_values must be a named list.")
  }

  model_frame <- stats::model.frame(fit)
  response_index <- attr(stats::terms(fit), "response")
  predictor_names <- names(model_frame)
  if (!is.null(response_index) && response_index > 0L) {
    predictor_names <- predictor_names[-response_index]
  }

  required_predictors <- unique(c(lag_variable, effects$by))
  missing_predictors <- setdiff(required_predictors, predictor_names)
  if (length(missing_predictors) > 0L) {
    stop(
      "Variables missing from the fitted model frame: ",
      paste(missing_predictors, collapse = ", "),
      "."
    )
  }

  unknown_references <- setdiff(names(reference_values), predictor_names)
  if (length(unknown_references) > 0L) {
    stop(
      "reference_values contains variables not used by the model: ",
      paste(unknown_references, collapse = ", "),
      "."
    )
  }
  controlled_variables <- unique(c(lag_variable, effects$by))
  controlled_references <- intersect(names(reference_values), controlled_variables)
  if (length(controlled_references) > 0L) {
    stop(
      "reference_values cannot override controlled variables: ",
      paste(controlled_references, collapse = ", "),
      "."
    )
  }

  smooth_by <- vapply(
    fit$smooth,
    function(x) {
      if (is.null(x$by) || length(x$by) != 1L) {
        NA_character_
      } else {
        as.character(x$by)
      }
    },
    character(1)
  )

  smooth_counts <- vapply(
    effects$by,
    function(x) sum(smooth_by == x, na.rm = TRUE),
    integer(1)
  )
  invalid_smooths <- effects$by[smooth_counts != 1L]
  if (length(invalid_smooths) > 0L) {
    details <- paste0(
      invalid_smooths,
      " (found ",
      smooth_counts[invalid_smooths],
      ")"
    )
    stop(
      "Expected exactly one smooth for each requested by variable: ",
      paste(details, collapse = ", "),
      "."
    )
  }

  n_lags <- length(lag_values)
  newdata_template <- data.frame(row.names = seq_len(n_lags))

  for (variable in predictor_names) {
    observed <- model_frame[[variable]]

    if (is.matrix(observed)) {
      value <- rep(0, n_lags)
    } else if (is.factor(observed)) {
      if (length(levels(observed)) == 0L) {
        stop("Factor predictor has no levels: ", variable, ".")
      }
      value <- factor(
        rep(levels(observed)[1], n_lags),
        levels = levels(observed),
        ordered = is.ordered(observed)
      )
    } else if (is.numeric(observed)) {
      observed_mean <- mean(observed, na.rm = TRUE)
      if (!is.finite(observed_mean)) {
        stop("Cannot derive a reference value for predictor: ", variable, ".")
      }
      value <- rep(observed_mean, n_lags)
    } else {
      first_valid <- which(!is.na(observed))[1]
      if (is.na(first_valid)) {
        stop("Cannot derive a reference value for predictor: ", variable, ".")
      }
      value <- rep(observed[first_valid], n_lags)
    }

    newdata_template[[variable]] <- value
  }

  for (variable in names(reference_values)) {
    observed <- model_frame[[variable]]
    reference <- reference_values[[variable]]

    if (length(reference) != 1L || is.na(reference)) {
      stop("Each reference value must be one non-missing value: ", variable, ".")
    }

    if (is.factor(observed)) {
      reference <- as.character(reference)
      if (!reference %in% levels(observed)) {
        stop(
          "Invalid factor level for ",
          variable,
          ": ",
          reference,
          "."
        )
      }
      newdata_template[[variable]] <- factor(
        rep(reference, n_lags),
        levels = levels(observed),
        ordered = is.ordered(observed)
      )
    } else {
      newdata_template[[variable]] <- rep(reference, n_lags)
    }
  }

  newdata_template[[lag_variable]] <- lag_values
  for (variable in effects$by) {
    newdata_template[[variable]] <- 0
  }

  covariance <- stats::vcov(fit, unconditional = unconditional)
  coefficients <- stats::coef(fit)
  critical_value <- stats::qnorm(1 - (1 - conf_level) / 2)
  results <- vector("list", nrow(effects))

  for (effect_index in seq_len(nrow(effects))) {
    by_variable <- effects$by[effect_index]
    smooth_index <- which(smooth_by == by_variable)
    coefficient_indices <- seq.int(
      fit$smooth[[smooth_index]]$first.para,
      fit$smooth[[smooth_index]]$last.para
    )

    prediction_data <- newdata_template
    prediction_data[[by_variable]] <- 1
    linear_predictor_matrix <- stats::predict(
      fit,
      newdata = prediction_data,
      type = "lpmatrix"
    )
    effect_matrix <- linear_predictor_matrix[
      , coefficient_indices, drop = FALSE
    ]
    effect_coefficients <- coefficients[coefficient_indices]
    effect_covariance <- covariance[
      coefficient_indices, coefficient_indices, drop = FALSE
    ]

    estimate <- drop(effect_matrix %*% effect_coefficients)
    variance <- rowSums(
      (effect_matrix %*% effect_covariance) * effect_matrix
    )
    standard_error <- sqrt(pmax(variance, 0))

    results[[effect_index]] <- data.frame(
      lag = lag_values,
      lag_display = lag_display,
      exposure = effects$exposure[effect_index],
      estimate = estimate,
      se = standard_error,
      lower = estimate - critical_value * standard_error,
      upper = estimate + critical_value * standard_error,
      stringsAsFactors = FALSE
    )
  }

  output <- do.call(rbind, results)
  rownames(output) <- NULL

  if (requireNamespace("tibble", quietly = TRUE)) {
    output <- tibble::as_tibble(output)
  }

  output
}

# Draw or save the plot and return the ggplot object invisibly.
# Give output_file a .png or .pdf extension. Sizes are in inches.
plot_base_conflict_lag_curves <- function(remote_fit, battles_fit, civilians_fit,
                                         conf_level = 0.95, output_file = NULL,
                                         width = 6.25, height = 2.65, dpi = 600) {
  fits <- list(remote_fit, battles_fit, civilians_fit)
  by_variables <- c("E_R", "E_B", "E_C")
  labels <- c("Explosions/remote violence", "Battles", "Violence against civilians")
  lag_limits <- range(stats::model.frame(remote_fit)$L)
  lag_grid <- seq(lag_limits[1], lag_limits[2], by = 0.05)
  tick_lags <- seq(lag_limits[1], lag_limits[2], by = 4)

  curves <- Map(function(fit, by_variable, label) {
    make_wce_data(
      fit,
      effects = data.frame(exposure = label, by = by_variable),
      lag_values = lag_grid,
      lag_display = 3 * (lag_grid - 0.5),
      conf_level = conf_level,
      unconditional = FALSE
    )
  }, fits, by_variables, labels)

  plot_data <- do.call(rbind, curves)
  plot_data$exposure <- factor(plot_data$exposure, levels = labels)
  axis_color <- "#6D7A82"
  ink <- "#24323D"

  plot <- ggplot2::ggplot(
    plot_data, ggplot2::aes(x = lag_display, y = estimate)
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = lower, ymax = upper), fill = "#DDE9F0"
    ) +
    ggplot2::geom_hline(
      yintercept = 0, linetype = "dashed", color = axis_color, linewidth = 0.35
    ) +
    ggplot2::geom_line(color = "#275773", linewidth = 0.65) +
    ggplot2::facet_wrap(~ exposure, nrow = 1, scales = "free_y") +
    ggplot2::scale_x_continuous(
      limits = 3 * (lag_limits - c(1, 0)),
      breaks = 3 * (tick_lags - 0.5),
      labels = paste( (3 * (tick_lags)) - 2, 3 * tick_lags, sep = "-"),
      expand = ggplot2::expansion(mult = 0)
    ) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.06)) +
    ggplot2::labs(x = "Months before survey", y = "Conflict exposure weights") +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(
      axis.text = ggplot2::element_text(color = ink),
      axis.title = ggplot2::element_text(color = ink),
      axis.line = ggplot2::element_line(color = axis_color, linewidth = 0.3),
      axis.ticks = ggplot2::element_line(color = axis_color, linewidth = 0.3),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(color = ink)
    )

  if (!is.null(output_file)) {
    if (!is.character(output_file) || length(output_file) != 1L ||
        is.na(output_file) || !nzchar(output_file)) {
      stop("output_file must be a single file path.")
    }
    extension <- tolower(tools::file_ext(output_file))
    if (!extension %in% c("png", "pdf")) {
      stop("output_file must end in .png or .pdf.")
    }
    positive_number <- function(value) {
      is.numeric(value) && length(value) == 1L && is.finite(value) && value > 0
    }
    if (!positive_number(width) || !positive_number(height)) {
      stop("width and height must be positive numbers in inches.")
    }
    if (extension == "png" && !positive_number(dpi)) {
      stop("dpi must be a positive number.")
    }

    dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(
      filename = output_file, plot = plot, device = extension,
      width = width, height = height, units = "in",
      dpi = if (extension == "png") dpi else 300, bg = "white"
    )
  } else {
    print(plot)
  }

  invisible(plot)
}

# Label quarterly lag l as the months it covers: 1 -> "1-3", 13 -> "37-39".
lag_months <- function(lag) {
  paste0(3 * lag - 2, "-", 3 * lag)
}

# Estimated weight and 95% CI for every quarterly lag of one exposure smooth.
lag_weights <- function(fit, by, exposure = by) {
  lags <- seq_len(ncol(stats::model.frame(fit)$L))

  make_wce_data(
    fit,
    effects = data.frame(exposure = exposure, by = by),
    lag_values = lags,
    unconditional = FALSE
  ) %>%
    mutate(months = lag_months(lag), .after = lag) %>%
    select(-lag_display)
}

# Difference in tensor-smooth lag weights between two moderator values
# (values[2] minus values[1]) at every quarterly lag, with 95% CI.
# All other predictors are held equal, so only the tensor term differs.
moderator_contrast <- function(fit, by, moderator, values = c(-1, 1)) {
  lags <- seq_len(ncol(stats::model.frame(fit)$L))

  lpmatrix_at <- function(value) {
    newdata <- stats::model.frame(fit)[rep(1, length(lags)), ]
    newdata$L <- lags
    newdata[[by]] <- 1
    newdata[[moderator]] <- value
    stats::predict(fit, newdata = newdata, type = "lpmatrix")
  }

  difference <- lpmatrix_at(values[2]) - lpmatrix_at(values[1])
  estimate <- drop(difference %*% stats::coef(fit))
  se <- sqrt(rowSums((difference %*% stats::vcov(fit)) * difference))

  tibble(
    lag = lags,
    months = lag_months(lags),
    estimate = estimate,
    se = se,
    lower = estimate - 1.96 * se,
    upper = estimate + 1.96 * se
  )
}

# Parametric coefficients (estimate, SE, 95% CI, p) and smooth-term tests
# (edf, F, p) of a GAM, plus N, adjusted R-squared and deviance explained.
# CIs use the t distribution with the residual df, as summary.gam does for p.
tidy_gam <- function(fit) {
  fit_summary <- summary(fit)
  t_crit <- qt(0.975, df = fit_summary$residual.df)

  parametric <- as_tibble(fit_summary$p.table, rownames = "term") %>%
    transmute(
      term,
      estimate = Estimate,
      se = `Std. Error`,
      lower = estimate - t_crit * se,
      upper = estimate + t_crit * se,
      p = `Pr(>|t|)`
    )

  smooths <- as_tibble(fit_summary$s.table, rownames = "term") %>%
    transmute(term, edf, F, p = `p-value`)

  bind_rows(parametric, smooths) %>%
    mutate(
      n = fit_summary$n,
      r_sq_adj = fit_summary$r.sq,
      dev_expl = fit_summary$dev.expl
    )
}

# Call after fitting the four subgroup GAMs in final_models.R (the default models come from there).
# Run plot_remote_violence_by_instruction() to export the PDF and PNG.
# Use output_stem = NULL to get the ggplot object for interactive editing.
plot_remote_violence_by_instruction <- function(
    models = list(
      "Face-to-face" = educ_model_face,
      "Remote" = educ_model_exposure,
      "Mixed" = educ_model_mixed,
      "Format changed" = educ_model_changed
    ),
    output_stem = file.path(
      "outputs", "figure_1"
    ),
    width = 6.8,
    height = 4.75,
    dpi = 600,
    font = "Arial",
    y_limits = NULL,
    y_ticks = NULL
) {
  ink <- "#20323E"
  curve_color <- "#275773"
  band_color <- "#DDE9F0"
  grid_color <- "#E0E6EA"
  muted <- "#4C5F6B"
  axis_color <- "#75848E"

  quarter_limits <- range(stats::model.frame(models[[1]])$L)
  lag_grid <- seq(quarter_limits[1], quarter_limits[2], by = 0.05)

  # Lag 1 covers months 0-3 before the survey, with midpoint 1.5 months.
  # make_wce_data() extracts the lag weight per unit of log(1 + fatalities).
  curves <- Map(function(model, label) {
    make_wce_data(
      fit = model,
      effects = data.frame(exposure = label, by = "E_R"),
      lag_values = lag_grid,
      lag_display = 3 * (lag_grid - 0.5),
      conf_level = 0.95,
      unconditional = FALSE
    )
  }, models, names(models))

  # Pool the interval limits so every panel has the same vertical scale.
  band_limits <- range(vapply(curves, function(curve) min(curve$lower), numeric(1)),
                       vapply(curves, function(curve) max(curve$upper), numeric(1)))
  if (is.null(y_ticks)) {
    y_ticks <- pretty(if (is.null(y_limits)) c(0, band_limits) else y_limits, n = 5)
  }
  if (is.null(y_limits)) {
    y_limits <- range(0, band_limits, y_ticks)
    y_limits <- y_limits + c(-1, 1) * diff(y_limits) * 0.025
  }

  tick_quarters <- seq(quarter_limits[1], quarter_limits[2], by = 3)
  month_ticks <- 3 * (tick_quarters - 0.5)
  month_labels <- paste0(month_ticks - 0.5, "\u2013", month_ticks + 1.5) #paste0(month_ticks - 1.5, "\u2013", month_ticks + 1.5)
  x_limits <- c(3 * (quarter_limits[1] - 1) - 0.2, 3 * quarter_limits[2] + 0.2)

  plot_data <- do.call(rbind, curves)
  sample_sizes <- vapply(models, stats::nobs, numeric(1))
  panel_labels <- paste0(names(models), " (n = ",
                         format(sample_sizes, big.mark = ",", trim = TRUE), ")")
  plot_data$instruction <- factor(
    plot_data$exposure, levels = names(models), labels = panel_labels
  )

  figure <- ggplot2::ggplot(plot_data, ggplot2::aes(x = lag_display, y = estimate)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = band_color) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = muted, linewidth = 0.35) +
    ggplot2::geom_line(color = curve_color, linewidth = 0.75) +
    ggplot2::facet_wrap(~ instruction, ncol = 2) +
    ggplot2::scale_x_continuous(
      breaks = month_ticks, labels = month_labels, limits = x_limits, expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      breaks = y_ticks, labels = function(ticks) format(ticks, trim = TRUE, scientific = FALSE),
      expand = c(0, 0)
    ) +
    # Zoom to the requested range while retaining the full confidence ribbons.
    ggplot2::coord_cartesian(ylim = y_limits) +
    ggplot2::labs(
      x = "Months before survey",
      y = "Conflict Exposure Weights"
    ) +
    ggplot2::theme_classic(base_size = 10, base_family = font) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(color = axis_color, linewidth = 0.3),
      axis.ticks = ggplot2::element_line(color = axis_color, linewidth = 0.3),
      axis.text = ggplot2::element_text(color = ink),
      axis.title = ggplot2::element_text(color = ink),
      panel.grid.major.y = ggplot2::element_line(color = grid_color, linewidth = 0.3),
      panel.spacing = grid::unit(1.2, "lines"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        face = "bold", color = ink, hjust = 0, margin = ggplot2::margin(5, 0, 5, 0)
      ),
      plot.margin = ggplot2::margin(8, 10, 8, 8)
    )

  if (is.null(output_stem)) {
    return(figure)
  }

  dir.create(dirname(output_stem), recursive = TRUE, showWarnings = FALSE)
  pdf_path <- paste0(output_stem, ".pdf")
  png_path <- paste0(output_stem, ".png")

  grDevices::cairo_pdf(pdf_path, width = width, height = height, pointsize = 10,
                       family = font, bg = "white")
  tryCatch(print(figure), finally = grDevices::dev.off())

  grDevices::png(png_path, width = width, height = height, units = "in", res = dpi,
                 pointsize = 10, type = "cairo", family = font, bg = "white")
  tryCatch(print(figure), finally = grDevices::dev.off())

  invisible(c(pdf = pdf_path, png = png_path))
}


# Plot the leadership smooth from joint_fit_surface.
# Pass leadership_limits to restrict the range shown on the x-axis.
plot_compassionate_leadership <- function(
    fit,
    leadership_limits = NULL,
    leadership_ticks = ggplot2::waiver(),
    font = "Arial"
) {
  fitted_data <- stats::model.frame(fit)
  if (is.null(leadership_limits)) {
    leadership_limits <- range(fitted_data$CLiFS_z)
  }
  scores <- seq(leadership_limits[1], leadership_limits[2], length.out = 200L)

  # Update the scalar score and its matrix counterpart. Zero fatalities remove
  # the exposure-weighted tensor term at each of these prediction points.
  newdata <- fitted_data[rep(1L, length(scores)), , drop = FALSE]
  newdata$CLiFS_z <- scores
  newdata$M_CLi[] <- scores
  newdata$E_R[] <- 0
  smooth <- stats::predict(
    fit, newdata = newdata, type = "terms", terms = "s(CLiFS_z)", se.fit = TRUE
  )
  estimate <- as.numeric(smooth$fit)
  margin <- stats::qnorm(0.975) * as.numeric(smooth$se.fit)
  plot_data <- data.frame(
    leadership = scores, estimate = estimate, lower = estimate - margin, upper = estimate + margin
  )
  observed <- unique(fitted_data$CLiFS_z)
  rug_data <- data.frame(
    leadership = observed[observed >= leadership_limits[1] & observed <= leadership_limits[2]]
  )

  ggplot2::ggplot(plot_data, ggplot2::aes(x = leadership, y = estimate)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = lower, ymax = upper), fill = "#DDE9F0"
    ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#4C5F6B", linewidth = 0.35) +
    ggplot2::geom_line(color = "#275773", linewidth = 0.75) +
    ggplot2::geom_rug(
      data = rug_data, mapping = ggplot2::aes(x = leadership), inherit.aes = FALSE,
      sides = "b", color = "#75848E", alpha = 0.35, length = grid::unit(0.025, "npc")
    ) +
    ggplot2::scale_x_continuous(
      breaks = leadership_ticks, limits = leadership_limits, expand = c(0, 0)
    ) +
    ggplot2::labs(
      x = "Compassionate leadership (z score)",
      y = "Contribution to IES-6 factor score"
    ) +
    ggplot2::theme_classic(base_size = 10, base_family = font) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_line(color = "#E0E6EA", linewidth = 0.3),
      axis.line = ggplot2::element_line(color = "#75848E", linewidth = 0.3),
      axis.ticks = ggplot2::element_line(color = "#75848E", linewidth = 0.3),
      axis.text = ggplot2::element_text(color = "#20323E"),
      axis.title = ggplot2::element_text(color = "#20323E")
    )
}


# Plot the exposure-weighted tensor from joint_fit_surface.
plot_conflict_leadership_surface <- function(
    fit,
    leadership_limits = NULL,
    leadership_ticks = ggplot2::waiver(),
    fill_limit = NULL,
    font = "Arial",
    month_tick_step = 9,
    show_zero_contour = TRUE
) {
  if (!is.numeric(month_tick_step) || length(month_tick_step) != 1L ||
      !is.finite(month_tick_step) || month_tick_step <= 0 || month_tick_step %% 3 != 0) {
    stop("month_tick_step must be a positive multiple of three months.", call. = FALSE)
  }

  fitted_data <- stats::model.frame(fit)
  if (is.null(leadership_limits)) {
    leadership_limits <- stats::quantile(fitted_data$CLiFS_z, c(0.10, 0.90), names = FALSE)
  }
  quarter_limits <- range(fitted_data$L)
  quarters <- seq(quarter_limits[1], quarter_limits[2], length.out = 160L)
  leadership <- seq(leadership_limits[1], leadership_limits[2], length.out = 120L)

  # Lag 1 is the three months before the survey, plotted at its midpoint.
  surface <- make_tensor_wce_data(
    fit = fit,
    effects = data.frame(exposure = "Remote violence", by = "E_R", moderator = "M_CLi"),
    moderator_values = leadership,
    lag_values = quarters,
    lag_display = 3 * (quarters - 0.5),
    unconditional = FALSE
  )

  tick_quarters <- seq(quarter_limits[1], quarter_limits[2], by = month_tick_step / 3)
  month_ticks <- 3 * (tick_quarters - 0.5)
  month_labels <- paste0(month_ticks - 0.5, "\u2013", month_ticks + 1.5)
  estimate_limits <- range(surface$estimate)
  if (is.null(fill_limit)) {
    fill_limit <- max(abs(estimate_limits))
  }

  figure <- ggplot2::ggplot(surface, ggplot2::aes(x = lag_display, y = moderator_value)) +
    ggplot2::geom_raster(ggplot2::aes(fill = estimate), interpolate = TRUE)
  if (show_zero_contour && estimate_limits[1] < 0 && estimate_limits[2] > 0) {
    figure <- figure + ggplot2::geom_contour(
      ggplot2::aes(z = estimate), breaks = 0,
      linetype = "dashed", color = "#20323E", linewidth = 0.4
    )
  }

  figure +
    ggplot2::scale_fill_gradient2(
      low = "#275773", mid = "#F8F8F6", high = "#A65336", midpoint = 0,
      limits = c(-fill_limit, fill_limit), oob = scales::squish
    ) +
    ggplot2::scale_x_continuous(breaks = month_ticks, labels = month_labels) +
    ggplot2::scale_y_continuous(breaks = leadership_ticks) +
    ggplot2::coord_cartesian(
      xlim = range(surface$lag_display), ylim = leadership_limits, expand = FALSE
    ) +
    ggplot2::labs(
      x = "Months before survey",
      y = "Compassionate leadership (z score)",
      fill = "Conflict exposure\nweights"
    ) +
    ggplot2::theme_classic(base_size = 10, base_family = font) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(color = "#75848E", linewidth = 0.3),
      axis.ticks = ggplot2::element_line(color = "#75848E", linewidth = 0.3),
      axis.text = ggplot2::element_text(color = "#20323E"),
      axis.title = ggplot2::element_text(color = "#20323E"),
      legend.position = "right",
      legend.title.position = "top",
      legend.key.width = grid::unit(0.10, "in"),
      legend.key.height = grid::unit(0.38, "in"),
      legend.box.spacing = grid::unit(0.08, "in"),
      plot.margin = ggplot2::margin(7, 16, 7, 7)
    )
}

