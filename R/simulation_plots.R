library(dplyr)
library(ggplot2)
plot_combination_performance <-
function(data, selected_sd) {

  # Find the closest available SD
  available_sd <- sort(unique(data$sd))
  closest_sd <- available_sd[
    which.min(abs(available_sd - selected_sd))
  ]

  # Select the corresponding cancer combination
  plot_data <- data %>%
    filter(sd == closest_sd) %>%
    mutate(
      model = factor(
        model,
        levels = c(
          "Partial pooling",
          "No pooling",
          "Complete pooling"
        )
      )
    )

  # Order cancer types by reference prevalence
  cancer_order <- plot_data %>%
    distinct(cancer_type, p_ref) %>%
    arrange(p_ref) %>%
    pull(cancer_type)

  plot_data <- plot_data %>%
    mutate(
      cancer_type = factor(
        cancer_type,
        levels = cancer_order
      )
    )

  reference_data <- plot_data %>%
    distinct(cancer_type, p_ref)

  # Generate the plot
  ggplot(
    plot_data,
    aes(
      x = mean_estimate,
      y = cancer_type,
      color = model,
      group = model
    )
  ) +
    geom_errorbar(
      aes(xmin = lower, xmax = upper),
      orientation = "y",
      position = position_dodge(width = 0.6),
      width = 0.18,
      linewidth = 0.9
    ) +
    geom_point(
      position = position_dodge(width = 0.6),
      size = 3
    ) +
    geom_point(
      data = reference_data,
      aes(x = p_ref, y = cancer_type),
      inherit.aes = FALSE,
      color = "black",
      shape = 18,
      size = 3.2
    ) +
    scale_color_manual(
      values = c(
        "Complete pooling" = "#D55E00",
        "No pooling" = "#009E73",
        "Partial pooling" = "#0072B2"
      ),
      breaks = c(
        "Complete pooling",
        "No pooling",
        "Partial pooling"
      )
    ) +
    scale_x_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2),
      labels = scales::label_percent()
    ) +
    labs(
      title = "Estimation Results for a Selected Cancer Combination",
      subtitle = paste0(
        "Between-group SD = ",
        round(closest_sd, 4)
      ),
      x = "Mutation Prevalence",
      y = NULL,
      color = "Model",
      caption = paste(
        "Black diamonds: reference prevalence.",
        "Bars: 95% empirical intervals.",
        sep = "\n"
      )
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 16
      ),
      plot.title.position = "plot",
      plot.caption = element_text(
        hjust = 0,
        size = 10
      ),
      plot.caption.position = "plot",
      legend.position = "right"
    )
}
plot_overall_performance <-
function(data, selected_sd) {

  # Summarize model performance for each cancer combination
  performance_data <- data %>%
    group_by(cancer_1, cancer_2, cancer_3, sd, model) %>%
    summarise(
      mean_MSE = mean(squared_error),
      .groups = "drop"
    )

  # Find the closest available SD
  available_sd <- sort(unique(performance_data$sd))
  closest_sd <- available_sd[
    which.min(abs(available_sd - selected_sd))
  ]

  # Generate the plot
  ggplot(
    performance_data,
    aes(x = sd, y = mean_MSE, color = model)
  ) +
    geom_point(
      alpha = 0.35,
      size = 1.6
    ) +
    geom_smooth(
      method = "loess",
      formula = y ~ x,
      se = FALSE,
      linewidth = 1
    ) +
    geom_vline(
      xintercept = closest_sd,
      linetype = "dashed",
      color = "black",
      linewidth = 0.8
    ) +
    scale_color_manual(
      values = c(
        "Complete pooling" = "#D55E00",
        "No pooling" = "#009E73",
        "Partial pooling" = "#0072B2"
      ),
      breaks = c(
        "Complete pooling",
        "No pooling",
        "Partial pooling"
      )
    ) +
    scale_y_log10() +
    labs(
      title = "Model Performance across Heterogeneity",
      subtitle = paste0(
        "Between-group SD = ",
        round(closest_sd, 4)
      ),
      x = "Between-Group Heterogeneity (SD)",
      y = "Mean Squared Error (log scale)",
      color = "Model"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 16),
      plot.title.position = "plot",
      legend.position = "right"
    )
}
