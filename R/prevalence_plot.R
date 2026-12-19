plot_mutation_prevalence <-
function(cancer_summary,
                                     selected_types = NULL,
                                     show_title = TRUE,
                                     height = 1800,
                                     max_size = 24,
                                     min_size = 5) {
  d <- cancer_summary[order(-cancer_summary$n, cancer_summary$cancer_type), ]

  # Circle area is proportional to cohort size, subject to a visibility floor.
  d$point_size <- pmax(min_size, max_size * sqrt(d$n / max(d$n)))
  d$point_color <- if (is.null(selected_types) || length(selected_types) == 0) {
    rep("#D1D5DB", nrow(d))
  } else {
    ifelse(d$cancer_type %in% selected_types, "#008C7D", "#D1D5DB")
  }

  p <- plotly::plot_ly(
    data = d,
    x = ~prevalence,
    y = ~cancer_type,
    type = "scatter",
    mode = "markers",
    marker = list(
      size = d$point_size,
      sizemode = "diameter",
      sizeref = 1,
      color = d$point_color,
      opacity = 0.85,
      line = list(color = "#526E72", width = 0.5)
    ),
    text = ~paste0(
      "<b>", cancer_type, "</b>",
      "<br>Number of patients: ", n,
      "<br>Mutated patients: ", y,
      "<br>Mutation prevalence: ", sprintf("%.1f%%", 100 * prevalence)
    ),
    hoverinfo = "text",
    height = height
  )

  p <- plotly::layout(
    p,
    title = list(
      text = if (show_title) "<b>TP53 Mutation Prevalence across Cancer Types</b>" else "",
      x = 0.02,
      xanchor = "left",
      font = list(size = 20)
    ),
    xaxis = list(
      title = list(text = ""),
      side = "top",
      tickformat = ".0%",
      range = c(-0.03, 1.03),
      tickvals = seq(0, 1, by = 0.2),
      tickfont = list(size = 12, color = "#374151"),
      gridcolor = "#E5E7EB",
      zeroline = FALSE,
      fixedrange = TRUE
    ),
    yaxis = list(
      title = list(text = ""),
      type = "category",
      categoryorder = "array",
      categoryarray = rev(as.character(d$cancer_type)),
      range = c(-0.5, nrow(d) - 0.5),
      tickfont = list(size = 12, color = "#374151"),
      ticks = "outside",
      ticklen = 12,
      tickcolor = "rgba(0,0,0,0)",
      showgrid = TRUE,
      gridcolor = "#F0F2F4",
      showline = FALSE,
      automargin = TRUE,
      fixedrange = TRUE
    ),
    margin = list(l = 260, r = 40, t = if (show_title) 90 else 45, b = 30),
    plot_bgcolor = "white",
    paper_bgcolor = "white",
    hovermode = "closest",
    hoverlabel = list(
      bgcolor = "white",
      bordercolor = "#2A9D8F",
      font = list(size = 13, color = "#222222")
    ),
    showlegend = FALSE
  )

  plotly::config(p, displayModeBar = FALSE)
}
