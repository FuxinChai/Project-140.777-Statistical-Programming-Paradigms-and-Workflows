args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !nzchar(args[[1]])) {
  stop("Usage: Rscript scripts/build-shinylive.R <output-directory>")
}

if (!requireNamespace("shinylive", quietly = TRUE)) {
  stop('Install the required package first: install.packages("shinylive")')
}

repo_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
qmd_path <- file.path(repo_dir, "shiny-dashboard.qmd")
if (!file.exists(qmd_path)) {
  stop("Run this script from the project repository root.")
}

output_dir <- args[[1]]
if (!grepl("^(/|[A-Za-z]:)", output_dir)) {
  output_dir <- file.path(repo_dir, output_dir)
}
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)

qmd <- readLines(qmd_path, warn = FALSE)
chunk_start <- grep("^```\\{r\\}", qmd)
if (length(chunk_start) == 0L) {
  stop("Could not find the R application chunk in shiny-dashboard.qmd.")
}
chunk_start <- chunk_start[[1]]
chunk_end <- which(seq_along(qmd) > chunk_start & grepl("^```$", qmd))
if (length(chunk_end) == 0L) {
  stop("Could not find the end of the R application chunk.")
}
app_code <- qmd[seq.int(chunk_start + 1L, chunk_end[[1]] - 1L)]
if (!any(grepl("^server <- function\\(", app_code)) ||
    !any(grepl("^ui <- fluidPage\\(", app_code))) {
  stop("The first R chunk must define the Shiny UI and server.")
}
app_code <- c(app_code, "", "app <- shiny::shinyApp(ui, server)")
invisible(parse(text = app_code))

data_files <- c(
  "cancer_summary_all.csv",
  "bayesian_results.csv",
  "bayesian_posterior_draws.csv",
  "simulation_results.csv",
  "simulation_result_summary.csv"
)
missing_files <- data_files[!file.exists(file.path(repo_dir, "data", data_files))]
if (length(missing_files)) {
  stop("Missing dashboard data files: ", paste(missing_files, collapse = ", "))
}

if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE, no.. = TRUE))) {
  stop("Output directory must be empty: ", output_dir)
}

app_dir <- tempfile("pooling-explorer-app-")
dir.create(app_dir)
dir.create(file.path(app_dir, "data"))
app_path <- file.path(app_dir, "app.R")
writeLines(app_code, app_path, useBytes = TRUE)
copied <- file.copy(
  file.path(repo_dir, "data", data_files),
  file.path(app_dir, "data"),
  overwrite = TRUE
)
if (!all(copied)) {
  stop("Failed to stage all dashboard data files.")
}

helper_files <- c("prevalence_plot.R", "simulation_plots.R")
missing_helpers <- helper_files[!file.exists(file.path(repo_dir, "R", helper_files))]
if (length(missing_helpers)) {
  stop("Missing dashboard helper files: ", paste(missing_helpers, collapse = ", "))
}
dir.create(file.path(app_dir, "R"))
copied_helpers <- file.copy(
  file.path(repo_dir, "R", helper_files),
  file.path(app_dir, "R"),
  overwrite = TRUE
)
if (!all(copied_helpers)) {
  stop("Failed to stage all dashboard helper files.")
}

app_env <- new.env(parent = globalenv())
sys.source(app_path, envir = app_env)
if (!inherits(app_env$app, "shiny.appobj")) {
  stop("The extracted Shiny application did not initialize.")
}

shinylive::export(
  app_dir,
  output_dir,
  wasm_packages = FALSE,
  template_params = list(title = "Bayesian Pooling Explorer")
)
unlink(app_dir, recursive = TRUE)
