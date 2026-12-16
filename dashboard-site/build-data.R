args <- commandArgs(TRUE)
root <- normalizePath(args[1])
dir.create("dist", showWarnings = FALSE)
source(file.path(root,"R/bayesian_models.R"))
read_data <- function(name) read.csv(file.path(root,"data",paste0(name,".csv")))
cohort <- read_data("cancer_summary_all")
demo <- fit_real_demo(cohort)
models <- pooling_model_order()
density <- do.call(rbind, lapply(split(demo$posterior_draws, list(demo$posterior_draws$cancer_type, demo$posterior_draws$model)), function(d) {
  curve <- density(d$p, from = 0, to = 1, n = 256)
  data.frame(cancer_type=d$cancer_type[1], model=d$model[1], x=curve$x, y=curve$y)
}))
runs <- read_data("simulation_results")
grouping <- c("sd","cancer_1","cancer_2","cancer_3")
key <- function(d) do.call(paste, c(d[grouping], sep="\t"))
groups <- unique(runs[grouping])
groups <- groups[order(groups$sd), ]
runs$id <- match(key(runs), key(groups))
mse <- aggregate(squared_error ~ id + model, runs, mean)
first <- runs[runs$repetition == min(runs$repetition), c("id","cancer_type","model","posterior_mean","p_ref")]
stopifnot(nrow(groups)==100L, nrow(mse)==300L, nrow(first)==900L)
payload <- list(cohort=cohort, real=demo$results, density=density, groups=groups,
                mse=mse, first=first, models=models)
if (file.exists("dist/controlled-metrics.csv")) {
  payload$controlled <- read.csv("dist/controlled-metrics.csv")
  payload$example <- read.csv("dist/controlled-example.csv")
}
cat("window.poolingData = ", jsonlite::toJSON(payload, dataframe="rows", digits=10,
        auto_unbox=TRUE), ";\n", file="dist/data.js", sep="")
