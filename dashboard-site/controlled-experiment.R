args <- commandArgs(TRUE)
root <- normalizePath(args[1])
source(file.path(root, "R/bayesian_models.R"))
cohort <- validate_counts(read.csv(file.path(root, "data/cancer_summary_all.csv")))
groups <- list(
  Low = c("Glioma", "Breast Cancer", "Head and Neck Cancer"),
  Medium = c("Prostate Cancer", "Bladder Cancer", "Endometrial Cancer"),
  High = c("Renal Cell Carcinoma", "Cancer of Unknown Primary", "Esophagogastric Cancer")
)
scenarios <- expand.grid(heterogeneity = names(groups), size = c(20L, 100L, 500L),
                         stringsAsFactors = FALSE)
run_scenario <- function(index) {
  s <- scenarios[index, ]
  d <- cohort[match(groups[[s$heterogeneity]], cohort$cancer_type), ]
  truth <- d$y / d$n
  d$n <- s$size
  set.seed(777L + index)
  draws <- replicate(500, rbinom(nrow(d), d$n, truth))
  estimates <- coverage <- array(NA_real_, c(3, 3, 500))
  for (i in seq_len(ncol(draws))) {
    d$y <- draws[, i]
    if (i == 1L) {
      example <- fit_all_models(d, grid_n = 100L)
      example$truth <- rep(truth, 3)
      example$heterogeneity <- s$heterogeneity
      example$size <- s$size
    }
    a <- fit_no_pooling(d)
    b <- fit_complete_pooling(d)
    c <- fit_partial_pooling(d, grid_n = 64L, interval = FALSE, details = TRUE)
    estimates[, , i] <- cbind(a$posterior_mean, b$posterior_mean, c$summary$posterior_mean)
    coverage[, 1, i] <- a$lower <= truth & truth <= a$upper
    coverage[, 2, i] <- b$lower <= truth & truth <= b$upper
    grid <- c$grid
    for (j in seq_along(truth)) {
      # Equal-tailed interval membership can be tested directly with the mixture CDF.
      cdf <- sum(grid$weight * pbeta(truth[j], d$y[j] + grid$alpha,
                                    d$n[j] - d$y[j] + grid$beta))
      coverage[j, 3, i] <- cdf >= .025 && cdf <= .975
    }
  }
  errors <- sweep(estimates, 1, truth)
  metrics <- data.frame(
    heterogeneity = s$heterogeneity, size = s$size,
    model = c("No pooling", "Complete pooling", "Partial pooling"),
    bias = 100 * colMeans(abs(apply(errors, c(1, 2), mean))),
    rmse = 100 * sqrt(apply(errors^2, 2, mean)),
    coverage = 100 * apply(coverage, 2, mean)
  )
  list(example = example, metrics = metrics)
}
workers <- min(4L, parallel::detectCores())
if (.Platform$OS.type == "windows") {
  cluster <- parallel::makeCluster(workers)
  parallel::clusterExport(cluster, c("cohort", "groups", "scenarios", "run_scenario"))
  parallel::clusterCall(cluster, function(path) source(path, local = .GlobalEnv),
                        file.path(root, "R/bayesian_models.R"))
  results <- tryCatch(parallel::parLapply(cluster, seq_len(nrow(scenarios)), run_scenario),
                      finally = parallel::stopCluster(cluster))
} else {
  results <- parallel::mclapply(seq_len(nrow(scenarios)), run_scenario, mc.cores = workers)
}
stopifnot(all(vapply(results, is.list, logical(1))))
for (name in c("example", "metrics")) {
  write.csv(do.call(rbind, lapply(results, `[[`, name)), paste0("dist/controlled-", name, ".csv"),
            row.names = FALSE)
}
