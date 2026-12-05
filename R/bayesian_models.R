# Bayesian pooling models for grouped binomial observations.
# Base R only. All functions are independent of Quarto and the cBioPortal API.
# Gamma distributions use the shape-rate parameterization.

validate_counts <- function(data) {
  required <- c("cancer_type", "n", "y")
  if (!all(required %in% names(data))) stop("Expected cancer_type, n, y.")
  data <- as.data.frame(data[, required, drop = FALSE])
  data$cancer_type <- as.character(data$cancer_type)
  if (!nrow(data) || anyNA(data) || any(!nzchar(trimws(data$cancer_type))) ||
      anyDuplicated(data$cancer_type)) stop("Need one complete row per cancer type.")
  if (!is.numeric(data$n) || !is.numeric(data$y) ||
      any(!is.finite(data$n)) || any(!is.finite(data$y)) ||
      any(data$n <= 0 | data$n != floor(data$n) |
          data$y < 0 | data$y > data$n | data$y != floor(data$y))) {
    stop("n and y must be integer counts with n > 0 and 0 <= y <= n.")
  }
  rownames(data) <- NULL
  data
}

prepare_model_data <- function(data, group_col = "cancer_type",
                               outcome_col = "TP53_mutated", id_col = "patientId") {
  # Also accept an already aggregated table (no patient identifiers needed).
  if (all(c("cancer_type", "n", "y") %in% names(data))) return(validate_counts(data))
  required <- c(group_col, outcome_col, id_col)
  if (!all(required %in% names(data))) {
    stop("Patient-level input requires columns: ", paste(required, collapse = ", "),
         ". Alternatively provide cancer_type, n, y.")
  }
  id <- as.character(data[[id_col]])
  group <- as.character(data[[group_col]])
  outcome <- data[[outcome_col]]
  if (is.logical(outcome)) outcome <- as.integer(outcome)
  if (is.factor(outcome) || is.character(outcome)) {
    outcome <- as.character(outcome)
    if (!anyNA(outcome) && all(outcome %in% c("0", "1"))) outcome <- as.integer(outcome)
  }
  if (!length(id) || anyNA(id) || any(!nzchar(trimws(id))) || anyDuplicated(id)) {
    stop("Missing or repeated patient IDs: ask the data owner to resolve them.")
  }
  if (anyNA(group) || any(!nzchar(trimws(group)))) stop("Missing cancer type.")
  if (!is.numeric(outcome) || anyNA(outcome) || any(!outcome %in% c(0, 1))) {
    stop("Mutation outcome must be nonmissing 0/1 (or logical).")
  }
  groups <- sort(unique(group))
  validate_counts(data.frame(
    cancer_type = groups,
    n = vapply(groups, function(g) sum(group == g), numeric(1)),
    y = vapply(groups, function(g) sum(outcome[group == g]), numeric(1))
  ))
}

check_positive <- function(...) {
  vals <- list(...)
  if (!all(vapply(vals, function(x) is.numeric(x) && length(x) == 1L &&
                   is.finite(x) && x > 0, logical(1)))) stop("Parameters must be positive scalars.")
}

make_summary <- function(data, model, mean, lower, upper, posterior_sd) {
  data.frame(cancer_type = data$cancer_type, n = data$n, y = data$y,
             observed = data$y / data$n, model = model,
             posterior_mean = mean, posterior_sd = posterior_sd,
             lower = lower, upper = upper,
             shrinkage = mean - data$y / data$n,
             stringsAsFactors = FALSE)
}

fit_no_pooling <- function(data, a = 1, b = 1, interval = TRUE) {
  data <- validate_counts(data); check_positive(a, b)
  A <- a + data$y; B <- b + data$n - data$y
  make_summary(data, "No pooling", A / (A + B),
               if (interval) qbeta(0.025, A, B) else NA_real_,
               if (interval) qbeta(0.975, A, B) else NA_real_,
               sqrt(A * B / ((A + B)^2 * (A + B + 1))))
}

fit_complete_pooling <- function(data, a = 1, b = 1, interval = TRUE) {
  data <- validate_counts(data); check_positive(a, b)
  A <- a + sum(data$y); B <- b + sum(data$n - data$y)
  make_summary(data, "Complete pooling", A / (A + B),
               if (interval) qbeta(0.025, A, B) else NA_real_,
               if (interval) qbeta(0.975, A, B) else NA_real_,
               sqrt(A * B / ((A + B)^2 * (A + B + 1))))
}

fit_hyper_grid <- function(data, shape = 2, rate = 0.1,
                           mu_a = 1, mu_b = 1, grid_n = 160L,
                           tail = 1e-8) {
  data <- validate_counts(data)
  check_positive(shape, rate, mu_a, mu_b)
  if (length(grid_n) != 1L || !is.finite(grid_n) || grid_n < 20 || grid_n != floor(grid_n)) {
    stop("grid_n must be an integer >= 20.")
  }
  if (length(tail) != 1L || !is.finite(tail) || tail <= 0 || tail >= 0.01) stop("Invalid tail.")
  # Midpoint quadrature in mu and log(kappa), with the log-kappa Jacobian.
  # Gamma prior tails are truncated; grid refinement is checked in the QMD.
  mu <- (seq_len(grid_n) - 0.5) / grid_n
  limits <- log(qgamma(c(tail, 1 - tail), shape = shape, rate = rate))
  if (any(!is.finite(limits))) stop("Gamma prior grid bounds are not finite.")
  z <- limits[1] + (seq_len(grid_n) - 0.5) * diff(limits) / grid_n
  grid <- expand.grid(mu = mu, log_kappa = z, KEEP.OUT.ATTRS = FALSE)
  grid$kappa <- exp(grid$log_kappa)
  grid$alpha <- grid$mu * grid$kappa
  grid$beta <- (1 - grid$mu) * grid$kappa
  log_w <- dbeta(grid$mu, mu_a, mu_b, log = TRUE) +
    dgamma(grid$kappa, shape = shape, rate = rate, log = TRUE) + grid$log_kappa
  # All cancers contribute one beta-binomial marginal likelihood each.
  # choose(n,y) is constant in (mu,kappa), so it cancels in normalization.
  for (i in seq_len(nrow(data))) {
    log_w <- log_w + lbeta(data$y[i] + grid$alpha,
                           data$n[i] - data$y[i] + grid$beta) -
      lbeta(grid$alpha, grid$beta)
  }
  if (!any(is.finite(log_w))) stop("No finite posterior grid weights.")
  w <- exp(log_w - max(log_w))
  grid$weight <- w / sum(w)
  # Inspect mass near numerical boundaries (not an MCMC diagnostic).
  boundary <- grid$mu < 2 / grid_n | grid$mu > 1 - 2 / grid_n |
    grid$log_kappa <= z[2] | grid$log_kappa >= z[grid_n - 1]
  attr(grid, "boundary_mass") <- sum(grid$weight[boundary])
  grid
}

mixture_quantile <- function(prob, A, B, w) {
  uniroot(function(x) sum(w * pbeta(x, A, B)) - prob,
          interval = c(0, 1), tol = 1e-7)$root
}

fit_partial_pooling <- function(data, shape = 2, rate = 0.1,
                                mu_a = 1, mu_b = 1, grid_n = 160L,
                                interval = TRUE, details = FALSE) {
  data <- validate_counts(data)
  if (nrow(data) < 2L) stop("Partial pooling requires at least two groups here.")
  grid <- fit_hyper_grid(data, shape, rate, mu_a, mu_b, grid_n)
  w <- grid$weight
  summaries <- lapply(seq_len(nrow(data)), function(i) {
    A <- data$y[i] + grid$alpha
    B <- data$n[i] - data$y[i] + grid$beta
    m <- A / (A + B)
    v <- m * (1 - m) / (A + B + 1)
    pm <- sum(w * m)
    # Law of total variance includes hyperparameter uncertainty.
    sd <- sqrt(sum(w * (v + (m - pm)^2)))
    make_summary(data[i, , drop = FALSE], "Partial pooling", pm,
                 if (interval) mixture_quantile(0.025, A, B, w) else NA_real_,
                 if (interval) mixture_quantile(0.975, A, B, w) else NA_real_, sd)
  })
  summary <- do.call(rbind, summaries)
  rownames(summary) <- NULL
  if (details) list(summary = summary, grid = grid) else summary
}

fit_all_models <- function(data, shape = 2, rate = 0.1, grid_n = 160L,
                           interval = TRUE, mu_a = 1, mu_b = 1) {
  rbind(fit_no_pooling(data, interval = interval),
        fit_complete_pooling(data, interval = interval),
        fit_partial_pooling(data, shape = shape, rate = rate,
                            mu_a = mu_a, mu_b = mu_b,
                            grid_n = grid_n, interval = interval))
}

# For plots: draw from the posterior mixture with one shared hyperparameter
# draw per iteration. Complete pooling uses the same p across groups per draw.
draw_posteriors <- function(data, grid, draws = 4000L, seed = 777L, a = 1, b = 1) {
  data <- validate_counts(data); check_positive(a, b)
  if (length(draws) != 1L || !is.finite(draws) || draws < 1 || draws != floor(draws)) stop("Invalid draws.")
  set.seed(seed)
  idx <- sample.int(nrow(grid), size = draws, replace = TRUE, prob = grid$weight)
  h <- grid[idx, , drop = FALSE]
  complete <- rbeta(draws, a + sum(data$y), b + sum(data$n - data$y))
  pieces <- lapply(seq_len(nrow(data)), function(i) {
    one <- rbeta(draws, data$y[i] + a, data$n[i] - data$y[i] + b)
    partial <- rbeta(draws, data$y[i] + h$alpha, data$n[i] - data$y[i] + h$beta)
    data.frame(draw = rep(seq_len(draws), 3L), cancer_type = data$cancer_type[i],
               model = rep(c("No pooling", "Complete pooling", "Partial pooling"), each = draws),
               p = c(one, complete, partial))
  })
  list(p = do.call(rbind, pieces),
       hyper = data.frame(draw = seq_len(draws), mu = h$mu, kappa = h$kappa))
}

# Prior predictive draws: new group probabilities, not fitted estimates.
draw_prior <- function(shape = 2, rate = 0.1, draws = 4000L, seed = 778L) {
  check_positive(shape, rate)
  set.seed(seed)
  mu <- rbeta(draws, 1, 1)
  kappa <- rgamma(draws, shape = shape, rate = rate)
  p1 <- rbeta(draws, mu * kappa, (1 - mu) * kappa)
  p2 <- rbeta(draws, mu * kappa, (1 - mu) * kappa)
  data.frame(mu = mu, kappa = kappa, p1 = p1, p2 = p2, gap = abs(p1 - p2))
}
