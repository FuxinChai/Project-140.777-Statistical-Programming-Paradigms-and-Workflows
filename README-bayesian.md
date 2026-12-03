# Bayesian Modeling Module

This module compares no pooling, complete pooling, and hierarchical partial pooling for estimating TP53 mutation prevalence across seven cancer types. It provides reusable statistical functions for the simulation module and precomputed results for the educational dashboard.

## 1. Files

| File | Description |
| --- | --- |
| `bayesian_model.qmd` | Model definitions, posterior inference, visualizations, and data exports. |
| `R/bayesian_models.R` | Reusable R functions for fitting models and drawing posterior samples. |
| `data/tp53_counts.csv` | Model input: cancer type, sample size (`n`), and mutation count (`y`). |
| `data/bayesian_results.csv` | Posterior means, standard deviations, 95% credible intervals, and changes in estimates relative to no pooling. |
| `data/bayesian_posterior_draws.csv` | Posterior samples for visualizing distributions across cancer types and models (default hyperprior). |
| `data/bayesian_prior_sensitivity.csv` | Partial-pooling estimates and credible intervals under three alternative Gamma hyperprior settings. |

## 2. Function reference

All functions are defined in `R/bayesian_models.R` and use base R.

| Function | Purpose |
| --- | --- |
| `validate_counts()` | Validate grouped binomial data, including group identifiers and integer counts satisfying `0 <= y <= n`. |
| `prepare_model_data()` | Convert patient-level data to grouped counts or validate existing grouped counts. |
| `check_positive()` | Check that distribution parameters are positive finite scalars. |
| `make_summary()` | Return model estimates in a consistent data-frame format. |
| `fit_no_pooling()` | Fit independent Beta posteriors for each group. |
| `fit_complete_pooling()` | Fit one common mutation probability using all groups. |
| `fit_hyper_grid()` | Approximate the joint posterior of the shared hyperparameters and calculate normalized grid weights. |
| `mixture_quantile()` | Compute quantiles of the posterior Beta mixture using its weighted CDF. |
| `fit_partial_pooling()` | Fit the hierarchical model and integrate over hyperparameter uncertainty to obtain group-specific posterior summaries. |
| `fit_all_models()` | Fit all three models and combine their results in a single data frame. Main entry point for simulation. |
| `draw_posteriors()` | Generate posterior samples for all three models using the fitted hyperparameter grid for partial pooling. |
| `draw_prior()` | Explore implied differences between hypothetical groups under the default uniform prior on mu and a selected Gamma hyperprior on kappa. Optional; not used in the current QMD. |

## 3. Usage for the simulation module

Run the following code from the repository root. The simulation module does not need to render the QMD or reimplement the Bayesian models.

```r
source("R/bayesian_models.R")

set.seed(777)
p_true <- c(0.30, 0.35, 0.40)
n <- c(20, 50, 100)

simulated_counts <- data.frame(
  cancer_type = c("A", "B", "C"),
  n = n,
  y = rbinom(length(n), size = n, prob = p_true)
)

results <- fit_all_models(
  simulated_counts,
  shape = 2,
  rate = 0.1,
  grid_n = 160,
  interval = TRUE
)

head(results)
```

Each row corresponds to one group and one model. The main output columns are `cancer_type`, `n`, `y`, `observed`, `model`, `posterior_mean`, `posterior_sd`, `lower`, `upper`, and `shrinkage`.

The simulation module can generate repeated datasets under different sample sizes and levels of between-group heterogeneity, then use the returned estimates and intervals to calculate bias, RMSE, and empirical coverage against the known true probabilities.

- Keep `interval = TRUE` when evaluating coverage. Use `interval = FALSE` for point-estimate-only experiments if needed.
- Gamma hyperpriors use the **shape-rate** convention. The default prior on kappa is Gamma(2, 0.1).
- Check grid accuracy on representative simulation scenarios before running large parallel experiments.

## 4. Usage for the dashboard

| Visualization | Data source |
| --- | --- |
| Comparison of posterior means and 95% credible intervals | `bayesian_results.csv` |
| Change from no pooling to partial pooling | `bayesian_results.csv` (`change_pp`, in percentage points; filter to `Partial pooling`) |
| Posterior density by cancer type and model | `bayesian_posterior_draws.csv` (`p`, `cancer_type`, `model`) |
| Optional hyperprior comparison | `bayesian_prior_sensitivity.csv` |

The real-data results are fitted using all seven cancer types. Selecting a cancer type in the dashboard filters the displayed results; it does not refit the model. Changing the fitted set of cancer types requires refitting.

The posterior draws correspond to the default hyperprior only. A hyperprior selector can update posterior means and intervals using the sensitivity CSV, but a matching density plot would require additional draws under the selected hyperprior.

## 5. Reproduce the real-data analysis

Requirements: R, Quarto, and the R packages `ggplot2`, `scales`, `knitr`, and `rmarkdown` (for HTML rendering). The model functions themselves require only base R.

From the repository root, with `data/tp53_counts.csv` available:

```bash
quarto render bayesian_model.qmd --to html
```

The QMD fits the models, checks the numerical grid approximation using a finer grid, creates the figures, and exports the three Bayesian output CSVs when `export_results` is enabled (the default).

## 6. Key finding and motivation for simulation

In the observed cancer cohorts, partial pooling and no pooling produce very similar posterior estimates. The large within-group sample sizes and substantial between-group heterogeneity help explain the limited amount of shrinkage. Complete pooling, in contrast, assigns the same estimated probability to every cancer type.

This motivates the simulation module: under what conditions does information borrowing improve estimation? Students can explore how sample size and between-group heterogeneity affect bias, RMSE, and coverage. Similar estimates in the real data alone do not establish which model is more accurate.
