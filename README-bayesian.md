# Bayesian Modeling Module — Parts 2 and 3

This module compares no pooling, complete pooling, and hierarchical partial pooling for TP53 mutation prevalence. It uses three deliberately selected cancer types from the updated Part 1 patient-level summary, rather than the original seven-cancer dataset.

| Cancer type | n | y | Observed prevalence |
| --- | ---: | ---: | ---: |
| Colorectal Cancer | 977 | 707 | 72.36% |
| Esophagogastric Cancer | 315 | 221 | 70.16% |
| Small Bowel Cancer | 34 | 18 | 52.94% |

The two larger cohorts have similar observed proportions, while the small cohort has a lower observed proportion. This illustrates information borrowing among related digestive-system cancers. Selection is illustrative, not representative; exchangeability is a modeling assumption.

## Files and interfaces

| File | Purpose |
| --- | --- |
| `bayesian_model.qmd` | Part 2 model introduction and Part 3: forest plot, posterior density selector, linked shared Beta and conditional posterior explorers |
| `R/bayesian_models.R` | Original reusable model functions plus real-data selection, export and plotting helpers |
| `data/cancer_summary_all.csv` | Input from Fuxin's updated data collection module |
| `data/bayesian_results.csv` | Nine rows: three cancers by three models |
| `data/bayesian_posterior_draws.csv` | 4,000 posterior draws per cancer and model |

The old seven-cancer counts file is not used by the new demonstration. The optional prior-sensitivity CSV is retired from the current design. The hyperparameter sliders control the shared Beta distribution and the conditional posterior for the selected cancer.

## Function reference

The R module separates input validation, statistical inference, numerical integration, reproducible output, and visualization. Functions return ordinary R objects that can be passed to other functions, allowing the simulation and dashboard modules to reuse the same statistical implementation. The core model functions require only base R; plotting helpers additionally require `ggplot2` and `scales`.

### 1. Data preparation and validation

| Function | Input | Output and purpose |
| --- | --- | --- |
| `validate_counts(data)` | Data frame containing `cancer_type`, `n`, `y` | Validated three-column data frame. Checks unique nonempty cancer labels, integer counts, positive sample sizes and `0 <= y <= n`. Stops on invalid input. |
| `prepare_model_data(data, group_col, outcome_col, id_col)` | Aggregated counts or patient-level data with a group, binary mutation status and unique patient ID | One row per cancer type with `n` and `y`. Aggregated counts are validated directly; patient-level input is aggregated after checking IDs and outcomes. |
| `check_positive(...)` | One or more numeric parameters | Checks that every parameter is a positive finite scalar; stops otherwise. Used for Beta and Gamma parameters. |
| `make_summary(data, model, mean, lower, upper, posterior_sd)` | Grouped data and posterior summaries | Standardized data frame with observed proportions, posterior mean, SD, credible interval endpoints and shrinkage relative to the observed proportion. |
| `select_demo_cancers(data)` | Full grouped cancer summary | Selects Colorectal Cancer, Esophagogastric Cancer and Small Bowel Cancer in a fixed order; stops if any are missing. Used only for the real-data demonstration, not simulation. |

### 2. Statistical model fitting

| Function | Input | Output and purpose |
| --- | --- | --- |
| `fit_no_pooling(data, a=1, b=1, interval=TRUE)` | Counts and independent Beta prior parameters | One posterior summary per cancer. Uses the conjugate posterior `Beta(a+y, b+n-y)` independently for each cancer. |
| `fit_complete_pooling(data, a=1, b=1, interval=TRUE)` | Counts and common Beta prior parameters | One common posterior based on total mutations and total patients; returns the same posterior summary for each cancer. |
| `fit_hyper_grid(data, shape=2, rate=0.1, mu_a=1, mu_b=1, grid_n=160, tail=1e-8)` | Counts, hyperprior parameters and grid settings | Data frame of candidate `mu`, `log_kappa`, `kappa`, `alpha`, `beta` and normalized joint posterior weights. Uses beta-binomial marginal likelihoods and the log-kappa Jacobian. Includes boundary mass as an attribute. |
| `mixture_quantile(prob, A, B, w)` | Target probability, conditional Beta shapes and normalized grid weights | Numerical quantile of the weighted Beta mixture, solving `sum(w * pbeta(x, A, B)) = prob`. Used for equal-tailed credible intervals. |
| `fit_partial_pooling(data, shape=2, rate=0.1, mu_a=1, mu_b=1, grid_n=160, interval=TRUE, details=FALSE)` | Counts and hierarchical hyperprior/grid settings | Group-specific posterior means, SDs and credible intervals after integrating out hyperparameters. Requires at least two groups. With `details=TRUE`, returns a list containing `summary` and `grid`. |
| `fit_all_models(data, shape=2, rate=0.1, grid_n=160, interval=TRUE, mu_a=1, mu_b=1)` | Any valid grouped counts and model settings | Stacked summaries from all three models (`3 * K` rows for K groups). Main entry point for the simulation module; does not select particular cancers. |

#### How partial pooling is implemented

1. Construct a midpoint grid over `mu` and `log(kappa)` (25,600 points when `grid_n=160`).
2. At each grid point, evaluate the log hyperprior and the sum of the beta-binomial log marginal likelihoods from all cancers. Add `log(kappa)` for the change of variables from kappa to log(kappa).
3. Normalize the resulting weights. The grid approximates the joint posterior of the shared hyperparameters, not a grid of cancer-specific mutation probabilities.
4. For cancer i, the conditional posterior at grid point j is `Beta(y_i + mu_j*kappa_j, n_i-y_i + (1-mu_j)*kappa_j)`.
5. Average the conditional means using the normalized weights. Compute the posterior variance by the law of total variance and credible intervals by inverting the mixture CDF with `mixture_quantile()`.

This deterministic numerical integration is not MCMC. It accounts for hyperparameter uncertainty rather than substituting fixed posterior means for the hyperparameters. `interval=FALSE` skips quantile calculation but still calculates posterior means and SDs.

### 3. Posterior sampling and the real-data workflow

| Function | Input | Output and purpose |
| --- | --- | --- |
| `draw_posteriors(data, grid, draws=4000, seed=777, a=1, b=1)` | Counts, fitted hyperparameter grid and random seed | List with `p` (draw, cancer_type, model, p) and `hyper` (draw, mu, kappa). Samples one shared hyperparameter pair per iteration for all partial-pooling groups and one common probability per iteration for complete pooling. The draws support density visualization; intervals are computed separately by quantile inversion. |
| `draw_prior(shape=2, rate=0.1, draws=4000, seed=778)` | Gamma prior parameters and random seed | Prior draws of mu, kappa, two hypothetical group probabilities and their absolute difference. Illustrates prior-implied heterogeneity; retained for reuse but not used by the current demonstration. |
| `fit_real_demo(data, shape=2, rate=0.1, grid_n=160, refined_grid_n=320, draws=4000, seed=777)` | Full cancer-summary data frame and fitting settings | Selects the three demonstration cancers, compares coarse and refined partial-pooling fits, fits all three models and generates posterior draws. Returns `data`, `results`, `posterior_draws`, `hyper_draws`, `mu_mean`, `kappa_mean` and `diagnostics`. Stops if posterior means/interval endpoints change by more than 0.0001 or refined-grid boundary mass exceeds 0.01. |
| `export_real_demo(demo, output_dir="data")` | List from `fit_real_demo()` and output directory | Writes `bayesian_results.csv` and `bayesian_posterior_draws.csv`; invisibly returns the input list. This function intentionally has a file-writing side effect. |

### 4. Visualization and interaction

| Function | Input | Output and purpose |
| --- | --- | --- |
| `pooling_model_order()` | None | Character vector specifying No, Complete and Partial pooling order consistently across plots. |
| `pooling_model_colors()` | None | Named character vector mapping the three models to consistent colors. |
| `plot_pooling_forest(results)` | Model-summary data frame with interval endpoints | ggplot object comparing posterior means and 95% credible intervals; Figure 2. |
| `plot_posterior_density(draws, selected_cancer)` | Posterior draws and a cancer label | ggplot density curves for the three models in the selected cancer; Figure 3. Changing the cancer filters draws without refitting. |
| `shared_beta_density(mu, kappa, points=501)` | Fixed shared-distribution mean and concentration | Data frame of probability-grid values `p` and their Beta densities, evaluated at interior points of (0,1). |
| `plot_shared_beta(mu, kappa)` | Fixed shared-distribution mean and concentration | ggplot of `Beta(mu*kappa, (1-mu)*kappa)`; Figure 4A. Slider values are illustrative and do not change the fitted real-data models. |

### 5. Examples and output contract

Run from the repository root:

```r
source("R/bayesian_models.R")
counts <- read.csv("data/cancer_summary_all.csv")
selected <- select_demo_cancers(counts)

# Inspect each statistical component separately.
np <- fit_no_pooling(selected)
cp <- fit_complete_pooling(selected)
pp <- fit_partial_pooling(selected, details = TRUE)
head(pp$grid)
pp$summary

# Reproduce Part 3, export dashboard data, and display its figures.
demo <- fit_real_demo(counts)
demo$diagnostics
export_real_demo(demo)
plot_pooling_forest(demo$results)
plot_posterior_density(demo$posterior_draws, "Small Bowel Cancer")
plot_shared_beta(mu = 0.65, kappa = 24)
```

The model summary has one row per cancer and model. The key fields are:

- `n`, `y`, `observed`: patients, mutation count and observed proportion (`y/n`).
- `posterior_mean`, `posterior_sd`: posterior expectation and standard deviation on the probability scale.
- `lower`, `upper`: equal-tailed 95% credible interval endpoints (NA when intervals are disabled).
- `shrinkage`: posterior mean minus the observed proportion, on the probability scale.
- `change_pp`: added by `fit_real_demo()`; 100 times the difference between the current model's posterior mean and the no-pooling posterior mean for the same cancer.

For three cancers, the real-data results have nine rows and the default posterior-draw export has 36,000 rows (3 cancers x 3 models x 4,000 draws). The simulation module can call `fit_all_models()` directly in each independent replication, avoiding the real-data selection, plotting and file exports. Keeping these responsibilities separate supports functional composition and parallel computation.

## Reproduce the analysis

Install R, Quarto, and the packages shiny, ggplot2, scales, knitr and rmarkdown. Run from the repository root:

```bash
Rscript -e 'source("R/bayesian_models.R"); export_real_demo(fit_real_demo(read.csv("data/cancer_summary_all.csv")))'
quarto serve bayesian_model.qmd
```

The default hyperprior on kappa is Gamma(2, 0.1), in shape-rate form. The prior on mu is uniform. The real-data fit compares 160 and 320 midpoint grids for numerical convergence. The R implementation uses seed 777 for posterior draws. The supplied CSVs were calculated using an independent equivalent Python numerical implementation; regenerating them in R may change the Monte Carlo samples. R/Quarto rendering has not yet been tested.

## Simulation handoff

The original base-R fitting functions and signatures are retained. For example:

```r
source("R/bayesian_models.R")
counts <- data.frame(cancer_type = c("A", "B", "C"),
                     n = c(20, 20, 20), y = c(6, 8, 10))
fit_all_models(counts, shape = 2, rate = 0.1, grid_n = 160,
               interval = TRUE)
```

The return columns remain cancer_type, n, y, observed, model, posterior_mean, posterior_sd, lower, upper, shrinkage. Keep interval = TRUE for coverage. Simulation independently selects low, medium and high heterogeneity scenarios and can run without rendering the QMD.

## Dashboard handoff

- Figure 2 uses `bayesian_results.csv` (posterior_mean, lower, upper); change_pp is the change from no pooling in percentage points.
- Figure 3 uses `bayesian_posterior_draws.csv` (draw, cancer_type, model, p), or `plot_posterior_density()` for the selected cancer.
- Figure 4A displays the shared Beta distribution using `plot_shared_beta(mu, kappa)`.
- Figure 4B uses the same sliders and a cancer selector. Its solid curve is the conditional Beta posterior with shapes `y + mu*kappa` and `n-y + (1-mu)*kappa`. Its fixed no-pooling (dashed) and complete-pooling (dot-dash) curves use the same posterior draws and model colors as Figure 3. Moving either slider updates only the conditional partial-pooling curve. The caption gives the observed proportion, conditional posterior mean and weight on the shared mean, `kappa/(n+kappa)`. Both panels run in the Shiny QMD using the existing model outputs.
- The QMD is a standalone Shiny demonstration, not the final integrated dashboard. The plotting and modeling helpers can be sourced independently.

Partial pooling changes the estimate most for Small Bowel Cancer. Its narrower credible interval does not establish improved accuracy; Part 4 evaluates accuracy and coverage against known truths.
