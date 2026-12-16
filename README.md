# Bayesian Pooling Explorer

**Final Project | 140.777 Statistical Programming Paradigms and Workflows**

Johns Hopkins Bloomberg School of Public Health

## Overview

How much information should we share across groups when
estimating group-specific probabilities?

Using TP53 mutation data across cancer types, this project
explores how different Bayesian pooling strategies balance
group-specific information with information shared across
groups.

We combine real-world genomic data, Bayesian hierarchical
modeling, resampling simulations, parallel computing, and
interactive visualization to investigate how sample size
and between-group heterogeneity influence statistical
estimation.

## Data

The data were obtained from the MSK-IMPACT Clinical Sequencing
Cohort (MSK, Nature Medicine, 2017) through the
[cBioPortal](https://www.cbioportal.org/study/summary?id=msk_impact_2017)
API using the `cbioportalR` package.

The cleaned dataset contains 10,306 patients across 58 cancer
types. TP53 mutation status is represented as a binary outcome
at the patient level and aggregated into cancer-specific
mutation counts.

## Project Components

### 1. Data Collection and Exploration

We retrieve genomic and clinical data through the cBioPortal
API, perform patient-level data cleaning, and visualize
variation in observed TP53 mutation prevalence across cancer
types.

### 2. Bayesian Pooling Models

We implement and compare three Bayesian estimation strategies.

| Model | Information Sharing |
|---|---|
| No Pooling | Each cancer type is estimated independently. |
| Complete Pooling | All cancer types share a common mutation probability. |
| Partial Pooling | Cancer-specific probabilities are linked through a shared hierarchical distribution. |

### 3. Real Data Analysis

We compare posterior estimates and credible intervals for
Colorectal Cancer, Esophagogastric Cancer, and Small Bowel
Cancer.

These three cancer types illustrate how differences in sample
size influence posterior uncertainty and shrinkage under
partial pooling.

### 4. Simulation Study

We conduct a resampling study to evaluate model performance
across different levels of between-group heterogeneity.

- 100 combinations of three cancer types
- 30 patients sampled per cancer type without replacement
- 100 repetitions per combination
- Mean squared error (MSE) as the performance metric

Full-cohort mutation proportions serve as reference
probabilities. Sequential and parallel implementations are
compared to evaluate computational efficiency.

## Computational Workflow

The project is organized around reusable R functions and
reproducible Quarto documents.

- **Functional programming** — Reusable modeling functions
  support both real-data analysis and simulation.
- **Parallel computing** — Independent simulation tasks are
  distributed across workers using `future` and `future.apply`.
- **Interactive visualization** — Shiny and Quarto allow users
  to explore posterior distributions and hierarchical model
  hyperparameters.
- **Reproducibility** — Fixed random seeds and saved
  intermediate results support reproducible analyses.

## Repository Structure

| File or Directory | Description |
|---|---|
| [data_collection.qmd](data_collection.qmd) | Data retrieval, cleaning, and exploratory analysis |
| [bayesian_model.qmd](bayesian_model.qmd) | Bayesian model introduction and interactive real-data analysis |
| [simulation_analysis.qmd](simulation_analysis.qmd) | Resampling study and computational performance comparison |
| [R/bayesian_models.R](R/bayesian_models.R) | Reusable Bayesian estimation functions |
| [R/simulation_plots.R](R/simulation_plots.R) | Simulation visualization functions |
| [data/](data/) | Cleaned datasets and saved analysis outputs |
| [README-bayesian.md](README-bayesian.md) | Detailed Bayesian modeling documentation |

## Getting Started

### Requirements

Install R and Quarto, followed by the required R packages.

```r
install.packages(c(
  "cbioportalR",
  "tidyverse",
  "shiny",
  "future",
  "future.apply",
  "scales",
  "knitr",
  "rmarkdown"
))
```

### Running the Analysis

Run the following commands from the repository root.

**Data collection and preprocessing**

```bash
quarto render data_collection.qmd
```

This step is optional when using the cleaned datasets
included in the repository.

**Interactive Bayesian analysis**

```bash
quarto serve bayesian_model.qmd
```

### Deploying the interactive dashboard to GitHub Pages

The Shiny dashboard can also run entirely in the browser through Shinylive,
so GitHub Pages does not need an R/Shiny server. The exported app uses the
posterior and simulation results already saved in `data/`.

Install Shinylive and the dashboard's plotting packages, then export locally:

```r
install.packages(c("shinylive", "plotly"))
```

```bash
Rscript scripts/build-shinylive.R site
```

The generated site can be previewed with
`httpuv::runStaticServer("site")`. A GitHub Actions workflow deploys it whenever
changes are pushed to `main`. In the repository settings, set **Settings >
Pages > Build and deployment > Source** to **GitHub Actions**. The first
deployment is available from the **Actions** tab after the workflow succeeds.

The browser runs the saved analysis outputs; it does not rerun the model-fitting
or simulation pipeline. On first load, Shinylive downloads the WebAssembly
build of Plotly and its dependencies from the webR package repository.

**Simulation analysis**

```bash
quarto render simulation_analysis.qmd
```

Rendering the simulation document requires a LaTeX
installation. The document loads saved simulation results
by default. To regenerate these results, enable the
computation chunks in Sections 3.3 and 3.4 before rendering.

## Acknowledgments

We acknowledge Memorial Sloan Kettering Cancer Center and
cBioPortal for making the genomic and clinical data publicly
available.
