# Bayesian Pooling Explorer

**[Open the interactive dashboard](https://fuxinchai.github.io/Project-140.777-Statistical-Programming-Paradigms-and-Workflows/)** · [Final report (PDF)](final-report.pdf) · [Report source (Quarto)](final-report.qmd) · [Presentation slides](https://docs.google.com/presentation/d/1Vfa4z_KW4Yyn8QNf_vBFLpONEHCcgH74s2Z0j6NGmnA/edit)

BSPH 140.777 · Statistical Programming Paradigms and Workflows · Fall 2026  
Johns Hopkins Bloomberg School of Public Health

**Team**  
Chengyu Sun, Fuxin Chai (team lead), Shuyu Zhang and Youchuan Li

## When does sharing data across cancer types improve estimates of TP53 mutation prevalence?

In our cohort, 18 of 34 patients with small bowel cancer had a reported TP53 mutation. We also had records for 977 patients with colorectal cancer and 315 with esophagogastric cancer. How much should those larger groups influence the estimate for small bowel cancer?

We built this dashboard for biostatistics students to compare three approaches. No pooling estimates each rate separately. Complete pooling assumes one common rate. Partial pooling allows rates to differ while estimating a shared distribution across cancer types.

## Try the dashboard

The [dashboard](https://fuxinchai.github.io/Project-140.777-Statistical-Programming-Paradigms-and-Workflows/) runs in a browser through Shinylive. The first visit may take a moment while R packages load. No local installation is required.

1. **Data collection** — Hover over a point to see the patient count and the number with a reported mutation. Check the denominator for a cancer type with an extreme rate.
2. **Three models** — Compare the assumptions each model makes about sharing information.
3. **Real data** — Switch cancer types to compare posterior uncertainty. In the lower panel, keep the sliders fixed and switch from small bowel to colorectal cancer. Watch how the weight on the shared mean changes. The sliders illustrate fixed values of μ and κ. The fitted model above averages over uncertainty in both parameters.
4. **Subsampling experiment** — Move the SD slider or click a point to select a trio. Compare model errors across 100 rounds, then inspect a single saved round.

## What we found

Partial pooling raised the small bowel cancer estimate from 52.8% to 58.0%. The estimates for the other two cancers changed by less than 0.2 percentage points each.

To study accuracy, we separately selected 100 trios from 24 cancer types with at least 100 patients each. In every round we sampled 30 patients per cancer type without replacement and fit all three models to the same counts. We measured mean squared error (MSE) against the full-cohort proportions.

| SD of the three full-cohort proportions | Model with the lowest MSE most often | Trios won |
|---|---|---:|
| Below 0.05 | Complete pooling | 12 of 13 |
| 0.05 to 0.14 | Partial pooling | 21 of 24 |
| Above 0.14 | No pooling | 62 of 63 |

These ranges describe the selected trios. They do not establish cutoffs for new datasets. Small bowel cancer had too few patients to enter this experiment, so we cannot conclude that its higher estimate was more accurate.

## Run locally

Clone the repository and run all commands from its root directory.

```bash
git clone https://github.com/FuxinChai/Project-140.777-Statistical-Programming-Paradigms-and-Workflows.git
cd Project-140.777-Statistical-Programming-Paradigms-and-Workflows
```

Install [R](https://cran.r-project.org/) and [Quarto](https://quarto.org/). In the R console, install the packages needed for the dashboard and report.

```r
install.packages(c("knitr", "rmarkdown", "shiny", "plotly", "dplyr", "ggplot2", "scales"))
```

### Open the full dashboard

```bash
quarto serve shiny-dashboard.qmd
```

Open the local URL printed in the terminal. Press Ctrl+C to stop the server before running another command in the same terminal. The dashboard reads saved results from [data/](data/).

### Render the final report

PDF output requires LaTeX. If needed, run `quarto install tinytex` once in the terminal.

```bash
quarto render final-report.qmd
```

This creates `final-report.pdf`. The report refits the real-data example, checks patient counts and posterior summaries, compares the saved sequential and parallel results, and recalculates the error summaries. It uses the included data without contacting cBioPortal or rerunning the 10,000 subsampling rounds.

## Rebuild the analysis (optional)

The following steps write files in `data/` and regenerate plotting functions in `R/`. Use a separate working copy if you want to preserve the submitted results. In R, install the additional packages first.

```r
install.packages(c("cbioportalR", "tidyverse", "future", "future.apply"))
```

| Step | Terminal command | What it does |
|---|---|---|
| Collect data | `quarto render data_collection.qmd` | Queries the public cBioPortal API and writes patient-level records and cancer-specific counts. Requires internet access. |
| Fit the Bayesian models | `quarto serve bayesian_model.qmd` | Opens the separate modeling document and exports posterior summaries and draws. Stop the server with Ctrl+C when finished. |
| Analyze subsamples | `quarto render simulation_analysis.qmd` | Loads the saved sequential and parallel runs by default and exports simulation summaries and figures. |

To generate new simulation runs, change `#| eval: false` to `#| eval: true` in **both Sections 3.3 and 3.4** of [simulation_analysis.qmd](simulation_analysis.qmd) before rendering. Run both steps after refreshing cohort data to avoid mixing new counts with old simulations. The report checks the submitted cohort and results, so review those checks if the source data change.

The analysis reuses [Bayesian model functions](R/bayesian_models.R) across the real-data and subsampling analyses. We used `map_dfr()` for repeated samples and `future_lapply()` to distribute trios across five workers. With the same seed, the stored results matched across all 90,000 rows. Elapsed time fell from 439.53 to 78.02 seconds on our machine.

## Dashboard deployment

The [GitHub Actions workflow](.github/workflows/deploy-shinylive.yml) builds and deploys the site on pushes to `main`. It uses [the export script](scripts/build-shinylive.R), [dashboard source](shiny-dashboard.qmd), [cohort plot](R/prevalence_plot.R), [simulation plots](R/simulation_plots.R) and saved results.

To preview the browser build locally, install `shinylive` and `httpuv` in R, then run these commands in the terminal.

```bash
Rscript scripts/build-shinylive.R site
Rscript -e 'httpuv::runStaticServer("site")'
```

## Data, references and acknowledgments

We used the public [MSK-IMPACT Clinical Sequencing Cohort](https://www.cbioportal.org/study/summary?id=msk_impact_2017) (study ID `msk_impact_2017`). We excluded patients associated with multiple cancer types and counted a patient as positive if any sample had a reported TP53 mutation. The cleaned cohort contains 10,306 patients across 58 cancer types. The proportions describe this sequenced cohort.

We thank Memorial Sloan Kettering Cancer Center and cBioPortal for making the data available. See [Zehir et al. (2017)](https://doi.org/10.1038/nm.4333) for the cohort, [Cerami et al. (2012)](https://doi.org/10.1158/2159-8290.CD-12-0095) for cBioPortal, and the [final report](final-report.pdf) for modeling references and individual contributions.

**Generative AI disclosure**  
We used OpenAI ChatGPT and Codex to revise the dashboard layout, prepare presentation materials, draft the report and README, and write code for figures and reproducibility checks. The reported estimates come from the project data and R analysis.
