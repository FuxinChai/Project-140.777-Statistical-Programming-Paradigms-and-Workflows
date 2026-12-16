# Bayesian Pooling Explorer

This Quarto website uses project data and model functions from main at 9ab05a7.
Run the commands below from this folder. Replace the path with a checkout of the
project repository. R needs jsonlite. The controlled experiment uses four parallel
workers on systems that support them.

```sh
Rscript controlled-experiment.R /path/to/project
Rscript build-data.R /path/to/project
quarto render dashboard.qmd --output index.html
mv index.html dashboard_files dist/
```

Use a static web server to serve the dist directory. The final resampling study
uses the upstream simulation_results.csv. The controlled nine-scenario study
uses observed cBioPortal rates to generate binomial counts. It runs separately
and averages its interval coverage over the cancer types and simulated datasets.
