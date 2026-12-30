# TFMseg

R code for [Detection and Mode-Identification of Multiple Change Points in Tensor Factor Models](https://arxiv.org/abs/2604.11300v2) by Yuqi Zhang, Zetai Cen and Haeran Cho.

## Example

Run the following from the repository root. For complete observations with estimated factor numbers, install `RTFA` first.

```r
source("Method_funcs/TFMseg.R")
source("Method_funcs/mode_identification.R")

X <- readRDS("data_example.rds")$X
fit <- TFMseg(X)
fit$est.cp
id_modes(fit)$changed
```

The last dimension of `X` indexes time. The example returns 400, 799 and 1199, with modes 1, 2 and 3 identified in turn. See [example.Rmd](example.Rmd) for the factor estimates and further options.

| Argument | Meaning |
| --- | --- |
| `ranks = NULL` | Estimate the factor numbers. Supply one per mode to fix them. |
| `n_cps = NULL` | Estimate the number of changes. Use e.g. `n_cps = 3` if it is known. |
| `threshold = NULL` | Use the calibrated cutoff when estimating the number of changes. |
| `trim = NULL` | Trim `floor(0.25 * T / log(T))` observations at each end. |
| `bandwidth = NULL` | Use Bartlett lags up to `floor(T^0.15)`. Zero uses lag zero only. |
| `tie_breaking = FALSE` | Keep the seeded interval order for ties in length. Set to `TRUE` to favour larger statistics. |

`TFMseg()` estimates the pseudo-factors and standardises the detector separately on each interval. `TFMseg_global_lrv()` uses one covariance estimate for the whole series and its original calibration. For incomplete matrix or order-three tensor series, use `NA` for missing observations and install `tensorMiss`.

## Running the notebooks

The computations were tested with R 4.5.0. To use the versions in [renv.lock](renv.lock), install `renv`, run `renv::activate()` in the repository root and then run `renv::restore()` after R restarts. Alternatively, install the direct dependencies from CRAN.

```r
install.packages(c("RTFA", "tensorMiss", "ggplot2", "ggh4x", "scales",
                   "knitr", "kableExtra", "rmarkdown", "rTensor", "ccid",
                   "ggtext", "cowplot", "patchwork"))
```

Rendering requires Pandoc, which is included with RStudio. Run each notebook from the repository root.

```r
rmarkdown::render("example.Rmd")
rmarkdown::render("real_data.Rmd")
rmarkdown::render("simulation.Rmd", params = list(quick = TRUE),
                  output_file = "simulation-trial.html")
rmarkdown::render("simulation.Rmd")  # full experiment
```

## Real data

[real_data.Rmd](real_data.Rmd) reproduces the applications in Section 6 and Appendix E. 

| Figure | Series | Factor numbers |
| --- | --- | --- |
| 1 | NYC Yellow Taxi and equal-weighted Fama–French returns | (4, 2, 2) and (2, 2) |
| 4 | NYC Yellow Taxi | 13 specifications in (E.1) |
| 5 | Equal-weighted returns | All nine pairs in {1, 2, 3} × {1, 2, 3} |
| E.1 | Value-weighted returns | The same nine pairs |

The taxi analysis starts from the projected pseudo-factors. It reruns TFMseg detection and mode identification, using saved LR and TenSeg locations. The Fama–French analysis starts from the incomplete monthly returns and reruns all three methods. See the [input data notes](Real_data/data/README.md) for details.

The notebook saves four PDFs, the estimates and scaled statistics in CSV files, the fitted results and the R session information in `results/real_data/`. To redraw the figures after rendering, run

```r
source("Real_data/plots.R")
out <- readRDS("results/real_data/real_data.rds")
plot(out$taxi, type = "heatmap", compare = out$equal)  # Figure 1
plot(out$taxi)                                       # Figure 4
plot(out$equal)                                      # Figure 5
plot(out$value)                                      # Figure E.1
```

## Simulations

Simulations use `tie_breaking = FALSE`. The trial uses three replications at one setting and omits LR. The full run covers Figures 2–3, Table 1, Figures D.1–D.13 and Tables D.1–D.47. Each section in [simulation.Rmd](simulation.Rmd) gives the corresponding numbers. The notebook uses the fitted detection threshold from Appendix C. It does not repeat the separate threshold calibration or the empirical applications.

The full results and session information are saved under `results/full/`. The trial writes to `results/trial/`. Use saved results to redraw figures without rerunning the simulations.

```r
for (f in list.files(c("Method_funcs", "Simulation"), pattern = "[.]R$", full.names = TRUE))
  source(f)

runs <- readRDS("results/full/simulations.rds")
plot(runs$s1_uneq, type = "histogram", times = c(400, 1600))
plot(runs$s1_eq, type = "histogram", compare = runs$miss_eq, times = c(400, 1600))
plot(runs$s1_eq, type = "runtime", compare = runs$s1_eq_indep)
plot(runs$s3, type = "boxplot", times = 400, layout = "row", ylim = c(0, 0.05))
paper_table(runs$s1_uneq, type = "identification")
```

For one setting, call `simulate_detection()` or `simulate_loadings()` with a vector of sample sizes and a list of dimensions. The original detection summary and HTML table remain available as `out$summary` and `out$table`.

```r
out <- simulate_detection("S1", dependent = TRUE, spacing = "unequal",
                          times = 400, dimensions = list(c(10, 10, 10)),
                          methods = "TFMseg", n_rep = 100)
out$summary
mode_summary(out)
```

### Reproducibility

- Each setting uses seeds 901–1000. The DGP retains the original order of random draws.
- The “Exact 3” subset requires three estimates and a hit within `round(2 * log(T))` of every true location. 
- Identification reuses each retained TFMseg fit. The scaled threshold is 3.8, including S3. The S3 boxplots use only replications with a correctly located change and the correct set of modes.

The simulation cache checks the source files and software versions. If you have checkpoints from another version, use a new directory, for example `params = list(cache_dir = "results/new-cache")`.

Both analysis notebooks use one worker by default. On macOS or Linux, pass `params = list(workers = 4)` to `rmarkdown::render()` to run four fits or replications at a time. Use one worker on Windows.

## Code

The two files under `Method_funcs/` implement the method. Under `Simulation/`, `DGP.R` generates data, `detection.R` and `loadings.R` run the experiments, and `LR.R` implements the likelihood-ratio benchmark. The shared grid, figures and tables are in `grid.R`, `plots.R` and `tables.R`. The real-data analysis and plotting functions are in `Real_data/analysis.R` and `Real_data/plots.R`.
