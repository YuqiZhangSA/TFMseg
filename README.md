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

The last dimension of `X` indexes Time. The example returns 400, 799 and 1199, with modes 1, 2 and 3 identified in turn. See [example.Rmd](example.Rmd) for the factor estimates and further options.

| Argument | Meaning |
| --- | --- |
| `ranks = NULL` | Estimate the factor numbers. Supply one per mode to fix them. |
| `n_cps = NULL` | Estimate the number of changes. Use e.g. `n_cps = 3` if it is known. |
| `threshold = NULL` | Use the calibrated cutoff when estimating the number of changes. |
| `trim = NULL` | Trim `floor(0.25 * T / log(T))` observations at each end. |
| `bandwidth = NULL` | Use Bartlett lags up to `floor(T^0.15)`. Zero uses lag zero only. |
| `tie_breaking = FALSE` | Keep the seeded interval order for ties in length. Set to `TRUE` to favour larger statistics. |

`TFMseg()` estimates the pseudo-factors and standardises the detector separately on each interval. `TFMseg_global_lrv()` uses one covariance estimate for the whole series and its original calibration. For incomplete order-three series, use `NA` for missing observations and install `tensorMiss`.

## Simulations

The computations were tested with R 4.5.0. To use the versions in [renv.lock](renv.lock), install `renv`, run `renv::activate()` in the repository root and then run `renv::restore()` after R restarts. Alternatively, install the direct dependencies from CRAN.

```r
install.packages(c("RTFA", "tensorMiss", "ggplot2", "ggh4x", "scales",
                   "knitr", "kableExtra", "rmarkdown"))
```

Rendering requires Pandoc, which is included with RStudio. Both notebooks source their own functions.

```r
rmarkdown::render("example.Rmd")
rmarkdown::render("simulation.Rmd", params = list(quick = TRUE),
                  output_file = "simulation-trial.html")
rmarkdown::render("simulation.Rmd")  # full experiment
```

The trial uses three replications at one setting and omits LR. The full run covers Figures 2–3, Table 1, Figures D.1–D.13 and Tables D.1–D.47. Each section in [simulation.Rmd](simulation.Rmd) gives the corresponding numbers. The notebook uses the fitted detection threshold from Appendix C. It does not repeat the separate threshold calibration or the empirical applications.

The full results, session information and numerical comparison are saved under `results/full/`. The trial writes to `results/trial/`. Use saved results to redraw figures without rerunning the simulations.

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

## Reproducibility

- Each setting uses seeds 901–1000. The DGP retains the original order of random draws. 
- The “Exact 3” subset requires three estimates and a hit within `round(2 * log(T))` of every true location. This is the rule behind the reported counts.
- Identification reuses each retained TFMseg fit. The scaled threshold is 3.8, including S3. The S3 boxplots use only replications with a correctly located change and the correct set of modes.

The two files under `Method_funcs/` implement the method. Under `Simulation/`, `DGP.R` generates data, `detection.R` and `loadings.R` run the experiments, and `LR.R` implements the likelihood-ratio benchmark. The shared grid, figures and tables are in `grid.R`, `plots.R` and `tables.R`.
