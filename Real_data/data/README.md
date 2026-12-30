# Data for Section 6 and Appendix E

## NYC Yellow Taxi

The original data are the [NYC TLC Yellow Taxi trip records](https://www.nyc.gov/site/tlc/about/tlc-trip-record-data.page) for 2013–2022. Each business day gives a 69 × 69 × 24 array of Manhattan trip counts by pick-up zone, drop-off zone and hour. The analysis subtracts the centred 63-business-day mean from each series. The first and last 31 days are omitted.

`taxi.rds` contains the following inputs.

- `dates` gives the 2457 retained business dates from 13 February 2013 to 4 November 2022. The calendar uses the original day indices and dates saved with the candidate intervals, including the final right endpoint.
- `dimensions` gives the three dimensions of the observed arrays.
- `factors` contains the estimated pseudo-factors (`G_proj`) from the 13 `roll63` PCA fits in the order of (E.1). The estimated rank is (1, 1, 1). The other 12 specifications are fixed. Time is the last dimension.
- `lr` contains the LR locations indexed by the product of the three factor numbers. `tenseg` contains the TenSeg locations and `cp_rank` is the CP decomposition rank chosen by NORMO. All locations index `dates` starting at one.

The notebook starts here. Re-aggregating trips, estimating the taxi factors and refitting LR and TenSeg require the original large arrays. The TFMseg locations and mode statistics are computed in the notebook.

## Fama–French portfolios

`fama_french.rds` contains the monthly [100 portfolios formed on size and book-to-market](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/Data_Library/det_100_port_sz.html) used in the paper. The equal-weighted and value-weighted return arrays (`dt_equal` and `dt_value`) each have dimensions 570 × 10 × 10. The first dimension runs from January 1974 to June 2021. Each series has 161 missing entries, recorded as `NA`. Use the supplied sample to retain the values and missingness of the original analysis.

The notebook moves time to the last dimension for `TFMseg()`. It uses the original monthly returns without rolling demeaning. The LR simulation seed is 900. The CP decomposition at rank `r` uses seed `2026 + r`, at most 25 iterations and tolerance 1e-5. NORMO uses a cutoff of 0.7 and a maximum rank of 20.
