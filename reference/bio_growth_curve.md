# Primary microbial growth curves

Fits the primary growth models of predictive microbiology to log
population size (cell counts, colony-forming units or optical density)
over time, and reports the lag time, maximum specific growth rate and
asymptotic increase for each culture:

- `"gompertz"` and `"logistic"`: the modified forms of Zwietering et al.
  (1990), parameterised directly by \\\mu\_{max}\\, \\\lambda\\ and
  \\A\\;

- `"richards"`: the Zwietering form of the Richards curve with an extra
  shape parameter \\\nu\\;

- `"baranyi"`: the Baranyi and Roberts (1994) model, the current
  standard in food microbiology (for example ComBase and DMFit).

All models are fitted by least squares to \\y = \log N\\ (natural
logarithm), with the initial level \\y_0\\ estimated, so `mu_max` is the
specific growth rate in reciprocal time units and `doubling_time` is
`log(2) / mu_max`. Several starting values are tried and the best fit is
kept. Model choice can be made with the AIC from
[glance()](https://tidybiotek.in4metrix.dev/reference/broom_bio.md).

## Usage

``` r
bio_growth_curve(
  .data,
  time,
  value,
  .by = NULL,
  model = c("gompertz", "logistic", "richards", "baranyi"),
  transform = c("log", "none")
)
```

## Arguments

- .data:

  A data frame or tibble.

- time, value:

  \<[`tidy-select`](https://dplyr.tidyverse.org/reference/dplyr_tidy_select.html)\>
  Time and population size columns.

- .by:

  \<[`tidy-select`](https://dplyr.tidyverse.org/reference/dplyr_tidy_select.html)\>
  Optional columns identifying separate cultures or runs.

- model:

  One of `"gompertz"`, `"logistic"`, `"richards"` or `"baranyi"`.

- transform:

  `"log"` (the default) takes natural logarithms of `value`; `"none"`
  uses `value` as it is, for data already on a log scale (the parameters
  are then in those units).

## Value

A `<bio_assay>` with one row per culture: the `.by` columns, `y0`, `A`
(the increase in log population), `mu_max`, `lambda` (lag time), `nu`
(Richards only), `doubling_time`, `sigma`, `nobs` and `converged`.
Standard errors and intervals are in
[tidy()](https://tidybiotek.in4metrix.dev/reference/broom_bio.md),
fitted values in
[augment()](https://tidybiotek.in4metrix.dev/reference/broom_bio.md) and
the curves in
[autoplot()](https://tidybiotek.in4metrix.dev/reference/autoplot_bio.md).

## References

Zwietering, M. H., Jongenburger, I., Rombouts, F. M. and van 't Riet, K.
(1990). Modeling of the bacterial growth curve. Applied and
Environmental Microbiology, 56, 1875-1881.
[doi:10.1128/aem.56.6.1875-1881.1990](https://doi.org/10.1128/aem.56.6.1875-1881.1990)

Baranyi, J. and Roberts, T. A. (1994). A dynamic approach to predicting
bacterial growth in food. International Journal of Food Microbiology,
23, 277-294.
[doi:10.1016/0168-1605(94)90157-0](https://doi.org/10.1016/0168-1605%2894%2990157-0)

## Examples

``` r
growth <- bio_growth_curve(fermentation_sim, time_h, biomass_g_l,
  .by = reactor, model = "baranyi"
)
growth
#> # A bio_assay: growth_curve: 3 x 9
#>   reactor    y0     A mu_max lambda doubling_time  sigma  nobs converged
#>   <chr>   <dbl> <dbl>  <dbl>  <dbl>         <dbl>  <dbl> <int> <lgl>    
#> 1 R1      -2.39  4.10  0.759  1.35          0.913 0.0934    15 TRUE     
#> 2 R2      -2.46  4.83  0.696  0.959         0.997 0.134     15 TRUE     
#> 3 R3      -2.45  5.22  0.681  0.896         1.02  0.120     15 TRUE     
tidy(growth)
#> # A tibble: 12 × 8
#>    reactor term   estimate std.error statistic  p.value conf.low conf.high
#>    <chr>   <chr>     <dbl>     <dbl>     <dbl>    <dbl>    <dbl>     <dbl>
#>  1 R1      y0       -2.39     0.0819    -29.2  9.10e-12  -2.57      -2.21 
#>  2 R1      A         4.10     0.0978     42.0  1.71e-13   3.89       4.32 
#>  3 R1      mu_max    0.759    0.0460     16.5  4.15e- 9   0.658      0.860
#>  4 R1      lambda    1.35     0.283       4.75 5.99e- 4   0.723      1.97 
#>  5 R2      y0       -2.46     0.119     -20.7  3.62e-10  -2.72      -2.20 
#>  6 R2      A         4.83     0.148      32.7  2.58e-12   4.50       5.15 
#>  7 R2      mu_max    0.696    0.0485     14.3  1.84e- 8   0.589      0.802
#>  8 R2      lambda    0.959    0.410       2.34 3.92e- 2   0.0569     1.86 
#>  9 R3      y0       -2.45     0.106     -23.1  1.15e-10  -2.68      -2.22 
#> 10 R3      A         5.22     0.136      38.4  4.55e-13   4.92       5.52 
#> 11 R3      mu_max    0.681    0.0380     17.9  1.72e- 9   0.597      0.765
#> 12 R3      lambda    0.896    0.358       2.50 2.95e- 2   0.107      1.68 
glance(growth)
#> # A tibble: 3 × 9
#>   reactor  nobs df.residual  sigma    rss logLik   AIC    BIC converged
#>   <chr>   <int>       <int>  <dbl>  <dbl>  <dbl> <dbl>  <dbl> <lgl>    
#> 1 R1         15          11 0.0934 0.0959   16.6 -23.2 -19.7  TRUE     
#> 2 R2         15          11 0.134  0.197    11.2 -12.4  -8.90 TRUE     
#> 3 R3         15          11 0.120  0.158    12.8 -15.7 -12.2  TRUE     
```
