# Benchmark dose from fitted dose-response curves

Computes the benchmark dose (BMD): the dose at which the fitted
four-parameter logistic curve departs from the background response (the
response at dose zero) by the benchmark response (BMR), with its lower
and upper confidence limits (BMDL and BMDU). The BMD approach is the
recommended way to derive a reference point in risk assessment,
replacing the NOAEL (EFSA Scientific Committee 2022).

## Usage

``` r
bio_bmd(
  object,
  bmr = 0.05,
  type = c("relative", "sd", "absolute"),
  level = 0.9
)
```

## Arguments

- object:

  A
  [`bio_dose_response()`](https://tidybiotek.in4metrix.dev/reference/bio_dose_response.md)
  result.

- bmr:

  The benchmark response (see Details).

- type:

  `"relative"`, `"sd"` or `"absolute"`.

- level:

  Confidence level of the two-sided interval (default 0.90).

## Value

A tibble with one row per curve: the grouping columns, the background
response, the benchmark response level (`bmr_response`), `bmd`, `bmdl`,
`bmdu`, the ratio `bmdu / bmdl`, and `extrapolated` (`TRUE` when the BMD
lies above the highest tested dose or below the lowest non-zero dose).

## Details

The BMR can be defined in three ways:

- `"relative"` (default, `bmr = 0.05`): a 5% change from background, the
  default for continuous data in the EFSA guidance;

- `"sd"`: a change of `bmr` residual standard deviations (the hybrid
  definition, often `bmr = 1`, used by the US EPA);

- `"absolute"`: a change of `bmr` response units.

The direction of the change (increase or decrease) follows the fitted
curve. Confidence limits come from the delta method on the log dose, so
they stay positive; the default `level = 0.90` gives the two-sided 90%
interval whose lower bound is the BMDL used as the reference point. The
ratio BMDU/BMDL shows how precise the BMD is; EFSA (2022) prefers
Bayesian model averaging across several dose-response models, so treat a
BMD from one model as a single-model estimate.

The BMD equals the dose that `drc::ED(type = "absolute")` returns for
the same response level, which the test suite checks.

## References

EFSA Scientific Committee (2022). Guidance on the use of the benchmark
dose approach in risk assessment. *EFSA Journal*, 20(10), e07584.
[doi:10.2903/j.efsa.2022.7584](https://doi.org/10.2903/j.efsa.2022.7584)

Ritz, C., Baty, F., Streibig, J. C. and Gerhard, D. (2015).
Dose-response analysis using R. *PLOS ONE*, 10(12), e0146021.
[doi:10.1371/journal.pone.0146021](https://doi.org/10.1371/journal.pone.0146021)

## Examples

``` r
fit <- bio_dose_response(dose_response_sim, dose, response, .by = compound)
bio_bmd(fit)
#> # A tibble: 3 × 8
#>   compound    background bmr_response     bmd    bmdl    bmdu ratio extrapolated
#>   <chr>            <dbl>        <dbl>   <dbl>   <dbl>   <dbl> <dbl> <lgl>       
#> 1 activator_c       7.69         8.07 0.0254  0.0143  0.0451   3.15 FALSE       
#> 2 inhibitor_a     102.          96.9  0.00401 0.00273 0.00591  2.16 TRUE        
#> 3 inhibitor_b      98.6         93.6  0.400   0.310   0.515    1.66 FALSE       
bio_bmd(fit, bmr = 1, type = "sd")
#> # A tibble: 3 × 8
#>   compound    background bmr_response     bmd    bmdl    bmdu ratio extrapolated
#>   <chr>            <dbl>        <dbl>   <dbl>   <dbl>   <dbl> <dbl> <lgl>       
#> 1 activator_c       7.69         10.7 0.116   0.0852  0.159    1.86 FALSE       
#> 2 inhibitor_a     102.           97.8 0.00341 0.00222 0.00523  2.35 TRUE        
#> 3 inhibitor_b      98.6          94.9 0.331   0.250   0.439    1.76 FALSE       
```
