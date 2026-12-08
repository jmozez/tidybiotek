# qPCR standard curves and amplification efficiency

Fits the standard curve \\C_q = a + b \log\_{10}(\mathrm{quantity})\\ to
a dilution series for each assay and reports the amplification factor
\\E = 10^{-1/b}\\, the efficiency \\E - 1\\, the linearity (\\R^2\\) and
the dynamic range, as required by the MIQE guidelines (Bustin et al.
2009). An efficiency between 90 and 110 per cent with \\R^2 \ge 0.98\\
is flagged as acceptable. The amplification factors can be passed as the
`efficiency` of
[`bio_qpcr_ddct()`](https://tidybiotek.in4metrix.dev/reference/bio_qpcr_ddct.md)
for the Pfaffl (2001) model.

## Usage

``` r
bio_qpcr_efficiency(.data, ct, quantity, .by = NULL, conf.level = 0.95)
```

## Arguments

- .data:

  A data frame or tibble with one row per standard reaction.

- ct, quantity:

  \<[`tidy-select`](https://dplyr.tidyverse.org/reference/dplyr_tidy_select.html)\>
  Quantification cycle and known template quantity (copies,
  concentration or relative dilution) columns.

- .by:

  \<[`tidy-select`](https://dplyr.tidyverse.org/reference/dplyr_tidy_select.html)\>
  Optional columns identifying assays (usually the gene).

- conf.level:

  Confidence level for the efficiency interval.

## Value

A `<bio_assay>` with one row per assay: the `.by` columns, `slope`,
`intercept`, `r_squared`, `amplification` (\\E\\), `efficiency` (\\E -
1\\), `efficiency.low` and `efficiency.high` (from the slope interval),
`range_log10` (decades covered), `nobs` and `acceptable`.

## References

Bustin, S. A. et al. (2009). The MIQE guidelines: minimum information
for publication of quantitative real-time PCR experiments. Clinical
Chemistry, 55, 611-622.
[doi:10.1373/clinchem.2008.112797](https://doi.org/10.1373/clinchem.2008.112797)

Pfaffl, M. W. (2001). A new mathematical model for relative
quantification in real-time RT-PCR. Nucleic Acids Research, 29, e45.
[doi:10.1093/nar/29.9.e45](https://doi.org/10.1093/nar/29.9.e45)

## Examples

``` r
# A ten-fold dilution series run in triplicate for two genes
std <- data.frame(
  gene = rep(c("gapA", "rpoD"), each = 15),
  copies = rep(rep(10^(6:2), each = 3), 2),
  ct = c(
    15.1, 15.2, 15.0, 18.5, 18.4, 18.6, 21.8, 21.9, 21.7,
    25.2, 25.1, 25.3, 28.6, 28.4, 28.7,
    16.3, 16.2, 16.4, 19.9, 19.8, 20.0, 23.4, 23.6, 23.5,
    27.1, 27.0, 27.2, 30.7, 30.5, 30.8
  )
)
eff <- bio_qpcr_efficiency(std, ct, copies, .by = gene)
eff
#> # A bio_assay: qpcr_standard: 2 x 11
#>   gene  slope intercept r_squared amplification efficiency efficiency.low
#>   <chr> <dbl>     <dbl>     <dbl>         <dbl>      <dbl>          <dbl>
#> 1 gapA  -3.36      35.3     1.000          1.98      0.983          0.967
#> 2 rpoD  -3.59      37.9     1.000          1.90      0.898          0.885
#> # ℹ 4 more variables: efficiency.high <dbl>, range_log10 <dbl>, nobs <int>,
#> #   acceptable <lgl>
stats::setNames(eff$amplification, eff$gene)
#>     gapA     rpoD 
#> 1.983006 1.897987 
```
