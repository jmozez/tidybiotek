# Get started with tidybiotek

tidybiotek covers the everyday analyses of a biotechnology lab:
sequences, assays, bioprocess kinetics and omics. Every function takes a
data frame and returns a tibble, so the steps chain with the pipe and
the results go straight into dplyr, ggplot2 and tidymodels.

``` r

library(tidybiotek)
library(dplyr)
library(ggplot2)
```

## Sequences

`ecoli_cds` holds 76 coding sequences of *Escherichia coli* K-12 from
NCBI RefSeq. Translate them, measure GC content by codon position and
the codon adaptation index (CAI), and compare ribosomal protein genes,
which are highly expressed, with other genes:

``` r

ecoli_cds |>
  bio_translate(sequence, code = "bacterial", to_stop = TRUE, start_as_met = TRUE) |>
  bio_gc_content(sequence, by_position = TRUE) |>
  bio_cai(sequence) |>
  group_by(class) |>
  summarise(genes = n(), gc3 = mean(gc3), cai = mean(cai))
#> # A tibble: 2 × 4
#>   class     genes   gc3   cai
#>   <chr>     <int> <dbl> <dbl>
#> 1 other        20 0.569 0.439
#> 2 ribosomal    56 0.490 0.695
```

Highly expressed genes use the preferred codons (higher CAI). Primer
melting temperatures use the nearest-neighbour method:

``` r

tibble(primer = c("GTAAAACGACGGCCAGT", "CAGGAAACAGCTATGAC")) |>
  bio_primer_tm(primer)
#> # A tibble: 2 × 2
#>   primer               tm
#>   <chr>             <dbl>
#> 1 GTAAAACGACGGCCAGT  49.2
#> 2 CAGGAAACAGCTATGAC  43.6
```

## Dose-response and potency

A four-parameter logistic curve per compound gives the IC50 (inhibitors)
or EC50 (activators) with a confidence interval:

``` r

fit <- bio_dose_response(dose_response_sim, dose, response, .by = compound)
fit |> select(compound, type, ec50, ec50_low, ec50_high, hill)
#> # A bio_assay: dose_response: 3 x 6
#>   compound    type    ec50 ec50_low ec50_high  hill
#>   <chr>       <chr>  <dbl>    <dbl>     <dbl> <dbl>
#> 1 activator_c EC50  1.20     1.06      1.36    1.38
#> 2 inhibitor_a IC50  0.0490   0.0413    0.0581 -1.16
#> 3 inhibitor_b IC50  2.34     2.07      2.65   -1.61
autoplot(fit)
```

![](tidybiotek_files/figure-html/unnamed-chunk-5-1.png)

## Relative expression by qPCR

The delta-delta Ct method against two reference genes:

``` r

q <- bio_qpcr_ddct(qpcr_sim, ct, gene, sample, treatment,
  reference_genes = c("gapA", "rpoD"), control = "control"
)
tidy(q) |>
  filter(treatment != "control") |>
  select(gene, treatment, fold_change, conf.low, conf.high)
#> # A tibble: 8 × 5
#>   gene  treatment fold_change conf.low conf.high
#>   <chr> <chr>           <dbl>    <dbl>     <dbl>
#> 1 dnaK  heat_42C        7.39     4.86     11.2  
#> 2 dnaK  heat_46C       24.2     16.2      36.1  
#> 3 groL  heat_42C        4.22     2.82      6.32 
#> 4 groL  heat_46C        7.15     5.73      8.91 
#> 5 ibpA  heat_42C       14.1      9.41     21.2  
#> 6 ibpA  heat_46C       59.8     32.5     110.   
#> 7 ompF  heat_42C        0.590    0.342     1.02 
#> 8 ompF  heat_46C        0.295    0.157     0.556
```

## Enzyme kinetics

Michaelis-Menten parameters for the treated and untreated enzyme
(`puromycin_kinetics`, the classic `Puromycin` data), fitted by
non-linear least squares:

``` r

kin <- bio_enzyme_kinetics(puromycin_kinetics, substrate, rate, .by = state)
kin
#> # A bio_assay: enzyme_kinetics: 2 x 8
#>   state      vmax vmax_se     km   km_se sigma  nobs method
#>   <chr>     <dbl>   <dbl>  <dbl>   <dbl> <dbl> <int> <chr> 
#> 1 treated    213.    6.95 0.0641 0.00828 10.9     12 nls   
#> 2 untreated  160.    6.48 0.0477 0.00778  9.77    11 nls
autoplot(kin)
```

![](tidybiotek_files/figure-html/unnamed-chunk-7-1.png)

## Differential expression and enrichment

``` r

de <- bio_diff_expr(expression_sim, gene, sample, count, condition,
  treatment = "stress", reference = "control", transform = "log2_cpm"
)
glance(de)
#> # A tibble: 1 × 7
#>   n_features n_significant df_prior s0_sq df_residual treatment reference
#>        <int>         <int>    <dbl> <dbl>       <int> <chr>     <chr>    
#> 1       1000            69     11.8 0.150           6 stress    control
bio_enrich(de, feature, p_adj < 0.05 & log2fc > 0, gene_sets_sim) |>
  select(gene_set, overlap, fold_enrichment, p_adj) |>
  head(3)
#> # A tibble: 3 × 4
#>   gene_set          overlap fold_enrichment    p_adj
#>   <chr>               <int>           <dbl>    <dbl>
#> 1 stress_response        26           15.1  1.29e-28
#> 2 background_set_18       6            2.68 3.05e- 1
#> 3 background_set_21       3            4.10 3.31e- 1
```

## Ask tidyvisor

[`bio_interpret()`](https://tidybiotek.in4metrix.dev/reference/bio_advise.md)
explains a result in plain sentences, with what to do next and how to
report it (and `tidyvisor::tidyvisor()` calls it for you):

``` r

bio_interpret(fit)
```

[`bio_advise()`](https://tidybiotek.in4metrix.dev/reference/bio_advise.md)
recommends the analysis and the design before the data are collected,
for example `bio_advise(data, "qpcr")`.

## Data

`ecoli_cds` comes from NCBI RefSeq NC_000913.3, `dnase_elisa` and
`puromycin_kinetics` are the classic R datasets `DNase` and `Puromycin`.
The other example data are simulated to show the methods; they are not
measurements.
