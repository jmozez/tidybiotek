# Gallery

Every plot tidybiotek draws, with the code. All are ggplot2 objects.

``` r

library(tidybiotek)
library(ggplot2)
```

## Dose-response curves

``` r

autoplot(bio_dose_response(dose_response_sim, dose, response, .by = compound))
```

![](gallery_files/figure-html/dose-1.png)

## ELISA standard curves

DNase ELISA, one curve per run (`dnase_elisa`):

``` r

autoplot(bio_elisa_quant(dnase_elisa, density, conc, .by = run))
```

![](gallery_files/figure-html/elisa-1.png)

## qPCR fold changes

``` r

autoplot(bio_qpcr_ddct(qpcr_sim, ct, gene, sample, treatment,
  reference_genes = c("gapA", "rpoD"), control = "control"
))
```

![](gallery_files/figure-html/qpcr-1.png)

## Michaelis-Menten kinetics

``` r

autoplot(bio_enzyme_kinetics(puromycin_kinetics, substrate, rate, .by = state))
```

![](gallery_files/figure-html/kinetics-1.png)

## Monod growth in a bioreactor

``` r

autoplot(bio_monod_growth(fermentation_sim, time_h, biomass_g_l,
  substrate = glucose_g_l, .by = reactor
))
```

![](gallery_files/figure-html/monod-1.png)

## Volcano and MA plots

``` r

de <- bio_diff_expr(expression_sim, gene, sample, count, condition,
  treatment = "stress", reference = "control", transform = "log2_cpm"
)
autoplot(de)
```

![](gallery_files/figure-html/omics-1.png)

``` r

autoplot(de, type = "ma")
```

![](gallery_files/figure-html/omics-2.png)
