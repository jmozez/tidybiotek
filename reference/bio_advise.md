# Statistical advice and interpretation for biotechnology assays

`bio_advise()` advises on assay or omics data before the analysis: which
model answers the question, what to check first and the code to run.
`bio_interpret()` explains a fitted result in plain sentences, says what
to do next (and what not to), and how to report it in a paper.

## Usage

``` r
bio_advise(
  x,
  question = c("dose_response", "qpcr", "elisa", "kinetics", "growth", "expression"),
  ...
)

bio_interpret(x, ...)
```

## Arguments

- x:

  A data frame (to be advised) or a tidybiotek result (to be
  interpreted).

- question:

  What is asked (see above).

- ...:

  Not used.

## Value

A `bio_advice` or a `bio_interpretation` object, printed as sentences,
with the advice in its `sections`.

## Details

With the tidyvisor package installed, `tidyvisor::tidyvisor()` hands
biotechnology data and results to these functions, so the same
statistical advisor covers every package of the family. tidybiotek does
not need tidyvisor.

Questions:

- `"dose_response"`: potency (IC50 or EC50) from a dose-response curve

- `"qpcr"`: relative expression from Ct values

- `"elisa"`: concentrations of unknowns from a standard curve

- `"kinetics"`: Michaelis-Menten parameters of an enzyme

- `"growth"`: Monod growth of a culture

- `"expression"`: differentially expressed genes, then enriched gene
  sets

## Examples

``` r
bio_advise(dose_response_sim, "dose_response")
#> 
#> ── tidyvisor: dose response ────────────────────────────────────────────────────
#> 
#> ── What the data show ──
#> 
#> • Rows: 99
#> • Numeric columns: dose, replicate, response
#> 
#> ── Recommended ──
#> 
#> Design: At least 6 to 8 concentrations spanning both plateaus, with replicates
#> Without both plateaus the top and bottom are guessed and the IC50 moves with
#> them.
#> Fit: Four-parameter logistic curve per compound
#> Report the IC50/EC50 with its interval on the log scale; compare compounds by
#> the ratio of their potencies.
#> fit <- bio_dose_response(data, dose, response, .by = compound)
#> Check: Plot the fits over the data
#> A curve that misses the points at either end gives a wrong potency.
#> autoplot(fit)
fit <- bio_dose_response(dose_response_sim, dose, response, .by = compound)
bio_interpret(fit)
#> 
#> ── tidyvisor: what the results show ────────────────────────────────────────────
#> 
#> ── Potency ──
#> 
#> • activator_c: EC50 = 1.2 (95% CI 1.06 to 1.36), Hill slope 1.38.
#> • inhibitor_a: IC50 = 0.049 (95% CI 0.0413 to 0.0581), Hill slope -1.16.
#> • inhibitor_b: IC50 = 2.34 (95% CI 2.07 to 2.65), Hill slope -1.61.
#> 
#> ── What to do next ──
#> 
#> • Most potent: inhibitor_a. Compare potencies by their ratio with its interval,
#>   not by whether each IC50 is 'significant'.
#> • Check every curve reaches both plateaus in the plot (autoplot(fit)); a
#>   missing plateau makes the IC50 unreliable.
#> • A Hill slope far from 1 (or -1) suggests cooperativity, several binding sites
#>   or an assay artefact: say which.
#> 
#> ── For the paper ──
#> 
#> • Results: 'The EC50 of activator_c was 1.2 (95% CI 1.06 to 1.36).'
#> • Figure: the fitted curves over the replicate points on a log concentration
#>   axis: autoplot(fit)
#> • Figure style for journals: one column (about 85 mm); concentration on a log
#>   axis; every replicate shown, not only means; error bars defined in the
#>   caption; text at least 8 pt; vector PDF.
#> • Table: bottom, top, IC50/EC50 with interval and Hill slope for each compound.
#> • Methods: the four-parameter logistic model, how the interval was computed,
#>   replicates per concentration, and the software (R 4.6.2, tidybiotek 0.1.0;
#>   citation("tidybiotek")).
```
