# tidybiotek (development version)

* `bio_interpret()` now explains growth curves from `bio_growth_curve()`
  (growth rate, doubling time, lag and fold increase, with what to check
  next and what to report) and qPCR standard curves from
  `bio_qpcr_efficiency()` (efficiency with its interval, linearity and
  range against the MIQE limits). Before, both gave an error, so
  tidyvisor could not explain them either.

# tidybiotek 0.1.0

* Installation instructions now recommend r-universe binaries, and there
  is a new Installation and troubleshooting article.
* New `bio_align()` for pairwise global (Needleman-Wunsch) and local
  (Smith-Waterman) alignment of DNA, RNA or protein sequences with affine
  gap penalties (Gotoh 1982) and the BLOSUM62 matrix. Scores match
  `pwalign::pairwiseAlignment()`.
* New `bio_growth_curve()` fits the modified Gompertz, logistic and
  Richards growth models (Zwietering et al. 1990) and the Baranyi and
  Roberts (1994) model to log population size, reporting the lag time,
  maximum specific growth rate and doubling time, with `tidy()`,
  `glance()`, `augment()` and `autoplot()` methods.
* New `bio_qpcr_efficiency()` fits qPCR standard curves and reports the
  amplification efficiency with a confidence interval, the linearity and
  the dynamic range, flagged against the MIQE guidelines. The
  amplification factors feed into `bio_qpcr_ddct()`.
* `bio_bmd()`: benchmark dose (BMD) with BMDL and BMDU from fitted
  dose-response curves, with relative (EFSA default, 5%), standard
  deviation (hybrid) or absolute benchmark responses (EFSA Scientific
  Committee 2022). The BMD matches `drc::ED()` at the same response level,
  and its delta-method interval agrees with a parametric bootstrap.

* First version, with modules for sequences, assays, bioprocess kinetics
  and omics, tibble subclasses built with vctrs, recipes steps, rsample
  resampling schemes, yardstick metrics, a parsnip 4PL model, and
  `tidy()`, `glance()`, `augment()` and `autoplot()` methods.
