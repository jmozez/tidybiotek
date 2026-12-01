test_that("bio_advise() recommends an analysis for each question", {
  for (q in c("dose_response", "qpcr", "elisa", "kinetics", "growth", "expression")) {
    a <- bio_advise(dose_response_sim, q)
    expect_s3_class(a, "bio_advice")
    expect_gt(nrow(a$advice), 1)
  }
  expect_error(bio_advise(1:3), "data frame")
  expect_message(print(bio_advise(qpcr_sim, "qpcr")), "tidyvisor")
})

test_that("bio_interpret() explains each kind of result", {
  fit <- bio_dose_response(dose_response_sim, dose, response, .by = compound)
  i <- bio_interpret(fit)
  expect_s3_class(i, "bio_interpretation")
  expect_true(any(grepl("inhibitor_a: IC50", i$sections$Potency)))
  q <- bio_qpcr_ddct(qpcr_sim, ct, gene, sample, treatment,
    reference_genes = c("gapA", "rpoD"), control = "control"
  )
  expect_true(any(grepl("Holm", bio_interpret(q)$sections$`What to do next`)))
  de <- bio_diff_expr(expression_sim, gene, sample, count, condition,
    treatment = "stress", reference = "control", transform = "log2_cpm"
  )
  expect_match(bio_interpret(de)$sections$`Differential expression`[1], "1000 features")
  en <- bio_enrich(de, feature, p_adj < 0.05 & log2fc > 0, gene_sets_sim)
  expect_true(any(grepl("over-represented", bio_interpret(en)$sections$Enrichment)))
  k <- bio_enzyme_kinetics(puromycin_kinetics, substrate, rate, .by = state)
  expect_length(bio_interpret(k)$sections$Kinetics, 2)
  el <- bio_elisa_quant(dnase_elisa, density, conc, .by = run)
  expect_s3_class(bio_interpret(el), "bio_interpretation")
  expect_error(bio_interpret(1), "cannot explain")
  expect_message(print(i), "what the results show")
})
