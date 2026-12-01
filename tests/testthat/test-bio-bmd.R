fit <- bio_dose_response(dose_response_sim, dose, response, .by = compound)

test_that("bio_bmd() reaches the benchmark response on the fitted curve", {
  b <- bio_bmd(fit)
  expect_equal(nrow(b), 3)
  m <- tidybiotek:::bio_meta(fit)
  for (i in seq_along(m$fits)) {
    f <- m$fits[[i]]
    expect_equal(tidybiotek:::four_pl_value(f$coef, b$bmd[i]), b$bmr_response[i], tolerance = 1e-8)
    expect_equal(abs(b$bmr_response[i] / b$background[i] - 1), 0.05, tolerance = 1e-8)
  }
  expect_true(all(b$bmdl < b$bmd & b$bmd < b$bmdu))
  expect_equal(b$ratio, b$bmdu / b$bmdl)
})

test_that("bio_bmd() matches drc::ED() at the same response level", {
  skip_if_not_installed("drc")
  b <- bio_bmd(fit)
  for (cp in b$compound) {
    d <- dose_response_sim[dose_response_sim$compound == cp, ]
    m <- drc::drm(response ~ dose, data = d, fct = drc::LL.4())
    e <- drc::ED(m, b$bmr_response[b$compound == cp], type = "absolute", display = FALSE)
    expect_equal(b$bmd[b$compound == cp], unname(e[1]), tolerance = 1e-3)
  }
})

test_that("bio_bmd() handles other BMR definitions and checks input", {
  sd1 <- bio_bmd(fit, bmr = 1, type = "sd")
  sig <- vapply(tidybiotek:::bio_meta(fit)$fits, function(f) f$sigma, numeric(1))
  expect_equal(abs(sd1$bmr_response - sd1$background), sig, tolerance = 1e-8)
  expect_warning(bio_bmd(fit, bmr = 500, type = "absolute"), "not reached")
  expect_error(bio_bmd(fit, bmr = -1), "positive")
  expect_error(bio_bmd(dose_response_sim), "bio_dose_response")
})
