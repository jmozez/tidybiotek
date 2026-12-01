#' Benchmark dose from fitted dose-response curves
#'
#' Computes the benchmark dose (BMD): the dose at which the fitted
#' four-parameter logistic curve departs from the background response (the
#' response at dose zero) by the benchmark response (BMR), with its
#' lower and upper confidence limits (BMDL and BMDU). The BMD approach is
#' the recommended way to derive a reference point in risk assessment,
#' replacing the NOAEL (EFSA Scientific Committee 2022).
#'
#' The BMR can be defined in three ways:
#' * `"relative"` (default, `bmr = 0.05`): a 5% change from background,
#'   the default for continuous data in the EFSA guidance;
#' * `"sd"`: a change of `bmr` residual standard deviations (the hybrid
#'   definition, often `bmr = 1`, used by the US EPA);
#' * `"absolute"`: a change of `bmr` response units.
#'
#' The direction of the change (increase or decrease) follows the fitted
#' curve. Confidence limits come from the delta method on the log dose,
#' so they stay positive; the default `level = 0.90` gives the two-sided 90%
#' interval whose lower bound is the BMDL used as the reference point. The
#' ratio BMDU/BMDL shows how precise the BMD is; EFSA (2022) prefers
#' Bayesian model averaging across several dose-response models, so treat
#' a BMD from one model as a single-model estimate.
#'
#' The BMD equals the dose that `drc::ED(type = "absolute")` returns for
#' the same response level, which the test suite checks.
#'
#' @param object A [bio_dose_response()] result.
#' @param bmr The benchmark response (see Details).
#' @param type `"relative"`, `"sd"` or `"absolute"`.
#' @param level Confidence level of the two-sided interval (default 0.90).
#' @return A tibble with one row per curve: the grouping columns, the
#'   background response, the benchmark response level (`bmr_response`),
#'   `bmd`, `bmdl`, `bmdu`, the ratio `bmdu / bmdl`, and `extrapolated`
#'   (`TRUE` when the BMD lies above the highest tested dose or below the
#'   lowest non-zero dose).
#' @references
#' EFSA Scientific Committee (2022). Guidance on the use of the benchmark
#' dose approach in risk assessment. *EFSA Journal*, 20(10), e07584.
#' \doi{10.2903/j.efsa.2022.7584}
#'
#' Ritz, C., Baty, F., Streibig, J. C. and Gerhard, D. (2015). Dose-response
#' analysis using R. *PLOS ONE*, 10(12), e0146021.
#' \doi{10.1371/journal.pone.0146021}
#' @export
#' @examples
#' fit <- bio_dose_response(dose_response_sim, dose, response, .by = compound)
#' bio_bmd(fit)
#' bio_bmd(fit, bmr = 1, type = "sd")
bio_bmd <- function(object, bmr = 0.05, type = c("relative", "sd", "absolute"),
                    level = 0.90) {
  if (!inherits(object, "bio_assay") || !identical(bio_meta(object)$assay, "dose_response")) {
    cli::cli_abort("{.arg object} must be a {.fn bio_dose_response} result.")
  }
  type <- rlang::arg_match(type)
  if (!is.numeric(bmr) || length(bmr) != 1 || !is.finite(bmr) || bmr <= 0) {
    cli::cli_abort("{.arg bmr} must be a single positive number.")
  }
  if (!is.numeric(level) || length(level) != 1 || level <= 0 || level >= 1) {
    cli::cli_abort("{.arg level} must be a number between 0 and 1.")
  }
  meta <- bio_meta(object)
  z <- stats::qnorm(1 - (1 - level) / 2)
  rows <- lapply(meta$fits, function(f) {
    par <- f$coef
    bottom <- par[["bottom"]]
    top <- par[["top"]]
    le <- par[["log_ec50"]]
    h <- par[["hill"]]
    # background = response at dose 0, the limit of the curve
    up <- h > 0
    bg <- if (up) bottom else top
    other <- if (up) top else bottom
    dir <- sign(other - bg)
    delta <- switch(type,
      relative = bmr * abs(bg),
      sd = bmr * f$sigma,
      absolute = bmr
    )
    target <- bg + dir * delta
    q <- (target - bottom) / (top - bottom)
    out <- list(background = bg, bmr_response = target, bmd = NA_real_,
                bmdl = NA_real_, bmdu = NA_real_)
    if (is.finite(q) && q > 0 && q < 1) {
      lq <- stats::qlogis(q)
      log_bmd <- le + lq / h
      # gradient of log BMD with respect to (bottom, top, log_ec50, hill)
      eps <- 1e-6 * pmax(abs(par), 1)
      g <- vapply(seq_along(par), function(k) {
        p1 <- par
        p2 <- par
        p1[k] <- par[k] + eps[k]
        p2[k] <- par[k] - eps[k]
        (bmd_log(p1, type, bmr, f$sigma) - bmd_log(p2, type, bmr, f$sigma)) /
          (2 * eps[k])
      }, numeric(1))
      vcv <- f$vcov
      free <- f$free
      g[!free] <- 0
      vcf <- matrix(0, 4, 4)
      vcf[free, free] <- vcv[free, free]
      se <- sqrt(max(c(t(g) %*% vcf %*% g), 0))
      out$bmd <- exp(log_bmd)
      out$bmdl <- exp(log_bmd - z * se)
      out$bmdu <- exp(log_bmd + z * se)
    }
    out
  })
  res <- tibble::as_tibble(do.call(rbind, lapply(rows, as.data.frame)))
  key <- if (length(meta$by)) {
    dplyr::bind_rows(lapply(meta$fits, function(f) f$key))
  } else {
    NULL
  }
  dose_pos <- lapply(meta$fits, function(f) f$x[f$x > 0])
  res$ratio <- res$bmdu / res$bmdl
  res$extrapolated <- vapply(seq_along(dose_pos), function(i) {
    !is.na(res$bmd[i]) &&
      (res$bmd[i] > max(dose_pos[[i]]) || res$bmd[i] < min(dose_pos[[i]]))
  }, logical(1))
  if (anyNA(res$bmd)) {
    cli::cli_warn(c(
      "The benchmark response is not reached by {sum(is.na(res$bmd))} curve{?s}.",
      i = "The curve does not change by that much; choose a smaller {.arg bmr}."
    ))
  }
  if (!is.null(key)) res <- dplyr::bind_cols(key, res)
  res
}

# log BMD as a function of the 4PL parameters (for the delta method)
bmd_log <- function(par, type, bmr, sigma) {
  bottom <- par[["bottom"]]
  top <- par[["top"]]
  h <- par[["hill"]]
  bg <- if (h > 0) bottom else top
  other <- if (h > 0) top else bottom
  delta <- switch(type,
    relative = bmr * abs(bg),
    sd = bmr * sigma,
    absolute = bmr
  )
  target <- bg + sign(other - bg) * delta
  q <- (target - bottom) / (top - bottom)
  par[["log_ec50"]] + stats::qlogis(q) / h
}
