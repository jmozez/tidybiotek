# nolint start: line_length_linter. Advice strings read better unbroken.
#' Statistical advice and interpretation for biotechnology assays
#'
#' `bio_advise()` advises on assay or omics data before the analysis: which
#' model answers the question, what to check first and the code to run.
#' `bio_interpret()` explains a fitted result in plain sentences, says what
#' to do next (and what not to), and how to report it in a paper.
#'
#' With the tidyvisor package installed, `tidyvisor::tidyvisor()` hands
#' biotechnology data and results to these functions, so the same
#' statistical advisor covers every package of the family. tidybiotek does
#' not need tidyvisor.
#'
#' Questions:
#' * `"dose_response"`: potency (IC50 or EC50) from a dose-response curve
#' * `"qpcr"`: relative expression from Ct values
#' * `"elisa"`: concentrations of unknowns from a standard curve
#' * `"kinetics"`: Michaelis-Menten parameters of an enzyme
#' * `"growth"`: Monod growth of a culture
#' * `"expression"`: differentially expressed genes, then enriched gene sets
#'
#' @param x A data frame (to be advised) or a tidybiotek result (to be
#'   interpreted).
#' @param question What is asked (see above).
#' @param ... Not used.
#' @return A `bio_advice` or a `bio_interpretation` object, printed as
#'   sentences, with the advice in its `sections`.
#' @examples
#' bio_advise(dose_response_sim, "dose_response")
#' fit <- bio_dose_response(dose_response_sim, dose, response, .by = compound)
#' bio_interpret(fit)
#' @export
bio_advise <- function(x, question = c("dose_response", "qpcr", "elisa", "kinetics", "growth", "expression"), ...) {
  question <- rlang::arg_match(question)
  if (!is.data.frame(x)) cli::cli_abort("{.arg x} must be a data frame.")
  ck <- new.env()
  ck$rows <- list(bio_check("Rows", nrow(x)))
  add <- function(check, value, meaning = "") ck$rows[[length(ck$rows) + 1]] <- bio_check(check, value, meaning)
  num <- names(x)[vapply(x, is.numeric, logical(1))]
  if (length(num)) add("Numeric columns", paste(num, collapse = ", "))
  if (anyNA(x)) add("Missing values", sum(is.na(x)), "decide before fitting whether they are failed wells (drop) or below detection (censored)")
  step <- function(s, rec, why, code = "") tibble::tibble(step = s, recommendation = rec, reason = why, code = code)
  adv <- switch(question,
    dose_response = rbind(
      step("Design", "At least 6 to 8 concentrations spanning both plateaus, with replicates", "Without both plateaus the top and bottom are guessed and the IC50 moves with them.", ""),
      step("Fit", "Four-parameter logistic curve per compound", "Report the IC50/EC50 with its interval on the log scale; compare compounds by the ratio of their potencies.", "fit <- bio_dose_response(data, dose, response, .by = compound)"),
      step("Check", "Plot the fits over the data", "A curve that misses the points at either end gives a wrong potency.", "autoplot(fit)")
    ),
    qpcr = rbind(
      step("Design", "Two or more stable reference genes, three biological replicates per group", "Technical replicates measure the pipetting, not the biology; the replicate is the sample.", ""),
      step("Check", "Amplification efficiency (90-110%) and stability of the reference genes", "The delta-delta Ct method assumes efficiency near 100%; otherwise use the Pfaffl ratio with measured efficiencies.", ""),
      step("Estimate", "Fold change with its interval", "Test on the delta Ct scale (normal), report fold changes (2^-ddCt).", "bio_qpcr_ddct(data, ct, gene, sample, group, reference_genes = c(...), control = \"control\")")
    ),
    elisa = rbind(
      step("Fit", "Four-parameter logistic standard curve per plate", "Plates differ; a curve per plate (or run) avoids carrying one plate's error to another.", "bio_elisa_quant(data, response, concentration, .by = plate)"),
      step("Check", "Unknowns inside the range of the standards", "Values read off the plateaus or beyond the last standard are extrapolated: dilute and rerun, or report them as below or above the limit.", ""),
      step("Report", "Intra- and inter-assay CV", "Coefficients of variation below about 10% and 15% are the usual acceptance limits.", "assay_cv_error(...)")
    ),
    kinetics = rbind(
      step("Design", "Substrate concentrations from about 0.2 to 5 times Km", "Below Km the curve is linear and Vmax is guessed; above, Km is guessed.", ""),
      step("Fit", "Non-linear least squares, not a linearisation", "Lineweaver-Burk and other linear transforms distort the errors; use them only to display the data.", "bio_enzyme_kinetics(data, substrate, rate, .by = condition)"),
      step("Compare", "Compare Km and Vmax between conditions by their intervals", "Competitive inhibition raises Km at the same Vmax; non-competitive lowers Vmax.", "")
    ),
    growth = rbind(
      step("Fit", "Monod model of biomass and substrate together", "mu_max and Ks are correlated: report both with intervals, and the yield.", "bio_monod_growth(data, time, biomass, substrate = substrate, .by = reactor)"),
      step("Replicate", "Several reactors per condition", "One reactor per condition cannot separate the condition from the run.", "")
    ),
    expression = rbind(
      step("Design", "At least three biological replicates per group", "Moderated t-tests borrow strength across genes but still need replication.", ""),
      step("Test", "Moderated t-test on log counts per million, with false discovery rate control", "Thousands of genes are tested at once: use adjusted p-values (p_adj), not raw p-values.", "de <- bio_diff_expr(data, gene, sample, count, condition, treatment = \"...\", reference = \"...\", transform = \"log2_cpm\")"),
      step("Interpret", "Over-representation of gene sets among the significant genes", "Use every tested gene as the universe, not the whole genome.", "bio_enrich(de, feature, p_adj < 0.05 & log2fc > 0, gene_sets)"),
      step("Display", "Volcano and MA plots", "", "autoplot(de)")
    )
  )
  structure(list(question = question, checks = do.call(rbind, ck$rows), advice = adv), class = "bio_advice")
}

bio_check <- function(check, value, meaning = "") tibble::tibble(check = check, value = as.character(value), meaning = meaning)

#' @export
print.bio_advice <- function(x, ...) {
  cli::cli_h1(paste("tidyvisor:", gsub("_", " ", x$question)))
  cli::cli_h2("What the data show")
  for (i in seq_len(nrow(x$checks))) {
    r <- x$checks[i, ]
    note <- if (nzchar(r$meaning)) paste0(" - ", r$meaning) else ""
    cli::cli_bullets(c("*" = gsub("([{}])", "\\1\\1", paste0(r$check, ": ", r$value, note))))
  }
  cli::cli_h2("Recommended")
  for (i in seq_len(nrow(x$advice))) {
    r <- x$advice[i, ]
    cli::cli_text("{.strong {r$step}}: {r$recommendation}")
    if (nzchar(r$reason)) cli::cli_text("  {.emph {r$reason}}")
    if (nzchar(r$code)) cli::cli_code(strsplit(r$code, "\n")[[1]])
  }
  invisible(x)
}

#' @rdname bio_advise
#' @export
bio_interpret <- function(x, ...) UseMethod("bio_interpret")

#' @export
bio_interpret.default <- function(x, ...) {
  cli::cli_abort(c(
    "tidybiotek cannot explain an object of class {.cls {class(x)}}.",
    i = "It explains the results of {.fn bio_dose_response}, {.fn bio_qpcr_ddct}, {.fn bio_elisa_quant}, {.fn bio_enzyme_kinetics}, {.fn bio_monod_growth}, {.fn bio_growth_curve}, {.fn bio_qpcr_efficiency}, {.fn bio_diff_expr} and {.fn bio_enrich}."
  ))
}

bio_num <- function(x) trimws(formatC(signif(x, 3), digits = 3, format = "fg"))
bio_p <- function(p) if (is.na(p)) "p = NA" else if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
bio_fig_rules <- "Figure style for journals: one column (about 85 mm); concentration on a log axis; every replicate shown, not only means; error bars defined in the caption; text at least 8 pt; vector PDF."
bio_methods <- function(what) sprintf("Methods: %s, and the software (R %s, tidybiotek %s; citation(\"tidybiotek\")).", what, paste(R.version$major, R.version$minor, sep = "."), as.character(utils::packageVersion("tidybiotek")))
bio_label <- function(x, by) if (length(by) && all(by %in% names(x))) do.call(paste, c(lapply(by, function(b) x[[b]]), sep = " / ")) else as.character(seq_len(nrow(x)))

bio_interp <- function(sections, after = NULL, paper = NULL) {
  sections$`What to do next` <- after
  sections$`For the paper` <- paper
  structure(list(sections = sections), class = "bio_interpretation")
}

#' @export
print.bio_interpretation <- function(x, ...) {
  cli::cli_h1("tidyvisor: what the results show")
  for (s in names(x$sections)) {
    cli::cli_h2(s)
    for (line in x$sections[[s]]) cli::cli_bullets(c("*" = gsub("([{}])", "\\1\\1", line)))
  }
  invisible(x)
}

#' @export
bio_interpret.bio_assay <- function(x, ...) {
  meta <- bio_meta(x)
  lab <- bio_label(x, meta$by)
  switch(meta$assay,
    dose_response = {
      lines <- sprintf(
        "%s: %s = %s (95%% CI %s to %s), Hill slope %s%s.", lab, x$type, bio_num(x$ec50), bio_num(x$ec50_low), bio_num(x$ec50_high), bio_num(x$hill),
        ifelse(x$converged, "", "; the fit did not converge")
      )
      ord <- order(x$ec50)
      after <- c(
        if (nrow(x) > 1) sprintf("Most potent: %s. Compare potencies by their ratio with its interval, not by whether each IC50 is 'significant'.", lab[ord[1]]),
        "Check every curve reaches both plateaus in the plot (autoplot(fit)); a missing plateau makes the IC50 unreliable.",
        "A Hill slope far from 1 (or -1) suggests cooperativity, several binding sites or an assay artefact: say which."
      )
      paper <- c(
        sprintf("Results: 'The %s of %s was %s (95%% CI %s to %s).'", x$type[1], lab[1], bio_num(x$ec50[1]), bio_num(x$ec50_low[1]), bio_num(x$ec50_high[1])),
        "Figure: the fitted curves over the replicate points on a log concentration axis: autoplot(fit)", bio_fig_rules,
        "Table: bottom, top, IC50/EC50 with interval and Hill slope for each compound.",
        bio_methods("the four-parameter logistic model, how the interval was computed, replicates per concentration")
      )
      bio_interp(list(Potency = lines), after, paper)
    },
    qpcr = {
      tt <- generics::tidy(x)
      tt <- tt[tt$fold_change != 1 | !is.na(tt$p.value), ]
      tt <- tt[!is.na(tt$p.value), ]
      padj <- stats::p.adjust(tt$p.value, "holm")
      lines <- sprintf("%s in %s: %s-fold (95%% CI %s to %s), %s.", tt$gene, tt$treatment, bio_num(tt$fold_change), bio_num(tt$conf.low), bio_num(tt$conf.high), vapply(tt$p.value, bio_p, ""))
      after <- c(
        sprintf("%d comparisons were tested: with Holm's correction %d remain significant at 0.05. Report adjusted p-values.", length(padj), sum(padj < 0.05)),
        "Confirm the reference genes did not change with treatment, and that efficiencies were 90-110% (otherwise use the Pfaffl method).",
        "A fold change below about 2 is within what qPCR often cannot resolve; say so before calling it biological."
      )
      paper <- c(
        "Results: give each gene's fold change with its 95% CI and adjusted p-value, against the control.",
        "Figure: fold changes on a log2 axis with intervals and a line at 1: autoplot(result)", bio_fig_rules,
        bio_methods("the reference genes and their validation, efficiencies, biological and technical replicates, the ddCt or Pfaffl method; follow the MIQE guidelines")
      )
      bio_interp(list(Expression = lines), after, paper)
    },
    elisa = {
      unk <- if ("is_standard" %in% names(x)) x[!x$is_standard, ] else x
      ext <- if ("extrapolated" %in% names(unk)) sum(unk$extrapolated, na.rm = TRUE) else 0
      lines <- c(
        sprintf("%d samples quantified from the standard curve.", nrow(unk)),
        if (ext > 0) sprintf("%d values are extrapolated beyond the standards: report them as outside the range, or dilute and rerun.", ext) else "Every value lies within the range of the standards."
      )
      bio_interp(
        list(Quantification = lines),
        c("Report intra- and inter-assay CVs (assay_cv_error()).", "Check recovery of a spiked control if the matrix may interfere."),
        c("Methods: the standard-curve model (four-parameter logistic), the range of the standards, dilutions and how values outside the range were handled.", bio_fig_rules)
      )
    },
    enzyme_kinetics = {
      lines <- sprintf("%s: Vmax = %s (SE %s), Km = %s (SE %s), from %d points.", lab, bio_num(x$vmax), bio_num(x$vmax_se), bio_num(x$km), bio_num(x$km_se), x$nobs)
      after <- c(
        if (nrow(x) > 1) "Compare conditions: a higher Km at the same Vmax suggests competitive inhibition; a lower Vmax at the same Km, non-competitive.",
        "Check the substrate range spans about 0.2 to 5 Km; outside it one parameter is poorly determined."
      )
      paper <- c(
        sprintf("Results: 'Km was %s and Vmax %s (%s).'", bio_num(x$km[1]), bio_num(x$vmax[1]), lab[1]),
        "Figure: rate against substrate with the fitted curve (autoplot(fit)); a Lineweaver-Burk plot may be shown, but fit by non-linear least squares.", bio_fig_rules,
        bio_methods("non-linear least squares Michaelis-Menten fit, enzyme concentration, temperature and pH")
      )
      bio_interp(list(Kinetics = lines), after, paper)
    },
    monod = {
      lines <- sprintf("%s: mu_max = %s per hour (doubling time %s h), Ks = %s, yield = %s.", lab, bio_num(x$mu_max), bio_num(x$doubling_time), bio_num(x$ks), bio_num(x$yield))
      bio_interp(
        list(Growth = lines),
        c("mu_max and Ks are correlated: compare reactors on both, with intervals.", "Use several reactors per condition before comparing conditions."),
        c("Figure: biomass and substrate over time with the fitted model (autoplot(fit)).", bio_fig_rules, bio_methods("the Monod model, initial conditions and how biomass was measured"))
      )
    },
    growth_curve = {
      logged <- identical(meta$transform, "log")
      model <- c(gompertz = "Gompertz", logistic = "logistic", richards = "Richards", baranyi = "Baranyi")[[meta$model]]
      lines <- sprintf(
        "%s: maximum specific growth rate mu_max = %s per unit of %s (doubling time %s), lag %s, %s%s.",
        lab, bio_num(x$mu_max), meta$x, bio_num(x$doubling_time), bio_num(x$lambda),
        if (logged) sprintf("population rising %s-fold over the curve (A = %s on the natural log scale)", bio_num(exp(x$A)), bio_num(x$A)) else sprintf("an increase of A = %s in %s", bio_num(x$A), meta$y),
        ifelse(x$converged, "", "; the fit did not converge")
      )
      lines <- c(sprintf("%s model fitted to %s.", paste0(toupper(substr(model, 1, 1)), substring(model, 2)), if (logged) sprintf("the natural log of %s", meta$y) else meta$y), lines)
      after <- c(
        if (nrow(x) > 1) "Compare cultures on mu_max and lag with their intervals (tidy(fit)): replicate cultures, not time points, are the independent units.",
        if (any(x$lambda <= 0, na.rm = TRUE)) "A lag at or below zero means the culture was already growing when sampling began: start earlier if the lag matters.",
        "Choose between the Gompertz, logistic, Richards and Baranyi models by AIC (glance(fit)) and check the fit in the plot; the Baranyi model is the usual choice in food microbiology.",
        if (!logged) "With transform = \"none\" the parameters are in the units of the values: check they were already natural logs, or mu_max is not a specific growth rate."
      )
      paper <- c(
        sprintf("Results: 'The maximum specific growth rate of %s was %s per %s (doubling time %s), after a lag of %s.'", lab[1], bio_num(x$mu_max[1]), meta$x, bio_num(x$doubling_time[1]), bio_num(x$lambda[1])),
        "Figure: log population size against time with the fitted curves over the points: autoplot(fit)",
        "Figure style for journals: one column (about 85 mm); population on a log axis; units on every axis; text at least 8 pt; vector PDF.",
        bio_methods(sprintf("the %s growth model (%s), fitted by least squares to the natural log of population size, how population was measured, and the number of replicate cultures", model, if (meta$model == "baranyi") "Baranyi and Roberts 1994" else "Zwietering et al. 1990"))
      )
      bio_interp(list(Growth = lines), after, paper)
    },
    qpcr_standard = {
      pct <- function(v) bio_num(100 * v)
      why <- vapply(seq_len(nrow(x)), function(i) {
        paste(c(
          if (x$efficiency[i] < 0.9 || x$efficiency[i] > 1.1) "efficiency outside 90 to 110%",
          if (x$r_squared[i] < 0.98) "R^2 below 0.98",
          if (x$slope[i] >= 0) "slope not negative"
        ), collapse = "; ")
      }, "")
      verdict <- ifelse(x$acceptable, "acceptable", paste0("not acceptable (", why, ")"))
      lines <- sprintf(
        "%s: efficiency %s%% (95%% CI %s to %s%%), R^2 = %s, slope %s, over %s log10 units: %s.",
        lab, pct(x$efficiency), pct(x$efficiency.low), pct(x$efficiency.high),
        formatC(x$r_squared, digits = 4, format = "f"), bio_num(x$slope), bio_num(x$range_log10), verdict
      )
      after <- c(
        if (any(!x$acceptable)) "For an assay outside the limits, look for inhibitors, pipetting error or primer dimers (melt curve) before using it.",
        if (any(x$range_log10 < 3)) "A standard curve over fewer than 3 log10 units gives an imprecise slope; MIQE asks for at least 3, ideally 5 to 6.",
        "If efficiencies differ between the target and reference genes, pass the amplification factors as efficiency to bio_qpcr_ddct() (the Pfaffl method)."
      )
      paper <- c(
        "Results: give each assay's efficiency with its interval, R^2 and dynamic range, in a table or the supplement.",
        bio_methods("the dilution series (range and replicates), the efficiency from the slope of Ct on log10 quantity; follow the MIQE guidelines")
      )
      bio_interp(list(`Standard curves` = lines), after, paper)
    },
    cli::cli_abort("No interpretation for assay type {.val {meta$assay}}.")
  )
}

#' @export
bio_interpret.bio_omics <- function(x, ...) {
  meta <- bio_meta(x)
  if (identical(meta$analysis, "enrichment")) {
    sig <- x[x$p_adj < 0.05, ]
    lines <- c(
      sprintf("%d of %d gene sets are over-represented (adjusted p < 0.05).", nrow(sig), nrow(x)),
      if (nrow(sig)) sprintf("%s: %d of %d genes, %s-fold enriched (adjusted %s).", sig$gene_set, sig$overlap, sig$set_size, bio_num(sig$fold_enrichment), vapply(sig$p_adj, bio_p, ""))
    )
    return(bio_interp(
      list(Enrichment = lines),
      c("Enrichment depends on the cut-off that defined the gene list; check the result holds at another cut-off, or use a rank-based method.", "Use the genes tested as the universe."),
      c("Methods: the gene-set collection and its version, the universe, the test (hypergeometric) and the multiple-testing correction.")
    ))
  }
  up <- sum(x$p_adj < 0.05 & x$log2fc > 0)
  down <- sum(x$p_adj < 0.05 & x$log2fc < 0)
  lines <- c(
    sprintf("%d features tested (%s vs %s): %d up and %d down at a false discovery rate of 5%%.", nrow(x), meta$treatment, meta$reference, up, down),
    sprintf("Moderated t-tests borrowed %s prior degrees of freedom from the other features.", bio_num(meta$df_prior))
  )
  after <- c(
    "Look at effect sizes as well as significance: a filter on |log2 fold change| (for example above 1) gives genes that change enough to matter.",
    "Go on to enrichment of the significant genes (bio_enrich()) rather than reading single genes one at a time.",
    "Validate a few key genes by qPCR in independent samples."
  )
  paper <- c(
    sprintf("Results: '%d genes were up- and %d down-regulated in %s (FDR < 0.05).'", up, down, meta$treatment),
    "Figure: a volcano plot (autoplot(de)) with the thresholds marked.", bio_fig_rules,
    bio_methods("normalisation (log2 CPM), the moderated t-test, the FDR method; deposit the raw data (GEO or ArrayExpress)")
  )
  bio_interp(list(`Differential expression` = lines), after, paper)
}
# nolint end
