# BayesianCountLimits ----
test_that("Bayesian count limits match decimal rational floors throughout the input range", {
  # Products of these integer numerators and lot sizes are exact doubles (< 2^53),
  # so rational division is an independent reference without proportion * N.
  numerators <- unique(c(1:9, 70000, 290000, 580000, 999990:999999,
                         (seq_len(500) * 7919) %% 1000000))
  grid <- expand.grid(k = numerators,
                      N = c(1, 2, 3, 7, 10, 29, 99, 100, 101, 1000, 1001,
                            10000, 10001, 99991, 99999, 100000))
  exactProducts <- grid$k * grid$N
  expected <- (exactProducts - exactProducts %% 1000000) / 1000000
  actual <- mapply(jaspAcceptanceSampling:::.bsComputeCountLimit,
                   proportion = grid$k / 1000000, lotSize = grid$N)
  expect_equal(actual, expected)

  # A dense percentage grid includes small lots and familiar decimal boundaries.
  percentages <- expand.grid(k = 1:99, N = 1:1000)
  exactProducts <- percentages$k * percentages$N
  expected <- (exactProducts - exactProducts %% 100) / 100
  actual <- mapply(jaspAcceptanceSampling:::.bsComputeCountLimit,
                   proportion = percentages$k / 100, lotSize = percentages$N)
  expect_equal(actual, expected)
})

test_that("Bayesian count limits preserve genuinely fractional boundaries", {
  proportions <- c(.289999, .29, .290001, .29 - 1e-10, .29 + 1e-10)
  actual <- vapply(proportions, jaspAcceptanceSampling:::.bsComputeCountLimit,
                   numeric(1), lotSize = 100)
  expect_equal(actual, c(28, 29, 29, 28, 29))
  expect_equal(jaspAcceptanceSampling:::.bsComputeCountLimit(.290001, 100000), 29000)
  expect_equal(jaspAcceptanceSampling:::.bsComputeCountLimit(.289999, 100000), 28999)
})

test_that("fully inspected Bayesian lots retain inclusive AQL and RQL boundaries", {
  counts <- c(6, 7, 8, 28, 29, 30)
  regions <- c("good", "good", "middle", "middle", "middle", "bad")
  actual <- vapply(counts, function(d) {
    unlist(jaspAcceptanceSampling:::.bsComputePredictiveRegionProbabilities(
      n = 100, d = d, N = 100, aql = .07, rql = .29, alpha = 1, beta = 1
    ))
  }, numeric(3))
  expected <- vapply(regions, function(region) {
    setNames(as.numeric(c("good", "middle", "bad") == region),
             c("good", "middle", "bad"))
  }, numeric(3))
  dimnames(actual) <- dimnames(expected) <- NULL
  expect_equal(actual, expected)

  # .29 * 100 rounds below 29: this explicitly catches the AQL-side regression.
  equality <- jaspAcceptanceSampling:::.bsComputePredictiveRegionProbabilities(
    n = 100, d = 29, N = 100, aql = .29, rql = .5, alpha = 1, beta = 1
  )
  expect_equal(equality, list(good = 1, middle = 0, bad = 0))
})

test_that("Bayesian predictive probabilities, labels, summary and plot share count boundaries", {
  options <- jaspTools::analysisOptions("BayesianSampling")
  options$planningPriorDistribution <- "uniform"
  options$planningAcceptableQualityLevel <- .07
  options$planningRejectableQualityLevel <- .29
  options$inferenceSampleSize <- 20
  options$inferenceObservedDefectives <- 3
  options$inferenceLotSize <- 100
  options$inferencePosterior <- TRUE
  options$inferenceDecisionTable <- TRUE
  options$inferencePosteriorPredictivePlot <- TRUE
  options$planningPlanTable <- FALSE
  options$planningPriorPlot <- FALSE
  options$inferencePosteriorPlot <- FALSE
  options$planningThreeHypothesisBayesFactorTable <- FALSE

  results <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                    options = options, view = FALSE, quiet = TRUE)
  expect_equal(results$status, "complete")
  collection <- results$results$infContainer$collection
  table <- collection$infContainer_inferenceDecisionTable$data

  # Independent predictive reference: integrate Binomial(80,theta) against
  # the analytically known Beta(4,18) posterior after 3 defectives among 20.
  totals <- 3:83
  pmf <- vapply(0:80, function(k) {
    stats::integrate(function(theta) {
      stats::dbinom(k, 80, theta) * stats::dbeta(theta, 4, 18)
    }, lower = 0, upper = 1, rel.tol = 1e-10)$value
  }, numeric(1))
  expected <- c(good = sum(pmf[totals <= 7]),
                middle = sum(pmf[totals > 7 & totals <= 29]),
                bad = sum(pmf[totals > 29]))
  actual <- unlist(jaspAcceptanceSampling:::.bsComputePredictiveRegionProbabilities(
    n = 20, d = 3, N = 100, aql = .07, rql = .29, alpha = 1, beta = 1
  ))
  expect_equal(actual, expected, tolerance = 1e-9)
  expect_equal(vapply(table[7:9], `[[`, character(1), "col_2"),
               unname(sprintf("%.3f", expected)))

  labels <- vapply(table[7:9], `[[`, character(1), "col_1")
  labels <- gsub("&gt;", ">", gsub("&amp;", "&", labels, fixed = TRUE), fixed = TRUE)
  expect_equal(labels, c("PPD Good (\u2264 7 defectives in lot)",
                         "PPD Middle (> 7 & \u2264 29 defectives)",
                         "PPD Bad (> 29 defectives in lot)"))
  summary <- collection$infContainer_decisionSummaryText$rawtext
  expect_match(summary, "at most 29 total defectives", fixed = TRUE)
  expect_match(summary, sprintf("%.1f%%</b>", 100 * sum(expected[1:2])), fixed = TRUE)

  plotName <- collection$infContainer_ppdPlot$data
  plot <- results$state$figures[[plotName]]$obj
  expect_equal(plot$data$d_tot, totals)
  expect_equal(plot$data$pmf, pmf, tolerance = 1e-9)
  selected <- match(c(6, 7, 8, 28, 29, 30), plot$data$d_tot)
  expect_equal(as.character(plot$data$region[selected]),
               c("Good", "Good", "Middle", "Middle", "Middle", "Bad"))
  plottedMasses <- tapply(plot$data$pmf, plot$data$region, sum)
  expect_equal(unname(as.vector(plottedMasses)), unname(expected), tolerance = 1e-9)
  lineLayer <- which(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomVline"), logical(1)))
  expect_length(lineLayer, 1)
  expect_equal(sort(plot$layers[[lineLayer]]$data$x), c(7.5, 29.5))
})

# BayesianDensityPlots ----
# The actual result-engine plots must retain narrow peaks and both endpoint tails.
.bsDensityOptionsForTest <- function() {
  options <- jaspTools::analysisOptions("BayesianSampling")
  options$planningPriorDistribution <- "custom"
  options$planningPriorAlpha <- 1
  options$planningPriorBeta <- 1
  options$planningPlanTable <- FALSE
  options$planningThreeHypothesisBayesFactorTable <- FALSE
  options$planningPriorPlot <- TRUE
  options$inferencePosterior <- TRUE
  options$inferenceDecisionTable <- TRUE
  options$inferencePosteriorPlot <- TRUE
  options$inferencePosteriorPredictivePlot <- FALSE
  options
}

.bsDensityPlotForTest <- function(result, type) {
  container <- if (type == "Prior") "planContainer" else "infContainer"
  output <- result$results[[container]]$collection[[paste0(container, "_distPlot", type)]]
  expect_identical(output$status, "complete")
  expect_null(output[["error"]])
  plot <- result$state$figures[[output$data]]$obj
  expect_s3_class(plot, "ggplot")
  expect_equal(plot$scales$get_scales("x")$limits, c(0, 1))
  plot
}

.bsDensityLayerForTest <- function(plot, geom) {
  which(vapply(plot$layers, function(layer) inherits(layer$geom, geom), logical(1)))
}

.bsDensityPeakForTest <- function(plot, alpha, beta, type) {
  layer <- .bsDensityLayerForTest(plot, "GeomLine")
  raw <- subset(plot$layers[[layer]]$data, dist == type)
  mode <- if (alpha == 1) 0 else if (beta == 1) 1 else (alpha - 1) / (alpha + beta - 2)
  peak <- dbeta(mode, alpha, beta)
  expect_equal(range(raw$x), c(0, 1))
  expect_equal(max(raw$dens), peak, tolerance = 1e-7)
  expect_equal(raw$dens, dbeta(raw$x, alpha, beta))
  built <- ggplot2::ggplot_build(plot)
  line <- built$data[[layer]]
  # Prior has a dashed overlay only in the posterior plot.
  style <- if (type == "Prior" && length(unique(plot$layers[[layer]]$data$dist)) > 1L) "dashed" else "solid"
  expect_equal(max(line$y[line$linetype == style]), peak, tolerance = 1e-7)
  expect_gte(plot$scales$get_scales("y")$limits[2L], peak)
  if (type == "Posterior") {
    area <- built$data[[.bsDensityLayerForTest(plot, "GeomArea")]]
    expect_equal(max(area$y), peak, tolerance = 1e-7)
  }
  invisible(plot)
}

test_that("Bayesian sampling - adaptive grids retain finite endpoints, modes, and density mass", {
  cases <- list(c(1, 1), c(1, 1e6), c(1e6, 1), c(1e5, 1e5), c(9e10, 9e10))
  for (params in cases) {
    grid <- jaspAcceptanceSampling:::.bsCreateBetaDensityGrid(params[1L], params[2L])
    expect_equal(range(grid$x), c(0, 1))
    expect_true(all(diff(grid$x) > 0))
    expect_equal(grid$density, dbeta(grid$x, params[1L], params[2L]))
    expect_true(all(is.finite(grid$density)))
    integral <- sum(diff(grid$x) * (head(grid$density, -1L) + tail(grid$density, -1L)) / 2)
    expect_equal(integral, 1, tolerance = .001)
    if (all(params > 1)) {
      mode <- (params[1L] - 1) / (sum(params) - 2)
      expect_equal(max(grid$density), dbeta(mode, params[1L], params[2L]))
    } else {
      expect_equal(grid$density[c(1L, length(grid$density))], dbeta(c(0, 1), params[1L], params[2L]))
    }
  }
})

test_that("Bayesian sampling - actual prior and posterior layers preserve distinct narrow peaks", {
  options <- .bsDensityOptionsForTest()
  # Custom-prior controls allow at most 10000; larger parameters are tested above.
  options$planningPriorAlpha <- options$planningPriorBeta <- 10000
  options$planningAcceptableQualityLevel <- .4
  options$planningRejectableQualityLevel <- .5
  options$inferenceSampleSize <- options$inferenceLotSize <- 10000
  options$inferenceObservedDefectives <- 0
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE)
  expect_identical(result$status, "complete")
  prior <- .bsDensityPlotForTest(result, "Prior")
  posterior <- .bsDensityPlotForTest(result, "Posterior")
  .bsDensityPeakForTest(prior, 10000, 10000, "Prior")
  .bsDensityPeakForTest(posterior, 10000, 10000, "Prior")
  .bsDensityPeakForTest(posterior, 10000, 20000, "Posterior")
  expect_warning(ggplot2::ggplotGrob(prior), NA)
  expect_warning(ggplot2::ggplotGrob(posterior), NA)
})

test_that("Bayesian sampling - a reachable sharply calibrated prior is resolved in the rendered plot", {
  options <- .bsDensityOptionsForTest()
  options$planningPriorDistribution <- "impartialThreeRegion"
  options$planningAcceptableQualityLevel <- .499999
  options$planningRejectableQualityLevel <- .5
  options$planningPriorThreeRegionShapeConstraint <- "bothAtLeastOne"
  options$inferencePosterior <- FALSE
  original <- get(".bsCreateDistributionPlot", asNamespace("jaspAcceptanceSampling"))
  params <- NULL
  wrapper <- function(container, aql, rql, alpha, beta, type, ...) {
    params <<- c(alpha, beta)
    original(container, aql, rql, alpha, beta, type, ...)
  }
  result <- testthat::with_mocked_bindings(
    jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE),
    .bsCreateDistributionPlot = wrapper, .package = "jaspAcceptanceSampling")
  expect_identical(result$status, "complete")
  expect_true(all(params > 1e10))
  plot <- .bsDensityPlotForTest(result, "Prior")
  .bsDensityPeakForTest(plot, params[1L], params[2L], "Prior")
  area <- ggplot2::ggplot_build(plot)$data[[.bsDensityLayerForTest(plot, "GeomArea")]]
  expect_equal(max(area$y), dbeta((params[1L] - 1) / (sum(params) - 2), params[1L], params[2L]), tolerance = 1e-7)
  expect_warning(ggplot2::ggplotGrob(plot), NA)
})

test_that("Bayesian sampling - actual U-shaped tails are mirrored and retained when expanding axes", {
  options <- .bsDensityOptionsForTest()
  options$planningPriorAlpha <- options$planningPriorBeta <- .5
  options$inferencePosterior <- FALSE
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE)
  expect_identical(result$status, "complete")
  plot <- .bsDensityPlotForTest(result, "Prior")
  index <- .bsDensityLayerForTest(plot, "GeomLine")
  raw <- plot$layers[[index]]$data
  expect_true(all(is.infinite(raw$dens[raw$x %in% c(0, 1)])))
  finite <- raw[is.finite(raw$dens), ]
  probes <- c(1e-6, 1e-5, 1e-4, .001, .01, .05, .25)
  left <- approx(finite$x, finite$dens, probes)$y
  right <- approx(finite$x, finite$dens, 1 - probes)$y
  expect_equal(left, right, tolerance = .002)
  built <- ggplot2::ggplot_build(plot)$data[[index]]
  upper <- plot$scales$get_scales("y")$limits[2L]
  expect_true(any(is.finite(built$y) & built$y > upper))
  expect_equal(sum(is.infinite(built$y)), 2L)
  expect_warning(ggplot2::ggplotGrob(plot), NA)
  # Use the installed scale's existing out-of-bounds behavior as a manual edit does.
  yScale <- plot$scales$get_scales("y")
  yScale$limits <- c(0, upper * 10)
  expanded <- ggplot2::ggplot_build(plot)$data[[index]]
  expect_equal(plot$layers[[index]]$data, raw)
  expect_equal(expanded$x, built$x)
  visibleBefore <- is.finite(raw$dens) & raw$dens <= upper
  visibleAfter <- is.finite(raw$dens) & raw$dens <= upper * 10
  expect_equal(built$y[visibleBefore], raw$dens[visibleBefore])
  expect_equal(expanded$y[visibleAfter], raw$dens[visibleAfter])
  expect_true(any(visibleAfter & !visibleBefore))
  expect_true(any(expanded$y[is.finite(expanded$y)] > upper * 10))
  expect_equal(sum(is.infinite(expanded$y)), 2L)
  expect_warning(ggplot2::ggplotGrob(plot), NA)
})

test_that("Bayesian sampling - finite endpoint peaks and uniform overlays survive rendering", {
  options <- .bsDensityOptionsForTest()
  options$inferenceSampleSize <- options$inferenceObservedDefectives <- options$inferenceLotSize <- 10000
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE)
  expect_identical(result$status, "complete")
  prior <- .bsDensityPlotForTest(result, "Prior")
  raw <- prior$layers[[.bsDensityLayerForTest(prior, "GeomLine")]]$data
  expect_equal(range(raw$x), c(0, 1))
  expect_true(all(raw$dens == 1))
  posterior <- .bsDensityPlotForTest(result, "Posterior")
  .bsDensityPeakForTest(posterior, 10001, 1, "Posterior")
  expect_warning(ggplot2::ggplotGrob(prior), NA)
  expect_warning(ggplot2::ggplotGrob(posterior), NA)
})

test_that("Bayesian sampling - plotting leaves planning and inference numbers unchanged", {
  options <- .bsDensityOptionsForTest()
  options$planningPriorDistribution <- "impartial"
  options$planningPlanTable <- TRUE
  options$planningThreeHypothesisBayesFactorTable <- TRUE
  options$planningMaximumSampleSize <- 40
  withPlots <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE)
  options$planningPriorPlot <- options$inferencePosteriorPlot <- FALSE
  withoutPlots <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE)
  expect_identical(withPlots$status, "complete")
  expect_identical(withoutPlots$status, "complete")
  for (key in c("planTable", "threeBFTable")) {
    name <- paste0("planContainer_", key)
    before <- withPlots$results$planContainer$collection[[name]]$data
    expect_gt(length(before), 0L)
    expect_equal(withoutPlots$results$planContainer$collection[[name]]$data, before)
  }
  before <- withPlots$results$infContainer$collection$infContainer_inferenceDecisionTable$data
  expect_gt(length(before), 0L)
  expect_equal(withoutPlots$results$infContainer$collection$infContainer_inferenceDecisionTable$data, before)
})


test_that("Bayesian sampling - off-panel density coordinates stay bounded without changing visible values", {
  x <- c(-Inf, -1e20, -10, 0, 1, 4, 10, 11, 20, 1e21, Inf, NA_real_)
  mapped <- jaspAcceptanceSampling:::.bsKeepDensityTails(x, c(0, 10))
  inside <- is.finite(x) & x >= 0 & x <= 10
  expect_identical(mapped[inside], x[inside])
  expect_true(all(mapped[is.finite(mapped)] >= -10))
  expect_true(all(mapped[is.finite(mapped)] <= 20))
  expect_true(any(mapped[is.finite(mapped)] > 10))
  expect_identical(mapped[is.infinite(x)], x[is.infinite(x)])
  expect_identical(is.na(mapped), is.na(x))
})

test_that("Bayesian sampling - an asymmetric U prior renders despite extremely large off-panel densities", {
  options <- .bsDensityOptionsForTest()
  options$planningPriorDistribution <- "impartial"
  options$planningPriorImpartialShape <- "uShaped"
  options$planningPriorImpartialCustomLocation <- TRUE
  options$planningPriorImpartialLocation <- .95
  options$planningRejectableQualityLevel <- .15
  options$inferencePosterior <- FALSE
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE)
  expect_identical(result$status, "complete")
  plot <- .bsDensityPlotForTest(result, "Prior")
  index <- .bsDensityLayerForTest(plot, "GeomLine")
  raw <- plot$layers[[index]]$data
  expect_gt(max(raw$dens[is.finite(raw$dens)]), 1e20)
  built <- ggplot2::ggplot_build(plot)$data[[index]]
  upper <- plot$scales$get_scales("y")$limits[2L]
  expect_lte(max(built$y[is.finite(built$y)]), 2 * upper)
  expect_equal(sum(is.infinite(built$y)), 2L)
  path <- tempfile(fileext = ".png")
  withr::defer(unlink(path))
  expect_warning(ggplot2::ggsave(path, plot, width = 5, height = 4, dpi = 100, bg = "white"), NA)
  expect_gt(file.info(path)$size, 0)
  expect_equal(plot$layers[[index]]$data, raw)
})

# BayesianEvidenceOutputs ----
# Evidence strength and meeting the selected planning target are distinct outputs.

.bsEvidenceOptionsForTest <- function() {
  options <- jaspTools::analysisOptions("BayesianSampling")
  options$planningPlanTable <- FALSE
  options$planningPriorPlot <- FALSE
  options$planningThreeHypothesisBayesFactorTable <- FALSE
  options$planningPriorDistribution <- "impartial"
  options$planningPriorImpartialCustomLocation <- FALSE
  options$planningAcceptableQualityLevel <- .05
  options$planningRejectableQualityLevel <- .15
  options$planningMinimumBayesFactor <- 30
  options$inferencePosterior <- TRUE
  options$inferenceSampleSize <- 30
  options$inferenceObservedDefectives <- 0
  options$inferenceLotSize <- 100
  options$inferenceDecisionTable <- TRUE
  options$inferencePosteriorPlot <- TRUE
  options$inferencePosteriorPredictivePlot <- FALSE
  options
}

.bsEvidenceCollectionForTest <- function(result) {
  result$results$infContainer$collection
}

.bsEvidenceTextForTest <- function(output) {
  gsub("<[^>]+>", "", paste(output$rawtext, collapse = ""))
}

.bsEvidenceRowForTest <- function(table, label) {
  rows <- Filter(function(row) identical(row$col_1, label), table$data)
  if (length(rows) != 1L) return(NA_character_)
  rows[[1L]]$col_2
}

.bsEvidenceSequenceForTest <- function(options, changes) {
  original <- get(".bsRunInferenceAnalysis", asNamespace("jaspAcceptanceSampling"))
  observed <- list()
  wrapper <- function(jaspResults, options, position) {
    original(jaspResults, options, position)
    private <- jaspResults$.__enclos_env__$private
    private$complete()
    readCollection <- function() {
      result <- jsonlite::fromJSON(
        jaspTools:::getJsonResultsFromJaspResults(jaspResults), simplifyVector = FALSE)
      .bsEvidenceCollectionForTest(result)
    }
    observed[[1L]] <<- readCollection()
    for (i in seq_along(changes)) {
      options[names(changes[[i]])] <- changes[[i]]
      private$changeOptions(as.character(jsonlite::toJSON(options)))
      jaspBase:::emptyRecomputed()
      original(jaspResults, options, position)
      private$complete()
      observed[[i + 1L]] <<- readCollection()
    }
  }
  testthat::local_mocked_bindings(.bsRunInferenceAnalysis = wrapper,
                                 .package = "jaspAcceptanceSampling")
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                  options = options, view = FALSE)
  expect_identical(result$status, "complete")
  expect_length(observed, length(changes) + 1L)
  observed
}

test_that("Bayesian sampling - changing the target updates status without changing evidence", {
  options <- .bsEvidenceOptionsForTest()
  observed <- .bsEvidenceSequenceForTest(options,
                                        list(list(planningMinimumBayesFactor = 1000), list(planningMinimumBayesFactor = 30)))
  expectedC <- c("1", "Not available", "1")
  expectedStatus <- c(
    "The selected Bayes-factor target of 30 has been reached.",
    "The selected Bayes-factor target of 1000 has not been reached.",
    "The selected Bayes-factor target of 30 has been reached.")
  for (i in seq_along(observed)) {
    collection <- observed[[i]]
    table <- collection$infContainer_inferenceDecisionTable
    expect_equal(as.numeric(.bsEvidenceRowForTest(table, "Bayes Factor")), 188.832)
    expect_identical(.bsEvidenceRowForTest(table, "Acceptance Number (c)"), expectedC[i])
    for (key in c("infContainer_decisionSummaryText", "infContainer_bfText")) {
      text <- .bsEvidenceTextForTest(collection[[key]])
      expect_match(text, "Strong evidence that the proportion defective is below the RQL.", fixed = TRUE)
      expect_match(text, expectedStatus[i], fixed = TRUE)
      expect_match(text, "188.83", fixed = TRUE)
      expect_match(text, "use the unrounded Bayes factor", fixed = TRUE)
      expect_false(grepl("accepting the lot|rejecting the lot", text))
    }
  }
})

test_that("Bayesian sampling - evidence descriptions follow data in both inference outputs", {
  options <- .bsEvidenceOptionsForTest()
  observed <- .bsEvidenceSequenceForTest(options,
    lapply(c(1, 2, 4, 7, 8), function(d) list(inferenceObservedDefectives = d)))
  expectedBf <- c(188.832, 31.223, 8.881, 1.478, .157, .069)
  expectedEvidence <- c(
    "Strong evidence that the proportion defective is below the RQL.",
    "Strong evidence that the proportion defective is below the RQL.",
    "Moderate evidence that the proportion defective is below the RQL.",
    "Inconclusive evidence about whether the proportion defective is below the RQL.",
    "Moderate evidence that the proportion defective is at or above the RQL.",
    "Strong evidence that the proportion defective is at or above the RQL.")
  expectedStatus <- c(
    rep("The selected Bayes-factor target of 30 has been reached.", 2L),
    rep("The selected Bayes-factor target of 30 has not been reached.", 4L))
  for (i in seq_along(observed)) {
    collection <- observed[[i]]
    table <- collection$infContainer_inferenceDecisionTable
    expect_equal(as.numeric(.bsEvidenceRowForTest(table, "Bayes Factor")), expectedBf[i])
    expect_identical(.bsEvidenceRowForTest(table, "Acceptance Number (c)"), "1")
    for (key in c("infContainer_decisionSummaryText", "infContainer_bfText")) {
      text <- .bsEvidenceTextForTest(collection[[key]])
      expect_match(text, expectedEvidence[i], fixed = TRUE)
      expect_match(text, expectedStatus[i], fixed = TRUE)
      expect_false(grepl("accepting the lot|rejecting the lot", text))
    }
  }
})

test_that("Bayesian sampling - posterior-only output reports evidence and the selected target", {
  options <- .bsEvidenceOptionsForTest()
  options$inferenceDecisionTable <- FALSE
  options$planningMinimumBayesFactor <- 1000
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                  options = options, view = FALSE)
  collection <- .bsEvidenceCollectionForTest(result)
  expect_identical(result$status, "complete")
  expect_null(collection$infContainer_inferenceDecisionTable)
  expect_null(collection$infContainer_decisionSummaryText)
  plot <- collection$infContainer_distPlotPosterior
  expect_false(is.null(plot))
  expect_null(plot[["error"]])
  expect_identical(plot$status, "complete")
  text <- .bsEvidenceTextForTest(collection$infContainer_bfText)
  expect_match(text, "Strong evidence that the proportion defective is below the RQL.", fixed = TRUE)
  expect_match(text, "The selected Bayes-factor target of 1000 has not been reached.", fixed = TRUE)
  expect_match(text, "188.83", fixed = TRUE)
  expect_match(text, "use the unrounded Bayes factor", fixed = TRUE)
  expect_false(grepl("accepting the lot|rejecting the lot", text))
})


test_that("Bayesian sampling - target comparison allows equality and explains targets below one", {
  lowTarget <- .bsEvidenceOptionsForTest()
  lowTarget$inferenceObservedDefectives <- 7
  lowTarget$planningMinimumBayesFactor <- .1
  equalTarget <- .bsEvidenceOptionsForTest()
  equalTarget$planningPriorDistribution <- "uniform"
  equalTarget$planningRejectableQualityLevel <- .5
  equalTarget$inferenceSampleSize <- 1
  equalTarget$planningMinimumBayesFactor <- 3
  cases <- list(lowTarget, equalTarget)
  expectedBf <- c(.157, 3)
  expectedC <- c("7", "0")
  expectedEvidence <- c(
    "Moderate evidence that the proportion defective is at or above the RQL.",
    "Moderate evidence that the proportion defective is below the RQL.")
  expectedTarget <- c(
    "The selected Bayes-factor target of 0.1 has been reached.",
    "The selected Bayes-factor target of 3 has been reached.")
  caveat <- paste("A target at or below 1 does not require evidence favoring",
                  "a proportion defective below the RQL.")
  for (i in seq_along(cases)) {
    result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                    options = cases[[i]], view = FALSE)
    expect_identical(result$status, "complete")
    collection <- .bsEvidenceCollectionForTest(result)
    table <- collection$infContainer_inferenceDecisionTable
    expect_equal(as.numeric(.bsEvidenceRowForTest(table, "Bayes Factor")), expectedBf[i])
    expect_identical(.bsEvidenceRowForTest(table, "Acceptance Number (c)"), expectedC[i])
    for (key in c("infContainer_decisionSummaryText", "infContainer_bfText")) {
      text <- .bsEvidenceTextForTest(collection[[key]])
      expect_match(text, expectedEvidence[i], fixed = TRUE)
      expect_match(text, expectedTarget[i], fixed = TRUE)
      expect_identical(grepl(caveat, text, fixed = TRUE), i == 1L)
      expect_false(grepl("accepting the lot|rejecting the lot", text))
    }
  }
})

# BayesianEvidenceWording ----
test_that("Bayesian evidence wording preserves the existing exact boundary conventions", {
  values <- c(.05, .1 - 1e-12, .1, .1 + 1e-12,
              1/3 - 1e-12, 1/3, 1/3 + 1e-12, 1,
              3 - 1e-12, 3, 3 + 1e-12,
              10 - 1e-12, 10, 10 + 1e-12, 100)
  strongAbove <- "Strong evidence that the proportion defective is at or above the RQL."
  moderateAbove <- "Moderate evidence that the proportion defective is at or above the RQL."
  inconclusive <- "Inconclusive evidence about whether the proportion defective is below the RQL."
  moderateBelow <- "Moderate evidence that the proportion defective is below the RQL."
  strongBelow <- "Strong evidence that the proportion defective is below the RQL."
  expected <- c(strongAbove, strongAbove,
                moderateAbove, moderateAbove, moderateAbove,
                inconclusive, inconclusive, inconclusive, inconclusive,
                moderateBelow, moderateBelow, moderateBelow,
                strongBelow, strongBelow, strongBelow)
  actual <- vapply(log(values), jaspAcceptanceSampling:::.bsCreateBayesFactorEvidenceText,
                   character(1), tolerance = 0)
  expect_equal(actual, expected)
  expect_false(any(grepl("accept|reject", actual, ignore.case = TRUE)))
})

test_that("Bayesian target wording compares unrounded values and includes equality", {
  for (target in c(.0001, .1, 1/3, 1, 3, 10, 30, 10000)) {
    values <- target * c(1 - 1e-12, 1, 1 + 1e-12)
    actual <- vapply(log(values), jaspAcceptanceSampling:::.bsCreateBayesFactorTargetText,
                     character(1), minimumBayesFactor = target, tolerance = 0)
    expect_equal(grepl("has not been reached.", actual, fixed = TRUE), c(TRUE, FALSE, FALSE))
    expect_equal(grepl("has been reached.", actual, fixed = TRUE), c(FALSE, TRUE, TRUE))
    expect_true(all(grepl("Evidence labels and the target comparison use the unrounded Bayes factor.",
                          actual, fixed = TRUE)))
    expect_equal(grepl("A target at or below 1 does not require evidence favoring a proportion defective below the RQL.",
                       actual, fixed = TRUE), rep(target <= 1, 3))
    expect_false(any(grepl("accept|reject", actual, ignore.case = TRUE)))
  }
  expect_match(jaspAcceptanceSampling:::.bsCreateBayesFactorTargetText(logBayesFactor = log(.0001), minimumBayesFactor = .0001, tolerance = 0),
               "target of 0.0001 has been reached.", fixed = TRUE)
})

test_that("Bayesian evidence strength and selected-target status remain independent", {
  # Strong favorable evidence can still fall short of the selected target.
  strongUnmet <- c(jaspAcceptanceSampling:::.bsCreateBayesFactorEvidenceText(log(20), tolerance = 0),
                    jaspAcceptanceSampling:::.bsCreateBayesFactorTargetText(logBayesFactor = log(20), minimumBayesFactor = 30, tolerance = 0))
  expect_match(strongUnmet[1], "Strong evidence", fixed = TRUE)
  expect_match(strongUnmet[2], "has not been reached.", fixed = TRUE)

  # A permitted low target can be reached despite evidence in the other direction.
  adverseReached <- c(jaspAcceptanceSampling:::.bsCreateBayesFactorEvidenceText(log(.05), tolerance = 0),
                       jaspAcceptanceSampling:::.bsCreateBayesFactorTargetText(logBayesFactor = log(.05), minimumBayesFactor = .01, tolerance = 0))
  expect_match(adverseReached[1], "Strong evidence that the proportion defective is at or above", fixed = TRUE)
  expect_match(adverseReached[2], "has been reached.", fixed = TRUE)
  expect_match(adverseReached[2], "does not require evidence favoring", fixed = TRUE)

  # BF=1 meets a target of 1 without favoring either hypothesis.
  neutral <- c(jaspAcceptanceSampling:::.bsCreateBayesFactorEvidenceText(log(1), tolerance = 0),
               jaspAcceptanceSampling:::.bsCreateBayesFactorTargetText(logBayesFactor = log(1), minimumBayesFactor = 1, tolerance = 0))
  expect_match(neutral[1], "Inconclusive", fixed = TRUE)
  expect_match(neutral[2], "has been reached.", fixed = TRUE)
})

# BayesianInputErrors ----
# Invalid inputs must produce visible errors and recover in the real result engine.
.bsInputErrorOptionsForTest <- function() {
  options <- jaspTools::analysisOptions("BayesianSampling")
  options$planningPlanTable <- FALSE
  options$planningThreeHypothesisBayesFactorTable <- FALSE
  options$planningPriorPlot <- FALSE
  options$inferencePosterior <- TRUE
  options$inferenceDecisionTable <- TRUE
  options$inferencePosteriorPlot <- TRUE
  options$inferencePosteriorPredictivePlot <- TRUE
  options
}

.bsInputErrorCollectionForTest <- function(result) {
  result$results$infContainer$collection
}

.bsExpectInputErrorForTest <- function(collection, message) {
  error <- collection$infContainer_inputError
  expect_identical(error$status, "error")
  expect_match(paste(error$error$errorMessage, collapse = ""), message, fixed = TRUE)
  for (key in c("inferenceDecisionTable", "decisionSummaryText", "distPlotPosterior", "bfText", "ppdPlot", "priorError", "numericalError"))
    expect_null(collection[[paste0("infContainer_", key)]])
}

.bsInputErrorSequenceForTest <- function(options, changes) {
  original <- get(".bsRunInferenceAnalysis", asNamespace("jaspAcceptanceSampling"))
  observed <- list()
  wrapper <- function(jaspResults, options, position) {
    private <- jaspResults$.__enclos_env__$private
    capture <- function() {
      private$complete()
      jsonlite::fromJSON(jaspTools:::getJsonResultsFromJaspResults(jaspResults), simplifyVector = FALSE)
    }
    original(jaspResults, options, position)
    observed[[1L]] <<- capture()
    for (i in seq_along(changes)) {
      options[names(changes[[i]])] <- changes[[i]]
      private$changeOptions(as.character(jsonlite::toJSON(options, digits = NA)))
      jaspBase:::emptyRecomputed()
      jaspAcceptanceSampling:::.bsCreateProcedure(jaspResults, options, 0)
      jaspAcceptanceSampling:::.bsRunPlanningAnalysis(jaspResults, options, 1)
      original(jaspResults, options, position)
      observed[[i + 1L]] <<- capture()
    }
  }
  result <- testthat::with_mocked_bindings(
    jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE),
    .bsRunInferenceAnalysis = wrapper, .package = "jaspAcceptanceSampling")
  expect_identical(result$status, "complete")
  expect_length(observed, length(changes) + 1L)
  observed
}

test_that("Bayesian sampling - invalid counts and BF targets are rejected by the QML input bounds", {
  cases <- c(inferenceSampleSize = -1, inferenceObservedDefectives = -1, planningMinimumBayesFactor = 0)
  for (option in names(cases)) {
    options <- .bsInputErrorOptionsForTest()
    options[[option]] <- unname(cases[[option]])
    expect_error(
      jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE),
      paste0(option, ": The value must be"), fixed = TRUE)
  }
})

test_that("Bayesian sampling - inconsistent data and lot sizes show visible errors", {
  cases <- list(
    list(change = list(inferenceObservedDefectives = 31), message = "The observed number of defectives (d) cannot exceed the sample size (n)"),
    list(change = list(inferenceLotSize = 29), message = "Lot size (N) must be at least"))
  for (case in cases) {
    options <- .bsInputErrorOptionsForTest()
    options[names(case$change)] <- case$change
    result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE)
    expect_identical(result$status, "complete")
    .bsExpectInputErrorForTest(.bsInputErrorCollectionForTest(result), case$message)
  }
})

test_that("Bayesian sampling - corrected inputs replace errors with current tables, HTML, and plots", {
  options <- .bsInputErrorOptionsForTest()
  observed <- .bsInputErrorSequenceForTest(options, list(
    list(inferenceObservedDefectives = 31),
    list(inferenceSampleSize = 40, inferenceObservedDefectives = 2),
    list(inferenceLotSize = 39),
    list(inferenceLotSize = 150),
    list(planningMinimumBayesFactor = 0),
    list(planningMinimumBayesFactor = 10)))
  messages <- c("The observed number of defectives (d) cannot exceed the sample size (n)", "Lot size (N) must be at least", "minimum Bayes factor (> 0)")
  for (j in seq_along(messages))
    .bsExpectInputErrorForTest(.bsInputErrorCollectionForTest(observed[[2L * j]]), messages[j])
  for (i in c(1L, 3L, 5L, 7L)) {
    collection <- .bsInputErrorCollectionForTest(observed[[i]])
    for (error in c("inputError", "priorError", "numericalError"))
      expect_null(collection[[paste0("infContainer_", error)]])
    for (key in c("inferenceDecisionTable", "distPlotPosterior", "ppdPlot")) {
      output <- collection[[paste0("infContainer_", key)]]
      expect_identical(output$status, "complete")
      expect_null(output[["error"]])
    }
    for (key in c("decisionSummaryText", "bfText")) {
      output <- collection[[paste0("infContainer_", key)]]
      expect_gt(nchar(paste(output$rawtext, collapse = "")), 0)
      expect_null(output[["error"]])
    }
  }
  # Recovery must represent the new data, rather than merely remove the error banner.
  options$inferenceSampleSize <- 40
  options$inferenceObservedDefectives <- 2
  options$inferenceLotSize <- 150
  options$planningMinimumBayesFactor <- 10
  fresh <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE)
  expect_identical(fresh$status, "complete")
  final <- .bsInputErrorCollectionForTest(observed[[7L]])
  reference <- .bsInputErrorCollectionForTest(fresh)
  expect_equal(final$infContainer_inferenceDecisionTable$data, reference$infContainer_inferenceDecisionTable$data)
  expect_false(identical(final$infContainer_inferenceDecisionTable$data,
                         .bsInputErrorCollectionForTest(observed[[1L]])$infContainer_inferenceDecisionTable$data))
  for (key in c("infContainer_decisionSummaryText", "infContainer_bfText"))
    expect_equal(final[[key]]$rawtext, reference[[key]]$rawtext)
  for (key in c("infContainer_distPlotPosterior", "infContainer_ppdPlot"))
    expect_false(identical(final[[key]]$data, .bsInputErrorCollectionForTest(observed[[1L]])[[key]]$data))
})

test_that("Bayesian sampling - changing between input and prior errors removes the previous message", {
  options <- .bsInputErrorOptionsForTest()
  options$inferenceObservedDefectives <- 31
  observed <- .bsInputErrorSequenceForTest(options, list(
    list(planningAcceptableQualityLevel = .2),
    list(planningAcceptableQualityLevel = .05),
    list(inferenceObservedDefectives = 0)))
  for (i in c(1L, 3L))
    .bsExpectInputErrorForTest(.bsInputErrorCollectionForTest(observed[[i]]), "The observed number of defectives (d) cannot exceed the sample size (n)")
  priorFailure <- .bsInputErrorCollectionForTest(observed[[2L]])
  expect_null(priorFailure$infContainer_inputError)
  expect_null(priorFailure$infContainer_numericalError)
  expect_identical(priorFailure$infContainer_priorError$status, "error")
  expect_match(paste(priorFailure$infContainer_priorError$error$errorMessage, collapse = ""),
               "0 < AQL < RQL < 1", fixed = TRUE)
  for (key in c("inferenceDecisionTable", "decisionSummaryText", "distPlotPosterior", "bfText", "ppdPlot"))
    expect_null(priorFailure[[paste0("infContainer_", key)]])
  recovered <- .bsInputErrorCollectionForTest(observed[[4L]])
  for (key in c("inputError", "priorError", "numericalError"))
    expect_null(recovered[[paste0("infContainer_", key)]])
  expect_identical(recovered$infContainer_inferenceDecisionTable$status, "complete")
  expect_identical(recovered$infContainer_distPlotPosterior$status, "complete")
  expect_identical(recovered$infContainer_ppdPlot$status, "complete")
})

test_that("Bayesian sampling - legacy parent-container errors refresh without locked-state failures", {
  for (section in c("inference", "planning")) {
    builderName <- if (section == "inference") ".bsRunInferenceAnalysis" else ".bsRunPlanningAnalysis"
    containerName <- if (section == "inference") "infContainer" else "planContainer"
    original <- get(builderName, asNamespace("jaspAcceptanceSampling"))
    observed <- list()
    wrapper <- function(jaspResults, options, position) {
      private <- jaspResults$.__enclos_env__$private
      capture <- function() {
        private$complete()
        jsonlite::fromJSON(jaspTools:::getJsonResultsFromJaspResults(jaspResults), simplifyVector = FALSE)
      }
      original(jaspResults, options, position)
      observed[[1L]] <<- capture()
      # Reproduce the old implementation's error on the actual existing container.
      jaspResults[[containerName]]$setError("Legacy input error")
      observed[[2L]] <<- capture()
      jaspBase:::emptyRecomputed()
      original(jaspResults, options, position)
      observed[[3L]] <<- capture()
    }
    options <- .bsInputErrorOptionsForTest()
    options$planningPlanTable <- section == "planning"
    options$planningThreeHypothesisBayesFactorTable <- section == "planning"
    options$planningPriorPlot <- section == "planning"
    bindings <- setNames(list(wrapper), builderName)
    result <- do.call(testthat::with_mocked_bindings, c(list(
      quote(jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE))),
      bindings, list(.package = "jaspAcceptanceSampling")))
    expect_identical(result$status, "complete")
    expect_length(observed, 3L)
    before <- observed[[1L]]$results[[containerName]]$collection
    broken <- observed[[2L]]$results[[containerName]]$collection
    recovered <- observed[[3L]]$results[[containerName]]$collection
    tableKey <- paste0(containerName, if (section == "planning") "_planTable" else "_inferenceDecisionTable")
    expect_identical(broken[[tableKey]]$status, "error")
    expect_match(paste(broken[[tableKey]]$error$errorMessage, collapse = ""), "Legacy input error", fixed = TRUE)
    expect_identical(recovered[[tableKey]]$status, "complete")
    expect_null(recovered[[tableKey]][["error"]])
    expect_equal(recovered[[tableKey]]$data, before[[tableKey]]$data)
    for (output in recovered) expect_null(output[["error"]])
    if (section == "planning") {
      expect_identical(recovered$planContainer_distPlotPrior$status, "complete")
      expect_equal(recovered$planContainer_threeBFTable$data, before$planContainer_threeBFTable$data)
    } else {
      expect_identical(recovered$infContainer_distPlotPosterior$status, "complete")
      expect_identical(recovered$infContainer_ppdPlot$status, "complete")
      expect_equal(recovered$infContainer_decisionSummaryText$rawtext, before$infContainer_decisionSummaryText$rawtext)
    }
  }
})

test_that("Bayesian sampling - inconsistent counts recover by correcting either entered value", {
  options <- .bsInputErrorOptionsForTest()
  options$planningPriorDistribution <- "uniform"
  options$inferenceSampleSize <- 100
  options$inferenceObservedDefectives <- 29
  options$inferenceLotSize <- 200
  observed <- .bsInputErrorSequenceForTest(options, list(
    list(inferenceObservedDefectives = 101),
    list(inferenceObservedDefectives = 29),
    list(inferenceObservedDefectives = 101),
    list(inferenceSampleSize = 101),
    list(inferenceLotSize = 100),
    list(inferenceLotSize = 200),
    list(inferenceSampleSize = 100),
    list(inferenceSampleSize = 101)))
  for (i in c(2L, 4L, 8L)) {
    .bsExpectInputErrorForTest(.bsInputErrorCollectionForTest(observed[[i]]),
      "The observed number of defectives (d) cannot exceed the sample size (n).")
  }
  .bsExpectInputErrorForTest(.bsInputErrorCollectionForTest(observed[[6L]]),
    "Lot size (N) must be at least as large as the sample size (n).")
  for (i in c(3L, 5L, 7L, 9L)) {
    collection <- .bsInputErrorCollectionForTest(observed[[i]])
    for (key in c("inputError", "priorError", "numericalError"))
      expect_null(collection[[paste0("infContainer_", key)]])
    for (key in c("inferenceDecisionTable", "distPlotPosterior", "ppdPlot")) {
      output <- collection[[paste0("infContainer_", key)]]
      expect_identical(output$status, "complete")
      expect_null(output[["error"]])
    }
    for (key in c("decisionSummaryText", "bfText"))
      expect_gt(nchar(paste(collection[[paste0("infContainer_", key)]]$rawtext, collapse = "")), 0)
  }
  # Lowering d restores the original data; raising n preserves the entered d=101.
  expect_equal(.bsInputErrorCollectionForTest(observed[[3L]])$infContainer_inferenceDecisionTable$data,
               .bsInputErrorCollectionForTest(observed[[1L]])$infContainer_inferenceDecisionTable$data)
  options$inferenceSampleSize <- 101
  options$inferenceObservedDefectives <- 101
  fresh <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE)
  expect_identical(fresh$status, "complete")
  expected <- .bsInputErrorCollectionForTest(fresh)
  for (i in c(5L, 7L, 9L)) {
    collection <- .bsInputErrorCollectionForTest(observed[[i]])
    expect_equal(collection$infContainer_inferenceDecisionTable$data,
                 expected$infContainer_inferenceDecisionTable$data)
    expect_equal(collection$infContainer_decisionSummaryText$rawtext,
                 expected$infContainer_decisionSummaryText$rawtext)
  }
})

# BayesianOutputPrecision ----
test_that("Bayesian predictive plots label a fully inspected non-round count", {
  options <- jaspTools::analysisOptions("BayesianSampling")
  options$planningPriorDistribution <- "uniform"
  options$planningPlanTable <- FALSE
  options$planningPriorPlot <- FALSE
  options$planningThreeHypothesisBayesFactorTable <- FALSE
  options$inferencePosterior <- TRUE
  options$inferenceDecisionTable <- FALSE
  options$inferencePosteriorPlot <- FALSE
  options$inferencePosteriorPredictivePlot <- TRUE
  options$inferenceSampleSize <- 100
  options$inferenceObservedDefectives <- 29
  options$inferenceLotSize <- 100

  results <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                    options = options, view = FALSE, quiet = TRUE)
  expect_equal(results$status, "complete")
  plotName <- results$results$infContainer$collection$infContainer_ppdPlot$data
  plot <- results$state$figures[[plotName]]$obj
  expect_equal(plot$data$d_tot, 29)
  expect_equal(plot$data$pmf, 1)
  expect_warning(ggplot2::ggplotGrob(plot), NA)

  axis <- ggplot2::ggplot_build(plot)$layout$panel_params[[1]]$x
  expect_true(29 %in% axis$get_breaks())
  expect_true("29" %in% axis$get_labels())
  expect_equal(plot$scales$get_scales("x")$limits, c(28.5, 29.5))
})

test_that("Bayesian predictive plots preserve their regular count axis", {
  # Preserve the existing axis for an ordinary non-degenerate support.
  scale <- jaspAcceptanceSampling:::.bsCreatePredictiveXAxisScale(0:67)
  expect_equal(scale$breaks, seq(0, 70, by = 10))
  expect_equal(scale$limits, c(-0.5, 67.5))
})

test_that("Bayesian quality thresholds retain input precision in tables and text", {
  cases <- data.frame(
    aql = c(.0001, .000001, .123456),
    rql = c(.0002, .000002, .123457),
    aql_text = c("0.0001", "0.000001", "0.123456"),
    rql_text = c("0.0002", "0.000002", "0.123457"),
    aql_percent = c("0.01", "0.0001", "12.3456"),
    rql_percent = c("0.02", "0.0002", "12.3457")
  )
  for (i in seq_len(nrow(cases))) {
    case <- cases[i, ]
    options <- jaspTools::analysisOptions("BayesianSampling")
    options$planningPriorDistribution <- "uniform"
    options$planningAcceptableQualityLevel <- case$aql
    options$planningRejectableQualityLevel <- case$rql
    options$planningPlanTable <- FALSE
    options$planningPriorPlot <- FALSE
    options$planningThreeHypothesisBayesFactorTable <- FALSE
    options$inferencePosterior <- TRUE
    options$inferenceDecisionTable <- TRUE
    options$inferencePosteriorPlot <- TRUE
    options$inferencePosteriorPredictivePlot <- FALSE
    options$inferenceSampleSize <- 30
    options$inferenceObservedDefectives <- 0
    options$inferenceLotSize <- 100

    results <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                      options = options, view = FALSE, quiet = TRUE)
    expect_equal(results$status, "complete")
    collection <- results$results$infContainer$collection
    table <- collection$infContainer_inferenceDecisionTable$data
    labels <- vapply(table, `[[`, character(1), "col_1")
    values <- vapply(table, `[[`, character(1), "col_2")
    expect_equal(values[match("AQL", labels)], case$aql_text)
    expect_equal(values[match("RQL", labels)], case$rql_text)
    expect_match(collection$infContainer_decisionSummaryText$rawtext,
                 paste0("RQL of <b>", case$rql_text, "</b>"), fixed = TRUE)
    expect_match(collection$infContainer_bfText$rawtext,
                 paste0("< <u>", case$rql_text, "</u>"), fixed = TRUE)

    procedure <- results$results$procedureContainer$collection$procedureContainer_intro$rawtext
    expect_match(procedure, paste0("set at <b>", case$aql_percent, "%</b>"), fixed = TRUE)
    expect_match(procedure, paste0("set at <b>", case$rql_percent, "%</b>"), fixed = TRUE)
    expect_match(procedure, paste0("&ge; ", case$rql_percent, "%"), fixed = TRUE)
    expect_match(procedure, paste0("&theta; < ", case$rql_percent, "%"), fixed = TRUE)

    # These presentation changes must retain the numerical results. With a
    # uniform prior and zero defectives among 30, the posterior is Beta(1,31).
    expectedBf <- expm1(-31 * log1p(-case$rql)) * (1 - case$rql) / case$rql
    expect_equal(values[match("Bayes Factor", labels)], sprintf("%.3f", expectedBf))

    # Independent combinatorial form of the finite-lot posterior prediction:
    # P(D=k | d=0,n=30,N=100) = choose(100-k,30) / choose(101,31).
    totals <- 0:70
    pmf <- choose(100 - totals, 30) / choose(101, 31)
    acceptableQualityCountLimit <- floor(case$aql * 100)
    rejectableQualityCountLimit <- floor(case$rql * 100)
    expectedPpd <- c(sum(pmf[totals <= acceptableQualityCountLimit]),
                      sum(pmf[totals > acceptableQualityCountLimit & totals <= rejectableQualityCountLimit]),
                      sum(pmf[totals > rejectableQualityCountLimit]))
    expect_equal(values[startsWith(labels, "PPD ")], sprintf("%.3f", expectedPpd))
  }
})

# BayesianPriorPlanning ----
# Prior inspection must not depend on finding an acceptable sampling plan.

.bsPriorPlanningOptionsForTest <- function() {
  options <- jaspTools::analysisOptions("BayesianSampling")
  options$planningPriorPlot <- TRUE
  options$planningPlanTable <- FALSE
  options$planningThreeHypothesisBayesFactorTable <- FALSE
  options$inferencePosterior <- FALSE
  options$planningMaximumSampleSize <- 1
  options$planningMinimumBayesFactor <- 30
  options
}

.bsPlanningCollectionForTest <- function(results) {
  results$results$planContainer$collection
}

test_that("Bayesian sampling - prior-only output does not search for a sampling plan", {
  options <- .bsPriorPlanningOptionsForTest()
  testthat::local_mocked_bindings(
    .bsGeneratePlans = function(...) stop("Prior inspection must not search for a plan."),
    .package = "jaspAcceptanceSampling")
  results <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                   options = options, view = FALSE)
  collection <- .bsPlanningCollectionForTest(results)
  prior <- collection$planContainer_distPlotPrior
  expect_identical(results$status, "complete")
  expect_false(is.null(prior))
  expect_null(prior[["error"]])
  expect_identical(prior$status, "complete")
  expect_true(prior$data %in% names(results$state$figures))
  expect_null(collection$planContainer_planTable)
  expect_null(collection$planContainer_threeBFTable)
})

test_that("Bayesian sampling - infeasible requested tables do not suppress a valid prior", {
  for (requested in list(c(TRUE, FALSE), c(FALSE, TRUE), c(TRUE, TRUE))) {
    options <- .bsPriorPlanningOptionsForTest()
    options$planningPlanTable <- requested[1L]
    options$planningThreeHypothesisBayesFactorTable <- requested[2L]
    results <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                     options = options, view = FALSE)
    collection <- .bsPlanningCollectionForTest(results)
    prior <- collection$planContainer_distPlotPrior
    expect_identical(results$status, "complete")
    expect_false(is.null(prior))
    expect_null(prior[["error"]])
  expect_identical(prior$status, "complete")
    expect_true(prior$data %in% names(results$state$figures))
    keys <- c("planContainer_planTable", "planContainer_threeBFTable")
    for (i in seq_along(keys)) {
      output <- collection[[keys[i]]]
      if (requested[i]) {
        expect_false(is.null(output))
        expect_match(paste(output$error$errorMessage, collapse = ""),
                     "No sampling plan found", fixed = TRUE)
        expect_identical(output$status, "error")
      } else {
        expect_null(output)
      }
    }
  }
})

test_that("Bayesian sampling - invalid planning controls are rejected by the QML input bounds", {
  for (option in c("planningMaximumSampleSize", "planningMinimumBayesFactor")) {
    options <- .bsPriorPlanningOptionsForTest()
    options$planningPlanTable <- TRUE
    options$planningThreeHypothesisBayesFactorTable <- TRUE
    options[[option]] <- 0
    expect_error(
      jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE),
      paste0(option, ": The value must be"), fixed = TRUE)
  }
})

test_that("Bayesian sampling - prior survives plan infeasibility, invalid BF targets, and recovery", {
  options <- .bsPriorPlanningOptionsForTest()
  options$planningPlanTable <- TRUE
  options$planningThreeHypothesisBayesFactorTable <- TRUE
  options$planningMaximumSampleSize <- 40
  original <- get(".bsRunPlanningAnalysis", asNamespace("jaspAcceptanceSampling"))
  visited <- 0L
  observed <- list()
  wrapper <- function(jaspResults, options, position) {
    original(jaspResults, options, position)
    private <- jaspResults$.__enclos_env__$private
    private$complete()
    readCollection <- function() {
      result <- jsonlite::fromJSON(
        jaspTools:::getJsonResultsFromJaspResults(jaspResults), simplifyVector = FALSE)
      .bsPlanningCollectionForTest(result)
    }
    observed[[1L]] <<- readCollection()
    changes <- list(list(planningMaximumSampleSize = 1), list(planningMaximumSampleSize = 40),
                    list(planningMinimumBayesFactor = 0), list(planningMinimumBayesFactor = 30))
    for (change in changes) {
      options[names(change)] <- change
      # Exercise the real engine's dependency invalidation on the same result.
      private$changeOptions(as.character(jsonlite::toJSON(options)))
      jaspBase:::emptyRecomputed()
      original(jaspResults, options, position)
      private$complete()
      visited <<- visited + 1L
      observed[[visited + 1L]] <<- readCollection()
    }
  }
  testthat::local_mocked_bindings(.bsRunPlanningAnalysis = wrapper,
                                 .package = "jaspAcceptanceSampling")
  results <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                   options = options, view = FALSE)
  expect_identical(results$status, "complete")
  expect_equal(visited, 4L)
  expect_length(observed, 5L)
  for (collection in observed) {
    prior <- collection$planContainer_distPlotPrior
    expect_false(is.null(prior))
    expect_null(prior[["error"]])
    expect_identical(prior$status, "complete")
    expect_type(prior$data, "character")
    expect_length(prior$data, 1L)
  }
  for (key in c("planContainer_planTable", "planContainer_threeBFTable")) {
    expect_null(observed[[1L]][[key]]$error)
    expect_gt(length(observed[[1L]][[key]]$data), 0L)
    expect_match(paste(observed[[2L]][[key]]$error$errorMessage, collapse = ""),
                 "No sampling plan found", fixed = TRUE)
    expect_null(observed[[3L]][[key]]$error)
    expect_equal(observed[[3L]][[key]]$data, observed[[1L]][[key]]$data)
    expect_identical(observed[[4L]][[key]]$status, "error")
    expect_match(paste(observed[[4L]][[key]]$error$errorMessage, collapse = ""),
                 "minimum Bayes factor", fixed = TRUE)
    expect_identical(observed[[5L]][[key]]$status, "complete")
    expect_null(observed[[5L]][[key]]$error)
    expect_equal(observed[[5L]][[key]]$data, observed[[1L]][[key]]$data)
  }
})

# BayesianPriorShapeOutputs ----
# Shape selection must reach calibration, cached plans, and visible prior errors.

.bsPriorShapeOptionsForTest <- function() {
  options <- jaspTools::analysisOptions("BayesianSampling")
  options$planningPriorDistribution <- "impartial"
  options$planningAcceptableQualityLevel <- .05
  options$planningRejectableQualityLevel <- .15
  options$planningPriorImpartialShape <- "unimodal"
  options$planningPriorImpartialCustomLocation <- TRUE
  options$planningPriorImpartialLocation <- .05
  options$planningPriorPlot <- TRUE
  options$planningPlanTable <- TRUE
  options$planningThreeHypothesisBayesFactorTable <- FALSE
  options$inferencePosterior <- TRUE
  options$inferenceDecisionTable <- TRUE
  options$inferencePosteriorPlot <- TRUE
  options$inferencePosteriorPredictivePlot <- FALSE
  options
}

.bsPriorShapeCollectionForTest <- function(result, key) {
  result$results[[key]]$collection
}

test_that("Bayesian sampling - parsed impartial defaults preserve the existing location options", {
  options <- jaspTools::analysisOptions("BayesianSampling")
  expect_identical(options$planningPriorDistribution, "impartial")
  expect_identical(options$planningPriorImpartialShape, "unimodal")
  expect_false(options$planningPriorImpartialCustomLocation)
  expect_equal(options$planningPriorImpartialLocation, .05)
  expect_true("planningPriorImpartialShape" %in% jaspAcceptanceSampling:::.bsGetPlanningDependencies())
  expect_true("planningPriorImpartialShape" %in% jaspAcceptanceSampling:::.bsGetInferenceDependencies())
})

test_that("Bayesian sampling - selected prior shape and location reach planning and inference", {
  cases <- list(
    list(shape = "unimodal", rql = .15, custom = FALSE, retained = .95, location = .05),
    list(shape = "uShaped", rql = .15, custom = TRUE, retained = .95, location = .95),
    list(shape = "uShaped", rql = .9, custom = TRUE, retained = .05, location = .05),
    list(shape = "uShaped", rql = .9, custom = FALSE, retained = .95, location = .05))
  originalPlot <- get(".bsCreateDistributionPlot", asNamespace("jaspAcceptanceSampling"))
  for (case in cases) {
    options <- .bsPriorShapeOptionsForTest()
    options$planningPlanTable <- FALSE
    options$planningPriorImpartialShape <- case$shape
    options$planningRejectableQualityLevel <- case$rql
    options$planningPriorImpartialCustomLocation <- case$custom
    options$planningPriorImpartialLocation <- case$retained
    plotted <- list()
    plotWrapper <- function(container, aql, rql, alpha, beta, type, ...) {
      plotted[[type]] <<- c(alpha = alpha, beta = beta)
      originalPlot(container, aql, rql, alpha, beta, type, ...)
    }
    result <- testthat::with_mocked_bindings(
      jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE),
      .bsCreateDistributionPlot = plotWrapper, .package = "jaspAcceptanceSampling")
    expect_identical(result$status, "complete")
    expect_named(plotted, c("Prior", "Posterior"))
    params <- plotted$Prior
    expect_true(all(is.finite(params)))
    expect_true(all(params > 0))
    if (case$shape == "unimodal") expect_true(all(params > 1)) else expect_true(all(params < 1))
    expect_equal(unname((params[1L] - 1) / (sum(params) - 2)), case$location,
                 tolerance = 1e-8)
    expect_equal(pbeta(case$rql, params[1L], params[2L]), .5, tolerance = 1e-8)
    expect_equal(plotted$Posterior,
                 params + c(alpha = options$inferenceObservedDefectives, beta = options$inferenceSampleSize - options$inferenceObservedDefectives),
                 tolerance = 1e-8)
    planning <- .bsPriorShapeCollectionForTest(result, "planContainer")
    inference <- .bsPriorShapeCollectionForTest(result, "infContainer")
    expect_null(planning$planContainer_priorError)
    expect_null(inference$infContainer_priorError)
    expect_identical(planning$planContainer_distPlotPrior$status, "complete")
    expect_identical(inference$infContainer_inferenceDecisionTable$status, "complete")
    if (case$shape == "unimodal") {
      bf <- Filter(function(row) identical(row$col_1, "Bayes Factor"),
                   inference$infContainer_inferenceDecisionTable$data)[[1L]]$col_2
      expect_equal(as.numeric(bf), 188.832)
    }
  }
})

test_that("Bayesian sampling - incompatible and unidentified impartial priors show actionable errors", {
  cases <- list(
    list(shape = "unimodal", location = .95, rql = .15),
    list(shape = "uShaped", location = .05, rql = .15),
    list(shape = "unimodal", location = .5, rql = .5),
    list(shape = "uShaped", location = .5, rql = .5),
    list(shape = "unimodal", location = .15, rql = .15))
  for (case in cases) {
    options <- .bsPriorShapeOptionsForTest()
    options$planningPriorImpartialShape <- case$shape
    options$planningPriorImpartialLocation <- case$location
    options$planningRejectableQualityLevel <- case$rql
    result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                    options = options, view = FALSE)
    expect_identical(result$status, "complete")
    for (container in c("planContainer", "infContainer")) {
      collection <- .bsPriorShapeCollectionForTest(result, container)
      error <- collection[[paste0(container, "_priorError")]]
      expect_identical(error$status, "error")
      expect_match(paste(error$error$errorMessage, collapse = ""), "Custom", fixed = TRUE)
    }
    expect_null(.bsPriorShapeCollectionForTest(result, "planContainer")$planContainer_distPlotPrior)
    expect_null(.bsPriorShapeCollectionForTest(result, "infContainer")$infContainer_inferenceDecisionTable)
  }
})

test_that("Bayesian sampling - shape-only changes invalidate plans and recover cleanly", {
  originalInference <- get(".bsRunInferenceAnalysis", asNamespace("jaspAcceptanceSampling"))
  for (initial_shape in c("unimodal", "uShaped")) {
    options <- .bsPriorShapeOptionsForTest()
    options$planningPriorImpartialShape <- initial_shape
    options$planningPriorImpartialLocation <- if (initial_shape == "unimodal") .05 else .95
    other <- if (initial_shape == "unimodal") "uShaped" else "unimodal"
    observed <- list()
    cacheRemoved <- logical()
    wrapper <- function(jaspResults, options, position) {
      originalInference(jaspResults, options, position)
      private <- jaspResults$.__enclos_env__$private
      readOutput <- function() {
        private$complete()
        jsonlite::fromJSON(jaspTools:::getJsonResultsFromJaspResults(jaspResults), simplifyVector = FALSE)
      }
      observed[[1L]] <<- readOutput()
      for (i in seq_along(c(other, initial_shape))) {
        options$planningPriorImpartialShape <- c(other, initial_shape)[i]
        private$changeOptions(as.character(jsonlite::toJSON(options)))
        cacheRemoved <<- c(cacheRemoved, is.null(jaspResults[["planData"]]))
        jaspBase:::emptyRecomputed()
        # Call the real builders without re-entering this test wrapper.
        jaspAcceptanceSampling:::.bsCreateProcedure(jaspResults, options, 0)
        jaspAcceptanceSampling:::.bsRunPlanningAnalysis(jaspResults, options, 1)
        originalInference(jaspResults, options, position)
        observed[[i + 1L]] <<- readOutput()
      }
    }
    result <- testthat::with_mocked_bindings(
      jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE),
      .bsRunInferenceAnalysis = wrapper, .package = "jaspAcceptanceSampling")
    expect_identical(result$status, "complete")
    expect_length(observed, 3L)
    expect_true(all(cacheRemoved))
    for (container in c("planContainer", "infContainer")) {
      before <- .bsPriorShapeCollectionForTest(observed[[1L]], container)
      failed <- .bsPriorShapeCollectionForTest(observed[[2L]], container)
      restored <- .bsPriorShapeCollectionForTest(observed[[3L]], container)
      errorKey <- paste0(container, "_priorError")
      expect_null(before[[errorKey]])
      expect_identical(failed[[errorKey]]$status, "error")
      expect_match(paste(failed[[errorKey]]$error$errorMessage, collapse = ""), "Custom", fixed = TRUE)
      expect_null(restored[[errorKey]])
      tableKey <- if (container == "planContainer") "planContainer_planTable" else "infContainer_inferenceDecisionTable"
      expect_gt(length(before[[tableKey]]$data), 0L)
      expect_null(failed[[tableKey]])
      expect_equal(restored[[tableKey]]$data, before[[tableKey]]$data)
    }
    failedInf <- .bsPriorShapeCollectionForTest(observed[[2L]], "infContainer")
    expect_null(failedInf$infContainer_decisionSummaryText)
    expect_null(failedInf$infContainer_distPlotPosterior)
    expect_null(failedInf$infContainer_bfText)
    expect_null(.bsPriorShapeCollectionForTest(observed[[2L]], "planContainer")$planContainer_distPlotPrior)
  }
})

test_that("Bayesian sampling - other priors ignore retained impartial shape and location choices", {
  original <- get(".bsRunInferenceAnalysis", asNamespace("jaspAcceptanceSampling"))
  for (prior in c("uniform", "custom", "impartialThreeRegion")) {
    options <- .bsPriorShapeOptionsForTest()
    options$planningPriorDistribution <- prior
    options$planningPriorAlpha <- 2
    options$planningPriorBeta <- 3
    options$planningPlanTable <- FALSE
    options$planningPriorPlot <- FALSE
    options$inferencePosteriorPlot <- FALSE
    observed <- list()
    wrapper <- function(jaspResults, options, position) {
      private <- jaspResults$.__enclos_env__$private
      readCollection <- function() {
        private$complete()
        result <- jsonlite::fromJSON(jaspTools:::getJsonResultsFromJaspResults(jaspResults), simplifyVector = FALSE)
        .bsPriorShapeCollectionForTest(result, "infContainer")
      }
      original(jaspResults, options, position)
      observed[[1L]] <<- readCollection()
      # This retained minimum/RQL pair would be incompatible if impartial were selected.
      options$planningPriorImpartialShape <- "uShaped"
      options$planningPriorImpartialCustomLocation <- TRUE
      options$planningPriorImpartialLocation <- .05
      private$changeOptions(as.character(jsonlite::toJSON(options)))
      jaspBase:::emptyRecomputed()
      original(jaspResults, options, position)
      observed[[2L]] <<- readCollection()
    }
    result <- testthat::with_mocked_bindings(
      jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE),
      .bsRunInferenceAnalysis = wrapper, .package = "jaspAcceptanceSampling")
    expect_identical(result$status, "complete")
    expect_length(observed, 2L)
    for (collection in observed) {
      expect_null(collection$infContainer_priorError)
      expect_identical(collection$infContainer_inferenceDecisionTable$status, "complete")
    }
    expect_equal(observed[[2L]]$infContainer_inferenceDecisionTable$data,
                 observed[[1L]]$infContainer_inferenceDecisionTable$data)
  }
})


test_that("Bayesian sampling - a valid concentrated impartial prior reaches planning and finite-lot inference", {
  options <- .bsPriorShapeOptionsForTest()
  options$planningAcceptableQualityLevel <- 1e-6
  options$planningRejectableQualityLevel <- 2e-6
  options$planningPriorImpartialShape <- "unimodal"
  options$planningPriorImpartialCustomLocation <- FALSE
  options$planningPriorImpartialLocation <- .95
  options$planningMaximumSampleSize <- 1
  options$planningMinimumBayesFactor <- 1
  options$planningPriorPlot <- FALSE
  options$inferencePosteriorPlot <- FALSE
  options$inferencePosteriorPredictivePlot <- TRUE
  options$inferenceSampleSize <- 100
  options$inferenceObservedDefectives <- 0
  options$inferenceLotSize <- 100
  ns <- asNamespace("jaspAcceptanceSampling")
  originalPrior <- get(".bsCalculatePriorParameters", ns)
  originalTable <- get(".bsCreateInferenceDecisionTable", ns)
  capturedPriors <- list()
  capturedInference <- NULL
  testthat::local_mocked_bindings(
    .bsCalculatePriorParameters = function(...) {
      params <- originalPrior(...)
      capturedPriors[[length(capturedPriors) + 1L]] <<- params
      params
    },
    .bsCreateInferenceDecisionTable = function(container, n, d, N, aql, rql,
                                         logBayesFactor, ppd, acceptanceNumber, ...) {
      capturedInference <<- list(log_bf = logBayesFactor, ppd = ppd, c = acceptanceNumber)
      originalTable(container, n, d, N, aql, rql, logBayesFactor, ppd, acceptanceNumber, ...)
    }, .package = "jaspAcceptanceSampling")
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                  options = options, view = FALSE)
  expect_identical(result$status, "complete")
  expect_length(capturedPriors, 2L)
  expect_equal(capturedPriors[[2L]], capturedPriors[[1L]])
  alpha <- capturedPriors[[1L]]$alpha
  beta <- capturedPriors[[1L]]$beta
  expect_equal(alpha, 1.680945757, tolerance = 1e-7)
  expect_gt(beta, 10000)
  expect_lt(abs(beta - 680946.076), .1)
  expect_equal((alpha - 1) / (alpha + beta - 2), 1e-6, tolerance = 1e-10)
  # This reference integrates the density on a rescaled unit interval; it does
  # not call the production log-tail helpers or pbeta().
  integratedProbability <- function(a, b) {
    stats::integrate(function(u) stats::dbeta(options$planningRejectableQualityLevel * u, a, b) * options$planningRejectableQualityLevel,
                     lower = 0, upper = 1, rel.tol = 1e-11, abs.tol = 1e-13,
                     subdivisions = 2000L)$value
  }
  priorP <- integratedProbability(alpha, beta)
  planP <- integratedProbability(alpha, beta + 1)
  posteriorP <- integratedProbability(alpha, beta + 100)
  odds <- function(p) p / (1 - p)
  expectedPlanBf <- odds(planP) / odds(priorP)
  expectedInferenceBf <- odds(posteriorP) / odds(priorP)
  expect_equal(priorP, .5, tolerance = 1e-8)
  expect_gt(expectedPlanBf, 1)
  expect_gt(expectedInferenceBf, 1)
  planning <- .bsPriorShapeCollectionForTest(result, "planContainer")
  inference <- .bsPriorShapeCollectionForTest(result, "infContainer")
  expect_null(planning$planContainer_priorError)
  expect_null(inference$infContainer_priorError)
  expect_null(inference$infContainer_numericalError)
  plan <- planning$planContainer_planTable
  expect_identical(plan$status, "complete")
  expect_length(plan$data, 1L)
  expect_equal(plan$data[[1L]]$n, 1)
  expect_equal(plan$data[[1L]]$c, 0)
  expect_equal(plan$data[[1L]]$bf_odds, expectedPlanBf, tolerance = 1e-8)
  expect_equal(exp(capturedInference$log_bf), expectedInferenceBf, tolerance = 1e-8)
  expect_identical(capturedInference$c, 0L)
  expect_equal(unlist(capturedInference$ppd, use.names = FALSE), c(1, 0, 0), tolerance = 1e-12)
  expect_identical(inference$infContainer_inferenceDecisionTable$status, "complete")
  expect_match(inference$infContainer_decisionSummaryText$rawtext,
               "target of 1 has been reached", fixed = TRUE)
  plotKey <- inference$infContainer_ppdPlot$data
  plot <- result$state$figures[[plotKey]]$obj
  expect_equal(plot$data$d_tot, 0)
  expect_equal(plot$data$pmf, 1)
})

# BayesianStableBFOutputs ----
# Exercise stable Bayes factors through actual JASP tables and HTML output.

.bsStableBayesFactorOptionsForTest <- function() {
  options <- jaspTools::analysisOptions("BayesianSampling")
  options$planningPlanTable <- FALSE
  options$planningPriorPlot <- FALSE
  options$planningThreeHypothesisBayesFactorTable <- FALSE
  options$planningPriorDistribution <- "custom"
  options$planningPriorAlpha <- 1
  options$planningPriorBeta <- 100
  options$planningAcceptableQualityLevel <- .05
  options$planningRejectableQualityLevel <- .5
  options$planningMinimumBayesFactor <- 1.5
  options$planningMaximumSampleSize <- 1
  options$inferencePosterior <- TRUE
  options$inferenceSampleSize <- 1
  options$inferenceObservedDefectives <- 0
  options$inferenceLotSize <- 100
  options$inferenceDecisionTable <- TRUE
  options$inferencePosteriorPlot <- TRUE
  options$inferencePosteriorPredictivePlot <- FALSE
  options
}

.bsStableBayesFactorRowForTest <- function(table, label) {
  rows <- Filter(function(row) identical(row$col_1, label), table$data)
  if (length(rows) != 1L) return(NA_character_)
  rows[[1L]]$col_2
}

.bsLogFromDisplayedBayesFactorForTest <- function(value) {
  if (length(value) != 1L || is.na(value)) return(NA_real_)
  pieces <- strsplit(as.character(value), "[eE]")[[1L]]
  if (length(pieces) > 2L) return(NA_real_)
  mantissa <- suppressWarnings(as.numeric(pieces[1L]))
  exponent <- if (length(pieces) == 2L) suppressWarnings(as.numeric(pieces[2L])) else 0
  if (!is.finite(mantissa) || mantissa <= 0 || !is.finite(exponent)) return(NA_real_)
  log(mantissa) + exponent * log(10)
}

.bsHTMLLogBayesFactorForTest <- function(output) {
  text <- paste(output$rawtext, collapse = "")
  found <- regmatches(text, regexec("is approximately <b>([^<]+)</b>", text))[[1L]]
  if (length(found) != 2L) return(NA_real_)
  .bsLogFromDisplayedBayesFactorForTest(found[2L])
}

.bsStableBayesFactorSequenceForTest <- function(options, changes) {
  original <- get(".bsRunInferenceAnalysis", asNamespace("jaspAcceptanceSampling"))
  observed <- list()
  wrapper <- function(jaspResults, options, position) {
    original(jaspResults, options, position)
    private <- jaspResults$.__enclos_env__$private
    readCollection <- function() {
      private$complete()
      result <- jsonlite::fromJSON(
        jaspTools:::getJsonResultsFromJaspResults(jaspResults), simplifyVector = FALSE)
      result$results$infContainer$collection
    }
    observed[[1L]] <<- readCollection()
    for (i in seq_along(changes)) {
      options[names(changes[[i]])] <- changes[[i]]
      private$changeOptions(as.character(jsonlite::toJSON(options)))
      jaspBase:::emptyRecomputed()
      original(jaspResults, options, position)
      observed[[i + 1L]] <<- readCollection()
    }
  }
  testthat::local_mocked_bindings(.bsRunInferenceAnalysis = wrapper,
                                 .package = "jaspAcceptanceSampling")
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                  options = options, view = FALSE)
  expect_identical(result$status, "complete")
  expect_length(observed, length(changes) + 1L)
  observed
}

test_that("Bayesian sampling - extreme prior odds preserve finite evidence and acceptance numbers", {
  options <- .bsStableBayesFactorOptionsForTest()
  observed <- .bsStableBayesFactorSequenceForTest(options, list(
    list(planningPriorAlpha = 100, planningPriorBeta = 1, inferenceObservedDefectives = 1),
    list(inferenceObservedDefectives = 0)))
  # Beta(1,b) and Beta(a,1) give these limits analytically at RQL=.5.
  expectedBf <- c(2, .5, 51)
  for (i in seq_along(observed)) {
    collection <- observed[[i]]
    table <- collection$infContainer_inferenceDecisionTable
    expect_null(table[["error"]])
    expect_equal(as.numeric(.bsStableBayesFactorRowForTest(table, "Bayes Factor")), expectedBf[i])
    expect_identical(.bsStableBayesFactorRowForTest(table, "Acceptance Number (c)"), "0")
    for (key in c("infContainer_decisionSummaryText", "infContainer_bfText")) {
      text <- collection[[key]]$rawtext
      expect_equal(.bsHTMLLogBayesFactorForTest(collection[[key]]), log(expectedBf[i]), tolerance = 1e-10)
      expectedStatus <- if (i == 2L) "has not been reached" else "has been reached"
      expect_match(text, expectedStatus, fixed = TRUE)
    }
  }
})

test_that("Bayesian sampling - prior tail saturation does not remove a valid planning row", {
  options <- .bsStableBayesFactorOptionsForTest()
  options$inferencePosterior <- FALSE
  options$planningPlanTable <- TRUE
  options$planningThreeHypothesisBayesFactorTable <- TRUE
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                  options = options, view = FALSE)
  expect_identical(result$status, "complete")
  collection <- result$results$planContainer$collection
  plan <- collection$planContainer_planTable
  three <- collection$planContainer_threeBFTable
  expect_null(plan[["error"]])
  expect_null(three[["error"]])
  expect_length(plan$data, 1L)
  expect_length(three$data, 1L)
  row <- plan$data[[1L]]
  expect_equal(row$n, 1)
  expect_equal(row$c, 0)
  expect_true(is.numeric(row$bf_odds))
  expect_equal(row$bf_odds, 2, tolerance = 1e-12)
  regionLogs <- function(b) {
    la <- b * log(.95)
    lr <- b * log(.5)
    c(good = log1p(-exp(la)), middle = la + log1p(-exp(lr - la)), bad = lr)
  }
  prior <- regionLogs(100)
  post <- regionLogs(101)
  expected <- c(BF_GB = (post[1L] - post[3L]) - (prior[1L] - prior[3L]),
                BF_GM = (post[1L] - post[2L]) - (prior[1L] - prior[2L]),
                BF_MB = (post[2L] - post[3L]) - (prior[2L] - prior[3L]))
  row <- three$data[[1L]]
  for (key in c("BF_GB", "BF_GM", "BF_MB")) {
    expect_true(is.numeric(row[[key]]))
    expect_equal(log(row[[key]]), unname(expected[startsWith(names(expected), key)]),
                 tolerance = 1e-10)
  }
})

test_that("Bayesian sampling - infeasible plans report the actual maximum Bayes factor", {
  options <- .bsStableBayesFactorOptionsForTest()
  options$inferencePosterior <- FALSE
  options$planningPlanTable <- TRUE
  options$planningThreeHypothesisBayesFactorTable <- TRUE
  options$planningMinimumBayesFactor <- 3
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                  options = options, view = FALSE)
  expect_identical(result$status, "complete")
  collection <- result$results$planContainer$collection
  for (key in c("planContainer_planTable", "planContainer_threeBFTable")) {
    output <- collection[[key]]
    expect_identical(output$status, "error")
    text <- paste(output$error$errorMessage, collapse = "")
    found <- regmatches(text, regexec("maximum attainable Bayes factor is ([0-9.eE+-]+)", text))[[1L]]
    expect_length(found, 2L)
    if (length(found) == 2L)
      expect_equal(.bsLogFromDisplayedBayesFactorForTest(sub("\\.$", "", found[2L])), log(2), tolerance = 1e-10)
  }
})

test_that("Bayesian sampling - overflowing and underflowing Bayes factors remain informative", {
  options <- .bsStableBayesFactorOptionsForTest()
  options$planningPriorDistribution <- "uniform"
  options$inferenceSampleSize <- 10000
  options$inferenceLotSize <- 10000
  options$planningMinimumBayesFactor <- 30
  observed <- .bsStableBayesFactorSequenceForTest(options,
                                        list(list(inferenceObservedDefectives = 10000), list(inferenceObservedDefectives = 0)))
  # Posterior odds are 2^(n+1)-1 at d=0, and their reciprocal at d=n.
  expectedLogBf <- c(1, -1, 1) * 10001 * log(2)
  for (i in seq_along(observed)) {
    collection <- observed[[i]]
    table <- collection$infContainer_inferenceDecisionTable
    expect_null(table[["error"]])
    value <- .bsStableBayesFactorRowForTest(table, "Bayes Factor")
    expect_true(is.finite(.bsLogFromDisplayedBayesFactorForTest(value)))
    expect_lt(abs(.bsLogFromDisplayedBayesFactorForTest(value) - expectedLogBf[i]), .001)
    # The binomial-tail identity gives the largest qualifying count as 4907.
    expect_identical(.bsStableBayesFactorRowForTest(table, "Acceptance Number (c)"), "4907")
    for (key in c("infContainer_decisionSummaryText", "infContainer_bfText")) {
      output <- collection[[key]]
      expect_true(is.finite(.bsHTMLLogBayesFactorForTest(output)))
      expect_lt(abs(.bsHTMLLogBayesFactorForTest(output) - expectedLogBf[i]), .003)
      direction <- if (i == 2L) "at or above the RQL" else "below the RQL"
      expect_match(output$rawtext, paste("Strong evidence that the proportion defective is", direction), fixed = TRUE)
      expectedStatus <- if (i == 2L) "has not been reached" else "has been reached"
      expect_match(output$rawtext, expectedStatus, fixed = TRUE)
    }
  }
})

test_that("Bayesian sampling - three-region underflow neither drops plans nor prints zero Bayes factors", {
  options <- .bsStableBayesFactorOptionsForTest()
  options$inferencePosterior <- FALSE
  options$planningPriorDistribution <- "uniform"
  options$planningAcceptableQualityLevel <- 1e-6
  options$planningRejectableQualityLevel <- .9
  options$planningMaximumSampleSize <- 100
  options$planningMinimumBayesFactor <- 30
  options$planningPlanTable <- TRUE
  options$planningThreeHypothesisBayesFactorTable <- TRUE
  referenceRows <- lapply(seq_len(100), function(n) {
    d <- 0:n
    logBayesFactor <- pbeta(.9, d + 1, n - d + 1, log.p = TRUE) -
      pbeta(.9, d + 1, n - d + 1, lower.tail = FALSE, log.p = TRUE) - log(9)
    qualifying <- d[logBayesFactor >= log(30)]
    if (!length(qualifying)) return(NULL)
    data.frame(n = n, c = max(qualifying))
  })
  reference <- do.call(rbind, referenceRows)
  reference <- reference[!duplicated(reference$c), ]
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                  options = options, view = FALSE)
  expect_identical(result$status, "complete")
  collection <- result$results$planContainer$collection
  plan <- collection$planContainer_planTable
  three <- collection$planContainer_threeBFTable
  expect_null(plan[["error"]])
  expect_null(three[["error"]])
  expect_length(three$data, 82L)
  expect_length(plan$data, 82L)
  for (output in list(plan, three)) {
    expect_equal(vapply(output$data, function(row) row$n, numeric(1)), reference$n)
    expect_equal(vapply(output$data, function(row) row$c, numeric(1)), reference$c)
  }
  lg <- with(reference, pbeta(1e-6, c + 1, n - c + 1, log.p = TRUE))
  lr <- with(reference, pbeta(.9, c + 1, n - c + 1, log.p = TRUE))
  lb <- with(reference, pbeta(.9, c + 1, n - c + 1, lower.tail = FALSE, log.p = TRUE))
  lm <- lr + log1p(-exp(lg - lr))
  expectedLogs <- list(BF_GB = lg - lb - log(1e-6 / .1),
                        BF_GM = lg - lm - log(1e-6 / (.9 - 1e-6)),
                        BF_MB = lm - lb - log((.9 - 1e-6) / .1))
  for (key in names(expectedLogs)) {
    values <- lapply(three$data, function(row) row[[key]])
    actualLogs <- vapply(values, .bsLogFromDisplayedBayesFactorForTest, numeric(1))
    expect_true(all(is.finite(actualLogs)))
    scientific <- vapply(values, function(value) is.character(value) &&
      grepl("[eE]", value), logical(1))
    if (any(scientific))
      expect_lt(max(abs(actualLogs[scientific] - expectedLogs[[key]][scientific])), .001)
    if (any(!scientific)) {
      ordinary <- vapply(values[!scientific], as.numeric, numeric(1))
      # Fixed-point strings are rounded to three decimal places by design.
      expect_lt(max(abs(ordinary - exp(expectedLogs[[key]][!scientific]))), .00051)
    }
    field <- Filter(function(field) identical(field$name, key), three$schema$fields)[[1L]]
    expectedType <- if (key == "BF_MB") "number" else "string"
    expect_identical(field$type, expectedType)
    expect_true(all(vapply(values, if (key == "BF_MB") is.numeric else is.character, logical(1))))
  }
  notes <- paste(vapply(three$footnotes, function(note) note$text, character(1)), collapse = " ")
  expect_match(notes, "log probabilities", fixed = TRUE)
})


test_that("Bayesian sampling - cached pre-logarithmic plans are recomputed", {
  options <- .bsStableBayesFactorOptionsForTest()
  options$inferencePosterior <- FALSE
  options$planningPlanTable <- TRUE
  options$planningMinimumBayesFactor <- .75
  ns <- asNamespace("jaspAcceptanceSampling")
  original <- get(".bsRunPlanningAnalysis", ns)
  originalGenerator <- get(".bsGeneratePlans", ns)
  generations <- 0L
  observedGenerations <- integer()
  generator <- function(...) {
    generations <<- generations + 1L
    originalGenerator(...)
  }
  wrapper <- function(jaspResults, options, position) {
    original(jaspResults, options, position)
    observedGenerations <<- c(observedGenerations, generations)
    jaspBase:::emptyRecomputed()
    original(jaspResults, options, position)
    observedGenerations <<- c(observedGenerations, generations)
    # This is the actual old clipped-BF result for these inputs: c=1, BF=1.
    # Saved states from that implementation have no log-BF error tolerance.
    jaspResults[["planData"]]$object <- data.frame(n = 1L, c = 1L, bf = 1, log_bf = 0)
    jaspBase:::emptyRecomputed()
    original(jaspResults, options, position)
    observedGenerations <<- c(observedGenerations, generations)
  }
  testthat::local_mocked_bindings(.bsRunPlanningAnalysis = wrapper,
                                 .bsGeneratePlans = generator,
                                 .package = "jaspAcceptanceSampling")
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                  options = options, view = FALSE)
  expect_identical(result$status, "complete")
  expect_equal(generations, 2L)
  expect_equal(observedGenerations, c(1L, 1L, 2L))
  table <- result$results$planContainer$collection$planContainer_planTable
  expect_null(table[["error"]])
  expect_length(table$data, 1L)
  expect_equal(table$data[[1L]]$n, 1)
  expect_equal(table$data[[1L]]$c, 0)
  expect_equal(table$data[[1L]]$bf_odds, 2, tolerance = 1e-12)
})


test_that("Bayesian sampling - tiny representable and subnormal Bayes factors use suitable columns", {
  for (maximumSampleSize in c(30L, 70L)) {
    options <- .bsStableBayesFactorOptionsForTest()
    options$inferencePosterior <- FALSE
    options$planningPriorDistribution <- "uniform"
    options$planningAcceptableQualityLevel <- 1e-6
    options$planningRejectableQualityLevel <- .9
    options$planningMaximumSampleSize <- maximumSampleSize
    options$planningMinimumBayesFactor <- 30
    options$planningThreeHypothesisBayesFactorTable <- TRUE
    result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                    options = options, view = FALSE)
    expect_identical(result$status, "complete")
    table <- result$results$planContainer$collection$planContainer_threeBFTable
    expect_null(table[["error"]])
    final <- tail(table$data, 1L)[[1L]]
    # Beta-binomial identity: the largest qualifying count is one below this quantile.
    expectedC <- stats::qbinom(1/271, maximumSampleSize + 1, .9) - 1
    candidates <- seq.int(max(1, expectedC), maximumSampleSize)
    binary <- pbeta(.9, expectedC + 1, candidates - expectedC + 1, log.p = TRUE) -
      pbeta(.9, expectedC + 1, candidates - expectedC + 1, lower.tail = FALSE, log.p = TRUE) - log(9)
    expectedN <- min(candidates[binary >= log(30)])
    expectedLog <- pbeta(1e-6, expectedC + 1, expectedN - expectedC + 1, log.p = TRUE) -
      pbeta(.9, expectedC + 1, expectedN - expectedC + 1, lower.tail = FALSE, log.p = TRUE) -
      log(1e-6 / .1)
    expect_equal(final$n, expectedN)
    expect_equal(final$c, expectedC)
    field <- Filter(function(field) identical(field$name, "BF_GB"), table$schema$fields)[[1L]]
    if (maximumSampleSize == 30L) {
      expect_identical(field$type, "number")
      expect_identical(field$format, "sf:3")
      expect_true(is.numeric(final$BF_GB))
      expect_gt(final$BF_GB, .Machine$double.xmin)
      expect_equal(log(final$BF_GB), expectedLog, tolerance = 1e-10)
    } else {
      # This nonzero subnormal BF has reduced numerical precision as a double.
      expect_gt(exp(expectedLog), 0)
      expect_lt(exp(expectedLog), .Machine$double.xmin)
      expect_identical(field$type, "string")
      expect_type(final$BF_GB, "character")
      expect_lt(abs(.bsLogFromDisplayedBayesFactorForTest(final$BF_GB) - expectedLog), .001)
    }
  }
})


test_that("Bayesian sampling - numerical planning failures remain explicit and preserve the prior", {
  options <- .bsStableBayesFactorOptionsForTest()
  options$inferencePosterior <- FALSE
  options$planningPlanTable <- TRUE
  options$planningThreeHypothesisBayesFactorTable <- TRUE
  options$planningPriorPlot <- TRUE
  originalBinary <- get(".bsComputeLogBayesFactor", asNamespace("jaspAcceptanceSampling"))
  originalThree <- get(".bsComputeThreeHypothesisLogBayesFactor", asNamespace("jaspAcceptanceSampling"))
  failure <- function(...) jaspAcceptanceSampling:::.bsRaiseNumericalError()
  for (failed in c("binary", "three")) {
    result <- testthat::with_mocked_bindings(
      jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE),
      .bsComputeLogBayesFactor = if (failed == "binary") failure else originalBinary,
      .bsComputeThreeHypothesisLogBayesFactor = if (failed == "three") failure else originalThree,
      .package = "jaspAcceptanceSampling")
    expect_identical(result$status, "complete")
    collection <- result$results$planContainer$collection
    prior <- collection$planContainer_distPlotPrior
    expect_identical(prior$status, "complete")
    expect_null(prior[["error"]])
    expect_true(prior$data %in% names(result$state$figures))
    for (key in c("planContainer_planTable", "planContainer_threeBFTable")) {
      output <- collection[[key]]
      expect_identical(output$status, "error")
      message <- paste(output$error$errorMessage, collapse = "")
      expect_match(message, "Bayes factor could not be calculated reliably", fixed = TRUE)
      expect_false(grepl("No sampling plan|maximum attainable", message))
      expect_length(output$data, 0L)
    }
  }
})

test_that("Bayesian sampling - numerical inference errors are visible and recover without stale output", {
  options <- .bsStableBayesFactorOptionsForTest()
  options$inferenceObservedDefectives <- 1
  ns <- asNamespace("jaspAcceptanceSampling")
  original <- get(".bsRunInferenceAnalysis", ns)
  originalBinary <- get(".bsComputeLogBayesFactor", ns)
  failNow <- TRUE
  observed <- list()
  binary <- function(...) {
    if (failNow) jaspAcceptanceSampling:::.bsRaiseNumericalError()
    originalBinary(...)
  }
  wrapper <- function(jaspResults, options, position) {
    private <- jaspResults$.__enclos_env__$private
    readCollection <- function() {
      private$complete()
      result <- jsonlite::fromJSON(
        jaspTools:::getJsonResultsFromJaspResults(jaspResults), simplifyVector = FALSE)
      result$results$infContainer$collection
    }
    original(jaspResults, options, position)
    observed[[1L]] <<- readCollection()
    for (i in seq_along(c(FALSE, TRUE, FALSE))) {
      failNow <<- c(FALSE, TRUE, FALSE)[i]
      options$inferenceObservedDefectives <- if (failNow) 1 else 0
      private$changeOptions(as.character(jsonlite::toJSON(options)))
      jaspBase:::emptyRecomputed()
      original(jaspResults, options, position)
      observed[[i + 1L]] <<- readCollection()
    }
  }
  testthat::local_mocked_bindings(.bsRunInferenceAnalysis = wrapper, .bsComputeLogBayesFactor = binary,
                                 .package = "jaspAcceptanceSampling")
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL,
                                  options = options, view = FALSE)
  expect_identical(result$status, "complete")
  expect_length(observed, 4L)
  for (i in c(1L, 3L)) {
    collection <- observed[[i]]
    error <- collection$infContainer_numericalError
    expect_identical(error$status, "error")
    expect_match(paste(error$error$errorMessage, collapse = ""),
                 "Bayes factor could not be calculated reliably", fixed = TRUE)
    for (key in c("inferenceDecisionTable", "decisionSummaryText", "distPlotPosterior", "bfText", "ppdPlot"))
      expect_null(collection[[paste0("infContainer_", key)]])
  }
  for (i in c(2L, 4L)) {
    collection <- observed[[i]]
    expect_null(collection$infContainer_numericalError)
    table <- collection$infContainer_inferenceDecisionTable
    expect_identical(table$status, "complete")
    expect_null(table[["error"]])
    expect_equal(as.numeric(.bsStableBayesFactorRowForTest(table, "Bayes Factor")), 2)
    expect_identical(.bsStableBayesFactorRowForTest(table, "Acceptance Number (c)"), "0")
    expect_match(collection$infContainer_decisionSummaryText$rawtext,
                 "has been reached", fixed = TRUE)
  }
})

# BayesianThreeRegionOutputs ----
# Equal-thirds calibration must survive the full planning/inference output path.

.bsThreeOptionsForTest <- function() {
  options <- jaspTools::analysisOptions("BayesianSampling")
  options$planningPriorDistribution <- "impartialThreeRegion"
  options$planningAcceptableQualityLevel <- .05
  options$planningRejectableQualityLevel <- .15
  options$planningPriorThreeRegionShapeConstraint <- "nonUShaped"
  options$planningMaximumSampleSize <- 1
  options$planningMinimumBayesFactor <- 1
  options$planningPlanTable <- TRUE
  options$planningThreeHypothesisBayesFactorTable <- TRUE
  options$planningPriorPlot <- TRUE
  options$inferencePosterior <- TRUE
  options$inferenceDecisionTable <- TRUE
  options$inferencePosteriorPlot <- FALSE
  options$inferencePosteriorPredictivePlot <- FALSE
  options
}

.bsThreeCollectionForTest <- function(result, key) result$results[[key]]$collection

.bsThreeQuadratureForTest <- function(alpha, beta, aql, rql) {
  limits <- c(0, aql, rql, 1)
  vapply(seq_len(3L), function(i) {
    width <- limits[i + 1L] - limits[i]
    stats::integrate(function(u) dbeta(limits[i] + width * u, alpha, beta) * width,
                     lower = 0, upper = 1, subdivisions = 2000L,
                     rel.tol = 1e-9, abs.tol = 1e-11)$value
  }, numeric(1))
}

test_that("Bayesian sampling - equal-thirds constraints are optional by default", {
  options <- jaspTools::analysisOptions("BayesianSampling")
  expect_identical(options$planningPriorThreeRegionShapeConstraint, "none")
  expect_identical(options$planningPriorDistribution, "impartial")
  expect_identical(options$planningPriorImpartialShape, "unimodal")
  expect_true("planningPriorThreeRegionShapeConstraint" %in% jaspAcceptanceSampling:::.bsGetPlanningDependencies())
  expect_true("planningPriorThreeRegionShapeConstraint" %in% jaspAcceptanceSampling:::.bsGetInferenceDependencies())
})

test_that("Bayesian sampling - feasible equal-thirds priors reach both analysis stages", {
  # QML accepts six decimals. Exact 1/3 and 2/3 (the uniform boundary)
  # are covered by test-BayesianThreeRegionPrior.R; this reachable pair is unimodal.
  cases <- list(
    list(aql = .05, rql = .15, constraints = c("none", "nonUShaped")),
    list(aql = .05, rql = .055, constraints = c("none", "nonUShaped", "bothAtLeastOne")),
    list(aql = .1, rql = .9, constraints = "none"),
    list(aql = .333334, rql = .666666, constraints = c("none", "nonUShaped", "bothAtLeastOne")))
  originalPrior <- get(".bsCalculatePriorParameters", asNamespace("jaspAcceptanceSampling"))
  for (case in cases) {
    calibrated <- list()
    for (constraint in case$constraints) {
      options <- .bsThreeOptionsForTest()
      options$planningAcceptableQualityLevel <- case$aql
      options$planningRejectableQualityLevel <- case$rql
      options$planningPriorThreeRegionShapeConstraint <- constraint
      captured <- list()
      priorWrapper <- function(...) {
        params <- originalPrior(...)
        captured[[length(captured) + 1L]] <<- params
        params
      }
      result <- testthat::with_mocked_bindings(
        jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE),
        .bsCalculatePriorParameters = priorWrapper, .package = "jaspAcceptanceSampling")
      expect_identical(result$status, "complete")
      expect_length(captured, 2L)
      expect_equal(captured[[2L]], captured[[1L]])
      params <- unlist(captured[[1L]])
      calibrated[[constraint]] <- params
      expect_true(all(is.finite(params) & params > 0))
      expect_equal(.bsThreeQuadratureForTest(params[1L], params[2L], case$aql, case$rql),
                   rep(1/3, 3L), tolerance = 1e-8)
      if (constraint == "bothAtLeastOne") {
        expect_true(all(params >= 1))
      } else if (constraint == "nonUShaped") {
        expect_true(any(params >= 1))
      }
      planning <- .bsThreeCollectionForTest(result, "planContainer")
      inference <- .bsThreeCollectionForTest(result, "infContainer")
      expect_null(planning$planContainer_priorError)
      expect_null(inference$infContainer_priorError)
      expect_identical(planning$planContainer_planTable$status, "complete")
      expect_identical(planning$planContainer_threeBFTable$status, "complete")
      expect_identical(planning$planContainer_distPlotPrior$status, "complete")
      expect_identical(inference$infContainer_inferenceDecisionTable$status, "complete")
      row <- planning$planContainer_threeBFTable$data[[1L]]
      expect_equal(c(row$prior_good, row$prior_middle, row$prior_bad), rep(1/3, 3L), tolerance = 1e-8)
    }
    for (params in calibrated) expect_equal(params, calibrated[[1L]], tolerance = 1e-8)
  }
})

test_that("Bayesian sampling - incompatible equal-thirds shape constraints show prior errors", {
  cases <- list(
    list(aql = .05, rql = .15, constraint = "bothAtLeastOne"),
    list(aql = .1, rql = .9, constraint = "nonUShaped"),
    list(aql = .1, rql = .9, constraint = "bothAtLeastOne"))
  for (case in cases) {
    options <- .bsThreeOptionsForTest()
    options$planningAcceptableQualityLevel <- case$aql
    options$planningRejectableQualityLevel <- case$rql
    options$planningPriorThreeRegionShapeConstraint <- case$constraint
    result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE)
    expect_identical(result$status, "complete")
    for (container in c("planContainer", "infContainer")) {
      collection <- .bsThreeCollectionForTest(result, container)
      error <- collection[[paste0(container, "_priorError")]]
      expect_identical(error$status, "error")
      expect_match(paste(error$error$errorMessage, collapse = ""), "constraint", ignore.case = TRUE)
    }
    planning <- .bsThreeCollectionForTest(result, "planContainer")
    inference <- .bsThreeCollectionForTest(result, "infContainer")
    expect_null(planning$planContainer_planTable)
    expect_null(planning$planContainer_threeBFTable)
    expect_null(planning$planContainer_distPlotPrior)
    expect_null(inference$infContainer_inferenceDecisionTable)
    expect_null(inference$infContainer_decisionSummaryText)
  }
})

test_that("Bayesian sampling - changing equal-thirds constraints clears stale outputs and recovers", {
  originalInference <- get(".bsRunInferenceAnalysis", asNamespace("jaspAcceptanceSampling"))
  for (case in list(list(aql = .05, rql = .15, valid = "nonUShaped", invalid = "bothAtLeastOne"),
                    list(aql = .1, rql = .9, valid = "none", invalid = "nonUShaped"))) {
    options <- .bsThreeOptionsForTest()
    options$planningAcceptableQualityLevel <- case$aql
    options$planningRejectableQualityLevel <- case$rql
    options$planningPriorThreeRegionShapeConstraint <- case$valid
    options$inferencePosteriorPlot <- TRUE
    observed <- list()
    cacheRemoved <- logical()
    wrapper <- function(jaspResults, options, position) {
      private <- jaspResults$.__enclos_env__$private
      readOutput <- function() {
        private$complete()
        jsonlite::fromJSON(jaspTools:::getJsonResultsFromJaspResults(jaspResults), simplifyVector = FALSE)
      }
      originalInference(jaspResults, options, position)
      observed[[1L]] <<- readOutput()
      for (i in seq_along(c(case$invalid, case$valid))) {
        options$planningPriorThreeRegionShapeConstraint <- c(case$invalid, case$valid)[i]
        private$changeOptions(as.character(jsonlite::toJSON(options)))
        cacheRemoved <<- c(cacheRemoved, is.null(jaspResults[["planData"]]))
        jaspBase:::emptyRecomputed()
        jaspAcceptanceSampling:::.bsRunPlanningAnalysis(jaspResults, options, 1)
        originalInference(jaspResults, options, position)
        observed[[i + 1L]] <<- readOutput()
      }
    }
    result <- testthat::with_mocked_bindings(
      jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE),
      .bsRunInferenceAnalysis = wrapper, .package = "jaspAcceptanceSampling")
    expect_identical(result$status, "complete")
    expect_length(observed, 3L)
    expect_true(all(cacheRemoved))
    for (container in c("planContainer", "infContainer")) {
      before <- .bsThreeCollectionForTest(observed[[1L]], container)
      failed <- .bsThreeCollectionForTest(observed[[2L]], container)
      restored <- .bsThreeCollectionForTest(observed[[3L]], container)
      errorKey <- paste0(container, "_priorError")
      expect_null(before[[errorKey]])
      expect_identical(failed[[errorKey]]$status, "error")
      expect_null(restored[[errorKey]])
      keys <- if (container == "planContainer") c("planContainer_planTable", "planContainer_threeBFTable") else
        "infContainer_inferenceDecisionTable"
      for (key in keys) {
        expect_gt(length(before[[key]]$data), 0L)
        expect_null(failed[[key]])
        expect_equal(restored[[key]]$data, before[[key]]$data)
      }
    }
    expect_null(.bsThreeCollectionForTest(observed[[2L]], "planContainer")$planContainer_distPlotPrior)
    failed <- .bsThreeCollectionForTest(observed[[2L]], "infContainer")
    expect_null(failed$infContainer_decisionSummaryText)
    expect_null(failed$infContainer_distPlotPosterior)
    expect_null(failed$infContainer_bfText)
  }
})

test_that("Bayesian sampling - old approximate equal-thirds plans are recalibrated", {
  options <- .bsThreeOptionsForTest()
  options$planningAcceptableQualityLevel <- .05
  options$planningRejectableQualityLevel <- .055
  options$planningPriorThreeRegionShapeConstraint <- "none"
  options$planningMaximumSampleSize <- 40
  options$inferencePosterior <- FALSE
  options$planningPriorPlot <- FALSE
  ns <- asNamespace("jaspAcceptanceSampling")
  original <- get(".bsRunPlanningAnalysis", ns)
  originalGenerator <- get(".bsGeneratePlans", ns)
  # Former penalized optimizer result; its masses were about .378/.244/.379.
  oldParams <- c(alpha = 40.482709790714104, beta = 725.36953613152332)
  legacy <- originalGenerator(.05, .055, 40, 1, oldParams[[1L]], oldParams[[2L]], threeHypothesisComparison = TRUE)
  expect_identical(attr(legacy, "priorParameters"), oldParams)
  generations <- 0L
  observedGenerations <- integer()
  observed <- list()
  generator <- function(...) {
    generations <<- generations + 1L
    originalGenerator(...)
  }
  wrapper <- function(jaspResults, options, position) {
    private <- jaspResults$.__enclos_env__$private
    readTable <- function() {
      private$complete()
      result <- jsonlite::fromJSON(jaspTools:::getJsonResultsFromJaspResults(jaspResults), simplifyVector = FALSE)
      .bsThreeCollectionForTest(result, "planContainer")$planContainer_threeBFTable
    }
    original(jaspResults, options, position)
    observed[[1L]] <<- readTable()
    observedGenerations <<- c(observedGenerations, generations)
    jaspBase:::emptyRecomputed()
    original(jaspResults, options, position)
    observedGenerations <<- c(observedGenerations, generations)
    jaspResults[["planData"]]$object <- legacy
    jaspBase:::emptyRecomputed()
    original(jaspResults, options, position)
    observedGenerations <<- c(observedGenerations, generations)
    observed[[2L]] <<- readTable()
  }
  result <- testthat::with_mocked_bindings(
    jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE),
    .bsRunPlanningAnalysis = wrapper, .bsGeneratePlans = generator, .package = "jaspAcceptanceSampling")
  expect_identical(result$status, "complete")
  expect_equal(observedGenerations, c(1L, 1L, 2L))
  expect_equal(observed[[2L]]$data, observed[[1L]]$data)
  row <- observed[[2L]]$data[[1L]]
  expect_equal(c(row$prior_good, row$prior_middle, row$prior_bad), rep(1/3, 3L), tolerance = 1e-8)
  expect_gt(max(abs(.bsThreeQuadratureForTest(oldParams[1L], oldParams[2L], .05, .055) - 1/3)), .05)
})

test_that("Bayesian sampling - exact-thirds planning and inference agree with density quadrature", {
  options <- .bsThreeOptionsForTest()
  options$planningMaximumSampleSize <- 40
  options$planningMinimumBayesFactor <- 30
  options$planningPriorPlot <- FALSE
  ns <- asNamespace("jaspAcceptanceSampling")
  originalPrior <- get(".bsCalculatePriorParameters", ns)
  originalTable <- get(".bsCreateInferenceDecisionTable", ns)
  params <- NULL
  inferenceValues <- NULL
  testthat::local_mocked_bindings(
    .bsCalculatePriorParameters = function(...) {
      result <- originalPrior(...)
      params <<- c(alpha = result$alpha, beta = result$beta)
      result
    },
    .bsCreateInferenceDecisionTable = function(container, n, d, N, aql, rql, logBayesFactor, ppd, acceptanceNumber, ...) {
      inferenceValues <<- list(log_bf = logBayesFactor, ppd = ppd, c = acceptanceNumber)
      originalTable(container, n, d, N, aql, rql, logBayesFactor, ppd, acceptanceNumber, ...)
    }, .package = "jaspAcceptanceSampling")
  result <- jaspTools::runAnalysis("BayesianSampling", dataset = NULL, options = options, view = FALSE)
  expect_identical(result$status, "complete")
  prior <- .bsThreeQuadratureForTest(params[1L], params[2L], .05, .15)
  expect_equal(prior, rep(1/3, 3L), tolerance = 1e-8)
  regions <- function(n, d) .bsThreeQuadratureForTest(params[1L] + d, params[2L] + n - d, .05, .15)
  binaryBf <- function(n, d) {
    post <- regions(n, d)
    ((post[1L] + post[2L]) / post[3L]) / ((prior[1L] + prior[2L]) / prior[3L])
  }
  planning <- .bsThreeCollectionForTest(result, "planContainer")
  plan <- planning$planContainer_planTable
  three <- planning$planContainer_threeBFTable
  expect_identical(plan$status, "complete")
  expect_identical(three$status, "complete")
  finalBf <- vapply(0:40, function(d) binaryBf(40, d), numeric(1))
  maxC <- max((0:40)[finalBf >= 30])
  expect_equal(vapply(plan$data, function(row) row$c, numeric(1)), 0:maxC)
  expect_equal(vapply(three$data, function(row) row$n, numeric(1)),
               vapply(plan$data, function(row) row$n, numeric(1)))
  for (i in seq_along(plan$data)) {
    row <- plan$data[[i]]
    post <- regions(row$n, row$c)
    expect_equal(row$bf_odds, binaryBf(row$n, row$c), tolerance = 1e-8)
    expect_gte(binaryBf(row$n, row$c), 30)
    expect_lt(binaryBf(row$n - 1, row$c), 30)
    expect_lt(binaryBf(row$n, row$c + 1), 30)
    expectedPairwise <- c((post[1L] / post[3L]) / (prior[1L] / prior[3L]),
                           (post[1L] / post[2L]) / (prior[1L] / prior[2L]),
                           (post[2L] / post[3L]) / (prior[2L] / prior[3L]))
    threeRow <- three$data[[i]]
    expect_equal(c(threeRow$BF_GB, threeRow$BF_GM, threeRow$BF_MB), expectedPairwise, tolerance = 1e-8)
    expect_equal(c(threeRow$post_good, threeRow$post_middle, threeRow$post_bad), post, tolerance = 1e-8)
  }
  expect_equal(exp(inferenceValues$log_bf), binaryBf(30, 0), tolerance = 1e-8)
  expectedC <- max((0:30)[vapply(0:30, function(d) binaryBf(30, d), numeric(1)) >= 30])
  expect_equal(inferenceValues$c, expectedC)
  # Independent mixture integration for the remaining 70 items in this lot.
  remainingProbability <- function(region) {
    stats::integrate(function(theta) {
      probability <- switch(region,
        good = pbinom(5, 70, theta),
        middle = pbinom(15, 70, theta) - pbinom(5, 70, theta),
        bad = pbinom(15, 70, theta, lower.tail = FALSE))
      probability * dbeta(theta, params[1L], params[2L] + 30)
    }, 0, 1, subdivisions = 2000L, rel.tol = 1e-9, abs.tol = 1e-11)$value
  }
  expect_equal(unlist(inferenceValues$ppd, use.names = FALSE),
               unname(vapply(c("good", "middle", "bad"), remainingProbability, numeric(1))),
               tolerance = 1e-8)
})
