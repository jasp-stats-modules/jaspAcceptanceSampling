# SSMBetaDensity ----
.ssmBetaPlotData <- function() {
  data.frame(
    count = c(1, 0, 2, 1, 0, 3, 1, 2), n = rep(20, 8), s = rep(100, 8),
    lot = 1:8,
    x1 = c(-2, -1, 0, 1, 2, 0, -1, 1),
    x2 = c(1, 0, -1, 2, -2, 1, 0, -1),
    x3 = c(0, 1, 0, -1, 0, 2, -2, 1))
}

.ssmBetaPlotFixture <- function() {
  fixture <- new.env(parent = emptyenv())
  fixture$generations <- 0L
  fixture$labels <- c(x1 = "Positive", x2 = "Negative", x3 = "Crossing zero")
  # Deterministic, smooth draws with observations beyond each old 99% boundary.
  z <- stats::qnorm(stats::ppoints(4000))
  fixture$draws <- cbind(x1 = .5 + .07 * z, x2 = -.5 + .07 * z, x3 = .07 * z)
  ns <- asNamespace("jaspAcceptanceSampling")
  fixture$fit <- function(jaspResults, dataset, options) {
    error <- get(".asSSM_validateInputs", ns)(dataset, options)
    if (!is.null(error)) {
      get(".asSSM_setAnalysisError", ns)(jaspResults, error)
      return()
    }
    if (is.null(jaspResults[["fit"]])) {
      state <- jaspBase::createJaspState()
      state$dependOn(get(".asSSM_getFitDependencies", ns)())
      jaspResults[["fit"]] <- state
    }
    if (!is.null(jaspResults[["fit"]]$object)) return()
    fixture$generations <- fixture$generations + 1L
    design <- get(".asSSM_createPredictorDesign", ns)(dataset, options)
    fixtureNames <- jaspSyntax::decodeColumnNames(design$names)
    design$labels <- unname(fixture$labels[fixtureNames])
    beta <- fixture$draws[, fixtureNames, drop = FALSE]
    if (length(design$names) == 1L) beta <- as.numeric(beta)
    y <- tail(dataset[[options$defectCount]], 1L)
    jaspResults[["fit"]]$object <- list(
      samples = list(y_pred = y + c(0, 1, 1, 2, 2, 3), beta_predictor = beta),
      predictor_design = design)
  }
  fixture
}

.ssmBetaPlotOptions <- function(predictors) {
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- list(defectCount = "count", sampleSize = "n", lotSize = "s",
                      lotNumber = "lot", covariates = predictors)
  options[names(assignments)] <- assignments
  for (name in c("plotStateTimeSeries", "plotPosteriorPredictive", "plotLatestDefectRate",
                 "mcmcDiagnosticOverviewTable", "mcmcDiagnosticReport"))
    options[[name]] <- FALSE
  options$plotPredictorCoefficient <- TRUE
  options
}

test_that("coefficient curves retain their tails when axes are extended", {
  fixture <- .ssmBetaPlotFixture()
  # Replace fitting only; the normal runner creates and serializes the real plot.
  testthat::local_mocked_bindings(
    .asSSM_fitModel = fixture$fit,
    .asSSM_reportDiagnostics = function(...) invisible(NULL),
    .asSSM_getStanModel = function(...) stop("The density fixture must not load Stan."),
    .package = "jaspAcceptanceSampling")
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  utils::write.csv(.ssmBetaPlotData(), csv, row.names = FALSE)

  # Cover legacy scalar draws and several predictors in a non-default order.
  for (predictors in list("x1", c("x3", "x1", "x2"))) {
    result <- jaspTools::runAnalysis("BayesianSSMforAS", csv,
      .ssmBetaPlotOptions(predictors), view = FALSE)
    expect_identical(result$status, "complete")
    expect_null(result$results$betaPlot[["error"]])
    plot <- result$state$figures[[result$results$betaPlot$data]]$obj
    expect_s3_class(plot, "ggplot")
    expect_identical(levels(plot$data$covariate), unname(fixture$labels[predictors]))

    built <- ggplot2::ggplot_build(plot)
    expect_equal(nrow(built$layout$layout), length(predictors))
    for (predictor in predictors) {
      curve <- plot$data[plot$data$covariate == fixture$labels[[predictor]], ]
      draws <- fixture$draws[, predictor]
      oldBounds <- stats::quantile(draws, c(.005, .995))
      expect_lt(min(curve$x), oldBounds[[1L]])
      expect_gt(max(curve$x), oldBounds[[2L]])
      expect_lt(min(curve$x), min(draws))
      expect_gt(max(curve$x), max(draws))
      expect_true(all(is.finite(curve$density) & curve$density >= 0))
      # The filled curve should approach its baseline, not end at substantial height.
      expect_lt(curve$density[1L] / max(curve$density), .001)
      expect_lt(tail(curve$density, 1L) / max(curve$density), .001)
    }
    for (panel in built$layout$panel_params) {
      expect_lte(panel$x.range[1L], 0)
      expect_gte(panel$x.range[2L], 0)
    }

    # An expanded display axis must leave the existing full curve unchanged.
    expanded <- ggplot2::ggplot_build(
      plot + ggplot2::scale_x_continuous(limits = c(-1, 1)))
    expect_equal(expanded$data[[2L]][c("x", "y", "PANEL")],
                 built$data[[2L]][c("x", "y", "PANEL")])
    expect_false(grepl("99%", paste(plot$labels$caption, collapse = " "), fixed = TRUE))
  }
  expect_equal(fixture$generations, 2L)
})

# SSMCountLimits ----
test_that("decimal quality limits retain mathematically integer count boundaries", {
  limit <- getFromNamespace(".asSSM_computeCountLimit", "jaspAcceptanceSampling")
  # Independent integer arithmetic identifies exact boundaries for decimal inputs.
  sizes <- seq_len(2000L)
  actual <- expected <- numeric()
  for (numerator in seq_len(999L)) {
    selected <- sizes[(numerator * sizes) %% 1000L == 0L]
    actual <- c(actual, vapply(selected, function(n) limit(numerator / 1000, n), numeric(1)))
    expected <- c(expected, numerator * selected / 1000)
  }
  expect_length(actual, 15000L)
  expect_identical(actual, expected)
  expect_identical(limit(.29, 100), 29)
  expect_identical(limit(.07, 100), 7)

  # Decimal inputs also occur with large allowed lots, not just small examples.
  large <- 2147483600
  expect_identical(vapply(1:99, function(k) limit(k / 100, large), numeric(1)),
                   (1:99) * (large / 100))
  largest <- .Machine$integer.max - 1L
  expect_equal(limit(.5, largest), largest / 2)
  expect_equal(limit(1, largest), largest)
})

test_that("fractional and genuinely nearby quality limits are not rounded", {
  limit <- getFromNamespace(".asSSM_computeCountLimit", "jaspAcceptanceSampling")
  for (pair in list(c(.025, 30), c(.15, 7), c(1e-300, 100), c(.Machine$double.xmin, 1)))
    expect_identical(limit(pair[1L], pair[2L]), pair[1L] * pair[2L])
  for (pair in list(c(29, 100), c(7, 100), c(622770244, 2147483600))) {
    for (offset in c(-1e-5, 1e-5)) {
      proportion <- (pair[1L] + offset) / pair[2L]
      actual <- limit(proportion, pair[2L])
      expect_identical(actual, proportion * pair[2L])
      expect_true(if (offset < 0) actual < pair[1L] else actual > pair[1L])
    }
  }
  expect_identical(limit(0, 100), 0)
  expect_identical(limit(.29, 0), 0)
})

test_that("table decisions and plot limits share strict decimal count boundaries", {
  ns <- asNamespace("jaspAcceptanceSampling")
  fixture <- new.env(parent = emptyenv())
  fitFixture <- function(jaspResults, dataset, options) {
    error <- get(".asSSM_validateInputs", ns)(dataset, options)
    if (!is.null(error)) {
      get(".asSSM_setAnalysisError", ns)(jaspResults, error)
      return()
    }
    state <- jaspBase::createJaspState()
    state$dependOn(get(".asSSM_getFitDependencies", ns)())
    jaspResults[["fit"]] <- state
    state$object <- list(samples = list(y_pred = fixture$draws))
  }
  testthat::local_mocked_bindings(
    .asSSM_fitModel = fitFixture,
    .asSSM_reportDiagnostics = function(...) invisible(NULL),
    .asSSM_getStanModel = function(...) stop("Count-limit fixtures must not load Stan."),
    .package = "jaspAcceptanceSampling")
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- list(defectCount = "y", sampleSize = "n", lotSize = "s",
                      lotNumber = "lot", covariates = character())
  # Specify Scale for the numeric fixture columns.
  options[names(assignments)] <- lapply(assignments, function(columns)
    if (length(columns)) list(value = columns, types = as.list(rep("scale", length(columns)))) else columns)
  for (name in c("plotStateTimeSeries", "plotLatestDefectRate", "plotPredictorCoefficient",
                 "mcmcDiagnosticOverviewTable", "mcmcDiagnosticReport"))
    options[[name]] <- FALSE
  options$plotPosteriorPredictive <- TRUE
  options$settingsAcceptanceThreshold <- .10
  options$settingsRejectionThreshold <- .05
  cases <- list(
    list(s = 100, n = 100, y = 29, draws = rep(29, 4), aql = .05, rql = .29,
         limits = c(5, 29), below = 0, above = 0, decision = "Accept"),
    list(s = 100, n = 100, y = 7, draws = rep(7, 4), aql = .07, rql = .10,
         limits = c(7, 10), below = 0, above = 0, decision = "Accept"),
    # Use neighboring limits accepted by the QML controls.
    list(s = 100, n = 100, y = 29, draws = rep(29, 4), aql = .05, rql = .289,
         limits = c(5, (.289) * 100), below = 0, above = 1, decision = "Reject"),
    list(s = 100, n = 100, y = 29, draws = rep(29, 4), aql = .05, rql = .291,
         limits = c(5, (.291) * 100), below = 0, above = 0, decision = "Accept"),
    list(s = 100, n = 100, y = 7, draws = rep(7, 4), aql = .069, rql = .10,
         limits = c((.069) * 100, 10), below = 0, above = 0, decision = "Accept"),
    list(s = 100, n = 100, y = 7, draws = rep(7, 4), aql = .071, rql = .10,
         limits = c((.071) * 100, 10), below = 1, above = 0, decision = "Accept"),
    # Exact probability ties must survive aggregation over many supported counts.
    list(s = 1000, n = 0, y = 0, draws = c(rep(80, 900), 101:200), aql = .05, rql = .10,
         limits = c(50, 100), below = 0, above = .10, decision = "Continue"),
    list(s = 1000, n = 0, y = 0, draws = c(1, rep(2, 9), rep(200, 70), rep(900, 20)),
         aql = .05, rql = .80, reject = .10,
         limits = c(50, 800), below = .10, above = .20, decision = "Continue"),
    list(s = 30, n = 0, y = 0, draws = 0:3, aql = .025, rql = .05,
         limits = c(.75, 1.5), below = .25, above = .5, decision = "Continue"),
    list(s = 0, n = 0, y = 0, draws = rep(0, 4), aql = .025, rql = .10,
         limits = c(0, 0), below = 0, above = 0, decision = "Accept"),
    list(s = 2147483600, n = 2147483600, y = 622770244, draws = rep(622770244, 4),
         aql = .05, rql = .29, limits = c(107374180, 622770244),
         below = 0, above = 0, decision = "Accept"))
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  for (case in cases) {
    fixture$draws <- case$draws
    options$settingsRejectionThreshold <- if (is.null(case$reject)) .05 else case$reject
    options$settingsAcceptableQualityLevel <- case$aql
    options$settingsRejectableQualityLevel <- case$rql
    utils::write.csv(data.frame(y = case$y, n = case$n, s = case$s, lot = 1),
                      csv, row.names = FALSE)
    result <- jaspTools::runAnalysis("BayesianSSMforAS", csv, options, view = FALSE)
    expect_identical(result$status, "complete")
    row <- result$results$summaryTable$data[[1L]]
    expect_equal(row$massAQL, case$below)
    expect_equal(row$massRQL, case$above)
    expect_identical(row$decision, paste("Consider to", case$decision))
    expect_null(result$results$predPlot[["error"]])
    plot <- result$state$figures[[result$results$predPlot$data]]$obj
    lines <- Filter(function(layer) inherits(layer$geom, "GeomVline"), plot$layers)
    expect_length(lines, 2L)
    intercepts <- vapply(lines, function(layer) layer$data$xintercept, numeric(1))
    expect_identical(unname(intercepts), case$limits)
  }
})

# SSMDependencies ----
.ssmExpectedFitDependencies <- function() {
  c("defectCount", "lotSize", "sampleSize", "lotNumber",
    "covariates",
    "modelInitialBaselineAlpha", "modelInitialBaselineBeta",
    "modelInnovationPriorScale", "modelPredictorCauchyScale",
    "advancedMcmcBurnin", "advancedMcmcChains",
    "advancedMcmcSamples", "advancedMcmcThinning",
    "advancedMcmcSeed", "advancedMcmcAdaptDelta",
    "advancedMcmcMaxTreeDepth")
}

.ssmCaptureDependencies <- function(functionName) {
  # Capture the real builder's declaration before creating Rcpp outputs or fitting.
  capture <- function(keys) {
    stop(structure(list(message = "Dependencies captured", call = NULL, keys = keys),
                   class = c("ssm_dependencies_captured", "condition")))
  }
  factory <- function(...) list(dependOn = capture)
  fun <- getFromNamespace(functionName, "jaspAcceptanceSampling")
  environment(fun) <- list2env(list(
    createJaspState = factory, createJaspTable = factory, createJaspPlot = factory,
    createJaspHtml = function(..., dependencies) capture(dependencies)
  ), parent = environment(fun))
  options <- list(covariates = "x", mcmcDiagnosticOverviewTable = TRUE,
                  mcmcDiagnosticReport = TRUE,
                  plotStateTimeSeries = TRUE, plotPosteriorPredictive = TRUE,
                  plotLatestDefectRate = TRUE, plotPredictorCoefficient = TRUE)
  results <- if (functionName == ".asSSM_reportDiagnostics")
    list(fit = list(object = list())) else list()
  arguments <- list(jaspResults = results, options = options)
  if ("dataset" %in% names(formals(fun))) arguments["dataset"] <- list(NULL)
  captured <- tryCatch(do.call(fun, arguments), ssm_dependencies_captured = base::identity)
  if (!inherits(captured, "ssm_dependencies_captured"))
    stop("The builder did not declare its dependencies: ", functionName)
  captured$keys
}

test_that("the fit depends on every data, prior and sampler setting", {
  dependencies <- getFromNamespace(".asSSM_getFitDependencies", "jaspAcceptanceSampling")()
  expected <- .ssmExpectedFitDependencies()
  expect_setequal(dependencies, expected)
  expect_length(dependencies, length(expected))
  expect_setequal(.ssmCaptureDependencies(".asSSM_fitModel"), expected)
})

test_that("every fitted output includes all model dependencies and its display controls", {
  extras <- list(
    .asSSM_createSummaryTable = c("settingsAcceptableQualityLevel", "settingsRejectableQualityLevel",
      "settingsAcceptanceThreshold", "settingsRejectionThreshold"),
    .asSSM_createPredictorSummaryTable = character(),
    .asSSM_plotState = "plotStateTimeSeries",
    .asSSM_plotPrediction = c("plotPosteriorPredictive", "settingsAcceptableQualityLevel", "settingsRejectableQualityLevel"),
    .asSSM_plotPosteriorDistribution = "plotLatestDefectRate",
    .asSSM_plotBetaCoefficient = "plotPredictorCoefficient",
    .asSSM_createMcmcSummaryTable = c("mcmcDiagnosticOverviewTable", "mcmcDiagnosticOverviewTheta",
      "mcmcDiagnosticOverviewSigma", "mcmcDiagnosticOverviewPrediction", "mcmcDiagnosticOverviewBeta"),
    .asSSM_reportDiagnostics = "mcmcDiagnosticReport"
  )
  for (name in names(extras)) {
    declared <- .ssmCaptureDependencies(name)
    expected <- c(.ssmExpectedFitDependencies(), extras[[name]])
    expect_equal(sort(declared), sort(expected), info = name)
  }
})

test_that("changing decisions or output visibility does not invalidate the fit", {
  displayControls <- c("settingsAcceptableQualityLevel", "settingsRejectableQualityLevel",
    "settingsAcceptanceThreshold", "settingsRejectionThreshold",
    "plotStateTimeSeries", "plotPosteriorPredictive", "plotLatestDefectRate", "plotPredictorCoefficient",
    "mcmcDiagnosticOverviewTable", "mcmcDiagnosticOverviewTheta", "mcmcDiagnosticOverviewSigma", "mcmcDiagnosticOverviewPrediction", "mcmcDiagnosticOverviewBeta",
    "mcmcDiagnosticReport")
  declared <- .ssmCaptureDependencies(".asSSM_fitModel")
  expect_length(intersect(declared, displayControls), 0L)
})

test_that("the real fit cache signature retains every renamed sampler setting", {
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- list(defectCount = "defects", sampleSize = "tested",
                      lotSize = "total", lotNumber = "lot")
  options[names(assignments)] <- lapply(assignments, function(column) {
    list(value = column, types = list("scale"))
  })
  options$covariates <- character()
  expected <- list(
    advancedMcmcBurnin = 100, advancedMcmcChains = 2,
    advancedMcmcSamples = 300, advancedMcmcThinning = 3,
    advancedMcmcSeed = 456, advancedMcmcAdaptDelta = .91,
    advancedMcmcMaxTreeDepth = 11
  )
  expect_true(all(names(expected) %in% names(options)))
  options[names(expected)] <- expected

  captured <- NULL
  calls <- 0L
  loader <- function(name) {
    calls <<- calls + 1L
    # Inspect the actual signature built before model loading; no Stan fit is needed.
    captured <<- get("fitInputs", envir = parent.frame(), inherits = TRUE)
    stop("Deliberate model-loader stop after capturing sampler settings.", call. = FALSE)
  }
  testthat::local_mocked_bindings(.asSSM_getStanModel = loader,
                                 .package = "jaspAcceptanceSampling")
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  utils::write.csv(data.frame(defects = c(1, 0, 2), tested = c(20, 20, 20),
                             total = c(100, 100, 100), lot = c(10, 20, 30)),
                   csv, row.names = FALSE)
  result <- jaspTools::runAnalysis("BayesianSSMforAS", csv, options, view = FALSE)

  expect_identical(calls, 1L)
  expect_type(captured, "list")
  expect_length(captured$settings, 7L)
  expect_setequal(names(captured$settings), names(expected))
  expect_equal(captured$settings, expected)
  expect_identical(result$status, "complete")
  final <- as.character(jsonlite::toJSON(result$results$placeholder, auto_unbox = TRUE))
  expect_match(final, "Deliberate model-loader stop", fixed = TRUE)
})

# SSMDiagnosticOrder ----
test_that("computational diagnostics follow all plots and precede a reused MCMC table", {
  ns <- asNamespace("jaspAcceptanceSampling")
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- list(defectCount = "count", sampleSize = "n", lotSize = "s",
                      lotNumber = "lot", covariates = c("temperature", "humidity"))
  options[names(assignments)] <- lapply(assignments, function(columns) {
    if (!length(columns)) return(columns)
    list(value = columns, types = as.list(rep("scale", length(columns))))
  })
  for (name in c("plotStateTimeSeries", "plotPosteriorPredictive", "plotLatestDefectRate",
                 "plotPredictorCoefficient", "mcmcDiagnosticReport", "mcmcDiagnosticOverviewTable",
                 "mcmcDiagnosticOverviewTheta", "mcmcDiagnosticOverviewSigma", "mcmcDiagnosticOverviewPrediction", "mcmcDiagnosticOverviewBeta"))
    options[[name]] <- TRUE
  dataset <- data.frame(count = c(1, 0, 2, 1), n = 20, s = 100, lot = 1:4,
                        temperature = c(-2, -1, 0, 1), humidity = c(1, 0, -1, 2))
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  utils::write.csv(dataset, csv, row.names = FALSE)

  # Only model fitting is substituted. All output objects and sorting are real.
  generations <- 0L
  generationsByUpdate <- integer()
  fit <- function(jaspResults, dataset, options) {
    if (is.null(jaspResults[["fit"]])) {
      state <- jaspBase::createJaspState()
      state$dependOn(get(".asSSM_getFitDependencies", ns)())
      jaspResults[["fit"]] <- state
    }
    if (!is.null(jaspResults[["fit"]]$object)) return()
    generations <<- generations + 1L
    z <- stats::qnorm(stats::ppoints(1000))
    design <- get(".asSSM_createPredictorDesign", ns)(dataset, options)
    pars <- c(paste0("theta[", seq_len(nrow(dataset)), "]"), "sigma_eta", "y_pred",
              "beta_predictor[1]", "beta_predictor[2]")
    sm <- matrix(rep(c(.1, .02, 1000, 1), each = length(pars)),
                 nrow = length(pars), dimnames = list(pars, c("mean", "sd", "n_eff", "Rhat")))
    diagnostics <- list(chains = 2L, expected_chains = 2L, draws_per_chain = 500L,
      thin = 1L, max_treedepth = 15L,
      parameters = data.frame(parameter = c("sigma_eta", "beta_predictor[1]", "beta_predictor[2]"),
        rhat = 1, ess_bulk = 1000, ess_tail = 1000, constant_chain = FALSE, nonfinite_draws = FALSE),
      sampler = data.frame(chain = 1:2, draws = 500L, divergences = c(4L, 0L),
                           treedepth_hits = 0L, bfmi = 1))
    jaspResults[["fit"]]$object <- list(
      samples = list(theta = matrix(rep(stats::plogis(-2 + .1 * z), nrow(dataset)), ncol = nrow(dataset)),
                     y_pred = rep(5:14, 100),
                     beta_predictor = cbind(.5 + .1 * z, -.5 + .1 * z)),
      predictor_design = design, summary = sm, diagnostics = diagnostics)
  }
  original <- get(".asSSM_runAnalysis", ns)
  observed <- list()
  reused <- FALSE
  reusedPosition <- NULL
  wrapper <- function(jaspResults, dataset = NULL, options) {
    private <- jaspResults$.__enclos_env__$private
    capture <- function() {
      private$complete()
      jsonlite::fromJSON(jaspTools:::getJsonResultsFromJaspResults(jaspResults), simplifyVector = FALSE)
    }
    original(jaspResults, dataset, options)
    observed$full <<- capture()

    # Previously cached tables used position 5: refreshing must update that object.
    oldTable <- jaspResults[["mcmcSummary"]]
    oldTable$position <- 5
    get(".asSSM_createMcmcSummaryTable", ns)(jaspResults, dataset, options)
    reused <<- identical(oldTable, jaspResults[["mcmcSummary"]])
    reusedPosition <<- oldTable$position
    observed$reused <<- capture()

    for (name in c("warnings", "fullAgain", "healthyOff", "priorChange")) {
      # Display changes reuse the fit; changing its prior must invalidate it.
      if (identical(name, "priorChange")) options$modelInnovationPriorScale <- 2
      options$mcmcDiagnosticReport <- identical(name, "fullAgain")
      if (identical(name, "healthyOff")) {
        stored <- jaspResults[["fit"]]$object
        stored$diagnostics$sampler$divergences[] <- 0L
        jaspResults[["fit"]]$object <- stored
      }
      # Preserve scalar, array and integer/double formats for unchanged options.
      nativeOptions <- options
      typeNames <- names(nativeOptions)[endsWith(names(nativeOptions), ".types")]
      nativeOptions[typeNames] <- lapply(nativeOptions[typeNames], as.list)
      private$changeOptions(as.character(jsonlite::toJSON(
        nativeOptions, auto_unbox = TRUE, digits = NA, null = "null", always_decimal = TRUE)))
      jaspBase:::emptyRecomputed()
      original(jaspResults, dataset, options)
      observed[[name]] <<- capture()
      generationsByUpdate[[name]] <<- generations
    }
  }
  result <- testthat::with_mocked_bindings(
    jaspTools::runAnalysis("BayesianSSMforAS", csv, options, view = FALSE),
    .asSSM_fitModel = fit, .asSSM_runAnalysis = wrapper,
    .asSSM_getStanModel = function(...) stop("The output fixture must not load Stan."),
    .package = "jaspAcceptanceSampling")
  expect_identical(result$status, "complete")
  expect_true(reused)
  expect_equal(reusedPosition, 6)
  expect_equal(generations, 2L)
  expect_identical(generationsByUpdate,
                   c(warnings = 1L, fullAgain = 1L, healthyOff = 1L, priorChange = 2L))
  keys <- function(x) vapply(x$results$.meta, function(item) item$name, character(1))
  allOutputs <- c("summaryTable", "predictorSummary", "ssm_statePlot", "predPlot",
                  "postDist", "betaPlot", "samplerDiagnostics", "mcmcSummary")
  for (name in c("full", "reused", "fullAgain")) {
    expect_identical(keys(observed[[name]]), allOutputs)
    expect_identical(observed[[name]]$results$samplerDiagnostics$title, "Computational Diagnostics")
    for (key in allOutputs)
      expect_null(observed[[name]]$results[[key]][["error"]])
  }
  expect_identical(keys(observed$warnings), c("samplerDiagnostics", allOutputs[allOutputs != "samplerDiagnostics"]))
  expect_identical(observed$warnings$results$samplerDiagnostics$title, "Sampling Warnings")
  expect_match(observed$warnings$results$samplerDiagnostics$text, "4 divergent transitions", fixed = TRUE)
  expect_identical(keys(observed$healthyOff), allOutputs[allOutputs != "samplerDiagnostics"])
  expect_null(observed$healthyOff$results$samplerDiagnostics)
})

# SSMInputValidation ----
.ssmInputOptions <- function(predictor = FALSE) {
  list(defectCount = "count", sampleSize = "n", lotSize = "s", lotNumber = "lot",
       covariates = if (predictor) "x" else "")
}

.ssmInputData <- function() {
  data.frame(count = c(3, 1, 2), n = c(30, 10, 20), s = c(300, 100, 200),
             lot = c(30, 10, 20), x = c(0.5, -1, 1), row_id = c("third", "first", "second"))
}

test_that("lot sorting is numeric and keeps every selected variable on its original row", {
  readData <- getFromNamespace(".asSSM_readData", "jaspAcceptanceSampling")
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  data <- .ssmInputData()
  data$lot <- c(1e12 + 0.25, -3, 10.5)
  original <- data
  for (predictor in c(FALSE, TRUE)) {
    options <- .ssmInputOptions(predictor)
    sorted <- readData(data, options)
    expect_identical(sorted, data[c(2, 3, 1), , drop = FALSE])
    expect_equal(sorted$lot, c(-3, 10.5, 1e12 + 0.25))
    expect_identical(sorted$row_id, c("first", "second", "third"))
    expect_null(validate(sorted, options))
    expect_identical(data, original)
  }
})

test_that("consistent zero, partial and complete inspection counts are valid in both modes", {
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  data <- data.frame(count = c(0, 0, 2, 4, 0), n = c(0, 10, 2, 5, 0),
                     s = c(10, 10, 10, 5, 0), lot = c(-2, 0.5, 3, 10, 100), x = -2:2)
  for (predictor in c(FALSE, TRUE)) {
    expect_null(validate(data, .ssmInputOptions(predictor)))
    large <- data
    large$count[1] <- large$n[1] <- large$s[1] <- .Machine$integer.max - 1
    expect_null(validate(large, .ssmInputOptions(predictor)))
  }
})

test_that("empty inputs and missing assigned columns return actionable validation messages", {
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  data <- .ssmInputData()
  for (predictor in c(FALSE, TRUE)) {
    options <- .ssmInputOptions(predictor)
    expect_match(validate(NULL, options), "empty", ignore.case = TRUE)
    expect_match(validate(data[FALSE, ], options), "empty", ignore.case = TRUE)
    required <- c("count", "n", "s", "lot", if (predictor) "x")
    for (column in required) {
      missing <- data
      missing[[column]] <- NULL
      expect_match(validate(missing, options), "missing", ignore.case = TRUE)
    }
  }
  inactive <- data
  inactive$x <- NULL
  expect_null(validate(inactive, .ssmInputOptions(FALSE)))
})

test_that("all assigned numeric variables reject missing and nonfinite values", {
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  for (predictor in c(FALSE, TRUE)) {
    columns <- c("count", "n", "s", "lot", if (predictor) "x")
    for (column in columns) {
      for (value in c(NA_real_, NaN, Inf, -Inf)) {
        invalid <- .ssmInputData()
        invalid[[column]][2] <- value
        expect_match(validate(invalid, .ssmInputOptions(predictor)),
                     "missing|finite", ignore.case = TRUE)
      }
    }
  }
})

test_that("character, factor, logical, list and complex columns are not silently coerced", {
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  invalidColumns <- list(c("1", "2", "3"), factor(c(1, 2, 3)), c(TRUE, FALSE, TRUE),
                          list(1, 2, 3), c(1 + 0i, 2 + 0i, 3 + 0i))
  for (predictor in c(FALSE, TRUE)) {
    columns <- c("count", "n", "s", "lot", if (predictor) "x")
    for (column in columns) {
      for (values in invalidColumns) {
        invalid <- .ssmInputData()
        invalid[[column]] <- values
        expect_match(validate(invalid, .ssmInputOptions(predictor)),
                     "numeric|number|real", ignore.case = TRUE)
      }
    }
  }
  inactive <- .ssmInputData()
  inactive$x <- c("not", "a", "predictor")
  expect_null(validate(inactive, .ssmInputOptions(FALSE)))
})

test_that("counts must be exactly whole, nonnegative and below the integer indexing limit", {
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  for (predictor in c(FALSE, TRUE)) {
    options <- .ssmInputOptions(predictor)
    for (column in c("count", "n", "s")) {
      # These tiny fractions previously passed a tolerance and could be truncated by as.integer().
      for (value in c(0.5, 1 - 1e-10, 1 + 1e-10)) {
        invalid <- .ssmInputData()
        invalid[[column]][2] <- value
        expect_match(validate(invalid, options), "whole|integer", ignore.case = TRUE)
      }
      invalid <- .ssmInputData()
      invalid[[column]][2] <- -1
      expect_match(validate(invalid, options), "negative|nonnegative|non-negative", ignore.case = TRUE)
      for (value in c(.Machine$integer.max, .Machine$integer.max + 1)) {
        invalid <- .ssmInputData()
        invalid[[column]][2] <- value
        expect_match(validate(invalid, options), "integer|large|limit|range|below|less|smaller", ignore.case = TRUE)
      }
    }
    invalid <- .ssmInputData()
    invalid$count[2] <- invalid$n[2] + 1
    expect_match(validate(invalid, options), "defect.*sample|count.*inspected", ignore.case = TRUE)
    invalid <- .ssmInputData()
    invalid$n[2] <- invalid$s[2] + 1
    expect_match(validate(invalid, options), "sample.*lot|inspected.*lot", ignore.case = TRUE)
  }
})

test_that("lot identifiers are unique labels rather than integer elapsed-time increments", {
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  for (predictor in c(FALSE, TRUE)) {
    options <- .ssmInputOptions(predictor)
    duplicate <- .ssmInputData()
    duplicate$lot <- c(1.5, 8, 1.5)
    expect_match(validate(duplicate, options), "unique|duplicate|one row|only once", ignore.case = TRUE)
    gaps <- .ssmInputData()
    gaps$lot <- c(-10.5, 0, 1000.25)
    expect_null(validate(gaps, options))
  }
})

test_that("one lot is supported only without a predictor and the predictor must vary", {
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  single <- .ssmInputData()[1, , drop = FALSE]
  expect_null(validate(single, .ssmInputOptions(FALSE)))
  expect_match(validate(single, .ssmInputOptions(TRUE)),
               "two|multiple|more than one", ignore.case = TRUE)
  for (values in list(rep(5, 3), rep(1e-150, 3), rep(0, 3))) {
    data <- .ssmInputData()
    data$x <- values
    expect_match(validate(data, .ssmInputOptions(TRUE)),
                 "vary|variation|constant|standard deviation", ignore.case = TRUE)
  }
})


test_that("predictor assignment alone governs readiness and validation", {
  ready <- getFromNamespace(".asSSM_isReady", "jaspAcceptanceSampling")
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  data <- .ssmInputData()
  data$x <- rep(1, nrow(data))

  options <- .ssmInputOptions(FALSE)
  options$ssm_scaleModel <- "WithPredictor"
  expect_true(ready(options, data))
  expect_null(validate(data, options))

  options$covariates <- "x"
  options$ssm_scaleModel <- "WithoutPredictor"
  expect_true(ready(options, data))
  expect_match(validate(data, options), "vary|variation|constant", ignore.case = TRUE)
  options$defectCount <- ""
  expect_false(ready(options, data))
})


test_that("predictor validation and standardization are invariant to representable unit changes", {
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  design <- getFromNamespace(".asSSM_createPredictorDesign", "jaspAcceptanceSampling")
  options <- .ssmInputOptions(TRUE)
  data <- .ssmInputData()
  data$x <- c(-1, 0, 1)
  expected <- design(data, options)$X
  for (unit in c(1e-150, 1e-10, sqrt(.Machine$double.eps), 1, 1e10, 1e150)) {
    changed <- data
    changed$x <- unit * data$x
    expect_null(validate(changed, options))
    expect_equal(design(changed, options)$X, expected, tolerance = 1e-12)
    changed$x <- changed$x + 10 * unit
    expect_null(validate(changed, options))
    expect_equal(design(changed, options)$X, expected, tolerance = 1e-12)
  }
})

test_that("unstandardizable finite covariates request rescaling instead of claiming no variation", {
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  data <- .ssmInputData()
  for (values in list(c(-1e154, 0, 1e154), c(-1e-200, 0, 1e-200))) {
    data$x <- values
    expect_match(validate(data, .ssmInputOptions(TRUE)), "Rescale|rescale")
  }
})

# SSMNumericPredictors ----
.ssmNumericApi <- function() {
  list(
    names = getFromNamespace(".asSSM_getPredictorNames", "jaspAcceptanceSampling"),
    design = getFromNamespace(".asSSM_createPredictorDesign", "jaspAcceptanceSampling"),
    validate = getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling"),
    read = getFromNamespace(".asSSM_readData", "jaspAcceptanceSampling")
  )
}

.ssmNumericOptions <- function(predictors = character()) {
  list(defectCount = "count", sampleSize = "n", lotSize = "s", lotNumber = "lot",
       covariates = predictors)
}

.ssmNumericData <- function() {
  data.frame(
    count = c(1, 0, 2, 1, 0, 3, 1, 2), n = rep(20, 8), s = rep(100, 8),
    lot = 1:8,
    x1 = c(-2, -1, 0, 1, 2, 0, -1, 1),
    x2 = c(1, 0, -1, 2, -2, 1, 0, -1),
    x3 = c(0, 1, 0, -1, 0, 2, -2, 1)
  )
}

test_that("numeric predictor assignments preserve old scalar and new vector options", {
  api <- .ssmNumericApi()
  for (empty in list("", character(), NULL)) {
    expect_identical(api$names(.ssmNumericOptions(empty)), character())
  }
  expect_identical(api$names(.ssmNumericOptions("x1")), "x1")
  expect_identical(api$names(.ssmNumericOptions(c("x3", "x1", "x2"))),
                   c("x3", "x1", "x2"))
})

test_that("numeric design preserves the original one-predictor standardization and dimensions", {
  api <- .ssmNumericApi()
  data <- .ssmNumericData()
  before <- data
  design <- api$design(data, .ssmNumericOptions("x1"))
  expect_identical(design$names, "x1")
  expect_identical(dim(design$X), c(nrow(data), 1L))
  expect_equal(unname(design$center), mean(data$x1), tolerance = 1e-14)
  expect_equal(unname(design$scale), stats::sd(data$x1), tolerance = 1e-14)
  expect_equal(as.numeric(design$X), as.numeric(scale(data$x1)), tolerance = 1e-14)
  expect_identical(data, before)

  none <- api$design(data, .ssmNumericOptions())
  expect_identical(none$names, character())
  expect_length(none$center, 0L)
  expect_length(none$scale, 0L)
  expect_identical(dim(none$X), c(nrow(data), 0L))
})

test_that("two and three numerical predictors are scaled separately in assignment order", {
  api <- .ssmNumericApi()
  data <- .ssmNumericData()
  for (selected in list(c("x1", "x2"), c("x3", "x1", "x2"))) {
    options <- .ssmNumericOptions(selected)
    expect_null(api$validate(data, options))
    design <- api$design(data, options)
    expect_identical(design$names, selected)
    expect_identical(dim(design$X), c(nrow(data), length(selected)))
    for (j in seq_along(selected)) {
      expected <- (data[[selected[j]]] - mean(data[[selected[j]]])) /
        stats::sd(data[[selected[j]]])
      expect_equal(as.numeric(design$X[, j]), expected, tolerance = 1e-14)
      expect_equal(unname(design$center[j]), mean(data[[selected[j]]]), tolerance = 1e-14)
      expect_equal(unname(design$scale[j]), stats::sd(data[[selected[j]]]), tolerance = 1e-14)
      expect_equal(mean(design$X[, j]), 0, tolerance = 1e-14)
      expect_equal(stats::sd(design$X[, j]), 1, tolerance = 1e-14)
    }
  }
  ordered <- api$design(data, .ssmNumericOptions(c("x1", "x2", "x3")))
  reordered <- api$design(data, .ssmNumericOptions(c("x3", "x1", "x2")))
  expect_equal(as.numeric(reordered$X), as.numeric(ordered$X[, c(3, 1, 2), drop = FALSE]),
               tolerance = 1e-14)
  beta <- c(0.8, -0.4, 0.2)
  expect_equal(as.numeric(ordered$X %*% beta),
               as.numeric(reordered$X %*% beta[c(3, 1, 2)]), tolerance = 1e-14)
})

test_that("sorting keeps all predictor values with their lot and never drops a row", {
  api <- .ssmNumericApi()
  data <- .ssmNumericData()[c(8, 3, 6, 2, 5, 1, 7, 4), ]
  data$row_id <- letters[1:nrow(data)]
  before <- data
  options <- .ssmNumericOptions(c("x1", "x2", "x3"))
  sorted <- api$read(data, options)
  expect_identical(sorted, data[order(data$lot), , drop = FALSE])
  expect_equal(nrow(sorted), nrow(data))
  expect_null(api$validate(sorted, options))
  expect_identical(data, before)
  expect_equal(as.numeric(api$design(sorted, options)$X),
               as.numeric(api$design(data, options)$X[order(data$lot), , drop = FALSE]),
               tolerance = 1e-14)
})

test_that("every selected predictor is checked for missing columns and numeric finite values", {
  api <- .ssmNumericApi()
  options <- .ssmNumericOptions(c("x1", "x2", "x3"))
  for (name in options$covariates) {
    missing <- .ssmNumericData()
    missing[[name]] <- NULL
    expect_match(api$validate(missing, options), "missing", ignore.case = TRUE)

    for (value in c(NA_real_, NaN, Inf, -Inf)) {
      invalid <- .ssmNumericData()
      invalid[[name]][4] <- value
      before <- invalid
      expect_match(api$validate(invalid, options), "missing|finite", ignore.case = TRUE)
      expect_identical(invalid, before)
      expect_equal(nrow(invalid), 8L)
    }
    invalidColumns <- list(as.character(1:8), factor(rep(c("a", "b"), 4)),
                           rep(c(TRUE, FALSE), 4), as.list(1:8), as.complex(1:8))
    for (values in invalidColumns) {
      invalid <- .ssmNumericData()
      invalid[[name]] <- values
      expect_match(api$validate(invalid, options), "numeric|number|real", ignore.case = TRUE)
    }
    invalid <- .ssmNumericData()
    invalid[[name]] <- rep(5, nrow(invalid))
    expect_match(api$validate(invalid, options), "vary|variation|constant", ignore.case = TRUE)
  }
  inactive <- .ssmNumericData()
  inactive$x3 <- factor(rep(c("a", "b"), 4))
  expect_null(api$validate(inactive, .ssmNumericOptions(c("x1", "x2"))))
})

test_that("duplicate and exactly redundant numeric predictors are rejected before fitting", {
  api <- .ssmNumericApi()
  data <- .ssmNumericData()
  expect_match(api$validate(data, .ssmNumericOptions(c("x1", "x1"))),
               "duplicate|once|repeated", ignore.case = TRUE)

  proportional <- data
  proportional$x2 <- 3 * proportional$x1 + 12
  expect_match(api$validate(proportional, .ssmNumericOptions(c("x1", "x2"))),
               "redundan|linear|collinear|rank", ignore.case = TRUE)
  combination <- data
  combination$x3 <- combination$x1 + 2 * combination$x2 + 9
  expect_match(api$validate(combination, .ssmNumericOptions(c("x1", "x2", "x3"))),
               "redundan|linear|collinear|rank", ignore.case = TRUE)
  expect_null(api$validate(data, .ssmNumericOptions(c("x1", "x2", "x3"))))
})

test_that("high correlation and nonlinear transformations alone do not block predictors", {
  api <- .ssmNumericApi()
  data <- .ssmNumericData()
  data$x1 <- seq_len(nrow(data))
  data$x2 <- 2 * data$x1 + c(0.01, -0.01, 0, 0.02, -0.02, 0, 0.01, -0.01)
  expect_gt(stats::cor(data$x1, data$x2), 0.999)
  expect_null(api$validate(data, .ssmNumericOptions(c("x1", "x2"))))
  data$x2 <- data$x1^2
  expect_null(api$validate(data, .ssmNumericOptions(c("x1", "x2"))))
})

test_that("redundant predictors produce a renderable actionable error before loading Stan", {
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- .ssmNumericOptions(c("x1", "x2"))
  options[names(assignments)] <- assignments
  data <- .ssmNumericData()
  data$x2 <- 2 * data$x1 + 10
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  utils::write.csv(data, csv, row.names = FALSE)
  loads <- 0L
  testthat::local_mocked_bindings(
    .asSSM_getStanModel = function(...) {
      loads <<- loads + 1L
      stop("Stan must not load for invalid covariates.")
    },
    .package = "jaspAcceptanceSampling"
  )
  result <- jaspTools::runAnalysis("BayesianSSMforAS", csv, options, view = FALSE)
  expect_equal(loads, 0L)
  meta <- Filter(function(x) identical(x$name, "placeholder"), result$results$.meta)
  expect_length(meta, 1L)
  expect_identical(meta[[1]]$type, "table")
  error <- result$results$placeholder
  expect_identical(error$status, "error")
  expect_identical(error$error$type, "badData")
  expect_match(error$error$errorMessage, "linearly dependent")
  expect_match(error$error$errorMessage, "rescaled or shifted")
  expect_match(error$error$errorMessage, "Remove redundant covariates")
  expect_false("summaryTable" %in% names(result$results))
})

test_that("sample and lot boundaries remain valid with several predictors", {
  api <- .ssmNumericApi()
  data <- .ssmNumericData()
  data$count[1:4] <- c(0, 0, 20, 0)
  data$n[1:4] <- c(0, 100, 20, 0)
  data$s[4] <- 0
  options <- .ssmNumericOptions(c("x1", "x2"))
  expect_null(api$validate(data, options))
  expect_equal(nrow(api$design(data, options)$X), nrow(data))

  invalid <- data
  invalid$count[1] <- 1
  expect_match(api$validate(invalid, options), "defect.*sample|count.*inspected",
               ignore.case = TRUE)
  invalid <- data
  invalid$lot[8] <- invalid$lot[1]
  expect_match(api$validate(invalid, options), "unique|duplicate|one row|only once",
               ignore.case = TRUE)
  expect_null(api$validate(data[1, , drop = FALSE], .ssmNumericOptions()))
  expect_match(api$validate(data[1, , drop = FALSE], .ssmNumericOptions("x1")),
               "two|multiple|more than one", ignore.case = TRUE)
})

test_that("two numeric predictors reach the coefficient table, density facets and predictive output", {
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- .ssmNumericOptions(c("x1", "x2"))
  for (name in names(assignments)) options[[name]] <- assignments[[name]]
  options$plotStateTimeSeries <- FALSE
  options$plotPosteriorPredictive <- TRUE
  options$plotLatestDefectRate <- FALSE
  options$plotPredictorCoefficient <- TRUE
  options$mcmcDiagnosticOverviewTable <- TRUE
  options$mcmcDiagnosticOverviewTheta <- FALSE
  options$mcmcDiagnosticOverviewSigma <- FALSE
  options$mcmcDiagnosticOverviewPrediction <- FALSE
  options$mcmcDiagnosticOverviewBeta <- TRUE
  options$mcmcDiagnosticReport <- FALSE

  # This short chain tests output wiring, not convergence or parameter recovery.
  options$advancedMcmcBurnin <- 100
  options$advancedMcmcSamples <- 100
  options$advancedMcmcChains <- 1
  options$advancedMcmcThinning <- 1
  options$advancedMcmcSeed <- 42
  options$advancedMcmcAdaptDelta <- 0.9
  options$advancedMcmcMaxTreeDepth <- 8

  data <- .ssmNumericData()
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  utils::write.csv(data, csv, row.names = FALSE)
  result <- jaspTools::runAnalysis("BayesianSSMforAS", csv, options, view = FALSE)

  expect_identical(result$status, "complete")
  expect_true(all(c("summaryTable", "mcmcSummary", "betaPlot", "predPlot",
                    "samplerDiagnostics") %in% names(result$results)))
  parameters <- vapply(result$results$mcmcSummary$data, function(row) row$parameter,
                       character(1))
  expect_identical(parameters, c("beta_predictor[1] (x1)", "beta_predictor[2] (x2)"))
  row <- result$results$summaryTable$data[[1L]]
  expect_identical(row$t, "8")
  expect_equal(row$y, tail(data$count, 1L))
  expect_gte(row$pred, tail(data$count, 1L))
  expect_lte(row$pred, tail(data$count + data$s - data$n, 1L))
  expect_true(row$decision %in%
                c("Consider to Accept", "Consider to Reject", "Consider to Continue"))
  expect_true(is.finite(row$massAQL) && row$massAQL >= 0 && row$massAQL <= 1)
  expect_true(is.finite(row$massRQL) && row$massRQL >= 0 && row$massRQL <= 1)
  warningText <- paste(unlist(result$results$samplerDiagnostics, use.names = FALSE),
                       collapse = " ")
  expect_match(warningText, "Only one chain")

  plot <- result$state$figures[[result$results$betaPlot$data]]$obj
  expect_s3_class(plot, "ggplot")
  layout <- ggplot2::ggplot_build(plot)$layout$layout
  expect_equal(length(unique(layout$PANEL)), 2L)
  labels <- unlist(lapply(layout, as.character), use.names = FALSE)
  expect_true(all(c("x1", "x2") %in% labels))
  predictivePlot <- result$state$figures[[result$results$predPlot$data]]$obj
  expect_s3_class(predictivePlot, "ggplot")
})

test_that("valid inputs silently replace old errors and a loader failure shows a new error", {
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- .ssmNumericOptions(c("x1", "x2"))
  for (name in names(assignments)) options[[name]] <- assignments[[name]]
  for (name in c("plotStateTimeSeries", "plotPosteriorPredictive", "plotLatestDefectRate",
                 "plotPredictorCoefficient", "mcmcDiagnosticOverviewTable", "mcmcDiagnosticReport"))
    options[[name]] <- FALSE

  captured <- NULL
  loader <- function(name) {
    results <- get("jaspResults", envir = parent.frame(), inherits = TRUE)
    pending <- results[["placeholder"]]
    captured <<- list(
      present = !is.null(pending),
      error = if (is.null(pending)) NA else pending$getError(),
      json = jaspTools:::getJsonResultsFromJaspResults(results)
    )
    stop("Deliberate model-loader failure for the output lifecycle test.", call. = FALSE)
  }
  testthat::local_mocked_bindings(.asSSM_getStanModel = loader,
                                 .package = "jaspAcceptanceSampling")
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  utils::write.csv(.ssmNumericData(), csv, row.names = FALSE)
  result <- jaspTools::runAnalysis("BayesianSSMforAS", csv, options, view = FALSE)

  expect_true(captured$present)
  expect_identical(captured$error, FALSE)
  pending <- jsonlite::fromJSON(captured$json, simplifyVector = FALSE)$results$placeholder
  expect_identical(pending$rawtext, "")
  expect_identical(pending$text, "")
  expect_identical(pending$elementType, "")
  expect_identical(pending$title, "hide me")
  expect_null(pending$error)
  expect_identical(result$status, "complete")
  expect_true("placeholder" %in% names(result$results))
  final <- as.character(jsonlite::toJSON(result$results$placeholder, auto_unbox = TRUE))
  expect_match(final, "Deliberate model-loader failure", fixed = TRUE)
  expect_false(grepl("Inputs validated. Estimating the model.", final, fixed = TRUE))
  expect_false(any(c("summaryTable", "mcmcSummary", "betaPlot", "predPlot") %in%
                     names(result$results)))
})

.ssmCoefficientFixture <- function() {
  fixture <- new.env(parent = emptyenv())
  fixture$generations <- 0L
  fixture$labels <- c(x1 = "Temperature \u00b0C", x2 = "Pressure level", x3 = "Flow / volume")
  fixture$draws <- cbind(x1 = c(-2, -1, 0, 1, 2, 20),
                         x2 = c(-9, -4, -1, 0, 0, 2),
                         x3 = c(.25, .5, .75, 1, 1.25, 4))
  fixture$expected <- data.frame(
    mean = c(10 / 3, -2, 31 / 24), median = c(.5, -.5, .875),
    lower = c(-1.875, -8.375, .28125), upper = c(17.75, 1.75, 3.65625),
    row.names = c("x1", "x2", "x3"))
  ns <- asNamespace("jaspAcceptanceSampling")
  fixture$fit <- function(jaspResults, dataset, options) {
    error <- get(".asSSM_validateInputs", ns)(dataset, options)
    if (!is.null(error)) {
      get(".asSSM_setAnalysisError", ns)(jaspResults, error)
      return()
    }
    if (is.null(jaspResults[["fit"]])) {
      state <- jaspBase::createJaspState()
      state$dependOn(get(".asSSM_getFitDependencies", ns)())
      jaspResults[["fit"]] <- state
    }
    if (!is.null(jaspResults[["fit"]]$object)) return()
    fixture$generations <- fixture$generations + 1L
    design <- get(".asSSM_createPredictorDesign", ns)(dataset, options)
    fixtureNames <- jaspSyntax::decodeColumnNames(design$names)
    design$labels <- unname(fixture$labels[fixtureNames])
    beta <- fixture$draws[, fixtureNames, drop = FALSE]
    # Exercise the accepted legacy scalar-extraction shape as well as matrices.
    if (length(design$names) == 1L) beta <- as.numeric(beta)
    y <- tail(dataset[[options$defectCount]], 1L)
    jaspResults[["fit"]]$object <- list(
      samples = list(y_pred = y + c(0, 1, 1, 2, 2, 3),
                     beta_predictor = if (length(design$names)) beta else NULL),
      predictor_design = design)
  }
  fixture
}

.ssmCoefficientOptions <- function(predictors) {
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- .ssmNumericOptions(predictors)
  options[names(assignments)] <- assignments
  for (name in c("plotStateTimeSeries", "plotPosteriorPredictive", "plotLatestDefectRate",
                 "plotPredictorCoefficient", "mcmcDiagnosticOverviewTable", "mcmcDiagnosticReport"))
    options[[name]] <- FALSE
  options
}

.ssmExpectCoefficients <- function(result, predictors, fixture) {
  table <- result$results$predictorSummary
  if (!length(predictors)) {
    expect_null(table)
    return(invisible(NULL))
  }
  expect_identical(table$title, "Predictor Coefficients")
  expect_null(table$error)
  rows <- table$data
  expect_length(rows, length(predictors))
  expect_identical(vapply(rows, function(row) row$predictor, character(1)),
                   unname(fixture$labels[predictors]))
  for (column in c("mean", "median", "lower", "upper")) {
    values <- vapply(rows, function(row) row[[column]], numeric(1))
    expect_equal(values, fixture$expected[predictors, column], tolerance = 1e-12)
  }
  fields <- vapply(table$schema$fields, function(field) field$name, character(1))
  expect_identical(fields, c("predictor", "mean", "median", "lower", "upper"))
  order <- vapply(result$results$.meta, function(item) item$name, character(1))
  expect_equal(match("predictorSummary", order), match("summaryTable", order) + 1L)
}

test_that("automatic coefficient summaries use all draws and saved labels for one to three predictors", {
  fixture <- .ssmCoefficientFixture()
  # Only fitting and unrelated diagnostics are replaced; result construction and
  # table serialization use the normal JASP runner and production builders.
  testthat::local_mocked_bindings(
    .asSSM_fitModel = fixture$fit,
    .asSSM_reportDiagnostics = function(...) invisible(NULL),
    .asSSM_getStanModel = function(...) stop("This output fixture must not load Stan."),
    .package = "jaspAcceptanceSampling")
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  utils::write.csv(.ssmNumericData(), csv, row.names = FALSE)
  for (predictors in list("x1", c("x2", "x1"), c("x3", "x1", "x2"), character())) {
    result <- jaspTools::runAnalysis("BayesianSSMforAS", csv,
      .ssmCoefficientOptions(predictors), view = FALSE)
    expect_identical(result$status, "complete")
    .ssmExpectCoefficients(result, predictors, fixture)
  }
  expect_equal(fixture$generations, 4L)
})


# SSMOrdinalLots ----
.ssmOrdinalOptions <- function() {
  list(defectCount = "count", sampleSize = "n", lotSize = "s",
       lotNumber = "lot", covariates = "")
}

.ssmOrdinalData <- function() {
  data.frame(count = c(13, 2, 7), n = c(100, 100, 100), s = c(1000, 1000, 1000),
             lot = c(120, 10, 40), row_id = c("last", "first", "middle"))
}

test_that("ordered numeric lot labels preserve values and sort their complete rows", {
  read <- getFromNamespace(".asSSM_readData", "jaspAcceptanceSampling")
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  numeric <- .ssmOrdinalData()
  ordinal <- numeric
  # Deliberately disagree with the numeric label order; an unused text level is harmless.
  ordinal$lot <- ordered(as.character(numeric$lot), levels = c("120", "40", "10", "unused"))
  original <- ordinal
  result <- read(ordinal, .ssmOrdinalOptions())
  expect_identical(result, read(numeric, .ssmOrdinalOptions()))
  expect_identical(result$lot, c(10, 40, 120))
  expect_identical(result$row_id, c("first", "middle", "last"))
  expect_null(validate(result, .ssmOrdinalOptions()))
  expect_identical(ordinal, original)
})

test_that("ordered numeric lot labels need not be positive consecutive integers", {
  read <- getFromNamespace(".asSSM_readData", "jaspAcceptanceSampling")
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  data <- .ssmOrdinalData()
  data$lot <- ordered(c("1e3", "-2.5", "0.25"), levels = c("1e3", "0.25", "-2.5"))
  result <- read(data, .ssmOrdinalOptions())
  expect_identical(result$lot, c(-2.5, 0.25, 1000))
  expect_identical(result$row_id, c("first", "middle", "last"))
  expect_null(validate(result, .ssmOrdinalOptions()))
})

test_that("ordinal conversion preserves missing lots and rejects numeric aliases", {
  read <- getFromNamespace(".asSSM_readData", "jaspAcceptanceSampling")
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  data <- .ssmOrdinalData()
  data$lot <- ordered(c(NA, "10", "40"))
  result <- read(data, .ssmOrdinalOptions())
  expect_equal(nrow(result), nrow(data))
  expect_identical(result$lot, c(10, 40, NA_real_))
  expect_identical(result$row_id, c("first", "middle", "last"))
  expect_match(validate(result, .ssmOrdinalOptions()), "Lot Number.*missing", ignore.case = TRUE)

  data$lot <- ordered(rep(NA_character_, 3), levels = c("10", "40", "120"))
  result <- read(data, .ssmOrdinalOptions())
  expect_equal(nrow(result), 3)
  expect_true(is.numeric(result$lot))
  expect_true(all(is.na(result$lot)))
  expect_match(validate(result, .ssmOrdinalOptions()), "Lot Number.*missing", ignore.case = TRUE)

  data$lot <- ordered(c("01", "1", "2"))
  result <- read(data, .ssmOrdinalOptions())
  expect_identical(result$lot, c(1, 1, 2))
  expect_match(validate(result, .ssmOrdinalOptions()), "lot number.*only once", ignore.case = TRUE)
})

test_that("non-numeric ordered labels and unordered factors are not replaced with codes", {
  read <- getFromNamespace(".asSSM_readData", "jaspAcceptanceSampling")
  validate <- getFromNamespace(".asSSM_validateInputs", "jaspAcceptanceSampling")
  for (labels in list(ordered(c("Lot C", "Lot A", "Lot B")),
                      ordered(c("120", "not a number", "40")),
                      factor(c("120", "10", "40")), c("120", "10", "40"))) {
    data <- .ssmOrdinalData()
    data$lot <- labels
    result <- read(data, .ssmOrdinalOptions())
    expect_false(is.numeric(result$lot))
    expect_equal(nrow(result), nrow(data))
    expect_match(validate(result, .ssmOrdinalOptions()), "Lot Number.*numeric", ignore.case = TRUE)
  }
})

test_that("preloaded ordinal lots give the same current-lot output and retain missing rows", {
  ns <- asNamespace("jaspAcceptanceSampling")
  original <- get(".asSSM_runAnalysis", ns)
  incoming <- list()
  normalized <- list()
  generations <- 0L
  wrapper <- function(jaspResults, dataset, options) {
    captured <- dataset
    names(captured) <- jaspSyntax::decodeColumnNames(names(captured))
    incoming[[length(incoming) + 1L]] <<- captured
    original(jaspResults, dataset, options)
  }
  fit <- function(jaspResults, dataset, options) {
    captured <- dataset
    names(captured) <- jaspSyntax::decodeColumnNames(names(captured))
    normalized[[length(normalized) + 1L]] <<- captured
    error <- get(".asSSM_validateInputs", ns)(dataset, options)
    if (!is.null(error)) {
      get(".asSSM_setAnalysisError", ns)(jaspResults, error)
      return()
    }
    generations <<- generations + 1L
    state <- jaspBase::createJaspState()
    state$dependOn(get(".asSSM_getFitDependencies", ns)())
    state$object <- list(samples = list(y_pred = tail(dataset[[options$defectCount]], 1L) + c(0, 1, 1, 2)))
    jaspResults[["fit"]] <- state
  }
  # The normal preloaded runner, data reader, validator and table builder remain real.
  # Deterministic posterior draws isolate input handling from Monte Carlo variation.
  testthat::local_mocked_bindings(
    .asSSM_runAnalysis = wrapper,
    .asSSM_fitModel = fit,
    .asSSM_reportDiagnostics = function(...) invisible(NULL),
    .asSSM_getStanModel = function(...) stop("Ordinal input fixtures must not load Stan."),
    .package = "jaspAcceptanceSampling")
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- .ssmOrdinalOptions()
  options[names(assignments)] <- assignments
  for (name in c("defectCount", "sampleSize", "lotSize", "lotNumber"))
    options[[name]] <- list(value = assignments[[name]], types = list("scale"))
  for (name in c("plotStateTimeSeries", "plotPosteriorPredictive", "plotLatestDefectRate",
                 "plotPredictorCoefficient", "mcmcDiagnosticOverviewTable", "mcmcDiagnosticReport"))
    options[[name]] <- FALSE

  numeric <- .ssmOrdinalData()
  ordinal <- numeric
  ordinal$lot <- ordered(as.character(numeric$lot), levels = c("120", "40", "10"))
  # Exercise native input handling with both numeric and ordered lot labels.
  baseline <- jaspTools::runAnalysis("BayesianSSMforAS", numeric, options, view = FALSE)
  options$lotNumber$types <- list("ordinal")
  actual <- jaspTools::runAnalysis("BayesianSSMforAS", ordinal, options, view = FALSE)
  expect_identical(baseline$status, "complete")
  expect_identical(actual$status, "complete")
  # The native bridge may classify numeric labels as Ordinal. Its storage type
  # is not the reader's contract: labels and complete rows must be preserved.
  expect_identical(as.character(incoming[[1L]]$lot), as.character(numeric$lot))
  expect_true(is.ordered(incoming[[2L]]$lot))
  expect_identical(normalized[[1L]], normalized[[2L]])
  for (data in normalized[1:2]) {
    expect_true(is.numeric(data$lot))
    expect_identical(data$lot, c(10, 40, 120))
    expect_equal(data$count, c(2, 7, 13))
  }
  expect_null(actual$results$placeholder)
  expect_identical(actual$results$summaryTable$data, baseline$results$summaryTable$data)
  expect_identical(actual$results$summaryTable$data[[1L]]$t, "120")
  expect_equal(actual$results$summaryTable$data[[1L]]$y, 13)
  expect_equal(generations, 2L)

  for (column in c("lot", "count")) {
    missing <- ordinal
    missing[[column]][1L] <- NA
    result <- jaspTools::runAnalysis("BayesianSSMforAS", missing, options, view = FALSE)
    expect_identical(result$status, "complete")
    expect_equal(nrow(tail(incoming, 1L)[[1L]]), 3L)
    expect_equal(nrow(tail(normalized, 1L)[[1L]]), 3L)
    expect_true(anyNA(tail(normalized, 1L)[[1L]][[column]]))
    expect_null(result$results$summaryTable)
    error <- result$results$placeholder$error
    expect_match(paste(unlist(error), collapse = " "),
                 if (column == "lot") "Lot Number.*missing" else "Defect Count.*missing", ignore.case = TRUE)
    expect_equal(generations, 2L)
  }
})

# SSMPlotBoundaries ----
.ssmPlotBoundaryData <- function(lots = 1L) {
  data.frame(count = rep(2, lots), n = rep(20, lots), s = rep(100, lots),
             lot = seq_len(lots), x1 = seq_len(lots), x2 = seq_len(lots)^2)
}

.ssmPlotBoundaryRun <- function(data, theta, beta = NULL, predictedDefects = NULL,
                                   predictors = character(), plots = character()) {
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- list(defectCount = "count", sampleSize = "n", lotSize = "s",
                      lotNumber = "lot", covariates = predictors)
  # Specify Scale for the numeric fixture columns.
  options[names(assignments)] <- lapply(assignments, function(columns)
    if (length(columns)) list(value = columns, types = as.list(rep("scale", length(columns)))) else columns)
  for (name in c("plotStateTimeSeries", "plotPosteriorPredictive", "plotLatestDefectRate",
                 "plotPredictorCoefficient", "mcmcDiagnosticOverviewTable", "mcmcDiagnosticReport"))
    options[[name]] <- name %in% plots
  if (is.null(predictedDefects)) predictedDefects <- rep(tail(data$count, 1L), nrow(theta))
  ns <- asNamespace("jaspAcceptanceSampling")
  fixture <- function(jaspResults, dataset, options) {
    error <- get(".asSSM_validateInputs", ns)(dataset, options)
    if (!is.null(error)) {
      get(".asSSM_setAnalysisError", ns)(jaspResults, error)
      return()
    }
    state <- jaspBase::createJaspState()
    state$dependOn(get(".asSSM_getFitDependencies", ns)())
    jaspResults[["fit"]] <- state
    state$object <- list(
      samples = list(theta = theta, beta_predictor = beta, y_pred = predictedDefects),
      predictor_design = get(".asSSM_createPredictorDesign", ns)(dataset, options))
  }
  # The real runner and output builders are used; only sampling is replaced.
  testthat::local_mocked_bindings(
    .asSSM_fitModel = fixture,
    .asSSM_reportDiagnostics = function(...) invisible(NULL),
    .asSSM_getStanModel = function(...) stop("Plot fixtures must not load Stan."),
    .package = "jaspAcceptanceSampling")
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  utils::write.csv(data, csv, row.names = FALSE)
  jaspTools::runAnalysis("BayesianSSMforAS", csv, options, view = FALSE)
}

.ssmPlotBoundaryObject <- function(result, name) {
  result$state$figures[[result$results[[name]]$data]]$obj
}

test_that("a single lot shows its posterior mean and interval", {
  theta <- matrix(seq(.01, .20, length.out = 1000), ncol = 1L)
  result <- .ssmPlotBoundaryRun(.ssmPlotBoundaryData(), theta,
                                  plots = "plotStateTimeSeries")
  expect_identical(result$status, "complete")
  plot <- .ssmPlotBoundaryObject(result, "ssm_statePlot")
  expect_s3_class(plot, "ggplot")
  expect_warning(ggplot2::ggplotGrob(plot), NA)
  built <- ggplot2::ggplot_build(plot)
  intervals <- which(vapply(plot$layers, function(x) inherits(x$geom, "GeomLinerange"), logical(1)))
  points <- which(vapply(plot$layers, function(x) inherits(x$geom, "GeomPoint"), logical(1)))
  expect_length(intervals, 1L)
  expect_length(points, 1L)
  if (length(intervals) && length(points)) {
    expect_equal(built$data[[points]]$x, 1)
    expect_equal(built$data[[points]]$y, mean(theta) * 100)
    expect_equal(built$data[[intervals]]$ymin, unname(stats::quantile(theta, .025)) * 100)
    expect_equal(built$data[[intervals]]$ymax, unname(stats::quantile(theta, .975)) * 100)
  }
})

test_that("several lots retain their trajectory and uncertainty ribbon", {
  theta <- cbind(seq(.01, .20, length.out = 1000),
                 seq(.10, .30, length.out = 1000),
                 seq(.20, .40, length.out = 1000))
  result <- .ssmPlotBoundaryRun(.ssmPlotBoundaryData(3L), theta,
                                  plots = "plotStateTimeSeries")
  plot <- .ssmPlotBoundaryObject(result, "ssm_statePlot")
  expect_s3_class(plot$layers[[1L]]$geom, "GeomRibbon")
  expect_s3_class(plot$layers[[2L]]$geom, "GeomLine")
  expect_equal(plot$data$time, 1:3)
  expect_equal(plot$data$mean, colMeans(theta) * 100)
  expect_equal(plot$data$lower, apply(theta, 2, stats::quantile, .025) * 100)
  expect_equal(plot$data$upper, apply(theta, 2, stats::quantile, .975) * 100)
})

test_that("constant defect-rate draws retain state output but cannot manufacture a density", {
  for (value in c(0, .05, 1)) {
    theta <- matrix(rep(value, 1000), ncol = 1L)
    result <- .ssmPlotBoundaryRun(.ssmPlotBoundaryData(), theta,
      plots = c("plotStateTimeSeries", "plotLatestDefectRate"))
    expect_identical(result$status, "complete")
    expect_identical(result$results$summaryTable$status, "complete")
    state <- .ssmPlotBoundaryObject(result, "ssm_statePlot")
    expect_equal(state$data$mean, value * 100)
    expect_equal(state$data$lower, state$data$upper)
    expect_warning(ggplot2::ggplotGrob(state), NA)
    breaks <- ggplot2::ggplot_build(state)$layout$panel_params[[1L]]$y$breaks
    expect_true(all(breaks[!is.na(breaks)] >= 0))
    expect_identical(result$results$postDist$status, "error")
    expect_match(paste(unlist(result$results$postDist), collapse = " "),
                 "no variation.*density cannot be estimated")
  }
})

test_that("predictive plots preserve unit mass at zero and after full inspection", {
  cases <- list(c(y = 0, n = 0, s = 100), c(y = 7, n = 100, s = 100),
                c(y = 0, n = 0, s = 0))
  for (counts in cases) {
    data <- .ssmPlotBoundaryData()
    data$count <- counts[["y"]]
    data$n <- counts[["n"]]
    data$s <- counts[["s"]]
    result <- .ssmPlotBoundaryRun(data, matrix(seq(.01, .20, length.out = 1000), ncol = 1L),
      predictedDefects = rep(counts[["y"]], 1000), plots = "plotPosteriorPredictive")
    expect_identical(result$status, "complete")
    expect_equal(result$results$summaryTable$data[[1L]]$pred, counts[["y"]])
    plot <- .ssmPlotBoundaryObject(result, "predPlot")
    expect_s3_class(plot, "ggplot")
    expect_equal(sum(plot$data$prob), 1)
    expect_true(all(is.finite(plot$data$x) & is.finite(plot$data$prob)))
    expect_equal(max(plot$data$prob), 1)
    expect_warning(ggplot2::ggplotGrob(plot), NA)
  }
})

test_that("malformed coefficient arrays fail instead of being reshaped into densities", {
  data <- .ssmPlotBoundaryData(4L)
  theta <- matrix(rep(.05, 4000), ncol = 4L)
  invalid <- list(matrix(1:6, ncol = 1L), matrix(1:12, ncol = 3L), 1:12,
                  matrix(letters[1:8], ncol = 2L), matrix(complex(real = 1:8), ncol = 2L),
                  matrix(numeric(), ncol = 2L), matrix(c(1, 2), nrow = 1L),
                  matrix(c(1, NA, 3, 4), ncol = 2L), matrix(c(1, Inf, 3, 4), ncol = 2L))
  for (beta in invalid) {
    result <- .ssmPlotBoundaryRun(data, theta, beta = beta,
      predictors = c("x1", "x2"), plots = "plotPredictorCoefficient")
    expect_identical(result$status, "complete")
    expect_identical(result$results$betaPlot$status, "error")
    expect_match(paste(unlist(result$results$betaPlot), collapse = " "),
                 "Finite posterior draws for every predictor")
  }
})

test_that("constant coefficient draws retain their summary but cannot manufacture density spread", {
  data <- .ssmPlotBoundaryData(4L)
  theta <- matrix(rep(.05, 4000), ncol = 4L)
  for (value in c(0, .5, -.5)) {
    beta <- cbind(seq(-.2, .2, length.out = 1000), rep(value, 1000))
    result <- .ssmPlotBoundaryRun(data, theta, beta = beta,
      predictors = c("x1", "x2"), plots = "plotPredictorCoefficient")
    expect_identical(result$status, "complete")
    expect_identical(result$results$predictorSummary$status, "complete")
    expect_equal(result$results$predictorSummary$data[[2L]]$mean, value)
    expect_equal(result$results$predictorSummary$data[[2L]]$lower, value)
    expect_equal(result$results$predictorSummary$data[[2L]]$upper, value)
    expect_identical(result$results$betaPlot$status, "error")
    expect_match(paste(unlist(result$results$betaPlot), collapse = " "),
                 "no variation.*densities cannot be estimated")
  }
})

# SSMPredictiveBins ----
.ssmPredictiveBinPlot <- function(draws, lotSize, inspected = 0, defects = 0) {
  ns <- asNamespace("jaspAcceptanceSampling")
  fitFixture <- function(jaspResults, dataset, options) {
    state <- jaspBase::createJaspState()
    state$dependOn(get(".asSSM_getFitDependencies", ns)())
    jaspResults[["fit"]] <- state
    state$object <- list(samples = list(y_pred = draws))
  }
  testthat::local_mocked_bindings(
    .asSSM_fitModel = fitFixture,
    .asSSM_reportDiagnostics = function(...) invisible(NULL),
    .asSSM_getStanModel = function(...) stop("Predictive bin fixtures must not load Stan."),
    .package = "jaspAcceptanceSampling")
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- list(defectCount = "y", sampleSize = "n", lotSize = "s",
                      lotNumber = "lot", covariates = character())
  # Specify Scale for the numeric fixture columns.
  options[names(assignments)] <- lapply(assignments, function(columns)
    if (length(columns)) list(value = columns, types = as.list(rep("scale", length(columns)))) else columns)
  for (name in c("plotStateTimeSeries", "plotLatestDefectRate", "plotPredictorCoefficient",
                 "mcmcDiagnosticOverviewTable", "mcmcDiagnosticReport"))
    options[[name]] <- FALSE
  options$plotPosteriorPredictive <- TRUE
  options$settingsAcceptableQualityLevel <- .05
  options$settingsRejectableQualityLevel <- .1
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  utils::write.csv(data.frame(y = defects, n = inspected, s = lotSize, lot = 1),
                    csv, row.names = FALSE)
  result <- jaspTools::runAnalysis("BayesianSSMforAS", csv, options, view = FALSE)
  expect_identical(result$status, "complete")
  expect_null(result$results$predPlot[["error"]])
  plot <- result$state$figures[[result$results$predPlot$data]]$obj
  expect_s3_class(plot, "ggplot")
  plot
}

test_that("short predictive ranges show one complete bar per integer count", {
  draws <- rep(0:20, each = 100)
  plot <- .ssmPredictiveBinPlot(draws, 60)
  bars <- ggplot2::ggplot_build(plot)$data[[1L]]
  expect_equal(bars$x, 0:20)
  expect_equal(bars$y, rep(1 / 21, 21))
  expect_equal(bars$xmin, (0:20) - .5)
  expect_equal(bars$xmax, (0:20) + .5)
  expect_warning(ggplot2::ggplotGrob(plot), NA)
})

test_that("grouped predictive bins represent equal numbers of counts without artificial peaks", {
  # Stratified quantiles provide a smooth binomial PMF without simulation noise.
  draws <- stats::qbinom((seq_len(20000) - .5) / 20000, 400, .05)
  plot <- .ssmPredictiveBinPlot(draws, 400)
  bars <- ggplot2::ggplot_build(plot)$data[[1L]]
  expect_lte(nrow(bars), 30L)
  widths <- bars$xmax - bars$xmin
  expect_true(all(is.finite(widths)))
  expect_true(all(widths == widths[1L] & widths >= 1 & widths == round(widths)))
  expect_equal(bars$xmin %% 1, rep(.5, nrow(bars)))
  expect_equal(bars$xmax %% 1, rep(.5, nrow(bars)))
  expected <- vapply(seq_len(nrow(bars)), function(i)
    mean(draws > bars$xmin[i] & draws < bars$xmax[i]), numeric(1))
  expect_equal(bars$y, expected)
  peak <- which.max(bars$y)
  expect_true(all(diff(bars$y[seq_len(peak)]) >= -1e-12))
  expect_true(all(diff(bars$y[seq.int(peak, nrow(bars))]) <= 1e-12))
  expect_warning(ggplot2::ggplotGrob(plot), NA)
})

test_that("displayed predictive mass is not renormalized when extreme tails are outside the plot", {
  draws <- c(rep(20, 9999), 1000)
  plot <- .ssmPredictiveBinPlot(draws, 1000)
  bars <- ggplot2::ggplot_build(plot)$data[[1L]]
  expect_equal(sum(bars$y), .9999)
  expect_true(all(is.finite(bars$xmin) & is.finite(bars$xmax)))
  expect_warning(ggplot2::ggplotGrob(plot), NA)
})

test_that("zero counts and complete inspection keep their full probability bars", {
  cases <- list(c(s = 0, n = 0, y = 0), c(s = 100, n = 0, y = 0),
                c(s = 100, n = 100, y = 7), c(s = 100, n = 100, y = 100))
  for (case in cases) {
    plot <- .ssmPredictiveBinPlot(rep(case[["y"]], 100),
      case[["s"]], case[["n"]], case[["y"]])
    bars <- ggplot2::ggplot_build(plot)$data[[1L]]
    expect_lte(nrow(bars), 30L)
    expect_equal(sum(bars$y), 1)
    expect_true(all(is.finite(bars$xmin) & is.finite(bars$xmax)))
    nonzero <- bars[bars$y > 0, ]
    expect_equal(nrow(nonzero), 1L)
    expect_true(nonzero$xmin < case[["y"]] && nonzero$xmax > case[["y"]])
    expect_warning(ggplot2::ggplotGrob(plot), NA)
  }
})

# SSMPredictiveValidation ----
.ssmPredictiveApi <- function() {
  list(
    pmf = getFromNamespace(".asSSM_computePredictivePmf", "jaspAcceptanceSampling"),
    validate = getFromNamespace(".asSSM_validatePmf", "jaspAcceptanceSampling"),
    below = getFromNamespace(".asSSM_computePmfMassBelow", "jaspAcceptanceSampling"),
    above = getFromNamespace(".asSSM_computePmfMassAbove", "jaspAcceptanceSampling"),
    median = getFromNamespace(".asSSM_computePmfMedian", "jaspAcceptanceSampling")
  )
}

test_that("valid predictive draws retain their exact empirical weights and finite-lot support", {
  api <- .ssmPredictiveApi()
  pmf <- api$pmf(c(4, 5, 5, 6), sT = 1000, nT = 998, yT = 4)
  expect_equal(pmf$defects, 4:6)
  expect_equal(pmf$prob[pmf$defects %in% 4:6], c(0.25, 0.5, 0.25))
  expect_equal(sum(pmf$prob[pmf$defects < 4 | pmf$defects > 6]), 0)
  expect_equal(sum(pmf$prob), 1)
  expect_equal(api$median(pmf), 5)
  expect_silent(api$validate(pmf))
  expect_equal(api$pmf(array(c(4L, 5L, 5L, 6L), dim = c(2, 2)), 1000L, 998L, 4L), pmf)
})

test_that("zero inspection, full inspection and a zero-sized lot have valid predictive PMFs", {
  api <- .ssmPredictiveApi()
  uninspected <- api$pmf(c(0, 0, 1, 2), sT = 2, nT = 0, yT = 0)
  expect_equal(uninspected$defects, 0:2)
  expect_equal(uninspected$prob, c(0.5, 0.25, 0.25))
  census <- api$pmf(rep(4, 3), sT = 20, nT = 20, yT = 4)
  expect_equal(census$prob[census$defects == 4], 1)
  expect_equal(sum(census$prob[census$defects != 4]), 0)
  zero <- api$pmf(c(0, 0), sT = 0, nT = 0, yT = 0)
  expect_equal(zero$defects, 0)
  expect_equal(zero$prob, 1)
  expect_equal(api$median(zero), 0)
})

test_that("empty, nonfinite and nonnumeric draws are rejected without dropping or coercion", {
  api <- .ssmPredictiveApi()
  invalid <- list(
    NULL, numeric(0), c(NA_real_, NA_real_), c(4, NA_real_, 5),
    c(4, NaN, 5), c(4, Inf), c(4, -Inf), c("4", "5"),
    factor(c(4, 5)), list(4, 5), c(TRUE, FALSE), c(4 + 0i, 5 + 0i)
  )
  for (draws in invalid)
    expect_error(api$pmf(draws, sT = 1000, nT = 78, yT = 4))
})

test_that("fractional and impossible predictive counts are rejected rather than repaired", {
  api <- .ssmPredictiveApi()
  # Four observed defects plus two uninspected items imply support exactly 4:6.
  for (draws in list(c(4, 4.5, 5), c(4, 5 + 1e-10), c(3, 4), c(6, 7), c(-1, 4), c(4, 1001)))
    expect_error(api$pmf(draws, sT = 1000, nT = 998, yT = 4))
  expect_error(api$pmf(c(3, 4), sT = 20, nT = 20, yT = 4))
  expect_error(api$pmf(c(4, 5), sT = 20, nT = 20, yT = 4))
  expect_error(api$pmf(c(0, 1), sT = 0, nT = 0, yT = 0))
})

test_that("lot information must be supplied as valid scalar integer counts", {
  api <- .ssmPredictiveApi()
  expect_error(api$pmf(c(4, 5), sT = 1000))
  for (field in c("sT", "nT", "yT")) {
    for (value in list(NULL, numeric(0), c(1, 2), NA_real_, Inf, -1, 0.5, "1", TRUE, 1 + 0i)) {
      arguments <- list(predictiveDraws = c(4, 5), sT = 1000, nT = 78, yT = 4)
      arguments[field] <- list(value)
      expect_error(do.call(api$pmf, arguments))
    }
  }
  expect_error(api$pmf(5, sT = 10, nT = 4, yT = 5))
  expect_error(api$pmf(4, sT = 10, nT = 11, yT = 4))
  expect_error(api$pmf(4, sT = .Machine$integer.max, nT = 78, yT = 4))
  expect_error(api$pmf(4, sT = .Machine$integer.max + 1, nT = 78, yT = 4))
})

test_that("PMF validation rejects malformed support or invalid probability measures", {
  api <- .ssmPredictiveApi()
  invalid <- list(
    NULL,
    data.frame(defects = numeric(0), prob = numeric(0)),
    c(0.5, 0.5),
    data.frame(defects = 0:1),
    data.frame(prob = c(0.5, 0.5)),
    data.frame(defects = c(0, 0), prob = c(0.5, 0.5)),
    data.frame(defects = c(-1, 0), prob = c(0.5, 0.5)),
    data.frame(defects = c(0, 0.5), prob = c(0.5, 0.5)),
    data.frame(defects = c(0, NA_real_), prob = c(0.5, 0.5)),
    data.frame(defects = c(0, Inf), prob = c(0.5, 0.5)),
    data.frame(defects = c("0", "1"), prob = c(0.5, 0.5)),
    data.frame(defects = c(0 + 0i, 1 + 0i), prob = c(0.5, 0.5)),
    data.frame(defects = 0:1, prob = c("0.5", "0.5")),
    data.frame(defects = 0:1, prob = c(0.5 + 0i, 0.5 + 0i)),
    data.frame(defects = 0:1, prob = c(1.1, -0.1)),
    data.frame(defects = 0:1, prob = c(0.5, NA_real_)),
    data.frame(defects = 0:1, prob = c(0.5, Inf)),
    data.frame(defects = 0:1, prob = c(0, 0)),
    data.frame(defects = 0:1, prob = c(0.2, 0.3)),
    data.frame(defects = 0:1, prob = c(0.6, 0.6))
  )
  for (pmf in invalid) expect_error(api$validate(pmf))
  expect_silent(api$validate(data.frame(defects = 4:6, prob = c(0.25, 0.5, 0.25))))
  expect_silent(api$validate(data.frame(defects = 0:1, prob = c(0.5, 0.5 + 5e-9))))
  expect_error(api$validate(data.frame(defects = 0:1, prob = c(0.5, 0.5 + 2e-8))))
  expect_error(api$validate(data.frame(defects = 0:1, prob = c(0.5, 0.5 - 2e-8))))
})

test_that("validated predictive masses retain strict AQL and RQL boundaries", {
  api <- .ssmPredictiveApi()
  pmf <- api$pmf(c(4, 5, 5, 6), sT = 1000, nT = 998, yT = 4)
  thresholds <- c(3.5, 4, 4.5, 5, 5.5, 6, 6.5)
  expect_equal(vapply(thresholds, function(x) api$below(pmf, x), numeric(1)),
               c(0, 0, 0.25, 0.25, 0.75, 0.75, 1))
  expect_equal(vapply(thresholds, function(x) api$above(pmf, x), numeric(1)),
               c(1, 0.75, 0.75, 0.25, 0.25, 0, 0))
  invalid <- data.frame(defects = 0:1, prob = c(0, 0))
  expect_error(api$below(invalid, 1))
  expect_error(api$above(invalid, 1))
  expect_error(api$median(invalid))
})

test_that("decision notes follow strict rules and changed thresholds without refitting or accumulation", {
  ns <- asNamespace("jaspAcceptanceSampling")
  original <- get(".asSSM_runAnalysis", ns)
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- list(defectCount = "y", sampleSize = "n", lotSize = "s",
                      lotNumber = "lot", covariates = character())
  options[names(assignments)] <- lapply(assignments, function(columns) {
    if (!length(columns)) return(columns)
    list(value = columns, types = as.list(rep("scale", length(columns))))
  })
  for (name in c("plotStateTimeSeries", "plotPosteriorPredictive", "plotLatestDefectRate",
                 "plotPredictorCoefficient", "mcmcDiagnosticOverviewTable", "mcmcDiagnosticReport"))
    options[[name]] <- FALSE
  options$settingsAcceptableQualityLevel <- .04
  options$settingsRejectableQualityLevel <- .06
  options$settingsAcceptanceThreshold <- .25
  options$settingsRejectionThreshold <- .15
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  fixtureData <- data.frame(y = 0, n = 0, s = 100, lot = 1)
  utils::write.csv(fixtureData, csv, row.names = FALSE)
  generations <- 0L
  visited <- 0L
  fitFixture <- function(jaspResults, dataset, options) {
    if (is.null(jaspResults[["fit"]])) {
      state <- jaspBase::createJaspState()
      state$dependOn(get(".asSSM_getFitDependencies", ns)())
      jaspResults[["fit"]] <- state
    }
    if (!is.null(jaspResults[["fit"]]$object)) return()
    generations <<- generations + 1L
    # Counts exactly at AQL=4 and RQL=6 do not belong to either strict tail.
    jaspResults[["fit"]]$object <- list(samples = list(y_pred = c(3, 4, 5, 6, 7)))
  }
  wrapper <- function(jaspResults, dataset, options) {
    original(jaspResults, dataset, options)
    cached <- jaspResults[["fit"]]$object
    jaspResults$.__enclos_env__$private$complete()
    cases <- data.frame(
      accept = c(.25, .15, .15, .20, .15, .125, .125),
      reject = c(.15, .25, .15, .25, .20, .375, .375),
      decision = c("Accept", "Reject", "Continue", "Continue", "Continue", "Reject", "Reject"),
      prefix = c("Acceptance", "Rejection", "Further sampling", "Further sampling",
                 "Further sampling", "Rejection", "Rejection"))
    percentages <- list("25%", c("15%", "25%"), "15%", c("20%", "25%"),
                        c("15%", "20%"), c("12.5%", "37.5%"), c("12.5%", "37.5%"))
    for (i in seq_len(nrow(cases))) {
      options$settingsAcceptanceThreshold <- cases$accept[i]
      options$settingsRejectionThreshold <- cases$reject[i]
      # Preserve scalar, array and integer/double formats for unchanged options.
      nativeOptions <- options
      typeNames <- names(nativeOptions)[endsWith(names(nativeOptions), ".types")]
      nativeOptions[typeNames] <- lapply(nativeOptions[typeNames], as.list)
      jaspResults$.__enclos_env__$private$changeOptions(as.character(jsonlite::toJSON(
        nativeOptions, auto_unbox = TRUE, digits = NA, null = "null", always_decimal = TRUE)))
      jaspBase:::emptyRecomputed()
      original(jaspResults, dataset, options)
      # Repeated builder calls on the same table must not append duplicate notes.
      get(".asSSM_createSummaryTable", ns)(jaspResults, dataset, options)
      get(".asSSM_createSummaryTable", ns)(jaspResults, dataset, options)
      jaspResults$.__enclos_env__$private$complete()
      result <- jsonlite::fromJSON(jaspTools:::getJsonResultsFromJaspResults(jaspResults),
                                   simplifyVector = FALSE)
      table <- result$results$summaryTable
      row <- table$data[[1L]]
      expect_equal(row$massAQL, .20)
      expect_equal(row$massRQL, .20)
      expect_identical(row$decision, paste("Consider to", cases$decision[i]))
      expect_length(table$footnotes, 1L)
      note <- table$footnotes[[1L]]$text
      expect_true(startsWith(note, cases$prefix[i]))
      for (percentage in percentages[[i]]) expect_match(note, percentage, fixed = TRUE)
      if (!(.20 %in% c(cases$accept[i], cases$reject[i])))
        expect_false(grepl("20%", note, fixed = TRUE))
      expect_false(grepl("0.2", note, fixed = TRUE))
      expect_identical(jaspResults[["fit"]]$object, cached)
      expect_equal(generations, 1L)
      visited <<- visited + 1L
    }
  }
  testthat::local_mocked_bindings(
    .asSSM_fitModel = fitFixture,
    .asSSM_reportDiagnostics = function(...) invisible(NULL),
    .asSSM_getStanModel = function(...) stop("Decision-note fixtures must not load Stan."),
    .asSSM_runAnalysis = wrapper,
    .package = "jaspAcceptanceSampling")
  result <- jaspTools::runAnalysis("BayesianSSMforAS", csv, options, view = FALSE)
  expect_identical(result$status, "complete")
  expect_equal(visited, 7L)
  expect_equal(generations, 1L)
})

# SSMSparsePrediction ----
test_that("sparse empirical support preserves dense-reference masses and lower discrete medians", {
  pmf <- getFromNamespace(".asSSM_computePredictivePmf", "jaspAcceptanceSampling")
  below <- getFromNamespace(".asSSM_computePmfMassBelow", "jaspAcceptanceSampling")
  above <- getFromNamespace(".asSSM_computePmfMassAbove", "jaspAcceptanceSampling")
  median <- getFromNamespace(".asSSM_computePmfMedian", "jaspAcceptanceSampling")
  cases <- list(
    list(draws = c(9, 2, 9, 2), s = 10, n = 0, y = 0),
    list(draws = c(6, 4, 5, 5, 4, 6, 6), s = 10, n = 8, y = 4),
    list(draws = c(0, 20, 0, 1, 20), s = 20, n = 0, y = 0),
    list(draws = rep(4, 3), s = 20, n = 20, y = 4),
    list(draws = c(0, 0), s = 0, n = 0, y = 0))
  for (case in cases) {
    actual <- pmf(case$draws, case$s, case$n, case$y)
    dense <- data.frame(defects = 0:case$s,
      prob = tabulate(case$draws + 1L, nbins = case$s + 1L) / length(case$draws))
    positive <- dense[dense$prob > 0, , drop = FALSE]
    rownames(positive) <- NULL
    expect_equal(actual, positive)
    expect_equal(median(actual), dense$defects[which(cumsum(dense$prob) >= .5)[1L]])
    expect_equal(median(actual), sort(case$draws)[ceiling(length(case$draws) / 2)])
    # Include exact integer thresholds, fractional thresholds, and both exterior tails.
    for (threshold in seq(-.5, case$s + .5, by = .5)) {
      expect_equal(below(actual, threshold), sum(dense$prob[dense$defects < threshold]))
      expect_equal(above(actual, threshold), sum(dense$prob[dense$defects > threshold]))
      expect_equal(below(actual, threshold), mean(case$draws < threshold))
      expect_equal(above(actual, threshold), mean(case$draws > threshold))
    }
  }
})

test_that("large allowed lots use memory proportional to observed predictive support", {
  pmf <- getFromNamespace(".asSSM_computePredictivePmf", "jaspAcceptanceSampling")
  below <- getFromNamespace(".asSSM_computePmfMassBelow", "jaspAcceptanceSampling")
  above <- getFromNamespace(".asSSM_computePmfMassAbove", "jaspAcceptanceSampling")
  median <- getFromNamespace(".asSSM_computePmfMedian", "jaspAcceptanceSampling")
  # Fail safely before the large case if dense allocation is accidentally restored.
  if (nrow(pmf(c(0, 1), 100, 0, 0)) != 2L)
    stop("Sparse support is required before testing the maximum allowed lot size.")
  largest <- .Machine$integer.max - 1L
  draws <- c(largest, 4L, 4L, largest - 1L)
  actual <- pmf(draws, sT = largest, nT = 4L, yT = 4L)
  expect_identical(actual$defects, c(4L, largest - 1L, largest))
  expect_equal(actual$prob, c(.5, .25, .25))
  expect_lt(as.numeric(utils::object.size(actual)), 4096)
  expect_equal(median(actual), 4)
  expect_equal(below(actual, largest), .75)
  expect_equal(above(actual, largest), 0)
  expect_equal(above(actual, largest - 1L), .25)
  census <- pmf(rep(largest - 1L, 3L), largest, largest, largest - 1L)
  expect_equal(nrow(census), 1L)
  expect_equal(census$defects, largest - 1L)
  expect_equal(census$prob, 1)
  expect_equal(median(census), largest - 1L)
})

test_that("predictive plots retain empty bins and exact weights for sparse and census support", {
  ns <- asNamespace("jaspAcceptanceSampling")
  fixture <- new.env(parent = emptyenv())
  fixture$draws <- NULL
  fitFixture <- function(jaspResults, dataset, options) {
    error <- get(".asSSM_validateInputs", ns)(dataset, options)
    if (!is.null(error)) {
      get(".asSSM_setAnalysisError", ns)(jaspResults, error)
      return()
    }
    state <- jaspBase::createJaspState()
    state$dependOn(get(".asSSM_getFitDependencies", ns)())
    jaspResults[["fit"]] <- state
    jaspResults[["fit"]]$object <- list(samples = list(y_pred = fixture$draws))
  }
  testthat::local_mocked_bindings(
    .asSSM_fitModel = fitFixture,
    .asSSM_reportDiagnostics = function(...) invisible(NULL),
    .asSSM_getStanModel = function(...) stop("Predictive plotting fixtures must not load Stan."),
    .package = "jaspAcceptanceSampling")
  options <- jaspTools::analysisOptions("BayesianSSMforAS")
  assignments <- list(defectCount = "y", sampleSize = "n", lotSize = "s",
                      lotNumber = "lot", covariates = character())
  # Specify Scale for the numeric fixture columns.
  options[names(assignments)] <- lapply(assignments, function(columns)
    if (length(columns)) list(value = columns, types = as.list(rep("scale", length(columns)))) else columns)
  for (name in c("plotStateTimeSeries", "plotLatestDefectRate", "plotPredictorCoefficient",
                 "mcmcDiagnosticOverviewTable", "mcmcDiagnosticReport"))
    options[[name]] <- FALSE
  options$plotPosteriorPredictive <- TRUE
  options$settingsAcceptableQualityLevel <- .025
  options$settingsRejectableQualityLevel <- .1
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  if (nrow(get(".asSSM_computePredictivePmf", ns)(c(0, 1), 100, 0, 0)) != 2L)
    stop("Sparse support is required before plotting the maximum allowed lot size.")
  largest <- .Machine$integer.max - 1L
  cases <- list(
    list(draws = c(2, 2, 50, 98), s = 100, n = 0, y = 0),
    list(draws = c(0, largest, largest), s = largest, n = 0, y = 0),
    list(draws = rep(7, 4), s = 100, n = 100, y = 7))
  for (case in cases) {
    fixture$draws <- case$draws
    utils::write.csv(data.frame(y = case$y, n = case$n, s = case$s, lot = 1),
                      csv, row.names = FALSE)
    result <- jaspTools::runAnalysis("BayesianSSMforAS", csv, options, view = FALSE)
    expect_identical(result$status, "complete")
    expect_null(result$results$predPlot[["error"]])
    plot <- result$state$figures[[result$results$predPlot$data]]$obj
    expect_s3_class(plot, "ggplot")
    bars <- plot$data
    expect_lte(nrow(bars), 30L)
    expect_gte(nrow(bars), 1L)
    expect_true(all(is.finite(bars$prob) & bars$prob >= 0))
    expect_true(any(bars$prob == 0))
    expect_equal(sum(bars$prob), 1)
    # Sum the raw draws independently over each rendered bar's integer support.
    built <- ggplot2::ggplot_build(plot)$data[[1L]]
    expect_true(all(is.finite(built$xmin) & is.finite(built$xmax)))
    widths <- built$xmax - built$xmin
    expect_equal(widths, round(widths))
    expect_equal(built$xmin %% 1, rep(.5, nrow(built)))
    expect_equal(built$xmax %% 1, rep(.5, nrow(built)))
    expected <- vapply(seq_len(nrow(built)), function(i)
      mean(case$draws > built$xmin[i] & case$draws < built$xmax[i]), numeric(1))
    expect_equal(bars$prob, expected)
    expect_warning(ggplot2::ggplotGrob(plot), NA)
    row <- result$results$summaryTable$data[[1L]]
    expect_equal(row$pred, sort(case$draws)[ceiling(length(case$draws) / 2)])
    expect_equal(row$massAQL, mean(case$draws < .025 * case$s))
    expect_equal(row$massRQL, mean(case$draws > .1 * case$s))
  }
})

# SSMStanWorkers ----
test_that("precompiled models retain their draws when transferred to fresh workers", {
  old <- options(jaspAcceptanceSampling.allowStanFallback = FALSE)
  on.exit(options(old), add = TRUE)
  getModel <- getFromNamespace(".asSSM_getStanModel", "jaspAcceptanceSampling")
  initialize <- getFromNamespace(".asSSM_createMixtureInitialValues", "jaspAcceptanceSampling")

  sampleModel <- function(model, dat, initial) {
    fit <- rstan::sampling(model, data = dat, init = initial,
                           chains = 1, cores = 1, chain_id = 1,
                           iter = 8, warmup = 0, algorithm = "Fixed_param",
                           seed = 42, refresh = 0)
    list(mode = fit@mode,
         draws = if (fit@mode == 0L)
           rstan::extract(fit, pars = "y_pred", permuted = FALSE, inc_warmup = FALSE)
         else NULL)
  }
  # Send only the sampler and its arguments, not the surrounding test environment.
  environment(sampleModel) <- baseenv()
  workerLogs <- vapply(c("simple", "complex"), function(name) tempfile(paste0(name, "-worker-")), character(1))
  on.exit(unlink(workerLogs), add = TRUE)

  for (name in c("simple", "complex")) {
    dat <- list(T = 3L, s = array(rep(1000L, 3), 3),
                n = array(rep(78L, 3), 3), y = array(c(1L, 5L, 8L), 3),
                prior_theta1_a = 1, prior_theta1_b = 1, prior_sigma_sd = 1)
    if (name == "complex") {
      dat$K <- 1L
      dat$X <- matrix(c(-1, 0, 1), ncol = 1)
      dat$prior_beta_scale <- 0.707
    }
    initial <- initialize(dat, 1L, predictor = name == "complex")
    model <- getModel(name)
    expected <- sampleModel(model, dat, initial)
    expect_equal(expected$mode, 0L, info = name)
    expect_identical(dim(expected$draws), c(8L, 1L, 1L), info = name)

    # Windows parallel chains start fresh R processes. Never initialize our model
    # in the worker before passing it the model created in the parent process.
    cluster <- parallel::makePSOCKcluster(1L, outfile = workerLogs[[name]])
    actual <- tryCatch({
      parallel::clusterCall(cluster, .libPaths, .libPaths())
      parallel::clusterEvalQ(cluster, {
        library(rstan)
        options(jaspAcceptanceSampling.allowStanFallback = FALSE)
        NULL
      })
      parallel::clusterCall(cluster, sampleModel, model, dat, initial)[[1L]]
    }, finally = parallel::stopCluster(cluster))
    info <- paste(name, paste(readLines(workerLogs[[name]], warn = FALSE), collapse = "\n"), sep = "\n")
    expect_equal(actual$mode, 0L, info = info)
    expect_identical(dim(actual$draws), c(8L, 1L, 1L), info = info)
    expect_equal(actual$draws, expected$draws, tolerance = 0, info = info)
  }
})
