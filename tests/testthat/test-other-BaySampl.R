context("Other: BaySampl")

# Generated from the saved JASP analyses, then reviewed for headless execution and completion checks.
# The JASP file is stored in tests/testthat/jaspfiles/other/.

test_that("BayesianSampling two-region unimodal results match", {

  # Load from JASP example file
  jaspFile <- jaspTools::examplePath("BaySampl.jasp", source = "other")
  opts <- jaspTools::analysisOptions(jaspFile)[[1]]
  dataset <- jaspTools::extractDatasetFromJASPFile(jaspFile)

  # Run analysis
  set.seed(1)
  results <- jaspTools::runAnalysis("BayesianSampling", dataset, opts, view = FALSE)
  expect_identical(results$status, "complete")
  inference <- results[["results"]][["infContainer"]][["collection"]]
  planning <- results[["results"]][["planContainer"]][["collection"]]

  plotName <- inference[["infContainer_distPlotPosterior"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-1_posterior-distribution")

  snapshotTableNode <- inference[["infContainer_inferenceDecisionTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "bayesian-sampling-two-region-unimodal-inference-decision")

  plotName <- inference[["infContainer_ppdPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-2_posterior-predictive-distribution")

  plotName <- planning[["planContainer_distPlotPrior"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-3_prior-distribution")

  snapshotTableNode <- planning[["planContainer_planTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "bayesian-sampling-two-region-unimodal-plan")

  snapshotTableNode <- planning[["planContainer_threeBFTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "bayesian-sampling-two-region-unimodal-three-bf")

})

test_that("BayesianSampling three-region unrestricted results match", {

  # Load from JASP example file
  jaspFile <- jaspTools::examplePath("BaySampl.jasp", source = "other")
  opts <- jaspTools::analysisOptions(jaspFile)[[2]]
  dataset <- jaspTools::extractDatasetFromJASPFile(jaspFile)

  # Run analysis
  set.seed(1)
  results <- jaspTools::runAnalysis("BayesianSampling", dataset, opts, view = FALSE)
  expect_identical(results$status, "complete")
  inference <- results[["results"]][["infContainer"]][["collection"]]
  planning <- results[["results"]][["planContainer"]][["collection"]]

  plotName <- inference[["infContainer_distPlotPosterior"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-2_figure-1_posterior-distribution")

  snapshotTableNode <- inference[["infContainer_inferenceDecisionTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "bayesian-sampling-three-region-unrestricted-inference-decision")

  plotName <- inference[["infContainer_ppdPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-2_figure-2_posterior-predictive-distribution")

  plotName <- planning[["planContainer_distPlotPrior"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-2_figure-3_prior-distribution")

  snapshotTableNode <- planning[["planContainer_planTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "bayesian-sampling-three-region-unrestricted-plan")

  snapshotTableNode <- planning[["planContainer_threeBFTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "bayesian-sampling-three-region-unrestricted-three-bf")

})

