library(testthat)

# computeCcwDiagnostics() (contract section 12.5), split from test-integration-designChoices.R so that the
# files run in parallel. The helpers are in helper-designChoices.R.

# The data, clones and diagnostics (with the messages of computeCcwDiagnostics()) that the tests below
# share, computed once: each computeCcwDiagnostics() call weights the clones and computes the balance of
# 16 variants. The tests do not change or close them.
sharedDiagnostics <- local({
  shared <- NULL
  function() {
    if (is.null(shared)) {
      data <- simulateCloneCensorWeightData(n = 300, maxDays = 60, graceEnd = 7, seed = 8)
      clones <- designClones(data)
      messages <- capture_messages(diagnostics <- computeCcwDiagnostics(clones, data, designArgs(), numberOfGroups = 5, strataCovariateIds = 1001))
      shared <<- list(data = data, clones = clones, messages = messages, diagnostics = diagnostics)
    }
    return(shared)
  }
})

# Evaluates `expr` until it emits a message that contains `text`, and returns that message; NULL when
# `expr` finishes without one.
firstMessageWith <- function(expr, text) {
  return(tryCatch(
    withCallingHandlers(
      {
        expr
        NULL
      },
      message = function(m) {
        if (grepl(text, conditionMessage(m), fixed = TRUE)) {
          signalCondition(structure(class = c("firstMessageWith", "condition"), list(message = conditionMessage(m), call = NULL)))
        }
        invokeRestart("muffleMessage")
      }
    ),
    firstMessageWith = function(condition) conditionMessage(condition)
  ))
}

test_that("computeCcwDiagnostics compares postGraceModel, covariateTimeInteraction, initiateWithinModel and graceRegime choices", {
  shared <- sharedDiagnostics()
  data <- shared$data
  clones <- shared$clones
  # Four models are fit: the binary model at G, that of the persons untreated at G (graceRegime =
  # "naturalGrace"), and the hazard model through G with each interaction setting, shared by both
  # strategies with initiateWithinModel = "hazard" (under both regimes):
  messages <- shared$messages
  diagnostics <- shared$diagnostics
  expect_equal(sum(grepl("^Fitting", messages)), 4)
  expect_s3_class(diagnostics, "CcwDiagnostics")
  expect_equal(diagnostics$variants$postGraceModel, rep(c("hazard", "binary"), 8))
  expect_equal(diagnostics$variants$covariateTimeInteraction, rep(c("day0", "day0", "none", "none"), 4))
  expect_equal(diagnostics$variants$initiateWithinModel, rep(rep(c("binary", "hazard"), each = 4), 2))
  expect_equal(diagnostics$variants$graceRegime, rep(c("binaryAtG", "naturalGrace"), each = 8))
  expect_equal(diagnostics$variants$specified, c(TRUE, rep(FALSE, 15)))
  expect_equal(diagnostics$variants$variant[1], "postGraceModel = hazard, covariateTimeInteraction = day0, initiateWithinModel = binary, graceRegime = binaryAtG")
  expect_equal(diagnostics$balance$variant, diagnostics$variants$variant)
  expect_equal(colnames(diagnostics$balance), c("variant", "covariates", "maxAbsStdDiffBefore", "maxAbsStdDiffAfter", "aboveThresholdBefore", "aboveThresholdAfter"))
  expect_equal(sort(unique(diagnostics$weightSummary$variant)), sort(diagnostics$variants$variant))
  # The hazard model with each interaction setting and the binary model once per strategy:
  overall <- diagnostics$calibration[diagnostics$calibration$grouping == "overall", ]
  expect_equal(
    paste(overall$strategyId, overall$model, overall$covariateTimeInteraction, overall$graceRegime),
    c(
      "1 binary NA binaryAtG", "2 hazard day0 NA", "2 binary NA NA", "2 hazard none NA", "1 hazard day0 binaryAtG", "1 hazard none binaryAtG",
      "1 binary NA naturalGrace", "1 hazard day0 naturalGrace", "1 hazard none naturalGrace"
    )
  )
  expect_true(any(diagnostics$calibration$grouping == "covariate"))
  expect_s3_class(diagnostics$gracePeriodSelection, "CcwGracePeriodSelection")
  expect_s3_class(diagnostics$positivity, "CcwPositivity")
  # Positivity of both models of each strategy, for the specified interaction setting:
  expect_equal(
    paste(diagnostics$positivity$strategyId, diagnostics$positivity$model, diagnostics$positivity$graceRegime),
    c("1 binary binaryAtG", "1 hazard binaryAtG", "1 binary naturalGrace", "1 hazard naturalGrace", "2 hazard NA", "2 binary NA")
  )
  predictions <- attr(diagnostics$positivity, "predictions")
  expect_equal(nrow(unique(predictions[, c("strategyId", "model", "graceRegime")])), 6)
  expect_false(anyDuplicated(predictions[, c("strategyId", "model", "graceRegime", "rowId")]) > 0)
  expect_null(diagnostics$sensitivity)
  expect_output(print(diagnostics), "Clone-censor-weight diagnostics")

  # Each variant's models equal a direct fit with its settings:
  hazard <- suppressMessages(fitCensoringModels(clones, data, designArgs()))
  fits <- .censoringFitsFromModels(suppressMessages(fitCensoringModels(clones, data, designArgs(postGraceModel = "binary"))))
  messages <- capture_messages(fromFits <- .fitCensoringModelsWithFits(clones, data, designArgs(), fits = fits)$models)
  expect_false(any(grepl("^Fitting", messages)))
  # (The order of the interaction coefficients can differ between fits of the same model.)
  sortCoefficients <- function(models) {
    lapply(models, function(model) {
      model$coefficients <- model$coefficients[order(names(model$coefficients))]
      model
    })
  }
  expect_equal(sortCoefficients(fromFits), sortCoefficients(hazard))
  expect_equal(attr(fromFits, "metaData"), attr(hazard, "metaData"))
  # The specified variant's balance equals computeCovariateBalance() on its weights:
  weighted <- suppressMessages(computeCensoringWeights(clones, hazard))
  balance <- suppressMessages(computeCovariateBalance(weighted, data))
  close(weighted)
  expect_equal(diagnostics$balance$maxAbsStdDiffAfter[1], max(abs(balance$afterMatchingStdDiff), na.rm = TRUE))
  expect_equal(diagnostics$balance$aboveThresholdAfter[1], sum(abs(balance$afterMatchingStdDiff) > 0.1, na.rm = TRUE))
})

test_that("computeCcwDiagnostics with the Cox hazard model compares fewer choices, and adds the sensitivity analysis", {
  # Full tier: another computeCcwDiagnostics() call, with the sensitivity analysis. The default tier
  # runs sensitivity = TRUE on the smaller design of the last test, and the Cox grid with the Cox models
  # given below.
  skipUnlessFullTests()
  shared <- sharedDiagnostics()
  data <- shared$data
  clones <- shared$clones
  withSensitivity <- suppressMessages(computeCcwDiagnostics(
    clones, data, designArgs(hazardModelType = "cox"),
    numberOfGroups = 5, sensitivity = TRUE,
    fitOutcomeModelArgs = createFitOutcomeModelArgs(modelType = "km", horizons = 30)
  ))
  # The Cox model has no interactions, so only postGraceModel, initiateWithinModel and graceRegime vary:
  expect_equal(withSensitivity$variants$covariateTimeInteraction, rep("none", 8))
  expect_equal(withSensitivity$variants$initiateWithinModel, rep(c("binary", "binary", "hazard", "hazard"), 2))
  expect_s3_class(withSensitivity$sensitivity, "CcwSensitivity")
  expect_output(print(withSensitivity), "Estimates under the specified settings")
})

test_that("computeCcwDiagnostics reuses given censoring models and fits only the ones it lacks", {
  shared <- sharedDiagnostics()
  data <- shared$data
  clones <- shared$clones
  args <- designArgs()
  models <- suppressMessages(fitCensoringModels(clones, data, args))
  messages <- capture_messages(reused <- computeCcwDiagnostics(clones, data, args, numberOfGroups = 5, strataCovariateIds = 1001, censoringModels = models))
  # The specified variant's models (the binary model at G and the hazard model with "day0") are not
  # refit; the binary model at G also serves postGraceModel = "binary", and the hazard model through G
  # initiateWithinModel = "hazard" (under both regimes). Only the hazard model without interactions and
  # the binary model of graceRegime = "naturalGrace" are fit:
  fitting <- grep("^Fitting", messages, value = TRUE)
  expect_length(fitting, 2)
  expect_match(fitting[1], "logistic initiation hazard model through day 7 for strategy 2")
  expect_match(fitting[2], "binary censoring model at day 7 of the persons who have not started before day 7 for strategy 1")
  expect_true(any(grepl("^Reusing the fitted binary censoring model at day 7 for strategy 1", messages)))
  # The same diagnostics as without the models:
  fresh <- shared$diagnostics
  expect_equal(reused$variants, fresh$variants)
  expect_equal(reused$balance, fresh$balance)
  expect_equal(reused$calibration, fresh$calibration)
  expect_equal(reused$weightSummary, fresh$weightSummary)
  expect_equal(reused$positivity, fresh$positivity)
  expect_equal(reused$gracePeriodSelection, fresh$gracePeriodSelection)
  # Models fit with other settings are refit, with a message (which comes before any model is fit; the
  # full tier runs the call to the end):
  expect_match(
    firstMessageWith(computeCcwDiagnostics(clones, data, designArgs(useCovariates = FALSE), numberOfGroups = 5, censoringModels = models), "fit with other settings"),
    "fit with other settings than fitCensoringModelsArgs"
  )
  expect_error(computeCcwDiagnostics(clones, data, args, censoringModels = list()), "CcwCensoringModels")
})

test_that("computeCcwDiagnostics takes the specified settings from Cox models given, and compares fewer choices with them", {
  # The light form of the next test (and of the Cox grid of the test with the sensitivity analysis):
  # Cox hazard models give 8 variants rather than 16.
  shared <- sharedDiagnostics()
  data <- shared$data
  clones <- shared$clones
  cox <- suppressMessages(fitCensoringModels(clones, data, designArgs(hazardModelType = "cox", initiateWithinModel = "hazard")))
  # Without fitCensoringModelsArgs, the specified settings are those of the models:
  messages <- capture_messages(fromModels <- computeCcwDiagnostics(clones, data, numberOfGroups = 5, censoringModels = cox))
  variants <- fromModels$variants
  specified <- variants[variants$specified, ]
  expect_equal(nrow(specified), 1)
  expect_equal(c(specified$postGraceModel, specified$covariateTimeInteraction, specified$initiateWithinModel, specified$graceRegime), c("hazard", "none", "hazard", "binaryAtG"))
  expect_equal(variants$variant[1], specified$variant)
  # The Cox model has no interactions, so only postGraceModel, initiateWithinModel and graceRegime vary:
  expect_equal(variants$covariateTimeInteraction, rep("none", 8))
  expect_equal(nrow(unique(variants[, c("postGraceModel", "initiateWithinModel", "graceRegime")])), 8)
  # The hazard models are reused; only the binary models at G of strategy 1 (of both regimes) are fit:
  fitting <- grep("^Fitting", messages, value = TRUE)
  expect_length(fitting, 2)
  expect_match(fitting[1], "binary censoring model at day 7 for strategy 1")
  expect_match(fitting[2], "binary censoring model at day 7 of the persons who have not started before day 7 for strategy 1")
  expect_true(any(grepl("^Reusing the fitted cox initiation hazard model through day 7 for strategy 1", messages)))
})

test_that("computeCcwDiagnostics takes the specified settings from the models given, and refits only the models whose settings differ", {
  # Full tier: three more computeCcwDiagnostics() calls of 16 variants each (the test above is the
  # light form of the first).
  skipUnlessFullTests()
  shared <- sharedDiagnostics()
  data <- shared$data
  clones <- shared$clones
  fresh <- shared$diagnostics
  args <- designArgs()
  models <- suppressMessages(fitCensoringModels(clones, data, args))
  # Without fitCensoringModelsArgs, the specified settings are those of the models:
  other <- suppressMessages(fitCensoringModels(clones, data, designArgs(covariateTimeInteraction = "none", initiateWithinModel = "hazard")))
  messages <- capture_messages(fromModels <- computeCcwDiagnostics(clones, data, numberOfGroups = 5, censoringModels = other))
  specified <- fromModels$variants[fromModels$variants$specified, ]
  expect_equal(c(specified$postGraceModel, specified$covariateTimeInteraction, specified$initiateWithinModel), c("hazard", "none", "hazard"))
  expect_equal(fromModels$variants$variant[1], specified$variant)
  # The hazard model without interactions is reused; the binary models at G (of both regimes) and the
  # hazard model with "day0" are fit:
  expect_equal(sum(grepl("^Fitting", messages)), 3)
  # Models fit with other settings are refit, with a message:
  expect_message(
    computeCcwDiagnostics(clones, data, designArgs(useCovariates = FALSE), numberOfGroups = 5, censoringModels = models),
    "fit with other settings than fitCensoringModelsArgs"
  )
  # The binary model at G does not depend on the hazard model's settings, so with only timeBasis
  # different it is reused and the two hazard models are fit again:
  weekly <- suppressMessages(fitCensoringModels(clones, data, designArgs(timeBasis = createTimeBasis(intervalLength = 7))))
  messages <- capture_messages(fromWeekly <- computeCcwDiagnostics(clones, data, args, numberOfGroups = 5, censoringModels = weekly))
  expect_true(any(grepl("fit with other settings than fitCensoringModelsArgs", messages)))
  expect_true(any(grepl("^Reusing the fitted binary censoring model at day 7 for strategy 1", messages)))
  expect_equal(sum(grepl("^Fitting", messages)), 3)
  expect_false(any(grepl("^Fitting binary censoring model at day 7 for strategy", messages)))
  expect_equal(fromWeekly$weightSummary, fresh$weightSummary)
})

test_that("computeCcwDiagnostics compares choices that give the same models once", {
  data <- simulateCloneCensorWeightData(n = 300, maxDays = 60, graceEnd = 7, seed = 10)
  population <- suppressMessages(createStudyPopulation(
    cloneCensorWeightData = data,
    outcomeId = 3,
    createStudyPopulationArgs = CohortMethod::createCreateStudyPopulationArgs(riskWindowStart = 0, riskWindowEnd = 60, endAnchor = "cohort start")
  ))
  strategies <- list(
    createTreatmentStrategy(1, "Initiate within 7 days", "initiateWithin", graceEnd = 7),
    createTreatmentStrategy(2, "Initiate within 14 days", "initiateWithin", graceEnd = 14)
  )
  clones <- suppressMessages(createClones(population, data, createCreateClonesArgs(strategies = strategies)))
  on.exit({
    close(clones)
    close(data)
  })
  diagnostics <- suppressMessages(computeCcwDiagnostics(
    clones, data, designArgs(),
    numberOfGroups = 5, sensitivity = TRUE,
    fitOutcomeModelArgs = createFitOutcomeModelArgs(modelType = "km", horizons = 30)
  ))
  expect_s3_class(diagnostics$sensitivity, "CcwSensitivity")
  expect_output(print(diagnostics), "Estimates under the specified settings")
  # With initiateWithinModel = "binary" no hazard model is used, so the interaction settings give the
  # same models:
  expect_equal(diagnostics$variants$initiateWithinModel, rep(c("binary", "hazard", "hazard"), 2))
  expect_equal(diagnostics$variants$covariateTimeInteraction, rep(c("day0", "day0", "none"), 2))
  expect_equal(diagnostics$variants$graceRegime, rep(c("binaryAtG", "naturalGrace"), each = 3))
  expect_equal(diagnostics$variants$specified, c(TRUE, rep(FALSE, 5)))
  expect_equal(diagnostics$balance$variant, diagnostics$variants$variant)
  overall <- diagnostics$calibration[diagnostics$calibration$grouping == "overall", ]
  expect_equal(
    paste(overall$strategyId, overall$model, overall$covariateTimeInteraction, overall$graceRegime),
    paste(c("1 binary NA", "2 binary NA", "1 hazard day0", "2 hazard day0", "1 hazard none", "2 hazard none"), rep(c("binaryAtG", "naturalGrace"), each = 6))
  )
})

test_that("computeCcwDiagnostics gives the choices whose hazard models have no interaction columns one set of weights, balance and calibration", {
  data <- simulateCloneCensorWeightData(n = 300, maxDays = 60, graceEnd = 7, seed = 10)
  population <- suppressMessages(createStudyPopulation(
    cloneCensorWeightData = data,
    outcomeId = 3,
    createStudyPopulationArgs = CohortMethod::createCreateStudyPopulationArgs(riskWindowStart = 0, riskWindowEnd = 60, endAnchor = "cohort start")
  ))
  strategies <- list(
    createTreatmentStrategy(1, "Initiate within 7 days", "initiateWithin", graceEnd = 7),
    createTreatmentStrategy(2, "Initiate within 14 days", "initiateWithin", graceEnd = 14)
  )
  clones <- suppressMessages(createClones(population, data, createCreateClonesArgs(strategies = strategies)))
  on.exit({
    close(clones)
    close(data)
  })
  # With 15-day intervals both grace periods are one interval, so "day0" leaves out its interaction
  # column: the given hazard models are also the models of "none", which are not fit.
  args <- designArgs(timeBasis = createTimeBasis(intervalLength = 15), initiateWithinModel = "hazard")
  models <- suppressMessages(fitCensoringModels(clones, data, args))
  messages <- capture_messages(diagnostics <- computeCcwDiagnostics(clones, data, args, numberOfGroups = 2, censoringModels = models))
  expect_false(any(grepl("^Fitting logistic initiation hazard model", messages)))
  none <- grepl("covariateTimeInteraction = none", diagnostics$variants$variant)
  expect_gt(sum(none), 0)
  expect_equal(sum(grepl("so its weights, balance and calibration are too", messages, fixed = TRUE)), sum(none))
  # The rows of each "none" choice are those of its "day0" choice:
  rowsOf <- function(table, interaction) {
    rows <- as.data.frame(table[grepl(sprintf("covariateTimeInteraction = %s", interaction), table$variant), ])
    rows$variant <- sub(sprintf("covariateTimeInteraction = %s", interaction), "", rows$variant)
    rows <- rows[rows$variant %in% sub("covariateTimeInteraction = none", "", diagnostics$variants$variant[none]), ]
    rows <- rows[order(rows$variant), ]
    rownames(rows) <- NULL
    return(rows)
  }
  expect_identical(rowsOf(diagnostics$weightSummary, "none"), rowsOf(diagnostics$weightSummary, "day0"))
  expect_identical(rowsOf(diagnostics$balance, "none"), rowsOf(diagnostics$balance, "day0"))
  hazard <- as.data.frame(diagnostics$calibration[diagnostics$calibration$model == "hazard", ])
  hazard <- hazard[order(hazard$covariateTimeInteraction, hazard$strategyId, hazard$graceRegime, hazard$grouping, hazard$covariateId, hazard$group), ]
  byInteraction <- lapply(split(hazard[, setdiff(names(hazard), "covariateTimeInteraction")], hazard$covariateTimeInteraction), function(rows) {
    rownames(rows) <- NULL
    return(rows)
  })
  expect_named(byInteraction, c("day0", "none"))
  expect_identical(byInteraction$none, byInteraction$day0)
})

test_that("The fits of the Cox hazard model are shared between settings of the pooled logistic one", {
  key <- function(...) .censoringFitKey("hazard", "treatment", 7L, NULL, createFitCensoringModelsArgs(...)$toList())
  expect_identical(
    key(hazardModelType = "cox", covariateTimeInteraction = "none"),
    key(hazardModelType = "cox", covariateTimeInteraction = "none", timeBasis = createTimeBasis(intervalLength = 7))
  )
  expect_false(identical(key(covariateTimeInteraction = "none"), key(covariateTimeInteraction = "none", timeBasis = createTimeBasis(intervalLength = 7))))
})

test_that("With time-varying covariates in the data, computeCcwDiagnostics adds the choice with the other value of useTimeVaryingCovariates (plan T10)", {
  # Two initiateWithin strategies with natural grace; 21-day intervals leave out initiateWithinModel =
  # "hazard" with natural grace (.checkInitiateWithinHazardGrid()), so that few choices are compared:
  fixture <- m5TvClones(list(
    createTreatmentStrategy(1, "Initiate within 7 days", "initiateWithin", graceEnd = 7),
    createTreatmentStrategy(2, "Initiate within 14 days", "initiateWithin", graceEnd = 14)
  ))
  on.exit({
    close(fixture$clones)
    close(fixture$data)
  })
  args <- designArgs(graceRegime = "naturalGrace", timeBasis = createTimeBasis(intervalLength = 21), useTimeVaryingCovariates = TRUE)
  # (Nobody with the onset starts on day 7 or day 14, which the warnings say.)
  models <- suppressWarnings(suppressMessages(fitCensoringModels(fixture$clones, fixture$data, args)))
  diagnostics <- suppressWarnings(suppressMessages(computeCcwDiagnostics(fixture$clones, fixture$data, args, numberOfGroups = 3, censoringModels = models)))
  # initiateWithinModel = "hazard" with graceRegime = "binaryAtG", which the grid allows, cannot use the
  # time-varying covariates, so it is left out; the last choice is the specified one with them off:
  variants <- diagnostics$variants
  expect_equal(colnames(variants), c("variant", "postGraceModel", "covariateTimeInteraction", "initiateWithinModel", "graceRegime", "useTimeVaryingCovariates", "specified"))
  expect_equal(variants$initiateWithinModel, rep("binary", 3))
  expect_equal(variants$graceRegime, c("naturalGrace", "binaryAtG", "naturalGrace"))
  expect_equal(variants$useTimeVaryingCovariates, c(TRUE, TRUE, FALSE))
  expect_equal(variants$specified, c(TRUE, FALSE, FALSE))
  expect_match(variants$variant[3], "graceRegime = naturalGrace, useTimeVaryingCovariates = FALSE$")
  # Calibration and positivity rows for both values of the switch:
  overall <- diagnostics$calibration[diagnostics$calibration$grouping == "overall", ]
  expect_equal(
    paste(overall$strategyId, overall$graceRegime, overall$useTimeVaryingCovariates),
    c("1 naturalGrace TRUE", "2 naturalGrace TRUE", "1 binaryAtG TRUE", "2 binaryAtG TRUE", "1 naturalGrace FALSE", "2 naturalGrace FALSE")
  )
  positivity <- diagnostics$positivity
  expect_equal(
    paste(positivity$strategyId, positivity$graceRegime, positivity$useTimeVaryingCovariates),
    c("1 naturalGrace TRUE", "1 binaryAtG TRUE", "1 naturalGrace FALSE", "2 naturalGrace TRUE", "2 binaryAtG TRUE", "2 naturalGrace FALSE")
  )
  expect_setequal(attr(positivity, "predictions")$useTimeVaryingCovariates, c(TRUE, FALSE))
  # The time-varying balance of the specified choice is that of the models given:
  balance <- diagnostics$timeVaryingBalance
  expect_equal(unique(balance$useTimeVaryingCovariates), c(TRUE, FALSE))
  plain <- function(x) {
    x <- as.data.frame(x)
    attr(x, "strategyLabels") <- NULL
    return(x)
  }
  expect_equal(plain(balance[balance$useTimeVaryingCovariates, -1]), plain(computeTimeVaryingBalance(models, fixture$data)))
  expect_output(print(diagnostics), "Time-varying covariates, largest absolute standardized difference")
})
