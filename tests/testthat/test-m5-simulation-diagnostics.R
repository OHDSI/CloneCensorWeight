library(testthat)

test_that("computeMdrr equals CohortMethod::computeMdrr and the Schoenfeld formula on the clones", {
  data <- simulateCloneCensorWeightData(n = 200, graceEnd = 30, seed = 1)
  on.exit(close(data))
  for (riskStart in 0:1) {
    reference <- m5ReferenceClones(data, graceEnd = 30, riskStart = riskStart)
    ccwClones <- .createCcwClones(reference$persons, reference$clones, reference$metaData)
    clones <- reference$clones
    population <- data.frame(
      personSeqId = clones$personSeqId,
      treatment = as.integer(clones$strategyId == 1),
      outcomeCount = clones$outcomeCount,
      timeAtRisk = clones$survivalTime
    )
    for (twoSided in c(TRUE, FALSE)) {
      for (modelType in c("cox", "logistic")) {
        mdrr <- computeMdrr(ccwClones, alpha = 0.1, power = 0.9, twoSided = twoSided, modelType = modelType)
        expected <- CohortMethod::computeMdrr(population, alpha = 0.1, power = 0.9, twoSided = twoSided, modelType = modelType)
        expect_equal(mdrr, expected)
      }
    }

    mdrr <- computeMdrr(ccwClones)
    events <- sum(clones$outcomeCount)
    pTarget <- mean(clones$strategyId == 1)
    expect_gt(events, 0)
    expect_equal(mdrr$mdrr, exp(sqrt((stats::qnorm(0.8) + stats::qnorm(0.975))^2 / (events * pTarget * (1 - pTarget)))), tolerance = 1e-12)
    expect_equal(mdrr$se, 1 / sqrt(events * pTarget * (1 - pTarget)), tolerance = 1e-12)
    expect_equal(mdrr$targetPersons, length(unique(clones$personSeqId[clones$strategyId == 1])))
    expect_equal(mdrr$comparatorExposures, sum(clones$strategyId == 2))
    expect_equal(mdrr$targetDays, sum(clones$survivalTime[clones$strategyId == 1]))
    expect_equal(mdrr$totalOutcomes, events)
    close(ccwClones)
  }
})

test_that("computeMdrr accepts weighted clones and ignores the weights", {
  data <- simulateCloneCensorWeightData(n = 200, graceEnd = 30, seed = 2)
  on.exit(close(data))
  fixture <- m5WeightedClones(data, graceEnd = 30, riskStart = 0)
  on.exit(close(fixture$ccwClones), add = TRUE)
  reference <- m5ReferenceClones(data, graceEnd = 30, riskStart = 0)
  unweighted <- .createCcwClones(reference$persons, reference$clones, reference$metaData)
  on.exit(close(unweighted), add = TRUE)
  expect_equal(computeMdrr(fixture$ccwClones), computeMdrr(unweighted))
  expect_error(computeMdrr(data), "CcwClones")
})

test_that("the attrition of clones works with CohortMethod's attrition functions", {
  data <- simulateCloneCensorWeightData(n = 200, graceEnd = 30, seed = 1)
  on.exit(close(data))
  reference <- m5ReferenceClones(data, graceEnd = 30, riskStart = 1)
  ccwClones <- .createCcwClones(reference$persons, reference$clones, reference$metaData)
  on.exit(close(ccwClones), add = TRUE)
  expect_equal(CohortMethod::getAttritionTable(ccwClones), reference$metaData$attrition)
  expect_equal(CohortMethod::getAttritionTable(data), attr(data, "metaData")$attrition)
  skip_if_not_installed("ggplot2")
  diagram <- CohortMethod::drawAttritionDiagram(ccwClones, targetLabel = "Initiate", comparatorLabel = "Defer")
  expect_s3_class(diagram, "ggplot")
})

test_that("getAttritionTable and drawAttritionDiagram are re-exported from CohortMethod", {
  # The re-exports take effect once NAMESPACE is regenerated with devtools::document().
  skip_if_not("getAttritionTable" %in% getNamespaceExports("CloneCensorWeight"), "NAMESPACE not yet regenerated")
  expect_identical(getAttritionTable, CohortMethod::getAttritionTable)
  expect_identical(drawAttritionDiagram, CohortMethod::drawAttritionDiagram)
})

# The data with the simulator's time-varying confounder, their clones and censoring models with
# time-varying covariates that the tests of plan T9 share, computed once (the tests do not change or
# close them).
tvShared <- local({
  shared <- NULL
  function() {
    if (is.null(shared)) {
      fixture <- m5TvClones(list(
        createTreatmentStrategy(1, "Initiate within 7 days", "initiateWithin", graceEnd = 7),
        createTreatmentStrategy(2, "Never", "neverInitiate")
      ))
      args <- createFitCensoringModelsArgs(prior = Cyclops::createPrior("laplace", exclude = c(0), variance = 1), covariateTimeInteraction = "none", graceRegime = "naturalGrace", useTimeVaryingCovariates = TRUE)
      # (Nobody with the onset starts on day 7, which a warning says.)
      fixture$models <- suppressWarnings(suppressMessages(fitCensoringModels(fixture$clones, fixture$data, args)))
      fixture$args <- args
      shared <<- fixture
    }
    return(shared)
  }
})

test_that("With time-varying covariates, positivity holds their value after the last day at risk, and the survival does not depend on the blocks (plan T9)", {
  fixture <- tvShared()
  models <- fixture$models
  positivity <- computePositivity(fixture$clones, models)
  # 1 - S(20) of the neverInitiate model by hand, with L(k) read from the data and held at its value of
  # the person's last day at risk after it:
  model <- models[[2]]
  rowIds <- model$predictions$rowId
  part <- model$predictions$linearPredictor + model$coefficients[["1003"]] * m5TvValues(model, fixture$data, rowIds)
  hazard <- plogis(part + rep(model$intervals$baseline, each = length(rowIds)))
  predictions <- attr(positivity, "predictions")
  predictions <- predictions[predictions$strategyId == 2, ]
  expect_equal(predictions$probability[match(rowIds, predictions$rowId)], 1 - apply(1 - hazard, 1, prod), tolerance = 1e-10)
  # The levels of the time-varying covariates of both models (the hazard model's and the binary model's
  # at G):
  levels <- attr(positivity, "timeVarying")
  expect_equal(paste(levels$strategyId, levels$model, levels$level), c("1 binary nonZero", "1 binary zero", "2 hazard nonZero", "2 hazard zero"))
  expect_equal(levels$atRisk[3:4], model$timeVarying$diagnostics$levels$personIntervals)

  # One block or several give identical survival, also with "interval" interactions:
  args <- fixture$args$clone(deep = TRUE)
  args$covariateTimeInteraction <- "interval"
  interval <- suppressWarnings(suppressMessages(fitCensoringModels(fixture$clones, fixture$data, args)))[[2]]
  expect_gt(nrow(interval$interactions$predictions), 0)
  expect_identical(.computeHazardSurvival(interval, rowIds, 20, blockSize = 7), .computeHazardSurvival(interval, rowIds, 20))
})

test_that("computeTimeVaryingBalance gives the weighted means and standardized differences by hand (plan T9)", {
  fixture <- tvShared()
  models <- fixture$models
  balance <- computeTimeVaryingBalance(models, fixture$data, dayBandStarts = c(0, 3, 10))
  handRow <- function(value, atRisk, followers, weightAtRisk, weightFollowers) {
    moments <- function(x, w) c(sum(w * x) / sum(w), sum(w * x^2) / sum(w) - (sum(w * x) / sum(w))^2)
    before <- rbind(moments(value[atRisk], rep(1, sum(atRisk))), moments(value[followers], rep(1, sum(followers))))
    after <- rbind(moments(value[atRisk], weightAtRisk[atRisk]), moments(value[followers], weightFollowers[followers]))
    data.frame(
      meanBeforeAtRisk = before[1, 1], meanBeforeFollowers = before[2, 1], meanAfterAtRisk = after[1, 1], meanAfterFollowers = after[2, 1],
      stdDiffBefore = (before[2, 1] - before[1, 1]) / sqrt((before[1, 2] + before[2, 2]) / 2),
      stdDiffAfter = (after[2, 1] - after[1, 1]) / sqrt((after[1, 2] + after[2, 2]) / 2)
    )
  }
  # The neverInitiate hazard model: the persons at risk on day k weighted 1 / S(k - 1) and those who do not
  # start that day weighted 1 / S(k), over days 0-2, 3-9 and 10-20:
  model <- models[[2]]
  fit <- model$predictions[model$predictions$inFit, ]
  values <- m5TvValues(model, fixture$data, fit$rowId)
  hazard <- plogis(fit$linearPredictor + model$coefficients[["1003"]] * values + rep(model$intervals$baseline, each = nrow(fit)))
  survival <- t(apply(1 - hazard, 1, cumprod))
  day <- col(hazard) - 1L
  atRisk <- day <= fit$lastDay
  followers <- atRisk & !(day == fit$lastDay & fit$y == 1)
  band <- findInterval(day, c(0, 3, 10))
  hand <- do.call(rbind, lapply(1:3, function(b) {
    cbind(
      data.frame(
        personsAtRisk = sum(apply(atRisk & band == b, 1, any)), personDaysFollowers = sum(followers & band == b),
        personsNonZeroAtRisk = sum(apply(atRisk & band == b & values != 0, 1, any)), personsNonZeroFollowers = sum(apply(followers & band == b & values != 0, 1, any))
      ),
      handRow(values, atRisk & band == b, followers & band == b, 1 / cbind(1, survival[, -ncol(survival)]), 1 / survival)
    )
  }))
  actual <- as.data.frame(as.list(balance[balance$strategyId == 2, colnames(hand)]))
  expect_equal(balance$dayBandStart[balance$strategyId == 2], c(0L, 3L, 10L))
  expect_equal(actual, hand, tolerance = 1e-10)
  # The natural-grace binary model at G: the persons who reach day 7 untreated, and those of them who
  # start that day weighted 1 / p, with L(7):
  binary <- models[[1]]$predictions
  rows <- dplyr::collect(fixture$data$timeVaryingCovariates)
  value <- as.numeric(binary$rowId %in% rows$rowId[rows$startDay <= 7])
  atG <- as.data.frame(as.list(balance[balance$strategyId == 1, colnames(hand)[-(1:4)]]))
  expect_equal(atG, handRow(value, rep(TRUE, nrow(binary)), binary$y == 1, rep(1, nrow(binary)), 1 / binary$propensityScore), tolerance = 1e-10)
  expect_equal(c(balance$personsNonZeroAtRisk[balance$strategyId == 1], balance$personsNonZeroFollowers[balance$strategyId == 1]), c(sum(value), sum(value[binary$y == 1])))
  expect_equal(balance$model[balance$strategyId == 1], "binary")
  expect_output(print(balance), "largest absolute standardized difference")
  plain <- simulateCloneCensorWeightData(n = 20, seed = 1)
  on.exit(close(plain), add = TRUE)
  expect_error(computeTimeVaryingBalance(models, plain), "no time-varying covariates")
})

test_that("With time-varying covariates and the data, the grace-period selection check is stratified by their value on each day, within groups of the baseline part", {
  data <- simulateCloneCensorWeightData(
    n = 300, maxDays = 10, graceEnd = 7, initiationHazard = 0.1, outcomeHazard = 0.03, seed = 2,
    timeVaryingConfounder = list(onsetHazard = 0.08, initiationCoefficient = -1, outcomeCoefficient = 1)
  )
  on.exit(close(data))
  population <- suppressMessages(createStudyPopulation(data, outcomeId = 3, createStudyPopulationArgs = CohortMethod::createCreateStudyPopulationArgs(riskWindowEnd = 10, endAnchor = "cohort start")))
  clones <- suppressMessages(createClones(population, data, createCreateClonesArgs(strategies = list(
    createTreatmentStrategy(1, "Defer", "notInitiateWithin", graceEnd = 7),
    createTreatmentStrategy(2, "Never", "neverInitiate")
  ))))
  on.exit(close(clones), add = TRUE)
  args <- createFitCensoringModelsArgs(prior = Cyclops::createPrior("none"), covariateTimeInteraction = "none", useTimeVaryingCovariates = TRUE)
  models <- suppressWarnings(suppressMessages(fitCensoringModels(clones, data, args)))
  # By hand: the person-days 1..lastDay (eventsFirst) of strategy 1 in strata of the group of 1 - S(7 | X)
  # (the hazard model without its time-varying part) and of the confounder's value on that day, in
  # initiated and not-initiated person-time alike:
  persons <- dplyr::collect(clones$persons)
  personTime <- .getGracePeriodPersonTime(persons, persons$treatmentDay, 7L, 1L)
  model <- models[[1]]
  linearPredictor <- model$predictions$linearPredictor[match(personTime$rowId, model$predictions$rowId)]
  group <- .groupByRank(1 - apply(1 - plogis(outer(linearPredictor, model$intervals$baseline[1:8], "+")), 1, prod), 2)
  rows <- dplyr::collect(data$timeVaryingCovariates)
  onset <- rows$startDay[match(personTime$rowId, rows$rowId)]
  days <- do.call(rbind, lapply(seq_len(nrow(personTime)), function(i) data.frame(i = i, day = 1:personTime$lastDay[i])))
  initiated <- days$day >= personTime$initiatedFrom[days$i]
  last <- days$day == personTime$lastDay[days$i]
  mantelHaenszel <- function(stratum) {
    a <- tapply(last & (personTime$initiatedOutcome | personTime$initiatedDeath)[days$i], stratum, sum)
    b <- tapply(last & (personTime$notInitiatedOutcome | personTime$notInitiatedDeath)[days$i], stratum, sum)
    t1 <- tapply(initiated, stratum, sum)
    t0 <- tapply(!initiated, stratum, sum)
    use <- t1 > 0 & t0 > 0
    return(sum((a * t0 / (t1 + t0))[use]) / sum((b * t1 / (t1 + t0))[use]))
  }
  onsetByDay <- !is.na(onset[days$i]) & onset[days$i] <= days$day
  summary <- attr(computeGracePeriodSelection(clones, models, numberOfGroups = 2, stratifyByDay = FALSE, cloneCensorWeightData = data), "summary")
  expect_true(all(summary$byTimeVarying))
  expect_equal(summary$rateRatio[summary$event == "outcomeOrDeath"], mantelHaenszel(paste(group[days$i], onsetByDay)), tolerance = 1e-10)
  # Without the data, the groups only:
  withoutData <- attr(computeGracePeriodSelection(clones, models, numberOfGroups = 2, stratifyByDay = FALSE), "summary")
  expect_false("byTimeVarying" %in% colnames(withoutData))
  expect_equal(withoutData$rateRatio[withoutData$event == "outcomeOrDeath"], mantelHaenszel(group[days$i]), tolerance = 1e-10)
  # computeCensoringModelCalibration() passes the data on:
  calibration <- computeCensoringModelCalibration(clones, models, numberOfGroups = 2, cloneCensorWeightData = data)
  expect_true(all(attr(attr(calibration, "gracePeriodSelection"), "summary")$byTimeVarying))
})

test_that(".intervalBands gives each band's first and last interval (NA without one), without warnings", {
  # 7-day intervals (first days 0, 7 and 14) in the bands of each day of a 7-day grace period, then 8..20:
  expect_no_warning(bands <- .intervalBands(.defaultDayBandStarts(7, 20), c(0, 7, 14), 20))
  expect_equal(bands$bandOfInterval, c(1L, 8L, 9L))
  expect_equal(bands$firstInterval, c(0L, rep(NA, 6), 1L, 2L))
  expect_equal(bands$lastInterval, c(0L, rep(NA, 6), 1L, 2L))
  bands <- .intervalBands(c(0, 10), 0:20, 20)
  expect_equal(c(bands$firstInterval, bands$lastInterval), c(0L, 10L, 9L, 20L))
})

close(tvShared()$clones)
close(tvShared()$data)
