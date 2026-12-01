library(testthat)

# Plan sections 5 and 6 (T5): the censoring models with time-varying covariates (useTimeVaryingCovariates =
# TRUE), and their weights.
# Fixture: the M3 fixture with two custom time-varying covariates, an onset (1950, everSinceIndex: 1 from
# the day after a random onset day) and a current state on days 2..5 (2950, which ends), so that a
# person's covariates can change three times.

tvFixture <- createM3Fixture(150, seed = 7)
tvRef <- data.frame(
  covariateId = c(1950, 2950),
  covariateName = c("Onset", "Current"),
  analysisId = 950,
  conceptId = NA_real_,
  transform = c("everSinceIndex", "current"),
  isBinary = "Y",
  source = "custom"
)
tvRows <- local({
  set.seed(11)
  onset <- sample(0:20, nrow(tvFixture$persons), replace = TRUE)
  onset[runif(length(onset)) < 0.4] <- NA
  withOnset <- which(!is.na(onset))
  rbind(
    data.frame(rowId = withOnset, covariateId = 1950, startDay = as.integer(onset[withOnset] + 1L), endDay = 60L, covariateValue = 1),
    data.frame(rowId = 1:40, covariateId = 2950, startDay = 2L, endDay = 5L, covariateValue = 1)
  )
})

# The M3 data of `fixture` with the time-varying covariates `rows` (of `ref`).
createM3TvData <- function(fixture, rows, ref = tvRef, endDay = 60L, lagDays = 1L) {
  data <- createM3Data(fixture)
  tables <- lapply(c("cohorts", "covariates", "covariateRef", "analysisRef"), function(table) as.data.frame(dplyr::collect(data[[table]])))
  close(data)
  rows$rowId <- as.integer(rows$rowId)
  return(createCloneCensorWeightData(
    cohorts = tables[[1]],
    outcomes = NULL,
    treatments = NULL,
    covariates = tables[[2]],
    covariateRef = tables[[3]],
    analysisRef = tables[[4]],
    metaData = list(targetId = 1, treatmentIds = c(treatment = 21), timeVaryingCovariates = list(endDay = endDay, lagDays = lagDays)),
    timeVaryingCovariates = rows,
    timeVaryingCovariateRef = ref,
    timeVaryingAnalysisRef = data.frame(analysisId = 950, analysisName = "CustomTimeVarying", domainId = "Custom", startDay = 0, endDay = endDay, isBinary = "Y", missingMeansZero = "Y")
  ))
}

# m3Args() (unpenalized, no interactions) with the time-varying covariates on (with Cyclops parent rows
# wherever the loaded Cyclops has them).
tvArgs <- function(..., penalizeCustomTimeVaryingCovariates = FALSE, maxPieceInflation = 1.5, pieceInflationAction = "reduceSample", pieceStorage = "parentRows") {
  args <- m3Args("logistic", ...)
  args$useTimeVaryingCovariates <- TRUE
  args$penalizeCustomTimeVaryingCovariates <- penalizeCustomTimeVaryingCovariates
  args$maxPieceInflation <- maxPieceInflation
  args$pieceInflationAction <- pieceInflationAction
  args$pieceStorage <- pieceStorage
  return(args)
}

# The hand-expanded rows of the hazard model through `horizon` (intervals of `intervalLength` days, the
# indicator basis without the intervals in which nobody or everybody initiates), with the time-varying
# covariates' values on each interval's first day (and the baseline covariates with `useCovariates`), and
# the glm coefficients named as the model's.
tvGlmReference <- function(fixture, rows, horizon, intervalLength, useCovariates = TRUE, dropRowIds = c()) {
  days <- refHazardDays(fixture$persons, horizon, "eventsFirst")
  days <- days[!days$rowId %in% dropRowIds, ]
  days$k <- days$day %/% intervalLength
  expanded <- stats::aggregate(initiated ~ rowId + k, data = days, FUN = max)
  initiations <- tapply(expanded$initiated, expanded$k, sum)
  atRisk <- tapply(expanded$initiated, expanded$k, length)
  intervals <- as.numeric(names(initiations))
  fitIntervals <- intervals[initiations > 0 & initiations < atRisk]
  expanded <- expanded[expanded$k %in% fitIntervals, ]
  value <- function(covariateId) {
    covariate <- rows[rows$covariateId == covariateId, ]
    vapply(seq_len(nrow(expanded)), function(i) {
      day <- expanded$k[i] * intervalLength
      as.numeric(any(covariate$rowId == expanded$rowId[i] & covariate$startDay <= day & covariate$endDay >= day))
    }, numeric(1))
  }
  design <- cbind(
    sapply(fitIntervals[-1], function(k) as.numeric(expanded$k == k)),
    if (useCovariates) m3CovariateMatrix(fixture, expanded$rowId),
    value(1950),
    value(2950)
  )
  colnames(design) <- c(sprintf("timeBasis%d", fitIntervals[-1]), if (useCovariates) c("1001", "1002", "1003"), "1950", "2950")
  reference <- glm(expanded$initiated ~ design, family = binomial(), control = glm.control(epsilon = 1e-14, maxit = 100))
  expected <- coef(reference)
  names(expected) <- c("(Intercept)", colnames(design))
  return(expected)
}

# Two strategies that share one hazard model, through day 10:
tvClones <- buildM3Clones(tvFixture$persons, list(
  createTreatmentStrategy(1, "Defer", "notInitiateWithin", graceEnd = 10),
  createTreatmentStrategy(2, "Defer too", "notInitiateWithin", graceEnd = 10)
))
tvData <- createM3TvData(tvFixture, tvRows)

test_that("plr pieces, lr rows and glm on the expanded rows give the same hazard model (plan T5a, T5h)", {
  skip_if_not(.cyclopsHasPooledLogistic(), "The loaded Cyclops has no plr")
  # Daily intervals with the baseline covariates; 2-day intervals without them (useCovariates = FALSE
  # governs the baseline covariates only, plan T5h):
  for (intervalLength in c(1, 2)) {
    useCovariates <- intervalLength == 1
    expected <- tvGlmReference(tvFixture, tvRows, 10, intervalLength, useCovariates)
    args <- tvArgs(timeBasis = createTimeBasis(intervalLength = intervalLength), useCovariates = useCovariates)
    # (With 2-day intervals, a warning says that states shorter than an interval may not be seen.)
    models <- lapply(c(plr = "plr", lr = "lr"), function(engine) {
      args$pooledLogisticEngine <- engine
      suppressWarnings(suppressMessages(fitCensoringModels(tvClones, tvData, args)))[[1]]
    })
    expect_setequal(names(models$plr$coefficients), names(expected))
    expect_equal(models$plr$coefficients[names(expected)], expected, tolerance = 1e-6)
    expect_equal(models$lr$coefficients[names(expected)], expected, tolerance = 1e-6)
  }
  expect_true(all(models$plr$coefficients[c("1950", "2950")] != 0))
  # The time-varying part of the linear predictor of a person without onset whose current state (days
  # 2..5, intervals 1 and 2 of 2 days) ends: the coefficient of 2950 there, and the survival adds it on
  # those intervals.
  model <- models$plr
  expect_equal(model$timeVarying$covariateIds, c(1950, 2950))
  rowId <- setdiff(model$predictions$rowId[model$predictions$lastDay >= 6], tvRows$rowId[tvRows$covariateId == 1950])
  rowId <- intersect(rowId, tvRows$rowId[tvRows$covariateId == 2950])[1]
  beta <- model$coefficients[["2950"]]
  expect_equal(as.data.frame(model$timeVarying$predictions[model$timeVarying$predictions$rowId == rowId, ]), data.frame(rowId = rowId, fromInterval = 1L, toInterval = 2L, value = beta))
  eta <- model$intervals$baseline + model$predictions$linearPredictor[model$predictions$rowId == rowId] + c(0, beta, beta, 0, 0, 0)
  expect_equal(.computeHazardSurvival(model, rowId, 10), prod(1 - plogis(eta)), tolerance = 1e-12)
})

test_that("The weights follow each person's path of time-varying covariates (plan T5b)", {
  models <- suppressMessages(fitCensoringModels(tvClones, tvData, tvArgs()))
  weighted <- suppressMessages(computeCensoringWeights(tvClones, models, createComputeWeightsArgs(stabilized = FALSE, truncation = createWeightTruncation("none"))))
  on.exit(close(weighted))
  segments <- collectSegments(weighted)
  # The stacked sandwich does not support them (plan section 8):
  expect_error(
    fitOutcomeModel(weighted, createFitOutcomeModelArgs(modelType = "km", horizons = 20, varianceEstimator = "stackedSandwich"), tvData),
    "does not yet support time-varying covariates \\(the censoring model of strategy 1"
  )
  # Each segment has W(d) of its last day d = stopTime - 1: 1 / prod over k = 0..min(d - 1, 10) of
  # 1 - expit(b_k + X beta + L(k) gamma), with L(k) read from the data's rows on day k (daily intervals):
  model <- models[[1]]
  gamma <- model$coefficients[c("1950", "2950")]
  part <- matrix(0, nrow(tvFixture$persons), 11)
  for (i in seq_len(nrow(tvRows))) {
    k <- intersect(tvRows$startDay[i]:tvRows$endDay[i], 0:10)
    part[tvRows$rowId[i], k + 1] <- part[tvRows$rowId[i], k + 1] + gamma[[as.character(tvRows$covariateId[i])]]
  }
  handWeights <- function(part) {
    vapply(seq_len(nrow(segments)), function(i) {
      e <- min(segments$stopTime[i] - 2, 10)
      if (e < 0) {
        return(1)
      }
      rowId <- segments$rowId[i]
      eta <- model$intervals$baseline[1:(e + 1)] + model$predictions$linearPredictor[model$predictions$rowId == rowId] + part[rowId, 1:(e + 1)]
      return(1 / prod(1 - plogis(eta)))
    }, numeric(1))
  }
  expect_equal(segments$weight, handWeights(part), tolerance = 1e-10)
  # (The time-varying part matters: without it, the weights differ.)
  expect_gt(max(abs(segments$weight - handWeights(0 * part))), 0.01)
})

test_that("The weights of initiateWithin(3, 7) under natural grace follow each person's path, with the binary or the hazard model at G, and a level without day-7 starters warns", {
  graceStart <- 3L
  graceEnd <- 7L
  persons <- tvFixture$persons
  # Two strategies that share their models:
  clones <- buildM3Clones(persons, list(
    createTreatmentStrategy(1, "Start on days 3-7", "initiateWithin", graceStart = graceStart, graceEnd = graceEnd),
    createTreatmentStrategy(2, "Start on days 3-7 too", "initiateWithin", graceStart = graceStart, graceEnd = graceEnd)
  ))
  on.exit(close(clones))
  # 3950 is 1 on day 7 for 5 persons who reach day 7 untreated and do not start that day:
  riskSet <- refBinaryRiskSet(persons[is.na(persons$treatmentDay) | persons$treatmentDay >= graceEnd, ], graceEnd, "eventsFirst")
  notStarting <- head(riskSet$rowId[!persons$treatmentDay[match(riskSet$rowId, persons$rowId)] %in% graceEnd], 5)
  ref <- rbind(tvRef, data.frame(covariateId = 3950, covariateName = "C", analysisId = 950, conceptId = NA_real_, transform = "current", isBinary = "Y", source = "custom"))
  rows <- rbind(tvRows, data.frame(rowId = notStarting, covariateId = 3950, startDay = graceEnd, endDay = graceEnd, covariateValue = 1))
  data <- createM3TvData(tvFixture, rows, ref)
  on.exit(close(data), add = TRUE)
  for (initiateWithinModel in c("binary", "hazard")) {
    args <- tvArgs()
    args$graceRegime <- "naturalGrace"
    args$initiateWithinModel <- initiateWithinModel
    warnings <- character(0)
    models <- withCallingHandlers(suppressMessages(fitCensoringModels(clones, data, args)), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    expect_true(any(grepl("none of the 5 persons who reach day 7 \\(graceEnd\\) of strategy 1 .* untreated with time-varying covariate 3950 = 1 on day 7 starts on that day", warnings)))
    weighted <- suppressMessages(computeCensoringWeights(clones, models, createComputeWeightsArgs(stabilized = FALSE, truncation = createWeightTruncation("none"))))
    segments <- collectSegments(weighted)
    close(weighted)
    segments <- segments[segments$strategyId == 1, ]
    # W(d) of the last day d = stopTime - 1 of each segment: 1 / S(min(d - 1, 2)) through day 7, then also
    # divided by p for a clone that started on day 7. S is the survival along the person's path of the
    # hazard model of days 0..2 (the early model, or the hazard model through G), with L(k) read from the
    # data's rows on day k (daily intervals), and p the probability of starting on day 7 (binary model at
    # G, or 1 - S(7) / S(6)):
    model <- models[[1]]
    hazard <- if (initiateWithinModel == "binary") model$early else model
    survival <- function(rowId, e, gamma) {
      lp <- hazard$predictions$linearPredictor[hazard$predictions$rowId == rowId]
      prod(vapply(seq_len(e + 1) - 1, function(k) {
        covering <- as.character(rows$covariateId[rows$rowId == rowId & rows$startDay <= k & rows$endDay >= k])
        1 - plogis(hazard$intervals$baseline[k + 1] + lp + sum(gamma[intersect(names(gamma), covering)]))
      }, numeric(1)))
    }
    handWeights <- function(gamma) {
      vapply(seq_len(nrow(segments)), function(i) {
        rowId <- segments$rowId[i]
        e <- segments$stopTime[i] - 2
        if (e < graceEnd) {
          return(1 / survival(rowId, min(e, graceStart - 1), gamma))
        }
        p <- 1
        if (persons$treatmentDay[persons$rowId == rowId] %in% graceEnd) {
          p <- if (initiateWithinModel == "binary") model$predictions$propensityScore[model$predictions$rowId == rowId] else 1 - survival(rowId, graceEnd, gamma) / survival(rowId, graceEnd - 1, gamma)
        }
        return(1 / (survival(rowId, graceStart - 1, gamma) * p))
      }, numeric(1))
    }
    gamma <- hazard$coefficients[intersect(c("1950", "2950", "3950"), names(hazard$coefficients))]
    expect_gt(length(gamma), 0)
    expect_equal(segments$weight, handWeights(gamma), tolerance = 1e-10)
    # (The time-varying part matters: without it, the weights differ.)
    expect_gt(max(abs(segments$weight - handWeights(gamma[0]))), 0.01)
  }
})

test_that("Without the switch, data with time-varying covariates give the models of data without them (plan T5c)", {
  dataWithout <- createM3Data(tvFixture)
  on.exit(close(dataWithout))
  args <- m3Args("logistic")
  models <- suppressMessages(fitCensoringModels(tvClones, tvData, args))
  # (The weights are a function of the clones and these models, so they are identical too.)
  expect_identical(unclass(models), unclass(suppressMessages(fitCensoringModels(tvClones, dataWithout, args))))
  expect_null(models[[1]]$timeVarying)
  # A binary model that keeps the baseline covariates has the key of the analysis without them, so the
  # fit is shared; the hazard model's key differs:
  on <- tvArgs()$toList()
  off <- args$toList()
  expect_equal(.censoringFitKey("binary", "treatment", 10L, NULL, on, usesTimeVarying = FALSE), .censoringFitKey("binary", "treatment", 10L, NULL, off))
  expect_false(.censoringFitKey("hazard", "treatment", 10L, NULL, on, usesTimeVarying = TRUE) == .censoringFitKey("hazard", "treatment", 10L, NULL, off))
  # pieceStorage (D12) matters to the "plr" hazard model only, and "copied" has the key of settings saved
  # before it existed:
  copied <- tvArgs(pieceStorage = "copied")$toList()
  key <- function(component, argsList) .censoringFitKey(component, "treatment", 10L, NULL, argsList, usesTimeVarying = TRUE)
  expect_equal(key("binary", on), key("binary", copied))
  expect_false(key("hazard", on) == key("hazard", copied))
  expect_equal(key("hazard", copied), key("hazard", copied[setdiff(names(copied), "pieceStorage")]))
  on$pooledLogisticEngine <- "lr"
  copied$pooledLogisticEngine <- "lr"
  expect_equal(key("hazard", on), key("hazard", copied))
})

test_that("Cyclops parent rows give the copied pieces' hazard model, with fewer Cyclops values, and fall back to copies (D12)", {
  skip_if_not(.cyclopsHasPooledLogistic(), "The loaded Cyclops has no plr")
  args <- tvArgs(covariateTimeInteraction = "day0", prior = Cyclops::createPrior("laplace", variance = 1, exclude = 0))
  fit <- function(pieceStorage) {
    args$pieceStorage <- pieceStorage
    return(fitCensoringModels(tvClones, tvData, args)[[1]])
  }
  args$pieceStorage <- "copied"
  copiedResult <- suppressMessages(.fitCensoringModelsWithFits(tvClones, tvData, args))
  copied <- copiedResult$models[[1]]
  expect_equal(copied$timeVarying$diagnostics$pieceStorage, "copied")
  # Args built by hand (pieceStorage NULL) are the default (.useParentRows()), so they do not reuse the
  # copied fit, and their models record "parentRows":
  args$pieceStorage <- NULL
  messages <- capture_messages(hand <- .fitCensoringModelsWithFits(tvClones, tvData, args, fits = copiedResult$fits))
  expect_false(any(grepl("Reusing the fitted", messages)))
  expect_equal(attr(hand$models, "metaData")$fitCensoringModelsArgs$pieceStorage, "parentRows")
  # A Cyclops without parent rows: the fit copies, with a message (once per session, so made verbose),
  # which an analysis without a pooled logistic hazard model (the natural-grace binary model at G) skips:
  startClones <- buildM3Clones(tvFixture$persons, list(
    createTreatmentStrategy(1, "Start", "initiateWithin", graceEnd = 7),
    createTreatmentStrategy(2, "Start too", "initiateWithin", graceEnd = 7)
  ))
  on.exit(close(startClones))
  local({
    local_mocked_bindings(.cyclopsHasParentRows = function() FALSE)
    rlang::local_options(rlib_message_verbosity = "verbose")
    suppressMessages(expect_message(fallback <- fit("parentRows"), "has no parent rows"))
    expect_equal(fallback$timeVarying$diagnostics$pieceStorage, "copied")
    expect_identical(fallback$coefficients, copied$coefficients)
    binaryArgs <- tvArgs()
    binaryArgs$graceRegime <- "naturalGrace"
    messages <- capture_messages(fitCensoringModels(startClones, tvData, binaryArgs))
    expect_false(any(grepl("has no parent rows", messages)))
  })
  skip_if_not(.cyclopsHasParentRows(), "The loaded Cyclops has no parent rows")
  parent <- suppressMessages(fit("parentRows"))
  diagnostics <- parent$timeVarying$diagnostics
  expect_equal(diagnostics$pieceStorage, "parentRows")
  expect_equal(parent$coefficients, copied$coefficients, tolerance = 1e-10)
  expect_lt(diagnostics$cyclopsValues, copied$timeVarying$diagnostics$cyclopsValues)
  expect_equal(diagnostics$cyclopsValuesWithoutTimeVarying, copied$timeVarying$diagnostics$cyclopsValuesWithoutTimeVarying)
  expect_equal(diagnostics$fitSample, copied$timeVarying$diagnostics$fitSample)
})

test_that("The natural-grace binary model at G uses L(G), as glm, and fits with a custom covariate that is 1 for everyone at G (plan T5d, T5j)", {
  graceEnd <- 7L
  # Two strategies that share one binary model:
  clones <- buildM3Clones(tvFixture$persons, list(
    createTreatmentStrategy(1, "Start", "initiateWithin", graceEnd = graceEnd),
    createTreatmentStrategy(2, "Start too", "initiateWithin", graceEnd = graceEnd)
  ))
  on.exit(close(clones))
  # Custom covariate 3950 is 1 for everyone on all days: createPs() removes it as redundant, so it must not
  # be excluded from the penalty (Cyclops stops on an excluded covariate that is not in the data). The
  # prior excludes the baseline covariates (and so the custom ones): the fit is that of glm.
  persons <- tvFixture$persons
  ref <- rbind(tvRef, data.frame(covariateId = 3950, covariateName = "Everyone", analysisId = 950, conceptId = NA_real_, transform = "everSinceIndex", isBinary = "Y", source = "custom"))
  data <- createM3TvData(tvFixture, rbind(tvRows, data.frame(rowId = persons$rowId, covariateId = 3950, startDay = 0L, endDay = 60L, covariateValue = 1)), ref)
  on.exit(close(data), add = TRUE)
  args <- tvArgs(prior = Cyclops::createPrior("laplace", variance = 1, exclude = c(0, 1001, 1002, 1003)))
  args$graceRegime <- "naturalGrace"
  model <- suppressMessages(fitCensoringModels(clones, data, args))[[1]]
  riskSet <- refBinaryRiskSet(persons[is.na(persons$treatmentDay) | persons$treatmentDay >= graceEnd, ], graceEnd, "eventsFirst")
  riskSet$y <- as.integer(persons$treatmentDay[match(riskSet$rowId, persons$rowId)] %in% graceEnd)
  onsetAtG <- vapply(riskSet$rowId, function(rowId) any(tvRows$covariateId == 1950 & tvRows$rowId == rowId & tvRows$startDay <= graceEnd), logical(1))
  reference <- glm(riskSet$y ~ m3CovariateMatrix(tvFixture, riskSet$rowId) + as.numeric(onsetAtG), family = binomial())
  expect_equal(model$diagnostics$status, "OK")
  expect_equal(names(model$coefficients), c("(Intercept)", "1001", "1002", "1003", "1950"))
  expect_equal(unname(model$coefficients), unname(coef(reference)), tolerance = 1e-5)
  expect_equal(model$timeVarying$covariateIds, 1950)
})

test_that("Time-varying covariates stop the models that cannot use them, and warn (plan T5e)", {
  args <- tvArgs()
  args$hazardModelType <- "cox"
  args$covariateTimeInteraction <- "none"
  expect_error(fitCensoringModels(tvClones, tvData, args), "Cox initiation hazard model")
  args <- tvArgs()
  args$initiateWithinModel <- "hazard"
  startClones <- buildM3Clones(tvFixture$persons, m3Strategies("initiateWithin", "notInitiateWithin", graceEnd = 7))
  on.exit(close(startClones))
  expect_error(fitCensoringModels(startClones, tvData, args), "initiateWithinModel = \"hazard\" with graceRegime = \"binaryAtG\"")
  dataWithout <- createM3Data(tvFixture)
  on.exit(close(dataWithout), add = TRUE)
  expect_error(fitCensoringModels(tvClones, dataWithout, tvArgs()), "the data have no time-varying covariates")

  # Data extracted through day 5 with lag 0: the onset (everSinceIndex) keeps its value after day 5, the
  # current state of days 2..5 ends there.
  shortData <- createM3TvData(tvFixture, transform(tvRows, endDay = pmin(endDay, 5L))[tvRows$startDay <= 5, ], endDay = 5L, lagDays = 0L)
  on.exit(close(shortData), add = TRUE)
  mapped <- .mapTimeVaryingCovariatesToTibble(data.frame(rowId = 1L, lastInterval = 10L), shortData, tvRef, 1L)
  expect_equal(mapped$toInterval[mapped$covariateId == 2950], 5L)
  expect_equal(mapped$toInterval[mapped$covariateId == 1950], 10L)
  strategies <- list(
    createTreatmentStrategy(1, "Start", "initiateWithin", graceEnd = 7)$toList(),
    createTreatmentStrategy(2, "Defer", "notInitiateWithin", graceEnd = 7)$toList()
  )
  args <- tvArgs(timeBasis = createTimeBasis(intervalLength = 2), postGraceModel = "binary")
  warningsOf <- function(args) {
    warnings <- character(0)
    withCallingHandlers(
      .warnTimeVaryingCovariates(strategies, shortData, args, .timeVaryingCovariateRef(shortData, args), 40L),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    return(warnings)
  }
  warnings <- warningsOf(args)
  expect_length(warnings, 5)
  expect_match(warnings[1], "strategy 1 .* not adjusted .* graceRegime = \"naturalGrace\"")
  expect_match(warnings[2], "strategy 2 .* not adjusted .* postGraceModel = \"hazard\"")
  expect_match(warnings[3], "lagDays = 0")
  expect_match(warnings[4], "after day 5, the endDay .* 2950 \\(Current\\) are 0, and .* 1950 \\(Onset\\) keep their value of day 5")
  expect_match(warnings[5], "interval of 2 days, .* 2950 \\(Current\\)")
  # With the onset only, too (its onsets after day 5 are not seen):
  args$includeCovariateIds <- 1950
  expect_match(warningsOf(args)[4], "after day 5, the endDay .*: the everSinceIndex, lastValue or lastValueInRange covariates 1950 \\(Onset\\) keep")
})

test_that("The fit budget reduces the sample, or stops (plan T5f)", {
  args <- tvArgs(maxPieceInflation = 1, useCovariates = FALSE)
  args$maxCohortSizeForFitting <- 150
  messages <- character(0)
  models <- withCallingHandlers(fitCensoringModels(tvClones, tvData, args), message = function(m) {
    messages <<- c(messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  expect_true(any(grepl("on a uniform sample of .* \\(maxPieceInflation\\)", messages)))
  diagnostics <- models[[1]]$timeVarying$diagnostics
  expect_lt(diagnostics$fitSample[["after"]], diagnostics$fitSample[["before"]])
  expect_true(models[[1]]$diagnostics$sampled)
  args$pieceInflationAction <- "stop"
  expect_error(suppressMessages(fitCensoringModels(tvClones, tvData, args)), "more than its budget")
})

test_that("A level without initiations is a structural zero, a level without non-initiations stops (plan T5g)", {
  persons <- tvFixture$persons
  # 3950 is 1 throughout for 10 persons who never initiate (a contraindication):
  never <- head(persons$rowId[is.na(persons$treatmentDay)], 10)
  ref <- rbind(tvRef, data.frame(covariateId = c(3950, 4950), covariateName = c("Contraindication", "Indication"), analysisId = 950, conceptId = NA_real_, transform = c("everSinceIndex", "current"), isBinary = "Y", source = "custom"))
  data <- createM3TvData(tvFixture, rbind(tvRows, data.frame(rowId = never, covariateId = 3950, startDay = 0L, endDay = 60L, covariateValue = 1)), ref)
  on.exit(close(data))
  models <- suppressMessages(fitCensoringModels(tvClones, data, tvArgs(useCovariates = FALSE)))
  model <- models[[1]]
  expect_equal(model$coefficients[["3950"]], -Inf)
  inRiskSet <- never[never %in% model$predictions$rowId]
  expect_equal(.computeHazardSurvival(model, inRiskSet, 10), rep(1, length(inRiskSet)))
  # In the weights too, the structural zero gives a factor of 1 (plan section 6):
  weighted <- suppressMessages(computeCensoringWeights(tvClones, models, createComputeWeightsArgs(stabilized = FALSE, truncation = createWeightTruncation("none"))))
  segments <- collectSegments(weighted)
  close(weighted)
  expect_equal(unique(segments$weight[segments$rowId %in% never]), 1)
  # Their rows leave the fit (the numerator model keeps them):
  expected <- tvGlmReference(tvFixture, tvRows, 10, 1, useCovariates = FALSE, dropRowIds = never)
  expect_equal(model$coefficients[names(expected)], expected, tolerance = 1e-6)
  levels <- model$timeVarying$diagnostics$levels
  expect_equal(levels$initiations[levels$covariateId == 3950 & levels$level == "nonZero"], 0)

  # 4950 is 1 only on the day 5 initiators start (an indication):
  starters <- persons$rowId[persons$treatmentDay %in% 5L]
  data4 <- createM3TvData(tvFixture, rbind(tvRows, data.frame(rowId = starters, covariateId = 4950, startDay = 5L, endDay = 5L, covariateValue = 1)), ref)
  on.exit(close(data4), add = TRUE)
  expect_error(suppressMessages(fitCensoringModels(tvClones, data4, tvArgs(useCovariates = FALSE))), "everyone at risk initiates with time-varying covariate 4950 \\(Indication\\) non-zero")
})

test_that("A covariate separated within the intervals of the indicator basis stops, though its levels pass", {
  persons <- tvFixture$persons
  ref <- rbind(tvRef, data.frame(covariateId = 3950, covariateName = "Separated", analysisId = 950, conceptId = NA_real_, transform = "current", isBinary = "Y", source = "custom"))
  # 1 from day 1 for everyone: one value within every interval, which the basis holds
  data <- createM3TvData(tvFixture, rbind(tvRows, data.frame(rowId = persons$rowId, covariateId = 3950, startDay = 1L, endDay = 60L, covariateValue = 1)), ref)
  on.exit(close(data))
  expect_error(suppressMessages(fitCensoringModels(tvClones, data, tvArgs(useCovariates = FALSE))), "3950 \\(Separated\\) takes one value within every interval")
  # 1 from day 1, but from day 5 only for those who initiate by day 10: from day 5, nobody with it zero
  # initiates, and on days 1-4 everyone has it, so its coefficient would be infinite
  initiators <- persons$rowId[persons$treatmentDay %in% 0:10]
  rows <- data.frame(rowId = persons$rowId, covariateId = 3950, startDay = 1L, endDay = ifelse(persons$rowId %in% initiators, 60L, 4L), covariateValue = 1)
  data2 <- createM3TvData(tvFixture, rbind(tvRows, rows), ref)
  on.exit(close(data2), add = TRUE)
  expect_error(suppressMessages(fitCensoringModels(tvClones, data2, tvArgs(useCovariates = FALSE))), "in every interval either nobody with time-varying covariate 3950 \\(Separated\\) zero initiates")
  # With stopOnError = FALSE, it is left out:
  args <- tvArgs(useCovariates = FALSE)
  args$stopOnError <- FALSE
  models <- suppressMessages(fitCensoringModels(tvClones, data2, args))
  expect_false(3950 %in% models[[1]]$timeVarying$covariateIds)
})

test_that("Custom time-varying covariates are penalized only when asked (plan T5i)", {
  priors <- list()
  fitCyclops <- .fitCyclops
  local_mocked_bindings(.fitCyclops = function(cyclopsData, prior, ...) {
    priors[[length(priors) + 1]] <<- prior
    fitCyclops(cyclopsData, prior, ...)
  })
  prior <- Cyclops::createPrior("laplace", variance = 1, exclude = 0)
  for (penalize in c(FALSE, TRUE)) {
    priors <- list()
    suppressMessages(fitCensoringModels(tvClones, tvData, tvArgs(prior = prior, useCovariates = FALSE, penalizeCustomTimeVaryingCovariates = penalize)))
    excluded <- priors[[length(priors)]]$exclude
    expect_equal(c(1950, 2950) %in% excluded, rep(!penalize, 2))
  }
})

test_that("A structural zero of a fit sample that the whole risk set contradicts refits on the whole risk set, or stops", {
  persons <- tvFixture$persons
  # Natural grace with the hazard model (without the baseline covariates), fit on a sample of 70 persons
  # (maxCohortSizeForFitting):
  clones <- buildM3Clones(persons, list(
    createTreatmentStrategy(1, "Start", "initiateWithin", graceEnd = 7),
    createTreatmentStrategy(2, "Start too", "initiateWithin", graceEnd = 7)
  ))
  on.exit(close(clones))
  args <- function(maxPieceInflation = 1.5) {
    args <- tvArgs(maxPieceInflation = maxPieceInflation, useCovariates = FALSE)
    args$graceRegime <- "naturalGrace"
    args$initiateWithinModel <- "hazard"
    args$maxCohortSizeForFitting <- 70
    return(args)
  }
  sample <- suppressWarnings(suppressMessages(fitCensoringModels(clones, tvData, args())))[[1]]$predictions
  # 3950 is 1 for 15 never-starters and for a day-7 starter outside the sample, so that nobody in the
  # sample initiates with it, while a hazard of 0 would leave that starter without a probability of
  # starting on day 7:
  starter <- intersect(persons$rowId[persons$treatmentDay %in% 7], sample$rowId[!sample$inFit])[1]
  never <- head(persons$rowId[is.na(persons$treatmentDay)], 15)
  ref <- rbind(tvRef, data.frame(covariateId = 3950, covariateName = "C", analysisId = 950, conceptId = NA_real_, transform = "everSinceIndex", isBinary = "Y", source = "custom"))
  data <- createM3TvData(tvFixture, rbind(tvRows, data.frame(rowId = c(never, starter), covariateId = 3950, startDay = 0L, endDay = 60L, covariateValue = 1)), ref)
  on.exit(close(data), add = TRUE)
  # The whole risk set exceeds the sample's budget: a stop that names the covariate.
  expect_error(
    suppressWarnings(suppressMessages(fitCensoringModels(clones, data, args()))),
    "nobody in the fit sample initiates with time-varying covariate 3950 \\(C\\) non-zero, but 1 initiations of the whole risk set"
  )
  # Without a budget, the model is fit on the whole risk set, and the weights are finite:
  messages <- character(0)
  models <- withCallingHandlers(suppressWarnings(fitCensoringModels(clones, data, args(maxPieceInflation = Inf))), message = function(m) {
    messages <<- c(messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  expect_true(any(grepl("on all its [0-9]+ persons instead of a sample of 70", messages)))
  expect_false(models[[1]]$diagnostics$sampled)
  expect_true(is.finite(models[[1]]$coefficients[["3950"]]))
  weighted <- suppressMessages(computeCensoringWeights(clones, models, createComputeWeightsArgs(stabilized = FALSE, truncation = createWeightTruncation("none"))))
  on.exit(close(weighted), add = TRUE)
  expect_true(all(is.finite(collectSegments(weighted)$weight)))
})

test_that("A structural zero holds outside the intervals in which everyone initiates", {
  # Everyone at risk on day 28 starts that day (a full interval); 3950 is 1 for 3 of them, who do not
  # initiate in the fit intervals (a structural zero). With natural grace at G = 28, their probability of
  # starting on day 28 is that of the full interval, 1, not 0:
  fixture <- tvFixture
  persons <- fixture$persons
  eventDay <- pmin(persons$outcomeDay, persons$deathDay, na.rm = TRUE)
  atRisk <- (is.na(persons$treatmentDay) | persons$treatmentDay >= 28) & persons$riskEnd >= 28 & (is.na(eventDay) | eventDay > 28)
  persons$treatmentDay[atRisk] <- 28L
  fixture$persons <- persons
  starters <- head(persons$rowId[atRisk], 3)
  ref <- rbind(tvRef, data.frame(covariateId = 3950, covariateName = "C", analysisId = 950, conceptId = NA_real_, transform = "everSinceIndex", isBinary = "Y", source = "custom"))
  data <- createM3TvData(fixture, rbind(tvRows, data.frame(rowId = starters, covariateId = 3950, startDay = 0L, endDay = 60L, covariateValue = 1)), ref)
  on.exit(close(data))
  clones <- buildM3Clones(persons, list(
    createTreatmentStrategy(1, "Start", "initiateWithin", graceEnd = 28),
    createTreatmentStrategy(2, "Start too", "initiateWithin", graceEnd = 28)
  ))
  on.exit(close(clones), add = TRUE)
  args <- tvArgs(useCovariates = FALSE)
  args$graceRegime <- "naturalGrace"
  args$initiateWithinModel <- "hazard"
  model <- suppressWarnings(suppressMessages(fitCensoringModels(clones, data, args)))[[1]]
  expect_equal(model$timeBasis$fullIntervals, 28L)
  expect_equal(model$coefficients[["3950"]], -Inf)
  expect_equal(.hazardStartProbability(model, starters, 28L, 28L), rep(1, 3))
  expect_equal(.computeHazardSurvival(model, starters, 27L), rep(1, 3))
})

test_that("A covariate separated only once a structural zero leaves the fit gets the designed checks, in the hazard model and the binary model at G", {
  persons <- tvFixture$persons
  # Hazard model: 3950 (A) is 1 throughout for the never-starters (a structural zero); 4950 (B) is 1 on
  # those rows and on the day of initiation of 4 starters, so that everyone with B initiates once A's rows
  # leave the fit:
  never <- persons$rowId[is.na(persons$treatmentDay)]
  starters <- head(persons$rowId[persons$treatmentDay %in% 4:8], 4)
  startDay <- as.integer(persons$treatmentDay[match(starters, persons$rowId)])
  ref <- rbind(tvRef, data.frame(covariateId = c(3950, 4950), covariateName = c("A", "B"), analysisId = 950, conceptId = NA_real_, transform = c("everSinceIndex", "current"), isBinary = "Y", source = "custom"))
  data <- createM3TvData(tvFixture, rbind(
    tvRows,
    data.frame(rowId = never, covariateId = 3950, startDay = 0L, endDay = 60L, covariateValue = 1),
    data.frame(rowId = c(never, starters), covariateId = 4950, startDay = c(rep(0L, length(never)), startDay), endDay = c(rep(60L, length(never)), startDay), covariateValue = 1)
  ), ref)
  on.exit(close(data))
  expect_error(suppressMessages(fitCensoringModels(tvClones, data, tvArgs(useCovariates = FALSE))), "everyone at risk initiates with time-varying covariate 4950 \\(B\\) non-zero")
  args <- tvArgs(useCovariates = FALSE)
  args$stopOnError <- FALSE
  model <- suppressMessages(fitCensoringModels(tvClones, data, args))[[1]]
  expect_equal(model$diagnostics$status, "OK")
  expect_equal(model$coefficients[["3950"]], -Inf)
  expect_equal(intersect(c("1950", "2950", "4950"), names(model$coefficients)), c("1950", "2950"))

  # The natural-grace binary model at G: A is 1 for 5 non-starters on day 7 (probability 0), B for those
  # and for 3 day-7 starters, who all start once A's persons leave the fit (probability 1):
  clones <- buildM3Clones(persons, list(
    createTreatmentStrategy(1, "Start", "initiateWithin", graceEnd = 7),
    createTreatmentStrategy(2, "Start too", "initiateWithin", graceEnd = 7)
  ))
  on.exit(close(clones), add = TRUE)
  riskSet <- refBinaryRiskSet(persons[is.na(persons$treatmentDay) | persons$treatmentDay >= 7, ], 7, "eventsFirst")
  riskSet$y <- as.integer(persons$treatmentDay[match(riskSet$rowId, persons$rowId)] %in% 7)
  a <- head(riskSet$rowId[riskSet$y == 0], 5)
  b <- c(a, head(riskSet$rowId[riskSet$y == 1], 3))
  ref$transform <- "everSinceIndex"
  dataG <- createM3TvData(tvFixture, rbind(
    tvRows,
    data.frame(rowId = a, covariateId = 3950, startDay = 0L, endDay = 60L, covariateValue = 1),
    data.frame(rowId = b, covariateId = 4950, startDay = 0L, endDay = 60L, covariateValue = 1)
  ), ref)
  on.exit(close(dataG), add = TRUE)
  args <- tvArgs(useCovariates = FALSE)
  args$graceRegime <- "naturalGrace"
  binary <- suppressWarnings(suppressMessages(fitCensoringModels(clones, dataG, args)))[[1]]
  expect_equal(binary$diagnostics$status, "OK")
  expect_equal(binary$predictions$propensityScore[match(b, binary$predictions$rowId)], rep(c(0, 1), c(5, 3)))
})

test_that("The natural-grace binary model at G excludes from the penalty only the custom covariates that createPs() keeps on its sample", {
  persons <- tvFixture$persons
  clones <- buildM3Clones(persons, list(
    createTreatmentStrategy(1, "Start", "initiateWithin", graceEnd = 7),
    createTreatmentStrategy(2, "Start too", "initiateWithin", graceEnd = 7)
  ))
  on.exit(close(clones))
  riskSet <- refBinaryRiskSet(persons[is.na(persons$treatmentDay) | persons$treatmentDay >= 7, ], 7, "eventsFirst")
  riskSet$y <- as.integer(persons$treatmentDay[match(riskSet$rowId, persons$rowId)] %in% 7)
  # createPs() fits on 40 of the non-starters (maxCohortSizeForFitting) and all starters. Custom 4950 and
  # 5950 (one analysis) cover every person of that sample but not one non-starter outside it, so its
  # tidying deletes the more frequent, 4950, as redundant (Cyclops stops on an excluded covariate that is
  # not in the data), while both are kept on the whole risk set:
  sample <- sort(.createPsFitRowIds(riskSet, 40))
  outside <- setdiff(riskSet$rowId, sample)
  ref <- data.frame(covariateId = c(4950, 5950), covariateName = c("P", "Q"), analysisId = 950, conceptId = NA_real_, transform = "everSinceIndex", isBinary = "Y", source = "custom")
  data <- createM3TvData(tvFixture, rbind(
    data.frame(rowId = c(sample[c(TRUE, FALSE)], outside[-1][c(TRUE, FALSE)]), covariateId = 4950, startDay = 0L, endDay = 60L, covariateValue = 1),
    data.frame(rowId = c(sample[c(FALSE, TRUE)], outside[-1][c(FALSE, TRUE)]), covariateId = 5950, startDay = 0L, endDay = 60L, covariateValue = 1)
  ), ref)
  on.exit(close(data), add = TRUE)
  args <- tvArgs(prior = Cyclops::createPrior("laplace", variance = 1, exclude = c(0, 1001, 1002, 1003)))
  args$graceRegime <- "naturalGrace"
  args$maxCohortSizeForFitting <- 40
  model <- suppressWarnings(suppressMessages(fitCensoringModels(clones, data, args)))[[1]]
  expect_true(model$diagnostics$sampled)
  expect_equal(model$diagnostics$status, "OK")
  expect_equal(intersect(c("4950", "5950"), names(model$coefficients)), "5950")
})

test_that("The custom covariates that FeatureExtraction's tidying keeps are found from counts", {
  # Rule (a), a binary covariate of everyone (11); rule (b), analyses whose binary covariates cover
  # everyone (1, with 11 again; 2, with a non-binary covariate of everyone, 23); rule (c), infrequent (31):
  set.seed(1)
  ref <- data.frame(covariateId = c(11, 12, 13, 21, 22, 23, 31, 32, 41, 42), analysisId = c(1, 1, 1, 2, 2, 2, 3, 3, 4, 4), custom = TRUE, unpenalized = TRUE)
  rows <- function(covariateId, rowIds, value = 1) data.frame(rowId = rowIds, covariateId = covariateId, covariateValue = value)
  values <- rbind(
    rows(11, 1:2000), rows(12, 1:1200), rows(13, 1201:2000),
    rows(21, 1:1500), rows(22, 1501:2000), rows(23, 1:2000, rnorm(2000)),
    rows(31, 1), rows(32, 1:900, 2),
    rows(41, 1:3), rows(42, 4:1000)
  )
  covariateData <- Andromeda::andromeda(
    covariates = values,
    covariateRef = data.frame(covariateId = ref$covariateId, covariateName = "", analysisId = ref$analysisId, conceptId = 0),
    analysisRef = data.frame(analysisId = 1:4)
  )
  on.exit(close(covariateData))
  attr(covariateData, "metaData") <- list(populationSize = 2000)
  class(covariateData) <- "CovariateData"
  attr(class(covariateData), "package") <- "FeatureExtraction"
  tidy <- suppressMessages(FeatureExtraction::tidyCovariateData(covariateData))
  deleted <- c(attr(tidy, "metaData")$deletedRedundantCovariateIds, attr(tidy, "metaData")$deletedInfrequentCovariateIds)
  close(tidy)
  kept <- sort(.keptCustomTimeVaryingIds(values, ref, 2000))
  expect_equal(kept, setdiff(ref$covariateId, deleted))
  expect_equal(kept, c(12, 13, 21, 22, 32, 41, 42))
})

close(tvData)
close(tvClones)
