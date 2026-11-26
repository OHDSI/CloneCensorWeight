# Copyright 2026 Observational Health Data Sciences and Informatics
#
# This file is part of CloneCensorWeight
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

#' Compute the calibration of the censoring models at the end of the grace period
#'
#' @description
#' Compares, for each strategy with a grace period (`"initiateWithin"` and `"notInitiateWithin"`), the
#' predicted and the observed probability of starting the treatment by the last day `G` of the grace
#' period, by group (decile) of the prediction.
#'
#' @details
#' The persons compared are those of the binary model's risk set at `G`: no outcome or death on or
#' before day `G` (before day `G` with `sameDayOrdering = "deviationFirst"`) and `riskEnd >= G`. The
#' observed value is the share of them who started the treatment on or before day `G` (a strategy
#' with nobody under follow-up at `G` has no rows). For an `"initiateWithin"` strategy the risk set
#' leaves out the persons who started before its `graceStart` `S` (they deviated), and, with
#' `graceRegime = "naturalGrace"` (see [createFitCensoringModelsArgs()]), all persons who started before
#' day `G`: the observed value is then the share who started on day `G` of the persons who reach it
#' untreated, and the predictions are the probability of that (the last-interval weight). The
#' predictions are:
#'
#' - `model = "binary"`: `pi(X)`, the probability of starting by `G` from the binary model at `G`
#'   (the model of an `"initiateWithin"` strategy, and of the weights after `G` of a
#'   `"notInitiateWithin"` strategy fit with `postGraceModel = "binary"`). Fitted by maximum
#'   likelihood with an intercept, it reproduces the observed share overall.
#' - `model = "hazard"`: `1 - S(G | X)` from the initiation hazard model of a `"notInitiateWithin"`
#'   strategy, the probability of initiating on days `0..G`, whose complement gives the weights with
#'   `postGraceModel = "hazard"`, or of an `"initiateWithin"` strategy fit with
#'   `initiateWithinModel = "hazard"`, which gives its weights after `G`. For an `"initiateWithin"`
#'   strategy it is `1 - S(G | X) / S(F - 1 | X)`, the probability of starting on days `F..G` of the
#'   persons who have not started before day `F`, where `F` is `S` (`F = 0`: `1 - S(G | X)`), or `G`
#'   with `graceRegime = "naturalGrace"`.
#'
#' The persons are ranked by their prediction and split into `numberOfGroups` groups of about the same
#' size (deciles by default); persons with tied predictions are kept in one group, so there can be
#' fewer groups (for example two with a single binary covariate). In a well-calibrated model the
#' observed share is close to the mean prediction in every group.
#'
#' The observed share is taken among the persons still under follow-up at `G`. It estimates the
#' probability of starting by `G` only when starting the treatment during the grace period does not
#' change the risk of the outcome or death during the grace period. A gap between `1 - S(G | X)` and
#' the observed share therefore has two possible causes, which this diagnostic cannot tell apart:
#'
#' - The hazard model is misspecified, for example it assumes the same covariate effects on every day
#'   of the grace period when covariates change *when* persons start (see `covariateTimeInteraction`
#'   in [createFitCensoringModelsArgs()]). Then `1 / S(G | X)` does not reweight the compliant clones
#'   of the `"notInitiateWithin"` strategy after `G` to the persons under follow-up at `G`. A gap that
#'   closes when interactions are added points to this cause.
#' - Starting the treatment changes the risk of the outcome or death during the grace period. Then the
#'   persons under follow-up at `G` are a selected group, the observed share differs from the
#'   probability of starting by `G`, and the hazard model, which follows each person only until the
#'   outcome or death, is the correct one: it is the binary model, calibrated to the observed share by
#'   construction, whose weights after `G` are biased (see `postGraceModel` in
#'   [createFitCensoringModelsArgs()]).
#'
#' So good calibration of the binary model does not show that `postGraceModel = "binary"` is
#' appropriate, and a gap for the hazard model does not show that it is not. For an `"initiateWithin"`
#' strategy the second cause works the other way: the persons under follow-up at `G` are the ones its
#' weights reweight, so the binary model is the correct one, and `initiateWithinModel = "hazard"` is
#' biased (see [createFitCensoringModelsArgs()]). To tell the causes apart,
#' the result also holds the grace-period selection check of [computeGracePeriodSelection()] (the
#' outcome and death rates during the grace period after and without initiation), and the hazard
#' models with and without covariate-by-time interactions can be compared by calling this function on
#' each fit (as [computeCcwDiagnostics()] does).
#'
#' Besides the groups of the prediction, the result has the calibration in the large (all persons in
#' one group) and, with `strataCovariateIds`, the persons with and without each of these covariates.
#'
#' **Time-varying covariates.** For each pooled logistic initiation hazard model that uses time-varying
#' covariates (`useTimeVaryingCovariates = TRUE` in [createFitCensoringModelsArgs()]), of every strategy
#' (`"neverInitiate"` included, and the hazard model of the days before `graceStart`), the result also
#' compares the observed share of initiations with the mean predicted hazard per interval, over the
#' person-intervals of the model's fit (each person at risk on the intervals through their last day at
#' risk): grouping `"dailyHazard"` by group of the covariate part of the linear predictor (the baseline
#' covariates, their interactions and the time-varying part; groups of the hazard itself would mostly
#' follow the time basis, which is calibrated per interval), and grouping `"dailyHazardCovariate"` by
#' level of each time-varying covariate in `strataCovariateIds` on the interval (group 1 non-zero, 0
#' zero), within day bands: each day of the grace period, then bands of 30 days. `persons` then counts
#' person-intervals, and the columns `dayBandStart` and `dayBandEnd` give the band (they are present only
#' with such rows; an interval belongs to the band that holds its first day). Time-varying covariates in
#' `strataCovariateIds` stratify only these rows. The rows at `G` of such a hazard model are given only
#' where they are defined, with `graceRegime = "naturalGrace"`: otherwise `1 - S(G)` of a person who
#' started before `G` would need the covariates after the start.
#'
#' @param clones             An object of type [CcwClones] as created by `createClones()` (or the
#'                           weighted clones returned by [computeCensoringWeights()]).
#' @param censoringModels    An object of class `CcwCensoringModels` as created by
#'                           [fitCensoringModels()] on the same clones.
#' @param numberOfGroups     The number of groups (quantiles) of the prediction.
#' @param cloneCensorWeightData The object of type [CloneCensorWeightData] the clones were created
#'                           from. Needed only with `strataCovariateIds`; with hazard models that use
#'                           time-varying covariates, it also stratifies the grace-period selection
#'                           check by them (see [computeGracePeriodSelection()]).
#' @param strataCovariateIds IDs of covariates by which the calibration is also reported: per
#'                           covariate, group 1 holds the persons with a non-zero value and group 0 the
#'                           others. Time-varying covariates (see details) stratify the `"dailyHazard"`
#'                           rows only, so they are an error when no hazard model uses time-varying
#'                           covariates.
#' @param .dailyHazardCache  For internal use ([computeCcwDiagnostics()]): `NULL`, or an environment that
#'                           keeps the `"dailyHazard"` rows of each hazard model across calls, so that a
#'                           model that several sets of censoring models share is evaluated once.
#'
#' @return
#' A tibble of class `CcwCensoringModelCalibration` with columns `strategyId`, `model` (`"binary"` or
#' `"hazard"`), `covariateTimeInteraction` (the setting of the hazard model, `NA` for the binary
#' model), `graceRegime` (that of the models of an `"initiateWithin"` strategy, `NA` for the other
#' strategies), `grouping` (`"prediction"`: groups of the prediction, `group` 1 holding the lowest
#' predictions; `"overall"`: all persons, the calibration in the large; `"covariate"`: by
#' `covariateId`; with time-varying covariates also `"dailyHazard"` and `"dailyHazardCovariate"`, see
#' details), `covariateId`, `group`, `persons`, `predicted` (the mean prediction in the group)
#' and `observed` (the share who started by `G`), and with time-varying covariates `dayBandStart` and
#' `dayBandEnd`. The attribute `strategyLabels` holds the strategy
#' labels, `graceEnds` the `G` of each strategy (`NA` without a grace period), and
#' `gracePeriodSelection` the result of [computeGracePeriodSelection()].
#'
#' @example inst/examples/clones.R
#' @examples
#' censoringModels <- fitCensoringModels(
#'   clones = clones,
#'   cloneCensorWeightData = data,
#'   fitCensoringModelsArgs = createFitCensoringModelsArgs(
#'     prior = Cyclops::createPrior("laplace", exclude = c(0), variance = 1)
#'   )
#' )
#' calibration <- computeCensoringModelCalibration(
#'   clones = clones,
#'   censoringModels = censoringModels,
#'   cloneCensorWeightData = data,
#'   strataCovariateIds = 1001
#' )
#' calibration
#' close(clones)
#' close(data)
#'
#' @export
computeCensoringModelCalibration <- function(clones,
                                             censoringModels,
                                             numberOfGroups = 10,
                                             cloneCensorWeightData = NULL,
                                             strataCovariateIds = NULL,
                                             .dailyHazardCache = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  .assertCcwClones(clones, add = errorMessages)
  checkmate::assertClass(censoringModels, "CcwCensoringModels", add = errorMessages)
  checkmate::assertInt(numberOfGroups, lower = 1, add = errorMessages)
  .assertCovariateId(strataCovariateIds, null.ok = TRUE, add = errorMessages)
  if (length(strataCovariateIds) > 0) {
    .assertCloneCensorWeightData(cloneCensorWeightData, add = errorMessages)
  }
  checkmate::reportAssertions(collection = errorMessages)
  metaData <- attr(clones, "metaData")
  .checkModelsMatchClones(censoringModels, metaData)
  modelArgs <- attr(censoringModels, "metaData")$fitCensoringModelsArgs
  interaction <- if (identical(modelArgs$hazardModelType, "cox")) "none" else modelArgs$covariateTimeInteraction
  if (is.null(interaction)) {
    interaction <- "none"
  }
  strata <- NULL
  timeVaryingStrataIds <- numeric(0)
  if (length(strataCovariateIds) > 0) {
    strataCovariateIds <- as.numeric(strataCovariateIds)
    # Time-varying covariates stratify the "dailyHazard" rows of the hazard models that use them, never
    # the calibration at G:
    if ("timeVaryingCovariateRef" %in% names(cloneCensorWeightData)) {
      timeVaryingStrataIds <- intersect(strataCovariateIds, dplyr::pull(cloneCensorWeightData$timeVaryingCovariateRef, "covariateId"))
      strataCovariateIds <- strataCovariateIds[!strataCovariateIds %in% timeVaryingStrataIds]
      if (length(timeVaryingStrataIds) > 0 && !.usesTimeVaryingHazardModel(censoringModels)) {
        stop(sprintf(
          "strataCovariateIds holds time-varying covariates (%s), which stratify only the \"dailyHazard\" calibration of initiation hazard models that use time-varying covariates, not the calibration at G; none of these censoring models uses them",
          paste(sprintf("%.0f", timeVaryingStrataIds), collapse = ", ")
        ))
      }
    }
    strata <- cloneCensorWeightData$covariates |>
      filter(.data$covariateId %in% strataCovariateIds, .data$covariateValue != 0) |>
      select("rowId", "covariateId") |>
      collect()
  }

  strategies <- metaData$strategies
  persons <- clones$persons |>
    collect()
  results <- list()
  # The "dailyHazard" rows of each hazard model that uses time-varying covariates (after the rows at G),
  # computed once per model (strategies, and the calls of computeCcwDiagnostics(), can share one):
  dailyResults <- list()
  cache <- if (is.null(.dailyHazardCache)) new.env() else .dailyHazardCache
  if (is.null(cache$entries)) {
    cache$entries <- list()
  }
  for (strategyId in seq_along(strategies)) {
    strategy <- strategies[[strategyId]]
    model <- censoringModels[[strategyId]]
    hazardModel <- if (model$kind == "hazard") model else model$early
    if (!is.null(hazardModel$timeVarying) && hazardModel$modelType == "logistic") {
      key <- list(hazardModel[c("coefficients", "predictions", "intervals", "interactions", "timeVarying")], strategy$graceEnd, numberOfGroups, timeVaryingStrataIds)
      same <- which(vapply(cache$entries, function(entry) identical(entry$key, key), logical(1)))
      if (length(same) == 0) {
        cache$entries[[length(cache$entries) + 1]] <- list(key = key, rows = .dailyHazardCalibration(hazardModel, strategy$graceEnd, numberOfGroups, cloneCensorWeightData, timeVaryingStrataIds))
        same <- length(cache$entries)
      }
      graceRegime <- if (strategy$type != "initiateWithin") NA_character_ else if (is.null(model$graceRegime)) "binaryAtG" else model$graceRegime
      dailyResults[[length(dailyResults) + 1]] <- dplyr::mutate(
        cache$entries[[same[1]]]$rows,
        strategyId = as.integer(strategyId),
        model = "hazard",
        covariateTimeInteraction = interaction,
        graceRegime = graceRegime,
        .before = 1
      )
    }
    if (is.null(strategy$graceEnd)) {
      next
    }
    graceEnd <- as.integer(strategy$graceEnd)
    treatmentDay <- if (strategy$treatment == "treatment") persons$treatmentDay else persons$comparatorTreatmentDay
    # initiateWithin: the persons who have not started before graceStart, or before G with
    # graceRegime = "naturalGrace":
    graceRegime <- NA_character_
    firstDay <- 0L
    if (strategy$type == "initiateWithin") {
      graceRegime <- if (is.null(model$graceRegime)) "binaryAtG" else model$graceRegime
      firstDay <- .binaryModelFirstDay(strategy, graceRegime)
    }
    riskSet <- .getBinaryRiskSet(persons, treatmentDay, graceEnd, metaData$sameDayOrdering, firstDay)
    if (nrow(riskSet) == 0) {
      next
    }
    predictions <- list()
    if (model$kind == "binary") {
      predictions$binary <- model$predictions$propensityScore[match(riskSet$rowId, model$predictions$rowId)]
    } else {
      # With time-varying covariates, 1 - S(G) / S(F - 1) of a person who started before G would need the
      # covariates after the start, so it is defined only with graceRegime = "naturalGrace" (F = G):
      if (is.null(model$timeVarying) || firstDay == graceEnd) {
        predictions$hazard <- .hazardStartProbability(model, riskSet$rowId, firstDay, graceEnd)
      }
      if (!is.null(model$postGrace)) {
        predictions$binary <- model$postGrace$predictions$propensityScore[match(riskSet$rowId, model$postGrace$predictions$rowId)]
      }
    }
    for (modelName in names(predictions)) {
      predicted <- predictions[[modelName]]
      if (anyNA(predicted)) {
        stop(sprintf("The censoring model of strategy %d has no prediction for some persons under follow-up at day %d. Were the censoring models fit on these clones?", strategyId, graceEnd))
      }
      rows <- list(
        .calibrationRows(predicted, riskSet$y, .groupByRank(predicted, numberOfGroups), "prediction"),
        .calibrationRows(predicted, riskSet$y, rep(1L, length(predicted)), "overall")
      )
      for (covariateId in strataCovariateIds) {
        hasCovariate <- as.integer(riskSet$rowId %in% strata$rowId[strata$covariateId == covariateId])
        rows[[length(rows) + 1]] <- .calibrationRows(predicted, riskSet$y, hasCovariate, "covariate", covariateId)
      }
      results[[length(results) + 1]] <- dplyr::bind_rows(rows) |>
        dplyr::mutate(
          strategyId = as.integer(strategyId),
          model = modelName,
          covariateTimeInteraction = if (modelName == "hazard") interaction else NA_character_,
          graceRegime = graceRegime,
          .before = 1
        )
    }
  }
  calibration <- dplyr::bind_rows(c(
    list(tibble(
      strategyId = integer(0), model = character(0), covariateTimeInteraction = character(0), graceRegime = character(0), grouping = character(0),
      covariateId = numeric(0), group = integer(0), persons = integer(0), predicted = numeric(0), observed = numeric(0)
    )),
    results,
    dailyResults
  ))
  attr(calibration, "strategyLabels") <- vapply(strategies, function(strategy) as.character(strategy$label), character(1))
  attr(calibration, "graceEnds") <- vapply(strategies, function(strategy) if (is.null(strategy$graceEnd)) NA_integer_ else as.integer(strategy$graceEnd), integer(1))
  attr(calibration, "gracePeriodSelection") <- computeGracePeriodSelection(clones, censoringModels, numberOfGroups = numberOfGroups, cloneCensorWeightData = cloneCensorWeightData)
  class(calibration) <- c("CcwCensoringModelCalibration", class(calibration))
  return(calibration)
}

# Does a strategy's initiation hazard model (or the hazard model of the days before graceStart) use
# time-varying covariates (a pooled logistic model with the element `timeVarying`)?
.usesTimeVaryingHazardModel <- function(censoringModels) {
  return(any(vapply(censoringModels, function(model) {
    hazardModel <- if (model$kind == "hazard") model else model$early
    return(!is.null(hazardModel$timeVarying) && identical(hazardModel$modelType, "logistic"))
  }, logical(1))))
}

# The default day bands of the diagnostics per interval: each day of the grace period (days 0..G, when
# there is one), then bands of 30 days through the horizon.
.defaultDayBandStarts <- function(graceEnd, horizon) {
  horizon <- as.integer(horizon)
  if (is.null(graceEnd)) {
    return(seq(0L, horizon, by = 30L))
  }
  graceEnd <- min(as.integer(graceEnd), horizon)
  return(c(seq(0L, graceEnd), if (horizon > graceEnd) seq(graceEnd + 1L, horizon, by = 30L)))
}

# The day bands that start on `dayBandStarts` (each through the day before the next, the last through
# the horizon) and the band of each interval of a hazard model (by its first day; 0 for intervals before
# the first band), with the first and last interval of each band (NA for bands without intervals).
.intervalBands <- function(dayBandStarts, intervalStartDays, horizon) {
  starts <- as.integer(dayBandStarts[dayBandStarts <= horizon])
  bandOfInterval <- findInterval(intervalStartDays, starts)
  return(list(
    start = starts,
    end = c(starts[-1] - 1L, as.integer(horizon)),
    bandOfInterval = bandOfInterval,
    firstInterval = match(seq_along(starts), bandOfInterval) - 1L,
    lastInterval = length(bandOfInterval) - match(seq_along(starts), rev(bandOfInterval))
  ))
}

# The "dailyHazard" calibration of a pooled logistic hazard model that uses time-varying covariates: over
# the person-intervals of its fit sample (each person at risk on intervals 0..lastInterval, initiating in
# the last when y = 1), the observed share of initiations and the mean predicted hazard, per day band
# (.defaultDayBandStarts()) and group (numberOfGroups groups of about equal size by rank, ties together)
# of the covariate part of the linear predictor (all but the intercept and time basis: the baseline
# covariates, their interactions and the time-varying part), and ("dailyHazardCovariate") per level (0,
# non-zero) of each time-varying covariate in `strataIds`. Groups of the hazard itself would mostly follow
# the time basis, which is calibrated per interval by its score equations. Persons are processed in
# blocks of `blockSize`; the person-intervals are aggregated per band and value of the covariate part in
# DuckDB, and the levels from each person's cumulative hazard, so the cost is O(person-intervals +
# episodes).
.dailyHazardCalibration <- function(model, graceEnd, numberOfGroups, cloneCensorWeightData, strataIds, blockSize = 10000) {
  fit <- model$predictions[model$predictions$inFit, , drop = FALSE]
  intervalLength <- as.integer(model$timeBasis$intervalLength)
  nIntervals <- nrow(model$intervals)
  lastInterval <- as.integer(fit$lastDay %/% intervalLength)
  bands <- .intervalBands(.defaultDayBandStarts(graceEnd, model$horizon), model$intervals$startDay, model$horizon)
  nBands <- length(bands$start)
  inBand <- bands$bandOfInterval > 0
  intervals <- seq_len(nIntervals) - 1L
  baseline <- model$intervals$baseline
  linearPredictorOf <- .hazardLinearPredictorFunction(model, fit$rowId, seq_len(nIntervals))
  episodes <- NULL
  if (length(strataIds) > 0) {
    ref <- cloneCensorWeightData$timeVaryingCovariateRef |>
      filter(.data$covariateId %in% !!as.numeric(strataIds)) |>
      select("covariateId", "transform") |>
      collect()
    episodes <- .mapTimeVaryingCovariatesToTibble(tibble(rowId = fit$rowId, lastInterval = lastInterval), cloneCensorWeightData, ref, intervalLength)
    episodes <- episodes[episodes$covariateValue != 0, , drop = FALSE]
    episodes$person <- match(episodes$rowId, fit$rowId)
    # The part of each episode in the bands:
    episodes$fromInterval <- pmax(episodes$fromInterval, min(intervals[inBand]))
    episodes <- episodes[episodes$fromInterval <= episodes$toInterval, , drop = FALSE]
  }
  andromeda <- Andromeda::andromeda()
  on.exit(close(andromeda))
  totals <- matrix(0, nBands, 3)
  levelSums <- list()
  blocks <- split(seq_len(nrow(fit)), (seq_len(nrow(fit)) - 1L) %/% blockSize)
  if (!is.null(episodes)) {
    # The episodes of each block, split once (by the block's index, as the codes of a factor with a level
    # per block):
    blockOf <- structure(as.integer((episodes$person - 1L) %/% blockSize) + 1L, levels = as.character(seq_along(blocks)), class = "factor")
    blockEpisodeRows <- split(seq_len(nrow(episodes)), blockOf)
  }
  for (blockIndex in seq_along(blocks)) {
    block <- blocks[[blockIndex]]
    size <- length(block)
    part <- linearPredictorOf(block, baseline = rep(0, nIntervals))
    eta <- part + rep(baseline, each = size)
    eta[part == -Inf] <- -Inf
    hazard <- stats::plogis(eta)
    atRisk <- outer(lastInterval[block], intervals, ">=") & rep(inBand, each = size)
    started <- outer(lastInterval[block], intervals, "==") & fit$y[block] == 1
    # Runs of person-intervals of one person and band with the same covariate part (person-major order):
    keep <- as.vector(t(atRisk))
    value <- as.vector(t(part))[keep]
    band <- rep(bands$bandOfInterval, size)[keep]
    person <- rep(seq_len(size), each = nIntervals)[keep]
    n <- length(value)
    newRun <- c(TRUE, person[-1] != person[-n] | band[-1] != band[-n] | value[-1] != value[-n])
    run <- cumsum(newRun)
    runs <- tibble(
      band = band[newRun],
      part = value[newRun],
      n = tabulate(run),
      sumHazard = as.vector(rowsum(as.vector(t(hazard))[keep], run)),
      sumStarted = as.vector(rowsum(as.numeric(as.vector(t(started))[keep]), run))
    )
    if (block[1] == 1L) {
      andromeda$runs <- runs
    } else {
      Andromeda::appendToTable(andromeda$runs, runs)
    }
    bandTotals <- rowsum(cbind(runs$n, runs$sumHazard, runs$sumStarted), runs$band)
    totals[as.integer(rownames(bandTotals)), ] <- totals[as.integer(rownames(bandTotals)), ] + bandTotals
    if (!is.null(episodes)) {
      # The sums over the person-intervals with each covariate non-zero, from each person's cumulative
      # hazard (column k + 1: the sum over intervals before k):
      hazard[!atRisk] <- 0
      for (k in seq_len(nIntervals)[-1]) {
        hazard[, k] <- hazard[, k - 1] + hazard[, k]
      }
      cumulative <- cbind(0, hazard)
      blockEpisodes <- episodes[blockEpisodeRows[[blockIndex]], , drop = FALSE]
      local <- match(blockEpisodes$person, block)
      firstBand <- bands$bandOfInterval[blockEpisodes$fromInterval + 1L]
      count <- bands$bandOfInterval[blockEpisodes$toInterval + 1L] - firstBand + 1L
      episode <- rep(seq_len(nrow(blockEpisodes)), count)
      pairBand <- sequence(count, from = firstBand)
      # (Bands that hold no interval's first day are left out.)
      withInterval <- !is.na(bands$firstInterval[pairBand])
      episode <- episode[withInterval]
      pairBand <- pairBand[withInterval]
      lo <- pmax(blockEpisodes$fromInterval[episode], bands$firstInterval[pairBand])
      hi <- pmin(blockEpisodes$toInterval[episode], bands$lastInterval[pairBand])
      personOf <- local[episode]
      # Summed per band and covariate within the block, so that what is kept does not grow with the episodes:
      levelSums[[length(levelSums) + 1]] <- rowsum(cbind(
        n = hi - lo + 1,
        sumHazard = cumulative[cbind(personOf, hi + 2L)] - cumulative[cbind(personOf, lo + 1L)],
        sumStarted = as.numeric(fit$y[block][personOf] == 1 & lastInterval[block][personOf] >= lo & lastInterval[block][personOf] <= hi)
      ), paste(pairBand, blockEpisodes$covariateId[episode]), reorder = FALSE)
    }
  }
  groups <- .andromedaSql(andromeda, sprintf("
    SELECT band,
      groupIndex,
      CAST(SUM(n) AS DOUBLE) AS n,
      SUM(sumHazard) AS sumHazard,
      SUM(sumStarted) AS sumStarted
    FROM (
      SELECT band,
        n,
        sumHazard,
        sumStarted,
        DENSE_RANK() OVER (PARTITION BY band ORDER BY rawGroup) AS groupIndex
      FROM (
        SELECT band,
          n,
          sumHazard,
          sumStarted,
          CEIL((below + 1) * %d / total) AS rawGroup
        FROM (
          SELECT band,
            n,
            sumHazard,
            sumStarted,
            CAST(COALESCE(SUM(n) OVER (PARTITION BY band ORDER BY part ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING), 0) AS DOUBLE) AS below,
            CAST(SUM(n) OVER (PARTITION BY band) AS DOUBLE) AS total
          FROM (
            SELECT band,
              part,
              SUM(n) AS n,
              SUM(sumHazard) AS sumHazard,
              SUM(sumStarted) AS sumStarted
            FROM runs
            GROUP BY band,
              part
          ) perValue
        ) ranked
      ) grouped
    ) numbered
    GROUP BY band,
      groupIndex
    ORDER BY band,
      groupIndex;", as.integer(numberOfGroups)))
  rows <- list(tibble(
    grouping = "dailyHazard",
    covariateId = NA_real_,
    group = as.integer(groups$groupIndex),
    persons = as.integer(groups$n),
    predicted = groups$sumHazard / groups$n,
    observed = groups$sumStarted / groups$n,
    dayBandStart = bands$start[groups$band],
    dayBandEnd = bands$end[groups$band]
  ))
  if (length(strataIds) > 0) {
    # Per band with person-intervals and covariate: the sums with it non-zero (0 without any), and with
    # it zero (the band's totals minus those):
    grid <- expand.grid(band = which(totals[, 1] > 0), covariateId = sort(as.numeric(strataIds)))
    nonZero <- matrix(0, nrow(grid), 3)
    levelSums <- do.call(rbind, levelSums)
    if (!is.null(levelSums) && nrow(levelSums) > 0) {
      sums <- rowsum(levelSums, rownames(levelSums))
      found <- match(paste(grid$band, grid$covariateId), rownames(sums))
      nonZero[!is.na(found), ] <- sums[found[!is.na(found)], ]
    }
    levels <- rbind(
      data.frame(band = grid$band, covariateId = grid$covariateId, group = 0L, totals[grid$band, , drop = FALSE] - nonZero),
      data.frame(band = grid$band, covariateId = grid$covariateId, group = 1L, nonZero)
    )
    colnames(levels) <- c("band", "covariateId", "group", "n", "sumHazard", "sumStarted")
    levels <- levels[levels$n > 0, , drop = FALSE]
    levels <- levels[order(levels$covariateId, levels$band, levels$group), , drop = FALSE]
    rows[[2]] <- tibble(
      grouping = "dailyHazardCovariate",
      covariateId = as.numeric(levels$covariateId),
      group = as.integer(levels$group),
      persons = as.integer(levels$n),
      predicted = levels$sumHazard / levels$n,
      observed = levels$sumStarted / levels$n,
      dayBandStart = bands$start[levels$band],
      dayBandEnd = bands$end[levels$band]
    )
  }
  return(dplyr::bind_rows(rows))
}

# The calibration of `predicted` against `y` in each group of `groups` (sorted).
.calibrationRows <- function(predicted, y, groups, grouping, covariateId = NA_real_) {
  levels <- sort(unique(groups))
  index <- match(groups, levels)
  return(tibble(
    grouping = grouping,
    covariateId = as.numeric(covariateId),
    group = as.integer(levels),
    persons = tabulate(index, nbins = length(levels)),
    predicted = as.vector(tapply(predicted, index, mean)),
    observed = as.vector(tapply(y, index, mean))
  ))
}

#' @export
print.CcwCensoringModelCalibration <- function(x, ...) {
  writeLines("Calibration of the censoring models at the end of the grace period")
  data <- as.data.frame(x)
  overall <- data[data$grouping == "overall", ]
  if (nrow(overall) > 0) {
    groups <- data[data$grouping == "prediction", ]
    key <- function(d) paste(d$strategyId, d$model, d$covariateTimeInteraction, d$graceRegime)
    gaps <- tapply(abs(groups$observed - groups$predicted), key(groups), max)
    summary <- data.frame(
      strategyId = overall$strategyId,
      model = overall$model,
      interaction = overall$covariateTimeInteraction,
      graceRegime = if (is.null(overall$graceRegime)) NA_character_ else overall$graceRegime,
      persons = overall$persons,
      observed = round(overall$observed, 4),
      predicted = round(overall$predicted, 4),
      largestGroupGap = round(as.vector(gaps[key(overall)]), 4)
    )
    writeLines("Calibration in the large, and the largest |observed - predicted| over the groups of the prediction:")
    print(summary, row.names = FALSE)
  }
  selection <- attr(x, "gracePeriodSelection")
  if (!is.null(selection)) {
    .printSelectionFlags(selection)
  }
  writeLines("")
  NextMethod()
  invisible(x)
}

# Groups 1, 2, ... of `x` of about equal size, in increasing order of `x`; tied values share the group
# of the first of them, so there can be fewer than numberOfGroups groups.
.groupByRank <- function(x, numberOfGroups) {
  group <- ceiling(rank(x, ties.method = "min") * numberOfGroups / length(x))
  return(match(group, sort(unique(group))))
}

#' Plot the calibration of the censoring models at the end of the grace period
#'
#' @description
#' Plots, per strategy with a grace period, the observed share of persons who started the treatment
#' by the end of the grace period against the mean predicted probability, per group of the
#' prediction, for each censoring model (each hazard model fit, for example with and without
#' covariate-by-time interactions, gets its own line). Points on the dashed diagonal are well
#' calibrated. Requires the `ggplot2` package. Stops when the calibration has no such rows: no strategy
#' has a grace period, or the initiation hazard models use time-varying covariates and the grace regime
#' is not `"naturalGrace"` (the rows at `G` of such models are not defined, see
#' [computeCensoringModelCalibration()]).
#'
#' @param calibration A tibble as created by [computeCensoringModelCalibration()].
#' @param labels      The labels of strategies 1 (target) and 2 (comparator). If `NULL`, the
#'                    `strategyLabels` attribute of `calibration` is used.
#' @param fileName    Name of the file where the plot should be saved, for example 'plot.png'. See
#'                    [ggplot2::ggsave()] for supported file formats. If `NULL`, the plot is not saved.
#'
#' @return
#' A ggplot object. Use the [ggplot2::ggsave()] function to save to file in a different format.
#'
#' @examples
#' calibration <- data.frame(
#'   strategyId = c(1, 1, 2, 2, 2, 2),
#'   model = c("binary", "binary", "hazard", "hazard", "binary", "binary"),
#'   group = c(1, 2, 1, 2, 1, 2),
#'   persons = 100,
#'   predicted = c(0.2, 0.6, 0.3, 0.7, 0.2, 0.6),
#'   observed = c(0.21, 0.59, 0.2, 0.62, 0.21, 0.59)
#' )
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plotCensoringModelCalibration(calibration)
#' }
#'
#' @export
plotCensoringModelCalibration <- function(calibration,
                                          labels = NULL,
                                          fileName = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  checkmate::assertDataFrame(calibration, add = errorMessages)
  checkmate::assertNames(colnames(calibration), must.include = c("strategyId", "model", "group", "predicted", "observed"), add = errorMessages)
  checkmate::assertCharacter(labels, len = 2, any.missing = FALSE, null.ok = TRUE, add = errorMessages)
  checkmate::assertCharacter(fileName, len = 1, null.ok = TRUE, add = errorMessages)
  checkmate::reportAssertions(collection = errorMessages)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("The ggplot2 package is required to plot the calibration. Please install it.")
  }
  if (is.null(labels)) {
    labels <- attr(calibration, "strategyLabels")
    if (is.null(labels)) {
      labels <- c("Target", "Comparator")
    }
  }

  data <- as.data.frame(calibration)
  if (!is.null(data$grouping)) {
    data <- data[data$grouping == "prediction", ]
  }
  if (nrow(data) == 0) {
    stop(
      "The calibration has no rows at the end of the grace period to plot (grouping \"prediction\"): no strategy has a grace ",
      "period, or its initiation hazard models use time-varying covariates, which have rows at G only with ",
      "graceRegime = \"naturalGrace\" (their daily rows, grouping \"dailyHazard\", are not plotted)"
    )
  }
  data$strategy <- factor(labels[data$strategyId], levels = labels)
  # The hazard models of several fits (with and without interactions) get one label each:
  interaction <- if (is.null(data$covariateTimeInteraction)) rep(NA_character_, nrow(data)) else data$covariateTimeInteraction
  data$modelLabel <- ifelse(
    data$model == "binary",
    "Binary model at the end of the grace period",
    ifelse(is.na(interaction), "1 - S(G | X) from the initiation hazard model", sprintf("1 - S(G | X) from the initiation hazard model (interaction: %s)", interaction))
  )
  # The natural-grace models (probability of starting on day G of the persons who reach it untreated):
  naturalGrace <- !is.null(data$graceRegime) & data$graceRegime %in% "naturalGrace"
  data$modelLabel[naturalGrace] <- paste(data$modelLabel[naturalGrace], "(natural grace: start on day G)")
  modelLabels <- unique(data$modelLabel[order(data$model != "binary", interaction)])
  data$modelLabel <- factor(data$modelLabel, levels = modelLabels)
  colors <- rep(c("#2a78d6", "#eb6834", "#1f9e6e", "#8a5cc2", "#c9a227"), length.out = length(modelLabels))
  names(colors) <- modelLabels
  plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$predicted, y = .data$observed, color = .data$modelLabel)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#888888") +
    ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(~strategy) +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(
      x = "Predicted probability of starting by the end of the grace period",
      y = "Observed share",
      color = "Model"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "top", legend.direction = "vertical", panel.grid.minor = ggplot2::element_blank())
  if (!is.null(fileName)) {
    ggplot2::ggsave(fileName, plot, width = 7, height = 4.5, dpi = 400)
  }
  return(plot)
}
