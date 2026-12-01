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

#' Fit the censoring models
#'
#' @description
#' Fits, for each strategy, the model of artificial censoring (deviation from the strategy) used to
#' compute the inverse probability of censoring weights. Days are relative to the index date (day 0).
#'
#' - `"initiateWithin"` (grace period ending on day `G`), with `initiateWithinModel = "binary"` (the
#'   default): a binary model at `G`. The risk set holds the
#'   persons with no outcome or death on or before day `G` (before day `G` with
#'   `sameDayOrdering = "deviationFirst"`) and `riskEnd >= G`. The response is "started the treatment
#'   on or before day `G`". The model is fit by [CohortMethod::createPs()] on a `CohortMethodData` view
#'   of the risk set, so it gets CohortMethod's covariate tidying, high-correlation check, sampling
#'   and regularization, and the AUC is computed with [CohortMethod::computePsAuc()].
#' - `"initiateWithin"` with `initiateWithinModel = "hazard"`: the model of the hazard of initiation
#'   through `G` described next, the same model as that of a `"notInitiateWithin(G)"` strategy of the
#'   same treatment (shared with such a strategy when the analysis has one), whose `1 - S(G | X)`
#'   gives the weights after `G` (see [createFitCensoringModelsArgs()]).
#' - `"initiateWithin"` with `graceStart = S > 0`: a start before day `S` is a deviation. The binary
#'   model at `G` is fit on the persons who have not started before day `S`, with the response
#'   "started on days `S..G`", and the weights of days up to `S` come from the initiation hazard model
#'   through day `S - 1` (element `early`; the model of a `"notInitiateWithin(S - 1)"` strategy, shared
#'   with one in the analysis). With `initiateWithinModel = "hazard"` the hazard model through `G`
#'   gives both.
#' - `"initiateWithin"` with `graceRegime = "naturalGrace"`: the binary model at `G` is fit on the
#'   persons who reach day `G` untreated (no start before day `G`), with the response "started on day
#'   `G`", the probability of the last-interval weight (with `initiateWithinModel = "hazard"`, the
#'   hazard model through `G` gives it). Only the clones that start on day `G` represent the persons
#'   who reach day `G` untreated after `G`, so when none of these persons starts on day `G` the
#'   regime is not identified: those persons are all censored at `G`, and the risks after `G` stand
#'   for the persons who started before `G` only. `fitCensoringModels()` then warns. A covariate
#'   stratum without starts on day `G` shows in [computePositivity()].
#' - `"notInitiateWithin"` and `"neverInitiate"`: a model of the hazard of initiation. Each person is
#'   at risk of initiating from day 0 until the first of: initiation, the day before an outcome or
#'   death (that day with `"deviationFirst"`), `riskEnd`, and the strategy's horizon `H` (`G`, or the
#'   largest `riskEnd` for `"neverInitiate"`). Days outside this window are never part of the risk
#'   set (structural zeros). With `hazardModelType = "cox"` there is one row per person with
#'   time = last day at risk + 1, fit with a Cyclops Cox model and a Breslow baseline hazard, so the
#'   probability of not initiating on days `0..d` is `S(d | X) = exp(-Lambda0(d + 1) exp(X beta))`.
#'   With `hazardModelType = "logistic"` there is one row per person and interval of
#'   `timeBasis$intervalLength` days (intervals counted from day 0, the last one ending at `H`), fit by
#'   pooled logistic regression with an intercept, the time basis (never penalized) and the
#'   covariates; `S(d | X)` is the product of `1 - h` over the intervals ending on or before day `d`.
#'   With the indicator basis, an interval without initiations gets a hazard of 0, and an interval in
#'   which everyone at risk initiates a hazard of 1 (the limits of the maximum likelihood fit). The rows
#'   of these intervals are left out of the fit, and the first remaining interval is the reference.
#'   With `covariateTimeInteraction = "day0"` (the default) or `"interval"`, the pooled logistic model
#'   also has the products of the covariates with an indicator of day 0 (of the first interval with
#'   longer intervals), or with each time-basis column, penalized like the covariates (see
#'   [createFitCensoringModelsArgs()]). An interaction column that takes a single value over the
#'   intervals in the fit would duplicate the covariates, so it is left out, with a message: for
#'   example `"day0"` with 7-day intervals and `G = 7` when nobody starts on day 7, so the first
#'   interval is the only one fit.
#' - `"notInitiateWithin"` with `postGraceModel = "binary"` (not the default, `"hazard"`): also the binary model at `G`
#'   of an `"initiateWithin(G)"` strategy of the same treatment (shared with such a strategy when the
#'   analysis has one), which gives the weights after `G` (see [createFitCensoringModelsArgs()]).
#'
#' Hazard models are fit per strategy horizon, and a fit is shared only between strategies with the
#' same treatment and horizon whose risk sets are the same: `"notInitiateWithin"` strategies, and
#' `"initiateWithin"` strategies with `initiateWithinModel = "hazard"`, with the same `G`, or
#' `"neverInitiate"` strategies. Each model also has a numerator model without covariates, fit on
#' the same rows, used to stabilize the weights: the marginal probability of starting by `G` (binary),
#' the Breslow cumulative hazard of a model without covariates (Cox), or the pooled logistic model
#' with the time basis only. If the pooled logistic numerator model fails and `stopOnError = FALSE`,
#' an intercept-only numerator is used and the error is recorded in the diagnostics.
#'
#' The default, `hazardModelType = "logistic"` with a daily indicator basis, is the exact
#' discrete-time hazard of initiation. The Cox model treats initiation days as continuous times with
#' Breslow ties, so `exp(-Lambda0(d + 1) exp(X beta))` is not the probability of no initiation on days
#' `0..d` when the daily probability of initiating is large (for example `exp(-0.3) = 0.74` against
#' `1 - 0.3 = 0.7` for one day, as when many persons start on day 0). The error builds up over the
#' days of the horizon, so the bias of the Cox weights grows with the horizon and with each person's
#' daily probability of initiating, and is largest for `"neverInitiate"` strategies. The resulting
#' weights do not reproduce the population, and weighted risks can be biased when initiation is
#' confounded. For long horizons, prefer the pooled logistic model, with a longer `intervalLength` if
#' daily intervals are too costly.
#'
#' `maxCohortSizeForFitting` (`0`: no sampling) applies to every model. The binary models sample
#' their starters and non-starters to at most that many each (through [CohortMethod::createPs()]). A
#' hazard model whose risk set holds more persons than that is fit on a uniform sample of that many
#' persons, with all their rows, drawn with the seed of `control` (1 when it has none) without
#' changing the caller's random number stream: its numerator and denominator models, the
#' cross-validation of the prior and the high-correlation check use the sample, and the linear
#' predictor is then computed for every person of the risk set. A uniform sample of persons needs no
#' correction of the intercept. With the indicator time basis, an interval in which no sampled person,
#' or every one, at risk initiates, but not so in the whole risk set, gets the observed hazard of the
#' whole risk set (shifted by the mean linear predictor of its persons in the model with covariates),
#' so that persons outside the sample keep finite weights. A sample with no initiations, from a risk
#' set with some, is not used: the model is then fit on the whole risk set. The diagnostics of each
#' model record whether it was sampled.
#'
#' With `useCovariates = FALSE` the models have only an intercept and time, so they equal their
#' numerator models.
#'
#' Records of day 0 can follow the treatment decision of that day (for example the diagnoses of the
#' visit at which a drug is prescribed). Every censoring model predicts initiation on day 0: the binary
#' model of an `"initiateWithin"` strategy (with `graceStart = 0`) the probability of starting on days
#' `0..G`, and the hazard models of `"notInitiateWithin"` and `"neverInitiate"` strategies the hazard
#' of starting from day 0 on. So the function warns (once, naming the strategies) if the models use
#' covariates whose windows end on day 0 or later: those of analyses with `endDay >= 0` in
#' `cloneCensorWeightData$analysisRef`, as with FeatureExtraction's default `endDays = 0`. Extract the
#' covariates with `endDays = -1` instead.
#'
#' @param clones                 An object of type [CcwClones] as created by `createClones()`.
#' @param cloneCensorWeightData  An object of type [CloneCensorWeightData] holding the baseline
#'                               covariates of the persons in `clones`.
#' @param fitCensoringModelsArgs An object of type `FitCensoringModelsArgs` as created using
#'                               [createFitCensoringModelsArgs()].
#' @param .fixedPriorVariances   For internal use (the bootstrap): `NULL`, or a list named by
#'                               `strategyId` (`"1"`, `"2"`) of prior variances, and by
#'                               `"<strategyId>.postGrace"` for the binary model of a
#'                               `"notInitiateWithin"` strategy's weights after the grace period, and
#'                               `"<strategyId>.early"` for the hazard model of the days before the
#'                               `graceStart` of an `"initiateWithin"` strategy. For a model in the list, its covariate model is fit with that prior variance
#'                               and without cross-validation.
#' @param .sourcePersonSeqIds    For internal use (the bootstrap): `NULL`, or a data frame with the
#'                               `personSeqId` of each person and the `sourcePersonSeqId` of the person
#'                               it is a copy of. Copies of one person stay in one cross-validation fold
#'                               of every censoring model.
#' @param .subsampleSeed         For internal use (the bootstrap): `NULL`, or the seed of the samples
#'                               of the hazard models' risk sets (see `maxCohortSizeForFitting`), in
#'                               place of the seed of `control`.
#'
#' @return
#' An object of class `CcwCensoringModels`: a list with one element per strategy (in strategy order),
#' each a list with
#'
#' - `strategyId`, `type`, `treatment`, `kind` (`"binary"` or `"hazard"`; `"hazard"` for an
#'   `"initiateWithin"` strategy with `initiateWithinModel = "hazard"`), `modelType` (`"binary"`,
#'   `"cox"` or `"logistic"`), and `horizon` (`G`, or the largest `riskEnd` for `"neverInitiate"`).
#' - `coefficients` (named by covariate ID; `"(Intercept)"`, the time-basis columns and the
#'   interactions, named `"<covariateId>:<column>"`, for the logistic model) and `priorVariance` (`NA`
#'   without a prior).
#' - `predictions`: a tibble with `rowId` and `propensityScore` (binary) or `linearPredictor` (the
#'   covariate part of the linear predictor, hazard models) for every person in the risk set, with the
#'   person's `personSeqId`, `y` (started by `G`, or initiated on the last day at risk), `lastDay` (the
#'   last day at risk, hazard models only) and `inFit` (whether the person was in the sample the model
#'   was fit on; `NA` for a binary model fit on a sample drawn by `CohortMethod::createPs()`).
#' - For Cox: `baselineHazard`, a tibble `time, cumHazard` (Breslow, at the initiation times, on the
#'   scale time = day + 1). For logistic: `timeBasis` (the settings, interval length, number of
#'   intervals, the basis matrix, and the intervals with a hazard of 0 or 1), `intervals`, a tibble
#'   `k, startDay, endDay, baseline` with the intercept plus time-basis part of the linear predictor of
#'   each interval (`-Inf` or `Inf` for a hazard of 0 or 1), and `interactions`: the
#'   `covariateTimeInteraction` setting (`type`), the interaction `basis` (a matrix with one row per
#'   interval and one column per interaction column, which multiplies every covariate), and
#'   `predictions`, a tibble `rowId, columnIndex, value` with the covariate part of each interaction
#'   column's coefficients per person (non-zero values only). The linear predictor of a person in
#'   interval `k` is `baseline + linearPredictor + sum(basis[k, ] * value)`.
#' - `numerator`: the model without covariates (`propensityScore`; `baselineHazard`; or
#'   `coefficients` and `intervals`).
#' - `diagnostics`: risk-set size, number of rows in the fit, events (initiations or starts by `G`),
#'   the AUC (binary models), the fitting status, and the sample the model was fit on (see
#'   `maxCohortSizeForFitting`): `sampled` (`TRUE` when it was fit on a sample of the risk set),
#'   `sampleSize` (persons) and `sampleEvents`. Pooled logistic models also record the `engine` that fit
#'   them (`pooledLogisticEngine`).
#' - `postGrace` (`"notInitiateWithin"` strategies with `postGraceModel = "binary"` only): the binary
#'   model at `G` whose `1 - propensityScore` gives the weights after `G`, a list with the elements of
#'   a binary model above (`kind`, `horizon`, `modelType`, `coefficients`, `priorVariance`,
#'   `predictions`, `numerator`, `diagnostics`).
#' - `"initiateWithin"` strategies only: `graceStart` and `graceRegime`; `firstDay` (binary models fit
#'   on the persons who have not started before a day `firstDay > 0`: `graceStart`, or `G` with
#'   `graceRegime = "naturalGrace"`); and `early` (with `graceStart > 0` and
#'   `initiateWithinModel = "binary"`), the initiation hazard model through `graceStart - 1`, a list
#'   with the elements of a hazard model above.
#' - `timeVarying` (only in models that use time-varying covariates, with `useTimeVaryingCovariates =
#'   TRUE` in [createFitCensoringModelsArgs()]: the pooled logistic hazard models, and the binary model
#'   at `G` under `graceRegime = "naturalGrace"`): a list with `covariateIds` (the time-varying covariates
#'   in the model) and `diagnostics`, whose `levels` table gives, per covariate that is not penalized and
#'   level (`"nonZero"`, `"zero"`), the person-intervals and initiations of a hazard model (persons and
#'   starters on day `G` of the binary model). In a hazard model, a non-zero level in which nobody
#'   initiates is a structural zero: its person-intervals leave the fit, with a hazard of 0 (coefficient
#'   `-Inf`); a level in which everybody initiates, or a zero level in which nobody does (every initiation
#'   has the covariate non-zero), stops the fit, or with `stopOnError = FALSE` leaves the covariate out
#'   (remedies: `excludeCovariateIds`, or `penalizeCustomTimeVaryingCovariates = TRUE`). With the
#'   indicator time basis (one parameter per interval), a binary covariate whose levels pass these checks
#'   but that is separated within the intervals (in every interval either nobody with it zero initiates or
#'   everyone at risk with it non-zero does, the same the other way round, or it takes one value within
#'   every interval) has no finite coefficient either, and stops in the same way. The checks are
#'   repeated on the person-intervals that remain after a structural zero leaves. When the model is fit on
#'   a sample (`maxCohortSizeForFitting`, `maxPieceInflation`) and such a level does not hold in the whole
#'   risk set, the model is fit on the whole risk set (with a message) when its budget allows, and
#'   otherwise this stops in the same way. In the binary model at `G`, the persons of a level (zero or
#'   non-zero) in which nobody starts leave its fit with a probability of 0, and those of a level in which
#'   everybody starts with 1, again until no level of the remaining persons is separated. Hazard models
#'   also have `predictions`, a tibble `rowId, fromInterval, toInterval, value` with the time-varying part
#'   of the linear predictor of every person of the risk set on the intervals `fromInterval..toInterval`
#'   (up to the person's last interval at risk; non-zero values only), which the linear predictor of
#'   interval `k` adds; and the `diagnostics` `piecesPerPerson` (mean and maximum, `"plr"`),
#'   `pieceStorage` (`"plr"`: `"parentRows"` or `"copied"`, how the fit stored the baseline covariates, see
#'   `pieceStorage` in [createFitCensoringModelsArgs()]),
#'   `cyclopsValues` and `cyclopsValuesWithoutTimeVarying` (the values of the fit with and without them,
#'   counted for its budget, see `maxPieceInflation`), `fitSample` (the persons before and after the
#'   budget) and `predictionRows`.
#'
#' The `metaData` attribute holds the outcome ID, same-day ordering, competing events, strategies and
#' the settings.
#'
#' @example inst/examples/clones.R
#' @examples
#' # Without the baseline covariates, to keep the example fast (by default the models use all
#' # covariates, with a cross-validated prior):
#' censoringModels <- fitCensoringModels(
#'   clones = clones,
#'   cloneCensorWeightData = data,
#'   fitCensoringModelsArgs = createFitCensoringModelsArgs(useCovariates = FALSE)
#' )
#' censoringModels[[2]]$diagnostics
#' close(clones)
#' close(data)
#'
#' @export
fitCensoringModels <- function(clones,
                               cloneCensorWeightData,
                               fitCensoringModelsArgs = createFitCensoringModelsArgs(),
                               .fixedPriorVariances = NULL,
                               .sourcePersonSeqIds = NULL,
                               .subsampleSeed = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  .assertCcwClones(clones, add = errorMessages)
  .assertCloneCensorWeightData(cloneCensorWeightData, add = errorMessages)
  checkmate::assertR6(fitCensoringModelsArgs, "FitCensoringModelsArgs", add = errorMessages)
  checkmate::assertList(.fixedPriorVariances, types = "numeric", null.ok = TRUE, add = errorMessages)
  if (!is.null(.fixedPriorVariances)) {
    checkmate::assertSubset(names(.fixedPriorVariances), c("1", "2", "1.postGrace", "2.postGrace", "1.early", "2.early"), empty.ok = FALSE, add = errorMessages)
  }
  checkmate::assertDataFrame(.sourcePersonSeqIds, null.ok = TRUE, add = errorMessages)
  checkmate::assertInt(.subsampleSeed, null.ok = TRUE, add = errorMessages)
  if (!is.null(.sourcePersonSeqIds)) {
    checkmate::assertNames(names(.sourcePersonSeqIds), must.include = c("personSeqId", "sourcePersonSeqId"), add = errorMessages)
  }
  checkmate::reportAssertions(collection = errorMessages)

  return(.fitCensoringModelsWithFits(
    clones = clones,
    cloneCensorWeightData = cloneCensorWeightData,
    fitCensoringModelsArgs = fitCensoringModelsArgs,
    fixedPriorVariances = .fixedPriorVariances,
    sourcePersonSeqIds = .sourcePersonSeqIds,
    subsampleSeed = .subsampleSeed
  )$models)
}

# fitCensoringModels() with a cache of fits: `fits` is a list of fitted models named by
# .censoringFitKey() (from earlier calls, possibly with other design choices, or from
# .censoringFitsFromModels()), and a model whose key is in it is reused, not refit. Returns a list with
# the CcwCensoringModels `models` and the `fits`, with the new ones added. Callers that fit several
# variants of the same analysis warn about day-0 covariate windows, and about natural-grace regimes
# without starts on day G, once.
.fitCensoringModelsWithFits <- function(clones,
                                        cloneCensorWeightData,
                                        fitCensoringModelsArgs,
                                        fixedPriorVariances = NULL,
                                        sourcePersonSeqIds = NULL,
                                        subsampleSeed = NULL,
                                        fits = list(),
                                        warnDay0CovariateWindows = TRUE,
                                        warnNaturalGrace = TRUE,
                                        refit = NULL) {
  metaData <- attr(clones, "metaData")
  strategies <- metaData$strategies
  for (strategy in strategies) {
    if (length(strategy$prohibitedTreatments) > 0) {
      stop("Not yet supported in this version: censoring models for strategies with prohibitedTreatments")
    }
  }
  .checkInitiateWithinHazardGrid(strategies, fitCensoringModelsArgs)
  useTimeVarying <- isTRUE(fitCensoringModelsArgs$useTimeVaryingCovariates)
  if (useTimeVarying) {
    if (!"timeVaryingCovariates" %in% names(cloneCensorWeightData)) {
      stop("useTimeVaryingCovariates = TRUE, but the data have no time-varying covariates: extract them with timeVaryingCovariateSettings in createGetDbCloneCensorWeightDataArgs()")
    }
    .checkTimeVaryingStrategies(strategies, fitCensoringModelsArgs)
    # The reweight bootstrap's replicates use the data the full-data fit checked:
    if (is.null(refit)) {
      .checkTimeVaryingCovariates(cloneCensorWeightData)
    }
  }
  # Before any fit, so that a long run does not stop late:
  if (fitCensoringModelsArgs$hazardModelType == "logistic" && fitCensoringModelsArgs$pooledLogisticEngine == "plr" && !.cyclopsHasPooledLogistic()) {
    stop(sprintf("pooledLogisticEngine = \"plr\" needs a Cyclops with pooled logistic regression (modelType = \"plr\"), which the loaded Cyclops %s does not have. Install one that has it, or use pooledLogisticEngine = \"lr\", which gives the same fit with more memory", utils::packageVersion("Cyclops")))
  }
  if (useTimeVarying && .usesHazardModel(strategies, fitCensoringModelsArgs$initiateWithinModel) &&
    fitCensoringModelsArgs$hazardModelType == "logistic" && fitCensoringModelsArgs$pooledLogisticEngine == "plr" &&
    !identical(fitCensoringModelsArgs$pieceStorage, "copied") && !.cyclopsHasParentRows()) {
    rlang::inform(paste0("The loaded Cyclops ", utils::packageVersion("Cyclops"), " has no parent rows (convertToCyclopsData(parentCovariates =)): the pooled logistic fits copy each person's baseline covariates to each piece, which takes more memory, so the fit budget may reduce their sample"),
      .frequency = "once", .frequency_id = "CloneCensorWeight.noParentRows"
    )
  }
  if (warnDay0CovariateWindows) {
    .warnDay0CovariateWindows(strategies, cloneCensorWeightData, fitCensoringModelsArgs)
  }
  sameDayOrdering <- metaData$sameDayOrdering
  persons <- clones$persons |>
    collect()
  # The unit of the censoring models' cross-validation folds: the person, or in a bootstrap replicate
  # the person a copy was drawn from, so that the rows of one person never score each other.
  persons$subjectId <- persons$personSeqId
  if (!is.null(sourcePersonSeqIds)) {
    persons$subjectId <- sourcePersonSeqIds$sourcePersonSeqId[match(persons$personSeqId, sourcePersonSeqIds$personSeqId)]
  }
  # The reweight bootstrap (.reweightReplicate()): each person's frequency weight, the number of times
  # the replicate drew them. Persons not drawn are left out, as they are from the copies of the copy
  # bootstrap; `allPersons` (frequency 1) builds the full-data Cyclops data that replicates refit.
  allPersons <- NULL
  if (!is.null(refit)) {
    persons[["frequency"]] <- rep(1, nrow(persons))
    allPersons <- persons
    persons[["frequency"]] <- refit$counts$count[match(persons$personSeqId, refit$counts$personSeqId)]
    persons[["frequency"]][is.na(persons[["frequency"]])] <- 0
    persons <- persons[persons[["frequency"]] > 0, , drop = FALSE]
  }
  timeVaryingRef <- NULL
  if (useTimeVarying) {
    timeVaryingRef <- .timeVaryingCovariateRef(cloneCensorWeightData, fitCensoringModelsArgs)
  }
  if (warnNaturalGrace && fitCensoringModelsArgs$graceRegime == "naturalGrace") {
    tvValues <- NULL
    if (useTimeVarying) {
      binaryRef <- timeVaryingRef[timeVaryingRef$isBinary == "Y", , drop = FALSE]
      tvValues <- function(rowIds, day) .timeVaryingValuesOnDay(cloneCensorWeightData, binaryRef, rowIds, day)
    }
    .warnNoNaturalGraceStarts(strategies, persons, sameDayOrdering, tvValues)
  }
  maxRiskEnd <- if (nrow(persons) == 0) 0L else max(persons$riskEnd)
  if (useTimeVarying && warnDay0CovariateWindows) {
    .warnTimeVaryingCovariates(strategies, cloneCensorWeightData, fitCensoringModelsArgs, timeVaryingRef, maxRiskEnd)
  }
  argsList <- fitCensoringModelsArgs$toList()
  # NULL pieceStorage with the switch on (args built by hand) is the default, as in .useParentRows(), so the
  # fit keys and the models' settings say "parentRows" (settings without it, saved before it existed, are
  # "copied"):
  if (useTimeVarying && is.null(argsList$pieceStorage)) {
    argsList$pieceStorage <- "parentRows"
  }
  if (is.null(subsampleSeed)) {
    subsampleSeed <- .defaultSubsampleSeed(fitCensoringModelsArgs)
  }

  models <- list()
  # The keys of the fits used by this call: a key used by an earlier strategy is shared with it.
  used <- character(0)
  # Fits a model, or reuses the fit of an earlier strategy, or from `fits`, with the same key. The
  # binary model at G that gives a notInitiateWithin(G) strategy's weights after G is shared with an
  # initiateWithin(G) strategy of the same treatment: their risk sets are the same (both use the
  # analysis' sameDayOrdering). So is the hazard model through G of a notInitiateWithin(G) strategy and
  # of an initiateWithin(G) strategy with initiateWithinModel = "hazard".
  # A pooled logistic hazard model whose interaction columns are all left out (.createInteractionBasis())
  # is the model without interactions, so it is also kept under the key of covariateTimeInteraction =
  # "none" (`noneKey`), and a request with another setting whose interaction basis is empty reuses it,
  # recorded with the requested setting (.relabelInteractions()). Not in the reweight bootstrap's refits,
  # whose keys also name their cache of the full data.
  interaction <- fitCensoringModelsArgs$covariateTimeInteraction
  # `usesTimeVarying`: whether the model uses the time-varying covariates (.usesTimeVaryingCovariates());
  # the keys of those that do not leave out their settings, so that they are shared with fits without them.
  getFit <- function(component, kind, treatment, horizon, fixedVariance, description, shareMessage, firstDay = 0L, usesTimeVarying = FALSE) {
    key <- .censoringFitKey(component, treatment, horizon, fixedVariance, argsList, usesTimeVarying)
    noneKey <- if (kind == "hazard" && is.null(refit)) .noInteractionsFitKey(component, treatment, horizon, fixedVariance, argsList, usesTimeVarying) else NULL
    if (key %in% used) {
      message(shareMessage)
    } else if (key %in% names(fits)) {
      fitType <- fits[[key]]$interactions$type
      if (kind == "hazard" && !is.null(fitType) && fitType != interaction) {
        # The model of another setting kept as the model without interactions:
        message(sprintf("Reusing the fitted %s (fit with covariateTimeInteraction = \"%s\", whose interaction columns are all left out): it is the model without interactions", description, fitType))
        fits[[key]] <<- .relabelInteractions(fits[[key]], interaction)
      } else {
        message("Reusing the fitted ", description)
      }
    } else {
      # With a model without interactions kept, whether this one would have interaction columns, from
      # its risk set and the sample it would be fit on (no covariates, no fit). Without, it is that model;
      # with, the fit uses what was built.
      built <- if (!is.null(noneKey) && noneKey %in% names(fits)) buildHazardSample(treatment, horizon, description) else NULL
      if (!is.null(built) && ncol(built$grid$interactionBasis) == 0) {
        message(sprintf(
          "Reusing the fitted %s (fit with covariateTimeInteraction = \"%s\"): with \"%s\" it has no interaction columns either, so it is the same model",
          description, fits[[noneKey]]$interactions$type, interaction
        ))
        # Says so as the fit would (.messageDroppedInteractions()), which it does when the model has
        # covariates:
        grid <- built$grid
        if (.hasCovariateCoefficients(fits[[noneKey]])) {
          requested <- if (interaction == "day0") "day0" else colnames(grid$basis)
          .messageDroppedInteractions(interaction, requested, colnames(grid$interactionBasis), grid$rowIntervals, grid$nIntervals, grid$intervalLength, description)
        }
        fits[[key]] <<- .relabelInteractions(fits[[noneKey]], interaction)
      } else {
        fits[[key]] <<- fitModel(kind, treatment, horizon, fixedVariance, description, firstDay, key, built, usesTimeVarying)
        if (!is.null(noneKey) && !noneKey %in% names(fits) && .hasNoInteractionColumns(fits[[key]])) {
          fits[[noneKey]] <<- fits[[key]]
        }
      }
    }
    used <<- c(used, key)
    return(fits[[key]])
  }
  # The risk set of the pooled logistic hazard model through `horizon`, the sample it is fit on (with the
  # messages of .sampleRiskSet(), which the fit gives after its own) and its grid (.logisticHazardGrid()).
  buildHazardSample <- function(treatment, horizon, description) {
    treatmentDay <- if (treatment == "treatment") persons$treatmentDay else persons$comparatorTreatmentDay
    riskSet <- .getHazardRiskSet(persons, treatmentDay, horizon, sameDayOrdering)
    messages <- character(0)
    fitSet <- withCallingHandlers(
      .sampleRiskSet(riskSet, fitCensoringModelsArgs$maxCohortSizeForFitting, subsampleSeed, description),
      message = function(m) {
        messages <<- c(messages, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    return(list(riskSet = riskSet, fitSet = fitSet, messages = messages, grid = .logisticHazardGrid(fitSet, horizon, fitCensoringModelsArgs)))
  }
  # `built`: NULL, or the hazard model's risk set, sample and grid from buildHazardSample().
  fitModel <- function(kind, treatment, horizon, fixedVariance, description, firstDay, key, built = NULL, usesTimeVarying = FALSE) {
    treatmentDay <- if (treatment == "treatment") persons$treatmentDay else persons$comparatorTreatmentDay
    prior <- .getCensoringPrior(fitCensoringModelsArgs$prior, fixedVariance)
    message("Fitting ", description)
    # Errors (for example CohortMethod::createPs()'s high-correlation check, which speaks of the
    # "treatment") name the model that failed:
    model <- tryCatch(
      {
        if (kind == "binary") {
          riskSet <- .getBinaryRiskSet(persons, treatmentDay, horizon, sameDayOrdering, firstDay)
          # The natural-grace binary model at G uses the time-varying covariates on day G:
          binaryTimeVarying <- NULL
          if (usesTimeVarying) {
            binaryTimeVarying <- list(values = .timeVaryingValuesOnDay(cloneCensorWeightData, timeVaryingRef, riskSet$rowId, horizon), ref = timeVaryingRef)
          }
          if (is.null(refit)) {
            .fitBinaryCensoringModel(riskSet, cloneCensorWeightData, fitCensoringModelsArgs, prior, timeVarying = binaryTimeVarying)
          } else {
            .fitWeightedBinaryCensoringModel(riskSet, cloneCensorWeightData, fitCensoringModelsArgs, prior, subsampleSeed, timeVarying = binaryTimeVarying)
          }
        } else {
          riskSet <- if (is.null(built)) .getHazardRiskSet(persons, treatmentDay, horizon, sameDayOrdering) else built$riskSet
          hazardTimeVarying <- if (usesTimeVarying) list(ref = timeVaryingRef, seed = subsampleSeed) else NULL
          if (usesTimeVarying && !is.null(refit)) {
            # The interval-mapped time-varying covariates of the full risk set, cached for this process's
            # replicates, which take their persons' rows from them (.getRiskSetTimeVaryingCovariates()):
            hazardTimeVarying$mapped <- .refitEntry(refit, paste(key, "timeVarying"), function() {
              allTreatmentDay <- if (treatment == "treatment") allPersons$treatmentDay else allPersons$comparatorTreatmentDay
              fullRiskSet <- .getHazardRiskSet(allPersons, allTreatmentDay, horizon, sameDayOrdering)
              intervalLength <- fitCensoringModelsArgs$timeBasis$intervalLength
              persons <- tibble(rowId = fullRiskSet$rowId, lastInterval = as.integer(fullRiskSet$lastDay %/% intervalLength))
              return(.mapTimeVaryingCovariatesToTibble(persons, cloneCensorWeightData, timeVaryingRef, intervalLength))
            })
          }
          fitHazard <- if (fitCensoringModelsArgs$hazardModelType == "cox") {
            function(riskSet, fitSet, modelRefit) .fitCoxCensoringModel(riskSet, cloneCensorWeightData, fitCensoringModelsArgs, prior, fitSet, modelRefit)
          } else {
            function(riskSet, fitSet, modelRefit) .fitLogisticCensoringModel(riskSet, horizon, cloneCensorWeightData, fitCensoringModelsArgs, prior, description, fitSet, modelRefit, grid = built$grid, timeVarying = hazardTimeVarying)
          }
          if (is.null(refit)) {
            if (is.null(built)) {
              fitSet <- .sampleRiskSet(riskSet, fitCensoringModelsArgs$maxCohortSizeForFitting, subsampleSeed, description)
            } else {
              for (sampleMessage in built$messages) {
                message(sampleMessage, appendLF = FALSE)
              }
              fitSet <- built$fitSet
            }
            fitHazard(riskSet, fitSet, NULL)
          } else {
            fitSet <- .sampleWeightedRiskSet(riskSet, fitCensoringModelsArgs$maxCohortSizeForFitting, subsampleSeed, description)
            entry <- .refitEntry(refit, key, function() {
              allTreatmentDay <- if (treatment == "treatment") allPersons$treatmentDay else allPersons$comparatorTreatmentDay
              fullRiskSet <- .getHazardRiskSet(allPersons, allTreatmentDay, horizon, sameDayOrdering)
              maxSize <- fitCensoringModelsArgs$maxCohortSizeForFitting
              # A full risk set that the full-data fit samples is not kept: every replicate fits its own sample.
              if (maxSize > 0 && nrow(fullRiskSet) > maxSize) {
                return(list())
              }
              return(fitHazard(fullRiskSet, fullRiskSet, list(buildOnly = TRUE)))
            })
            fitHazard(riskSet, fitSet, c(refit[c("warmStart", "startingFits")], list(entry = entry, startingKey = .startingFitKey(key))))
          }
        }
      },
      error = function(e) stop(sprintf("Fitting the %s failed: %s", description, conditionMessage(e)), call. = FALSE)
    )
    # The binary model of the persons who have not started before day firstDay > 0 (graceStart, or G
    # with graceRegime = "naturalGrace") records that day:
    return(c(list(kind = kind, horizon = horizon), if (firstDay > 0) list(firstDay = as.integer(firstDay)), model))
  }
  for (strategyId in seq_along(strategies)) {
    strategy <- strategies[[strategyId]]
    horizon <- if (strategy$type == "neverInitiate") as.integer(maxRiskEnd) else as.integer(strategy$graceEnd)
    kind <- if (strategy$type == "initiateWithin" && fitCensoringModelsArgs$initiateWithinModel == "binary") "binary" else "hazard"
    firstDay <- if (kind == "binary") .binaryModelFirstDay(strategy, fitCensoringModelsArgs$graceRegime) else 0L
    if (kind == "binary") {
      description <- sprintf(
        "binary censoring model at day %d%s for strategy %d (%s)",
        horizon, if (firstDay > 0) sprintf(" of the persons who have not started before day %d", firstDay) else "", strategyId, strategy$label
      )
    } else {
      description <- sprintf(
        "%s initiation hazard model through day %d for strategy %d (%s)",
        fitCensoringModelsArgs$hazardModelType, horizon, strategyId, strategy$label
      )
    }
    models[[strategyId]] <- c(
      list(strategyId = strategyId, type = strategy$type, treatment = strategy$treatment),
      getFit(
        component = .censoringFitComponent(kind, strategy$type, firstDay),
        kind = kind,
        treatment = strategy$treatment,
        horizon = horizon,
        fixedVariance = fixedPriorVariances[[as.character(strategyId)]],
        description = description,
        shareMessage = sprintf("Strategy %d shares the censoring model of an earlier strategy", strategyId),
        firstDay = firstDay,
        usesTimeVarying = .usesTimeVaryingCovariates(fitCensoringModelsArgs, kind, strategy$type, fitCensoringModelsArgs$graceRegime)
      )
    )
    if (strategy$type == "initiateWithin") {
      models[[strategyId]]$graceStart <- as.integer(strategy$graceStart)
      models[[strategyId]]$graceRegime <- fitCensoringModelsArgs$graceRegime
      # With graceStart > 0 and the binary model at G, the weights of the days before graceStart come from
      # the initiation hazard model through graceStart - 1 (that of a notInitiateWithin(graceStart - 1)
      # strategy). With initiateWithinModel = "hazard", the hazard model through G gives them.
      if (strategy$graceStart > 0 && kind == "binary") {
        earlyHorizon <- as.integer(strategy$graceStart - 1L)
        models[[strategyId]]$early <- getFit(
          component = "hazard",
          kind = "hazard",
          treatment = strategy$treatment,
          horizon = earlyHorizon,
          fixedVariance = fixedPriorVariances[[paste0(strategyId, ".early")]],
          description = sprintf(
            "%s initiation hazard model through day %d for the days before the grace period of strategy %d (%s)",
            fitCensoringModelsArgs$hazardModelType, earlyHorizon, strategyId, strategy$label
          ),
          shareMessage = sprintf("Strategy %d shares the initiation hazard model through day %d of an earlier strategy for the days before its grace period", strategyId, earlyHorizon),
          usesTimeVarying = useTimeVarying
        )
      }
    }
    if (strategy$type == "notInitiateWithin" && fitCensoringModelsArgs$postGraceModel == "binary") {
      models[[strategyId]]$postGrace <- getFit(
        component = "binary",
        kind = "binary",
        treatment = strategy$treatment,
        horizon = horizon,
        fixedVariance = fixedPriorVariances[[paste0(strategyId, ".postGrace")]],
        description = sprintf(
          "binary censoring model at day %d for the weights after the grace period of strategy %d (%s)",
          horizon, strategyId, strategy$label
        ),
        shareMessage = sprintf("Strategy %d shares the binary model at day %d of an earlier strategy for its weights after the grace period", strategyId, horizon)
      )
    }
  }
  attr(models, "metaData") <- list(
    outcomeId = metaData$outcomeId,
    sameDayOrdering = sameDayOrdering,
    competingEvents = metaData$competingEvents,
    strategies = strategies,
    fitCensoringModelsArgs = argsList
  )
  class(models) <- "CcwCensoringModels"
  return(list(models = models, fits = fits))
}

# Fits shared between strategies and calls -----------------------------------------------------------

# The fitted model a strategy's censoring model is: the binary model at G ("binary"), the initiation
# hazard model through G of notInitiateWithin(G) and of initiateWithin(G) with initiateWithinModel =
# "hazard" ("hazard"), or the initiation hazard model of neverInitiate ("neverInitiate"), which never
# shares a fit with the others (Phase1Contracts section 5.3).
.censoringFitComponent <- function(kind, type, firstDay = 0L) {
  if (kind == "binary") {
    # The binary model of the persons who have not started before day firstDay > 0 has another risk set:
    return(if (firstDay > 0) sprintf("binaryFrom%d", as.integer(firstDay)) else "binary")
  }
  return(if (type == "neverInitiate") "neverInitiate" else "hazard")
}

# The key of a fitted model: its component (.censoringFitComponent()), treatment, horizon, fixed prior
# variance ("cv": none) and the settings (`argsList`, from FitCensoringModelsArgs$toList()) the fit
# depends on. The design choices postGraceModel and initiateWithinModel choose between fits, so they
# are not part of it, the binary model at G does not depend on the hazard model's settings, and the Cox
# hazard model not on those of the pooled logistic one (timeBasis, covariateTimeInteraction and
# pooledLogisticEngine). Every model depends on maxCohortSizeForFitting (and the seed of control, which
# draws the hazard models' samples). A model that does not use the time-varying covariates
# (`usesTimeVarying` FALSE, .usesTimeVaryingCovariates()) does not depend on their settings, so that it is
# shared between analyses with and without them; settings without them have none.
.censoringFitKey <- function(component, treatment, horizon, fixedVariance, argsList, usesTimeVarying = TRUE) {
  argsList$postGraceModel <- NULL
  argsList$initiateWithinModel <- NULL
  argsList$graceRegime <- NULL
  if (!usesTimeVarying) {
    argsList[intersect(names(argsList), .timeVaryingFitFields)] <- NULL
  }
  # The number of threads (set by runCcwAnalyses() from its multi-threading settings) does not change
  # the fit:
  argsList$control$threads <- NULL
  if (startsWith(component, "binary")) {
    argsList$hazardModelType <- NULL
    argsList$timeBasis <- NULL
    argsList$covariateTimeInteraction <- NULL
    argsList$pooledLogisticEngine <- NULL
  } else if (identical(argsList$hazardModelType, "cox")) {
    # The Cox hazard model does not use the settings of the pooled logistic one:
    argsList$timeBasis <- NULL
    argsList$covariateTimeInteraction <- NULL
    argsList$pooledLogisticEngine <- NULL
  }
  # pieceStorage matters only to the "plr" hazard model; "copied", the storage of settings saved before
  # the setting existed, is left out, so that their keys match:
  if (!identical(argsList$pooledLogisticEngine, "plr") || identical(argsList$pieceStorage, "copied")) {
    argsList$pieceStorage <- NULL
  }
  # "lr", the engine of settings saved before the setting existed, is left out, so that their keys match:
  if (identical(argsList$pooledLogisticEngine, "lr")) {
    argsList$pooledLogisticEngine <- NULL
  }
  return(paste(
    component,
    treatment,
    as.integer(horizon),
    if (is.null(fixedVariance)) "cv" else sprintf("%.17g", fixedVariance),
    .settingsJson(argsList)
  ))
}

# The key (.censoringFitKey()) under which a pooled logistic hazard model fit with another
# covariateTimeInteraction is also kept when its interaction columns are all left out: that of the
# model without interactions (covariateTimeInteraction = "none"). NULL for other models, and for
# settings saved without covariateTimeInteraction.
.noInteractionsFitKey <- function(component, treatment, horizon, fixedVariance, argsList, usesTimeVarying = TRUE) {
  if (startsWith(component, "binary") || !identical(argsList$hazardModelType, "logistic") ||
    is.null(argsList$covariateTimeInteraction) || argsList$covariateTimeInteraction == "none") {
    return(NULL)
  }
  argsList$covariateTimeInteraction <- "none"
  return(.censoringFitKey(component, treatment, horizon, fixedVariance, argsList, usesTimeVarying))
}

# Does a fitted pooled logistic hazard model have an interaction basis without columns? (FALSE for
# models without one: Cox models, and models saved before the interactions existed.)
.hasNoInteractionColumns <- function(fit) {
  return(!is.null(fit$interactions$basis) && ncol(fit$interactions$basis) == 0)
}

# Does a fitted pooled logistic hazard model have coefficients of covariates (besides the intercept,
# time-basis columns and interactions), that is was its model with covariates fit?
.hasCovariateCoefficients <- function(fit) {
  basis <- c("(Intercept)", colnames(fit$timeBasis$basis))
  return(any(!names(fit$coefficients) %in% basis & !grepl(":", names(fit$coefficients), fixed = TRUE)))
}

# A pooled logistic hazard model without interaction columns, recorded as the fit with
# covariateTimeInteraction = `covariateTimeInteraction` would record it: that setting (`type`) and the
# empty interaction basis it gives. Every other element is that fit's.
.relabelInteractions <- function(fit, covariateTimeInteraction) {
  fit$interactions$type <- covariateTimeInteraction
  fit$interactions$basis <- .createInteractionBasis(covariateTimeInteraction, fit$timeBasis$basis, fit$intervals$k, integer(0))
  return(fit)
}

# A settings list (from toList()) as JSON with its named elements sorted by name at every level, because
# the order of the fields of settings objects (R6) depends on how they were made (for example clone()).
.settingsJson <- function(settingsList) {
  sortNames <- function(x) {
    if (!is.list(x)) {
      return(x)
    }
    if (!is.null(names(x))) {
      x <- x[order(names(x))]
    }
    return(lapply(x, sortNames))
  }
  return(as.character(jsonlite::toJSON(sortNames(settingsList), auto_unbox = TRUE, digits = NA, null = "null")))
}

# The fits (named by .censoringFitKey()) of CcwCensoringModels, so they can be reused by
# .fitCensoringModelsWithFits(). Models fit with .fixedPriorVariances cannot be told from
# cross-validated ones, so pass only models fit without them. With `noneAliases`, a pooled logistic
# hazard model without interaction columns is also the model without interactions
# (.noInteractionsFitKey()), which holds for models fit on the clones they are used with (not, for
# example, for models fit on clones without an outcome used with the clones of an outcome).
.censoringFitsFromModels <- function(censoringModels, noneAliases = TRUE) {
  argsList <- attr(censoringModels, "metaData")$fitCensoringModelsArgs
  fits <- list()
  add <- function(component, treatment, fit, usesTimeVarying) {
    fits[[.censoringFitKey(component, treatment, fit$horizon, NULL, argsList, usesTimeVarying)]] <<- fit
    noneKey <- .noInteractionsFitKey(component, treatment, fit$horizon, NULL, argsList, usesTimeVarying)
    if (noneAliases && !is.null(noneKey) && !noneKey %in% names(fits) && .hasNoInteractionColumns(fit)) {
      fits[[noneKey]] <<- fit
    }
  }
  for (model in censoringModels) {
    fit <- model[setdiff(names(model), c("strategyId", "type", "treatment", "postGrace", "graceStart", "graceRegime", "early"))]
    firstDay <- if (is.null(model$firstDay)) 0L else model$firstDay
    add(.censoringFitComponent(model$kind, model$type, firstDay), model$treatment, fit, .usesTimeVaryingCovariates(argsList, model$kind, model$type, model$graceRegime))
    if (!is.null(model$postGrace)) {
      add("binary", model$treatment, model$postGrace, FALSE)
    }
    if (!is.null(model$early)) {
      add("hazard", model$treatment, model$early, .usesTimeVaryingCovariates(argsList, "hazard", model$type, model$graceRegime))
    }
  }
  return(fits)
}

# Risk sets ----------------------------------------------------------------------------------------

# Persons under follow-up at day G who have not started before day `firstDay` (graceStart, or G with
# graceRegime = "naturalGrace"), with their subject (the unit of cross-validation folds, when `persons`
# has one), y = started on or before day G, and their `frequency` (when `persons` has one).
.getBinaryRiskSet <- function(persons, treatmentDay, graceEnd, sameDayOrdering, firstDay = 0L) {
  eventDay <- pmin(persons$outcomeDay, persons$deathDay, na.rm = TRUE)
  if (sameDayOrdering == "eventsFirst") {
    noEvent <- is.na(eventDay) | eventDay > graceEnd
  } else {
    noEvent <- is.na(eventDay) | eventDay >= graceEnd
  }
  inRiskSet <- noEvent & persons$riskEnd >= graceEnd & (is.na(treatmentDay) | treatmentDay >= firstDay)
  return(tibble(
    rowId = persons$rowId[inRiskSet],
    personSeqId = persons$personSeqId[inRiskSet],
    subjectId = persons[["subjectId"]][inRiskSet], # NULL (no column) for persons without subjects
    y = as.integer(!is.na(treatmentDay[inRiskSet]) & treatmentDay[inRiskSet] <= graceEnd),
    frequency = persons[["frequency"]][inRiskSet] # the reweight bootstrap's frequency weights, or NULL
  ))
}

# Persons at risk of initiating on day 0, with their subject (the unit of cross-validation folds), the
# last day at risk (through the horizon) and whether they initiated on that day.
.getHazardRiskSet <- function(persons, treatmentDay, horizon, sameDayOrdering) {
  eventDay <- pmin(persons$outcomeDay, persons$deathDay, na.rm = TRUE)
  if (sameDayOrdering == "eventsFirst") {
    eventDay <- eventDay - 1L
  }
  lastDay <- pmin(treatmentDay, eventDay, persons$riskEnd, horizon, na.rm = TRUE)
  initiated <- !is.na(treatmentDay) & treatmentDay == lastDay
  inRiskSet <- lastDay >= 0
  return(tibble(
    rowId = persons$rowId[inRiskSet],
    personSeqId = persons$personSeqId[inRiskSet],
    subjectId = persons$subjectId[inRiskSet],
    lastDay = as.integer(lastDay[inRiskSet]),
    y = as.integer(initiated[inRiskSet]),
    frequency = persons[["frequency"]][inRiskSet] # the reweight bootstrap's frequency weights, or NULL
  ))
}

# The seed of the samples of the hazard models' risk sets: that of control (modulo
# .Machine$integer.max), or 1 when it has none.
.defaultSubsampleSeed <- function(fitCensoringModelsArgs) {
  seed <- fitCensoringModelsArgs$control$seed
  return(if (is.null(seed)) 1L else as.integer(as.numeric(seed) %% .Machine$integer.max))
}

# The persons a hazard model is fit on: its whole risk set or, when that holds more than
# maxCohortSizeForFitting (> 0) persons, a uniform sample of that many persons (with all their rows),
# drawn with `seed` and R's default random number kinds, leaving the caller's stream as it was. A
# sample without initiations, from a risk set with some, would give a hazard of 0 to everyone, so the
# whole risk set is used instead.
.sampleRiskSet <- function(riskSet, maxCohortSizeForFitting, seed, description) {
  if (maxCohortSizeForFitting == 0 || nrow(riskSet) <= maxCohortSizeForFitting) {
    return(riskSet)
  }
  index <- withr::with_seed(
    seed,
    sample.int(nrow(riskSet), maxCohortSizeForFitting),
    .rng_kind = "Mersenne-Twister",
    .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )
  fitSet <- riskSet[sort(index), , drop = FALSE]
  if (sum(fitSet$y) == 0 && sum(riskSet$y) > 0) {
    message(sprintf(
      "Fitting the %s on all its %d persons: the sample of %d (maxCohortSizeForFitting) has no initiations",
      description, nrow(riskSet), as.integer(maxCohortSizeForFitting)
    ))
    return(riskSet)
  }
  message(sprintf(
    "Fitting the %s on a uniform sample of %d of its %d persons (maxCohortSizeForFitting)",
    description, as.integer(maxCohortSizeForFitting), nrow(riskSet)
  ))
  return(fitSet)
}

# The sample diagnostics of a model fit on `fitSet`, the risk set or a sample of it.
.sampleDiagnostics <- function(riskSet, fitSet) {
  return(list(sampled = .count(fitSet) < .count(riskSet), sampleSize = .count(fitSet), sampleEvents = .countEvents(fitSet)))
}

# The `predictions` of a model for the persons of its risk set: rowId, the model's prediction (`...`,
# propensityScore or linearPredictor), and the person's personSeqId, y, lastDay (hazard risk sets only)
# and `inFit` (whether the person was in the fit), from which the stacked sandwich finds each person's
# score.
.riskSetPredictions <- function(riskSet, inFit, ...) {
  return(tibble(
    rowId = riskSet$rowId,
    ...,
    personSeqId = riskSet$personSeqId,
    y = riskSet$y,
    lastDay = riskSet[["lastDay"]], # NULL (no column) for binary risk sets
    inFit = inFit
  ))
}

# The reweight bootstrap ------------------------------------------------------------------------------
# Its replicates (R/Bootstrap.R, .reweightReplicate()) give each risk set a `frequency` column, the number
# of times the replicate drew the person (persons not drawn are left out). Every quantity a copy of a
# person would count is counted `frequency` times, so that the models equal those of the copy bootstrap.

# The number of persons (with frequency weights, of copies) and of events of a risk set.
.count <- function(riskSet) {
  return(if (is.null(riskSet[["frequency"]])) nrow(riskSet) else sum(riskSet[["frequency"]]))
}

.countEvents <- function(riskSet) {
  return(if (is.null(riskSet[["frequency"]])) sum(riskSet$y) else sum(riskSet$y * riskSet[["frequency"]]))
}

.frequency <- function(riskSet) {
  return(if (is.null(riskSet[["frequency"]])) rep(1, nrow(riskSet)) else riskSet[["frequency"]])
}

# tabulate(bin, nbins), each element counted `frequency` times (NULL: once).
.tabulateFrequency <- function(bin, frequency, nbins) {
  if (is.null(frequency)) {
    return(tabulate(bin, nbins = nbins))
  }
  counts <- numeric(nbins)
  sums <- rowsum(frequency, bin)
  counts[as.integer(rownames(sums))] <- sums[, 1]
  return(counts)
}

# The rows of the copies of a risk set with frequency weights, in the order of the copy bootstrap's
# copies (.resampleCloneCensorWeightData(): by personSeqId, then copy, then rowId): `rows` indexes
# `sorted` (the risk set ordered by personSeqId and rowId), and `copy` numbers the copies of persons.
.copyRows <- function(riskSet) {
  sorted <- riskSet[order(riskSet$personSeqId, riskSet$rowId), , drop = FALSE]
  person <- match(sorted$personSeqId, unique(sorted$personSeqId))
  n <- tabulate(person)
  start <- cumsum(n) - n + 1L
  count <- sorted[["frequency"]][start]
  return(list(
    sorted = sorted,
    rows = sequence(rep(n, count), from = rep(start, count)),
    copy = rep(seq_len(sum(count)), rep(n, count))
  ))
}

# .sampleRiskSet() for a risk set with frequency weights. The copy bootstrap samples the copies of the
# replicate's persons, so this samples the same copies, with the same seed and in the copies' order
# (.copyRows()), and gives each person its number of sampled copies as `frequency`.
.sampleWeightedRiskSet <- function(riskSet, maxCohortSizeForFitting, seed, description) {
  nCopies <- sum(riskSet[["frequency"]])
  if (maxCohortSizeForFitting == 0 || nCopies <= maxCohortSizeForFitting) {
    return(riskSet)
  }
  copies <- .copyRows(riskSet)
  index <- withr::with_seed(
    seed,
    sample.int(nCopies, maxCohortSizeForFitting),
    .rng_kind = "Mersenne-Twister",
    .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )
  sampled <- tabulate(copies$rows[index], nbins = nrow(copies$sorted))
  fitSet <- riskSet
  fitSet[["frequency"]] <- sampled[match(riskSet$rowId, copies$sorted$rowId)]
  fitSet <- fitSet[fitSet[["frequency"]] > 0, , drop = FALSE]
  if (.countEvents(fitSet) == 0 && .countEvents(riskSet) > 0) {
    message(sprintf(
      "Fitting the %s on all its %d persons: the sample of %d (maxCohortSizeForFitting) has no initiations",
      description, as.integer(nCopies), as.integer(maxCohortSizeForFitting)
    ))
    return(riskSet)
  }
  message(sprintf(
    "Fitting the %s on a uniform sample of %d of its %d persons (maxCohortSizeForFitting)",
    description, as.integer(maxCohortSizeForFitting), as.integer(nCopies)
  ))
  return(fitSet)
}

# The cached full-data Cyclops data of a hazard model (named by its .censoringFitKey()), built by
# `build()` (without messages) the first time a replicate of this process needs it.
.refitEntry <- function(refit, key, build) {
  if (!exists(key, envir = refit$cache, inherits = FALSE)) {
    assign(key, suppressMessages(build()), envir = refit$cache)
  }
  return(get(key, envir = refit$cache, inherits = FALSE))
}

# The key of a fit's full-data model among the starting fits (.startingFitsFromModels()): its component,
# treatment and horizon, the first three parts of its .censoringFitKey().
.startingFitKey <- function(key) {
  return(paste(strsplit(key, " ", fixed = TRUE)[[1]][1:3], collapse = " "))
}

# The coefficients (and numerator coefficients) of the full-data fits of CcwCensoringModels, named by
# .startingFitKey(), for warm starts.
.startingFitsFromModels <- function(censoringModels) {
  fits <- list()
  add <- function(component, treatment, model) {
    fits[[paste(component, treatment, as.integer(model$horizon))]] <<- list(
      coefficients = model$coefficients,
      numerator = list(coefficients = model$numerator$coefficients)
    )
  }
  for (model in censoringModels) {
    firstDay <- if (is.null(model$firstDay)) 0L else model$firstDay
    add(.censoringFitComponent(model$kind, model$type, firstDay), model$treatment, model)
    if (!is.null(model$postGrace)) {
      add("binary", model$treatment, model$postGrace)
    }
    if (!is.null(model$early)) {
      add("hazard", model$treatment, model$early)
    }
  }
  return(fits)
}

# The starting coefficients of a refit of Cyclops data with covariate IDs `ids`: those of the full-data
# model (`coefficients`, by name; `names` gives the name of each ID) with warm starts, and otherwise
# NULL (Cyclops's own start, as in a new fit). Coefficients the full-data model does not have start at 0.
.startingCoefficients <- function(refit, coefficients, ids, names) {
  if (!isTRUE(refit$warmStart) || is.null(coefficients)) {
    return(NULL)
  }
  start <- as.numeric(coefficients[names])
  start[!is.finite(start)] <- 0
  return(start)
}

# The full data's Cyclops data of a model (built by .refitEntry()) holds all covariates of its risk set,
# normalized (divided by their largest value) but not tidied otherwise. A replicate tidies the covariates
# of the persons it drew as FeatureExtraction would tidy their copies (.getRiskSetCovariateData()), so a
# covariate it deletes (as redundant or infrequent) is fixed at 0, and a covariate it keeps has the full
# data's values times scale = (largest value in the full data) / (largest value among the drawn persons).
# This returns the scale of each kept covariate (named by covariate ID) from the "tidySignature"s of the
# full data (`base`) and of the replicate, or NULL when a kept covariate is not in the full data's.
.covariateScale <- function(base, replicate) {
  kept <- setdiff(replicate$present, replicate$deleted)
  scale <- base$maxValue[match(kept, base$present)] / replicate$maxValue[match(kept, replicate$present)]
  if (any(!is.finite(scale)) || any(scale <= 0)) {
    return(NULL)
  }
  return(stats::setNames(scale, as.character(kept)))
}

# The prior of a refit of the full data's Cyclops data (covariate IDs `ids`) in which a covariate (or
# interaction) with `scale` s has the full data's values times s: its coefficient is s times that of the
# replicate's covariate, so its prior variance is s^2 times as large (for the normal and the Laplace
# prior). One prior per covariate: `unpenalizedIds` (the intercept and the time basis) and the prior's
# excluded covariates get none.
.scaledPrior <- function(prior, ids, scale, unpenalizedIds) {
  if (prior$priorType == "none") {
    return(prior)
  }
  unpenalized <- ids %in% c(prior$exclude, unpenalizedIds)
  prior$priorType <- ifelse(unpenalized, "none", prior$priorType)
  prior$variance <- prior$variance * scale^2
  prior$exclude <- c()
  return(prior)
}

# Per covariate of `covariateData` (with rows of the persons of `fitSet` only), the largest lastInterval
# (hazard models with intervals) or 0 (Cox) of the persons of `fitSet` that have it: a named vector.
.covariateReach <- function(covariateData, fitSet) {
  covariateData$reachPersons <- tibble(rowId = fitSet$rowId, lastInterval = if (is.null(fitSet$lastInterval)) 0L else fitSet$lastInterval)
  reach <- .andromedaSql(covariateData, "
    SELECT covariates.covariateId,
      MAX(reachPersons.lastInterval) AS lastInterval
    FROM covariates
    INNER JOIN reachPersons
      ON covariates.rowId = reachPersons.rowId
    GROUP BY covariates.covariateId;")
  covariateData$reachPersons <- NULL
  return(stats::setNames(reach$lastInterval, as.character(reach$covariateId)))
}

# The first day of the binary model at G of an initiateWithin strategy: its risk set holds the persons
# who have not started before it. That is graceStart (graceRegime = "binaryAtG"), or G
# ("naturalGrace": the persons who reach day G untreated, whose probability of starting on day G gives the
# last-interval weight).
.binaryModelFirstDay <- function(strategy, graceRegime) {
  if (identical(graceRegime, "naturalGrace")) {
    return(as.integer(strategy$graceEnd))
  }
  return(as.integer(strategy$graceStart))
}

# Warns when, with graceRegime = "naturalGrace", persons reach day G of an initiateWithin strategy
# untreated and under follow-up but none of them starts on day G. Only the clones that start on day G
# represent these persons after G, so the regime is not identified: they are all censored at G, the fit
# of the day-G model succeeds without events, no weight is infinite, and the risks after G stand for the
# persons who started before G only. With time-varying covariates (`tvValues`: NULL, or a function of
# rowIds and a day that gives the values of the binary time-varying covariates on that day: rowId,
# covariateId, covariateValue), it also warns per level (0 or 1) of each of them in which persons reach
# day G untreated but none starts on day G: no clone represents them after G either.
.warnNoNaturalGraceStarts <- function(strategies, persons, sameDayOrdering, tvValues = NULL) {
  for (strategyId in seq_along(strategies)) {
    strategy <- strategies[[strategyId]]
    if (strategy$type != "initiateWithin") {
      next
    }
    treatmentDay <- if (strategy$treatment == "treatment") persons$treatmentDay else persons$comparatorTreatmentDay
    graceEnd <- as.integer(strategy$graceEnd)
    riskSet <- .getBinaryRiskSet(persons, treatmentDay, graceEnd, sameDayOrdering, graceEnd)
    if (nrow(riskSet) > 0 && sum(riskSet$y) == 0) {
      warning(sprintf(
        "With graceRegime = \"naturalGrace\", none of the %d persons who reach day %d (graceEnd) of strategy %d (%s) untreated and under follow-up starts on day %d, so no clone represents them after day %d: the regime is not identified, and the risks after day %d stand for the persons who started before day %d only. See computePositivity(), or use graceRegime = \"binaryAtG\"",
        nrow(riskSet), graceEnd, strategyId, strategy$label, graceEnd, graceEnd, graceEnd, graceEnd
      ), call. = FALSE)
    } else if (!is.null(tvValues) && nrow(riskSet) > 0) {
      values <- tvValues(riskSet$rowId, graceEnd)
      ids <- sort(unique(values$covariateId))
      covariate <- factor(values$covariateId, levels = ids)
      withValue <- as.vector(table(covariate))
      startersWithValue <- as.vector(tapply(riskSet$y[match(values$rowId, riskSet$rowId)], covariate, sum, default = 0))
      # Per covariate, the persons and starters with it 1 and with it 0:
      counts <- tibble(
        covariateId = rep(ids, each = 2),
        level = rep(c(1L, 0L), length(ids)),
        persons = as.vector(rbind(withValue, nrow(riskSet) - withValue)),
        starters = as.vector(rbind(startersWithValue, sum(riskSet$y) - startersWithValue))
      )
      for (i in which(counts$persons > 0 & counts$starters == 0)) {
        warning(sprintf(
          "With graceRegime = \"naturalGrace\", none of the %d persons who reach day %d (graceEnd) of strategy %d (%s) untreated with time-varying covariate %.0f = %d on day %d starts on that day, so no clone represents them after day %d: their probability of starting on day %d is 0. See computePositivity()",
          as.integer(counts$persons[i]), graceEnd, strategyId, strategy$label, counts$covariateId[i], counts$level[i], graceEnd, graceEnd, graceEnd
        ), call. = FALSE)
      }
    }
  }
  invisible(NULL)
}

# With initiateWithinModel = "hazard", the weights of an initiateWithin strategy use S(graceStart - 1 | X)
# and, with graceRegime = "naturalGrace", S(G - 1 | X) of the pooled logistic hazard model, which it
# evaluates at the ends of its intervals (counted from day 0). So graceStart, and G for "naturalGrace",
# must start an interval: otherwise the weights would use the survival through an earlier interval end.
.checkInitiateWithinHazardGrid <- function(strategies, fitCensoringModelsArgs) {
  if (fitCensoringModelsArgs$initiateWithinModel != "hazard" || fitCensoringModelsArgs$hazardModelType != "logistic") {
    return(invisible(NULL))
  }
  intervalLength <- fitCensoringModelsArgs$timeBasis$intervalLength
  for (strategy in strategies) {
    if (strategy$type != "initiateWithin") {
      next
    }
    if (strategy$graceStart %% intervalLength != 0) {
      stop(sprintf(
        "With initiateWithinModel = \"hazard\", the graceStart of strategy '%s' (%d) must be a multiple of the hazard model's intervalLength (%d), so that the days before it are whole intervals. Use daily intervals or initiateWithinModel = \"binary\"",
        strategy$label, as.integer(strategy$graceStart), as.integer(intervalLength)
      ))
    }
    if (identical(fitCensoringModelsArgs$graceRegime, "naturalGrace") && strategy$graceEnd %% intervalLength != 0) {
      stop(sprintf(
        "With initiateWithinModel = \"hazard\" and graceRegime = \"naturalGrace\", the graceEnd of strategy '%s' (%d) must be a multiple of the hazard model's intervalLength (%d), so that the last interval is day %d alone. Use daily intervals or initiateWithinModel = \"binary\"",
        strategy$label, as.integer(strategy$graceEnd), as.integer(intervalLength), as.integer(strategy$graceEnd)
      ))
    }
  }
  invisible(NULL)
}

# Priors -------------------------------------------------------------------------------------------

.getCensoringPrior <- function(prior, fixedVariance) {
  if (!is.null(fixedVariance) && prior$priorType != "none") {
    prior$variance <- fixedVariance
    prior$useCrossValidation <- FALSE
  }
  return(prior)
}

# Restricts the prior's excluded covariates to the ones in the model (Cyclops stops on unknown IDs),
# and adds the always-unpenalized ones (intercept and time basis).
.restrictPrior <- function(prior, covariateIds, unpenalizedIds) {
  if (prior$priorType == "none") {
    return(prior)
  }
  prior$exclude <- unique(c(intersect(prior$exclude, covariateIds), unpenalizedIds))
  return(prior)
}

.getPriorVariance <- function(prior, cyclopsFit) {
  if (prior$priorType == "none" || is.null(cyclopsFit)) {
    return(NA_real_)
  }
  return(cyclopsFit$variance[1])
}

# Covariates ---------------------------------------------------------------------------------------

# Warns, once, when a strategy's censoring model predicts initiation on day 0 while the censoring models
# use covariates whose window ends on day 0 or later (`endDay >= 0` in analysisRef, as with
# FeatureExtraction's default endDays = 0): records of day 0 may follow the treatment decision of that
# day (Phase1Contracts section 11.6). The hazard models of "notInitiateWithin" and "neverInitiate"
# strategies have a risk set that starts on day 0, and so have those of "initiateWithin" strategies
# (with initiateWithinModel = "hazard", or for the days before graceStart > 0). The binary model at G of
# an "initiateWithin" strategy predicts initiation on days firstDay..G, so it predicts day 0 unless it
# is fit from a later day (graceRegime = "naturalGrace" with G > 0). Analyses without a window (endDay
# NA, such as demographics) are not a concern.
.warnDay0CovariateWindows <- function(strategies, cloneCensorWeightData, fitCensoringModelsArgs) {
  day0 <- vapply(strategies, function(strategy) {
    strategy$type != "initiateWithin" || fitCensoringModelsArgs$initiateWithinModel == "hazard" ||
      strategy$graceStart > 0 || .binaryModelFirstDay(strategy, fitCensoringModelsArgs$graceRegime) == 0
  }, logical(1))
  if (!fitCensoringModelsArgs$useCovariates || !any(day0)) {
    return(invisible(NULL))
  }
  covariateRef <- cloneCensorWeightData$covariateRef
  if (length(fitCensoringModelsArgs$includeCovariateIds) != 0) {
    covariateRef <- covariateRef |>
      filter(.data$covariateId %in% !!fitCensoringModelsArgs$includeCovariateIds)
  }
  if (length(fitCensoringModelsArgs$excludeCovariateIds) != 0) {
    covariateRef <- covariateRef |>
      filter(!.data$covariateId %in% !!fitCensoringModelsArgs$excludeCovariateIds)
  }
  analysisIds <- covariateRef |>
    dplyr::distinct(.data$analysisId) |>
    pull()
  if (length(analysisIds) == 0) {
    return(invisible(NULL))
  }
  windows <- cloneCensorWeightData$analysisRef |>
    filter(.data$analysisId %in% !!analysisIds, !is.na(.data$endDay), .data$endDay >= 0) |>
    dplyr::arrange(.data$analysisId) |>
    collect()
  if (nrow(windows) == 0) {
    return(invisible(NULL))
  }
  ids <- which(day0)
  labels <- vapply(strategies[ids], function(strategy) strategy$label, character(1))
  analyses <- sprintf("%s (endDay = %d)", windows$analysisName, as.integer(windows$endDay))
  if (length(analyses) > 5) {
    analyses <- c(analyses[1:5], sprintf("%d more", length(analyses) - 5))
  }
  warning(sprintf(
    "The censoring model%s of %s %s model%s initiation on day 0, but the covariate windows of analyses %s end on day 0 or later, so the censoring models can use records of day 0 that may follow the treatment decision. Extract the covariates with windows that end before day 0, for example with endDays = -1 in FeatureExtraction::createCovariateSettings()",
    if (length(ids) == 1) "" else "s",
    if (length(ids) == 1) "strategy" else "strategies",
    paste(sprintf("%d (%s)", ids, labels), collapse = " and "),
    if (length(ids) == 1) "s" else "",
    paste(analyses, collapse = ", ")
  ), call. = FALSE)
  invisible(NULL)
}

# Returns a CovariateData (Andromeda) with the tidied (normalized, without redundant or infrequent
# covariates) baseline covariates of the risk set, as CohortMethod::createPs does, or NULL when
# covariates are not used. The caller closes it. With `tidy = FALSE`, they are normalized only (the full
# data's Cyclops data of the reweight bootstrap, see .covariateScale()).
.getRiskSetCovariateData <- function(riskSet, cloneCensorWeightData, fitCensoringModelsArgs, tidy = TRUE) {
  if (!fitCensoringModelsArgs$useCovariates || nrow(riskSet) == 0) {
    return(NULL)
  }
  view <- .createCmDataView(
    cloneCensorWeightData,
    cohorts = tibble(rowId = riskSet$rowId, personSeqId = riskSet$personSeqId, treatment = riskSet$y)
  )
  on.exit(close(view))
  covariates <- view$covariates
  if (length(fitCensoringModelsArgs$includeCovariateIds) != 0) {
    covariates <- covariates |>
      filter(.data$covariateId %in% !!fitCensoringModelsArgs$includeCovariateIds)
  }
  if (length(fitCensoringModelsArgs$excludeCovariateIds) != 0) {
    covariates <- covariates |>
      filter(!.data$covariateId %in% !!fitCensoringModelsArgs$excludeCovariateIds)
  }
  covariateData <- Andromeda::andromeda(
    covariates = covariates,
    covariateRef = view$covariateRef,
    analysisRef = view$analysisRef
  )
  populationSize <- nrow(riskSet)
  signature <- NULL
  if (!is.null(riskSet[["frequency"]])) {
    # The reweight bootstrap: FeatureExtraction tidies the covariates of the copies of the persons, as
    # in the copy bootstrap, and the result keeps one row per person (copies have the same values). The
    # signature tells how that differs from the tidying of the full data (.covariateScale()).
    raw <- .andromedaSql(covariateData, "SELECT covariateId, MAX(covariateValue) AS maxValue FROM covariates GROUP BY covariateId ORDER BY covariateId;")
    populationSize <- sum(riskSet[["frequency"]])
    if (any(riskSet[["frequency"]] != 1)) {
      covariateData$frequencies <- tibble(rowId = riskSet$rowId, frequency = as.integer(riskSet[["frequency"]]))
      .andromedaExecute(covariateData, "
        CREATE TABLE copiedCovariates AS
        SELECT rowId, covariateId, covariateValue
        FROM (
          SELECT covariates.rowId,
            covariates.covariateId,
            covariates.covariateValue,
            UNNEST(range(frequencies.frequency)) AS copy
          FROM covariates
          INNER JOIN frequencies
            ON covariates.rowId = frequencies.rowId
        );")
      covariateData$covariates <- NULL
      covariateData$frequencies <- NULL
      .andromedaExecute(covariateData, "ALTER TABLE copiedCovariates RENAME TO covariates;")
    }
  }
  attr(covariateData, "metaData") <- list(populationSize = populationSize)
  class(covariateData) <- "CovariateData"
  attr(class(covariateData), "package") <- "FeatureExtraction"
  tidyCovariateData <- if (tidy) {
    FeatureExtraction::tidyCovariateData(covariateData)
  } else {
    FeatureExtraction::tidyCovariateData(covariateData, minFraction = 0, removeRedundancy = FALSE)
  }
  close(covariateData)
  if (!is.null(riskSet[["frequency"]])) {
    if (any(riskSet[["frequency"]] != 1)) {
      .andromedaExecute(tidyCovariateData, "
        CREATE TABLE personCovariates AS
        SELECT DISTINCT rowId, covariateId, covariateValue
        FROM covariates;")
      tidyCovariateData$covariates <- NULL
      .andromedaExecute(tidyCovariateData, "ALTER TABLE personCovariates RENAME TO covariates;")
    }
    tidyMetaData <- attr(tidyCovariateData, "metaData")
    attr(tidyCovariateData, "tidySignature") <- list(
      present = as.numeric(raw$covariateId),
      maxValue = as.numeric(raw$maxValue),
      deleted = as.numeric(c(tidyMetaData$deletedRedundantCovariateIds, tidyMetaData$deletedInfrequentCovariateIds))
    )
  }
  return(tidyCovariateData)
}

# Stops (or returns an error message, with stopOnError = FALSE) when a covariate is highly correlated
# with initiation at the person level, as CohortMethod::createPs does for the treatment.
.checkHighCorrelation <- function(covariateData, riskSet, fitCensoringModelsArgs) {
  if (!fitCensoringModelsArgs$errorOnHighCorrelation || length(unique(riskSet$y)) < 2) {
    return(NULL)
  }
  covariateData$correlationOutcomes <- riskSet |>
    select("rowId", "y")
  cyclopsData <- Cyclops::convertToCyclopsData(
    covariateData$correlationOutcomes,
    covariateData$covariates,
    modelType = "lr",
    quiet = TRUE
  )
  covariateData$correlationOutcomes <- NULL
  suspect <- Cyclops::getUnivariableCorrelation(cyclopsData, threshold = 0.5)
  suspect <- suspect[!is.na(suspect)]
  if (length(suspect) == 0) {
    return(NULL)
  }
  message("High correlation between covariate(s) and initiation detected: ", paste(names(suspect), collapse = ", "))
  error <- "High correlation between covariate(s) and initiation detected. Perhaps you forgot to exclude part of the treatment definition from the covariates?"
  if (fitCensoringModelsArgs$stopOnError) {
    stop(error)
  }
  return(error)
}

# Fits a Cyclops model, returning the fit, or an error message when stopOnError = FALSE. `refit`
# (the reweight bootstrap): a list with the frequency `weights` of the rows (as Cyclops::updateWeights()
# takes them) and the `startingCoefficients` (NULL: Cyclops's own); the fit starts from a new Cyclops
# model, so that it does not depend on earlier fits on the same data.
.fitCyclops <- function(cyclopsData, prior, control, stopOnError, fixedCoefficients = NULL, refit = NULL) {
  if (!is.null(refit)) {
    Cyclops::updateWeights(cyclopsData, refit$weights)
    # Cyclops holds a fixed coefficient at its start, and fixed covariates are fixed at 0:
    if (!is.null(refit$startingCoefficients) && !is.null(fixedCoefficients)) {
      refit$startingCoefficients[fixedCoefficients] <- 0
    }
  }
  cyclopsFit <- tryCatch(
    Cyclops::fitCyclopsModel(
      cyclopsData,
      prior = prior,
      control = control,
      fixedCoefficients = fixedCoefficients,
      startingCoefficients = refit$startingCoefficients,
      forceNewObject = !is.null(refit)
    ),
    error = function(e) conditionMessage(e)
  )
  if (!is.character(cyclopsFit) && cyclopsFit$return_flag != "SUCCESS") {
    cyclopsFit <- cyclopsFit$return_flag
  }
  if (is.character(cyclopsFit) && stopOnError) {
    stop(cyclopsFit)
  }
  return(cyclopsFit)
}

# The covariate part of the linear predictor for every row of the risk set (0 without covariates).
.computeLinearPredictor <- function(covariateData, riskSet, coefficients) {
  linearPredictor <- rep(0, nrow(riskSet))
  coefficients <- coefficients[!names(coefficients) %in% "(Intercept)"]
  coefficients <- coefficients[coefficients != 0]
  if (is.null(covariateData) || length(coefficients) == 0) {
    return(linearPredictor)
  }
  covariateData$coefficients <- tibble(covariateId = as.numeric(names(coefficients)), beta = as.vector(coefficients))
  sums <- .andromedaSql(covariateData, "
    SELECT covariates.rowId,
      SUM(covariates.covariateValue * coefficients.beta) AS linearPredictor
    FROM covariates
    INNER JOIN coefficients
      ON covariates.covariateId = coefficients.covariateId
    GROUP BY covariates.rowId;")
  covariateData$coefficients <- NULL
  idx <- match(sums$rowId, riskSet$rowId)
  linearPredictor[idx[!is.na(idx)]] <- sums$linearPredictor[!is.na(idx)]
  return(linearPredictor)
}

# Binary model at G --------------------------------------------------------------------------------

# `rowIdMap` (columns newRowId and rowId, see .createCmDataView()): the risk set's rowIds are new row
# IDs of copies of the source rows (.fitWeightedBinaryCensoringModel()). `timeVarying` (the
# natural-grace binary model at G with time-varying covariates; NULL otherwise): a list with the
# `values` of the time-varying covariates on day G of the source rows (rowId, covariateId,
# covariateValue) and their `ref` (.timeVaryingCovariateRef()). They join the baseline covariates (or,
# with useCovariates = FALSE, are the covariates), and the persons of a level of an unpenalized one in
# which nobody (or everybody) starts leave the fit with a probability of 0 (or 1)
# (.timeVaryingBinarySeparation()).
.fitBinaryCensoringModel <- function(riskSet, cloneCensorWeightData, fitCensoringModelsArgs, prior, rowIdMap = NULL, timeVarying = NULL) {
  if (!is.null(timeVarying)) {
    values <- timeVarying$values
    if (!is.null(rowIdMap)) {
      values <- dplyr::inner_join(rowIdMap[, c("newRowId", "rowId")], values, by = "rowId", relationship = "many-to-many")
      values <- tibble(rowId = values$newRowId, covariateId = values$covariateId, covariateValue = values$covariateValue)
    }
    values <- values[values$rowId %in% riskSet$rowId, , drop = FALSE]
    separation <- .timeVaryingBinarySeparation(riskSet, values, timeVarying$ref)
    fullRiskSet <- riskSet
    riskSet <- riskSet[!riskSet$rowId %in% separation$fixed$rowId, , drop = FALSE]
    values <- values[values$rowId %in% riskSet$rowId, , drop = FALSE]
  }
  marginal <- if (nrow(riskSet) == 0) NA_real_ else mean(riskSet$y)
  coefficients <- c("(Intercept)" = stats::qlogis(marginal))
  priorVariance <- NA_real_
  error <- "OK"
  auc <- NA_real_
  propensityScore <- rep(marginal, nrow(riskSet))
  sample <- .sampleDiagnostics(riskSet, riskSet)
  hasCovariates <- FALSE
  if ((fitCensoringModelsArgs$useCovariates || !is.null(timeVarying)) && length(unique(riskSet$y)) == 2) {
    view <- .createCmDataView(
      cloneCensorWeightData,
      cohorts = tibble(rowId = riskSet$rowId, personSeqId = riskSet$personSeqId, treatment = riskSet$y),
      rowIdMap = rowIdMap,
      extraCovariates = if (!is.null(timeVarying)) values,
      sourceCovariates = fitCensoringModelsArgs$useCovariates
    )
    on.exit(close(view))
    hasCovariates <- (view$covariates |> count() |> pull()) > 0
  }
  if (hasCovariates && !is.null(timeVarying)) {
    # createPs() passes the prior to Cyclops as it is, so only the custom time-varying covariates that its
    # tidying keeps, on the persons it fits on, are excluded from the penalty:
    fitRowIds <- .createPsFitRowIds(riskSet, fitCensoringModelsArgs$maxCohortSizeForFitting)
    prior <- .restrictPrior(prior, prior$exclude, unpenalizedIds = .keptCustomTimeVaryingIds(values[values$rowId %in% fitRowIds, , drop = FALSE], timeVarying$ref, length(fitRowIds)))
  }
  if (hasCovariates) {
    createPsArgs <- CohortMethod::createCreatePsArgs(
      excludeCovariateIds = fitCensoringModelsArgs$excludeCovariateIds,
      includeCovariateIds = fitCensoringModelsArgs$includeCovariateIds,
      maxCohortSizeForFitting = fitCensoringModelsArgs$maxCohortSizeForFitting,
      errorOnHighCorrelation = fitCensoringModelsArgs$errorOnHighCorrelation,
      stopOnError = fitCensoringModelsArgs$stopOnError,
      prior = prior,
      control = fitCensoringModelsArgs$control
    )
    population <- riskSet |>
      dplyr::rename(treatment = "y")
    # One row per person, so subjects matter only when persons share one (copies in a bootstrap
    # replicate). createPs() passes subjectId on to Cyclops as the unit of its folds.
    if (anyDuplicated(population$subjectId) == 0) {
      population$subjectId <- NULL
    }
    ps <- CohortMethod::createPs(cohortMethodData = view, population = population, createPsArgs = createPsArgs)
    # createPs() samples the starters and the non-starters to at most maxCohortSizeForFitting each
    # (only when it reaches the fit, not on its "..., so cannot fit model" paths):
    maxSize <- fitCensoringModelsArgs$maxCohortSizeForFitting
    if (maxSize > 0 && !grepl("so cannot fit model$", attr(ps, "metaData")$psError)) {
      sampleEvents <- as.integer(min(sum(riskSet$y), maxSize))
      sample <- list(
        sampled = max(sum(riskSet$y), sum(1 - riskSet$y)) > maxSize,
        sampleSize = sampleEvents + as.integer(min(sum(1 - riskSet$y), maxSize)),
        sampleEvents = sampleEvents
      )
    }
    psMetaData <- attr(ps, "metaData")
    error <- psMetaData$psError
    if (error == "OK") {
      coefficients <- psMetaData$psModelCoef
      priorVariance <- if (prior$priorType == "none") NA_real_ else psMetaData$psModelPriorVariance
      propensityScore <- ps$propensityScore[match(riskSet$rowId, ps$rowId)]
    } else {
      message("Using the censoring model without covariates: ", error)
    }
  }
  if (length(unique(riskSet$y)) == 2) {
    # computePsAuc is O(starters x non-starters); keep its default down-sampling to 100,000 rows.
    auc <- as.numeric(CohortMethod::computePsAuc(
      tibble(treatment = riskSet$y, propensityScore = propensityScore)
    ))
  }
  model <- list(
    modelType = "binary",
    coefficients = coefficients,
    priorVariance = priorVariance,
    # Which persons createPs() sampled is not known:
    predictions = .riskSetPredictions(riskSet, inFit = if (isTRUE(sample$sampled) && error == "OK") NA else TRUE, propensityScore = propensityScore),
    numerator = list(propensityScore = marginal),
    diagnostics = c(
      list(
        riskSetSize = nrow(riskSet),
        rows = nrow(riskSet),
        events = sum(riskSet$y),
        auc = auc,
        status = error
      ),
      sample
    )
  )
  if (!is.null(timeVarying)) {
    model <- .addTimeVaryingBinaryPersons(model, fullRiskSet, separation, timeVarying$ref)
  }
  return(model)
}

# The binary model of the reweight bootstrap, for a risk set with frequency weights. CohortMethod::createPs()
# takes no case weights, so the model is fit, as in the copy bootstrap, on copies of the drawn persons: each
# person `frequency` times, in the order of the copy bootstrap's copies (.copyRows()), with the drawn person
# as the subject of its copies. Each person gets the propensity score of its copies, and is in the fit
# (`inFit`) when any of its copies is, as in the hazard models (.sampleWeightedRiskSet()). createPs() samples
# (maxCohortSizeForFitting) with R's random number generator, which `seed` seeds, so that a replicate does
# not depend on the replicates before it.
.fitWeightedBinaryCensoringModel <- function(riskSet, cloneCensorWeightData, fitCensoringModelsArgs, prior, seed, timeVarying = NULL) {
  withSeed <- function(code) {
    withr::with_seed(seed, code, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection")
  }
  if (all(riskSet[["frequency"]] == 1)) {
    riskSet[["frequency"]] <- NULL
    return(withSeed(.fitBinaryCensoringModel(riskSet, cloneCensorWeightData, fitCensoringModelsArgs, prior, timeVarying = timeVarying)))
  }
  copies <- .copyRows(riskSet)
  rows <- copies$rows
  copied <- tibble(
    rowId = seq_along(rows),
    personSeqId = copies$copy,
    subjectId = copies$sorted$personSeqId[rows],
    y = copies$sorted$y[rows]
  )
  rowIdMap <- tibble(newRowId = copied$rowId, rowId = copies$sorted$rowId[rows])
  # The time-varying covariates on day G of the copies are those of their source rows (rowIdMap):
  model <- withSeed(.fitBinaryCensoringModel(copied, cloneCensorWeightData, fitCensoringModelsArgs, prior, rowIdMap = rowIdMap, timeVarying = timeVarying))
  first <- match(riskSet$rowId, rowIdMap$rowId)
  person <- factor(match(rowIdMap$rowId, riskSet$rowId), levels = seq_len(nrow(riskSet)))
  inFit <- as.vector(tapply(model$predictions$inFit, person, any))
  model$predictions <- .riskSetPredictions(riskSet, inFit = inFit, propensityScore = model$predictions$propensityScore[first])
  return(model)
}

# Cox initiation hazard ----------------------------------------------------------------------------

# Breslow cumulative baseline hazard at the event times, with row weights:
# Lambda0(t) = sum over event times s <= t of (weighted events at s) / (sum over time >= s of w exp(lp)).
.computeBreslowHazard <- function(time, y, linearPredictor = rep(0, length(time)), weights = rep(1, length(time))) {
  if (!any(y == 1 & weights > 0)) {
    return(tibble(time = numeric(0), cumHazard = numeric(0)))
  }
  times <- sort(unique(time))
  group <- match(time, times)
  # Weighted events and risk weights per distinct time; the risk set at s sums the times >= s.
  events <- as.vector(rowsum(weights * (y == 1), group))
  atRisk <- rev(cumsum(rev(as.vector(rowsum(weights * exp(linearPredictor), group)))))
  isEventTime <- events > 0
  return(tibble(time = as.numeric(times[isEventTime]), cumHazard = cumsum(events[isEventTime] / atRisk[isEventTime])))
}

# `control` with room in `newtonMemoryBudget` (MB; NULL is Cyclops' 1024) for the row-wise copy of the design that
# a Laplace prox-Newton step of a Cox model makes: Cyclops counts 12 bytes per covariate value of the working set
# against the budget, so a large risk set left the fit on coordinate descent, which on these correlated designs
# ran 1,700 cycles in 25 minutes without converging at 500,000 persons (Newton: 24 iterations, 105 s). The values
# of the whole risk set bound those of the working set. The 24 |W|^2 Hessian part stays within the budget given.
.coxNewtonControl <- function(control, covariateData) {
  values <- covariateData$covariates |>
    count() |>
    pull()
  budget <- if (is.null(control$newtonMemoryBudget)) 1024 else control$newtonMemoryBudget
  control$newtonMemoryBudget <- budget + ceiling(12 * values / 2^20)
  return(control)
}

# Fit on `fitSet` (the risk set, or a sample of its persons), with the linear predictor of every person
# of the risk set. `refit` (the reweight bootstrap, whose risk sets have frequency weights):
# `list(buildOnly = TRUE)` returns the Cyclops data of the full data (`fitSet` the risk set) for
# replicates to refit, with its persons and covariate tidying; otherwise a list with that `entry`,
# `warmStart`, `startingFits` and `startingKey` (.startingFitKey()). A replicate whose drawn persons
# have the full data's tidying refits the full data's Cyclops data with frequency weights (persons not
# drawn get weight 0, so they are left out, and covariates only they have are fixed at 0); otherwise it
# builds Cyclops data of its own.
.fitCoxCensoringModel <- function(riskSet, cloneCensorWeightData, fitCensoringModelsArgs, prior, fitSet = riskSet, refit = NULL) {
  riskSet$time <- riskSet$lastDay + 1
  fitSet$time <- fitSet$lastDay + 1
  numeratorHazard <- .computeBreslowHazard(fitSet$time, fitSet$y, weights = .frequency(fitSet))
  coefficients <- numeric(0)
  priorVariance <- NA_real_
  error <- "OK"
  linearPredictor <- rep(0, nrow(riskSet))
  covariateData <- NULL
  buildOnly <- isTRUE(refit$buildOnly)
  if (sum(fitSet$y) > 0) {
    covariateData <- .getRiskSetCovariateData(riskSet, cloneCensorWeightData, fitCensoringModelsArgs, tidy = !buildOnly)
  }
  if (!is.null(covariateData)) {
    on.exit(close(covariateData))
    covariateIds <- covariateData$covariates |>
      dplyr::distinct(.data$covariateId) |>
      pull()
    if (length(covariateIds) > 0) {
      error <- .checkHighCorrelation(covariateData, fitSet, fitCensoringModelsArgs)
      if (is.null(error)) {
        error <- "OK"
        entry <- refit$entry
        scale <- NULL
        if (!buildOnly && !is.null(entry$cyclopsData) && !isTRUE(prior$useCrossValidation) && all(fitSet$rowId %in% entry$persons)) {
          scale <- .covariateScale(entry$tidySignature, attr(covariateData, "tidySignature"))
        }
        fixed <- NULL
        idScale <- 1
        # The prior variance of the replicate's covariates (without cross-validation):
        refitPriorVariance <- if (prior$priorType == "none") NA_real_ else prior$variance
        if (!is.null(scale)) {
          cyclopsData <- entry$cyclopsData
          ids <- as.numeric(Cyclops::getCovariateIds(cyclopsData))
          # Covariates the replicate deleted, or that no person of the fit has, are fixed at 0:
          fixed <- !(as.character(ids) %in% names(.covariateReach(covariateData, fitSet)))
          idScale <- scale[as.character(ids)]
          idScale[is.na(idScale)] <- 1
          prior <- .scaledPrior(.restrictPrior(prior, entry$covariateIds, unpenalizedIds = c()), ids, idScale, unpenalizedIds = c())
          weights <- tibble(rowId = entry$persons, weights = .frequency(fitSet)[match(entry$persons, fitSet$rowId)])
          weights$weights[is.na(weights$weights)] <- 0
        } else {
          # One row per person, so subjects matter only when persons share one (copies in a bootstrap
          # replicate); without them each row is its own fold unit. Cyclops leaves out the covariates of
          # persons outside the sample.
          outcomeColumns <- c("rowId", "y", "time", if (anyDuplicated(fitSet$subjectId) > 0) "subjectId")
          covariateData$outcomes <- fitSet |>
            select(dplyr::all_of(outcomeColumns))
          cyclopsData <- Cyclops::convertToCyclopsData(
            covariateData$outcomes,
            covariateData$covariates,
            modelType = "cox",
            quiet = TRUE
          )
          if (buildOnly) {
            return(list(cyclopsData = cyclopsData, persons = fitSet$rowId, covariateIds = covariateIds, tidySignature = attr(covariateData, "tidySignature")))
          }
          prior <- .restrictPrior(prior, covariateIds, unpenalizedIds = c())
          ids <- as.numeric(Cyclops::getCovariateIds(cyclopsData))
          weights <- tibble(rowId = fitSet$rowId, weights = .frequency(fitSet))
        }
        cyclopsRefit <- NULL
        if (!is.null(refit)) {
          cyclopsRefit <- list(
            weights = weights,
            startingCoefficients = .startingCoefficients(refit, refit$startingFits[[refit$startingKey]]$coefficients, ids, as.character(ids))
          )
        }
        control <- .coxNewtonControl(fitCensoringModelsArgs$control, covariateData)
        cyclopsFit <- .fitCyclops(cyclopsData, prior, control, fitCensoringModelsArgs$stopOnError,
                                  fixedCoefficients = if (any(fixed)) fixed, refit = cyclopsRefit)
        if (is.character(cyclopsFit)) {
          error <- cyclopsFit
        } else {
          # In the scale of the replicate's covariates:
          coefficients <- stats::coef(cyclopsFit) / idScale
          if (any(fixed)) {
            coefficients <- coefficients[!fixed]
          }
          priorVariance <- if (is.null(scale)) .getPriorVariance(prior, cyclopsFit) else refitPriorVariance
          linearPredictor <- .computeLinearPredictor(covariateData, riskSet, coefficients)
        }
      }
    }
  }
  if (buildOnly) {
    return(list())
  }
  if (error != "OK") {
    message("Using the censoring model without covariates: ", error)
  }
  baselineHazard <- if (length(coefficients) == 0) {
    numeratorHazard
  } else {
    .computeBreslowHazard(fitSet$time, fitSet$y, linearPredictor[match(fitSet$rowId, riskSet$rowId)], weights = .frequency(fitSet))
  }
  return(list(
    modelType = "cox",
    coefficients = coefficients,
    priorVariance = priorVariance,
    predictions = .riskSetPredictions(riskSet, inFit = riskSet$rowId %in% fitSet$rowId, linearPredictor = linearPredictor),
    baselineHazard = baselineHazard,
    numerator = list(baselineHazard = numeratorHazard),
    diagnostics = c(
      list(
        riskSetSize = .count(riskSet),
        rows = .count(fitSet),
        events = .countEvents(riskSet),
        auc = NA_real_,
        status = error
      ),
      .sampleDiagnostics(riskSet, fitSet)
    )
  ))
}

# Pooled logistic initiation hazard ----------------------------------------------------------------

# The time-basis columns (without intercept) for intervals k = 0..nIntervals - 1, from the shared
# .timeBasisColumns(). The basis is built once on this grid (each interval counted once), so its knots
# do not depend on which rows are in a model. The indicator basis has a column for each of
# `indicatorIntervals` except the first (the reference), named by its interval.
.createTimeBasisMatrix <- function(timeBasis, nIntervals, indicatorIntervals = seq_len(nIntervals) - 1) {
  k <- seq_len(nIntervals) - 1
  basis <- .timeBasisColumns(timeBasis, if (timeBasis$type == "indicator") indicatorIntervals else k)
  columns <- basis$build(k)
  colnames(columns) <- sprintf("timeBasis%d", basis$labels)
  return(columns)
}

# Intercept-only logistic MLE on the hazard rows.
.fitInterceptOnly <- function(covariateData) {
  meanY <- .andromedaSql(covariateData, "SELECT AVG(y) AS meanY FROM hazardOutcomes;")$meanY
  return(c("(Intercept)" = stats::qlogis(meanY)))
}

# TRUE when the loaded Cyclops has pooled logistic regression (modelType = "plr"). Not every Cyclops
# 4.0.2 has it: the first commits of 4.0.2 on Cyclops develop came before plr (45957c11).
.cyclopsHasPooledLogistic <- function() {
  return("convertToLongOutcome" %in% getNamespaceExports("Cyclops"))
}

# TRUE when the loaded Cyclops stores covariates once per parent of its plr subjects
# (convertToCyclopsData(parentCovariates =)). Cyclops 4.0.2 builds differ, so the version cannot tell.
.cyclopsHasParentRows <- function() {
  return("parentCovariates" %in% names(formals(Cyclops::convertToCyclopsData)))
}

# Does a pooled logistic fit with time-varying covariates store the baseline covariates once per person?
# (The budget and the fit both ask, so that they agree.)
.useParentRows <- function(fitCensoringModelsArgs) {
  return(isTRUE(fitCensoringModelsArgs$useTimeVaryingCovariates) &&
    identical(fitCensoringModelsArgs$pooledLogisticEngine, "plr") &&
    !identical(fitCensoringModelsArgs$pieceStorage, "copied") &&
    .cyclopsHasParentRows())
}

# The outcomes of the pooled logistic regression with Cyclops's modelType = "plr" (interval k is plr
# interval k + 1): a person's rows are the intervals of `fitIntervals` up to their last interval. When
# the fit intervals are consecutive, a person is one row (implicit rows: entry, exit, y); otherwise a
# person has one row per interval (explicit rows: interval, y), still without covariates. Returns the
# `outcomes`, the `persons` with rows (rowId, lastInterval) and the number of person-interval rows.
.createPooledRows <- function(fitSet, fitIntervals) {
  if (length(fitIntervals) > 0 && all(diff(fitIntervals) == 1L)) {
    first <- fitIntervals[1]
    last <- fitIntervals[length(fitIntervals)]
    persons <- fitSet[fitSet$lastInterval >= first, , drop = FALSE]
    outcomes <- tibble(
      rowId = persons$rowId,
      subjectId = persons$subjectId,
      entry = first + 1L,
      exit = pmin(persons$lastInterval, last) + 1L,
      y = as.numeric(persons$y == 1 & persons$lastInterval <= last)
    )
    nRows <- sum(outcomes$exit - outcomes$entry + 1)
  } else {
    n <- findInterval(fitSet$lastInterval, fitIntervals)
    persons <- fitSet[n > 0, , drop = FALSE]
    person <- rep(seq_len(nrow(fitSet)), n)
    k <- fitIntervals[sequence(n)]
    outcomes <- tibble(
      rowId = fitSet$rowId[person],
      subjectId = fitSet$subjectId[person],
      interval = k + 1L,
      y = as.numeric(fitSet$y[person] == 1 & k == fitSet$lastInterval[person])
    )
    nRows <- nrow(outcomes)
  }
  return(list(outcomes = outcomes, persons = persons[, c("rowId", "lastInterval")], nRows = nRows))
}

# Fits the pooled logistic regression of the "plr" engine on `pooled` (.createPooledRows()): the
# covariates (an Andromeda table, or NULL) stay one row per person, and the time basis (its columns with
# rows, `presentBasisIds`) and the covariate-by-time interactions (`interactionRef`: column c of
# `interactionBasis` multiplies every covariate) are given per interval. An interaction column that is
# not a time-basis column (such as "day0") enters the basis with its coefficient fixed at 0, so that the
# model is that of the "lr" engine, and an interaction without rows (no person with the covariate reaches
# an interval where its column is not 0) is left out, as the "lr" engine has no column for it. Returns
# the fit and its coefficients (the intercept, then by id, as Cyclops orders those of "lr"), or the error
# message. The reweight bootstrap: with `buildOnly`, returns the Cyclops data (`cyclopsData`) and the IDs
# of those extra columns (`extraIds`) instead; given them, fits that data, with the coefficients of
# `fixedIds` also fixed at 0 (and left out of the coefficients), and `refit` (.fitCyclops(), with
# `start`, a function of the covariate IDs that gives the starting coefficients). `covariateReach`: NULL,
# or the largest lastInterval of the persons with each covariate (.covariateReach()), for rows that are
# pieces of persons (.createPooledPieces()). `parentCovariates`: NULL, or the persons' baseline covariates
# (an Andromeda table, rowId = the person), stored once per person (Cyclops parent rows, the outcomes'
# parentId) while `covariates` holds those of the pieces.
.fitPooledRows <- function(pooled, covariates, basis, basisIds, presentBasisIds, interactionRef, interactionBasis, rowIntervals, prior, fitCensoringModelsArgs,
                           cyclopsData = NULL, extraIds = NULL, buildOnly = FALSE, fixedIds = NULL, refit = NULL, covariateReach = NULL, parentCovariates = NULL) {
  if (is.null(cyclopsData)) {
    built <- .pooledRowsData(pooled, covariates, basis, basisIds, presentBasisIds, interactionRef, interactionBasis, rowIntervals, covariateReach, parentCovariates)
    cyclopsData <- built$cyclopsData
    extraIds <- built$extraIds
  }
  if (buildOnly) {
    return(list(cyclopsData = cyclopsData, extraIds = extraIds))
  }
  ids <- as.numeric(Cyclops::getCovariateIds(cyclopsData))
  fixed <- ids %in% c(extraIds, fixedIds)
  if (!is.null(refit$start)) {
    refit$startingCoefficients <- refit$start(ids)
  }
  cyclopsFit <- .fitCyclops(cyclopsData, prior, fitCensoringModelsArgs$control, fitCensoringModelsArgs$stopOnError, fixedCoefficients = if (any(fixed)) fixed, refit = refit)
  if (is.character(cyclopsFit)) {
    return(cyclopsFit)
  }
  coefficients <- stats::coef(cyclopsFit)
  coefficients <- coefficients[!names(coefficients) %in% as.character(c(extraIds, fixedIds))]
  others <- setdiff(names(coefficients), "(Intercept)")
  coefficients <- coefficients[c("(Intercept)", others[order(as.numeric(others))])]
  return(list(fit = cyclopsFit, coefficients = coefficients))
}

# The Cyclops data of .fitPooledRows() and the IDs of its extra (fixed) basis columns.
.pooledRowsData <- function(pooled, covariates, basis, basisIds, presentBasisIds, interactionRef, interactionBasis, rowIntervals, covariateReach = NULL, parentCovariates = NULL) {
  outcomes <- pooled$outcomes
  if (is.null(covariates)) {
    covariates <- tibble(rowId = numeric(0), covariateId = numeric(0), covariateValue = numeric(0))
  } else {
    covariates <- collect(covariates)
  }
  columnIds <- basisIds[match(colnames(interactionBasis), colnames(basis))]
  extra <- is.na(columnIds)
  columnIds[extra] <- min(c(0, basisIds, interactionRef$interactionId)) - seq_len(sum(extra))
  values <- cbind(basis[, match(presentBasisIds, basisIds), drop = FALSE], interactionBasis[, extra, drop = FALSE])
  timeBasis <- tibble(
    interval = rep(seq_len(nrow(values)), ncol(values)),
    covariateId = rep(c(presentBasisIds, columnIds[extra]), each = nrow(values)),
    covariateValue = as.vector(values)
  ) |>
    filter(.data$covariateValue != 0)
  firstRow <- vapply(seq_len(ncol(interactionBasis)), function(column) {
    min(c(Inf, rowIntervals[interactionBasis[rowIntervals + 1L, column] != 0]))
  }, numeric(1))
  lastInterval <- if (is.null(covariateReach)) {
    tapply(pooled$persons$lastInterval[match(covariates$rowId, pooled$persons$rowId)], covariates$covariateId, max)
  } else {
    covariateReach
  }
  covariateLast <- lastInterval[as.character(interactionRef$covariateId)]
  keep <- !is.na(covariateLast) & firstRow[interactionRef$columnIndex] <= covariateLast
  timeEffectMap <- tibble(
    covariateId = interactionRef$covariateId,
    timeCovariateId = columnIds[interactionRef$columnIndex],
    interactionId = interactionRef$interactionId
  )[keep, ]
  # (Two calls, so that a Cyclops without parent rows never sees the argument. The persons of
  # `parentCovariates` without rows leave quietly.)
  if (is.null(parentCovariates)) {
    cyclopsData <- Cyclops::convertToCyclopsData(
      outcomes,
      covariates,
      modelType = "plr",
      timeBasis = if (nrow(timeBasis) > 0) timeBasis,
      timeEffectMap = if (nrow(timeEffectMap) > 0) timeEffectMap,
      quiet = TRUE
    )
  } else {
    cyclopsData <- Cyclops::convertToCyclopsData(
      outcomes,
      covariates,
      modelType = "plr",
      timeBasis = if (nrow(timeBasis) > 0) timeBasis,
      timeEffectMap = if (nrow(timeEffectMap) > 0) timeEffectMap,
      quiet = TRUE,
      parentCovariates = collect(parentCovariates) |>
        dplyr::rename(parentId = "rowId")
    )
  }
  return(list(cyclopsData = cyclopsData, extraIds = columnIds[extra]))
}

# The intervals, time basis and interaction basis of the pooled logistic hazard model fit on `fitSet`
# (the risk set, or a sample of its persons) through `horizon`, from the days at risk only (no
# covariates): .fitLogisticCensoringModel() builds its model on them, and .fitCensoringModelsWithFits()
# finds from them, before any fit, when the model has no interaction columns. `removed` (time-varying
# covariates with a structural zero, .structuralAtRisk()): NULL, or the person-intervals (`atRisk`) and
# `initiations` per interval that leave the model with covariates.
.logisticHazardGrid <- function(fitSet, horizon, fitCensoringModelsArgs, removed = NULL) {
  intervalLength <- fitCensoringModelsArgs$timeBasis$intervalLength
  nIntervals <- horizon %/% intervalLength + 1L
  k <- seq_len(nIntervals) - 1L
  lastInterval <- fitSet$lastDay %/% intervalLength
  # With the indicator basis, the hazard of an interval without initiations is 0, and that of an
  # interval in which everyone at risk initiates is 1 (its coefficient is -Inf or Inf at the maximum
  # likelihood). The rows of these intervals carry no information on the other coefficients. So they
  # are left out of the fit, and the first remaining interval is the reference. This is the exact
  # limit of the fit, which would otherwise not converge.
  fitIntervals <- k
  fullIntervals <- integer(0)
  initiations <- NULL
  atRisk <- NULL
  if (fitCensoringModelsArgs$timeBasis$type == "indicator" && sum(fitSet$y) > 0) {
    initiations <- .tabulateFrequency(lastInterval[fitSet$y == 1] + 1L, fitSet[["frequency"]][fitSet$y == 1], nIntervals)
    atRisk <- rev(cumsum(rev(.tabulateFrequency(lastInterval + 1L, fitSet[["frequency"]], nIntervals))))
    if (!is.null(removed)) {
      initiations <- initiations - removed$initiations
      atRisk <- atRisk - removed$atRisk
    }
    fullIntervals <- k[initiations > 0 & initiations == atRisk]
    fitIntervals <- k[initiations > 0 & initiations < atRisk]
  }
  basis <- .createTimeBasisMatrix(fitCensoringModelsArgs$timeBasis, nIntervals, fitIntervals)
  # The intervals with rows in the fit:
  rowIntervals <- fitIntervals[fitIntervals <= max(c(-1L, lastInterval))]
  return(list(
    intervalLength = intervalLength,
    nIntervals = nIntervals,
    k = k,
    fitIntervals = fitIntervals,
    fullIntervals = fullIntervals,
    initiations = initiations,
    atRisk = atRisk,
    basis = basis,
    rowIntervals = rowIntervals,
    interactionBasis = .createInteractionBasis(fitCensoringModelsArgs$covariateTimeInteraction, basis, k, rowIntervals)
  ))
}

# Fit on `fitSet` (the risk set, or a sample of its persons), with the linear predictor of every person
# of the risk set. `refit`: as for .fitCoxCensoringModel(). A replicate refits the full data's Cyclops data
# when its drawn persons have the full data's tidying and the same intervals in the fit and interaction
# columns; the covariates, interactions and time-basis columns without rows of positive weight are then
# fixed at 0. `grid`: NULL, or .logisticHazardGrid() of `fitSet`, when the caller has built it.
# `timeVarying` (a model that uses the time-varying covariates; NULL otherwise): a list with their `ref`
# (.timeVaryingCovariateRef()), the `seed` of the fit budget's sample, and `mapped` (NULL, or the reweight
# bootstrap's cache, .getRiskSetTimeVaryingCovariates()). The model with covariates then also has the
# time-varying covariates' values L(k) on the first day of each interval (main effects): "lr" adds them to
# its rows, and "plr" splits each person into pieces on which they are constant (.createPooledPieces()).
# The numerator model keeps the rows without them (one per person for "plr"). The fit budget
# (.applyTimeVaryingFitBudget()) can reduce the sample, and the checks of .checkTimeVaryingSeparation() can
# take the person-intervals of a structural zero out of the model with covariates (with the indicator
# basis, its intervals are then those of the remaining rows, and the numerator keeps those of all rows).
.fitLogisticCensoringModel <- function(riskSet, horizon, cloneCensorWeightData, fitCensoringModelsArgs, prior, description = "initiation hazard model", fitSet = riskSet, refit = NULL, grid = NULL, timeVarying = NULL) {
  if (is.null(grid)) {
    grid <- .logisticHazardGrid(fitSet, horizon, fitCensoringModelsArgs)
  }
  intervalLength <- grid$intervalLength
  nIntervals <- grid$nIntervals
  k <- grid$k
  intervals <- tibble(
    k = k,
    startDay = k * intervalLength,
    endDay = pmin((k + 1L) * intervalLength - 1L, horizon)
  )
  riskSet$lastInterval <- riskSet$lastDay %/% intervalLength
  fitSet$lastInterval <- fitSet$lastDay %/% intervalLength
  buildOnly <- isTRUE(refit$buildOnly)

  covariateData <- .getRiskSetCovariateData(riskSet, cloneCensorWeightData, fitCensoringModelsArgs, tidy = !buildOnly)
  if (is.null(covariateData)) {
    covariateData <- Andromeda::andromeda(covariates = tibble(rowId = integer(0), covariateId = numeric(0), covariateValue = numeric(0)))
  }
  on.exit(close(covariateData))
  tidySignature <- attr(covariateData, "tidySignature")
  # Time-varying covariates: their values on the risk set (table tvValues), the fit budget, and the checks.
  numeratorGrid <- grid
  timeVaryingIds <- numeric(0)
  structuralIds <- numeric(0)
  removed <- NULL
  if (!is.null(timeVarying)) {
    timeVaryingData <- .getRiskSetTimeVaryingCovariates(covariateData, riskSet, cloneCensorWeightData, timeVarying$ref, intervalLength, timeVarying$mapped, tidy = !buildOnly)
    if (!is.null(riskSet[["frequency"]])) {
      tidySignature <- list(
        present = c(tidySignature$present, timeVaryingData$signature$present),
        maxValue = c(tidySignature$maxValue, timeVaryingData$signature$maxValue),
        deleted = c(tidySignature$deleted, timeVaryingData$signature$deleted)
      )
    }
    if (buildOnly) {
      # The reweight bootstrap's full data is not kept when its fit would exceed the budget: every
      # replicate fits its own sample.
      budget <- .timeVaryingFitBudget(covariateData, fitSet, grid, fitCensoringModelsArgs)
      if (budget$valuesOn > budget$budget) {
        return(list())
      }
      fitSample <- c(before = .count(fitSet), after = .count(fitSet))
    } else {
      applied <- .applyTimeVaryingFitBudget(covariateData, fitSet, grid, fitCensoringModelsArgs, timeVarying$seed, description)
      budget <- applied$budget
      fitSample <- c(before = applied$before, after = applied$after)
      if (applied$after < applied$before) {
        fitSet <- applied$fitSet
        grid <- .logisticHazardGrid(fitSet, horizon, fitCensoringModelsArgs)
        numeratorGrid <- grid
        # The values of the fit on the sample, for the diagnostics (with the pieces of the sample):
        if ("pieces" %in% names(covariateData)) {
          covariateData$pieces <- NULL
        }
        budget <- .timeVaryingFitBudget(covariateData, fitSet, grid, fitCensoringModelsArgs)
      }
    }
    checks <- .checkTimeVaryingFit(covariateData, riskSet, fitSet, grid, horizon, timeVarying$ref, fitCensoringModelsArgs, description, canRefit = !buildOnly)
    if (!is.null(checks$refit)) {
      # A separation of the sample that the whole risk set does not show: the fit is on the whole risk set.
      fitSet <- riskSet
      grid <- checks$refit$grid
      numeratorGrid <- grid
      budget <- checks$refit$budget
      fitSample <- c(before = .count(fitSet), after = .count(fitSet))
      checks <- .checkTimeVaryingFit(covariateData, riskSet, fitSet, grid, horizon, timeVarying$ref, fitCensoringModelsArgs, description, canRefit = FALSE)
    }
    if (length(checks$droppedIds) > 0) {
      covariateData$tvDropped <- tibble(covariateId = as.numeric(checks$droppedIds))
      .andromedaExecute(covariateData, "DELETE FROM tvValues WHERE covariateId IN (SELECT covariateId FROM tvDropped);")
      covariateData$tvDropped <- NULL
    }
    structuralIds <- checks$structuralIds
    timeVaryingIds <- setdiff(timeVaryingData$covariateIds, c(checks$droppedIds, structuralIds))
    # With the indicator basis, the intervals of the model with covariates are those of the rows that
    # remain after the structural zeros leave:
    grid <- checks$grid
    removed <- checks$removed
  }
  fitIntervals <- grid$fitIntervals
  fullIntervals <- grid$fullIntervals
  initiations <- grid$initiations
  atRisk <- grid$atRisk
  emptyIntervals <- setdiff(k, c(fitIntervals, fullIntervals))
  basis <- grid$basis
  basisIds <- -seq_len(ncol(basis))

  # Sorted, so the interaction IDs (and the order of the model's columns) do not depend on the order in
  # which the database returns the covariates.
  covariateIds <- covariateData$covariates |>
    dplyr::distinct(.data$covariateId) |>
    pull() |>
    sort()
  # Covariate-by-time interactions: column c of `interactionBasis` multiplies every covariate.
  rowIntervals <- grid$rowIntervals
  interactionBasis <- grid$interactionBasis
  interactionRef <- tibble(
    covariateId = rep(as.numeric(covariateIds), ncol(interactionBasis)),
    columnIndex = rep(seq_len(ncol(interactionBasis)), each = length(covariateIds))
  )
  interactionRef$interactionId <- -(ncol(basis) + seq_len(nrow(interactionRef)))
  # The engine: "lr" expands the rows (person x interval) with their covariates in Andromeda; "plr" keeps
  # the covariates one row per person and gives Cyclops the intervals (.createPooledRows()).
  engine <- fitCensoringModelsArgs$pooledLogisticEngine
  # With time-varying covariates, "plr" stores each person's baseline covariates once (Cyclops parent rows)
  # or on each piece:
  parentRows <- .useParentRows(fitCensoringModelsArgs)
  events <- sum(fitSet$y)
  # The reweight bootstrap: whether this replicate refits the full data's Cyclops data (`entry`).
  entry <- refit$entry
  signature <- list(engine = engine, nIntervals = nIntervals, fitIntervals = fitIntervals, fullIntervals = fullIntervals, interactionColumns = colnames(interactionBasis))
  # The time-varying covariates without a penalty in the model with covariates (custom ones unless
  # penalizeCustomTimeVaryingCovariates = TRUE), and the time-varying covariates the replicate's checks
  # left out (a structural zero, or dropped), which its rows must share with the full data's:
  unpenalizedTimeVaryingIds <- numeric(0)
  if (!is.null(timeVarying)) {
    signature$timeVarying <- list(structuralIds = structuralIds, droppedIds = checks$droppedIds, numeratorFitIntervals = numeratorGrid$fitIntervals)
    unpenalizedTimeVaryingIds <- timeVarying$ref$covariateId[timeVarying$ref$custom & timeVarying$ref$unpenalized]
  }
  scale <- NULL
  if (!is.null(refit) && !buildOnly && !is.null(entry$signature) && identical(entry$signature, signature) &&
    !isTRUE(prior$useCrossValidation) && all(fitSet$rowId %in% entry$persons)) {
    scale <- if (is.null(entry$tidySignature)) numeric(0) else .covariateScale(entry$tidySignature, tidySignature)
  }
  reuse <- !is.null(scale)
  rowWeights <- NULL
  # The frequency weights of the rows of the model with covariates, when they differ from those of the
  # numerator model (the pieces of "plr", or the rows without a structural zero of "lr"), and their persons:
  denominatorRowWeights <- NULL
  denominatorRowPersons <- NULL
  # With time-varying covariates: those in the rows of the model with covariates, the number of these rows,
  # and the pieces per person of "plr":
  presentTimeVaryingIds <- numeric(0)
  denominatorRowCount <- NULL
  piecesPerPerson <- c(mean = NA_real_, maximum = NA_real_)
  if (reuse) {
    presentBasisIds <- entry$presentBasisIds
    interactionRef <- entry$interactionRef
    # The scale (.covariateScale()) of each Cyclops covariate ID: of the covariate, or of the covariate
    # of an interaction:
    idScale <- function(ids) {
      interactionIndex <- match(ids, interactionRef$interactionId)
      covariateIds <- ifelse(is.na(interactionIndex), ids, interactionRef$covariateId[interactionIndex])
      result <- scale[as.character(covariateIds)]
      result[is.na(result)] <- 1
      return(as.vector(result))
    }
    nRows <- sum(fitSet[["frequency"]] * findInterval(fitSet$lastInterval, fitIntervals))
    # Covariates, interactions and time-basis columns without rows of positive weight:
    reach <- .covariateReach(covariateData, fitSet)
    if (!is.null(timeVarying)) {
      # The time-varying covariates with rows (they have no interactions):
      reach <- c(reach, stats::setNames(rep(0L, length(checks$withRows)), as.character(checks$withRows)))
    }
    maxLastInterval <- max(c(-1L, fitSet$lastInterval))
    firstRow <- function(columns) {
      vapply(seq_len(ncol(columns)), function(column) min(c(Inf, fitIntervals[columns[fitIntervals + 1L, column] != 0])), numeric(1))
    }
    basisFirst <- firstRow(basis)
    interactionFirst <- firstRow(interactionBasis)
    absentIds <- function(ids) {
      basisIndex <- match(ids, basisIds)
      interactionIndex <- match(ids, interactionRef$interactionId)
      interactionReach <- reach[as.character(interactionRef$covariateId[interactionIndex])]
      present <- ifelse(
        ids == 0,
        TRUE,
        ifelse(
          !is.na(basisIndex),
          basisFirst[basisIndex] <= maxLastInterval,
          ifelse(
            !is.na(interactionIndex),
            !is.na(interactionReach) & interactionReach >= interactionFirst[interactionRef$columnIndex[interactionIndex]],
            as.character(ids) %in% names(reach)
          )
        )
      )
      return(ids[!present])
    }
    # The rows of the Cyclops data: one per person and interval ("lr"), or per person with rows ("plr"):
    frequency <- fitSet[["frequency"]][match(entry$rowPersons, fitSet$rowId)]
    frequency[is.na(frequency)] <- 0
    rowWeights <- if (engine == "lr") frequency else tibble(rowId = entry$rowPersons, weights = frequency)
    if (!is.null(entry$denominatorRowPersons)) {
      # The rows of the model with covariates (pieces of "plr", rows of "lr") weigh as their persons:
      frequency <- fitSet[["frequency"]][match(entry$denominatorRowPersons$personRowId, fitSet$rowId)]
      frequency[is.na(frequency)] <- 0
      denominatorRowWeights <- if (engine == "lr") frequency else tibble(rowId = entry$denominatorRowPersons$rowId, weights = frequency)
    }
  }
  # The name of the coefficient of each Cyclops covariate ID in the model's coefficients (for warm starts):
  coefficientNames <- function(ids) {
    names <- as.character(ids)
    names[ids == 0] <- "(Intercept)"
    basisIndex <- match(ids, basisIds)
    names[!is.na(basisIndex)] <- colnames(basis)[basisIndex[!is.na(basisIndex)]]
    interactionIndex <- match(ids, interactionRef$interactionId)
    names[!is.na(interactionIndex)] <- sprintf(
      "%s:%s",
      as.character(interactionRef$covariateId[interactionIndex[!is.na(interactionIndex)]]),
      colnames(interactionBasis)[interactionRef$columnIndex[interactionIndex[!is.na(interactionIndex)]]]
    )
    return(names)
  }
  startingModel <- refit$startingFits[[refit$startingKey]]
  cyclopsRefit <- function(numerator) {
    if (is.null(refit)) {
      return(NULL)
    }
    startingCoefficients <- if (numerator) startingModel$numerator$coefficients else startingModel$coefficients
    weights <- if (numerator || is.null(denominatorRowWeights)) rowWeights else denominatorRowWeights
    return(list(weights = weights, start = function(ids) .startingCoefficients(refit, startingCoefficients, ids, coefficientNames(ids))))
  }
  if (reuse) {
    # Fits the full data's Cyclops data with the replicate's frequency weights, prior variances scaled to
    # the replicate's normalization, and the absent covariates, interactions and basis columns fixed at 0;
    # returns the coefficients of the replicate's covariates (divided by their scale).
    fitReused <- function(cyclopsData, prior, numerator) {
      fitRefit <- cyclopsRefit(numerator)
      ids <- as.numeric(Cyclops::getCovariateIds(cyclopsData))
      absent <- absentIds(ids)
      prior <- .scaledPrior(prior, ids, idScale(ids), unpenalizedIds = c(0, presentBasisIds, unpenalizedTimeVaryingIds))
      if (engine == "plr") {
        fit <- .fitPooledRows(NULL, NULL, basis, basisIds, presentBasisIds, interactionRef, interactionBasis, rowIntervals, prior, fitCensoringModelsArgs,
                              cyclopsData = cyclopsData, extraIds = entry$extraIds[[if (numerator) "numerator" else "denominator"]], fixedIds = absent, refit = fitRefit)
      } else {
        fixed <- ids %in% absent
        fitRefit$startingCoefficients <- fitRefit$start(ids)
        cyclopsFit <- .fitCyclops(cyclopsData, prior, fitCensoringModelsArgs$control, fitCensoringModelsArgs$stopOnError, fixedCoefficients = if (any(fixed)) fixed, refit = fitRefit)
        if (is.character(cyclopsFit)) {
          return(cyclopsFit)
        }
        coefficients <- stats::coef(cyclopsFit)
        fit <- list(fit = cyclopsFit, coefficients = coefficients[!names(coefficients) %in% as.character(absent)])
      }
      if (is.character(fit)) {
        return(fit)
      }
      coefficientIds <- suppressWarnings(as.numeric(names(fit$coefficients)))
      coefficientIds[names(fit$coefficients) == "(Intercept)"] <- 0
      fit$coefficients <- fit$coefficients / idScale(coefficientIds)
      return(fit)
    }
    fitNumerator <- function() fitReused(entry$numeratorData, Cyclops::createPrior("none"), TRUE)
    fitDenominator <- function(prior) fitReused(entry$denominatorData, prior, FALSE)
  } else if (engine == "lr") {
    covariateData$interactionRef <- interactionRef
    covariateData$interactionBasis <- tibble(
      k = rep(k, ncol(interactionBasis)),
      columnIndex = rep(seq_len(ncol(interactionBasis)), each = nIntervals),
      zValue = as.vector(interactionBasis)
    ) |>
      filter(.data$zValue != 0)
    covariateData$riskSet <- fitSet |>
      select("rowId", "subjectId", "lastInterval", "y")
    covariateData$intervals <- tibble(k = fitIntervals)
    covariateData$basis <- tibble(
      k = rep(k, ncol(basis)),
      covariateId = rep(as.numeric(basisIds), each = nIntervals),
      covariateValue = as.vector(basis)
    ) |>
      filter(.data$covariateValue != 0)
    .andromedaExecute(covariateData, "
      CREATE TABLE hazardRows AS
      SELECT CAST(ROW_NUMBER() OVER (ORDER BY riskSet.rowId, intervals.k) AS DOUBLE) AS rowId,
        riskSet.rowId AS personRowId,
        riskSet.subjectId,
        intervals.k,
        CASE WHEN riskSet.y = 1 AND intervals.k = riskSet.lastInterval THEN 1 ELSE 0 END AS y
      FROM riskSet
      INNER JOIN intervals
        ON intervals.k <= riskSet.lastInterval;")
    # subjectId keeps the rows of a person in one cross-validation fold (Cyclops 4.0.1 or later)
    .andromedaExecute(covariateData, "
      CREATE TABLE hazardOutcomes AS
      SELECT rowId, y, subjectId
      FROM hazardRows;")
    .andromedaExecute(covariateData, "
      CREATE TABLE hazardBasis AS
      SELECT hazardRows.rowId,
        basis.covariateId,
        basis.covariateValue
      FROM hazardRows
      INNER JOIN basis
        ON hazardRows.k = basis.k;")
    if (is.null(timeVarying)) {
      .andromedaExecute(covariateData, "
        CREATE TABLE hazardCovariates AS
        SELECT hazardRows.rowId,
          covariates.covariateId,
          covariates.covariateValue
        FROM hazardRows
        INNER JOIN covariates
          ON hazardRows.personRowId = covariates.rowId
        UNION ALL
        SELECT rowId, covariateId, covariateValue
        FROM hazardBasis
        UNION ALL
        SELECT hazardRows.rowId,
          interactionRef.interactionId AS covariateId,
          covariates.covariateValue * interactionBasis.zValue AS covariateValue
        FROM hazardRows
        INNER JOIN interactionBasis
          ON hazardRows.k = interactionBasis.k
        INNER JOIN covariates
          ON hazardRows.personRowId = covariates.rowId
        INNER JOIN interactionRef
          ON covariates.covariateId = interactionRef.covariateId
            AND interactionBasis.columnIndex = interactionRef.columnIndex;")
    } else {
      # The rows of the model with covariates (without those of a structural zero), with the values of the
      # time-varying covariates on each row's interval:
      denominatorRows <- "hazardRows"
      if (length(structuralIds) > 0) {
        denominatorRows <- "denominatorRows"
        .andromedaExecute(covariateData, "
          CREATE TABLE denominatorRows AS
          SELECT hazardRows.*
          FROM hazardRows
          WHERE NOT EXISTS (
            SELECT 1
            FROM tvStructuralRuns
            WHERE tvStructuralRuns.rowId = hazardRows.personRowId
              AND hazardRows.k BETWEEN tvStructuralRuns.fromInterval AND tvStructuralRuns.toInterval
          );")
        .andromedaExecute(covariateData, "
          CREATE TABLE denominatorOutcomes AS
          SELECT rowId, y, subjectId
          FROM denominatorRows;")
      }
      .andromedaExecute(covariateData, sprintf("
        CREATE TABLE hazardTimeVarying AS
        SELECT %1$s.rowId,
          tvValues.covariateId,
          tvValues.covariateValue
        FROM %1$s
        INNER JOIN tvValues
          ON %1$s.personRowId = tvValues.rowId
            AND %1$s.k BETWEEN tvValues.fromInterval AND tvValues.toInterval;", denominatorRows))
      .andromedaExecute(covariateData, sprintf("
        CREATE TABLE hazardCovariates AS
        SELECT %1$s.rowId,
          covariates.covariateId,
          covariates.covariateValue
        FROM %1$s
        INNER JOIN covariates
          ON %1$s.personRowId = covariates.rowId
        UNION ALL
        SELECT hazardBasis.rowId, hazardBasis.covariateId, hazardBasis.covariateValue
        FROM hazardBasis
        %2$s
        UNION ALL
        SELECT %1$s.rowId,
          interactionRef.interactionId AS covariateId,
          covariates.covariateValue * interactionBasis.zValue AS covariateValue
        FROM %1$s
        INNER JOIN interactionBasis
          ON %1$s.k = interactionBasis.k
        INNER JOIN covariates
          ON %1$s.personRowId = covariates.rowId
        INNER JOIN interactionRef
          ON covariates.covariateId = interactionRef.covariateId
            AND interactionBasis.columnIndex = interactionRef.columnIndex
        UNION ALL
        SELECT rowId, covariateId, covariateValue
        FROM hazardTimeVarying;",
        denominatorRows,
        if (denominatorRows == "hazardRows") "" else "INNER JOIN denominatorRows ON hazardBasis.rowId = denominatorRows.rowId"
      ))
      presentTimeVaryingIds <- .andromedaSql(covariateData, "SELECT DISTINCT covariateId FROM hazardTimeVarying ORDER BY covariateId;")$covariateId
      covariateData$hazardTimeVarying <- NULL
      denominatorRowCount <- covariateData[[denominatorRows]] |>
        count() |>
        pull()
      if (!is.null(refit) && denominatorRows != "hazardRows") {
        denominatorRowPersons <- .andromedaSql(covariateData, "SELECT rowId, personRowId FROM denominatorRows ORDER BY rowId;")
        denominatorRowWeights <- fitSet[["frequency"]][match(denominatorRowPersons$personRowId, fitSet$rowId)]
      }
    }
    nRows <- covariateData$hazardRows |>
      count() |>
      pull()
    # Basis columns with no rows (intervals nobody reaches) are not in the model:
    presentBasisIds <- covariateData$hazardBasis |>
      dplyr::distinct(.data$covariateId) |>
      pull()
    if (!is.null(refit)) {
      # The person of each row, in the order of the rows (their rowIds), for the frequency weights:
      rowPersons <- .andromedaSql(covariateData, "SELECT personRowId FROM hazardRows ORDER BY rowId;")$personRowId
      rowWeights <- fitSet[["frequency"]][match(rowPersons, fitSet$rowId)]
    }

    lrData <- function(covariates) Cyclops::convertToCyclopsData(covariateData$hazardOutcomes, covariates, modelType = "lr", quiet = TRUE)
    fitLr <- function(cyclopsData, prior, numerator) {
      fitRefit <- cyclopsRefit(numerator)
      if (!is.null(fitRefit)) {
        fitRefit$startingCoefficients <- fitRefit$start(as.numeric(Cyclops::getCovariateIds(cyclopsData)))
      }
      cyclopsFit <- .fitCyclops(cyclopsData, prior, fitCensoringModelsArgs$control, fitCensoringModelsArgs$stopOnError, refit = fitRefit)
      if (is.character(cyclopsFit)) {
        return(cyclopsFit)
      }
      return(list(fit = cyclopsFit, coefficients = stats::coef(cyclopsFit)))
    }
    numeratorData <- function() lrData(covariateData$hazardBasis)
    denominatorData <- function() lrData(covariateData$hazardCovariates)
    if (!is.null(timeVarying) && length(structuralIds) > 0) {
      denominatorData <- function() Cyclops::convertToCyclopsData(covariateData$denominatorOutcomes, covariateData$hazardCovariates, modelType = "lr", quiet = TRUE)
    }
    fitNumerator <- function() fitLr(numeratorData(), Cyclops::createPrior("none"), TRUE)
    fitDenominator <- function(prior) fitLr(denominatorData(), prior, FALSE)
    interceptOnly <- function() .fitInterceptOnly(covariateData)
  } else {
    pooled <- .createPooledRows(fitSet, fitIntervals)
    nRows <- pooled$nRows
    presentBasisIds <- basisIds[colSums(basis[rowIntervals + 1L, , drop = FALSE] != 0) > 0]
    if (!is.null(refit)) {
      rowWeights <- tibble(rowId = pooled$persons$rowId, weights = fitSet[["frequency"]][match(pooled$persons$rowId, fitSet$rowId)])
    }
    interceptOnly <- function() c("(Intercept)" = stats::qlogis(sum(pooled$outcomes$y) / nRows))
    numeratorArgs <- list(pooled, NULL, basis, basisIds, presentBasisIds, interactionRef[0, ], interactionBasis[, 0, drop = FALSE], rowIntervals, Cyclops::createPrior("none"), fitCensoringModelsArgs)
    numeratorData <- function() do.call(.fitPooledRows, c(numeratorArgs, list(buildOnly = TRUE)))
    fitNumerator <- function() do.call(.fitPooledRows, c(numeratorArgs, list(refit = cyclopsRefit(TRUE))))
    # Only the covariates of the persons with rows (the fit sample) leave Andromeda:
    covariateData$pooledPersons <- pooled$persons |>
      select("rowId")
    fitCovariates <- covariateData$covariates |>
      dplyr::inner_join(covariateData$pooledPersons, by = "rowId")
    denominatorData <- function() {
      .fitPooledRows(pooled, fitCovariates, basis, basisIds, presentBasisIds, interactionRef, interactionBasis, rowIntervals, prior, fitCensoringModelsArgs, buildOnly = TRUE)
    }
    fitDenominator <- function(prior) {
      .fitPooledRows(pooled, fitCovariates, basis, basisIds, presentBasisIds, interactionRef, interactionBasis, rowIntervals, prior, fitCensoringModelsArgs, refit = cyclopsRefit(FALSE))
    }
    if (!is.null(timeVarying)) {
      # The model with covariates on the pieces of the persons, with the baseline covariates of the person
      # (once per person with parent rows, the persons of fitCovariates) and the time-varying ones of the
      # piece; the interaction keep check uses each person's covariates and lastInterval
      # (.covariateReach()). The numerator keeps the person rows.
      pieces <- .createPooledPieces(covariateData, fitSet, fitIntervals, structural = length(structuralIds) > 0, parentIds = parentRows)
      piecesPerPerson <- pieces$piecesPerPerson
      .createPieceCovariates(covariateData, baseline = !parentRows)
      presentTimeVaryingIds <- .andromedaSql(covariateData, "
        SELECT DISTINCT pieceCovariates.covariateId
        FROM pieceCovariates
        INNER JOIN (SELECT DISTINCT covariateId FROM tvValues) timeVaryingIds
          ON pieceCovariates.covariateId = timeVaryingIds.covariateId
        ORDER BY pieceCovariates.covariateId;")$covariateId
      denominatorRowCount <- pieces$nRows
      piecesReach <- .covariateReach(covariateData, pieces$persons)
      if (!is.null(refit)) {
        denominatorRowPersons <- tibble(rowId = pieces$piecePersons$pieceId, personRowId = pieces$piecePersons$personRowId)
        denominatorRowWeights <- tibble(rowId = denominatorRowPersons$rowId, weights = fitSet[["frequency"]][match(denominatorRowPersons$personRowId, fitSet$rowId)])
      }
      denominatorData <- function() {
        .fitPooledRows(pieces, covariateData$pieceCovariates, basis, basisIds, presentBasisIds, interactionRef, interactionBasis, rowIntervals, prior, fitCensoringModelsArgs, buildOnly = TRUE, covariateReach = piecesReach,
                       parentCovariates = if (parentRows) fitCovariates)
      }
      fitDenominator <- function(prior) {
        .fitPooledRows(pieces, covariateData$pieceCovariates, basis, basisIds, presentBasisIds, interactionRef, interactionBasis, rowIntervals, prior, fitCensoringModelsArgs, refit = cyclopsRefit(FALSE), covariateReach = piecesReach,
                       parentCovariates = if (parentRows) fitCovariates)
      }
    }
  }
  if (!is.null(refit)) {
    # With frequency weights, the intercept-only model is the log-odds of the weighted rows:
    nRows <- sum(fitSet[["frequency"]] * findInterval(fitSet$lastInterval, fitIntervals))
    rowEvents <- sum(fitSet[["frequency"]][fitSet$y == 1 & fitSet$lastInterval %in% fitIntervals])
    interceptOnly <- function() c("(Intercept)" = stats::qlogis(rowEvents / nRows))
  }
  # Whether the model with covariates is fit, and its covariates (with the time-varying ones):
  fitWithCovariates <- length(covariateIds) > 0 && events > 0 && nRows > 0
  modelCovariateIds <- covariateIds
  if (!is.null(timeVarying)) {
    if (reuse) {
      presentTimeVaryingIds <- intersect(timeVaryingIds, entry$covariateIds)
    }
    if (is.null(denominatorRowCount)) {
      denominatorRowCount <- nRows
    }
    modelCovariateIds <- c(covariateIds, presentTimeVaryingIds)
    # A structural zero alone (no other covariates) still takes its rows out of the model:
    fitWithCovariates <- (length(modelCovariateIds) > 0 || length(structuralIds) > 0) && events > 0 && denominatorRowCount > 0
  }
  if (buildOnly) {
    # The full data's Cyclops data of the numerator (when a model with a time basis fits it) and of the
    # model with covariates, for replicates to refit:
    built <- list(
      signature = signature,
      tidySignature = tidySignature,
      persons = fitSet$rowId,
      rowPersons = if (engine == "lr") rowPersons else pooled$persons$rowId,
      presentBasisIds = presentBasisIds,
      covariateIds = modelCovariateIds,
      interactionRef = interactionRef,
      extraIds = list()
    )
    if (!is.null(denominatorRowPersons)) {
      built$denominatorRowPersons <- denominatorRowPersons
    }
    if (nRows > 0 && events > 0 && length(presentBasisIds) > 0 && fitCensoringModelsArgs$timeBasis$type != "indicator") {
      data <- numeratorData()
      built$numeratorData <- if (engine == "lr") data else data$cyclopsData
      built$extraIds$numerator <- data$extraIds
    }
    if (fitWithCovariates) {
      data <- denominatorData()
      built$denominatorData <- if (engine == "lr") data else data$cyclopsData
      built$extraIds$denominator <- data$extraIds
    }
    return(built)
  }
  if (length(covariateIds) > 0 && events > 0 && nRows > 0) {
    requested <- if (fitCensoringModelsArgs$covariateTimeInteraction == "day0") "day0" else colnames(basis)
    .messageDroppedInteractions(fitCensoringModelsArgs$covariateTimeInteraction, requested, colnames(interactionBasis), rowIntervals, nIntervals, intervalLength, description)
  }

  # Numerator: intercept and time basis.
  numeratorError <- NULL
  if (nRows == 0) {
    # Every interval has a hazard of 0 or 1, so there is nothing to fit. The intercept is the first
    # interval's log-odds.
    numeratorCoefficients <- c("(Intercept)" = if (0L %in% fullIntervals) Inf else -Inf)
  } else if (length(presentBasisIds) == 0 || events == 0) {
    numeratorCoefficients <- interceptOnly()
  } else if (fitCensoringModelsArgs$timeBasis$type == "indicator") {
    # The indicator basis is saturated in the fitted intervals, so the maximum likelihood fit is the
    # observed hazard of each: the intercept is the log-odds of the reference (first) interval, and the
    # coefficient of each later interval's column (in interval order) its log-odds minus the reference's.
    logOdds <- stats::qlogis(initiations[fitIntervals + 1L] / atRisk[fitIntervals + 1L])
    numeratorCoefficients <- c(logOdds[1], logOdds[-1] - logOdds[1])
    names(numeratorCoefficients) <- c("(Intercept)", as.character(basisIds))
  } else {
    numeratorFit <- fitNumerator()
    if (is.character(numeratorFit)) {
      numeratorError <- paste("Fitting the numerator model failed:", numeratorFit)
      message(numeratorError, ". Using an intercept-only numerator model")
      numeratorCoefficients <- interceptOnly()
    } else {
      numeratorCoefficients <- numeratorFit$coefficients
    }
  }

  # Denominator: intercept, time basis and covariates.
  coefficients <- numeratorCoefficients
  priorVariance <- NA_real_
  error <- "OK"
  linearPredictor <- rep(0, nrow(riskSet))
  interactionPredictions <- tibble(rowId = integer(0), columnIndex = integer(0), value = numeric(0))
  timeVaryingPredictions <- tibble(rowId = integer(0), fromInterval = integer(0), toInterval = integer(0), value = numeric(0))
  fitted <- FALSE
  if (fitWithCovariates) {
    if (is.null(timeVarying)) {
      error <- .checkHighCorrelation(covariateData, fitSet, fitCensoringModelsArgs)
    } else {
      error <- if (length(covariateIds) > 0) .checkHighCorrelation(covariateData, fitSet, fitCensoringModelsArgs)
      if (is.null(error)) {
        error <- checks$error
      }
    }
    if (is.null(error)) {
      error <- "OK"
      # The interaction columns are not excluded, so they are penalized like the covariates. Custom
      # time-varying covariates are not penalized (unless penalizeCustomTimeVaryingCovariates = TRUE):
      if (!reuse) {
        prior <- .restrictPrior(prior, modelCovariateIds, unpenalizedIds = c(0, presentBasisIds, intersect(unpenalizedTimeVaryingIds, presentTimeVaryingIds)))
      }
      if (reuse) {
        prior <- .restrictPrior(prior, entry$covariateIds, unpenalizedIds = c(0, presentBasisIds, intersect(unpenalizedTimeVaryingIds, presentTimeVaryingIds)))
      }
      cyclopsFit <- fitDenominator(prior)
      if (is.character(cyclopsFit)) {
        error <- cyclopsFit
      } else {
        fitted <- TRUE
        coefficients <- cyclopsFit$coefficients
        priorVariance <- .getPriorVariance(prior, cyclopsFit$fit)
        isInteraction <- names(coefficients) %in% as.character(interactionRef$interactionId)
        isTimeVarying <- names(coefficients) %in% as.character(presentTimeVaryingIds)
        covariateCoefficients <- coefficients[!names(coefficients) %in% c("(Intercept)", as.character(basisIds)) & !isInteraction & !isTimeVarying]
        linearPredictor <- .computeLinearPredictor(covariateData, riskSet, covariateCoefficients)
        interactionPredictions <- .computeInteractionPredictions(covariateData, interactionRef, coefficients[isInteraction])
        if (!is.null(timeVarying)) {
          timeVaryingPredictions <- .timeVaryingPredictions(covariateData, coefficients[isTimeVarying], structuralIds)
          # A structural zero is a coefficient of -Inf (a hazard of 0 where the covariate is not 0):
          coefficients <- c(coefficients, stats::setNames(rep(-Inf, length(structuralIds)), as.character(structuralIds)))
        }
      }
    }
    if (error != "OK") {
      message("Using the censoring model without covariates: ", error)
    }
  }
  baseline <- .computeBaseline(coefficients, basis, basisIds, emptyIntervals, fullIntervals)
  numeratorBaseline <- .computeBaseline(numeratorCoefficients, basis, basisIds, emptyIntervals, fullIntervals)
  numeratorBasis <- basis
  numeratorBasisIds <- basisIds
  numeratorEmptyIntervals <- emptyIntervals
  numeratorFullIntervals <- fullIntervals
  if (!is.null(removed)) {
    # With a structural zero and the indicator basis, the numerator model keeps the intervals of all rows
    # (numeratorGrid), so that its hazard is not 1 in an interval where only the rows of the structural
    # zero do not initiate:
    numeratorBasis <- numeratorGrid$basis
    numeratorBasisIds <- -seq_len(ncol(numeratorBasis))
    numeratorFullIntervals <- numeratorGrid$fullIntervals
    numeratorEmptyIntervals <- setdiff(k, c(numeratorGrid$fitIntervals, numeratorFullIntervals))
    numeratorCoefficients <- .indicatorNumeratorCoefficients(numeratorGrid, fitSet, numeratorBasisIds)
    numeratorBaseline <- .computeBaseline(numeratorCoefficients, numeratorBasis, numeratorBasisIds, numeratorEmptyIntervals, numeratorFullIntervals)
    if (!fitted) {
      # The model is the numerator model:
      coefficients <- numeratorCoefficients
      baseline <- numeratorBaseline
      basis <- numeratorBasis
      basisIds <- numeratorBasisIds
      emptyIntervals <- numeratorEmptyIntervals
      fullIntervals <- numeratorFullIntervals
      interactionBasis <- numeratorGrid$interactionBasis
    }
  }
  if (.count(fitSet) < .count(riskSet) && fitCensoringModelsArgs$timeBasis$type == "indicator" && !is.null(timeVarying)) {
    # As below, with the time-varying part of the linear predictor in the mean, and without the
    # person-intervals of a structural zero (hazard 0) in the model with covariates:
    allInitiations <- .tabulateFrequency(riskSet$lastInterval[riskSet$y == 1] + 1L, riskSet[["frequency"]][riskSet$y == 1], nIntervals)
    allAtRisk <- rev(cumsum(rev(.tabulateFrequency(riskSet$lastInterval + 1L, riskSet[["frequency"]], nIntervals))))
    sums <- .timeVaryingAtRiskSums(riskSet, linearPredictor, timeVaryingPredictions, nIntervals)
    allLinearPredictor <- rev(cumsum(rev(.tabulateFrequency(riskSet$lastInterval + 1L, .frequency(riskSet) * linearPredictor, nIntervals))))
    observed <- k[k %in% c(numeratorEmptyIntervals, numeratorFullIntervals) & allInitiations > 0 & allInitiations < allAtRisk]
    numeratorBaseline[observed + 1L] <- stats::qlogis(allInitiations[observed + 1L] / allAtRisk[observed + 1L])
    modelInitiations <- allInitiations - sums$structuralInitiations
    modelAtRisk <- allAtRisk - sums$structuralAtRisk
    observed <- k[k %in% c(emptyIntervals, fullIntervals) & modelInitiations > 0 & modelInitiations < modelAtRisk]
    meanLinearPredictor <- (allLinearPredictor - sums$structuralLinearPredictor + sums$timeVarying) / modelAtRisk
    baseline[observed + 1L] <- stats::qlogis(modelInitiations[observed + 1L] / modelAtRisk[observed + 1L]) - meanLinearPredictor[observed + 1L]
    emptyIntervals <- setdiff(emptyIntervals, observed)
    fullIntervals <- setdiff(fullIntervals, observed)
  } else if (.count(fitSet) < .count(riskSet) && fitCensoringModelsArgs$timeBasis$type == "indicator") {
    # An interval with a hazard of 0 or 1 in the sample but not in the whole risk set gets the observed
    # hazard of the whole risk set (shifted by the mean linear predictor of its persons in the model
    # with covariates), so that persons outside the sample keep finite weights:
    allInitiations <- .tabulateFrequency(riskSet$lastInterval[riskSet$y == 1] + 1L, riskSet[["frequency"]][riskSet$y == 1], nIntervals)
    allAtRisk <- rev(cumsum(rev(.tabulateFrequency(riskSet$lastInterval + 1L, riskSet[["frequency"]], nIntervals))))
    observed <- k[k %in% c(emptyIntervals, fullIntervals) & allInitiations > 0 & allInitiations < allAtRisk]
    for (interval in observed) {
      logOdds <- stats::qlogis(allInitiations[interval + 1L] / allAtRisk[interval + 1L])
      numeratorBaseline[interval + 1L] <- logOdds
      atRiskThen <- riskSet$lastInterval >= interval
      meanLinearPredictor <- if (is.null(riskSet[["frequency"]])) {
        mean(linearPredictor[atRiskThen])
      } else {
        sum(linearPredictor[atRiskThen] * riskSet[["frequency"]][atRiskThen]) / sum(riskSet[["frequency"]][atRiskThen])
      }
      baseline[interval + 1L] <- logOdds - meanLinearPredictor
    }
    emptyIntervals <- setdiff(emptyIntervals, observed)
    fullIntervals <- setdiff(fullIntervals, observed)
  }
  # Interaction coefficients are named covariateId:column, for example "1001:day0":
  idx <- match(names(coefficients), as.character(interactionRef$interactionId))
  names(coefficients)[!is.na(idx)] <- sprintf(
    "%s:%s",
    as.character(interactionRef$covariateId[idx[!is.na(idx)]]),
    colnames(interactionBasis)[interactionRef$columnIndex[idx[!is.na(idx)]]]
  )
  model <- list(
    modelType = "logistic",
    coefficients = .renameBasisCoefficients(coefficients, basisIds, colnames(basis)),
    priorVariance = priorVariance,
    predictions = .riskSetPredictions(riskSet, inFit = riskSet$rowId %in% fitSet$rowId, linearPredictor = linearPredictor),
    timeBasis = list(
      settings = fitCensoringModelsArgs$timeBasis$toList(),
      intervalLength = intervalLength,
      nIntervals = nIntervals,
      basis = basis,
      emptyIntervals = emptyIntervals,
      fullIntervals = fullIntervals
    ),
    interactions = list(
      type = fitCensoringModelsArgs$covariateTimeInteraction,
      basis = interactionBasis,
      predictions = interactionPredictions
    ),
    intervals = dplyr::mutate(intervals, baseline = baseline),
    numerator = list(
      coefficients = .renameBasisCoefficients(numeratorCoefficients, numeratorBasisIds, colnames(numeratorBasis)),
      intervals = dplyr::mutate(intervals, baseline = numeratorBaseline)
    ),
    diagnostics = c(
      list(
        riskSetSize = .count(riskSet),
        rows = as.integer(nRows),
        events = .countEvents(riskSet),
        auc = NA_real_,
        status = paste(c(numeratorError, if (error != "OK" || is.null(numeratorError)) error), collapse = "; "),
        engine = engine
      ),
      .sampleDiagnostics(riskSet, fitSet)
    )
  )
  if (!is.null(timeVarying)) {
    # The time-varying covariates in the model (with a coefficient, or a structural zero), the time-varying
    # part of the linear predictor of every person of the risk set, and the diagnostics:
    model$timeVarying <- list(
      covariateIds = if (fitted) c(presentTimeVaryingIds, structuralIds) else numeric(0),
      predictions = timeVaryingPredictions,
      diagnostics = list(
        piecesPerPerson = piecesPerPerson,
        pieceStorage = if (engine == "plr") (if (parentRows) "parentRows" else "copied"),
        cyclopsValues = budget$valuesOn,
        cyclopsValuesWithoutTimeVarying = budget$valuesOff,
        fitSample = fitSample,
        predictionRows = nrow(timeVaryingPredictions),
        levels = checks$levels
      )
    )
  }
  return(model)
}

# The interaction basis (intervals x columns) whose columns multiply every covariate: none, an indicator
# of the first interval ("day0": day 0 with daily intervals, the first interval otherwise), or the
# time-basis columns ("interval"). A column that takes a single value over `rowIntervals`, the intervals
# with rows in the fit, would duplicate the covariates, so it is left out (for example "day0" when the
# first interval is not fit, or nobody reaches a later one).
.createInteractionBasis <- function(covariateTimeInteraction, basis, k, rowIntervals) {
  if (covariateTimeInteraction == "day0") {
    interactionBasis <- matrix(as.numeric(k == 0), ncol = 1, dimnames = list(NULL, "day0"))
  } else if (covariateTimeInteraction == "interval") {
    interactionBasis <- basis
  } else {
    interactionBasis <- matrix(0, nrow = length(k), ncol = 0)
  }
  varies <- vapply(seq_len(ncol(interactionBasis)), function(column) {
    length(unique(interactionBasis[rowIntervals + 1L, column])) > 1
  }, logical(1))
  return(interactionBasis[, varies, drop = FALSE])
}

# Says when covariateTimeInteraction asks for interactions but .createInteractionBasis() leaves out some
# or all of their columns (`requested`; `keptColumns` are left), because they take a single value over
# the intervals in the fit (`rowIntervals`), so the model has fewer (or no) covariate-by-time
# interactions than asked for. For "day0", it also says why: nobody (or everybody) initiates in the first
# interval, so there is no first-interval effect to model, or the first interval is the only one fit,
# which shorter intervals can split.
.messageDroppedInteractions <- function(covariateTimeInteraction, requested, keptColumns, rowIntervals, nIntervals, intervalLength, description) {
  if (covariateTimeInteraction == "none") {
    return(invisible(NULL))
  }
  dropped <- setdiff(requested, keptColumns)
  if (length(dropped) == 0 && length(keptColumns) > 0) {
    return(invisible(NULL))
  }
  firstInterval <- if (intervalLength == 1) "day 0" else sprintf("the first interval (days 0-%d)", intervalLength - 1)
  reason <- ""
  if (covariateTimeInteraction == "day0") {
    if (!0L %in% rowIntervals) {
      reason <- sprintf(" Nobody (or everybody) at risk initiates on %s, so there is no effect of the covariates there to model.", firstInterval)
    } else if (intervalLength == 1) {
      reason <- " Day 0 is the only day in the fit, so the covariates' main effects are already their effects on day 0."
    } else {
      reason <- sprintf(" The first interval (days 0-%d) is the only one in the fit, for example when nobody starts in the days of the grace period after it; use shorter intervals to model the effects of the covariates on day 0.", intervalLength - 1)
    }
  }
  message(sprintf(
    "The %s %s covariateTimeInteraction = \"%s\": %s a single value over the intervals in the fit (%s of %d%s; with the indicator basis, intervals in which nobody or everybody at risk initiates are not fit), so they would duplicate the covariates and are left out.%s",
    description,
    if (length(keptColumns) == 0) "has no covariate-by-time interactions although" else sprintf("leaves out the interaction columns %s of", paste(dropped, collapse = ", ")),
    covariateTimeInteraction,
    if (length(keptColumns) == 0) "its interaction columns would take" else "they take",
    if (length(rowIntervals) == 0) "no intervals" else sprintf("interval%s %s", if (length(rowIntervals) == 1) "" else "s", paste(rowIntervals, collapse = ", ")),
    nIntervals,
    if (intervalLength == 1) "" else sprintf(", each %d days", intervalLength),
    reason
  ))
  invisible(NULL)
}

# The covariate part of the interaction coefficients, per person and interaction column with a non-zero
# value (rowId, columnIndex, value): in interval k, the linear predictor of a person gains the sum over
# columns c of interactionBasis[k, c] * value_c.
.computeInteractionPredictions <- function(covariateData, interactionRef, coefficients) {
  coefficients <- coefficients[coefficients != 0]
  if (length(coefficients) == 0) {
    return(tibble(rowId = integer(0), columnIndex = integer(0), value = numeric(0)))
  }
  idx <- match(names(coefficients), as.character(interactionRef$interactionId))
  covariateData$interactionCoefficients <- tibble(
    covariateId = interactionRef$covariateId[idx],
    columnIndex = interactionRef$columnIndex[idx],
    beta = as.vector(coefficients)
  )
  predictions <- .andromedaSql(covariateData, "
    SELECT covariates.rowId,
      interactionCoefficients.columnIndex,
      SUM(covariates.covariateValue * interactionCoefficients.beta) AS value
    FROM covariates
    INNER JOIN interactionCoefficients
      ON covariates.covariateId = interactionCoefficients.covariateId
    GROUP BY covariates.rowId,
      interactionCoefficients.columnIndex
    ORDER BY covariates.rowId,
      interactionCoefficients.columnIndex;")
  covariateData$interactionCoefficients <- NULL
  return(tibble(rowId = as.integer(predictions$rowId), columnIndex = as.integer(predictions$columnIndex), value = predictions$value))
}

# S(day | X) of a hazard model, the probability of no initiation on days 0..day (day <= horizon), for
# the persons `rowIds` of its risk set, computed for `blockSize` persons at a time (the intervals of a
# block are a persons x intervals matrix; each person's result does not depend on the blocks; by default
# a block holds about 2 million person-intervals, so that its memory does not grow with the horizon). With
# time-varying covariates (`timeVarying`), the linear predictor of interval k adds the time-varying part
# of the person's path, held at its value of the person's last interval at risk after it (for
# computePositivity(); the weights do not use those days); a time-varying part of -Inf (a structural
# zero) gives a hazard of 0, also in an interval whose baseline hazard is 1.
.computeHazardSurvival <- function(model, rowIds, day, blockSize = NULL) {
  if (model$modelType == "cox") {
    linearPredictor <- model$predictions$linearPredictor[match(rowIds, model$predictions$rowId)]
    return(exp(-.evaluateCumulativeHazard(model$baselineHazard, day + 1) * exp(linearPredictor)))
  }
  complete <- which(model$intervals$endDay <= day)
  if (is.null(blockSize)) {
    blockSize <- max(1000L, 2000000L %/% max(1L, length(complete)))
  }
  linearPredictorOf <- .hazardLinearPredictorFunction(model, rowIds, complete)
  survival <- numeric(length(rowIds))
  for (block in split(seq_along(rowIds), (seq_along(rowIds) - 1L) %/% blockSize)) {
    eta <- linearPredictorOf(block)
    # log(1 - expit(eta)) = -log(1 + exp(eta)), and -eta for eta > 30 (in place, without ifelse()'s copies):
    logOnePlus <- log1p(exp(eta))
    large <- which(eta > 30)
    logOnePlus[large] <- eta[large]
    dim(logOnePlus) <- c(length(block), length(complete))
    survival[block] <- exp(-rowSums(logOnePlus))
  }
  return(survival)
}

# A function of a block of persons (indices into `rowIds`, of a logistic hazard model's risk set) that
# gives their linear predictor (persons x the intervals `complete`): `baseline` (by default the model's
# intercept and time-basis part of those intervals) plus each person's linear predictor, interactions
# and time-varying part, as .computeHazardSurvival() describes. With `baseline = 0` it is the covariate
# part of the linear predictor.
.hazardLinearPredictorFunction <- function(model, rowIds, complete) {
  person <- match(rowIds, model$predictions$rowId)
  linearPredictor <- model$predictions$linearPredictor[person]
  interactions <- model$interactions
  values <- NULL
  if (!is.null(interactions) && nrow(interactions$predictions) > 0) {
    values <- matrix(0, nrow = nrow(model$predictions), ncol = ncol(interactions$basis))
    values[cbind(match(interactions$predictions$rowId, model$predictions$rowId), interactions$predictions$columnIndex)] <- interactions$predictions$value
  }
  timeVarying <- model$timeVarying$predictions
  if (!is.null(timeVarying) && nrow(timeVarying) > 0) {
    # Each episode's columns (intervals k + 1 among the complete ones), the last one held after the
    # person's last interval at risk, and the episodes of each person (of the distinct `rowIds`):
    lastInterval <- model$predictions$lastDay %/% model$timeBasis$intervalLength
    toInterval <- ifelse(timeVarying$toInterval == lastInterval[match(timeVarying$rowId, model$predictions$rowId)], length(complete) - 1L, timeVarying$toInterval)
    toInterval <- pmin(toInterval, length(complete) - 1L)
    distinctRowIds <- unique(rowIds)
    owner <- match(timeVarying$rowId, distinctRowIds)
    used <- !is.na(owner) & timeVarying$fromInterval <= toInterval
    # The episodes of each distinct row (by its index), and the distinct row of each of `rowIds`:
    episodesOf <- split(which(used), factor(owner[used], levels = seq_along(distinctRowIds)))
    rowOwner <- match(rowIds, distinctRowIds)
  } else {
    timeVarying <- NULL
  }
  return(function(block, baseline = model$intervals$baseline[complete]) {
    eta <- outer(linearPredictor[block], baseline, "+")
    if (!is.null(values)) {
      eta <- eta + values[person[block], , drop = FALSE] %*% t(interactions$basis[complete, , drop = FALSE])
    }
    if (!is.null(timeVarying)) {
      blockOwners <- rowOwner[block]
      owners <- unique(blockOwners)
      episodes <- unlist(episodesOf[owners], use.names = FALSE)
      if (length(episodes) > 0) {
        lengths <- toInterval[episodes] - timeVarying$fromInterval[episodes] + 1L
        columns <- sequence(lengths, from = timeVarying$fromInterval[episodes] + 1L)
        value <- rep(timeVarying$value[episodes], lengths)
        if (anyDuplicated(blockOwners) == 0) {
          # Each owner is one row of the block: add each episode's value to its cells in place
          cells <- cbind(rep(match(owner[episodes], blockOwners), lengths), columns)
          sums <- eta[cells] + value
          sums[value == -Inf] <- -Inf
          eta[cells] <- sums
        } else {
          partOf <- matrix(0, nrow = length(owners), ncol = length(complete))
          partOf[cbind(rep(match(owner[episodes], owners), lengths), columns)] <- value
          part <- partOf[match(blockOwners, owners), , drop = FALSE]
          eta <- eta + part
          eta[part == -Inf] <- -Inf
        }
      }
    }
    return(eta)
  })
}

# S-bar(day) of a hazard model's numerator model (no covariates), the probability of no initiation on
# days 0..day (day <= horizon).
.computeNumeratorSurvival <- function(model, day) {
  if (model$modelType == "cox") {
    return(exp(-.evaluateCumulativeHazard(model$numerator$baselineHazard, day + 1)))
  }
  eta <- model$numerator$intervals$baseline[model$numerator$intervals$endDay <= day]
  return(exp(-sum(ifelse(eta > 30, eta, log1p(exp(eta))))))
}

# The probability of starting on days firstDay..G among the persons who have not started before day
# firstDay, from an initiation hazard model through G: 1 - S(G | X) / S(firstDay - 1 | X), with S(-1) = 1
# (1 - S(G | X) for firstDay = 0), for the persons `rowIds` of its risk set; and the same from its
# numerator model.
.hazardStartProbability <- function(model, rowIds, firstDay, graceEnd) {
  return(1 - .computeHazardSurvival(model, rowIds, graceEnd) / .computeHazardSurvival(model, rowIds, firstDay - 1L))
}

.hazardNumeratorStartProbability <- function(model, firstDay, graceEnd) {
  return(1 - .computeNumeratorSurvival(model, graceEnd) / .computeNumeratorSurvival(model, firstDay - 1L))
}

# The initiation hazard model of an initiateWithin(G) strategy with initiateWithinModel = "hazard" as the
# binary model at G whose weights after G it gives: pi(X) = 1 - S(G | X) for the persons of its risk
# set, and pi-bar = 1 - S-bar(G).
.hazardAsBinaryModel <- function(model) {
  return(list(
    strategyId = model$strategyId,
    type = model$type,
    treatment = model$treatment,
    kind = "binary",
    modelType = "binary",
    horizon = model$horizon,
    predictions = tibble(
      rowId = model$predictions$rowId,
      propensityScore = 1 - .computeHazardSurvival(model, model$predictions$rowId, model$horizon)
    ),
    numerator = list(propensityScore = 1 - .computeNumeratorSurvival(model, model$horizon))
  ))
}

# The model that gives the weights of an initiateWithin strategy, for .writeModelTables(). With
# graceStart = 0 and graceRegime = "binaryAtG": the binary model at G, or the hazard model as one
# (.hazardAsBinaryModel()). Otherwise the probability that a clone still followed after G followed the
# strategy through G is computed per person (the clones that started on days graceStart..G and are under
# follow-up at G): P = E(X) * p, where E(X) = S(graceStart - 1 | X) is the probability of not starting
# before graceStart (1 with graceStart = 0), from the hazard model of the days before graceStart (the
# `early` model with the binary model at G, else the hazard model through G), and p the probability of
# then following the strategy at G:
# - "binaryAtG": p = pi(X), the probability of starting by G of the persons under follow-up at G who
#   have not started before graceStart (binary model, or 1 - S(G | X) / S(graceStart - 1 | X));
# - "naturalGrace": p = 1 for a clone that started before G, and for a clone that started on day G the
#   probability of starting on day G of the persons who reach day G untreated (the last-interval weight:
#   binary model fit on them, or 1 - S(G | X) / S(G - 1 | X)).
# The numerator is the same product from the numerator models: S-bar(graceStart - 1) times the marginal
# probability of starting by G of the persons under follow-up at G who have not started before graceStart
# (binary model: their observed share; hazard model: 1 - S-bar(G) / S-bar(graceStart - 1)), under both
# regimes, so that it is the same for every clone of the strategy after G and the weighted Kaplan-Meier
# risks do not depend on stabilization. With graceStart = 0 the result is a binary model whose
# propensityScore is P; with graceStart > 0 it is the hazard model of the days before graceStart with
# windowEnd = graceStart - 1, switchDay = G, and the survival after the switch `postSurvival` (rowId,
# survival = P) with its numerator `postNumerator`.
.initiateWithinWeightModel <- function(model, persons, sameDayOrdering) {
  graceStart <- if (is.null(model$graceStart)) 0L else as.integer(model$graceStart)
  graceRegime <- if (is.null(model$graceRegime)) "binaryAtG" else model$graceRegime
  if (graceStart == 0 && graceRegime == "binaryAtG") {
    return(if (model$kind == "hazard") .hazardAsBinaryModel(model) else model)
  }
  graceEnd <- as.integer(model$horizon)
  treatmentDay <- if (model$treatment == "treatment") persons$treatmentDay else persons$comparatorTreatmentDay
  riskSet <- .getBinaryRiskSet(persons, treatmentDay, graceEnd, sameDayOrdering, graceStart)
  followers <- riskSet[riskSet$y == 1, ]
  startDay <- treatmentDay[match(followers$rowId, persons$rowId)]
  earlyModel <- if (model$kind == "hazard") model else model$early
  early <- rep(1, nrow(followers))
  earlyNumerator <- 1
  if (graceStart > 0) {
    early <- .computeHazardSurvival(earlyModel, followers$rowId, graceStart - 1L)
    earlyNumerator <- .computeNumeratorSurvival(earlyModel, graceStart - 1L)
  }
  firstDay <- .binaryModelFirstDay(list(graceStart = graceStart, graceEnd = graceEnd), graceRegime)
  # The clones at risk of deviating at G (all of them with "binaryAtG"; those that start on day G with
  # "naturalGrace"):
  atRisk <- startDay >= firstDay
  following <- rep(1, nrow(followers))
  if (model$kind == "binary") {
    following[atRisk] <- model$predictions$propensityScore[match(followers$rowId[atRisk], model$predictions$rowId)]
    numeratorFollowing <- if (graceRegime == "naturalGrace") mean(riskSet$y) else model$numerator$propensityScore
  } else {
    following[atRisk] <- .hazardStartProbability(model, followers$rowId[atRisk], firstDay, graceEnd)
    numeratorFollowing <- .hazardNumeratorStartProbability(model, graceStart, graceEnd)
  }
  if (graceStart == 0) {
    return(list(
      strategyId = model$strategyId,
      type = model$type,
      treatment = model$treatment,
      kind = "binary",
      modelType = "binary",
      horizon = graceEnd,
      predictions = tibble(rowId = followers$rowId, propensityScore = following),
      numerator = list(propensityScore = numeratorFollowing)
    ))
  }
  earlyModel$strategyId <- model$strategyId
  earlyModel$type <- model$type
  earlyModel$treatment <- model$treatment
  earlyModel$windowEnd <- graceStart - 1L
  earlyModel$switchDay <- graceEnd
  earlyModel$postSurvival <- tibble(rowId = followers$rowId, survival = early * following)
  earlyModel$postNumerator <- earlyNumerator * numeratorFollowing
  return(earlyModel)
}

# The intercept plus time-basis part of the linear predictor for each interval (-Inf or Inf, a hazard
# of 0 or 1, for intervals left out of an indicator fit).
.computeBaseline <- function(coefficients, basis, basisIds, emptyIntervals, fullIntervals) {
  baseline <- rep(coefficients[["(Intercept)"]], nrow(basis))
  if (ncol(basis) > 0) {
    gamma <- coefficients[as.character(basisIds)]
    gamma[is.na(gamma)] <- 0
    baseline <- baseline + as.vector(basis %*% gamma)
  }
  baseline[emptyIntervals + 1] <- -Inf
  baseline[fullIntervals + 1] <- Inf
  return(baseline)
}

# Names the time-basis coefficients and orders them: intercept, time basis, covariates.
.renameBasisCoefficients <- function(coefficients, basisIds, basisNames) {
  idx <- match(names(coefficients), as.character(basisIds))
  names(coefficients)[!is.na(idx)] <- basisNames[idx[!is.na(idx)]]
  order <- c("(Intercept)", basisNames[basisNames %in% names(coefficients)])
  return(coefficients[c(order, setdiff(names(coefficients), order))])
}

# Time-varying covariates ---------------------------------------------------------------------------
# With useTimeVaryingCovariates = TRUE (plan section 5), the initiation hazard models use the value L(k)
# of the time-varying covariates of the data (timeVaryingCovariates, see CloneCensorWeightData-class) on
# the first day of each interval k, and the natural-grace binary model at G their value on day G.

# Does a censoring model use the time-varying covariates? Only with useTimeVaryingCovariates = TRUE, and
# then the initiation hazard models (kind "hazard") and the binary model at G of an initiateWithin
# strategy under graceRegime = "naturalGrace", fit on the persons who reach day G untreated, so that L(G)
# is recorded before the decision it models. The other binary models (graceRegime = "binaryAtG", and that
# of postGraceModel = "binary") keep the baseline covariates: L in them would change the definition of the
# "binaryAtG" regime. `fitCensoringModelsArgs`: the settings or their list.
.usesTimeVaryingCovariates <- function(fitCensoringModelsArgs, kind, type, graceRegime) {
  if (!isTRUE(fitCensoringModelsArgs$useTimeVaryingCovariates)) {
    return(FALSE)
  }
  return(kind == "hazard" || (identical(type, "initiateWithin") && identical(graceRegime, "naturalGrace")))
}

# The time-varying covariates the censoring models may use (includeCovariateIds and excludeCovariateIds
# applied), sorted by covariateId: covariateId, covariateName, analysisId, transform, isBinary, `custom`
# (those of createTimeVaryingCovariate() and of the simulator, not FeatureExtraction's) and `unpenalized`
# (no prior, in the prior's excluded covariates, or custom without penalizeCustomTimeVaryingCovariates).
.timeVaryingCovariateRef <- function(cloneCensorWeightData, fitCensoringModelsArgs) {
  ref <- cloneCensorWeightData$timeVaryingCovariateRef |>
    select("covariateId", "covariateName", "analysisId", "transform", "isBinary", "source") |>
    collect()
  if (length(fitCensoringModelsArgs$includeCovariateIds) != 0) {
    ref <- ref[ref$covariateId %in% fitCensoringModelsArgs$includeCovariateIds, , drop = FALSE]
  }
  if (length(fitCensoringModelsArgs$excludeCovariateIds) != 0) {
    ref <- ref[!ref$covariateId %in% fitCensoringModelsArgs$excludeCovariateIds, , drop = FALSE]
  }
  ref <- ref[order(ref$covariateId), , drop = FALSE]
  prior <- fitCensoringModelsArgs$prior
  ref$custom <- ref$source != "featureExtraction"
  ref$unpenalized <- prior$priorType == "none" | ref$covariateId %in% prior$exclude |
    (ref$custom & !isTRUE(fitCensoringModelsArgs$penalizeCustomTimeVaryingCovariates))
  return(ref)
}

# Writes table `table` of `andromeda`: the time-varying covariates (of `ref`) of the persons `persons`
# (rowId, lastInterval) on intervals of `intervalLength` days counted from day 0, as rowId, covariateId,
# fromInterval, toInterval and covariateValue (not normalized). A row of the data for days s..e covers
# interval k when s <= k * intervalLength <= e (the value on the interval's first day), so fromInterval =
# ceil(s / intervalLength) and toInterval = floor(e / intervalLength), at most the person's lastInterval.
# Rows that end on the data's endDay keep their value up to lastInterval when their transform keeps it
# after endDay (everSinceIndex, lastValue, lastValueInRange); those of current and withinLast end there,
# as nothing after endDay was extracted (plan section 4.5). Rows that cover no interval are left out.
.mapTimeVaryingCovariates <- function(andromeda, table, persons, cloneCensorWeightData, ref, intervalLength) {
  endDay <- as.integer(attr(cloneCensorWeightData, "metaData")$timeVaryingCovariates$endDay)
  andromeda$tvPersons <- tibble(rowId = persons$rowId, lastInterval = as.integer(persons$lastInterval))
  andromeda$tvRef <- tibble(
    covariateId = as.numeric(ref$covariateId),
    carryForward = as.integer(ref$transform %in% c("everSinceIndex", "lastValue", "lastValueInRange"))
  )
  andromeda$tvSource <- cloneCensorWeightData$timeVaryingCovariates
  .andromedaExecute(andromeda, sprintf("
    CREATE TABLE %s AS
    SELECT rowId, covariateId, fromInterval, toInterval, covariateValue
    FROM (
      SELECT tvSource.rowId,
        tvSource.covariateId,
        CAST((tvSource.startDay + %d - 1) // %d AS INTEGER) AS fromInterval,
        CAST(LEAST(
          CASE WHEN tvRef.carryForward = 1 AND tvSource.endDay = %d THEN tvPersons.lastInterval ELSE tvSource.endDay // %d END,
          tvPersons.lastInterval
        ) AS INTEGER) AS toInterval,
        tvSource.covariateValue
      FROM tvSource
      INNER JOIN tvPersons
        ON tvSource.rowId = tvPersons.rowId
      INNER JOIN tvRef
        ON tvSource.covariateId = tvRef.covariateId
    )
    WHERE fromInterval <= toInterval;",
    table, as.integer(intervalLength), as.integer(intervalLength), endDay, as.integer(intervalLength)
  ))
  andromeda$tvSource <- NULL
  andromeda$tvRef <- NULL
  andromeda$tvPersons <- NULL
  invisible(NULL)
}

# .mapTimeVaryingCovariates() as a tibble (the reweight bootstrap's cache of the full risk set's values).
.mapTimeVaryingCovariatesToTibble <- function(persons, cloneCensorWeightData, ref, intervalLength) {
  andromeda <- Andromeda::andromeda()
  on.exit(close(andromeda))
  .mapTimeVaryingCovariates(andromeda, "tvMapped", persons, cloneCensorWeightData, ref, intervalLength)
  return(collect(andromeda$tvMapped))
}

# The values of the time-varying covariates of `ref` on day `day` of the persons `rowIds` (rowId,
# covariateId, covariateValue; non-zero values only).
# The rows that cover day `day` (or, for the transforms that keep their value after the data's endDay,
# end on endDay before it) are queried from the data, as .mapTimeVaryingCovariates() would map them with
# daily intervals and lastInterval = day, without copying the table.
.timeVaryingValuesOnDay <- function(cloneCensorWeightData, ref, rowIds, day) {
  if (length(rowIds) == 0 || nrow(ref) == 0) {
    return(tibble(rowId = integer(0), covariateId = numeric(0), covariateValue = numeric(0)))
  }
  endDay <- as.integer(attr(cloneCensorWeightData, "metaData")$timeVaryingCovariates$endDay)
  ids <- as.numeric(ref$covariateId)
  carryForward <- as.numeric(ref$covariateId[ref$transform %in% c("everSinceIndex", "lastValue", "lastValueInRange")])
  day <- as.integer(day)
  values <- cloneCensorWeightData$timeVaryingCovariates |>
    filter(.data$covariateId %in% !!ids, .data$startDay <= !!day, .data$endDay >= !!day | (.data$endDay == !!endDay & .data$covariateId %in% !!carryForward)) |>
    select("rowId", "covariateId", "covariateValue") |>
    collect()
  values <- values[values$rowId %in% rowIds, , drop = FALSE]
  return(tibble(rowId = values$rowId, covariateId = values$covariateId, covariateValue = values$covariateValue))
}

# The time-varying covariates of a hazard model's risk set (`riskSet`: rowId, lastInterval and, in the
# reweight bootstrap, frequency): table tvValues of `andromeda` (rowId, covariateId, fromInterval,
# toInterval, covariateValue), each covariate divided by its largest absolute value over the risk set, as
# FeatureExtraction normalizes the baseline covariates, and without the FeatureExtraction ones that fewer
# persons have than FeatureExtraction's minFraction (0.001) of the risk set (`tidy`; no redundancy is
# removed). With frequency weights a person counts `frequency` times. `mapped`: NULL, or the values
# mapped for a larger risk set (.mapTimeVaryingCovariatesToTibble(), the reweight bootstrap's cache), from
# which those of this risk set's persons are taken. Returns the IDs kept and the tidy signature of the
# covariates (as .getRiskSetCovariateData() gives the baseline's: present, maxValue, deleted).
.getRiskSetTimeVaryingCovariates <- function(andromeda, riskSet, cloneCensorWeightData, ref, intervalLength, mapped = NULL, tidy = TRUE) {
  if (is.null(mapped)) {
    .mapTimeVaryingCovariates(andromeda, "tvMapped", riskSet, cloneCensorWeightData, ref, intervalLength)
  } else {
    andromeda$tvMappedAll <- mapped
    andromeda$tvRiskSetPersons <- tibble(rowId = riskSet$rowId)
    .andromedaExecute(andromeda, "
      CREATE TABLE tvMapped AS
      SELECT tvMappedAll.*
      FROM tvMappedAll
      INNER JOIN tvRiskSetPersons
        ON tvMappedAll.rowId = tvRiskSetPersons.rowId;")
    andromeda$tvMappedAll <- NULL
    andromeda$tvRiskSetPersons <- NULL
  }
  andromeda$tvFrequency <- tibble(rowId = riskSet$rowId, frequency = .frequency(riskSet))
  stats <- .andromedaSql(andromeda, "
    SELECT personValues.covariateId,
      SUM(tvFrequency.frequency) AS persons,
      MAX(personValues.maxValue) AS maxValue
    FROM (
      SELECT rowId, covariateId, MAX(ABS(covariateValue)) AS maxValue
      FROM tvMapped
      GROUP BY rowId, covariateId
    ) personValues
    INNER JOIN tvFrequency
      ON personValues.rowId = tvFrequency.rowId
    GROUP BY personValues.covariateId
    ORDER BY personValues.covariateId;")
  andromeda$tvFrequency <- NULL
  deleted <- numeric(0)
  if (tidy) {
    minCount <- floor(0.001 * .count(riskSet))
    featureExtraction <- stats$covariateId %in% ref$covariateId[!ref$custom]
    deleted <- stats$covariateId[featureExtraction & stats$persons < minCount]
  }
  kept <- stats[!stats$covariateId %in% deleted & stats$maxValue > 0, , drop = FALSE]
  andromeda$tvScale <- tibble(covariateId = as.numeric(kept$covariateId), maxValue = as.numeric(kept$maxValue))
  .andromedaExecute(andromeda, "
    CREATE TABLE tvValues AS
    SELECT tvMapped.rowId,
      tvMapped.covariateId,
      tvMapped.fromInterval,
      tvMapped.toInterval,
      tvMapped.covariateValue / tvScale.maxValue AS covariateValue
    FROM tvMapped
    INNER JOIN tvScale
      ON tvMapped.covariateId = tvScale.covariateId;")
  andromeda$tvMapped <- NULL
  andromeda$tvScale <- NULL
  return(list(
    covariateIds = as.numeric(kept$covariateId),
    signature = list(present = as.numeric(stats$covariateId), maxValue = as.numeric(stats$maxValue), deleted = as.numeric(deleted))
  ))
}

# The fit budget of a pooled logistic hazard model with time-varying covariates (plan section 5.3): the
# values (one per Cyclops row for the intercept, plus the covariate values) the fit on `fitSet` holds
# without (`off`) and with (`on`) them, from the persons' rows of `grid` (one subject per person, or one
# per piece, for "plr"; the person-interval rows for "lr"), counted with frequency weights in DuckDB, and
# the budget: maxPieceInflation times the values per person without them, times maxCohortSizeForFitting
# (Inf without a budget). For "plr", the values with them are those the fit stores: with Cyclops parent
# rows (.useParentRows()) the baseline covariates once per person, otherwise on every piece. For "plr" it
# leaves table pieces (.createPooledPieces()) in `andromeda`, which the fit uses unless the caller removes
# it (another sample, or a structural zero).
.timeVaryingFitBudget <- function(andromeda, fitSet, grid, fitCensoringModelsArgs) {
  andromeda$budgetPersons <- tibble(rowId = fitSet$rowId, lastInterval = as.integer(fitSet$lastInterval), frequency = .frequency(fitSet))
  on.exit(andromeda$budgetPersons <- NULL)
  piecesPerPerson <- c(mean = NA_real_, maximum = NA_real_)
  if (fitCensoringModelsArgs$pooledLogisticEngine == "plr") {
    pieces <- .createPooledPieces(andromeda, fitSet, grid$fitIntervals, outcomes = FALSE)
    piecesPerPerson <- pieces$piecesPerPerson
    # The baseline covariates per person, counted once:
    .andromedaExecute(andromeda, "
      CREATE TABLE budgetBaseline AS
      SELECT rowId, COUNT(*) AS n
      FROM covariates
      WHERE rowId IN (SELECT rowId FROM budgetPersons)
      GROUP BY rowId;")
    on.exit(andromeda$budgetBaseline <- NULL, add = TRUE)
    sizes <- .andromedaSql(andromeda, "
      SELECT personSums.valuesOff,
        personSums.personRows,
        pieceSums.pieceRows,
        pieceSums.copiedBaseline,
        timeVaryingSums.valuesTimeVarying
      FROM (
        SELECT SUM(budgetPersons.frequency * (1 + COALESCE(budgetBaseline.n, 0))) AS valuesOff,
          SUM(budgetPersons.frequency) AS personRows
        FROM budgetPersons
        INNER JOIN (SELECT DISTINCT personRowId FROM pieces) withRows
          ON budgetPersons.rowId = withRows.personRowId
        LEFT JOIN budgetBaseline
          ON budgetPersons.rowId = budgetBaseline.rowId
      ) personSums
      CROSS JOIN (
        SELECT SUM(budgetPersons.frequency) AS pieceRows,
          SUM(budgetPersons.frequency * COALESCE(budgetBaseline.n, 0)) AS copiedBaseline
        FROM pieces
        INNER JOIN budgetPersons
          ON pieces.personRowId = budgetPersons.rowId
        LEFT JOIN budgetBaseline
          ON budgetPersons.rowId = budgetBaseline.rowId
      ) pieceSums
      CROSS JOIN (
        SELECT COALESCE(SUM(budgetPersons.frequency), 0) AS valuesTimeVarying
        FROM pieces
        INNER JOIN budgetPersons
          ON pieces.personRowId = budgetPersons.rowId
        INNER JOIN tvValues
          ON pieces.personRowId = tvValues.rowId
            AND pieces.entry BETWEEN tvValues.fromInterval AND tvValues.toInterval
      ) timeVaryingSums;")
    sizes$valuesOn <- if (.useParentRows(fitCensoringModelsArgs)) {
      # The baseline covariates once per person, a row per piece, the time-varying values per piece:
      sizes$valuesOff - sizes$personRows + sizes$pieceRows + sizes$valuesTimeVarying
    } else {
      sizes$pieceRows + sizes$copiedBaseline + sizes$valuesTimeVarying
    }
  } else {
    counts <- cumsum(tabulate(grid$fitIntervals + 1L, nbins = grid$nIntervals))
    andromeda$budgetIntervals <- tibble(k = c(-1L, seq_len(grid$nIntervals) - 1L), cum = c(0, counts))
    on.exit(andromeda$budgetIntervals <- NULL, add = TRUE)
    sizes <- .andromedaSql(andromeda, "
      SELECT
        (SELECT SUM(budgetPersons.frequency * budgetIntervals.cum * (1 + COALESCE(baseline.n, 0)))
          FROM budgetPersons
          INNER JOIN budgetIntervals
            ON budgetPersons.lastInterval = budgetIntervals.k
          LEFT JOIN (SELECT rowId, COUNT(*) AS n FROM covariates GROUP BY rowId) baseline
            ON budgetPersons.rowId = baseline.rowId) AS valuesOff,
        (SELECT COALESCE(SUM(budgetPersons.frequency * (lastRows.cum - firstRows.cum)), 0)
          FROM tvValues
          INNER JOIN budgetPersons
            ON tvValues.rowId = budgetPersons.rowId
          INNER JOIN budgetIntervals lastRows
            ON tvValues.toInterval = lastRows.k
          INNER JOIN budgetIntervals firstRows
            ON tvValues.fromInterval - 1 = firstRows.k) AS valuesTimeVarying;")
    sizes$valuesOn <- sizes$valuesOff + sizes$valuesTimeVarying
  }
  valuesOff <- as.numeric(sizes$valuesOff)
  valuesOn <- as.numeric(sizes$valuesOn)
  valuesOff[is.na(valuesOff)] <- 0
  valuesOn[is.na(valuesOn)] <- 0
  inflation <- fitCensoringModelsArgs$maxPieceInflation
  maxSize <- fitCensoringModelsArgs$maxCohortSizeForFitting
  nFit <- .count(fitSet)
  budget <- if (is.infinite(inflation) || maxSize == 0 || nFit == 0) Inf else inflation * valuesOff / nFit * maxSize
  return(list(valuesOff = valuesOff, valuesOn = valuesOn, budget = budget, piecesPerPerson = piecesPerPerson))
}

# Applies the fit budget (.timeVaryingFitBudget()) to the persons `fitSet` a hazard model would be fit on:
# returns them, or, when the fit would exceed its budget, a uniform sample of fewer persons drawn with
# `seed` (pieceInflationAction = "reduceSample", with a message) or stops ("stop"). Returns the fit set,
# the budget and the sizes of the sample before and after.
.applyTimeVaryingFitBudget <- function(andromeda, fitSet, grid, fitCensoringModelsArgs, seed, description) {
  budget <- .timeVaryingFitBudget(andromeda, fitSet, grid, fitCensoringModelsArgs)
  before <- .count(fitSet)
  if (budget$valuesOn > budget$budget) {
    if (fitCensoringModelsArgs$pieceInflationAction == "stop") {
      stop(sprintf(
        "With its time-varying covariates, the %s would hold %.4g values, more than its budget of %.4g: maxPieceInflation = %g times the %.4g values per person without them, at maxCohortSizeForFitting = %d persons. Use fewer time-varying covariates, lastValueInRange instead of lastValue, a concept restriction for the FeatureExtraction covariates, a longer intervalLength, or pieceInflationAction = \"reduceSample\"",
        description, budget$valuesOn, budget$budget, fitCensoringModelsArgs$maxPieceInflation, budget$valuesOff / before,
        as.integer(fitCensoringModelsArgs$maxCohortSizeForFitting)
      ), call. = FALSE)
    }
    size <- max(1, floor(before * budget$budget / budget$valuesOn))
    sampled <- suppressMessages(if (is.null(fitSet[["frequency"]])) {
      .sampleRiskSet(fitSet, size, seed, description)
    } else {
      .sampleWeightedRiskSet(fitSet, size, seed, description)
    })
    if (.count(sampled) < before) {
      message(sprintf(
        "Fitting the %s on a uniform sample of %d of its %d persons (maxPieceInflation): with its time-varying covariates the fit would hold %.4g values, more than its budget of %.4g (maxPieceInflation = %g times the values without them at maxCohortSizeForFitting persons)",
        description, as.integer(size), as.integer(before), budget$valuesOn, budget$budget, fitCensoringModelsArgs$maxPieceInflation
      ))
      fitSet <- sampled
    } else {
      message(sprintf(
        "Fitting the %s on all its %d persons although its time-varying covariates exceed the fit budget (maxPieceInflation): a sample of %d has no initiations",
        description, as.integer(before), as.integer(size)
      ))
    }
  }
  return(list(fitSet = fitSet, budget = budget, before = before, after = .count(fitSet)))
}

# The sums of the time-varying covariates (tvValues of `andromeda`) over the person-intervals of a hazard
# model's fit (the persons of `fitSet`, intervals `fitIntervals` up to their lastInterval), from their
# episodes, never expanded: per covariate, the person-intervals (`rows`) and initiations (`events`) with it
# non-zero, and sx, sxx and sxy (the sums of its value, squared value, and value at initiations); and the
# totals `n` and `sy`. Frequency-weighted. With `structural`, without the person-intervals of the runs of
# the structural zeros (tvStructuralRuns, .createStructuralRuns()), which leave the model with
# covariates, and their initiations.
.timeVaryingFitSums <- function(andromeda, fitSet, fitIntervals, nIntervals, structural = FALSE) {
  counts <- cumsum(tabulate(fitIntervals + 1L, nbins = nIntervals))
  frequency <- .frequency(fitSet)
  yFit <- fitSet$y == 1 & fitSet$lastInterval %in% fitIntervals
  structuralRows <- 0
  if (structural) {
    runs <- collect(andromeda$tvStructuralRuns)
    person <- match(runs$rowId, fitSet$rowId)
    runs <- runs[!is.na(person), , drop = FALSE]
    person <- person[!is.na(person)]
    cum <- c(0, counts)
    structuralRows <- sum(frequency[person] * (cum[runs$toInterval + 2L] - cum[runs$fromInterval + 1L]))
    inRun <- runs$fromInterval <= fitSet$lastInterval[person] & fitSet$lastInterval[person] <= runs$toInterval
    yFit[person[inRun]] <- FALSE
  }
  andromeda$sumIntervals <- tibble(k = c(-1L, seq_len(nIntervals) - 1L), cum = c(0, counts))
  andromeda$sumPersons <- tibble(rowId = fitSet$rowId, lastInterval = as.integer(fitSet$lastInterval), yFit = as.integer(yFit), frequency = frequency)
  sums <- .andromedaSql(andromeda, "
    SELECT tvValues.covariateId,
      SUM(sumPersons.frequency * (lastRows.cum - firstRows.cum)) AS rows,
      SUM(CASE WHEN sumPersons.yFit = 1 AND sumPersons.lastInterval BETWEEN tvValues.fromInterval AND tvValues.toInterval
        THEN sumPersons.frequency ELSE 0 END) AS events,
      SUM(sumPersons.frequency * tvValues.covariateValue * (lastRows.cum - firstRows.cum)) AS sx,
      SUM(sumPersons.frequency * tvValues.covariateValue * tvValues.covariateValue * (lastRows.cum - firstRows.cum)) AS sxx,
      SUM(CASE WHEN sumPersons.yFit = 1 AND sumPersons.lastInterval BETWEEN tvValues.fromInterval AND tvValues.toInterval
        THEN sumPersons.frequency * tvValues.covariateValue ELSE 0 END) AS sxy
    FROM tvValues
    INNER JOIN sumPersons
      ON tvValues.rowId = sumPersons.rowId
    INNER JOIN sumIntervals lastRows
      ON tvValues.toInterval = lastRows.k
    INNER JOIN sumIntervals firstRows
      ON tvValues.fromInterval - 1 = firstRows.k
    GROUP BY tvValues.covariateId
    ORDER BY tvValues.covariateId;")
  if (structural) {
    # The parts of the episodes in the runs of the structural zeros:
    inRuns <- .andromedaSql(andromeda, "
      SELECT tvValues.covariateId,
        SUM(sumPersons.frequency * (lastRows.cum - firstRows.cum)) AS rows,
        SUM(sumPersons.frequency * tvValues.covariateValue * (lastRows.cum - firstRows.cum)) AS sx,
        SUM(sumPersons.frequency * tvValues.covariateValue * tvValues.covariateValue * (lastRows.cum - firstRows.cum)) AS sxx
      FROM tvValues
      INNER JOIN tvStructuralRuns
        ON tvValues.rowId = tvStructuralRuns.rowId
          AND tvStructuralRuns.fromInterval <= tvValues.toInterval
          AND tvStructuralRuns.toInterval >= tvValues.fromInterval
      INNER JOIN sumPersons
        ON tvValues.rowId = sumPersons.rowId
      INNER JOIN sumIntervals lastRows
        ON LEAST(tvValues.toInterval, tvStructuralRuns.toInterval) = lastRows.k
      INNER JOIN sumIntervals firstRows
        ON GREATEST(tvValues.fromInterval, tvStructuralRuns.fromInterval) - 1 = firstRows.k
      GROUP BY tvValues.covariateId;")
    index <- match(sums$covariateId, inRuns$covariateId)
    for (column in c("rows", "sx", "sxx")) {
      sums[[column]] <- sums[[column]] - ifelse(is.na(index), 0, inRuns[[column]][index])
    }
  }
  andromeda$sumIntervals <- NULL
  andromeda$sumPersons <- NULL
  sums <- sums[sums$rows > 0, , drop = FALSE]
  return(list(sums = sums, n = sum(frequency * counts[fitSet$lastInterval + 1L]) - structuralRows, sy = sum(frequency * yFit)))
}

# The binary time-varying covariates `ids` (tvValues of `andromeda`) whose coefficient is infinite in a
# hazard model with one parameter per interval (the indicator time basis), from per-interval sums of
# their episodes, never expanded: quasi-complete separation within the intervals, which the checks of
# their levels over all intervals cannot show (for example a covariate that is zero for everyone in an
# interval with many initiations, and that nobody with it zero initiates in the other intervals). Over
# the intervals k of `fitIntervals`, with e0 and e1 the initiations with the covariate zero and non-zero,
# and n0 and n1 the non-initiations: the coefficient tends to +Inf when no interval has e0 > 0 and
# n1 > 0, to -Inf when none has e1 > 0 and n0 > 0, and is not identified when neither holds (the
# covariate takes one value within every interval, so the time basis holds it). Frequency-weighted; with
# `structural`, without the person-intervals of the structural zeros' runs (tvStructuralRuns) and their
# initiations. Returns covariateId and direction ("+Inf", "-Inf", "basis").
.timeVaryingIntervalSeparation <- function(andromeda, fitSet, fitIntervals, nIntervals, ids, structural = FALSE) {
  none <- tibble(covariateId = numeric(0), direction = character(0))
  if (length(ids) == 0 || length(fitIntervals) == 0 || nrow(fitSet) == 0) {
    return(none)
  }
  frequency <- .frequency(fitSet)
  yFit <- fitSet$y == 1 & fitSet$lastInterval %in% fitIntervals
  removedAtRisk <- numeric(nIntervals)
  if (structural) {
    runs <- collect(andromeda$tvStructuralRuns)
    person <- match(runs$rowId, fitSet$rowId)
    runs <- runs[!is.na(person), , drop = FALSE]
    person <- person[!is.na(person)]
    inRun <- runs$fromInterval <= fitSet$lastInterval[person] & fitSet$lastInterval[person] <= runs$toInterval
    yFit[person[inRun]] <- FALSE
    removedAtRisk <- .intervalSums(runs$fromInterval, pmin(runs$toInterval, fitSet$lastInterval[person]), frequency[person], nIntervals)
  }
  # Per interval: the person-intervals and initiations of the model
  atRisk <- rev(cumsum(rev(.tabulateFrequency(fitSet$lastInterval + 1L, frequency, nIntervals)))) - removedAtRisk
  initiations <- .tabulateFrequency(fitSet$lastInterval[yFit] + 1L, frequency[yFit], nIntervals)
  andromeda$separationIds <- tibble(covariateId = as.numeric(ids))
  andromeda$separationPersons <- tibble(rowId = fitSet$rowId, lastInterval = as.integer(fitSet$lastInterval), yFit = as.integer(yFit), frequency = frequency)
  on.exit({
    andromeda$separationIds <- NULL
    andromeda$separationPersons <- NULL
  })
  # The person-intervals with the covariate non-zero, as a difference array (+frequency at the first
  # interval of an episode, -frequency after its last), less the parts of the episodes in the runs of the
  # structural zeros:
  structuralParts <- if (structural) "
      UNION ALL
      SELECT tvValues.covariateId, GREATEST(tvValues.fromInterval, tvStructuralRuns.fromInterval) AS k, -separationPersons.frequency AS delta
      FROM tvValues
      INNER JOIN separationIds ON tvValues.covariateId = separationIds.covariateId
      INNER JOIN separationPersons ON tvValues.rowId = separationPersons.rowId
      INNER JOIN tvStructuralRuns
        ON tvValues.rowId = tvStructuralRuns.rowId
          AND tvStructuralRuns.fromInterval <= tvValues.toInterval
          AND tvStructuralRuns.toInterval >= tvValues.fromInterval
      UNION ALL
      SELECT tvValues.covariateId, LEAST(tvValues.toInterval, tvStructuralRuns.toInterval) + 1 AS k, separationPersons.frequency AS delta
      FROM tvValues
      INNER JOIN separationIds ON tvValues.covariateId = separationIds.covariateId
      INNER JOIN separationPersons ON tvValues.rowId = separationPersons.rowId
      INNER JOIN tvStructuralRuns
        ON tvValues.rowId = tvStructuralRuns.rowId
          AND tvStructuralRuns.fromInterval <= tvValues.toInterval
          AND tvStructuralRuns.toInterval >= tvValues.fromInterval" else ""
  deltas <- .andromedaSql(andromeda, sprintf("
    SELECT covariateId, k, SUM(delta) AS delta
    FROM (
      SELECT tvValues.covariateId, tvValues.fromInterval AS k, separationPersons.frequency AS delta
      FROM tvValues
      INNER JOIN separationIds ON tvValues.covariateId = separationIds.covariateId
      INNER JOIN separationPersons ON tvValues.rowId = separationPersons.rowId
      UNION ALL
      SELECT tvValues.covariateId, LEAST(tvValues.toInterval, separationPersons.lastInterval) + 1 AS k, -separationPersons.frequency AS delta
      FROM tvValues
      INNER JOIN separationIds ON tvValues.covariateId = separationIds.covariateId
      INNER JOIN separationPersons ON tvValues.rowId = separationPersons.rowId%s
    ) parts
    WHERE k < %d
    GROUP BY covariateId, k;", structuralParts, as.integer(nIntervals)))
  events <- .andromedaSql(andromeda, "
    SELECT tvValues.covariateId, separationPersons.lastInterval AS k, SUM(separationPersons.frequency) AS events
    FROM tvValues
    INNER JOIN separationIds ON tvValues.covariateId = separationIds.covariateId
    INNER JOIN separationPersons
      ON tvValues.rowId = separationPersons.rowId
        AND separationPersons.yFit = 1
        AND separationPersons.lastInterval BETWEEN tvValues.fromInterval AND tvValues.toInterval
    GROUP BY tvValues.covariateId, separationPersons.lastInterval;")
  inFit <- seq_len(nIntervals) %in% (fitIntervals + 1L)
  perInterval <- function(k, value) {
    if (length(k) == 0) {
      return(numeric(nIntervals))
    }
    return(.tabulateFrequency(as.integer(k) + 1L, as.numeric(value), nIntervals))
  }
  direction <- vapply(as.numeric(ids), function(id) {
    d <- deltas[deltas$covariateId == id, , drop = FALSE]
    rows1 <- cumsum(perInterval(d$k, d$delta))
    e <- events[events$covariateId == id, , drop = FALSE]
    events1 <- perInterval(e$k, e$events)
    events0 <- initiations - events1
    nonEvents1 <- rows1 - events1
    nonEvents0 <- (atRisk - rows1) - events0
    plus <- !any(inFit & events0 > 0 & nonEvents1 > 0)
    minus <- !any(inFit & events1 > 0 & nonEvents0 > 0)
    if (plus && minus) "basis" else if (plus) "+Inf" else if (minus) "-Inf" else NA_character_
  }, character(1))
  return(tibble(covariateId = as.numeric(ids), direction = direction)[!is.na(direction), , drop = FALSE])
}

# The checks of a hazard model's time-varying covariates on its fit (plan section 5.1), from
# .timeVaryingFitSums(). Per covariate and level (non-zero, zero) the person-intervals and initiations
# (`levels`). For a covariate that is not penalized (`ref$unpenalized`): a non-zero level without
# initiations is a structural zero (a contraindication), whose person-intervals leave the fit with a
# hazard of 0, as an interval without initiations; a level without non-initiations (an indication, a
# positivity violation for the strategies that do not initiate), or a zero level without initiations
# (whose hazard of 0 the model cannot hold: it stores the non-zero values only), stops with stopOnError,
# or else leaves the covariate out. And the high-correlation check (errorOnHighCorrelation) of every
# covariate with initiation over the person-intervals, which catches a covariate recorded with the start
# (lag 0): an error message (stopOnError = FALSE) or NULL; with `correlation = FALSE` it is not made.
# `artifacts` (.timeVaryingSeparationArtifacts()): NULL, or the separations of a sample that the whole risk
# set does not show, which are problems too. `intervalSeparation` (.timeVaryingIntervalSeparation()):
# NULL, or the covariates separated within the intervals of the indicator time basis, problems too when
# their levels pass the checks above. Returns the levels, the IDs with a structural zero
# (`structuralIds`), those left out (`droppedIds`) and the error.
.checkTimeVaryingSeparation <- function(fitSums, ref, fitCensoringModelsArgs, description, artifacts = NULL, correlation = TRUE, intervalSeparation = NULL) {
  sums <- fitSums$sums
  n <- fitSums$n
  sy <- fitSums$sy
  levels <- tibble(
    covariateId = rep(as.numeric(sums$covariateId), each = 2),
    level = rep(c("nonZero", "zero"), nrow(sums)),
    personIntervals = as.vector(rbind(sums$rows, n - sums$rows)),
    initiations = as.vector(rbind(sums$events, sy - sums$events))
  )
  result <- list(levels = levels, structuralIds = numeric(0), droppedIds = numeric(0), error = NULL)
  if (nrow(sums) == 0 || sy == 0) {
    return(result)
  }
  unpenalized <- sums$covariateId %in% ref$covariateId[ref$unpenalized] & !sums$covariateId %in% artifacts$covariateId
  zeroRows <- n - sums$rows
  zeroEvents <- sy - sums$events
  indication <- unpenalized & ((sums$events == sums$rows) | (zeroRows > 0 & zeroEvents == zeroRows))
  zeroWithout <- unpenalized & !indication & zeroRows > 0 & zeroEvents == 0
  structural <- unpenalized & !indication & !zeroWithout & sums$events == 0
  withinIntervals <- unpenalized & !indication & !zeroWithout & !structural & sums$covariateId %in% intervalSeparation$covariateId
  name <- function(ids) .timeVaryingCovariateNames(ids, ref)
  problems <- character(0)
  for (i in which(indication | zeroWithout)) {
    if (zeroWithout[i]) {
      problems <- c(problems, sprintf(
        "nobody initiates with time-varying covariate %s zero (%.0f person-intervals): every initiation has it non-zero",
        name(sums$covariateId[i]), zeroRows[i]
      ))
    } else {
      nonZero <- sums$events[i] == sums$rows[i]
      problems <- c(problems, sprintf(
        "everyone at risk initiates with time-varying covariate %s %s (%.0f of %.0f person-intervals), a positivity violation for the strategies that do not initiate",
        name(sums$covariateId[i]), if (nonZero) "non-zero" else "zero",
        if (nonZero) sums$events[i] else zeroEvents[i], if (nonZero) sums$rows[i] else zeroRows[i]
      ))
    }
  }
  for (i in which(withinIntervals)) {
    direction <- intervalSeparation$direction[match(sums$covariateId[i], intervalSeparation$covariateId)]
    problems <- c(problems, sprintf(
      "with one parameter per interval (the indicator time basis), %s",
      switch(direction,
        "+Inf" = sprintf("in every interval either nobody with time-varying covariate %s zero initiates or everyone at risk with it non-zero does, so its coefficient would be infinite", name(sums$covariateId[i])),
        "-Inf" = sprintf("in every interval either nobody with time-varying covariate %s non-zero initiates or everyone at risk with it zero does, so its coefficient would be minus infinite", name(sums$covariateId[i])),
        sprintf("time-varying covariate %s takes one value within every interval of the fit, so the time basis holds it and its coefficient is not identified", name(sums$covariateId[i]))
      )
    ))
  }
  problems <- c(problems, artifacts$problem)
  if (length(problems) > 0) {
    text <- sprintf(
      "The %s cannot be fit: %s. Leave these covariates out (excludeCovariateIds), or penalize them (penalizeCustomTimeVaryingCovariates = TRUE)%s",
      description, paste(problems, collapse = "; "),
      if (length(artifacts$problem) > 0) ", or fit the model on the whole risk set (maxCohortSizeForFitting = 0)" else ""
    )
    if (fitCensoringModelsArgs$stopOnError) {
      stop(text, call. = FALSE)
    }
    message(text, ". Leaving them out (stopOnError = FALSE)")
    result$droppedIds <- as.numeric(c(sums$covariateId[indication | zeroWithout | withinIntervals], artifacts$covariateId))
  }
  if (any(structural)) {
    message(sprintf(
      "The %s: nobody initiates with time-varying covariate %s non-zero (%s person-intervals), so their hazard of initiation is 0 and they leave the fit",
      description, paste(name(sums$covariateId[structural]), collapse = ", "), paste(sprintf("%.0f", sums$rows[structural]), collapse = ", ")
    ))
    result$structuralIds <- as.numeric(sums$covariateId[structural])
  }
  if (correlation && fitCensoringModelsArgs$errorOnHighCorrelation && sy < n) {
    checked <- !sums$covariateId %in% result$droppedIds
    correlation <- (n * sums$sxy - sums$sx * sy) / sqrt((n * sums$sxx - sums$sx^2) * (n * sy - sy^2))
    suspect <- checked & is.finite(correlation) & abs(correlation) >= 0.5
    if (any(suspect)) {
      message("High correlation between time-varying covariate(s) and initiation detected: ", paste(sums$covariateId[suspect], collapse = ", "))
      error <- "High correlation between time-varying covariate(s) and initiation detected. Perhaps a covariate is recorded with the treatment's start (lagDays = 0), or encodes the treatment?"
      if (fitCensoringModelsArgs$stopOnError) {
        stop(error, call. = FALSE)
      }
      result$error <- error
    }
  }
  return(result)
}

# "ID (name)" of time-varying covariates of `ref`, for messages.
.timeVaryingCovariateNames <- function(ids, ref) {
  names <- ref$covariateName[match(ids, ref$covariateId)]
  return(sprintf("%.0f%s", ids, ifelse(is.na(names), "", sprintf(" (%s)", names))))
}

# The separations of .checkTimeVaryingSeparation() on a sample (`fitSums`) that the whole risk set does
# not show, so that they are artifacts of the sample: a level in which everyone of the sample initiates
# while persons of the whole risk set do not, or a zero level without initiations in the sample while
# the whole risk set has some (`wholeSums`, .timeVaryingFitSums() of the whole risk set on the same fit
# intervals); and a structural zero, whose hazard of 0 would also hold for the persons outside the sample,
# while persons of the whole risk set initiate with it non-zero (`wholeAtRisk`, on every interval in which
# the structural zero holds). `wholeSums` and `wholeAtRisk` are evaluated (lazily) only when the sample
# has a separation. Returns covariateId and the `problem`.
.timeVaryingSeparationArtifacts <- function(fitSums, wholeSums, wholeAtRisk, ref) {
  sums <- fitSums$sums
  none <- tibble(covariateId = numeric(0), problem = character(0))
  if (nrow(sums) == 0 || fitSums$sy == 0) {
    return(none)
  }
  unpenalized <- sums$covariateId %in% ref$covariateId[ref$unpenalized]
  zeroRows <- fitSums$n - sums$rows
  zeroEvents <- fitSums$sy - sums$events
  nonZeroIndication <- sums$events == sums$rows
  zeroIndication <- zeroRows > 0 & zeroEvents == zeroRows
  zeroWithout <- !nonZeroIndication & !zeroIndication & zeroRows > 0 & zeroEvents == 0
  structural <- !nonZeroIndication & !zeroIndication & !zeroWithout & sums$events == 0
  if (!any(unpenalized & (nonZeroIndication | zeroIndication | zeroWithout | structural))) {
    return(none)
  }
  whole <- function(wholeSums, column) {
    value <- wholeSums$sums[[column]][match(sums$covariateId, wholeSums$sums$covariateId)]
    return(ifelse(is.na(value), 0, value))
  }
  wholeRows <- whole(wholeSums, "rows")
  wholeEvents <- whole(wholeSums, "events")
  nonInitiating <- wholeRows - wholeEvents
  zeroNonInitiating <- (wholeSums$n - wholeRows) - (wholeSums$sy - wholeEvents)
  zeroInitiations <- wholeSums$sy - wholeEvents
  structuralInitiations <- whole(wholeAtRisk, "events")
  name <- .timeVaryingCovariateNames(sums$covariateId, ref)
  problem <- ifelse(
    nonZeroIndication & nonInitiating > 0,
    sprintf("everyone at risk in the fit sample initiates with time-varying covariate %s non-zero, but %.0f person-intervals of the whole risk set with it do not", name, nonInitiating),
    ifelse(
      zeroIndication & zeroNonInitiating > 0,
      sprintf("everyone at risk in the fit sample initiates with time-varying covariate %s zero, but %.0f person-intervals of the whole risk set with it zero do not", name, zeroNonInitiating),
      ifelse(
        zeroWithout & zeroInitiations > 0,
        sprintf("nobody in the fit sample initiates with time-varying covariate %s zero, but %.0f initiations of the whole risk set have it zero", name, zeroInitiations),
        ifelse(
          structural & structuralInitiations > 0,
          sprintf("nobody in the fit sample initiates with time-varying covariate %s non-zero, but %.0f initiations of the whole risk set have it non-zero, where the hazard of initiation would be 0", name, structuralInitiations),
          NA_character_
        )
      )
    )
  )
  artifact <- unpenalized & !is.na(problem)
  return(tibble(covariateId = as.numeric(sums$covariateId[artifact]), problem = problem[artifact]))
}

# The checks of a hazard model's time-varying covariates on the persons `fitSet` it is fit on and its
# `grid` (.checkTimeVaryingSeparation()), repeated on the person-intervals that remain after each
# structural zero leaves the fit (tvStructuralRuns of `andromeda`, .createStructuralRuns()), since another
# covariate can be separated only among them. When `fitSet` is a sample of the risk set `riskSet`, a
# separation that the whole risk set does not show (.timeVaryingSeparationArtifacts()) is an artifact of
# the sample: with `canRefit`, when the fit on the whole risk set stays within its budget
# (.timeVaryingFitBudget()), the checks return `refit` (the whole risk set's grid and budget) at once, with
# a message, for the caller to fit on the whole risk set; otherwise it is a problem (a stop, or the
# covariate is left out). Returns the `levels` of the first check and the covariates with person-intervals
# in it (`withRows`), `structuralIds`, `droppedIds`, the `error`, and the `grid` of the model with
# covariates with the person-intervals the structural zeros take out of it (`removed`, indicator basis).
.checkTimeVaryingFit <- function(andromeda, riskSet, fitSet, grid, horizon, ref, fitCensoringModelsArgs, description, canRefit) {
  nIntervals <- grid$nIntervals
  # The intervals in which everyone initiates: the persons of a structural zero who are at risk in them
  # initiated too, so the structural zero holds outside them only.
  fullIntervals <- grid$fullIntervals
  sampled <- .count(fitSet) < .count(riskSet)
  result <- list(levels = NULL, structuralIds = numeric(0), droppedIds = numeric(0), error = NULL, grid = grid, removed = NULL)
  repeat {
    structural <- length(result$structuralIds) > 0
    checked <- function(sums) {
      sums$sums <- sums$sums[!sums$sums$covariateId %in% c(result$structuralIds, result$droppedIds), , drop = FALSE]
      return(sums)
    }
    fitSums <- checked(.timeVaryingFitSums(andromeda, fitSet, result$grid$fitIntervals, nIntervals, structural))
    # With the indicator basis, the binary covariates without a penalty separated within its intervals:
    intervalSeparation <- NULL
    if (fitCensoringModelsArgs$timeBasis$type == "indicator") {
      binaryIds <- ref$covariateId[ref$unpenalized & ref$isBinary == "Y"]
      intervalSeparation <- .timeVaryingIntervalSeparation(andromeda, fitSet, result$grid$fitIntervals, nIntervals, intersect(fitSums$sums$covariateId, binaryIds), structural)
    }
    artifacts <- NULL
    if (sampled) {
      artifacts <- .timeVaryingSeparationArtifacts(
        fitSums,
        checked(.timeVaryingFitSums(andromeda, riskSet, result$grid$fitIntervals, nIntervals, structural)),
        checked(.timeVaryingFitSums(andromeda, riskSet, setdiff(grid$k, fullIntervals), nIntervals, structural)),
        ref
      )
      if (length(intervalSeparation$covariateId) > 0) {
        # A separation within the intervals that the whole risk set does not show is an artifact of the sample:
        whole <- .timeVaryingIntervalSeparation(andromeda, riskSet, result$grid$fitIntervals, nIntervals, intervalSeparation$covariateId, structural)
        sampleOnly <- setdiff(intervalSeparation$covariateId, c(whole$covariateId, artifacts$covariateId))
        artifacts <- dplyr::bind_rows(artifacts, tibble(
          covariateId = as.numeric(sampleOnly),
          problem = sprintf(
            "the fit sample separates time-varying covariate %s within the intervals of the indicator time basis, but the whole risk set does not",
            .timeVaryingCovariateNames(sampleOnly, ref)
          )
        ))
        intervalSeparation <- intervalSeparation[intervalSeparation$covariateId %in% whole$covariateId, , drop = FALSE]
      }
      if (nrow(artifacts) > 0 && canRefit) {
        wholeGrid <- .logisticHazardGrid(riskSet, horizon, fitCensoringModelsArgs)
        if ("pieces" %in% names(andromeda)) {
          andromeda$pieces <- NULL
        }
        wholeBudget <- .timeVaryingFitBudget(andromeda, riskSet, wholeGrid, fitCensoringModelsArgs)
        if (wholeBudget$valuesOn <= wholeBudget$budget) {
          message(sprintf(
            "Fitting the %s on all its %d persons instead of a sample of %d: %s",
            description, as.integer(.count(riskSet)), as.integer(.count(fitSet)), paste(artifacts$problem, collapse = "; ")
          ))
          if ("tvStructuralRuns" %in% names(andromeda)) {
            andromeda$tvStructuralRuns <- NULL
          }
          return(list(refit = list(grid = wholeGrid, budget = wholeBudget)))
        }
        # (The pieces of the whole risk set are not those of the fit.)
        if ("pieces" %in% names(andromeda)) {
          andromeda$pieces <- NULL
        }
      }
    }
    checks <- .checkTimeVaryingSeparation(fitSums, ref, fitCensoringModelsArgs, description, artifacts, correlation = is.null(result$error), intervalSeparation = intervalSeparation)
    if (is.null(result$levels)) {
      result$levels <- checks$levels
      result$withRows <- fitSums$sums$covariateId
    }
    result$droppedIds <- c(result$droppedIds, checks$droppedIds)
    if (is.null(result$error)) {
      result$error <- checks$error
    }
    if (length(checks$structuralIds) == 0) {
      return(result)
    }
    result$structuralIds <- c(result$structuralIds, checks$structuralIds)
    # The pieces of the budget hold the person-intervals of the structural zero:
    if ("pieces" %in% names(andromeda)) {
      andromeda$pieces <- NULL
    }
    .createStructuralRuns(andromeda, result$structuralIds, fullIntervals, nIntervals)
    if (fitCensoringModelsArgs$timeBasis$type == "indicator") {
      result$removed <- .structuralAtRisk(andromeda, fitSet, nIntervals)
      result$grid <- .logisticHazardGrid(fitSet, horizon, fitCensoringModelsArgs, result$removed)
    }
  }
}

# The union of the episodes of the covariates with a structural zero (`structuralIds`) per person, without
# the intervals `fullIntervals` (of 0..nIntervals - 1) in which everyone initiates: table tvStructuralRuns
# (rowId, fromInterval, toInterval) of `andromeda`, from tvValues.
.createStructuralRuns <- function(andromeda, structuralIds, fullIntervals, nIntervals) {
  if ("tvStructuralRuns" %in% names(andromeda)) {
    andromeda$tvStructuralRuns <- NULL
  }
  andromeda$tvStructuralIds <- tibble(covariateId = as.numeric(structuralIds))
  # The intervals without fullIntervals, as ranges:
  allowed <- setdiff(seq_len(nIntervals) - 1L, fullIntervals)
  starts <- which(c(TRUE, diff(allowed) != 1L))
  andromeda$tvAllowed <- tibble(fromInterval = as.integer(allowed[starts]), toInterval = as.integer(allowed[c(starts[-1] - 1L, length(allowed))]))
  .andromedaExecute(andromeda, "
    CREATE TABLE tvStructuralRuns AS
    SELECT rowId, MIN(fromInterval) AS fromInterval, MAX(toInterval) AS toInterval
    FROM (
      SELECT rowId, fromInterval, toInterval,
        SUM(newRun) OVER (PARTITION BY rowId ORDER BY fromInterval, toInterval ROWS UNBOUNDED PRECEDING) AS run
      FROM (
        SELECT rowId, fromInterval, toInterval,
          CASE WHEN fromInterval <= MAX(toInterval) OVER (
            PARTITION BY rowId ORDER BY fromInterval, toInterval
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
          ) + 1 THEN 0 ELSE 1 END AS newRun
        FROM (
          SELECT tvValues.rowId,
            GREATEST(tvValues.fromInterval, tvAllowed.fromInterval) AS fromInterval,
            LEAST(tvValues.toInterval, tvAllowed.toInterval) AS toInterval
          FROM tvValues
          INNER JOIN tvStructuralIds
            ON tvValues.covariateId = tvStructuralIds.covariateId
          INNER JOIN tvAllowed
            ON tvAllowed.fromInterval <= tvValues.toInterval
              AND tvAllowed.toInterval >= tvValues.fromInterval
        )
      )
    )
    GROUP BY rowId, run;")
  andromeda$tvStructuralIds <- NULL
  andromeda$tvAllowed <- NULL
  invisible(NULL)
}

# Per interval (0..nIntervals - 1), the person-intervals (`atRisk`) and initiations of the persons of
# `persons` (rowId, lastInterval, y, and frequency) that a structural zero (tvStructuralRuns of
# `andromeda`) takes out of the hazard model with covariates. Frequency-weighted.
.structuralAtRisk <- function(andromeda, persons, nIntervals) {
  runs <- collect(andromeda$tvStructuralRuns)
  person <- match(runs$rowId, persons$rowId)
  runs <- runs[!is.na(person), , drop = FALSE]
  person <- person[!is.na(person)]
  frequency <- .frequency(persons)[person]
  initiated <- persons$y[person] == 1 & persons$lastInterval[person] <= runs$toInterval
  return(list(
    atRisk = .intervalSums(runs$fromInterval, runs$toInterval, frequency, nIntervals),
    initiations = .tabulateFrequency(persons$lastInterval[person][initiated] + 1L, frequency[initiated], nIntervals)
  ))
}

# Per interval k (0..nIntervals - 1), the sum of `weight` over the episodes from..to that cover k (a
# difference array).
.intervalSums <- function(from, to, weight, nIntervals) {
  if (length(from) == 0) {
    return(numeric(nIntervals))
  }
  delta <- .tabulateFrequency(from + 1L, weight, nIntervals + 1L) - .tabulateFrequency(to + 2L, weight, nIntervals + 1L)
  return(cumsum(delta)[seq_len(nIntervals)])
}

# The rows of the "plr" engine with time-varying covariates (plan section 5.3): each person of `fitSet`
# with rows (the intervals of `fitIntervals` up to their lastInterval) is split into pieces on which the
# time-varying covariates (tvValues of `andromeda`) are constant, cut at each fromInterval and
# toInterval + 1. A piece is a Cyclops subject with the person's subjectId (so that cross-validation keeps
# the pieces of a person in one fold), numbered in the order of person rowId and first interval: implicit
# rows (entry, exit) when the fit intervals are consecutive, explicit rows (one per fit interval)
# otherwise; y = 1 in the person's interval of initiation only. With `structural`, the pieces on which a
# covariate with a structural zero is non-zero (tvStructuralRuns) are left out. Writes table pieces
# (pieceId, personRowId, entry, exit) of `andromeda`, unless it has one of the same persons and intervals
# (.timeVaryingFitBudget()), and, with `outcomes`, returns the Cyclops outcomes (intervals k + 1; with
# `parentIds`, also the person's rowId as parentId, for Cyclops parent rows), the persons with pieces
# (rowId, lastInterval), the number of person-interval rows, the pieces per person (mean, maximum) and the
# persons of the pieces (pieceId, personRowId).
.createPooledPieces <- function(andromeda, fitSet, fitIntervals, structural = FALSE, outcomes = TRUE, parentIds = FALSE) {
  consecutive <- length(fitIntervals) > 0 && all(diff(fitIntervals) == 1L)
  first <- if (length(fitIntervals) > 0) fitIntervals[1] else 0L
  last <- if (length(fitIntervals) > 0) fitIntervals[length(fitIntervals)] else -1L
  andromeda$pieceIntervals <- tibble(k = as.integer(fitIntervals))
  if (!"pieces" %in% names(andromeda)) {
    .createPieceTable(andromeda, fitSet, fitIntervals, structural)
  }
  counts <- .andromedaSql(andromeda, "SELECT personRowId, COUNT(*) AS n FROM pieces GROUP BY personRowId;")
  piecesPerPerson <- c(mean = if (nrow(counts) == 0) NA_real_ else mean(counts$n), maximum = if (nrow(counts) == 0) NA_real_ else max(counts$n))
  if (!outcomes) {
    andromeda$pieceIntervals <- NULL
    return(list(piecesPerPerson = piecesPerPerson))
  }
  pieces <- .andromedaSql(andromeda, "SELECT pieceId, personRowId, entry, exit FROM pieces ORDER BY pieceId;")
  person <- match(pieces$personRowId, fitSet$rowId)
  if (consecutive) {
    yLast <- fitSet$y[person] == 1 & fitSet$lastInterval[person] <= last
    outcomeRows <- tibble(
      rowId = pieces$pieceId,
      subjectId = fitSet$subjectId[person],
      entry = as.integer(pieces$entry) + 1L,
      exit = as.integer(pieces$exit) + 1L,
      y = as.numeric(yLast & pieces$exit == pmin(fitSet$lastInterval[person], last)),
      parentId = if (parentIds) pieces$personRowId
    )
    nRows <- sum(outcomeRows$exit - outcomeRows$entry + 1)
  } else {
    rows <- .andromedaSql(andromeda, "
      SELECT pieces.pieceId, pieces.personRowId, pieceIntervals.k
      FROM pieces
      INNER JOIN pieceIntervals
        ON pieceIntervals.k BETWEEN pieces.entry AND pieces.exit
      ORDER BY pieces.pieceId, pieceIntervals.k;")
    rowPerson <- match(rows$personRowId, fitSet$rowId)
    outcomeRows <- tibble(
      rowId = rows$pieceId,
      subjectId = fitSet$subjectId[rowPerson],
      interval = as.integer(rows$k) + 1L,
      y = as.numeric(fitSet$y[rowPerson] == 1 & rows$k == fitSet$lastInterval[rowPerson]),
      parentId = if (parentIds) rows$personRowId
    )
    nRows <- nrow(outcomeRows)
  }
  andromeda$pieceIntervals <- NULL
  withPieces <- fitSet[fitSet$rowId %in% pieces$personRowId, , drop = FALSE]
  return(list(
    outcomes = outcomeRows,
    persons = withPieces[, c("rowId", "lastInterval")],
    nRows = nRows,
    piecesPerPerson = piecesPerPerson,
    piecePersons = tibble(pieceId = pieces$pieceId, personRowId = pieces$personRowId)
  ))
}

# Table pieces of .createPooledPieces() (pieceIntervals of `andromeda` holds the fit intervals).
.createPieceTable <- function(andromeda, fitSet, fitIntervals, structural) {
  consecutive <- length(fitIntervals) > 0 && all(diff(fitIntervals) == 1L)
  first <- if (length(fitIntervals) > 0) fitIntervals[1] else 0L
  last <- if (length(fitIntervals) > 0) fitIntervals[length(fitIntervals)] else -1L
  persons <- fitSet[fitSet$lastInterval >= first & length(fitIntervals) > 0, , drop = FALSE]
  andromeda$piecePersons <- tibble(
    rowId = persons$rowId,
    first = as.integer(first),
    lastK = as.integer(pmin(persons$lastInterval, last))
  )
  .andromedaExecute(andromeda, sprintf("
    CREATE TABLE pieces AS
    SELECT CAST(ROW_NUMBER() OVER (ORDER BY personRowId, entry) AS DOUBLE) AS pieceId,
      personRowId,
      entry,
      exit
    FROM (
      SELECT cuts.rowId AS personRowId,
        cuts.k AS entry,
        COALESCE(LEAD(cuts.k) OVER (PARTITION BY cuts.rowId ORDER BY cuts.k) - 1, piecePersons.lastK) AS exit
      FROM (
        SELECT rowId, first AS k FROM piecePersons
        UNION
        SELECT tvValues.rowId, tvValues.fromInterval AS k
        FROM tvValues
        INNER JOIN piecePersons
          ON tvValues.rowId = piecePersons.rowId
        WHERE tvValues.fromInterval > piecePersons.first AND tvValues.fromInterval <= piecePersons.lastK
        UNION
        SELECT tvValues.rowId, tvValues.toInterval + 1 AS k
        FROM tvValues
        INNER JOIN piecePersons
          ON tvValues.rowId = piecePersons.rowId
        WHERE tvValues.toInterval + 1 > piecePersons.first AND tvValues.toInterval + 1 <= piecePersons.lastK
      ) cuts
      INNER JOIN piecePersons
        ON cuts.rowId = piecePersons.rowId
    ) allPieces
    WHERE %s %s;",
    if (structural) "NOT EXISTS (SELECT 1 FROM tvStructuralRuns WHERE tvStructuralRuns.rowId = allPieces.personRowId AND allPieces.entry BETWEEN tvStructuralRuns.fromInterval AND tvStructuralRuns.toInterval)" else "TRUE",
    # Explicit rows: pieces without a fit interval have no rows.
    if (consecutive) "" else "AND EXISTS (SELECT 1 FROM pieceIntervals WHERE pieceIntervals.k BETWEEN allPieces.entry AND allPieces.exit)"
  ))
  andromeda$piecePersons <- NULL
  invisible(NULL)
}

# The covariates of the pieces (table pieces, .createPooledPieces()) of `andromeda`: table
# pieceCovariates (rowId = pieceId, covariateId, covariateValue), the person's baseline covariates (unless
# `baseline` is FALSE: Cyclops parent rows hold them once per person) and the time-varying ones in effect on
# the piece.
.createPieceCovariates <- function(andromeda, baseline = TRUE) {
  .andromedaExecute(andromeda, paste0("
    CREATE TABLE pieceCovariates AS", if (baseline) "
    SELECT pieces.pieceId AS rowId,
      covariates.covariateId,
      covariates.covariateValue
    FROM pieces
    INNER JOIN covariates
      ON pieces.personRowId = covariates.rowId
    UNION ALL", "
    SELECT pieces.pieceId AS rowId,
      tvValues.covariateId,
      tvValues.covariateValue
    FROM pieces
    INNER JOIN tvValues
      ON pieces.personRowId = tvValues.rowId
        AND pieces.entry BETWEEN tvValues.fromInterval AND tvValues.toInterval;"))
  invisible(NULL)
}

# The time-varying part of the linear predictor of a hazard model (plan section 5.7) for every person of
# its risk set (tvValues of `andromeda`): rowId, fromInterval, toInterval and value, on the segments of each
# person's intervals (up to lastInterval) between the changes of the covariates with a non-zero
# coefficient (`coefficients`, named by covariateId), non-zero values only. With covariates with a
# structural zero (`structuralIds`), their runs (tvStructuralRuns, .createStructuralRuns(): where one of
# them is non-zero, outside the intervals in which everyone initiates) give -Inf (a hazard of 0).
.timeVaryingPredictions <- function(andromeda, coefficients, structuralIds) {
  coefficients <- coefficients[coefficients != 0]
  if (length(coefficients) == 0 && length(structuralIds) == 0) {
    return(tibble(rowId = integer(0), fromInterval = integer(0), toInterval = integer(0), value = numeric(0)))
  }
  andromeda$tvCoefficients <- tibble(covariateId = as.numeric(names(coefficients)), beta = as.vector(coefficients))
  .andromedaExecute(andromeda, paste0("
    CREATE TABLE tvContributions AS
    SELECT tvValues.rowId,
      tvValues.fromInterval,
      tvValues.toInterval,
      tvCoefficients.beta * tvValues.covariateValue AS value
    FROM tvValues
    INNER JOIN tvCoefficients
      ON tvValues.covariateId = tvCoefficients.covariateId",
    if (length(structuralIds) > 0) "
    UNION ALL
    SELECT rowId, fromInterval, toInterval, CAST('-inf' AS DOUBLE) AS value
    FROM tvStructuralRuns",
    ";"
  ))
  # A sweep over each person's starts and ends (k = fromInterval and toInterval + 1): the segments run
  # between consecutive ones, and their value is the running sum of the changes, O(contributions) instead
  # of joining every segment to the contributions that cover it. The running counts of the structural runs
  # (-Inf) and of the non-zero finite contributions give -Inf, and 0 exactly where none is left:
  predictions <- .andromedaSql(andromeda, "
    SELECT rowId,
      fromInterval,
      toInterval,
      CASE WHEN structural > 0 THEN CAST('-inf' AS DOUBLE) ELSE total END AS value
    FROM (
      SELECT rowId,
        k AS fromInterval,
        LEAD(k) OVER (PARTITION BY rowId ORDER BY k) - 1 AS toInterval,
        SUM(change) OVER (PARTITION BY rowId ORDER BY k ROWS UNBOUNDED PRECEDING) AS total,
        SUM(activeChange) OVER (PARTITION BY rowId ORDER BY k ROWS UNBOUNDED PRECEDING) AS active,
        SUM(structuralChange) OVER (PARTITION BY rowId ORDER BY k ROWS UNBOUNDED PRECEDING) AS structural
      FROM (
        SELECT rowId,
          k,
          SUM(change) AS change,
          CAST(SUM(activeChange) AS INTEGER) AS activeChange,
          CAST(SUM(structuralChange) AS INTEGER) AS structuralChange
        FROM (
          SELECT rowId,
            fromInterval AS k,
            CASE WHEN isinf(value) THEN 0 ELSE value END AS change,
            CASE WHEN value <> 0 AND NOT isinf(value) THEN 1 ELSE 0 END AS activeChange,
            CASE WHEN isinf(value) THEN 1 ELSE 0 END AS structuralChange
          FROM tvContributions
          UNION ALL
          SELECT rowId,
            toInterval + 1 AS k,
            CASE WHEN isinf(value) THEN 0 ELSE -value END AS change,
            CASE WHEN value <> 0 AND NOT isinf(value) THEN -1 ELSE 0 END AS activeChange,
            CASE WHEN isinf(value) THEN -1 ELSE 0 END AS structuralChange
          FROM tvContributions
        ) changes
        GROUP BY rowId, k
      ) points
    ) segments
    WHERE toInterval IS NOT NULL
      AND (structural > 0 OR (active > 0 AND total <> 0))
    ORDER BY rowId, fromInterval;")
  andromeda$tvCoefficients <- NULL
  andromeda$tvContributions <- NULL
  return(tibble(
    rowId = as.integer(predictions$rowId),
    fromInterval = as.integer(predictions$fromInterval),
    toInterval = as.integer(predictions$toInterval),
    value = as.numeric(predictions$value)
  ))
}

# Per interval (0..nIntervals - 1), over the persons of the risk set `riskSet` (rowId, lastInterval, y,
# frequency) and the time-varying part of their linear predictor (`predictions`, .timeVaryingPredictions()),
# for the observed hazards that replace the hazards of 0 or 1 of a sample (.fitLogisticCensoringModel()):
# the sum of the time-varying part over the persons at risk (`timeVarying`, finite values), and the
# person-intervals, initiations and sum of `linearPredictor` of those with a structural zero (value -Inf),
# whose hazard is 0. Frequency-weighted, by difference arrays: O(episodes + intervals).
.timeVaryingAtRiskSums <- function(riskSet, linearPredictor, predictions, nIntervals) {
  person <- match(predictions$rowId, riskSet$rowId)
  frequency <- .frequency(riskSet)[person]
  finite <- is.finite(predictions$value)
  structural <- !finite
  initiated <- structural & riskSet$y[person] == 1 & predictions$toInterval == riskSet$lastInterval[person]
  return(list(
    timeVarying = .intervalSums(predictions$fromInterval[finite], predictions$toInterval[finite], (frequency * predictions$value)[finite], nIntervals),
    structuralAtRisk = .intervalSums(predictions$fromInterval[structural], predictions$toInterval[structural], frequency[structural], nIntervals),
    structuralInitiations = .tabulateFrequency(predictions$toInterval[initiated] + 1L, frequency[initiated], nIntervals),
    structuralLinearPredictor = .intervalSums(predictions$fromInterval[structural], predictions$toInterval[structural], (frequency * linearPredictor[person])[structural], nIntervals)
  ))
}

# The separation check of the natural-grace binary model at G (plan section 5.1): per time-varying
# covariate that is not penalized (`ref$unpenalized`) with values on day G (`values`: rowId,
# covariateId, covariateValue of the risk set's rows), and level (non-zero, zero), the persons and
# starters of the risk set (`levels`). The persons of a level in which nobody starts leave the fit with a
# probability of 0 of starting on day G (the positivity warning of .warnNoNaturalGraceStarts() names it),
# and those of a level in which everybody starts with a probability of 1; the check is repeated on the
# persons who remain, since a level can be separated only among them. Returns the levels and the `fixed`
# persons (rowId, propensityScore).
.timeVaryingBinarySeparation <- function(riskSet, values, ref) {
  values <- values[values$covariateId %in% ref$covariateId[ref$unpenalized], , drop = FALSE]
  ids <- sort(unique(values$covariateId))
  person <- match(values$rowId, riskSet$rowId)
  fixed <- rep(NA_real_, nrow(riskSet))
  levels <- NULL
  repeat {
    # Persons and starters with each covariate non-zero (one value per person and covariate), of those
    # who remain:
    remains <- is.na(fixed)
    inFit <- remains[person]
    covariate <- factor(values$covariateId[inFit], levels = ids)
    persons <- as.vector(table(covariate))
    starters <- as.vector(tapply(riskSet$y[person[inFit]], covariate, sum, default = 0))
    remainLevels <- tibble(
      covariateId = rep(ids, each = 2),
      level = rep(c("nonZero", "zero"), length(ids)),
      persons = as.vector(rbind(persons, sum(remains) - persons)),
      starters = as.vector(rbind(starters, sum(riskSet$y[remains]) - starters))
    )
    if (is.null(levels)) {
      levels <- remainLevels
    }
    separated <- remainLevels$persons > 0 & (remainLevels$starters == 0 | remainLevels$starters == remainLevels$persons)
    if (!any(separated)) {
      break
    }
    for (i in which(separated)) {
      nonZero <- riskSet$rowId %in% values$rowId[values$covariateId == remainLevels$covariateId[i]]
      inLevel <- if (remainLevels$level[i] == "nonZero") nonZero else !nonZero
      fixed[inLevel & remains & is.na(fixed)] <- if (remainLevels$starters[i] == 0) 0 else 1
    }
  }
  isFixed <- !is.na(fixed)
  if (any(isFixed)) {
    message(sprintf(
      "The natural-grace binary model at day G: %d persons are in a level of a time-varying covariate in which nobody (or everybody) starts on day G, so their probability of starting on day G is 0 (or 1) and they leave the fit",
      sum(isFixed)
    ))
  }
  return(list(levels = levels, fixed = tibble(rowId = riskSet$rowId[isFixed], propensityScore = fixed[isFixed])))
}

# The binary model fit on the risk set without the persons that .timeVaryingBinarySeparation() fixed, for
# the whole risk set `riskSet`: their fixed probabilities added to the predictions (not in the fit), the
# numerator and counts of the whole risk set, and the element `timeVarying` (the time-varying covariates
# in the model, and the levels of the separation check).
.addTimeVaryingBinaryPersons <- function(model, riskSet, separation, ref) {
  propensityScore <- rep(NA_real_, nrow(riskSet))
  inFit <- rep(FALSE, nrow(riskSet))
  fitted <- match(model$predictions$rowId, riskSet$rowId)
  propensityScore[fitted] <- model$predictions$propensityScore
  inFit[fitted] <- model$predictions$inFit
  propensityScore[match(separation$fixed$rowId, riskSet$rowId)] <- separation$fixed$propensityScore
  if (nrow(separation$fixed) > 0) {
    model$predictions <- .riskSetPredictions(riskSet, inFit = inFit, propensityScore = propensityScore)
    model$numerator$propensityScore <- if (nrow(riskSet) == 0) NA_real_ else mean(riskSet$y)
    model$diagnostics$riskSetSize <- nrow(riskSet)
    model$diagnostics$events <- sum(riskSet$y)
    if (length(unique(riskSet$y)) == 2) {
      model$diagnostics$auc <- as.numeric(CohortMethod::computePsAuc(tibble(treatment = riskSet$y, propensityScore = propensityScore)))
    }
  }
  model$timeVarying <- list(
    covariateIds = intersect(as.numeric(ref$covariateId), suppressWarnings(as.numeric(names(model$coefficients)))),
    diagnostics = list(levels = separation$levels)
  )
  return(model)
}

# The rowIds of the persons of `riskSet` (rowId, y) that CohortMethod::createPs() fits on: the starters
# and the non-starters, each down-sampled to maxCohortSizeForFitting (`maxSize`; 0: no sampling) by its
# uniformSelect(), which takes evenly spaced persons in the order of rowId.
.createPsFitRowIds <- function(riskSet, maxSize) {
  rowIds <- sort(riskSet$rowId)
  y <- riskSet$y[match(rowIds, riskSet$rowId)]
  select <- function(items) {
    if (maxSize == 0 || length(items) <= maxSize) {
      return(items)
    }
    index <- if (maxSize == 1) floor((length(items) + 1) / 2) else floor(1 + (0:(maxSize - 1)) * (length(items) - 1) / (maxSize - 1))
    return(items[index])
  }
  return(c(select(rowIds[y == 1]), select(rowIds[y == 0])))
}

# The custom time-varying covariates (values on day G of the persons the binary model at G is fit on,
# `populationSize` persons) that are not penalized and that CohortMethod::createPs() keeps, to exclude from
# the penalty: createPs() passes the prior to Cyclops as it is, and Cyclops stops on excluded covariates
# that are not in the data. FeatureExtraction::tidyCovariateData() (non-temporal, minFraction 0.001,
# removeRedundancy) deletes covariates per covariate and per analysis, and the custom analyses hold only
# custom covariates, so its rules applied to their rows alone delete the same ones. They are applied here
# to counts per covariate (no tidying): (a) a binary covariate (every value 1) of every person is
# redundant; (b) in an analysis whose binary covariates left after (a) cover everyone (their persons sum to
# populationSize), its most frequent covariate (then the lowest ID) is redundant, and the analysis's
# covariates are exempt from (c); (c) a covariate of fewer persons than floor(0.001 * populationSize) is
# infrequent.
.keptCustomTimeVaryingIds <- function(values, ref, populationSize) {
  ids <- ref$covariateId[ref$custom & ref$unpenalized]
  custom <- values[values$covariateId %in% ref$covariateId[ref$custom], , drop = FALSE]
  if (length(ids) == 0 || nrow(custom) == 0) {
    return(numeric(0))
  }
  covariateIds <- sort(unique(custom$covariateId))
  covariate <- match(custom$covariateId, covariateIds)
  n <- tabulate(covariate, length(covariateIds))
  binary <- tabulate(covariate[custom$covariateValue != 1], length(covariateIds)) == 0
  analysisId <- ref$analysisId[match(covariateIds, ref$covariateId)]
  deleted <- covariateIds[binary & n == populationSize]
  left <- binary & !covariateIds %in% deleted
  exempt <- numeric(0)
  for (analysis in sort(unique(analysisId[left]))) {
    if (sum(n[left & analysisId == analysis]) == populationSize) {
      inAnalysis <- which(analysisId == analysis)
      deleted <- c(deleted, covariateIds[inAnalysis[order(-n[inAnalysis], covariateIds[inAnalysis])][1]])
      exempt <- c(exempt, covariateIds[inAnalysis])
    }
  }
  deleted <- c(deleted, covariateIds[n < floor(0.001 * populationSize) & !covariateIds %in% exempt])
  return(as.numeric(setdiff(intersect(ids, covariateIds), deleted)))
}

# The warnings of fits with time-varying covariates (plan section 3.3), once per call: the binary models
# that keep the baseline covariates although the risks after G of their strategies need the time-varying
# ones (rows 3, 4 and 8 of the plan's validity table); a lag of 0 days; models whose horizon (the last day
# they use the covariates on) is after the data's endDay, after which the values are not updated (no
# record after day endDay - lagDays is used: current and withinLast covariates are 0, the others keep
# their value of day endDay); current or withinLast states shorter than the intervals of the pooled
# logistic hazard model, which it may never see (it uses each interval's first day); and
# includeCovariateIds that leave no time-varying covariate.
.warnTimeVaryingCovariates <- function(strategies, cloneCensorWeightData, fitCensoringModelsArgs, ref, maxRiskEnd) {
  metaData <- attr(cloneCensorWeightData, "metaData")$timeVaryingCovariates
  endDay <- as.integer(metaData$endDay)
  for (strategyId in seq_along(strategies)) {
    strategy <- strategies[[strategyId]]
    remedy <- NULL
    if (strategy$type == "notInitiateWithin" && fitCensoringModelsArgs$postGraceModel == "binary") {
      remedy <- "postGraceModel = \"hazard\""
    } else if (strategy$type == "initiateWithin" && fitCensoringModelsArgs$graceRegime == "binaryAtG" && fitCensoringModelsArgs$initiateWithinModel == "binary") {
      remedy <- "graceRegime = \"naturalGrace\""
    }
    if (!is.null(remedy)) {
      warning(sprintf(
        "The risks after day %d (graceEnd) of strategy %d (%s) are not adjusted for time-varying covariates: its binary censoring model at day %d keeps the baseline covariates. Consider %s",
        as.integer(strategy$graceEnd), strategyId, strategy$label, as.integer(strategy$graceEnd), remedy
      ), call. = FALSE)
    }
  }
  if (identical(as.integer(metaData$lagDays), 0L)) {
    warning("The time-varying covariates have lagDays = 0: their value on day k uses the records of day k, which can follow the treatment decision of day k (for example the visit at which a drug is prescribed). Extract them with lagDays = 1", call. = FALSE)
  }
  if (length(fitCensoringModelsArgs$includeCovariateIds) != 0 && nrow(ref) == 0) {
    warning("useTimeVaryingCovariates = TRUE, but includeCovariateIds holds none of the time-varying covariates, so the censoring models use none", call. = FALSE)
  }
  transient <- ref[ref$transform %in% c("current", "withinLast"), , drop = FALSE]
  held <- ref[!ref$transform %in% c("current", "withinLast"), , drop = FALSE]
  label <- function(rows) paste(sprintf("%.0f (%s)", rows$covariateId, ifelse(is.na(rows$covariateName), rows$transform, rows$covariateName)), collapse = ", ")
  horizons <- vapply(strategies, function(strategy) {
    if (strategy$type == "neverInitiate") as.integer(maxRiskEnd) else as.integer(strategy$graceEnd)
  }, integer(1))
  usesAfter <- vapply(seq_along(strategies), function(i) {
    .usesTimeVaryingCovariates(fitCensoringModelsArgs, if (strategies[[i]]$type == "initiateWithin" && fitCensoringModelsArgs$initiateWithinModel == "binary") "binary" else "hazard", strategies[[i]]$type, fitCensoringModelsArgs$graceRegime) &&
      horizons[i] > endDay
  }, logical(1))
  if (any(usesAfter) && nrow(ref) > 0) {
    # No record after day endDay - lagDays is used, whatever the transform:
    effects <- c(
      if (nrow(transient) > 0) sprintf("the current or withinLast covariates %s are 0", label(transient)),
      if (nrow(held) > 0) sprintf("the everSinceIndex, lastValue or lastValueInRange covariates %s keep their value of day %d, so later onsets or values are not seen", label(held), endDay)
    )
    warning(sprintf(
      "The censoring models of strategies %s use the time-varying covariates after day %d, the endDay of their extraction, but no record after day %d (endDay - lagDays) is used: %s. Extract the time-varying covariates with a later endDay",
      paste(sprintf("%d (%s, through day %d)", which(usesAfter), vapply(strategies[usesAfter], function(strategy) strategy$label, character(1)), horizons[usesAfter]), collapse = ", "),
      endDay, endDay - as.integer(metaData$lagDays), paste(effects, collapse = ", and ")
    ), call. = FALSE)
  }
  if (nrow(transient) == 0) {
    return(invisible(NULL))
  }
  intervalLength <- fitCensoringModelsArgs$timeBasis$intervalLength
  usesHazard <- any(vapply(strategies, function(strategy) {
    strategy$type != "initiateWithin" || strategy$graceStart > 0 || fitCensoringModelsArgs$initiateWithinModel == "hazard"
  }, logical(1)))
  if (usesHazard && fitCensoringModelsArgs$hazardModelType == "logistic" && intervalLength > 1) {
    # The current covariates, and the withinLast ones with states shorter than an interval (their
    # windowDays; states clipped at day 0 or at endDay aside):
    withinLastIds <- as.numeric(transient$covariateId[transient$transform == "withinLast"])
    short <- cloneCensorWeightData$timeVaryingCovariates |>
      filter(.data$covariateId %in% !!withinLastIds, .data$startDay > 0, .data$endDay < !!endDay, .data$endDay - .data$startDay + 1 < !!as.integer(intervalLength)) |>
      dplyr::distinct(.data$covariateId) |>
      pull()
    shortRows <- transient[transient$transform == "current" | transient$covariateId %in% short, , drop = FALSE]
    if (nrow(shortRows) > 0) {
      warning(sprintf(
        "The pooled logistic hazard model uses the value of each time-varying covariate on the first day of each interval of %d days, so a state of the current or withinLast covariates %s that starts and ends within one interval is never seen. Use shorter intervals (intervalLength in createTimeBasis())",
        as.integer(intervalLength), label(shortRows)
      ), call. = FALSE)
    }
  }
  invisible(NULL)
}

# The numerator model (intercept and indicator time basis) of a pooled logistic hazard model fit on the
# rows of `grid` (.logisticHazardGrid() of `fitSet`), as .fitLogisticCensoringModel() fits it: the
# observed hazard of each fit interval (the intercept that of the first, the basis columns `basisIds` the
# differences), an intercept-only model without basis columns with rows, and an intercept of -Inf or Inf
# without rows.
.indicatorNumeratorCoefficients <- function(grid, fitSet, basisIds) {
  frequency <- .frequency(fitSet)
  nRows <- sum(frequency * findInterval(fitSet$lastInterval, grid$fitIntervals))
  if (nRows == 0) {
    return(c("(Intercept)" = if (0L %in% grid$fullIntervals) Inf else -Inf))
  }
  if (!any(colSums(grid$basis[grid$rowIntervals + 1L, , drop = FALSE] != 0) > 0)) {
    rowEvents <- sum(frequency[fitSet$y == 1 & fitSet$lastInterval %in% grid$fitIntervals])
    return(c("(Intercept)" = stats::qlogis(rowEvents / nRows)))
  }
  logOdds <- stats::qlogis(grid$initiations[grid$fitIntervals + 1L] / grid$atRisk[grid$fitIntervals + 1L])
  coefficients <- c(logOdds[1], logOdds[-1] - logOdds[1])
  names(coefficients) <- c("(Intercept)", as.character(basisIds))
  return(coefficients)
}
