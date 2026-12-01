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

# Diagnostics that help choose the design options for the data at hand (Phase1Contracts section 12.5).

# Grace-period selection -----------------------------------------------------------------------------

#' Check whether starting the treatment changes the outcome and death rates during the grace period
#'
#' @description
#' Compares, for each strategy with a grace period (days `0..G`), the rates of the outcome and of death
#' during the grace period in the person-time after initiation with those in the person-time before or
#' without initiation, overall and by group (decile) of the predicted probability of starting by `G`,
#' and flags a difference.
#'
#' @details
#' `postGraceModel = "binary"` (see [createFitCensoringModelsArgs()]) assumes that starting the
#' treatment during the grace period does not change the risk of the outcome or death during the grace
#' period: otherwise the persons still under follow-up at `G`, on whom the binary model is fitted, are
#' a selected group and its weights after `G` are biased. This function checks that assumption.
#'
#' Each person is followed from day 0 to the first of day `G`, `riskEnd`, the outcome and death. The
#' days from the day of initiation on (from the day after it with `sameDayOrdering = "eventsFirst"`,
#' under which an event on the day of initiation comes first) are *initiated* person-time; the earlier
#' days, and all days of persons who do not start by then, are *not initiated* person-time. With
#' `"eventsFirst"` no person-time of day 0 is initiated, so day 0 is left out (with its events), and
#' follow-up starts on day 1. Initiators are the persons who start while followed.
#'
#' Persons who start differ from those who do not in their covariates, so the crude rates can differ
#' when starting has no effect. The rates are therefore also compared within groups of the predicted
#' probability of starting by `G`, `1 - S(G | X)` from an initiation hazard model of the same
#' treatment in `censoringModels` (of a `"notInitiateWithin(G)"` or `"neverInitiate"` strategy). The
#' summary is the Mantel-Haenszel rate ratio (initiated vs not initiated) over the strata, with the
#' Greenland-Robins variance. With `stratifyByDay = TRUE` (the default) the strata are the groups
#' crossed with the day of the grace period, so initiated and not-initiated person-time are compared on
#' the same day. Initiated person-time falls later in the grace period than not-initiated person-time,
#' so without the day strata a baseline risk that changes over the grace period (for example a risk
#' that is highest just after the index date) shows as a difference between them when starting has no
#' effect. `stratifyByDay = FALSE` compares them within the groups only. Without such a model the groups
#' are left out (one group). The flag is raised when the rate ratio of the events that end follow-up
#' (outcome or death) differs from 1 at level `alpha`. Then `"binary"` is likely biased, and
#' `postGraceModel = "hazard"` is the valid choice. A flag can also come from confounding that the
#' groups do not remove (or, with `stratifyByDay = FALSE`, from a time trend in the baseline risk), and
#' the absence of a flag does not prove the assumption when there are few events: read the rate ratio
#' and its interval, not only the flag. `postGraceModel` concerns the `"notInitiateWithin"`
#' strategies; the check of an `"initiateWithin"` strategy of the same treatment and `G` uses the same
#' person-time, and concerns `initiateWithinModel`: a flag there means that
#' `initiateWithinModel = "hazard"` is likely biased and `"binary"` is the valid choice (see
#' [createFitCensoringModelsArgs()]). This holds for `graceRegime = "binaryAtG"` (the default). With
#' `graceRegime = "naturalGrace"` both models give the probability of starting on day `G` of the
#' persons who reach day `G` untreated, the risk set of the hazard model on day `G`, so the check does
#' not choose between them.
#'
#' When the hazard model uses time-varying covariates (`useTimeVaryingCovariates = TRUE` in
#' [createFitCensoringModelsArgs()]), the groups are those of its baseline part (`1 - S(G | X)` with the
#' time-varying part 0): the time-varying part along a person's path would compare initiators and others
#' on covariates measured at different times. With `cloneCensorWeightData`, the strata are also crossed
#' with the time-varying part of its linear predictor on each day, from the covariates' values of that day
#' (on the day's interval of the model) in initiated and not-initiated person-time alike: its distinct
#' values when there are at most `numberOfGroups` (for example the levels of binary covariates), else
#' `numberOfGroups` groups of it of about equal person-days. Otherwise a covariate that changes after day
#' 0, makes starting less likely and the outcome more likely would raise a flag when starting has no
#' effect. The summary then has the column `byTimeVarying`. Since these strata use the covariates after
#' the start, an effect of starting that acts through them (starting changes the covariates, which change
#' the outcome) is hidden.
#'
#' @param clones          An object of type [CcwClones] as created by `createClones()` (or the
#'                        weighted clones returned by [computeCensoringWeights()]).
#' @param censoringModels `NULL`, or an object of class `CcwCensoringModels` as created by
#'                        [fitCensoringModels()] on the same clones, which gives the groups.
#' @param numberOfGroups  The number of groups (quantiles) of the predicted probability of starting.
#' @param alpha           The level of the test behind the flag.
#' @param stratifyByDay   Also stratify the Mantel-Haenszel rate ratio by the day of the grace period?
#' @param cloneCensorWeightData `NULL`, or the object of type [CloneCensorWeightData] the censoring models
#'                        were fit on, whose time-varying covariates stratify the rate ratio when the
#'                        hazard model uses them.
#'
#' @return
#' A tibble of class `CcwGracePeriodSelection` with columns `strategyId`, `grouping` (`"overall"` or
#' `"prediction"`), `group`, `persons`, `initiators`, `initiatedDays`, `notInitiatedDays`,
#' `initiatedOutcomes`, `notInitiatedOutcomes`, `initiatedDeaths`, `notInitiatedDeaths`, the rates per
#' person-day `initiatedOutcomeRate`, `notInitiatedOutcomeRate`, `initiatedDeathRate`,
#' `notInitiatedDeathRate`, and `rateRatio`, the ratio of the rates of the outcome or death. The
#' attribute `summary` holds, per strategy and event (`"outcomeOrDeath"`, `"outcome"`, `"death"`),
#' whether the rate ratio is `stratified` over the groups, whether it is stratified `byDay`,
#' `rateRatio`, `lb95`, `ub95`, `p` and `flag`; `strategyLabels` and `strategyTypes` hold the strategy
#' labels and types.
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
#' selection <- computeGracePeriodSelection(clones, censoringModels, numberOfGroups = 5)
#' selection
#' close(clones)
#' close(data)
#'
#' @export
computeGracePeriodSelection <- function(clones, censoringModels = NULL, numberOfGroups = 10, alpha = 0.05, stratifyByDay = TRUE, cloneCensorWeightData = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  .assertCcwClones(clones, add = errorMessages)
  checkmate::assertClass(censoringModels, "CcwCensoringModels", null.ok = TRUE, add = errorMessages)
  checkmate::assertInt(numberOfGroups, lower = 1, add = errorMessages)
  checkmate::assertNumber(alpha, lower = 0, upper = 1, add = errorMessages)
  checkmate::assertFlag(stratifyByDay, add = errorMessages)
  if (!is.null(cloneCensorWeightData)) {
    .assertCloneCensorWeightData(cloneCensorWeightData, add = errorMessages)
  }
  checkmate::reportAssertions(collection = errorMessages)
  metaData <- attr(clones, "metaData")
  if (!is.null(censoringModels)) {
    .checkModelsMatchClones(censoringModels, metaData)
  }

  strategies <- metaData$strategies
  persons <- clones$persons |>
    collect()
  eventsFirst <- metaData$sameDayOrdering == "eventsFirst"
  rows <- list()
  summaries <- list()
  byTimeVarying <- rep(FALSE, length(strategies))
  for (strategyId in seq_along(strategies)) {
    strategy <- strategies[[strategyId]]
    if (is.null(strategy$graceEnd)) {
      next
    }
    graceEnd <- as.integer(strategy$graceEnd)
    treatmentDay <- if (strategy$treatment == "treatment") persons$treatmentDay else persons$comparatorTreatmentDay
    # With "eventsFirst" no person-time of day 0 is initiated, so day 0 is left out: it would compare the
    # day-0 events of all persons with none.
    firstDay <- if (eventsFirst) 1L else 0L
    personTime <- .getGracePeriodPersonTime(persons, treatmentDay, graceEnd, firstDay)
    if (nrow(personTime) == 0) {
      next
    }
    predicted <- .predictStartByGraceEnd(censoringModels, strategy, graceEnd, personTime$rowId)
    hasPrediction <- !is.na(predicted)
    groups <- rep(NA_integer_, nrow(personTime))
    if (any(hasPrediction)) {
      groups[hasPrediction] <- .groupByRank(predicted[hasPrediction], numberOfGroups)
    }
    strategyRows <- dplyr::bind_rows(
      .selectionRows(personTime, rep(1L, nrow(personTime)), "overall"),
      .selectionRows(personTime[hasPrediction, ], groups[hasPrediction], "prediction")
    )
    rows[[length(rows) + 1]] <- dplyr::mutate(strategyRows, strategyId = as.integer(strategyId), .before = 1)
    stratified <- any(hasPrediction)
    # With a hazard model that uses time-varying covariates, and the data, the person-days are also
    # stratified by the time-varying part of its linear predictor:
    hazardModel <- .selectionHazardModel(censoringModels, strategy, graceEnd)
    byTimeVarying[strategyId] <- stratified && !is.null(hazardModel$timeVarying) && !is.null(cloneCensorWeightData)
    strata <- if (byTimeVarying[strategyId]) {
      if (!"timeVaryingCovariates" %in% names(cloneCensorWeightData)) {
        stop("The data have no time-varying covariates: pass the data the censoring models were fit on")
      }
      episodes <- .timeVaryingSelectionEpisodes(hazardModel, cloneCensorWeightData, graceEnd)
      segments <- .timeVaryingSelectionSegments(episodes, personTime[hasPrediction, ], groups[hasPrediction], firstDay, numberOfGroups)
      .selectionStrata(segments$personTime, segments$groups, firstDay, graceEnd, stratifyByDay)
    } else if (stratified) {
      .selectionStrata(personTime[hasPrediction, ], groups[hasPrediction], firstDay, graceEnd, stratifyByDay)
    } else {
      .selectionStrata(personTime, rep(1L, nrow(personTime)), firstDay, graceEnd, stratifyByDay)
    }
    events <- list(
      outcomeOrDeath = list(a = strata$initiatedOutcomes + strata$initiatedDeaths, b = strata$notInitiatedOutcomes + strata$notInitiatedDeaths),
      outcome = list(a = strata$initiatedOutcomes, b = strata$notInitiatedOutcomes),
      death = list(a = strata$initiatedDeaths, b = strata$notInitiatedDeaths)
    )
    for (event in names(events)) {
      ratio <- .mantelHaenszelRateRatio(events[[event]]$a, events[[event]]$b, strata$initiatedDays, strata$notInitiatedDays)
      summaries[[length(summaries) + 1]] <- tibble(
        strategyId = as.integer(strategyId),
        event = event,
        stratified = stratified,
        byDay = stratifyByDay,
        rateRatio = ratio$rateRatio,
        lb95 = ratio$lb95,
        ub95 = ratio$ub95,
        p = ratio$p,
        flag = !is.na(ratio$p) && ratio$p < alpha
      )
    }
  }
  selection <- dplyr::bind_rows(c(list(.emptySelectionRows()), rows))
  attr(selection, "summary") <- dplyr::bind_rows(c(
    list(tibble(strategyId = integer(0), event = character(0), stratified = logical(0), byDay = logical(0), rateRatio = numeric(0), lb95 = numeric(0), ub95 = numeric(0), p = numeric(0), flag = logical(0))),
    summaries
  ))
  # The column says which rate ratios are also stratified by the time-varying covariates, only when some
  # are (so that the summary is that of earlier versions without them):
  if (any(byTimeVarying)) {
    attr(selection, "summary") <- dplyr::mutate(attr(selection, "summary"), byTimeVarying = byTimeVarying[.data$strategyId], .after = "byDay")
  }
  attr(selection, "strategyLabels") <- vapply(strategies, function(strategy) as.character(strategy$label), character(1))
  attr(selection, "strategyTypes") <- vapply(strategies, function(strategy) as.character(strategy$type), character(1))
  class(selection) <- c("CcwGracePeriodSelection", class(selection))
  return(selection)
}

# Per person at risk on the first day (day 1 with "eventsFirst", else day 0; followed through day G,
# riskEnd, the outcome or death): the days not
# initiated and initiated, whether the person initiated while followed, and the event that ended follow-up
# in the grace period, with whether it fell in initiated person-time.
.getGracePeriodPersonTime <- function(persons, treatmentDay, graceEnd, firstDay) {
  eventsFirst <- firstDay == 1L
  eventDay <- pmin(persons$outcomeDay, persons$deathDay, na.rm = TRUE)
  lastDay <- pmin(graceEnd, persons$riskEnd, eventDay, na.rm = TRUE)
  # The first day of initiated person-time: an event on the day of initiation comes first with
  # "eventsFirst".
  initiatedFrom <- ifelse(is.na(treatmentDay), graceEnd + 1L, treatmentDay + if (eventsFirst) 1L else 0L)
  hasEvent <- !is.na(eventDay) & eventDay <= lastDay
  isOutcome <- hasEvent & !is.na(persons$outcomeDay) & persons$outcomeDay == eventDay
  initiatedEvent <- hasEvent & eventDay >= initiatedFrom
  personTime <- tibble(
    rowId = persons$rowId,
    initiator = !is.na(treatmentDay) & treatmentDay <= lastDay,
    notInitiatedDays = pmax(0, pmin(lastDay, initiatedFrom - 1L) - firstDay + 1),
    initiatedDays = pmax(0, lastDay - initiatedFrom + 1),
    initiatedOutcome = isOutcome & initiatedEvent,
    notInitiatedOutcome = isOutcome & !initiatedEvent,
    initiatedDeath = hasEvent & !isOutcome & initiatedEvent,
    notInitiatedDeath = hasEvent & !isOutcome & !initiatedEvent,
    # The first initiated day and the last day followed, for the day strata:
    initiatedFrom = as.integer(initiatedFrom),
    lastDay = as.integer(lastDay)
  )
  return(personTime[lastDay >= firstDay, ])
}

# 1 - S(G | X) from an initiation hazard model of the strategy's treatment whose horizon reaches G (NA
# for persons outside its risk set, or for all without such a model), without the time-varying part of a
# model that uses time-varying covariates.
.predictStartByGraceEnd <- function(censoringModels, strategy, graceEnd, rowIds) {
  model <- .selectionHazardModel(censoringModels, strategy, graceEnd)
  if (!is.null(model)) {
    model$timeVarying <- NULL
    return(1 - .computeHazardSurvival(model, rowIds, graceEnd))
  }
  return(rep(NA_real_, length(rowIds)))
}

# The initiation hazard model of the strategy's treatment whose horizon reaches G (the first of them), or
# NULL.
.selectionHazardModel <- function(censoringModels, strategy, graceEnd) {
  for (model in censoringModels) {
    if (model$kind == "hazard" && model$treatment == strategy$treatment && model$horizon >= graceEnd) {
      return(model)
    }
  }
  return(NULL)
}

# The time-varying part of a hazard model's linear predictor (gamma L(k): its time-varying covariates with
# a non-zero coefficient, -Inf where one with a structural zero is non-zero) on days 0..graceEnd of the
# persons of its risk set, from the covariates' values on the first day of each day's interval in the data
# (not held after the person's last day at risk, as the model's predictions are), divided by the largest
# absolute value over the model's risk set as in the fit (.getRiskSetTimeVaryingCovariates()). Returns
# episodes (rowId, fromDay, toDay, value), which do not overlap within a person, with non-zero values.
.timeVaryingSelectionEpisodes <- function(model, cloneCensorWeightData, graceEnd) {
  coefficients <- model$coefficients[as.character(model$timeVarying$covariateIds)]
  coefficients <- coefficients[coefficients != 0]
  if (length(coefficients) == 0) {
    return(tibble(rowId = integer(0), fromDay = numeric(0), toDay = numeric(0), value = numeric(0)))
  }
  intervalLength <- as.integer(model$timeBasis$intervalLength)
  ref <- cloneCensorWeightData$timeVaryingCovariateRef |>
    select("covariateId", "transform") |>
    collect()
  ref <- ref[ref$covariateId %in% as.numeric(names(coefficients)), , drop = FALSE]
  andromeda <- Andromeda::andromeda()
  on.exit(close(andromeda))
  # One mapping through the later of each person's last interval at risk and the grace period's last:
  graceInterval <- as.integer(graceEnd %/% intervalLength)
  andromeda$tvLastIntervals <- tibble(rowId = model$predictions$rowId, lastInterval = as.integer(model$predictions$lastDay %/% intervalLength))
  .mapTimeVaryingCovariates(andromeda, "tvMapped", tibble(rowId = model$predictions$rowId, lastInterval = pmax(as.integer(model$predictions$lastDay %/% intervalLength), graceInterval)), cloneCensorWeightData, ref, intervalLength)
  scale <- .andromedaSql(andromeda, "
    SELECT tvMapped.covariateId, MAX(ABS(tvMapped.covariateValue)) AS maxValue
    FROM tvMapped
    INNER JOIN tvLastIntervals
      ON tvMapped.rowId = tvLastIntervals.rowId
    WHERE tvMapped.fromInterval <= tvLastIntervals.lastInterval
    GROUP BY tvMapped.covariateId;")
  values <- .andromedaSql(andromeda, sprintf("
    SELECT rowId, covariateId, fromInterval, LEAST(toInterval, %1$d) AS toInterval, covariateValue
    FROM tvMapped
    WHERE fromInterval <= %1$d;", graceInterval))
  beta <- coefficients[as.character(values$covariateId)]
  contribution <- ifelse(is.infinite(beta), beta, beta * values$covariateValue / scale$maxValue[match(values$covariateId, scale$covariateId)])
  # The person's segments between the episodes' starts and ends (keys rowId * span + interval), and the
  # sum of the contributions of the episodes that cover each:
  span <- max(c(0, values$toInterval)) + 2
  starts <- values$rowId * span + values$fromInterval
  ends <- values$rowId * span + values$toInterval + 1
  keys <- sort(unique(c(starts, ends)))
  first <- match(starts, keys)
  lengths <- match(ends, keys) - first
  segment <- sequence(lengths, from = first)
  covered <- rep(seq_along(contribution), lengths)
  finite <- is.finite(contribution[covered])
  value <- numeric(length(keys))
  sums <- rowsum(contribution[covered][finite], segment[finite])
  value[as.integer(rownames(sums))] <- sums[, 1]
  value[unique(segment[!finite])] <- -Inf
  used <- seq_along(keys) %in% segment & value != 0
  rowIds <- floor(keys / span)
  return(tibble(
    rowId = rowIds[used],
    fromDay = (keys[used] - rowIds[used] * span) * intervalLength,
    toDay = (keys[which(used) + 1L] - rowIds[used] * span) * intervalLength - 1,
    value = value[used]
  ))
}

# The person-time of `personTime` (one row per person, with their prediction group `groups`) split into
# segments on which the time-varying part of the hazard model's linear predictor is constant (`episodes`,
# .timeVaryingSelectionEpisodes(); 0 outside them). The levels of the segments are the distinct values
# when there are at most `numberOfGroups` (the levels of the binary covariates), and groups (quantiles,
# weighted by person-days) of the values otherwise. Returns the segments as rows of personTime (with
# `startDay`, `lastDay` the segment's last day, and the events on the person's last segment only) and
# their strata: the prediction group crossed with the level.
.timeVaryingSelectionSegments <- function(episodes, personTime, groups, firstDay, numberOfGroups) {
  episodes <- tibble(
    person = match(episodes$rowId, personTime$rowId),
    fromDay = pmax(episodes$fromDay, firstDay),
    toDay = episodes$toDay,
    value = episodes$value
  )
  episodes <- episodes[!is.na(episodes$person), , drop = FALSE]
  episodes$toDay <- pmin(episodes$toDay, personTime$lastDay[episodes$person])
  episodes <- episodes[episodes$fromDay <= episodes$toDay, , drop = FALSE]
  episodes <- episodes[order(episodes$person, episodes$fromDay), , drop = FALSE]
  # The segments start on firstDay and wherever an episode starts or ends:
  starts <- tibble(
    person = c(seq_len(nrow(personTime)), episodes$person, episodes$person),
    day = c(rep(firstDay, nrow(personTime)), episodes$fromDay, episodes$toDay + 1)
  )
  starts <- starts[starts$day <= personTime$lastDay[starts$person], , drop = FALSE]
  starts <- unique(starts[order(starts$person, starts$day), , drop = FALSE])
  isLast <- c(starts$person[-1] != starts$person[-nrow(starts)], TRUE)
  ends <- c(starts$day[-1] - 1, NA)
  ends[isLast] <- personTime$lastDay[starts$person[isLast]]
  # The value of the episode that covers each segment's start (0 without one):
  span <- max(personTime$lastDay) + 2
  index <- findInterval(starts$person * span + starts$day, episodes$person * span + episodes$fromDay)
  covered <- index > 0
  covered[covered] <- episodes$person[index[covered]] == starts$person[covered] & episodes$toDay[index[covered]] >= starts$day[covered]
  value <- rep(0, nrow(starts))
  value[covered] <- episodes$value[index[covered]]
  values <- sort(unique(value))
  if (length(values) <= numberOfGroups) {
    level <- match(value, values)
  } else {
    # Groups of about equal person-days by rank of the value; tied values share the group of the first:
    days <- ends - starts$day + 1
    below <- c(0, cumsum(as.vector(tapply(days, factor(value, levels = values), sum))))[match(value, values)]
    level <- ceiling((below + 1) * numberOfGroups / sum(days))
    level <- match(level, sort(unique(level)))
  }
  rows <- personTime[starts$person, , drop = FALSE]
  rows$startDay <- as.integer(starts$day)
  rows$lastDay <- as.integer(ends)
  for (event in c("initiatedOutcome", "notInitiatedOutcome", "initiatedDeath", "notInitiatedDeath")) {
    rows[[event]] <- rows[[event]] & isLast
  }
  return(list(personTime = rows, groups = (groups[starts$person] - 1L) * max(level) + level))
}

.selectionRows <- function(personTime, groups, grouping) {
  if (nrow(personTime) == 0) {
    return(.emptySelectionRows()[, -1])
  }
  levels <- sort(unique(groups))
  index <- factor(match(groups, levels), levels = seq_along(levels))
  total <- function(x) as.vector(tapply(as.numeric(x), index, sum))
  rows <- tibble(
    grouping = grouping,
    group = as.integer(levels),
    persons = as.integer(table(index)),
    initiators = as.integer(total(personTime$initiator)),
    initiatedDays = total(personTime$initiatedDays),
    notInitiatedDays = total(personTime$notInitiatedDays),
    initiatedOutcomes = as.integer(total(personTime$initiatedOutcome)),
    notInitiatedOutcomes = as.integer(total(personTime$notInitiatedOutcome)),
    initiatedDeaths = as.integer(total(personTime$initiatedDeath)),
    notInitiatedDeaths = as.integer(total(personTime$notInitiatedDeath))
  )
  rate <- function(events, days) ifelse(days > 0, events / days, NA_real_)
  rows$initiatedOutcomeRate <- rate(rows$initiatedOutcomes, rows$initiatedDays)
  rows$notInitiatedOutcomeRate <- rate(rows$notInitiatedOutcomes, rows$notInitiatedDays)
  rows$initiatedDeathRate <- rate(rows$initiatedDeaths, rows$initiatedDays)
  rows$notInitiatedDeathRate <- rate(rows$notInitiatedDeaths, rows$notInitiatedDays)
  rows$rateRatio <- rate(rows$initiatedOutcomes + rows$initiatedDeaths, rows$initiatedDays) /
    rate(rows$notInitiatedOutcomes + rows$notInitiatedDeaths, rows$notInitiatedDays)
  return(rows)
}

# Per stratum (group, crossed with the day of the grace period when `byDay`): the initiated and
# not-initiated person-days and their outcomes and deaths. With "eventsFirst" no person-time of day 0
# is initiated, so day 0 (firstDay = 1) is left out. Each row's days start on firstDay, or on its
# `startDay` (the segments of .timeVaryingSelectionSegments()).
.selectionStrata <- function(personTime, groups, firstDay, graceEnd, byDay) {
  groupLevels <- sort(unique(groups))
  group <- match(groups, groupLevels)
  nGroups <- length(groupLevels)
  nDays <- graceEnd - firstDay + 1L
  # Day index 1..nDays, plus one row for the day after the last:
  key <- function(g, day) (g - 1L) * (nDays + 1L) + (day - firstDay + 1L)
  size <- nGroups * (nDays + 1L)
  countDays <- function(start, end) {
    valid <- end >= start
    change <- tabulate(key(group[valid], start[valid]), size) - tabulate(key(group[valid], end[valid] + 1L), size)
    counts <- apply(matrix(change, nDays + 1L, nGroups), 2, cumsum)
    return(matrix(counts, nDays + 1L, nGroups)[seq_len(nDays), , drop = FALSE])
  }
  countEvents <- function(event) {
    counts <- tabulate(key(group[event], personTime$lastDay[event]), size)
    return(matrix(counts, nDays + 1L, nGroups)[seq_len(nDays), , drop = FALSE])
  }
  notInitiatedEnd <- pmin(personTime$lastDay, personTime$initiatedFrom - 1L)
  startDay <- if (is.null(personTime[["startDay"]])) rep(firstDay, nrow(personTime)) else personTime$startDay
  strata <- list(
    initiatedDays = countDays(pmax(personTime$initiatedFrom, startDay), personTime$lastDay),
    notInitiatedDays = countDays(startDay, notInitiatedEnd),
    initiatedOutcomes = countEvents(personTime$initiatedOutcome),
    notInitiatedOutcomes = countEvents(personTime$notInitiatedOutcome),
    initiatedDeaths = countEvents(personTime$initiatedDeath),
    notInitiatedDeaths = countEvents(personTime$notInitiatedDeath)
  )
  # Sum over days within each group:
  collapse <- if (byDay) as.vector else colSums
  return(lapply(strata, function(counts) as.numeric(collapse(counts))))
}

.emptySelectionRows <- function() {
  return(tibble(
    strategyId = integer(0), grouping = character(0), group = integer(0), persons = integer(0), initiators = integer(0),
    initiatedDays = numeric(0), notInitiatedDays = numeric(0), initiatedOutcomes = integer(0), notInitiatedOutcomes = integer(0),
    initiatedDeaths = integer(0), notInitiatedDeaths = integer(0), initiatedOutcomeRate = numeric(0),
    notInitiatedOutcomeRate = numeric(0), initiatedDeathRate = numeric(0), notInitiatedDeathRate = numeric(0), rateRatio = numeric(0)
  ))
}

# The Mantel-Haenszel rate ratio over strata, with events a (exposed) and b (unexposed) in person-time t1
# and t0, and the Greenland-Robins variance of its log (Rothman, Greenland and Lash, Modern
# Epidemiology, 3rd edition, chapter 15).
.mantelHaenszelRateRatio <- function(a, b, t1, t0) {
  t <- t1 + t0
  use <- t1 > 0 & t0 > 0
  a <- a[use]
  b <- b[use]
  t1 <- t1[use]
  t0 <- t0[use]
  t <- t[use]
  numerator <- sum(a * t0 / t)
  denominator <- sum(b * t1 / t)
  if (numerator <= 0 || denominator <= 0) {
    return(list(rateRatio = if (denominator > 0) 0 else NA_real_, lb95 = NA_real_, ub95 = NA_real_, p = NA_real_))
  }
  rateRatio <- numerator / denominator
  se <- sqrt(sum(t1 * t0 * (a + b) / t^2) / (numerator * denominator))
  z <- log(rateRatio) / se
  return(list(
    rateRatio = rateRatio,
    lb95 = exp(log(rateRatio) - stats::qnorm(0.975) * se),
    ub95 = exp(log(rateRatio) + stats::qnorm(0.975) * se),
    p = 2 * stats::pnorm(-abs(z))
  ))
}

.printSelectionFlags <- function(selection) {
  summary <- attr(selection, "summary")
  summary <- summary[summary$event == "outcomeOrDeath", ]
  if (nrow(summary) == 0) {
    return(invisible(NULL))
  }
  types <- attr(selection, "strategyTypes")
  writeLines("Grace-period selection check (rate ratio of outcome or death, initiated vs not initiated person-time):")
  for (i in seq_len(nrow(summary))) {
    row <- summary[i, ]
    strata <- c(if (row$stratified) "group", if (isTRUE(row$byDay)) "day", if (isTRUE(row[["byTimeVarying"]])) "time-varying covariates")
    flag <- ""
    if (isTRUE(row$flag)) {
      flag <- " FLAG: initiated and not-initiated person-time differ in risk"
      if (is.null(types) || types[row$strategyId] == "notInitiateWithin") {
        flag <- paste0(flag, "; postGraceModel = \"binary\" is likely biased, \"hazard\" is valid")
      } else if (types[row$strategyId] == "initiateWithin") {
        flag <- paste0(flag, "; initiateWithinModel = \"hazard\" is likely biased, \"binary\" is valid (with graceRegime = \"binaryAtG\"; with \"naturalGrace\" both are fit on the persons who reach day G untreated)")
      }
    }
    writeLines(sprintf(
      "  Strategy %d: %s %.2f (%.2f-%.2f), p = %s%s",
      row$strategyId,
      if (length(strata) == 0) "crude" else paste("stratified by", paste(strata, collapse = " and ")),
      row$rateRatio, row$lb95, row$ub95,
      format.pval(row$p, digits = 2),
      flag
    ))
  }
  invisible(NULL)
}

#' @export
print.CcwGracePeriodSelection <- function(x, ...) {
  writeLines("Outcome and death rates during the grace period, initiated vs not initiated person-time")
  .printSelectionFlags(x)
  writeLines("")
  NextMethod()
  invisible(x)
}

#' Plot the grace-period selection check
#'
#' @description
#' Plots, per strategy with a grace period, the rate of the outcome or death during the grace period
#' in initiated and in not-initiated person-time, per group of the predicted probability of starting
#' (overall when there are no groups). Requires the `ggplot2` package.
#'
#' @param gracePeriodSelection A tibble as created by [computeGracePeriodSelection()].
#' @param labels               The labels of strategies 1 (target) and 2 (comparator). If `NULL`, the
#'                             `strategyLabels` attribute of `gracePeriodSelection` is used.
#' @param fileName             Name of the file where the plot should be saved, for example
#'                             'plot.png'. See [ggplot2::ggsave()] for supported file formats. If
#'                             `NULL`, the plot is not saved.
#'
#' @return
#' A ggplot object. Use the [ggplot2::ggsave()] function to save to file in a different format.
#'
#' @examples
#' selection <- data.frame(
#'   strategyId = 2,
#'   grouping = "prediction",
#'   group = 1:3,
#'   initiatedDays = c(100, 300, 600),
#'   notInitiatedDays = c(2000, 1500, 900),
#'   initiatedOutcomes = c(0, 1, 2),
#'   notInitiatedOutcomes = c(8, 9, 10),
#'   initiatedDeaths = 0,
#'   notInitiatedDeaths = c(2, 1, 1)
#' )
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plotGracePeriodSelection(selection)
#' }
#'
#' @export
plotGracePeriodSelection <- function(gracePeriodSelection, labels = NULL, fileName = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  checkmate::assertDataFrame(gracePeriodSelection, add = errorMessages)
  checkmate::assertNames(colnames(gracePeriodSelection), must.include = c(
    "strategyId", "grouping", "group", "initiatedDays", "notInitiatedDays", "initiatedOutcomes",
    "notInitiatedOutcomes", "initiatedDeaths", "notInitiatedDeaths"
  ), add = errorMessages)
  checkmate::assertCharacter(labels, len = 2, any.missing = FALSE, null.ok = TRUE, add = errorMessages)
  checkmate::assertCharacter(fileName, len = 1, null.ok = TRUE, add = errorMessages)
  checkmate::reportAssertions(collection = errorMessages)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("The ggplot2 package is required to plot the grace-period selection check. Please install it.")
  }
  labels <- .strategyLabels(labels, gracePeriodSelection)
  data <- as.data.frame(gracePeriodSelection)
  strategyIds <- unique(data$strategyId)
  keep <- unlist(lapply(strategyIds, function(id) {
    rows <- which(data$strategyId == id)
    grouped <- rows[data$grouping[rows] == "prediction"]
    if (length(grouped) > 0) grouped else rows
  }))
  data <- data[keep, ]
  rate <- function(events, days) ifelse(days > 0, events / days, NA_real_)
  long <- data.frame(
    strategy = factor(rep(labels[data$strategyId], 2), levels = labels),
    group = rep(data$group, 2),
    personTime = factor(rep(c("Initiated", "Not initiated"), each = nrow(data)), levels = c("Initiated", "Not initiated")),
    rate = 1000 * c(
      rate(data$initiatedOutcomes + data$initiatedDeaths, data$initiatedDays),
      rate(data$notInitiatedOutcomes + data$notInitiatedDeaths, data$notInitiatedDays)
    )
  )
  colors <- c(Initiated = "#2a78d6", `Not initiated` = "#eb6834")
  plot <- ggplot2::ggplot(long[!is.na(long$rate), ], ggplot2::aes(x = .data$group, y = .data$rate, color = .data$personTime)) +
    ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(~strategy) +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::labs(
      x = "Group of the predicted probability of starting by the end of the grace period",
      y = "Outcome or death per 1,000 person-days",
      color = "Person-time"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank())
  if (!is.null(fileName)) {
    ggplot2::ggsave(fileName, plot, width = 7, height = 4.5, dpi = 400)
  }
  return(plot)
}

# The strategy labels: `labels`, else the strategyLabels attribute, else Target and Comparator.
.strategyLabels <- function(labels, x) {
  if (is.null(labels)) {
    labels <- attr(x, "strategyLabels")
    if (is.null(labels)) {
      labels <- c("Target", "Comparator")
    }
  }
  return(labels)
}

# Positivity ---------------------------------------------------------------------------------------

#' Summarize the predicted probabilities of the censoring models (positivity)
#'
#' @description
#' Summarizes, for each strategy and censoring model, the distribution of the predicted probability of
#' starting the treatment by the end of the model's horizon, and the share of persons whose predicted
#' probability of following the strategy is extreme.
#'
#' @details
#' For a binary model at `G` (of an `"initiateWithin"` strategy, and of the weights after `G` of a
#' `"notInitiateWithin"` strategy with `postGraceModel = "binary"`), the prediction is `pi(X)`, the
#' probability of starting by `G`, over the persons under follow-up at `G`. For an initiation hazard
#' model it is `1 - S(H | X)`, the probability of starting on days `0..H` for its horizon `H` (`G` of a
#' `"notInitiateWithin"` strategy, or of an `"initiateWithin"` strategy with
#' `initiateWithinModel = "hazard"`, the largest `riskEnd` of a `"neverInitiate"` strategy), over the
#' persons at risk on day 0. The probability of following the strategy is `pi(X)` (or `1 - S(G | X)`)
#' for `"initiateWithin"` and `S(H | X)` (or `1 - pi(X)`) for the strategies of not initiating; its
#' inverse is the weight, so persons with a probability below `threshold` get weights above
#' `1 / threshold`.
#'
#' For an `"initiateWithin"` strategy with `graceStart = S > 0` the binary model at `G` is fit on the
#' persons who have not started before day `S`, and the hazard model's prediction at `G` is
#' `1 - S(G | X) / S(S - 1 | X)`, the probability of starting on days `S..G` of those persons; the
#' result also has the probability of starting before day `S`, `1 - S(S - 1 | X)` (`day = S - 1`),
#' from the hazard model of the days before `S` (or the hazard model through `G`), whose complement is
#' the probability of following the strategy. With `graceRegime = "naturalGrace"` (see
#' [createFitCensoringModelsArgs()]) the prediction at `G` is the probability of starting on day `G` of
#' the persons who reach it untreated (binary model fit on them, or `1 - S(G | X) / S(G - 1 | X)`).
#'
#' With time-varying covariates (`useTimeVaryingCovariates = TRUE` in [createFitCensoringModelsArgs()]),
#' the prediction of a hazard model is the same quantity, `1 - S(H)`, with the time-varying part of the
#' linear predictor along each person's path up to their last day at risk, held at its value of that day
#' after it: only covariates recorded while the person was untreated are used, so the predictions are
#' comparable to those without time-varying covariates. (The weights that clones actually receive are
#' those of [computeWeightSummary()].) The natural-grace binary model at `G` uses the covariates' value on
#' day `G`. The attribute `timeVarying` then holds, per model that uses them and per time-varying
#' covariate and level (`"zero"`, `"nonZero"`), the person-intervals (hazard model) or persons (binary
#' model at `G`) of its fit (`atRisk`) and their `initiations`: a non-zero level without initiations is a
#' structural zero of the hazard model (its hazard is 0, a weight factor of 1; a zero level without
#' initiations stops the fit, see [fitCensoringModels()]), and in the binary model at `G` a level without
#' starters leaves its persons without clones that represent them after `G`.
#'
#' @param clones          An object of type [CcwClones] as created by `createClones()`.
#' @param censoringModels An object of class `CcwCensoringModels` as created by [fitCensoringModels()]
#'                        on the same clones.
#' @param threshold       Probabilities of following a strategy below this value count as extreme
#'                        (see `positivityThreshold` in [createCcwDiagnosticThresholds()]).
#'
#' @return
#' A tibble of class `CcwPositivity` with columns `strategyId`, `model` (`"binary"` or `"hazard"`),
#' `graceRegime` (that of the models of an `"initiateWithin"` strategy, `NA` for the other strategies),
#' `day` (the horizon of the prediction), `persons`, the `mean`, `min`, `p01`, `p05`, `p25`, `median`,
#' `p75`, `p95`, `p99` and `max` of the predicted probability of starting by `day`, `shareBelow` and
#' `shareAbove` (the shares of predictions below `threshold` and above `1 - threshold`), and
#' `shareExtreme`, the share whose probability of following the strategy is below `threshold`. The
#' attribute `predictions` holds the predictions (`strategyId`, `model`, `graceRegime`, `day`, `rowId`,
#' `probability`), and
#' `strategyLabels` the strategy labels. With time-varying covariates, the attribute `timeVarying` holds
#' their levels (`strategyId`, `model`, `graceRegime`, `day`, `covariateId`, `level`, `atRisk`,
#' `initiations`, see details).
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
#' positivity <- computePositivity(clones, censoringModels)
#' positivity
#' close(clones)
#' close(data)
#'
#' @export
computePositivity <- function(clones, censoringModels, threshold = 0.01) {
  errorMessages <- checkmate::makeAssertCollection()
  .assertCcwClones(clones, add = errorMessages)
  checkmate::assertClass(censoringModels, "CcwCensoringModels", add = errorMessages)
  checkmate::assertNumber(threshold, lower = 0, upper = 0.5, add = errorMessages)
  checkmate::reportAssertions(collection = errorMessages)
  metaData <- attr(clones, "metaData")
  .checkModelsMatchClones(censoringModels, metaData)

  strategies <- metaData$strategies
  rows <- list()
  predictions <- list()
  levels <- list()
  for (strategyId in seq_along(strategies)) {
    model <- censoringModels[[strategyId]]
    strategy <- strategies[[strategyId]]
    isInitiateWithin <- strategy$type == "initiateWithin"
    graceRegime <- NA_character_
    firstDay <- 0L
    if (isInitiateWithin) {
      graceRegime <- if (is.null(model$graceRegime)) "binaryAtG" else model$graceRegime
      firstDay <- .binaryModelFirstDay(strategy, graceRegime)
    }
    # The levels of the time-varying covariates of the models that use them (plan section 5.1):
    for (levelModel in list(model, model$early)) {
      if (!is.null(levelModel$timeVarying)) {
        levels[[length(levels) + 1]] <- .timeVaryingLevels(levelModel, strategyId, graceRegime)
      }
    }
    # Each entry: the model, its day, the predictions and whether the probability of following the
    # strategy is the prediction (starting) or its complement (not starting):
    entries <- list()
    if (model$kind == "binary") {
      entries[[1]] <- list(model = "binary", day = model$horizon, rowId = model$predictions$rowId, probability = model$predictions$propensityScore, starting = isInitiateWithin)
    } else {
      probability <- if (isInitiateWithin) {
        .hazardStartProbability(model, model$predictions$rowId, firstDay, model$horizon)
      } else {
        1 - .computeHazardSurvival(model, model$predictions$rowId, model$horizon)
      }
      entries[[1]] <- list(model = "hazard", day = model$horizon, rowId = model$predictions$rowId, probability = probability, starting = isInitiateWithin)
      if (!is.null(model$postGrace)) {
        entries[[2]] <- list(model = "binary", day = model$postGrace$horizon, rowId = model$postGrace$predictions$rowId, probability = model$postGrace$predictions$propensityScore, starting = FALSE)
      }
    }
    # initiateWithin with graceStart > 0: also the probability of starting before graceStart, from the
    # hazard model of those days (or the hazard model through G):
    graceStart <- if (is.null(model$graceStart)) 0L else as.integer(model$graceStart)
    if (isInitiateWithin && graceStart > 0) {
      earlyModel <- if (model$kind == "hazard") model else model$early
      entries[[length(entries) + 1]] <- list(
        model = "hazard", day = graceStart - 1L, rowId = earlyModel$predictions$rowId,
        probability = 1 - .computeHazardSurvival(earlyModel, earlyModel$predictions$rowId, graceStart - 1L), starting = FALSE
      )
    }
    for (entry in entries) {
      p <- entry$probability
      following <- if (entry$starting) p else 1 - p
      quantiles <- stats::quantile(p, c(0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99), names = FALSE, type = 7)
      rows[[length(rows) + 1]] <- tibble(
        strategyId = as.integer(strategyId),
        model = entry$model,
        graceRegime = graceRegime,
        day = as.integer(entry$day),
        persons = length(p),
        mean = mean(p),
        min = min(p),
        p01 = quantiles[1],
        p05 = quantiles[2],
        p25 = quantiles[3],
        median = quantiles[4],
        p75 = quantiles[5],
        p95 = quantiles[6],
        p99 = quantiles[7],
        max = max(p),
        shareBelow = mean(p < threshold),
        shareAbove = mean(p > 1 - threshold),
        shareExtreme = mean(following < threshold)
      )
      predictions[[length(predictions) + 1]] <- tibble(strategyId = as.integer(strategyId), model = entry$model, graceRegime = graceRegime, day = as.integer(entry$day), rowId = entry$rowId, probability = p)
    }
  }
  positivity <- dplyr::bind_rows(rows)
  attr(positivity, "predictions") <- dplyr::bind_rows(predictions)
  attr(positivity, "threshold") <- threshold
  attr(positivity, "strategyLabels") <- vapply(strategies, function(strategy) as.character(strategy$label), character(1))
  if (length(levels) > 0) {
    attr(positivity, "timeVarying") <- dplyr::bind_rows(levels)
  }
  class(positivity) <- c("CcwPositivity", class(positivity))
  return(positivity)
}

# The levels (zero, non-zero) of the time-varying covariates of a censoring model that uses them, from
# its separation check (plan section 5.1): per covariate and level, the person-intervals (hazard model)
# or persons (binary model at G) of its fit, `atRisk`, and their initiations (starts on day G).
.timeVaryingLevels <- function(model, strategyId, graceRegime) {
  levels <- model$timeVarying$diagnostics$levels
  if (is.null(levels)) {
    levels <- tibble(covariateId = numeric(0), level = character(0))
  }
  hazard <- model$kind == "hazard"
  day <- as.integer(model$horizon)
  return(tibble(
    strategyId = rep(as.integer(strategyId), nrow(levels)),
    model = rep(model$kind, nrow(levels)),
    graceRegime = rep(graceRegime, nrow(levels)),
    day = rep(day, nrow(levels)),
    covariateId = as.numeric(levels$covariateId),
    level = as.character(levels$level),
    atRisk = as.numeric(if (hazard) levels$personIntervals else levels$persons),
    initiations = as.numeric(if (hazard) levels$initiations else levels$starters)
  ))
}

#' @export
print.CcwPositivity <- function(x, ...) {
  writeLines(sprintf("Predicted probability of starting by the end of each model's horizon (extreme: probability of following the strategy below %s)", format(attr(x, "threshold"))))
  NextMethod()
  invisible(x)
}

#' Plot the predicted probabilities of the censoring models
#'
#' @description
#' Plots, per strategy and censoring model, the distribution (histogram) of the predicted probability
#' of starting the treatment by the end of the model's horizon. Requires the `ggplot2` package.
#'
#' @param positivity A tibble as created by [computePositivity()] (with its `predictions` attribute).
#' @param labels     The labels of strategies 1 (target) and 2 (comparator). If `NULL`, the
#'                   `strategyLabels` attribute of `positivity` is used.
#' @param fileName   Name of the file where the plot should be saved, for example 'plot.png'. See
#'                   [ggplot2::ggsave()] for supported file formats. If `NULL`, the plot is not saved.
#'
#' @return
#' A ggplot object. Use the [ggplot2::ggsave()] function to save to file in a different format.
#'
#' @examples
#' positivity <- data.frame(strategyId = 1:2)
#' attr(positivity, "predictions") <- data.frame(
#'   strategyId = rep(1:2, each = 50),
#'   model = rep(c("binary", "hazard"), each = 50),
#'   probability = c(stats::runif(50, 0.1, 0.6), stats::runif(50, 0.2, 0.7))
#' )
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plotPositivity(positivity)
#' }
#'
#' @export
plotPositivity <- function(positivity, labels = NULL, fileName = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  checkmate::assertDataFrame(positivity, add = errorMessages)
  checkmate::assertDataFrame(attr(positivity, "predictions"), .var.name = "attr(positivity, \"predictions\")", add = errorMessages)
  checkmate::assertCharacter(labels, len = 2, any.missing = FALSE, null.ok = TRUE, add = errorMessages)
  checkmate::assertCharacter(fileName, len = 1, null.ok = TRUE, add = errorMessages)
  checkmate::reportAssertions(collection = errorMessages)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("The ggplot2 package is required to plot the predicted probabilities. Please install it.")
  }
  labels <- .strategyLabels(labels, positivity)
  data <- as.data.frame(attr(positivity, "predictions"))
  data$strategy <- factor(labels[data$strategyId], levels = labels)
  modelLabels <- c(binary = "pi(X), binary model", hazard = "1 - S(H | X), hazard model")
  data$modelLabel <- modelLabels[data$model]
  # Several predictions of one model kind for a strategy (an initiateWithin strategy with graceStart > 0
  # also has the probability of starting before graceStart) are told apart by their day:
  if (!is.null(data$day) && anyDuplicated(unique(data[, c("strategyId", "model", "day")])[, c("strategyId", "model")]) > 0) {
    data$modelLabel <- sprintf("%s, day %d", data$modelLabel, as.integer(data$day))
  }
  levels <- unique(data$modelLabel[if (is.null(data$day)) order(data$model) else order(data$model, data$day)])
  data$modelLabel <- factor(data$modelLabel, levels = levels)
  colors <- rep(c("#2a78d6", "#eb6834", "#1f9e6e", "#8a5cc2"), length.out = length(levels))
  names(colors) <- levels
  plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$probability, fill = .data$modelLabel)) +
    ggplot2::geom_histogram(bins = 40, boundary = 0, alpha = 0.6, position = "identity") +
    ggplot2::facet_wrap(~strategy, scales = "free_y") +
    ggplot2::scale_fill_manual(values = colors) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Predicted probability of starting by the end of the horizon", y = "Persons", fill = "Model") +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank())
  if (!is.null(fileName)) {
    ggplot2::ggsave(fileName, plot, width = 7, height = 4.5, dpi = 400)
  }
  return(plot)
}

# Time-varying covariate balance --------------------------------------------------------------------

#' Check the balance of the time-varying covariates across each day's censoring decision
#'
#' @description
#' Compares, for each strategy's censoring model and each day on which a clone can deviate from the
#' strategy, the mean of each time-varying covariate among the persons at risk of deviating that day and
#' among those who follow the strategy that day, before and after weighting by the inverse of the
#' model's probability of following it. A well-specified censoring model balances them.
#'
#' @details
#' For an initiation hazard model, the days are those on which not starting follows the strategy: days
#' `0..H` of a `"neverInitiate"` strategy (`H` the model's horizon) and of a `"notInitiateWithin"`
#' strategy (`H = G`), and the days before `graceStart` of an `"initiateWithin"` strategy. On day `k`,
#' the persons *at risk* are those of the model's fit who are untreated, event-free and under follow-up
#' before the decision of day `k`, weighted by `W(k) = 1 / S(k - 1)`, and the *followers* are those of
#' them who do not start on day `k`, weighted by `W(k + 1) = 1 / S(k)`, where `S` is the model's
#' probability of not starting, along the person's path of covariates. Because the expected value of
#' `1(follow) / (1 - h_k)` given the history is 1, a correct model gives both groups the same weighted
#' mean of every covariate's value `L(k)` in expectation (not by construction: the model's score
#' equations are unweighted and pooled over days). For the natural-grace binary model at `G` of an
#' `"initiateWithin"` strategy (`graceRegime = "naturalGrace"` in [createFitCensoringModelsArgs()], or
#' its hazard model with `initiateWithinModel = "hazard"`), following is starting on day `G`: the persons
#' at risk are all who reach day `G` untreated and under follow-up, weighted by `1 / S(graceStart - 1)` (1
#' with `graceStart = 0`), and the followers those who start on day `G`, also weighted by `1 / p`, `p`
#' their probability of starting on day `G`.
#'
#' For the covariates in a model, the check is of their functional form and of the constancy of their
#' effects over time; for those left out (or penalized), of the imbalance that remains; for censoring
#' models fit without time-varying covariates (`useTimeVaryingCovariates = FALSE`), of the imbalance that
#' models of the baseline covariates leave.
#'
#' The weights are those the models imply, unstabilized and untruncated: this checks the censoring
#' models, not the truncated weights of an analysis (see `shareTruncated` in [computeWeightSummary()]).
#' All time-varying covariates of the data are compared, with their values (lag applied, not normalized)
#' on the first day of each interval of the hazard model; with intervals longer than one day, "days" are
#' the model's intervals, person-days are person-intervals, and an interval belongs to the band that
#' holds its first day (so a band `0..0` can hold an interval of days `0..6`). The persons of a hazard
#' model are those of its fit (a sample with `maxCohortSizeForFitting`); those of the binary model at `G`
#' its whole risk set. Cox hazard models are left out, with a message.
#'
#' @param censoringModels       An object of class `CcwCensoringModels` as created by
#'                              [fitCensoringModels()].
#' @param cloneCensorWeightData The object of type [CloneCensorWeightData] the censoring models were fit
#'                              on, with time-varying covariates.
#' @param dayBandStarts         The first days of the bands of days over which the persons are pooled
#'                              (each band runs through the day before the next start, the last through
#'                              the model's last day; days before the first start are left out), or
#'                              `NULL`: each day of the strategy's grace period (days `0..G`), then bands
#'                              of 30 days (from day 0 for a strategy without a grace period).
#'
#' @return
#' A tibble of class `CcwTimeVaryingBalance` with one row per strategy, model (`"hazard"`, or `"binary"`
#' for the binary model at `G`), band of days (`dayBandStart`, `dayBandEnd`) and time-varying covariate
#' (`covariateId`) that is not zero for everyone at risk in the band: the distinct persons at risk and
#' following (`personsAtRisk`, `personsFollowers`), their person-days (`personDaysAtRisk`,
#' `personDaysFollowers`), the distinct persons at risk and following whose covariate is not zero on at
#' least one of their person-days in the band (`personsNonZeroAtRisk`, `personsNonZeroFollowers`; one
#' person can carry a mean over person-days, so [exportToCsv()] censors the means of a group with fewer
#' than `minCellCount` of them), the means of the covariate before (unweighted) and after weighting
#' (`meanBeforeAtRisk`, `meanBeforeFollowers`, `meanAfterAtRisk`, `meanAfterFollowers`) and the
#' standardized differences of the means of the followers and those at risk (`stdDiffBefore`,
#' `stdDiffAfter`: the difference divided by the square root of the average of the two variances, `NA`
#' when both are 0). The attribute `strategyLabels` holds the strategy labels.
#'
#' @examples
#' data <- simulateCloneCensorWeightData(
#'   n = 500, maxDays = 30, graceEnd = 7, seed = 1,
#'   timeVaryingConfounder = list(onsetHazard = 0.05, initiationCoefficient = -1, outcomeCoefficient = 1)
#' )
#' population <- createStudyPopulation(
#'   cloneCensorWeightData = data,
#'   outcomeId = 3,
#'   createStudyPopulationArgs = CohortMethod::createCreateStudyPopulationArgs(
#'     riskWindowEnd = 30,
#'     endAnchor = "cohort start"
#'   )
#' )
#' clones <- createClones(population, data, createCreateClonesArgs(strategies = list(
#'   createTreatmentStrategy(1, "Initiate within 7 days", "initiateWithin", graceEnd = 7),
#'   createTreatmentStrategy(2, "Never initiate", "neverInitiate")
#' )))
#' censoringModels <- fitCensoringModels(
#'   clones = clones,
#'   cloneCensorWeightData = data,
#'   fitCensoringModelsArgs = createFitCensoringModelsArgs(
#'     prior = Cyclops::createPrior("laplace", exclude = c(0), variance = 1),
#'     graceRegime = "naturalGrace",
#'     useTimeVaryingCovariates = TRUE
#'   )
#' )
#' balance <- computeTimeVaryingBalance(censoringModels, data)
#' balance
#' close(clones)
#' close(data)
#'
#' @export
computeTimeVaryingBalance <- function(censoringModels, cloneCensorWeightData, dayBandStarts = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  checkmate::assertClass(censoringModels, "CcwCensoringModels", add = errorMessages)
  .assertCloneCensorWeightData(cloneCensorWeightData, add = errorMessages)
  checkmate::assertIntegerish(dayBandStarts, lower = 0, any.missing = FALSE, min.len = 1, sorted = TRUE, unique = TRUE, null.ok = TRUE, add = errorMessages)
  checkmate::reportAssertions(collection = errorMessages)
  if (!"timeVaryingCovariates" %in% names(cloneCensorWeightData)) {
    stop("The data have no time-varying covariates: extract them with timeVaryingCovariateSettings in createGetDbCloneCensorWeightDataArgs()")
  }
  strategies <- attr(censoringModels, "metaData")$strategies
  ref <- cloneCensorWeightData$timeVaryingCovariateRef |>
    select("covariateId", "transform") |>
    collect()
  ref <- ref[order(ref$covariateId), , drop = FALSE]
  rows <- list()
  # The rows of each hazard model and window, computed once (strategies can share a model):
  computed <- list()
  for (strategyId in seq_along(strategies)) {
    strategy <- strategies[[strategyId]]
    model <- censoringModels[[strategyId]]
    graceStart <- if (is.null(strategy$graceStart)) 0L else as.integer(strategy$graceStart)
    # The hazard model of the days on which not starting follows the strategy, and its last such day:
    hazardModel <- NULL
    if (strategy$type != "initiateWithin") {
      hazardModel <- model
      windowEnd <- as.integer(model$horizon)
    } else if (graceStart > 0) {
      hazardModel <- if (model$kind == "hazard") model else model$early
      windowEnd <- graceStart - 1L
    }
    if (!is.null(hazardModel) && hazardModel$modelType == "cox") {
      message(sprintf("computeTimeVaryingBalance() leaves out the Cox initiation hazard model of strategy %d", strategyId))
    } else if (!is.null(hazardModel)) {
      starts <- if (is.null(dayBandStarts)) .defaultDayBandStarts(strategy$graceEnd, windowEnd) else dayBandStarts
      key <- list(hazardModel[c("coefficients", "predictions", "intervals", "interactions", "timeVarying")], windowEnd, starts)
      same <- which(vapply(computed, function(entry) identical(entry$key, key), logical(1)))
      if (length(same) == 0) {
        computed[[length(computed) + 1]] <- list(key = key, rows = .hazardTimeVaryingBalance(hazardModel, windowEnd, starts, cloneCensorWeightData, ref))
        same <- length(computed)
      }
      rows[[length(rows) + 1]] <- dplyr::mutate(computed[[same[1]]]$rows, strategyId = as.integer(strategyId), model = "hazard", .before = 1)
    }
    if (strategy$type == "initiateWithin" && identical(model$graceRegime, "naturalGrace")) {
      graceEnd <- as.integer(strategy$graceEnd)
      if (is.null(dayBandStarts) || any(dayBandStarts <= graceEnd)) {
        rows[[length(rows) + 1]] <- dplyr::mutate(.naturalGraceTimeVaryingBalance(model, graceStart, graceEnd, cloneCensorWeightData, ref), strategyId = as.integer(strategyId), model = model$kind, .before = 1)
      }
    }
  }
  balance <- dplyr::bind_rows(c(list(.emptyTimeVaryingBalance()), rows))
  attr(balance, "strategyLabels") <- vapply(strategies, function(strategy) as.character(strategy$label), character(1))
  class(balance) <- c("CcwTimeVaryingBalance", class(balance))
  return(balance)
}

.emptyTimeVaryingBalance <- function() {
  return(tibble(
    strategyId = integer(0), model = character(0), dayBandStart = integer(0), dayBandEnd = integer(0), covariateId = numeric(0),
    personsAtRisk = integer(0), personsFollowers = integer(0), personDaysAtRisk = numeric(0), personDaysFollowers = numeric(0),
    personsNonZeroAtRisk = integer(0), personsNonZeroFollowers = integer(0),
    meanBeforeAtRisk = numeric(0), meanBeforeFollowers = numeric(0), meanAfterAtRisk = numeric(0), meanAfterFollowers = numeric(0),
    stdDiffBefore = numeric(0), stdDiffAfter = numeric(0)
  ))
}

# The balance rows of a pooled logistic hazard model on the intervals that start on days 0..windowEnd,
# pooled over the day bands that start on `dayBandStarts` (computeTimeVaryingBalance()), over its fit
# sample in blocks of `blockSize` persons. Each person's weights W(k) and W(k + 1) on the intervals of a
# block are a persons x intervals matrix, and their cumulative sums give the weighted sums of each
# episode of a covariate (value v on intervals a..b) in a band from two entries, so the cost is
# O(person-intervals + episodes), never person-intervals x covariates.
.hazardTimeVaryingBalance <- function(model, windowEnd, dayBandStarts, cloneCensorWeightData, ref, blockSize = 10000) {
  fit <- model$predictions[model$predictions$inFit, , drop = FALSE]
  intervalLength <- as.integer(model$timeBasis$intervalLength)
  nIntervals <- sum(model$intervals$startDay <= windowEnd)
  intervals <- seq_len(nIntervals) - 1L
  modelLastInterval <- as.integer(fit$lastDay %/% intervalLength)
  # A person at risk after the window follows the strategy through it:
  lastInterval <- pmin(modelLastInterval, nIntervals - 1L)
  initiates <- fit$y == 1 & modelLastInterval < nIntervals
  bands <- .intervalBands(dayBandStarts, model$intervals$startDay[seq_len(nIntervals)], windowEnd)
  bandIds <- which(!is.na(bands$firstInterval))
  if (length(bandIds) == 0) {
    return(.emptyTimeVaryingBalance()[, -(1:2)])
  }
  linearPredictorOf <- .hazardLinearPredictorFunction(model, fit$rowId, seq_len(nIntervals))
  episodes <- .mapTimeVaryingCovariatesToTibble(tibble(rowId = fit$rowId, lastInterval = lastInterval), cloneCensorWeightData, ref, intervalLength)
  episodes <- episodes[episodes$covariateValue != 0, , drop = FALSE]
  episodes$person <- match(episodes$rowId, fit$rowId)
  episodes$fromInterval <- pmax(episodes$fromInterval, min(bands$firstInterval[bandIds]))
  episodes <- episodes[episodes$fromInterval <= episodes$toInterval, , drop = FALSE]
  # Per band: persons and person-intervals at risk and following, and the sums of their weights:
  totals <- matrix(0, length(bands$start), 6, dimnames = list(NULL, c("personsAtRisk", "personsFollowers", "personDaysAtRisk", "personDaysFollowers", "weightAtRisk", "weightFollowers")))
  sums <- list()
  cumulate <- function(m) {
    for (k in seq_len(ncol(m))[-1]) {
      m[, k] <- m[, k - 1] + m[, k]
    }
    return(cbind(0, m))
  }
  blocks <- split(seq_len(nrow(fit)), (seq_len(nrow(fit)) - 1L) %/% blockSize)
  # The episodes of each block, split once (by the block's index, as the codes of a factor with a level
  # per block):
  blockOf <- structure(as.integer((episodes$person - 1L) %/% blockSize) + 1L, levels = as.character(seq_along(blocks)), class = "factor")
  blockEpisodeRows <- split(seq_len(nrow(episodes)), blockOf)
  for (blockIndex in seq_along(blocks)) {
    block <- blocks[[blockIndex]]
    eta <- linearPredictorOf(block)
    # log S(k) through each interval, along the person's path (log(1 - expit(eta)) = -log(1 + exp(eta)),
    # and -eta for eta > 30):
    logOnePlus <- log1p(exp(eta))
    large <- which(eta > 30)
    logOnePlus[large] <- eta[large]
    rm(eta)
    logSurvival <- cumulate(-logOnePlus)[, -1, drop = FALSE]
    rm(logOnePlus)
    atRisk <- outer(lastInterval[block], intervals, ">=")
    follows <- atRisk & !(outer(modelLastInterval[block], intervals, "==") & initiates[block])
    weightFollowers <- exp(-logSurvival)
    weightAtRisk <- cbind(1, weightFollowers[, -nIntervals, drop = FALSE])
    weightAtRisk[!atRisk] <- 0
    weightFollowers[!follows] <- 0
    cumulativeAtRisk <- cumulate(weightAtRisk)
    cumulativeFollowers <- cumulate(weightFollowers)
    cumulativeFollowing <- cumulate(follows + 0)
    blockLast <- lastInterval[block]
    for (band in bandIds) {
      first <- bands$firstInterval[band]
      last <- bands$lastInterval[band]
      following <- cumulativeFollowing[, last + 2L] - cumulativeFollowing[, first + 1L]
      totals[band, ] <- totals[band, ] + c(
        sum(blockLast >= first),
        sum(following > 0),
        sum(pmax(0L, pmin(blockLast, last) - first + 1L)),
        sum(following),
        sum(cumulativeAtRisk[, last + 2L] - cumulativeAtRisk[, first + 1L]),
        sum(cumulativeFollowers[, last + 2L] - cumulativeFollowers[, first + 1L])
      )
    }
    blockEpisodes <- episodes[blockEpisodeRows[[blockIndex]], , drop = FALSE]
    if (nrow(blockEpisodes) == 0) {
      next
    }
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
    difference <- function(cumulative) cumulative[cbind(personOf, hi + 2L)] - cumulative[cbind(personOf, lo + 1L)]
    value <- blockEpisodes$covariateValue[episode]
    atRiskDays <- hi - lo + 1
    followingDays <- difference(cumulativeFollowing)
    atRiskWeight <- difference(cumulativeAtRisk)
    followersWeight <- difference(cumulativeFollowers)
    # Each person counts once per band and covariate among those with the covariate non-zero on a day at
    # risk (every pair has one), and on a day of following the strategy (a person's episodes of a
    # covariate can share a band):
    pair <- ((pairBand - 1) * nrow(ref) + match(blockEpisodes$covariateId[episode], ref$covariateId) - 1) * length(block) + personOf
    following <- followingDays > 0
    firstFollowing <- numeric(length(pair))
    firstFollowing[following] <- !duplicated(pair[following])
    # Summed per band and covariate within the block (persons do not cross blocks), so that what is kept
    # does not grow with the episodes:
    group <- (as.integer(pairBand) - 1L) * nrow(ref) + match(blockEpisodes$covariateId[episode], ref$covariateId)
    sums[[length(sums) + 1]] <- rowsum(cbind(
      s1 = value * atRiskDays,
      s2 = value^2 * atRiskDays,
      f1 = value * followingDays,
      f2 = value^2 * followingDays,
      ws1 = value * atRiskWeight,
      ws2 = value^2 * atRiskWeight,
      wf1 = value * followersWeight,
      wf2 = value^2 * followersWeight,
      nonZeroAtRisk = as.numeric(!duplicated(pair)),
      nonZeroFollowers = firstFollowing
    ), group, reorder = FALSE)
  }
  sums <- do.call(rbind, sums)
  if (is.null(sums) || nrow(sums) == 0) {
    return(.emptyTimeVaryingBalance()[, -(1:2)])
  }
  total <- rowsum(sums, as.integer(rownames(sums)), reorder = FALSE)
  group <- as.integer(rownames(total))
  band <- (group - 1L) %/% nrow(ref) + 1L
  rows <- .timeVaryingBalanceRows(
    total,
    totals[band, , drop = FALSE],
    tibble(dayBandStart = bands$start[band], dayBandEnd = bands$end[band], covariateId = as.numeric(ref$covariateId[(group - 1L) %% nrow(ref) + 1L]))
  )
  return(rows[order(rows$dayBandStart, rows$covariateId), , drop = FALSE])
}

# The balance rows of the natural-grace model at G of an initiateWithin strategy (computeTimeVaryingBalance()):
# the persons who reach day G untreated (the risk set of the binary model, or the persons of the hazard
# model at risk on day G) and those of them who start on day G.
.naturalGraceTimeVaryingBalance <- function(model, graceStart, graceEnd, cloneCensorWeightData, ref) {
  if (model$kind == "binary") {
    persons <- model$predictions
    p <- persons$propensityScore
  } else {
    persons <- model$predictions[model$predictions$lastDay == graceEnd, , drop = FALSE]
    p <- .hazardStartProbability(model, persons$rowId, graceEnd, graceEnd)
  }
  early <- rep(1, nrow(persons))
  if (graceStart > 0) {
    early <- .computeHazardSurvival(if (model$kind == "hazard") model else model$early, persons$rowId, graceStart - 1L)
  }
  weightAtRisk <- 1 / early
  starts <- persons$y == 1
  weightFollowers <- ifelse(starts, weightAtRisk / p, 0)
  values <- .timeVaryingValuesOnDay(cloneCensorWeightData, ref, persons$rowId, graceEnd)
  if (nrow(values) == 0) {
    return(.emptyTimeVaryingBalance()[, -(1:2)])
  }
  person <- match(values$rowId, persons$rowId)
  value <- values$covariateValue
  covariate <- factor(values$covariateId, levels = sort(unique(values$covariateId)))
  total <- function(x) as.vector(tapply(x, covariate, sum, default = 0))
  # The persons with the covariate non-zero, each once:
  nonZero <- value != 0 & !duplicated((as.integer(covariate) - 1) * nrow(persons) + person)
  sums <- cbind(
    s1 = total(value),
    s2 = total(value^2),
    f1 = total(value * starts[person]),
    f2 = total(value^2 * starts[person]),
    ws1 = total(value * weightAtRisk[person]),
    ws2 = total(value^2 * weightAtRisk[person]),
    wf1 = total(value * weightFollowers[person]),
    wf2 = total(value^2 * weightFollowers[person]),
    nonZeroAtRisk = total(nonZero),
    nonZeroFollowers = total(nonZero & starts[person])
  )
  totals <- c(personsAtRisk = nrow(persons), personsFollowers = sum(starts), personDaysAtRisk = nrow(persons), personDaysFollowers = sum(starts), weightAtRisk = sum(weightAtRisk), weightFollowers = sum(weightFollowers))
  return(.timeVaryingBalanceRows(
    sums,
    matrix(totals, nrow = nrow(sums), ncol = length(totals), byrow = TRUE, dimnames = list(NULL, names(totals))),
    tibble(dayBandStart = rep(graceEnd, nrow(sums)), dayBandEnd = rep(graceEnd, nrow(sums)), covariateId = as.numeric(levels(covariate)))
  ))
}

# The balance rows from the sums of each covariate's values (s1, s2 at risk, f1, f2 following; ws1, ws2,
# wf1, wf2 weighted), the persons with it non-zero (nonZeroAtRisk, nonZeroFollowers) and the totals of
# their band (personsAtRisk, personsFollowers, personDaysAtRisk, personDaysFollowers, weightAtRisk,
# weightFollowers), with the columns of `keys`.
.timeVaryingBalanceRows <- function(sums, totals, keys) {
  mean <- function(sum, n) as.vector(ifelse(n > 0, sum / n, NA_real_))
  variance <- function(sumSquares, sum, n) pmax(0, mean(sumSquares, n) - mean(sum, n)^2)
  stdDiff <- function(meanFollowers, meanAtRisk, varianceFollowers, varianceAtRisk) {
    sd <- sqrt((varianceFollowers + varianceAtRisk) / 2)
    return(ifelse(sd > 0, (meanFollowers - meanAtRisk) / sd, NA_real_))
  }
  meanBeforeAtRisk <- mean(sums[, "s1"], totals[, "personDaysAtRisk"])
  meanBeforeFollowers <- mean(sums[, "f1"], totals[, "personDaysFollowers"])
  meanAfterAtRisk <- mean(sums[, "ws1"], totals[, "weightAtRisk"])
  meanAfterFollowers <- mean(sums[, "wf1"], totals[, "weightFollowers"])
  return(dplyr::bind_cols(keys, tibble(
    personsAtRisk = as.vector(as.integer(totals[, "personsAtRisk"])),
    personsFollowers = as.vector(as.integer(totals[, "personsFollowers"])),
    personDaysAtRisk = as.vector(as.numeric(totals[, "personDaysAtRisk"])),
    personDaysFollowers = as.vector(as.numeric(totals[, "personDaysFollowers"])),
    personsNonZeroAtRisk = as.vector(as.integer(sums[, "nonZeroAtRisk"])),
    personsNonZeroFollowers = as.vector(as.integer(sums[, "nonZeroFollowers"])),
    meanBeforeAtRisk = meanBeforeAtRisk,
    meanBeforeFollowers = meanBeforeFollowers,
    meanAfterAtRisk = meanAfterAtRisk,
    meanAfterFollowers = meanAfterFollowers,
    stdDiffBefore = stdDiff(
      meanBeforeFollowers, meanBeforeAtRisk,
      variance(sums[, "f2"], sums[, "f1"], totals[, "personDaysFollowers"]), variance(sums[, "s2"], sums[, "s1"], totals[, "personDaysAtRisk"])
    ),
    stdDiffAfter = stdDiff(
      meanAfterFollowers, meanAfterAtRisk,
      variance(sums[, "wf2"], sums[, "wf1"], totals[, "weightFollowers"]), variance(sums[, "ws2"], sums[, "ws1"], totals[, "weightAtRisk"])
    )
  )))
}

#' @export
print.CcwTimeVaryingBalance <- function(x, ...) {
  writeLines("Balance of the time-varying covariates across each day's censoring decision (followers vs persons at risk, model-implied weights)")
  .printTimeVaryingBalanceSummary(x)
  writeLines("")
  NextMethod()
  invisible(x)
}

# The largest absolute standardized difference per strategy and model (and value of
# useTimeVaryingCovariates, in computeCcwDiagnostics()), before and after weighting.
.printTimeVaryingBalanceSummary <- function(balance) {
  data <- as.data.frame(balance)
  if (nrow(data) == 0) {
    writeLines("No time-varying covariate is non-zero for the persons at risk of a censoring model")
    return(invisible(NULL))
  }
  keys <- intersect(c("useTimeVaryingCovariates", "strategyId", "model"), colnames(data))
  largest <- function(x) if (all(is.na(x))) NA_real_ else max(abs(x), na.rm = TRUE)
  summary <- do.call(rbind, lapply(split(data, data[keys], drop = TRUE), function(d) {
    cbind(d[1, keys, drop = FALSE], maxAbsStdDiffBefore = largest(d$stdDiffBefore), maxAbsStdDiffAfter = largest(d$stdDiffAfter))
  }))
  summary <- summary[do.call(order, unname(as.list(summary[keys]))), , drop = FALSE]
  writeLines("Time-varying covariates, largest absolute standardized difference (followers vs at risk) before and after weighting:")
  print(summary, row.names = FALSE, digits = 3)
  invisible(NULL)
}

# Weights -----------------------------------------------------------------------------------------

#' Summarize the censoring weights on both scales, before and after truncation
#'
#' @description
#' Summarizes, per strategy, scale (stabilized and unstabilized), truncation (before and after) and
#' band of days, the weights `W(d)` of the clones under follow-up on the days of the band: quantiles,
#' maximum, mean, effective sample size, the share truncated, and the cap.
#'
#' @details
#' The weight of a clone on a day is evaluated as in [computeWeightDistribution()], exactly, from the
#' censoring models stored in the weighted clones, on both scales: the scale of the weights of
#' [computeCensoringWeights()] (`stabilized` in [createComputeWeightsArgs()]) and the other one. After
#' truncation, the weights on the scale of [computeCensoringWeights()] are capped at its cap, and those
#' on the other scale at their own cap with `truncateMsmWeights = TRUE`, or are formed from the
#' truncated weights with `truncateMsmWeights = FALSE` (`cap` is then `NA`, and `maxWeight` is the
#' effective cap). The Cox and pooled logistic outcome models use the weights after truncation on the
#' scale of `msmWeights` in [createFitOutcomeModelArgs()]; the Kaplan-Meier and Aalen-Johansen risks use
#' those on the scale of [computeCensoringWeights()].
#'
#' The statistics of a band pool the clone-days of the evaluated days in it (each clone counts once per
#' day). The mean of the stabilized weights should be close to 1 on every day. The effective sample
#' size, `sum(w)^2 / sum(w^2)`, is computed per day and averaged over the band's days;
#' `effectiveSampleShare` is the average of its ratio to the number of clones. `shareTruncated` is the
#' share of the clone-days whose weight truncation lowered.
#'
#' @param weightedClones An object of type [CcwClones] as returned by [computeCensoringWeights()].
#' @param days           The days (since index) at which the weights are evaluated. If `NULL`, the
#'                       last days of all segments (the days at which the outcome models use the
#'                       weights), as in [computeWeightDistribution()].
#' @param dayBandStarts  The first days of the bands. If `NULL`, the grace periods (from day 0), the day
#'                       after them (`tau + 1`, where `tau` is the largest `graceEnd`, the day of
#'                       [computeCovariateBalance()]) and the days after that; without a grace period,
#'                       one band.
#'
#' @return
#' A tibble of class `CcwWeightSummary` with columns `strategyId`, `scale` (`"stabilized"` or
#' `"unstabilized"`), `truncation` (`"before"` or `"after"`), `dayBand` (a label), `bandStart`,
#' `cloneDays`, `days`, `meanWeight`, `minWeight`, `p25Weight`, `medianWeight`, `p75Weight`,
#' `p95Weight`, `p99Weight`, `maxWeight`, `effectiveSampleSize`, `effectiveSampleShare`,
#' `shareTruncated` (`NA` before truncation) and `cap` (the cap on that scale; `NA` before truncation and
#' for a scale not truncated on its own scale). Attributes: `strategyLabels`, `stabilized` (the scale
#' of the weights of [computeCensoringWeights()]) and `truncateMsmWeights`.
#'
#' @example inst/examples/clones.R
#' @example inst/examples/weightedClones.R
#' @examples
#' weightSummary <- computeWeightSummary(weightedClones)
#' weightSummary
#' close(weightedClones)
#' close(clones)
#' close(data)
#'
#' @export
computeWeightSummary <- function(weightedClones, days = NULL, dayBandStarts = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  .assertCcwClones(weightedClones, weighted = TRUE, add = errorMessages)
  checkmate::assertIntegerish(days, any.missing = FALSE, null.ok = TRUE, add = errorMessages)
  checkmate::assertIntegerish(dayBandStarts, any.missing = FALSE, min.len = 1, null.ok = TRUE, add = errorMessages)
  checkmate::reportAssertions(collection = errorMessages)
  metaData <- attr(weightedClones, "metaData")
  graceEnds <- unlist(lapply(metaData$strategies, function(strategy) strategy$graceEnd))
  if (is.null(dayBandStarts)) {
    dayBandStarts <- if (length(graceEnds) == 0) 0L else c(0L, max(graceEnds) + 1L, max(graceEnds) + 2L)
  }
  dayBandStarts <- sort(unique(as.integer(dayBandStarts)))
  on.exit({
    .dropTables(weightedClones, "ccwD")
    .dropTables(weightedClones, "ccwW")
  })
  # The clone-days as ranges of days with the same weight (one per clone once the weight no longer
  # changes), each counting its days, so the statistics are those of the clone-days without making one
  # row per clone-day:
  .createCloneDayTables(weightedClones, days, ranges = TRUE)
  weightedClones$ccwDBands <- tibble(
    bandStart = dayBandStarts,
    bandEnd = c(dayBandStarts[-1] - 1L, NA_integer_)
  )
  stabilized <- metaData$weights$stabilized
  truncateMsmWeights <- isTRUE(metaData$weights$truncateMsmWeights)
  weight <- .weightSql(stabilized)
  otherWeight <- .weightSql(!stabilized)
  truncated <- .truncatedWeightSql(weight)
  otherTruncated <- if (truncateMsmWeights) {
    .truncatedWeightSql(otherWeight, "ccwWOtherCaps")
  } else {
    sprintf("(%s) %s ccwWSurvival.numeratorSurvival", truncated, if (stabilized) "/" else "*")
  }
  # The weights of the ranges in each band: a range of one day in the band of its day, and a longer one
  # split at the band starts, with the days of ccwDDays of each part:
  weights <- sprintf("%s AS weightBefore,
      %s AS weightAfter,
      %s AS otherBefore,
      %s AS otherAfter", weight, truncated, otherWeight, otherTruncated)
  survivalJoin <- "INNER JOIN ccwWSurvival
      ON ccwDCloneDays.strategyId = ccwWSurvival.strategyId
        AND ccwDCloneDays.rowId = ccwWSurvival.rowId
        AND ccwDCloneDays.evalDay = ccwWSurvival.evalDay"
  capJoins <- "LEFT JOIN ccwWCaps
      ON ccwDCloneDays.strategyId = ccwWCaps.strategyId
    LEFT JOIN ccwWOtherCaps
      ON ccwDCloneDays.strategyId = ccwWOtherCaps.strategyId"
  .andromedaExecute(weightedClones, sprintf("
    CREATE TABLE ccwDWeights AS
    SELECT ccwDCloneDays.strategyId,
      ccwDBands.bandStart,
      ccwDCloneDays.lo,
      ccwDCloneDays.hi,
      ccwDCloneDays.n,
      ccwDCloneDays.ranged,
      %1$s
    FROM ccwDCloneDays
    %2$s
    INNER JOIN ccwDBands
      ON ccwDCloneDays.lo >= ccwDBands.bandStart
        AND (ccwDBands.bandEnd IS NULL OR ccwDCloneDays.lo <= ccwDBands.bandEnd)
    %3$s
    WHERE NOT ccwDCloneDays.ranged
    UNION ALL
    SELECT ccwDCloneDays.strategyId,
      ccwDBands.bandStart,
      GREATEST(ccwDCloneDays.lo, ccwDBands.bandStart) AS lo,
      LEAST(ccwDCloneDays.hi, COALESCE(ccwDBands.bandEnd, ccwDCloneDays.hi)) AS hi,
      CAST(hiCalendar.cum - loCalendar.cum AS BIGINT) AS n,
      ccwDCloneDays.ranged,
      %1$s
    FROM ccwDCloneDays
    %2$s
    INNER JOIN ccwDBands
      ON ccwDCloneDays.hi >= ccwDBands.bandStart
        AND (ccwDBands.bandEnd IS NULL OR ccwDCloneDays.lo <= ccwDBands.bandEnd)
    INNER JOIN ccwDCalendar hiCalendar
      ON hiCalendar.day = LEAST(ccwDCloneDays.hi, COALESCE(ccwDBands.bandEnd, ccwDCloneDays.hi))
    INNER JOIN ccwDCalendar loCalendar
      ON loCalendar.day = GREATEST(ccwDCloneDays.lo, ccwDBands.bandStart) - 1
    %3$s
    WHERE ccwDCloneDays.ranged
      AND hiCalendar.cum > loCalendar.cum;", weights, survivalJoin, capJoins))
  .createDailyWeightSums(weightedClones, c("weightBefore", "weightAfter", "otherBefore", "otherAfter"))

  scales <- if (stabilized) c("stabilized", "unstabilized") else c("unstabilized", "stabilized")
  caps <- metaData$weights$caps
  combinations <- list(
    list(scale = scales[1], truncation = "before", column = "weightBefore", before = NULL, cap = NULL),
    list(scale = scales[1], truncation = "after", column = "weightAfter", before = "weightBefore", cap = caps$cap),
    list(scale = scales[2], truncation = "before", column = "otherBefore", before = NULL, cap = NULL),
    list(scale = scales[2], truncation = "after", column = "otherAfter", before = "otherBefore", cap = if (truncateMsmWeights) caps$otherScaleCap else NULL)
  )
  summary <- dplyr::bind_rows(lapply(combinations, function(combination) {
    rows <- .summarizeWeightColumn(weightedClones, combination$column, combination$before)
    rows$scale <- combination$scale
    rows$truncation <- combination$truncation
    rows$cap <- if (is.null(combination$cap)) NA_real_ else as.numeric(combination$cap[match(rows$strategyId, caps$strategyId)])
    rows
  }))
  bandEnds <- c(dayBandStarts[-1] - 1L, max(c(summary$lastDay, dayBandStarts)))
  bandLabels <- ifelse(dayBandStarts == bandEnds, as.character(dayBandStarts), sprintf("%d-%d", dayBandStarts, bandEnds))
  summary$dayBand <- bandLabels[match(summary$bandStart, dayBandStarts)]
  summary <- summary[order(summary$strategyId, match(summary$scale, scales), summary$truncation != "before", summary$bandStart), c(
    "strategyId", "scale", "truncation", "dayBand", "bandStart", "cloneDays", "days", "meanWeight", "minWeight", "p25Weight",
    "medianWeight", "p75Weight", "p95Weight", "p99Weight", "maxWeight", "effectiveSampleSize", "effectiveSampleShare",
    "shareTruncated", "cap"
  )]
  attr(summary, "strategyLabels") <- vapply(metaData$strategies, function(strategy) as.character(strategy$label), character(1))
  attr(summary, "stabilized") <- stabilized
  attr(summary, "truncateMsmWeights") <- truncateMsmWeights
  class(summary) <- c("CcwWeightSummary", class(summary))
  return(summary)
}

# Per strategy and band, the statistics of `column` of ccwDWeights (ranges of `n` clone-days with the
# same weight, .createCloneDayRanges()) over its clone-days, with the share of clone-days whose weight
# is below `before` (the column before truncation; NULL: NA), and the days and effective sample size
# from ccwDDailySums (.createDailyWeightSums()).
.summarizeWeightColumn <- function(clones, column, before) {
  shareTruncated <- if (is.null(before)) "CAST(NULL AS DOUBLE)" else sprintf("CAST(SUM(CASE WHEN %s > %s * (1 + 1e-9) THEN n ELSE 0 END) AS DOUBLE) / SUM(n)", before, column)
  statistics <- .andromedaSql(clones, sprintf("
    SELECT strategyId,
      bandStart,
      CAST(SUM(n) AS BIGINT) AS cloneDays,
      fsum(n * %1$s) / SUM(n) AS meanWeight,
      MIN(%1$s) AS minWeight,
      MAX(%1$s) AS maxWeight,
      %2$s AS shareTruncated
    FROM ccwDWeights
    GROUP BY strategyId,
      bandStart;", column, shareTruncated))
  quantiles <- .weightQuantiles(clones, column, c(p25Weight = 0.25, medianWeight = 0.5, p75Weight = 0.75, p95Weight = 0.95, p99Weight = 0.99))
  effective <- .andromedaSql(clones, sprintf("
    SELECT strategyId,
      bandStart,
      COUNT(*) AS days,
      MAX(day) AS lastDay,
      AVG(POWER(s1_%1$s, 2) / s2_%1$s) AS effectiveSampleSize,
      AVG(POWER(s1_%1$s, 2) / s2_%1$s / n) AS effectiveSampleShare
    FROM ccwDDailySums
    GROUP BY strategyId,
      bandStart;", column))
  statistics$strategyId <- as.integer(statistics$strategyId)
  statistics$bandStart <- as.integer(statistics$bandStart)
  effective$strategyId <- as.integer(effective$strategyId)
  effective$bandStart <- as.integer(effective$bandStart)
  statistics <- statistics |>
    dplyr::left_join(quantiles, by = c("strategyId", "bandStart")) |>
    dplyr::left_join(effective, by = c("strategyId", "bandStart"))
  statistics$cloneDays <- as.integer(statistics$cloneDays)
  statistics$days <- as.integer(statistics$days)
  statistics$lastDay <- as.integer(statistics$lastDay)
  statistics$shareTruncated <- as.numeric(statistics$shareTruncated)
  return(dplyr::as_tibble(statistics))
}

# Per strategy and band, the quantile_cont() of `column` of ccwDWeights over its clone-days at the
# `probabilities` (named by their columns), from the number of clone-days of each distinct value: the
# values at the positions below and above (N - 1) p are found from the cumulative counts, and when they
# differ in position, quantile_cont() of those two values at the fraction of (N - 1) p interpolates them,
# so the result is that of quantile_cont() on one row per clone-day.
.weightQuantiles <- function(clones, column, probabilities) {
  values <- .andromedaSql(clones, sprintf("
    SELECT strategyId,
      bandStart,
      %1$s AS value,
      CAST(SUM(n) AS DOUBLE) AS n
    FROM ccwDWeights
    WHERE %1$s IS NOT NULL
    GROUP BY strategyId,
      bandStart,
      %1$s
    ORDER BY strategyId,
      bandStart,
      value;", column))
  group <- paste(values$strategyId, values$bandStart)
  groups <- split(seq_len(nrow(values)), factor(group, levels = unique(group)))
  result <- tibble(
    strategyId = as.integer(values$strategyId[vapply(groups, function(rows) rows[1], integer(1))]),
    bandStart = as.integer(values$bandStart[vapply(groups, function(rows) rows[1], integer(1))])
  )
  # One row per group and probability (probabilities vary fastest):
  quantiles <- dplyr::bind_rows(lapply(groups, function(rows) {
    cumulative <- cumsum(values$n[rows])
    position <- (cumulative[length(cumulative)] - 1) * unname(probabilities)
    below <- floor(position)
    above <- ceiling(position)
    tibble(
      lo = values$value[rows[findInterval(below, cumulative) + 1L]],
      hi = values$value[rows[findInterval(above, cumulative) + 1L]],
      fraction = position - below,
      interpolate = above > below
    )
  }))
  value <- as.numeric(quantiles$lo)
  interpolate <- which(as.logical(quantiles$interpolate))
  if (length(interpolate) > 0) {
    # quantile_cont() takes a constant fraction, so one query per distinct fraction:
    fractions <- unique(quantiles$fraction[interpolate])
    clones$ccwDQuantilePairs <- tibble(
      id = rep(interpolate, 2),
      fractionId = rep(match(quantiles$fraction[interpolate], fractions), 2),
      value = c(quantiles$lo[interpolate], quantiles$hi[interpolate])
    )
    interpolated <- .andromedaSql(clones, paste(sprintf(
      "SELECT id, quantile_cont(value, CAST('%s' AS DOUBLE)) AS value FROM ccwDQuantilePairs WHERE fractionId = %d GROUP BY id",
      sprintf("%.17g", fractions), seq_along(fractions)
    ), collapse = " UNION ALL "))
    value[interpolated$id] <- interpolated$value
  }
  for (i in seq_along(probabilities)) {
    result[[names(probabilities)[i]]] <- value[seq(i, by = length(probabilities), length.out = nrow(result))]
  }
  return(result)
}

# Creates ccwDDailySums: per strategy, band and day of ccwDDays with clones under follow-up, the number
# of clones `n` and, for each of `columns` of ccwDWeights, the sum of the weights (s1_<column>) and of
# their squares (s2_<column>). The days before a strategy's stableDay (one row per clone-day) are summed
# per day; later days from the starts and ends of the ranges, as running (Kahan) sums over the days.
.createDailyWeightSums <- function(clones, columns) {
  sumsPerDay <- paste(sprintf("SUM(%1$s) AS s1_%1$s, SUM(POWER(%1$s, 2)) AS s2_%1$s", columns), collapse = ", ")
  starts <- paste(sprintf("%1$s AS s1_%1$s, POWER(%1$s, 2) AS s2_%1$s", columns), collapse = ", ")
  ends <- paste(sprintf("-%1$s AS s1_%1$s, -POWER(%1$s, 2) AS s2_%1$s", columns), collapse = ", ")
  changesPerDay <- paste(sprintf("fsum(s1_%1$s) AS s1_%1$s, fsum(s2_%1$s) AS s2_%1$s", columns), collapse = ", ")
  running <- paste(sprintf("fsum(COALESCE(changes.s1_%1$s, 0)) OVER upToDay AS s1_%1$s, fsum(COALESCE(changes.s2_%1$s, 0)) OVER upToDay AS s2_%1$s", columns), collapse = ", ")
  .andromedaExecute(clones, sprintf("
    CREATE TABLE ccwDDailySums AS
    WITH changes AS (
      SELECT strategyId,
        bandStart,
        day,
        SUM(n) AS n,
        %4$s
      FROM (
        SELECT strategyId, bandStart, lo AS day, 1 AS n, %2$s
        FROM ccwDWeights
        WHERE ranged
        UNION ALL
        SELECT strategyId, bandStart, hi + 1 AS day, -1 AS n, %3$s
        FROM ccwDWeights
        WHERE ranged
      ) rangeEnds
      GROUP BY strategyId,
        bandStart,
        day
    ),
    running AS (
      SELECT groups.strategyId,
        groups.bandStart,
        ccwDCalendar.day,
        CAST(SUM(COALESCE(changes.n, 0)) OVER upToDay AS BIGINT) AS n,
        %5$s
      FROM (SELECT DISTINCT strategyId, bandStart FROM changes) groups
      CROSS JOIN ccwDCalendar
      LEFT JOIN changes
        ON groups.strategyId = changes.strategyId
          AND groups.bandStart = changes.bandStart
          AND ccwDCalendar.day = changes.day
      WINDOW upToDay AS (PARTITION BY groups.strategyId, groups.bandStart ORDER BY ccwDCalendar.day ROWS UNBOUNDED PRECEDING)
    )
    SELECT strategyId,
      bandStart,
      lo AS day,
      COUNT(*) AS n,
      %1$s
    FROM ccwDWeights
    WHERE NOT ranged
    GROUP BY strategyId,
      bandStart,
      lo
    UNION ALL
    SELECT running.strategyId,
      running.bandStart,
      running.day,
      running.n,
      %6$s
    FROM running
    INNER JOIN ccwDDays
      ON running.day = ccwDDays.day
    WHERE running.n > 0;", sumsPerDay, starts, ends, changesPerDay, running, paste(sprintf("running.s1_%1$s, running.s2_%1$s", columns), collapse = ", ")))
  invisible(NULL)
}

#' @export
print.CcwWeightSummary <- function(x, ...) {
  writeLines(sprintf(
    "Weights per strategy, scale and band of days (weights of computeCensoringWeights(): %s; other scale truncated on its own scale: %s)",
    if (isTRUE(attr(x, "stabilized"))) "stabilized" else "unstabilized",
    if (isTRUE(attr(x, "truncateMsmWeights"))) "yes" else "no"
  ))
  NextMethod()
  invisible(x)
}

#' Plot the summary of the censoring weights
#'
#' @description
#' Plots, per strategy and scale, the median, 99th percentile and maximum weight in each band of days,
#' before and after truncation (log scale). Requires the `ggplot2` package.
#'
#' @param weightSummary A tibble as created by [computeWeightSummary()].
#' @param labels        The labels of strategies 1 (target) and 2 (comparator). If `NULL`, the
#'                      `strategyLabels` attribute of `weightSummary` is used.
#' @param fileName      Name of the file where the plot should be saved, for example 'plot.png'. See
#'                      [ggplot2::ggsave()] for supported file formats. If `NULL`, the plot is not
#'                      saved.
#'
#' @return
#' A ggplot object. Use the [ggplot2::ggsave()] function to save to file in a different format.
#'
#' @examples
#' weightSummary <- data.frame(
#'   strategyId = rep(1:2, each = 4),
#'   scale = rep(c("stabilized", "unstabilized"), each = 2, times = 2),
#'   truncation = rep(c("before", "after"), 4),
#'   dayBand = "8-60",
#'   bandStart = 8,
#'   medianWeight = c(1, 1, 2, 2, 1, 1, 1.5, 1.5),
#'   p99Weight = c(4, 3, 9, 7, 3, 3, 5, 4),
#'   maxWeight = c(9, 3, 20, 7, 6, 3, 9, 4)
#' )
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plotWeightSummary(weightSummary)
#' }
#'
#' @export
plotWeightSummary <- function(weightSummary, labels = NULL, fileName = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  checkmate::assertDataFrame(weightSummary, add = errorMessages)
  checkmate::assertNames(colnames(weightSummary), must.include = c("strategyId", "scale", "truncation", "dayBand", "bandStart", "medianWeight", "p99Weight", "maxWeight"), add = errorMessages)
  checkmate::assertCharacter(labels, len = 2, any.missing = FALSE, null.ok = TRUE, add = errorMessages)
  checkmate::assertCharacter(fileName, len = 1, null.ok = TRUE, add = errorMessages)
  checkmate::reportAssertions(collection = errorMessages)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("The ggplot2 package is required to plot the weight summary. Please install it.")
  }
  labels <- .strategyLabels(labels, weightSummary)
  data <- as.data.frame(weightSummary)
  bands <- unique(data$dayBand[order(data$bandStart)])
  statistics <- c(medianWeight = "Median", p99Weight = "99th percentile", maxWeight = "Maximum")
  long <- data.frame(
    strategy = factor(rep(labels[data$strategyId], length(statistics)), levels = labels),
    scale = rep(data$scale, length(statistics)),
    truncation = factor(rep(data$truncation, length(statistics)), levels = c("before", "after")),
    dayBand = factor(rep(data$dayBand, length(statistics)), levels = bands),
    statistic = factor(rep(statistics, each = nrow(data)), levels = statistics),
    weight = unlist(data[names(statistics)], use.names = FALSE)
  )
  colors <- c(before = "#eb6834", after = "#2a78d6")
  plot <- ggplot2::ggplot(long, ggplot2::aes(x = .data$dayBand, y = .data$weight, color = .data$truncation, shape = .data$statistic)) +
    ggplot2::geom_point(size = 2.2, position = ggplot2::position_dodge(width = 0.4)) +
    ggplot2::facet_grid(scale ~ strategy) +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::scale_y_log10() +
    ggplot2::labs(x = "Days since index", y = "Weight (log scale)", color = "Truncation", shape = "Statistic") +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank())
  if (!is.null(fileName)) {
    ggplot2::ggsave(fileName, plot, width = 7, height = 5, dpi = 400)
  }
  return(plot)
}

# Sensitivity --------------------------------------------------------------------------------------

#' Refit the analysis under alternative design choices and tabulate the estimates
#'
#' @description
#' Fits the censoring models, the weights and the outcome model under the specified settings and under
#' each variant of them, and returns the estimates side by side. It refits, so it costs up to one
#' analysis per variant; censoring models and weights are shared between variants that do not change
#' them.
#'
#' @details
#' By default the variants change one choice at a time from the specified settings, to each of its
#' other values: `postGraceModel`, `initiateWithinModel`, `graceRegime` and `covariateTimeInteraction`
#' (pooled logistic hazard model only) of [createFitCensoringModelsArgs()] (only when a strategy uses
#' them), `truncateMsmWeights` (with
#' truncation, not for `modelType = "km"`, which does not use the weights on the MSM scale) and the
#' truncation `basis` of [createComputeWeightsArgs()] (with percentile truncation), and `msmWeights` of
#' [createFitOutcomeModelArgs()] (not for `modelType = "km"`). An `initiateWithinModel` or `graceRegime`
#' variant that the pooled logistic hazard model's `intervalLength` does not allow (see
#' [createFitCensoringModelsArgs()]) is left out. When the data have time-varying covariates, the other
#' value of `useTimeVaryingCovariates` is a variant too, unless the censoring models cannot use them (see
#' [createFitCensoringModelsArgs()]), or, to switch them on, the outcome model uses
#' `varianceEstimator = "stackedSandwich"`, which does not support them (left out with a message); the
#' `changes` of an analysis with them on and `graceRegime = "binaryAtG"` (with an `"initiateWithin"`
#' strategy) say that its initiate arm is not adjusted for them after `G`. Pass `variants` for other
#' combinations.
#'
#' `graceRegime` is not a modelling choice: `"binaryAtG"` and `"naturalGrace"` define different
#' `"initiateWithin"` regimes (see [createFitCensoringModelsArgs()]), so their estimates differ when the
#' start day within the grace period changes later risk. A large difference shows that the choice of
#' regime matters for the data at hand, not that one of them is biased.
#'
#' @param clones                 An object of type [CcwClones] as created by `createClones()`.
#' @param cloneCensorWeightData  The object of type [CloneCensorWeightData] the clones were created
#'                               from.
#' @param fitCensoringModelsArgs An object of type `FitCensoringModelsArgs` as created using
#'                               [createFitCensoringModelsArgs()]: the specified settings.
#' @param computeWeightsArgs     An object of type `ComputeWeightsArgs` as created using
#'                               [createComputeWeightsArgs()].
#' @param fitOutcomeModelArgs    An object of type `FitOutcomeModelArgs` as created using
#'                               [createFitOutcomeModelArgs()].
#' @param variants               `NULL` (the default variants, see details), or a named list of
#'                               variants. Each variant is a list with optional elements
#'                               `fitCensoringModelsArgs`, `computeWeightsArgs` and
#'                               `fitOutcomeModelArgs`, each a named list of the settings to change, for
#'                               example `list("binary, no interactions" = list(fitCensoringModelsArgs =
#'                               list(postGraceModel = "binary", covariateTimeInteraction = "none")))`.
#' @param .censoringModelFits    For internal use ([computeCcwDiagnostics()]): `NULL`, or censoring
#'                               models fitted earlier, which are reused instead of refitted.
#' @param .weightedClones        For internal use ([computeCcwDiagnostics()]): `NULL`, or a list of
#'                               weighted clones computed earlier from these clones (each a list with
#'                               the censoring `models`, the `weightsJson` of the `ComputeWeightsArgs`
#'                               as sorted JSON, and the `weightedClones`, which the caller closes),
#'                               which are used instead of weighting the clones again.
#'
#' @return
#' A tibble of class `CcwSensitivity` with columns `variant` (`"specified"` for the specified
#' settings), `changes` (a description of the changed settings) and the columns of the estimates of
#' [fitOutcomeModel()] (`estimand`, `estimate`, `logEstimate`, `seLogEstimate`, `se`, `lb95`, `ub95`,
#' `p`). The attribute `variants` holds the settings of each variant (with `useTimeVaryingCovariates`
#' when the data have time-varying covariates). Each censoring model is fit once
#' and shared by the variants that use it. Variants whose censoring models differ only in the
#' `covariateTimeInteraction` their hazard models record (for example settings whose interaction
#' columns are all left out, see [computeCcwDiagnostics()]) have the same models: with the same weight
#' settings they share their weights, and with the same outcome model settings too, their outcome model.
#'
#' @example inst/examples/clones.R
#' @examples
#' # With the Cox hazard model, which has no covariate-by-time interactions, there are fewer variants
#' # than with the default pooled logistic model. Refitting under each variant still takes about 10
#' # seconds, so this runs only in an interactive session:
#' if (interactive()) {
#'   sensitivity <- computeCcwSensitivity(
#'     clones = clones,
#'     cloneCensorWeightData = data,
#'     fitCensoringModelsArgs = createFitCensoringModelsArgs(
#'       hazardModelType = "cox",
#'       prior = Cyclops::createPrior("laplace", exclude = c(0), variance = 1)
#'     ),
#'     fitOutcomeModelArgs = createFitOutcomeModelArgs(modelType = "km", horizons = 30)
#'   )
#'   sensitivity
#' }
#' close(clones)
#' close(data)
#'
#' @export
computeCcwSensitivity <- function(clones,
                                  cloneCensorWeightData,
                                  fitCensoringModelsArgs = createFitCensoringModelsArgs(),
                                  computeWeightsArgs = createComputeWeightsArgs(),
                                  fitOutcomeModelArgs = createFitOutcomeModelArgs(),
                                  variants = NULL,
                                  .censoringModelFits = NULL,
                                  .weightedClones = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  .assertCcwClones(clones, add = errorMessages)
  .assertCloneCensorWeightData(cloneCensorWeightData, add = errorMessages)
  checkmate::assertR6(fitCensoringModelsArgs, "FitCensoringModelsArgs", add = errorMessages)
  checkmate::assertR6(computeWeightsArgs, "ComputeWeightsArgs", add = errorMessages)
  checkmate::assertR6(fitOutcomeModelArgs, "FitOutcomeModelArgs", add = errorMessages)
  checkmate::assertList(variants, names = "unique", null.ok = TRUE, add = errorMessages)
  checkmate::reportAssertions(collection = errorMessages)
  strategies <- attr(clones, "metaData")$strategies
  timeVarying <- "timeVaryingCovariates" %in% names(cloneCensorWeightData)
  if (is.null(variants)) {
    variants <- .defaultSensitivityVariants(strategies, fitCensoringModelsArgs, computeWeightsArgs, fitOutcomeModelArgs, timeVarying)
  }
  variants <- c(list(specified = list()), variants)
  base <- list(fitCensoringModelsArgs = fitCensoringModelsArgs, computeWeightsArgs = computeWeightsArgs, fitOutcomeModelArgs = fitOutcomeModelArgs)

  censoringModels <- list()
  # Each censoring model is fit once, also when variants (or computeCcwDiagnostics()) share it:
  fits <- if (is.null(.censoringModelFits)) list() else .censoringModelFits
  warnDay0CovariateWindows <- is.null(.censoringModelFits)
  warnNaturalGrace <- is.null(.censoringModelFits)
  # The censoring settings whose models (and so weights) each variant's are: its own, or those of an
  # earlier variant whose models differ only in the covariateTimeInteraction their hazard models record
  # (a model whose interaction columns are all left out is the model without interactions).
  modelsKeys <- list()
  weightedClones <- list()
  weightsVariant <- list()
  # The weighted clones from computeCcwDiagnostics() are its own to close:
  borrowed <- character(0)
  on.exit(for (weightsKey in setdiff(names(weightedClones), borrowed)) close(weightedClones[[weightsKey]]))
  # The estimates of each outcome model fit, shared by the variants with the same weights and outcome
  # model settings:
  outcomeEstimates <- list()
  estimates <- list()
  settings <- list()
  for (name in names(variants)) {
    args <- .applyVariant(base, variants[[name]], name)
    # The sensitivity variants report estimates only, so their likelihood profiles are not computed:
    args$fitOutcomeModelArgs$profileGrid <- NULL
    args$fitOutcomeModelArgs$profileBounds <- NULL
    censoringKey <- as.character(args$fitCensoringModelsArgs$toJson())
    if (is.null(censoringModels[[censoringKey]])) {
      fitted <- .fitCensoringModelsWithFits(clones, cloneCensorWeightData, args$fitCensoringModelsArgs, fits = fits, warnDay0CovariateWindows = warnDay0CovariateWindows, warnNaturalGrace = warnNaturalGrace)
      warnDay0CovariateWindows <- FALSE
      if (args$fitCensoringModelsArgs$graceRegime == "naturalGrace") {
        warnNaturalGrace <- FALSE
      }
      fits <- fitted$fits
      unlabelled <- .withoutInteractionLabels(fitted$models)
      modelsKeys[[censoringKey]] <- censoringKey
      for (earlier in names(censoringModels)) {
        if (.sameCensoringModels(.withoutInteractionLabels(censoringModels[[earlier]]), unlabelled)) {
          modelsKeys[[censoringKey]] <- modelsKeys[[earlier]]
          break
        }
      }
      censoringModels[[censoringKey]] <- fitted$models
    }
    modelsKey <- modelsKeys[[censoringKey]]
    outcomeTimeBasis <- if (args$fitOutcomeModelArgs$modelType == "logistic") args$fitOutcomeModelArgs$timeBasis else NULL
    weightsJson <- .settingsJson(args$computeWeightsArgs$toList())
    weightsKey <- paste(modelsKey, weightsJson, if (is.null(outcomeTimeBasis)) "" else as.character(outcomeTimeBasis$toJson()))
    if (is.null(weightedClones[[weightsKey]])) {
      # The weights computeCcwDiagnostics() computed with the same models and weight settings:
      diagnosticsWeights <- NULL
      if (is.null(outcomeTimeBasis)) {
        unlabelled <- .withoutInteractionLabels(censoringModels[[modelsKey]])
        for (entry in .weightedClones) {
          if (entry$weightsJson == weightsJson && .sameCensoringModels(.withoutInteractionLabels(entry$models), unlabelled)) {
            diagnosticsWeights <- entry$weightedClones
            break
          }
        }
      }
      if (is.null(diagnosticsWeights)) {
        weightedClones[[weightsKey]] <- computeCensoringWeights(clones, censoringModels[[modelsKey]], args$computeWeightsArgs, outcomeTimeBasis)
      } else {
        message(sprintf("Variant '%s' uses the censoring weights of the diagnostics with the same censoring models", name))
        weightedClones[[weightsKey]] <- diagnosticsWeights
        borrowed <- c(borrowed, weightsKey)
      }
      weightsVariant[[weightsKey]] <- name
    } else if (modelsKey != censoringKey) {
      message(sprintf("Variant '%s' has the same censoring models as variant '%s', so it shares its weights", name, weightsVariant[[weightsKey]]))
    }
    outcomeKey <- paste(weightsKey, as.character(args$fitOutcomeModelArgs$toJson()))
    if (is.null(outcomeEstimates[[outcomeKey]])) {
      outcomeEstimates[[outcomeKey]] <- fitOutcomeModel(weightedClones[[weightsKey]], args$fitOutcomeModelArgs, cloneCensorWeightData = cloneCensorWeightData)$estimates
    }
    changes <- .withTimeVaryingNote(.describeVariant(variants[[name]]), args$fitCensoringModelsArgs, strategies)
    estimates[[name]] <- dplyr::mutate(outcomeEstimates[[outcomeKey]], variant = name, changes = changes, .before = 1)
    settings[[name]] <- tibble(
      variant = name,
      changes = changes,
      postGraceModel = args$fitCensoringModelsArgs$postGraceModel,
      initiateWithinModel = args$fitCensoringModelsArgs$initiateWithinModel,
      graceRegime = args$fitCensoringModelsArgs$graceRegime,
      covariateTimeInteraction = args$fitCensoringModelsArgs$covariateTimeInteraction,
      # Only for data with time-varying covariates, so that other settings tables keep their columns:
      useTimeVaryingCovariates = if (timeVarying) isTRUE(args$fitCensoringModelsArgs$useTimeVaryingCovariates),
      stabilized = args$computeWeightsArgs$stabilized,
      truncationType = args$computeWeightsArgs$truncation$type,
      truncationBasis = args$computeWeightsArgs$truncation$basis,
      truncateMsmWeights = args$computeWeightsArgs$truncateMsmWeights,
      modelType = args$fitOutcomeModelArgs$modelType,
      msmWeights = args$fitOutcomeModelArgs$msmWeights
    )
  }
  sensitivity <- dplyr::bind_rows(estimates)
  attr(sensitivity, "variants") <- dplyr::bind_rows(settings)
  class(sensitivity) <- c("CcwSensitivity", class(sensitivity))
  return(sensitivity)
}

# One variant per other value of each choice that the analysis uses (`timeVarying`: do the data have
# time-varying covariates?).
.defaultSensitivityVariants <- function(strategies, fitCensoringModelsArgs, computeWeightsArgs, fitOutcomeModelArgs, timeVarying = FALSE) {
  types <- vapply(strategies, function(strategy) strategy$type, character(1))
  variants <- list()
  add <- function(argsName, field, value) {
    change <- list()
    change[[argsName]] <- stats::setNames(list(value), field)
    variants[[sprintf("%s = %s", field, format(value))]] <<- change
  }
  if (any(types == "notInitiateWithin")) {
    for (value in setdiff(c("hazard", "binary"), fitCensoringModelsArgs$postGraceModel)) {
      add("fitCensoringModelsArgs", "postGraceModel", value)
    }
  }
  if (any(types == "initiateWithin")) {
    # Choices the hazard model's grid does not allow (.checkInitiateWithinHazardGrid()), or that cannot
    # use the time-varying covariates when they are on (.timeVaryingAllows()), are left out:
    allows <- function(field, value) {
      args <- fitCensoringModelsArgs$clone(deep = TRUE)
      args[[field]] <- value
      return(.timeVaryingAllows(strategies, args))
    }
    for (value in setdiff(c("binary", "hazard"), fitCensoringModelsArgs$initiateWithinModel)) {
      if (.hazardGridAllows(strategies, fitCensoringModelsArgs, initiateWithinModel = value) && allows("initiateWithinModel", value)) {
        add("fitCensoringModelsArgs", "initiateWithinModel", value)
      }
    }
    for (value in setdiff(c("binaryAtG", "naturalGrace"), fitCensoringModelsArgs$graceRegime)) {
      if (.hazardGridAllows(strategies, fitCensoringModelsArgs, graceRegime = value) && allows("graceRegime", value)) {
        add("fitCensoringModelsArgs", "graceRegime", value)
      }
    }
  }
  usesHazardModel <- .usesHazardModel(strategies, fitCensoringModelsArgs$initiateWithinModel)
  if (usesHazardModel && fitCensoringModelsArgs$hazardModelType == "logistic") {
    for (value in setdiff(c("day0", "none", "interval"), fitCensoringModelsArgs$covariateTimeInteraction)) {
      add("fitCensoringModelsArgs", "covariateTimeInteraction", value)
    }
  }
  if (timeVarying) {
    # The other value of the switch, when the models allow it (.timeVaryingAllows()) and the outcome
    # model's variance estimator does:
    value <- !isTRUE(fitCensoringModelsArgs$useTimeVaryingCovariates)
    if (value && fitOutcomeModelArgs$varianceEstimator == "stackedSandwich") {
      message("The sensitivity variant useTimeVaryingCovariates = TRUE is left out: varianceEstimator = \"stackedSandwich\" does not yet support time-varying covariates")
    } else if (.timeVaryingAllows(strategies, .withTimeVaryingSwitch(fitCensoringModelsArgs$clone(deep = TRUE), value))) {
      add("fitCensoringModelsArgs", "useTimeVaryingCovariates", value)
    }
  }
  truncation <- computeWeightsArgs$truncation
  # The Kaplan-Meier analysis does not use the weights on the MSM scale:
  if (truncation$type != "none" && fitOutcomeModelArgs$modelType != "km") {
    add("computeWeightsArgs", "truncateMsmWeights", !computeWeightsArgs$truncateMsmWeights)
  }
  if (truncation$type == "percentile") {
    otherBasis <- setdiff(c("varying", "allClones"), truncation$basis)
    variants[[sprintf("basis = %s", otherBasis)]] <- list(computeWeightsArgs = list(truncation = createWeightTruncation(type = "percentile", upper = truncation$upper, basis = otherBasis)))
  }
  if (fitOutcomeModelArgs$modelType != "km") {
    add("fitOutcomeModelArgs", "msmWeights", setdiff(c("unstabilized", "stabilized"), fitOutcomeModelArgs$msmWeights))
  }
  return(variants)
}

# Does the hazard model's interval grid allow these choices of initiateWithinModel and graceRegime
# (.checkInitiateWithinHazardGrid())?
.hazardGridAllows <- function(strategies,
                              fitCensoringModelsArgs,
                              initiateWithinModel = fitCensoringModelsArgs$initiateWithinModel,
                              graceRegime = fitCensoringModelsArgs$graceRegime) {
  args <- fitCensoringModelsArgs$clone(deep = TRUE)
  args$initiateWithinModel <- initiateWithinModel
  args$graceRegime <- graceRegime
  return(!inherits(tryCatch(.checkInitiateWithinHazardGrid(strategies, args), error = function(e) e), "error"))
}

# Do the censoring models of these settings allow their value of useTimeVaryingCovariates
# (.checkTimeVaryingStrategies(): not the Cox hazard model, nor initiateWithinModel = "hazard" with
# graceRegime = "binaryAtG", when a strategy's weights use them)?
.timeVaryingAllows <- function(strategies, fitCensoringModelsArgs) {
  if (!isTRUE(fitCensoringModelsArgs$useTimeVaryingCovariates)) {
    return(TRUE)
  }
  return(!inherits(tryCatch(.checkTimeVaryingStrategies(strategies, fitCensoringModelsArgs), error = function(e) e), "error"))
}

# Sets useTimeVaryingCovariates of FitCensoringModelsArgs `args` (changed in place, and returned) to
# `value`: on, with the defaults of createFitCensoringModelsArgs() for the other time-varying fields not
# set; off, stored as NULL with those fields (as createFitCensoringModelsArgs() stores it), so that the
# settings and fit keys are those of an analysis without time-varying covariates.
.withTimeVaryingSwitch <- function(args, value) {
  if (isTRUE(value)) {
    args$useTimeVaryingCovariates <- TRUE
    for (name in setdiff(.timeVaryingFitFields, "useTimeVaryingCovariates")) {
      if (is.null(args[[name]])) {
        args[[name]] <- eval(formals(createFitCensoringModelsArgs)[[name]])
      }
    }
  } else {
    for (name in .timeVaryingFitFields) {
      args[[name]] <- NULL
    }
  }
  return(args)
}

# Does an analysis use an initiation hazard model (whose covariateTimeInteraction then matters)? Every
# strategy but initiateWithin does, and initiateWithin with initiateWithinModel = "hazard" or with
# graceStart > 0 (the days before graceStart).
.usesHazardModel <- function(strategies, initiateWithinModel) {
  return(any(vapply(strategies, function(strategy) {
    strategy$type != "initiateWithin" || strategy$graceStart > 0
  }, logical(1))) || "hazard" %in% initiateWithinModel)
}

# Copies of the settings objects in `base` with the changes of `variant`.
.applyVariant <- function(base, variant, name) {
  unknown <- setdiff(names(variant), names(base))
  if (length(unknown) > 0) {
    stop(sprintf("Variant '%s' changes unknown settings: %s", name, paste(unknown, collapse = ", ")))
  }
  args <- lapply(base, function(settings) settings$clone(deep = TRUE))
  for (argsName in names(variant)) {
    for (field in names(variant[[argsName]])) {
      if (!field %in% names(args[[argsName]]) || is.function(args[[argsName]][[field]])) {
        stop(sprintf("Variant '%s': %s has no setting '%s'", name, argsName, field))
      }
      args[[argsName]][[field]] <- variant[[argsName]][[field]]
    }
    switchValue <- variant[[argsName]][["useTimeVaryingCovariates"]]
    if (argsName == "fitCensoringModelsArgs" && (isTRUE(switchValue) || isFALSE(switchValue))) {
      .withTimeVaryingSwitch(args[[argsName]], switchValue)
    }
    args[[argsName]]$validate()
  }
  return(args)
}

# The `changes` of a sensitivity variant, with a note when its initiate arm is not adjusted for the
# time-varying covariates after G: useTimeVaryingCovariates = TRUE with graceRegime = "binaryAtG", whose
# binary model at G keeps the baseline covariates (see createFitCensoringModelsArgs()).
.withTimeVaryingNote <- function(changes, fitCensoringModelsArgs, strategies) {
  if (isTRUE(fitCensoringModelsArgs$useTimeVaryingCovariates) && fitCensoringModelsArgs$graceRegime == "binaryAtG" &&
    any(vapply(strategies, function(strategy) strategy$type == "initiateWithin", logical(1)))) {
    changes <- paste(c(if (changes != "") changes, "initiate arm not adjusted for time-varying covariates after G"), collapse = "; ")
  }
  return(changes)
}

.describeVariant <- function(variant) {
  changes <- unlist(lapply(names(variant), function(argsName) {
    vapply(names(variant[[argsName]]), function(field) {
      value <- variant[[argsName]][[field]]
      if (inherits(value, "WeightTruncation")) {
        value <- sprintf("%s(%s, basis = %s)", value$type, format(value$upper), value$basis)
      }
      sprintf("%s = %s", field, paste(format(value), collapse = ", "))
    }, character(1))
  }))
  return(if (length(changes) == 0) "" else paste(changes, collapse = "; "))
}

#' @export
print.CcwSensitivity <- function(x, ...) {
  writeLines("Estimates under the specified settings and the variants:")
  data <- as.data.frame(x)
  cell <- ifelse(is.na(data$lb95), sprintf("%.3f", data$estimate), sprintf("%.3f (%.3f, %.3f)", data$estimate, data$lb95, data$ub95))
  variants <- unique(data$variant)
  estimands <- unique(data$estimand)
  table <- matrix("", nrow = length(estimands), ncol = length(variants), dimnames = list(estimands, variants))
  table[cbind(match(data$estimand, estimands), match(data$variant, variants))] <- cell
  print(noquote(table))
  invisible(x)
}

#' Plot the estimates under alternative design choices
#'
#' @description
#' Plots the estimates and 95% confidence intervals of [computeCcwSensitivity()] per estimand, one row
#' per variant. Requires the `ggplot2` package.
#'
#' @param sensitivity A tibble as created by [computeCcwSensitivity()].
#' @param estimands   The estimands to plot. If `NULL`, all.
#' @param fileName    Name of the file where the plot should be saved, for example 'plot.png'. See
#'                    [ggplot2::ggsave()] for supported file formats. If `NULL`, the plot is not saved.
#'
#' @return
#' A ggplot object. Use the [ggplot2::ggsave()] function to save to file in a different format.
#'
#' @examples
#' sensitivity <- data.frame(
#'   variant = c("specified", "postGraceModel = binary"),
#'   estimand = "rd_60",
#'   estimate = c(-0.020, -0.031),
#'   lb95 = c(-0.035, -0.046),
#'   ub95 = c(-0.005, -0.016)
#' )
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plotCcwSensitivity(sensitivity)
#' }
#'
#' @export
plotCcwSensitivity <- function(sensitivity, estimands = NULL, fileName = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  checkmate::assertDataFrame(sensitivity, add = errorMessages)
  checkmate::assertNames(colnames(sensitivity), must.include = c("variant", "estimand", "estimate", "lb95", "ub95"), add = errorMessages)
  checkmate::assertCharacter(estimands, min.len = 1, null.ok = TRUE, add = errorMessages)
  checkmate::assertCharacter(fileName, len = 1, null.ok = TRUE, add = errorMessages)
  checkmate::reportAssertions(collection = errorMessages)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("The ggplot2 package is required to plot the sensitivity analysis. Please install it.")
  }
  data <- as.data.frame(sensitivity)
  if (!is.null(estimands)) {
    data <- data[data$estimand %in% estimands, ]
  }
  data$variant <- factor(data$variant, levels = rev(unique(data$variant)))
  data$estimand <- factor(data$estimand, levels = unique(data$estimand))
  plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$estimate, y = .data$variant)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lb95, xmax = .data$ub95), width = 0.2, orientation = "y", color = "#2a78d6", na.rm = TRUE) +
    ggplot2::geom_point(size = 2, color = "#2a78d6") +
    ggplot2::facet_wrap(~estimand, scales = "free_x") +
    ggplot2::labs(x = "Estimate (95% confidence interval)", y = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  if (!is.null(fileName)) {
    ggplot2::ggsave(fileName, plot, width = 7, height = 4.5, dpi = 400)
  }
  return(plot)
}

# All diagnostics -----------------------------------------------------------------------------------

#' Compute the diagnostics for choosing the design options of a clone-censor-weight analysis
#'
#' @description
#' Computes, for the specified settings and for the alternative choices of `postGraceModel`,
#' `initiateWithinModel`, `graceRegime` and `covariateTimeInteraction`, the diagnostics that help choose between them for the data at hand:
#' calibration of the censoring models, the grace-period selection check, the weights on both scales,
#' covariate balance after the grace period, positivity and, optionally, the estimates under each
#' choice.
#'
#' @details
#' The choices compared are `postGraceModel` `"hazard"` and `"binary"` (when a strategy is
#' `"notInitiateWithin"`), crossed with `covariateTimeInteraction` `"none"`, `"day0"` and the
#' specified one (with the pooled logistic hazard model, when a strategy uses it; the Cox model has
#' none), crossed with `initiateWithinModel` `"binary"` and `"hazard"` and with `graceRegime`
#' `"binaryAtG"` and `"naturalGrace"` (when a strategy is `"initiateWithin"`; combinations that the
#' hazard model's interval grid does not allow are left out). `graceRegime` chooses the regime (the
#' estimand) rather than a model, so its diagnostics describe the weights of each regime and do not
#' rank them. Choices that give the same censoring models (for example the interaction
#' settings when no strategy uses the hazard model) are compared once. Each censoring model is fit once
#' and shared by the choices that use it (for example the hazard model through `G` serves both
#' `postGraceModel` choices, and both strategies with `initiateWithinModel = "hazard"`), and the models
#' in `censoringModels` are reused, so only the models they lack are fit. A pooled logistic hazard
#' model whose interaction columns are all left out (see [fitCensoringModels()]; for example `"day0"`
#' with 7-day intervals and `G = 7` when nobody starts on day 7) is the model without interactions, so
#' it is fit once for all the interaction settings that give it. The choices whose models differ only
#' in that setting keep their rows, labelled by their settings, with the weights, balance and
#' calibration of the first of them, computed once. For each choice the result holds:
#'
#' - `calibration`: [computeCensoringModelCalibration()], for the binary model at `G` and for the
#'   hazard model of each interaction setting, by group of the prediction, in the large, and by the
#'   covariates in `strataCovariateIds`;
#' - `gracePeriodSelection`: [computeGracePeriodSelection()] for the specified settings, which tells
#'   whether `postGraceModel = "binary"` and `initiateWithinModel = "hazard"` are valid;
#' - `weightSummary`: [computeWeightSummary()] for each choice (column `variant`);
#' - `balance`: per choice, the largest absolute standardized difference of mean and the number of
#'   covariates above `diagnosticThresholds$sdmThreshold`, before and after weighting, of
#'   [computeCovariateBalance()] at day `tau + 1`;
#' - `positivity`: [computePositivity()] for the specified interaction setting, with the binary model
#'   at `G` and the hazard model of each strategy with a grace period;
#' - `sensitivity`: [computeCcwSensitivity()] with its default variants, only when `sensitivity = TRUE`,
#'   because it fits the outcome model under every variant (once per distinct set of weights and outcome
#'   model settings, with the weights computed for the choices above where the models are the same).
#'
#' Read the balance with the grace-period selection check. The clones compared at `tau + 1` are the
#' survivors of two regimes. When starting the treatment changes the risk during the grace period, the
#' persons still followed differ between the strategies, and the valid `"hazard"` weights, which
#' reweight to all persons at day 0, need not balance them, while the `"binary"` weights, fitted on the
#' survivors, do (in the simulation of [createFitCensoringModelsArgs()], the largest absolute
#' standardized difference was 0.27 with `"hazard"` and 0.002 with `"binary"`, whose risks were the
#' biased ones). So when the selection check flags, balance cannot choose `postGraceModel`.
#'
#' When the data have time-varying covariates, the choices above have the specified
#' `useTimeVaryingCovariates` (those whose censoring models cannot use time-varying covariates, see
#' [createFitCensoringModelsArgs()], are left out when it is `TRUE`), and one more choice has the
#' specified settings with its other value (not crossed with the others). `variants`, `calibration`,
#' `positivity` (with its `predictions`) then have the column `useTimeVaryingCovariates`, the labels name
#' it, and the result also holds `timeVaryingBalance`: [computeTimeVaryingBalance()] for the specified
#' choice and the one with the other value. Strata by time-varying covariates in `strataCovariateIds`
#' apply to the choices whose hazard models use them.
#'
#' The printed result flags what exceeds `diagnosticThresholds`.
#'
#' @param clones                      An object of type [CcwClones] as created by `createClones()`.
#' @param cloneCensorWeightData       The object of type [CloneCensorWeightData] the clones were
#'                                    created from.
#' @param fitCensoringModelsArgs      An object of type `FitCensoringModelsArgs` as created using
#'                                    [createFitCensoringModelsArgs()]: the specified settings.
#' @param computeWeightsArgs          An object of type `ComputeWeightsArgs` as created using
#'                                    [createComputeWeightsArgs()].
#' @param computeCovariateBalanceArgs An object of type `ComputeCovariateBalanceArgs` as created using
#'                                    [CohortMethod::createComputeCovariateBalanceArgs()].
#' @param diagnosticThresholds        An object of type `CcwDiagnosticThresholds` as created using
#'                                    [createCcwDiagnosticThresholds()].
#' @param numberOfGroups              The number of groups (quantiles) of the predictions.
#' @param strataCovariateIds          IDs of covariates by which the calibration is also reported.
#' @param sensitivity                 Also fit the outcome model under alternative choices (see
#'                                    [computeCcwSensitivity()])?
#' @param fitOutcomeModelArgs         An object of type `FitOutcomeModelArgs` as created using
#'                                    [createFitOutcomeModelArgs()], used with `sensitivity = TRUE`.
#' @param censoringModels             `NULL`, or an object of class `CcwCensoringModels` as created by
#'                                    [fitCensoringModels()] on the same clones (without the internal
#'                                    `.fixedPriorVariances`): its models are reused, for the specified
#'                                    settings and for every other choice that uses them, instead of
#'                                    refitted. When `fitCensoringModelsArgs` is not given, the
#'                                    specified settings are those the models were fit with. When they
#'                                    were fit with settings other than `fitCensoringModelsArgs` (besides
#'                                    the design choices compared, including `graceRegime`), the models
#'                                    that depend on those
#'                                    settings are fit again. For example, the binary model at G is
#'                                    reused when only the hazard model's settings (`timeBasis` or
#'                                    `hazardModelType`) differ. Every model is fit again when
#'                                    `maxCohortSizeForFitting` differs, since it can sample both the
#'                                    binary and the hazard models.
#'
#' @return
#' An object of class `CcwDiagnostics`: a list with `variants` (a tibble with `variant`,
#' `postGraceModel`, `covariateTimeInteraction`, `initiateWithinModel`, `graceRegime` and
#' `specified`; the `variant` label names `graceRegime` only when a strategy is `"initiateWithin"`),
#' `calibration`,
#' `gracePeriodSelection`, `weightSummary`, `balance`, `positivity`, `sensitivity` (`NULL` unless
#' requested) and `thresholds`; with time-varying covariates in the data, also `timeVaryingBalance` (see
#' details).
#'
#' @example inst/examples/clones.R
#' @examples
#' # With the Cox hazard model, which has no covariate-by-time interactions, 8 variants are compared
#' # rather than the 16 of the default pooled logistic model:
#' censoringModels <- fitCensoringModels(
#'   clones = clones,
#'   cloneCensorWeightData = data,
#'   fitCensoringModelsArgs = createFitCensoringModelsArgs(
#'     hazardModelType = "cox",
#'     prior = Cyclops::createPrior("laplace", exclude = c(0), variance = 1)
#'   )
#' )
#' # Reuses the fitted models, and fits only those of the other choices. Weighting and balancing the
#' # clones under the 8 variants takes about 20 seconds, so this runs only in an interactive session:
#' if (interactive()) {
#'   diagnostics <- computeCcwDiagnostics(
#'     clones = clones,
#'     cloneCensorWeightData = data,
#'     numberOfGroups = 5,
#'     censoringModels = censoringModels
#'   )
#'   diagnostics
#' }
#' close(clones)
#' close(data)
#'
#' @export
computeCcwDiagnostics <- function(clones,
                                  cloneCensorWeightData,
                                  fitCensoringModelsArgs = createFitCensoringModelsArgs(),
                                  computeWeightsArgs = createComputeWeightsArgs(),
                                  computeCovariateBalanceArgs = CohortMethod::createComputeCovariateBalanceArgs(),
                                  diagnosticThresholds = createCcwDiagnosticThresholds(),
                                  numberOfGroups = 10,
                                  strataCovariateIds = NULL,
                                  sensitivity = FALSE,
                                  fitOutcomeModelArgs = createFitOutcomeModelArgs(),
                                  censoringModels = NULL) {
  errorMessages <- checkmate::makeAssertCollection()
  .assertCcwClones(clones, add = errorMessages)
  .assertCloneCensorWeightData(cloneCensorWeightData, add = errorMessages)
  checkmate::assertR6(fitCensoringModelsArgs, "FitCensoringModelsArgs", add = errorMessages)
  checkmate::assertR6(computeWeightsArgs, "ComputeWeightsArgs", add = errorMessages)
  checkmate::assertR6(diagnosticThresholds, "CcwDiagnosticThresholds", add = errorMessages)
  checkmate::assertInt(numberOfGroups, lower = 1, add = errorMessages)
  checkmate::assertFlag(sensitivity, add = errorMessages)
  checkmate::assertR6(fitOutcomeModelArgs, "FitOutcomeModelArgs", add = errorMessages)
  checkmate::assertClass(censoringModels, "CcwCensoringModels", null.ok = TRUE, add = errorMessages)
  checkmate::reportAssertions(collection = errorMessages)
  # The fitted censoring models, reused by every choice that uses them:
  fits <- list()
  if (!is.null(censoringModels)) {
    .checkModelsMatchClones(censoringModels, attr(clones, "metaData"))
    modelsArgs <- attr(censoringModels, "metaData")$fitCensoringModelsArgs
    if (missing(fitCensoringModelsArgs)) {
      fitCensoringModelsArgs <- FitCensoringModelsArgs$new(untypedList = modelsArgs)
    } else if (.withoutDesignChoices(modelsArgs) != .withoutDesignChoices(fitCensoringModelsArgs$toList())) {
      message("The censoring models given were fit with other settings than fitCensoringModelsArgs (besides postGraceModel, initiateWithinModel, graceRegime and covariateTimeInteraction), so the models that depend on them are fit again")
    }
    # Models fit on clones without an outcome (shared across outcomes) are not the models without
    # interactions of these clones, so those are fit on them:
    fits <- .censoringFitsFromModels(censoringModels, noneAliases = identical(
      as.numeric(attr(censoringModels, "metaData")$outcomeId),
      as.numeric(attr(clones, "metaData")$outcomeId)
    ))
  }
  strategies <- attr(clones, "metaData")$strategies
  types <- vapply(strategies, function(strategy) strategy$type, character(1))

  postGraceModels <- if (any(types == "notInitiateWithin")) c("hazard", "binary") else fitCensoringModelsArgs$postGraceModel
  initiateWithinModels <- if (any(types == "initiateWithin")) c("binary", "hazard") else fitCensoringModelsArgs$initiateWithinModel
  graceRegimes <- if (any(types == "initiateWithin")) c("binaryAtG", "naturalGrace") else fitCensoringModelsArgs$graceRegime
  interactions <- fitCensoringModelsArgs$covariateTimeInteraction
  usesHazardModel <- .usesHazardModel(strategies, initiateWithinModels)
  if (fitCensoringModelsArgs$hazardModelType == "logistic" && usesHazardModel) {
    interactions <- unique(c(interactions, "none", "day0"))
  }
  variants <- expand.grid(
    postGraceModel = postGraceModels,
    covariateTimeInteraction = interactions,
    initiateWithinModel = initiateWithinModels,
    graceRegime = graceRegimes,
    stringsAsFactors = FALSE
  )
  # Combinations the hazard model's grid does not allow (.checkInitiateWithinHazardGrid()) are left out:
  allowed <- vapply(seq_len(nrow(variants)), function(i) {
    .hazardGridAllows(strategies, fitCensoringModelsArgs, variants$initiateWithinModel[i], variants$graceRegime[i])
  }, logical(1))
  variants <- variants[allowed, ]
  variants$specified <- variants$postGraceModel == fitCensoringModelsArgs$postGraceModel &
    variants$covariateTimeInteraction == fitCensoringModelsArgs$covariateTimeInteraction &
    variants$initiateWithinModel == fitCensoringModelsArgs$initiateWithinModel &
    variants$graceRegime == fitCensoringModelsArgs$graceRegime
  # With time-varying covariates in the data, the choices have the specified useTimeVaryingCovariates
  # (those the censoring models cannot use with it are left out, .timeVaryingAllows()), and one more
  # choice has the specified settings with its other value:
  timeVarying <- "timeVaryingCovariates" %in% names(cloneCensorWeightData)
  if (timeVarying) {
    useTimeVarying <- isTRUE(fitCensoringModelsArgs$useTimeVaryingCovariates)
    variants$useTimeVaryingCovariates <- useTimeVarying
    variants <- variants[variants$specified | vapply(seq_len(nrow(variants)), function(i) {
      .timeVaryingAllows(strategies, .variantArgs(fitCensoringModelsArgs, variants[i, ]))
    }, logical(1)), ]
    other <- variants[variants$specified, ]
    other$useTimeVaryingCovariates <- !useTimeVarying
    other$specified <- FALSE
    if (nrow(other) == 1 && .timeVaryingAllows(strategies, .variantArgs(fitCensoringModelsArgs, other))) {
      variants <- rbind(variants, other)
    }
  }
  variants$variant <- sprintf(
    "postGraceModel = %s, covariateTimeInteraction = %s, initiateWithinModel = %s",
    variants$postGraceModel, variants$covariateTimeInteraction, variants$initiateWithinModel
  )
  # The regime is named only when the analysis has an initiateWithin strategy, and the switch only when
  # the data have time-varying covariates, so the labels of other analyses stay as they were:
  if (any(types == "initiateWithin")) {
    variants$variant <- sprintf("%s, graceRegime = %s", variants$variant, variants$graceRegime)
  }
  if (timeVarying) {
    variants$variant <- sprintf("%s, useTimeVaryingCovariates = %s", variants$variant, variants$useTimeVaryingCovariates)
  }
  variants <- dplyr::as_tibble(variants[order(!variants$specified), c("variant", "postGraceModel", "covariateTimeInteraction", "initiateWithinModel", "graceRegime", if (timeVarying) "useTimeVaryingCovariates", "specified")])

  # The censoring models of each choice, each model fit once (or taken from censoringModels):
  variantModels <- list()
  for (i in seq_len(nrow(variants))) {
    args <- .variantArgs(fitCensoringModelsArgs, variants[i, ])
    # Warn about day-0 covariate windows once, and about a natural-grace regime without starts on day G
    # once (with the first variant of that regime):
    fitted <- .fitCensoringModelsWithFits(
      clones, cloneCensorWeightData, args,
      fits = fits,
      warnDay0CovariateWindows = i == 1,
      warnNaturalGrace = isTRUE(i == match("naturalGrace", variants$graceRegime))
    )
    fits <- fitted$fits
    variantModels[[i]] <- fitted$models
  }
  # Choices with the same censoring models are compared once (the specified one, or the first):
  duplicate <- vapply(seq_along(variantModels), function(i) {
    any(vapply(seq_len(i - 1), function(j) .sameCensoringModels(variantModels[[i]], variantModels[[j]]), logical(1)))
  }, logical(1))
  variants <- variants[!duplicate, ]
  variantModels <- variantModels[!duplicate]
  specifiedModels <- variantModels[[1]]
  # Choices whose models differ only in the covariateTimeInteraction their hazard models record (a
  # model whose interaction columns are all left out is the model without interactions) keep their
  # rows, but their weights, balance and calibration are those of the first such choice (`sameAs`):
  unlabelled <- lapply(variantModels, .withoutInteractionLabels)
  sameAs <- vapply(seq_along(variantModels), function(i) {
    earlier <- which(vapply(seq_len(i - 1), function(j) .sameCensoringModels(unlabelled[[i]], unlabelled[[j]]), logical(1)))
    return(if (length(earlier) == 0) i else earlier[1])
  }, integer(1))
  for (i in which(sameAs != seq_along(sameAs))) {
    message(sprintf(
      "The censoring models of variant '%s' are those of variant '%s' (their hazard models have no interaction columns), so its weights, balance and calibration are too",
      variants$variant[i], variants$variant[sameAs[i]]
    ))
  }

  calibrations <- list()
  # The "dailyHazard" rows of the hazard models with time-varying covariates, each computed once:
  dailyHazardCache <- new.env()
  for (i in seq_len(nrow(variants))) {
    if (sameAs[i] == i) {
      # Time-varying covariates stratify the calibration of the hazard models that use them only:
      strata <- strataCovariateIds
      if (timeVarying && !.usesTimeVaryingHazardModel(variantModels[[i]])) {
        strata <- setdiff(strata, dplyr::pull(cloneCensorWeightData$timeVaryingCovariateRef, "covariateId"))
      }
      calibrations[[i]] <- computeCensoringModelCalibration(clones, variantModels[[i]], numberOfGroups, cloneCensorWeightData, if (length(strata) > 0) strata, .dailyHazardCache = dailyHazardCache)
    } else {
      calibrations[[i]] <- calibrations[[sameAs[i]]]
      hazardRows <- calibrations[[i]]$model == "hazard"
      calibrations[[i]]$covariateTimeInteraction[hazardRows] <- variants$covariateTimeInteraction[i]
    }
    if (timeVarying) {
      calibrations[[i]] <- dplyr::mutate(dplyr::as_tibble(calibrations[[i]]), useTimeVaryingCovariates = variants$useTimeVaryingCovariates[i], .after = "graceRegime")
    }
  }
  calibration <- dplyr::bind_rows(calibrations)
  calibration <- calibration[!duplicated(calibration[, intersect(c("strategyId", "model", "covariateTimeInteraction", "graceRegime", "useTimeVaryingCovariates", "grouping", "covariateId", "dayBandStart", "group"), colnames(calibration))]), ]

  # With the sensitivity analysis, the weighted clones of the choices whose models its default variants
  # use (the specified choice, and those that change one design choice) are kept for it:
  changes <- (variants$postGraceModel != variants$postGraceModel[1]) + (variants$covariateTimeInteraction != variants$covariateTimeInteraction[1]) +
    (variants$initiateWithinModel != variants$initiateWithinModel[1]) + (variants$graceRegime != variants$graceRegime[1])
  if (timeVarying) {
    changes <- changes + (variants$useTimeVaryingCovariates != variants$useTimeVaryingCovariates[1])
  }
  keep <- sensitivity & seq_len(nrow(variants)) %in% sameAs[changes <= 1]
  keptWeights <- list()
  on.exit(for (entry in keptWeights) close(entry$weightedClones))
  balance <- list()
  weightSummaries <- list()
  for (i in seq_len(nrow(variants))) {
    if (sameAs[i] != i) {
      balance[[i]] <- dplyr::mutate(balance[[sameAs[i]]], variant = variants$variant[i])
      weightSummaries[[i]] <- dplyr::mutate(weightSummaries[[sameAs[i]]], variant = variants$variant[i])
      next
    }
    weightedClones <- computeCensoringWeights(clones, variantModels[[i]], computeWeightsArgs)
    if (keep[i]) {
      keptWeights[[length(keptWeights) + 1]] <- list(models = variantModels[[i]], weightsJson = .settingsJson(computeWeightsArgs$toList()), weightedClones = weightedClones)
    }
    tryCatch(
      {
        covariateBalance <- computeCovariateBalance(weightedClones, cloneCensorWeightData, computeCovariateBalanceArgs)
        balance[[i]] <- .summarizeBalance(covariateBalance, diagnosticThresholds$sdmThreshold) |>
          dplyr::mutate(variant = variants$variant[i], .before = 1)
        weightSummaries[[i]] <- computeWeightSummary(weightedClones) |>
          dplyr::as_tibble() |>
          dplyr::mutate(variant = variants$variant[i], .before = 1)
      },
      finally = if (!keep[i]) close(weightedClones)
    )
  }

  # Positivity of the specified interaction setting, with the binary model at G of notInitiateWithin's
  # weights after G when there is one, and both models of initiateWithin:
  postGraceModel <- if ("binary" %in% postGraceModels) "binary" else fitCensoringModelsArgs$postGraceModel
  positivityIndex <- which(variants$covariateTimeInteraction == fitCensoringModelsArgs$covariateTimeInteraction & variants$postGraceModel == postGraceModel)
  if (timeVarying) {
    # Those of the specified useTimeVaryingCovariates, and the choice with its other value:
    positivityIndex <- union(positivityIndex[variants$useTimeVaryingCovariates[positivityIndex] == useTimeVarying], which(variants$useTimeVaryingCovariates != useTimeVarying))
  }
  if (length(positivityIndex) == 0) {
    positivityIndex <- 1L
  }
  positivity <- .combinePositivity(
    lapply(variantModels[positivityIndex], function(models) {
      computePositivity(clones, models, diagnosticThresholds$positivityThreshold)
    }),
    useTimeVaryingCovariates = if (timeVarying) variants$useTimeVaryingCovariates[positivityIndex]
  )

  diagnostics <- list(
    variants = variants,
    calibration = calibration,
    gracePeriodSelection = computeGracePeriodSelection(clones, specifiedModels, numberOfGroups, cloneCensorWeightData = cloneCensorWeightData),
    weightSummary = dplyr::bind_rows(weightSummaries),
    balance = dplyr::bind_rows(balance),
    positivity = positivity,
    sensitivity = if (sensitivity) computeCcwSensitivity(clones, cloneCensorWeightData, fitCensoringModelsArgs, computeWeightsArgs, fitOutcomeModelArgs, .censoringModelFits = fits, .weightedClones = keptWeights) else NULL,
    thresholds = diagnosticThresholds$toList()
  )
  if (timeVarying) {
    # The balance of the time-varying covariates across each day's decision, for the specified choice and
    # the choice with the other value of useTimeVaryingCovariates:
    balanceIndex <- c(1L, which(variants$useTimeVaryingCovariates != useTimeVarying))
    timeVaryingBalance <- dplyr::bind_rows(lapply(balanceIndex, function(i) {
      dplyr::mutate(dplyr::as_tibble(computeTimeVaryingBalance(variantModels[[i]], cloneCensorWeightData)), useTimeVaryingCovariates = variants$useTimeVaryingCovariates[i], .before = 1)
    }))
    diagnostics <- append(diagnostics, list(timeVaryingBalance = timeVaryingBalance), after = which(names(diagnostics) == "positivity"))
  }
  class(diagnostics) <- "CcwDiagnostics"
  return(diagnostics)
}

# The FitCensoringModelsArgs of a choice of computeCcwDiagnostics() (a row of its variants): the
# specified settings with its design choices.
.variantArgs <- function(fitCensoringModelsArgs, variant) {
  args <- fitCensoringModelsArgs$clone(deep = TRUE)
  args$postGraceModel <- variant$postGraceModel
  args$covariateTimeInteraction <- variant$covariateTimeInteraction
  args$initiateWithinModel <- variant$initiateWithinModel
  args$graceRegime <- variant$graceRegime
  if (!is.null(variant[["useTimeVaryingCovariates"]])) {
    .withTimeVaryingSwitch(args, variant[["useTimeVaryingCovariates"]])
  }
  return(args)
}

# The settings of the censoring models (FitCensoringModelsArgs$toList()) without the design choices that
# computeCcwDiagnostics() compares (with useTimeVaryingCovariates and the settings that go with it), as
# JSON.
.withoutDesignChoices <- function(argsList) {
  argsList$postGraceModel <- NULL
  argsList$initiateWithinModel <- NULL
  argsList$graceRegime <- NULL
  argsList$covariateTimeInteraction <- NULL
  argsList[.timeVaryingFitFields] <- NULL
  return(.settingsJson(argsList))
}

# Do two CcwCensoringModels hold the same models (whatever settings they record)?
.sameCensoringModels <- function(a, b) {
  a <- unclass(a)
  b <- unclass(b)
  attr(a, "metaData") <- NULL
  attr(b, "metaData") <- NULL
  return(identical(a, b))
}

# CcwCensoringModels without the covariateTimeInteraction recorded by their pooled logistic hazard
# models that have no interaction columns (the `type`, and the empty `basis`, whose dimnames depend on
# it), so that models that differ only in that setting compare the same with .sameCensoringModels().
.withoutInteractionLabels <- function(censoringModels) {
  unlabel <- function(model) {
    if (.hasNoInteractionColumns(model)) {
      model$interactions$type <- NULL
      model$interactions$basis <- NULL
    }
    return(model)
  }
  for (i in seq_along(censoringModels)) {
    censoringModels[[i]] <- unlabel(censoringModels[[i]])
    if (!is.null(censoringModels[[i]]$early)) {
      censoringModels[[i]]$early <- unlabel(censoringModels[[i]]$early)
    }
  }
  return(censoringModels)
}

# One CcwPositivity from several, each model of each strategy once (in strategy order). With
# `useTimeVaryingCovariates` (one value per element of `positivities`), the rows, predictions and levels
# of the time-varying covariates get that column, and each model is kept once per value.
.combinePositivity <- function(positivities, useTimeVaryingCovariates = NULL) {
  withSwitch <- function(table, i) {
    if (is.null(useTimeVaryingCovariates) || is.null(table)) {
      return(table)
    }
    return(dplyr::mutate(table, useTimeVaryingCovariates = useTimeVaryingCovariates[i], .after = "graceRegime"))
  }
  key <- c("strategyId", "model", "graceRegime", if (!is.null(useTimeVaryingCovariates)) "useTimeVaryingCovariates", "day")
  positivity <- dplyr::bind_rows(lapply(seq_along(positivities), function(i) withSwitch(dplyr::as_tibble(positivities[[i]]), i)))
  keep <- !duplicated(positivity[, key])
  positivity <- positivity[keep, ]
  positivity <- positivity[order(positivity$strategyId), ]
  predictions <- dplyr::bind_rows(lapply(seq_along(positivities), function(i) withSwitch(attr(positivities[[i]], "predictions"), i)))
  predictions <- predictions[!duplicated(predictions[, c(key, "rowId")]), ]
  attr(positivity, "predictions") <- predictions[order(predictions$strategyId), ]
  attr(positivity, "threshold") <- attr(positivities[[1]], "threshold")
  attr(positivity, "strategyLabels") <- attr(positivities[[1]], "strategyLabels")
  levels <- lapply(seq_along(positivities), function(i) withSwitch(attr(positivities[[i]], "timeVarying"), i))
  if (!all(vapply(levels, is.null, logical(1)))) {
    levels <- dplyr::bind_rows(levels)
    levels <- levels[!duplicated(levels[, c(key, "covariateId", "level")]), ]
    attr(positivity, "timeVarying") <- levels[order(levels$strategyId), ]
  }
  class(positivity) <- c("CcwPositivity", class(positivity))
  return(positivity)
}

.summarizeBalance <- function(balance, threshold) {
  before <- abs(balance$beforeMatchingStdDiff)
  after <- abs(balance$afterMatchingStdDiff)
  return(tibble(
    covariates = nrow(balance),
    maxAbsStdDiffBefore = if (all(is.na(before))) NA_real_ else max(before, na.rm = TRUE),
    maxAbsStdDiffAfter = if (all(is.na(after))) NA_real_ else max(after, na.rm = TRUE),
    aboveThresholdBefore = sum(before > threshold, na.rm = TRUE),
    aboveThresholdAfter = sum(after > threshold, na.rm = TRUE)
  ))
}

#' @export
print.CcwDiagnostics <- function(x, ...) {
  thresholds <- x$thresholds
  writeLines("Clone-censor-weight diagnostics")
  writeLines("")
  writeLines(sprintf("Covariate balance at tau + 1 (SDM threshold %s):", format(thresholds$sdmThreshold)))
  balance <- as.data.frame(x$balance)
  balance$specified <- x$variants$specified[match(balance$variant, x$variants$variant)]
  print(balance, row.names = FALSE, digits = 3)
  writeLines("")
  .printSelectionFlags(x$gracePeriodSelection)
  writeLines("")
  calibration <- as.data.frame(x$calibration)
  # (useTimeVaryingCovariates only for data with time-varying covariates.)
  overall <- calibration[calibration$grouping == "overall", intersect(c("strategyId", "model", "covariateTimeInteraction", "graceRegime", "useTimeVaryingCovariates", "persons", "observed", "predicted"), colnames(calibration))]
  groups <- calibration[calibration$grouping == "prediction", ]
  key <- function(d) paste(d$strategyId, d$model, d$covariateTimeInteraction, d$graceRegime, d$useTimeVaryingCovariates)
  overall$largestGroupGap <- as.vector(tapply(abs(groups$observed - groups$predicted), key(groups), max)[key(overall)])
  writeLines("Calibration at the end of the grace period (in the large, and the largest gap over groups of the prediction):")
  print(overall, row.names = FALSE, digits = 3)
  writeLines("")
  weights <- as.data.frame(x$weightSummary)
  weights <- weights[weights$truncation == "after", ]
  worst <- do.call(rbind, lapply(split(weights, list(weights$variant, weights$strategyId, weights$scale), drop = TRUE), function(d) {
    data.frame(variant = d$variant[1], strategyId = d$strategyId[1], scale = d$scale[1], maxWeight = max(d$maxWeight), minEffectiveSampleShare = min(d$effectiveSampleShare))
  }))
  worst$flag <- ifelse(worst$maxWeight > thresholds$maxWeightThreshold | worst$minEffectiveSampleShare < thresholds$essFractionThreshold, "FLAG", "")
  writeLines(sprintf("Weights after truncation (flagged above %s or with an effective sample share below %s):", format(thresholds$maxWeightThreshold), format(thresholds$essFractionThreshold)))
  print(worst[order(worst$variant, worst$strategyId, worst$scale), ], row.names = FALSE, digits = 3)
  writeLines("")
  positivity <- as.data.frame(x$positivity)
  positivity <- positivity[, intersect(c("strategyId", "model", "graceRegime", "useTimeVaryingCovariates", "day", "persons", "min", "median", "max", "shareExtreme"), colnames(positivity))]
  writeLines(sprintf("Positivity (share of persons whose probability of following the strategy is below %s):", format(thresholds$positivityThreshold)))
  print(positivity, row.names = FALSE, digits = 3)
  if (!is.null(x$timeVaryingBalance)) {
    writeLines("")
    .printTimeVaryingBalanceSummary(x$timeVaryingBalance)
  }
  if (!is.null(x$sensitivity)) {
    writeLines("")
    print(x$sensitivity)
  }
  invisible(x)
}
