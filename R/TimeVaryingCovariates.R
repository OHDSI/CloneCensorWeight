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

# Extraction of the time-varying covariates of createTimeVaryingCovariateSettings(). The server part
# fetches the events of the custom covariates (createTimeVaryingCovariate()) and runs the
# FeatureExtraction temporal-sequence settings; the local part turns both into the interval tables of
# CloneCensorWeightData (timeVaryingCovariates, timeVaryingCovariateRef, timeVaryingAnalysisRef) in
# DuckDB. An event is (rowId, covariateId, eventDay, eventEndDay, eventValue), with days since the index
# date; eventEndDay is used by transform "current" only.

# FeatureExtraction analysis ID a becomes a + 50 for time-varying covariates, so that their covariate IDs
# (conceptId * 1000 + analysisId) differ from those of the baseline covariates of the same concepts.
# FeatureExtraction's predefined analyses use x01-x26 in each hundred, so a + 50 never meets one.
.featureExtractionAnalysisIdShift <- 50

# The server part of the extraction, on the eligible cohort table `cohortTable` (before it is dropped).
# Fetches the events of the custom covariates into table `timeVaryingEvents` of `data`, warns when their
# concept sets overlap the concepts excluded from the baseline covariates, and runs each
# FeatureExtraction temporal-sequence settings object (one call each: settings cannot be mixed in one
# call). Returns the list of FeatureExtraction CovariateData objects, which the caller must close. The
# temp tables of the custom covariates are dropped by RemoveCohortTempTables.sql (time_varying = TRUE).
.getDbTimeVaryingCovariateData <- function(connection,
                                           tempEmulationSchema,
                                           cdmDatabaseSchema,
                                           cdmVersion,
                                           exposureDatabaseSchema,
                                           exposureTable,
                                           cohortTable,
                                           settings,
                                           covariateSettings,
                                           data) {
  dbms <- DatabaseConnector::dbms(connection)
  if (length(settings$covariates) > 0) {
    specTables <- .timeVaryingSpecTables(settings)
    for (tableName in names(specTables)) {
      DatabaseConnector::insertTable(
        connection = connection,
        tableName = tableName,
        data = specTables[[tableName]],
        dropTableIfExists = TRUE,
        createTable = TRUE,
        tempTable = TRUE,
        tempEmulationSchema = tempEmulationSchema,
        progressBar = FALSE,
        camelCaseToSnakeCase = FALSE
      )
    }
    domains <- vapply(settings$covariates, function(covariate) covariate$domain, character(1))
    useDomains <- stats::setNames(as.list(.timeVaryingDomains %in% domains), paste0("use_", .timeVaryingDomains))
    sql <- do.call(.loadRenderTranslateSql, c(list(
      sqlFilename = "CreateTimeVaryingCovariateEvents.sql",
      dbms = dbms,
      tempEmulationSchema = tempEmulationSchema,
      cdm_database_schema = cdmDatabaseSchema,
      exposure_database_schema = exposureDatabaseSchema,
      exposure_table = exposureTable,
      cohort_table = cohortTable,
      last_event_day = as.integer(settings$endDay - settings$lagDays)
    ), useDomains))
    DatabaseConnector::executeSql(connection, sql, progressBar = FALSE, reportOverallTime = FALSE)
    .warnTimeVaryingConceptOverlap(connection, tempEmulationSchema, cdmDatabaseSchema, settings, covariateSettings)
    sql <- .loadRenderTranslateSql(
      sqlFilename = "GetTimeVaryingCovariateEvents.sql",
      dbms = dbms,
      tempEmulationSchema = tempEmulationSchema
    )
    DatabaseConnector::querySqlToAndromeda(connection, sql, andromeda = data, andromedaTableName = "timeVaryingEvents", snakeCaseToCamelCase = TRUE)
  }
  temporalCovariateData <- lapply(.temporalSettingsList(settings), function(temporalSettings) {
    FeatureExtraction::getDbCovariateData(
      connection = connection,
      tempEmulationSchema = tempEmulationSchema,
      cdmDatabaseSchema = cdmDatabaseSchema,
      cdmVersion = cdmVersion,
      cohortTable = cohortTable,
      cohortTableIsTemp = TRUE,
      rowIdField = "row_id",
      covariateSettings = temporalSettings
    )
  })
  return(temporalCovariateData)
}

# The FeatureExtraction settings of time-varying covariate settings, as a list.
.temporalSettingsList <- function(settings) {
  if (inherits(settings$temporalCovariateSettings, "covariateSettings")) {
    return(list(settings$temporalCovariateSettings))
  }
  return(settings$temporalCovariateSettings)
}

# The covariate IDs of the custom covariates: id * 1000 + analysisId.
.customTimeVaryingCovariateIds <- function(settings) {
  return(vapply(settings$covariates, function(covariate) covariate$id * 1000 + settings$analysisId, numeric(1)))
}

# The specification tables of the custom covariates for the server (CreateTimeVaryingCovariateEvents.sql):
# #ccw_tvc_spec, one row per covariate, with the first day of its records (min_day; for transform
# "current", of their end days), whether the event value is value_as_number (use_value), and the value
# range that selects the records of "everSinceIndex" and "withinLast" (NULL for an infinite bound; the
# range of "lastValueInRange" applies to the last value, locally); and #ccw_tvc_spec_concept, one row per
# covariate, concept and unit (NULL for any unit).
.timeVaryingSpecTables <- function(settings) {
  lagDays <- settings$lagDays
  covariateIds <- .customTimeVaryingCovariateIds(settings)
  finiteOrNa <- function(x) if (is.finite(x)) x else NA_real_
  spec <- dplyr::bind_rows(lapply(seq_along(settings$covariates), function(i) {
    covariate <- settings$covariates[[i]]
    minDay <- switch(covariate$transform,
      everSinceIndex = 0,
      withinLast = -(lagDays + covariate$windowDays - 1),
      current = -lagDays,
      -covariate$lookbackDays
    )
    selectsRecords <- !is.null(covariate$valueRange) && covariate$transform %in% c("everSinceIndex", "withinLast")
    tibble(
      covariate_id = as.integer(covariateIds[i]),
      cdm_domain = covariate$domain,
      cohort_id = if (is.null(covariate$cohortId)) NA_real_ else as.numeric(covariate$cohortId),
      transform_type = covariate$transform,
      min_day = as.integer(minDay),
      use_value = as.integer(covariate$transform %in% .lastValueTransforms),
      value_min = if (selectsRecords) finiteOrNa(covariate$valueRange[1]) else NA_real_,
      value_max = if (selectsRecords) finiteOrNa(covariate$valueRange[2]) else NA_real_
    )
  }))
  specConcept <- dplyr::bind_rows(lapply(seq_along(settings$covariates), function(i) {
    covariate <- settings$covariates[[i]]
    if (length(covariate$conceptIds) == 0) {
      return(NULL)
    }
    units <- if (length(covariate$unitConceptIds) == 0) NA_integer_ else as.integer(covariate$unitConceptIds)
    rows <- expand.grid(concept_id = as.integer(covariate$conceptIds), unit_concept_id = units)
    tibble(
      covariate_id = as.integer(covariateIds[i]),
      concept_id = rows$concept_id,
      add_descendants = as.integer(covariate$addDescendants),
      unit_concept_id = rows$unit_concept_id
    )
  }))
  if (nrow(specConcept) == 0) {
    specConcept <- tibble(covariate_id = integer(0), concept_id = integer(0), add_descendants = integer(0), unit_concept_id = integer(0))
  }
  return(list(`#ccw_tvc_spec` = as.data.frame(spec), `#ccw_tvc_spec_concept` = as.data.frame(specConcept)))
}

# Warns when the concepts of a custom covariate (with their descendants when requested) include a concept
# that is excluded from the baseline covariates (excludedCovariateConceptIds of covariateSettings, which
# runCcwAnalyses() fills with the treatments' concepts): such a covariate can encode the treatment.
.warnTimeVaryingConceptOverlap <- function(connection, tempEmulationSchema, cdmDatabaseSchema, settings, covariateSettings) {
  if (inherits(covariateSettings, "covariateSettings")) {
    covariateSettings <- list(covariateSettings)
  }
  excluded <- unique(unlist(lapply(covariateSettings, function(x) x$excludedCovariateConceptIds)))
  ancestors <- unique(unlist(lapply(covariateSettings, function(x) if (isTRUE(x$addDescendantsToExclude)) x$excludedCovariateConceptIds)))
  if (length(excluded) == 0) {
    return(invisible(NULL))
  }
  sql <- .loadRenderTranslateSql(
    sqlFilename = "GetTimeVaryingCovariateOverlap.sql",
    dbms = DatabaseConnector::dbms(connection),
    tempEmulationSchema = tempEmulationSchema,
    cdm_database_schema = cdmDatabaseSchema,
    excluded_concept_ids = excluded,
    excluded_ancestor_ids = if (length(ancestors) == 0) "" else ancestors
  )
  overlapIds <- DatabaseConnector::querySql(connection, sql, snakeCaseToCamelCase = TRUE)$covariateId
  if (length(overlapIds) > 0) {
    covariateIds <- .customTimeVaryingCovariateIds(settings)
    labels <- vapply(settings$covariates[covariateIds %in% overlapIds], function(covariate) {
      sprintf("%d (%s)", as.integer(covariate$id), covariate$covariateName)
    }, character(1))
    warning(sprintf(
      "Time-varying covariate(s) %s use concepts that are excluded from the baseline covariates (excludedCovariateConceptIds of covariateSettings, such as the treatments' concepts): such a covariate can encode the treatment itself",
      paste(labels, collapse = ", ")
    ), call. = FALSE)
  }
  invisible(NULL)
}

# The local part of the extraction: builds the tables timeVaryingCovariates, timeVaryingCovariateRef and
# timeVaryingAnalysisRef in `data` (whose cohorts and analysisRef are already cast) from the events of the
# custom covariates (table timeVaryingEvents of `data`, when there are custom covariates) and from the
# FeatureExtraction CovariateData objects of `temporalCovariateData`, which are converted in their own
# Andromeda, so only their intervals and references are copied. Stops when a time-varying analysis ID is
# also a baseline analysis ID, or two time-varying covariates or sources share an ID. Returns
# metaData$timeVaryingCovariates: list(endDay, lagDays, counts), where counts holds the rows fetched, the
# events and the intervals per analysis, and the change points per index date (days 1..endDay on which
# a value changes).
.buildTimeVaryingCovariates <- function(data, settings, temporalCovariateData = list()) {
  endDay <- as.integer(settings$endDay)
  lagDays <- as.integer(settings$lagDays)
  refs <- list()
  analysisRefs <- list()
  counts <- list()
  intervalTables <- character(0)

  if (length(settings$covariates) > 0) {
    analysisId <- as.numeric(settings$analysisId)
    covariateIds <- .customTimeVaryingCovariateIds(settings)
    transforms <- vapply(settings$covariates, function(covariate) covariate$transform, character(1))
    rangeBound <- function(covariate, i) {
      if (covariate$transform == "lastValueInRange" && is.finite(covariate$valueRange[i])) covariate$valueRange[i] else NA_real_
    }
    data$timeVaryingSpec <- tibble(
      covariateId = covariateIds,
      analysisId = analysisId,
      transform = transforms,
      windowDays = vapply(settings$covariates, function(covariate) as.integer(c(covariate$windowDays, NA)[1]), integer(1)),
      valueMin = vapply(settings$covariates, rangeBound, numeric(1), i = 1),
      valueMax = vapply(settings$covariates, rangeBound, numeric(1), i = 2)
    )
    .timeVaryingIntervals(data, "timeVaryingEvents", "timeVaryingSpec", "timeVaryingIntervals0", endDay, lagDays)
    events <- .countByAnalysis(data, "timeVaryingEvents", "timeVaryingSpec")
    counts[[1]] <- tibble(
      analysisId = analysisId,
      rawRows = sum(events$n),
      events = sum(events$n),
      intervals = sum(.countByAnalysis(data, "timeVaryingIntervals0", "timeVaryingSpec")$n)
    )
    data$timeVaryingEvents <- NULL
    data$timeVaryingSpec <- NULL
    intervalTables <- "timeVaryingIntervals0"
    refs[[1]] <- tibble(
      covariateId = covariateIds,
      covariateName = vapply(settings$covariates, function(covariate) covariate$covariateName, character(1)),
      analysisId = analysisId,
      conceptId = vapply(settings$covariates, function(covariate) {
        if (length(covariate$conceptIds) == 1) as.numeric(covariate$conceptIds) else NA_real_
      }, numeric(1)),
      transform = transforms,
      isBinary = dplyr::if_else(transforms == "lastValue", "N", "Y"),
      source = "custom"
    )
    analysisRefs[[1]] <- tibble(
      analysisId = analysisId,
      analysisName = "CustomTimeVarying",
      domainId = "Custom",
      startDay = 0,
      endDay = as.numeric(endDay),
      isBinary = if (any(transforms == "lastValue")) "N" else "Y",
      missingMeansZero = "Y"
    )
  }

  temporalSettingsList <- .temporalSettingsList(settings)
  featureExtractionAnalysisIds <- numeric(0)
  for (i in seq_along(temporalCovariateData)) {
    converted <- .convertTemporalCovariateData(
      temporalCovariateData[[i]],
      cohorts = dplyr::select(data$cohorts, "rowId", "daysToObsEnd"),
      timeInterval = temporalSettingsList[[i]]$timeInterval,
      endDay = endDay,
      lagDays = lagDays
    )
    tableName <- sprintf("timeVaryingIntervals%d", i)
    data[[tableName]] <- temporalCovariateData[[i]]$timeVaryingIntervals
    intervalTables <- c(intervalTables, tableName)
    refs[[length(refs) + 1]] <- converted$ref
    analysisRefs[[length(analysisRefs) + 1]] <- converted$analysisRef
    counts[[length(counts) + 1]] <- converted$counts
    featureExtractionAnalysisIds <- c(featureExtractionAnalysisIds, converted$analysisRef$analysisId)
  }

  ref <- dplyr::bind_rows(refs)
  analysisRef <- dplyr::bind_rows(analysisRefs)
  clash <- intersect(analysisRef$analysisId, .andromedaSql(data, "SELECT analysisId FROM analysisRef;")$analysisId)
  if (length(clash) > 0) {
    stop(sprintf(
      "Time-varying analysis ID(s) %s are also baseline analysis IDs (analysisRef): change analysisId of createTimeVaryingCovariateSettings() or the baseline covariate settings",
      paste(clash, collapse = ", ")
    ))
  }
  if (length(settings$covariates) > 0 && settings$analysisId %in% featureExtractionAnalysisIds) {
    stop(sprintf(
      "The analysisId of the custom time-varying covariates (%d) is also the analysis ID of FeatureExtraction temporal covariates (their analysis ID plus %d): change analysisId of createTimeVaryingCovariateSettings()",
      as.integer(settings$analysisId), .featureExtractionAnalysisIdShift
    ))
  }
  if (anyDuplicated(ref$covariateId)) {
    stop(sprintf(
      "Time-varying covariate IDs %s come from more than one source (for example two temporalCovariateSettings with the same analysis and concepts)",
      paste(utils::head(unique(ref$covariateId[duplicated(ref$covariateId)]), 5), collapse = ", ")
    ))
  }
  analysisRef <- analysisRef[!duplicated(analysisRef$analysisId), ]

  .andromedaExecute(data, sprintf(
    "CREATE TABLE timeVaryingCovariates AS SELECT * FROM (%s) ORDER BY rowId, covariateId, startDay;",
    paste(sprintf("SELECT * FROM %s", intervalTables), collapse = " UNION ALL ")
  ))
  for (tableName in intervalTables) {
    data[[tableName]] <- NULL
  }
  data$timeVaryingCovariateRef <- ref
  data$timeVaryingAnalysisRef <- analysisRef

  analysisCounts <- dplyr::bind_rows(counts) |>
    dplyr::group_by(.data$analysisId) |>
    dplyr::summarise(dplyr::across(c("rawRows", "events", "intervals"), sum)) |>
    dplyr::arrange(.data$analysisId)
  changePoints <- .andromedaSql(data, sprintf("
    SELECT COALESCE(AVG(changes), 0) AS mean,
      COALESCE(MAX(changes), 0) AS maximum
    FROM (
      SELECT cohorts.rowId,
        COUNT(DISTINCT changePoints.day) AS changes
      FROM cohorts
      LEFT JOIN (
        SELECT rowId, startDay AS day FROM timeVaryingCovariates WHERE startDay > 0
        UNION ALL
        SELECT rowId, endDay + 1 AS day FROM timeVaryingCovariates WHERE endDay < %d
      ) changePoints
        ON cohorts.rowId = changePoints.rowId
      GROUP BY cohorts.rowId
    );", endDay))
  changePoints <- c(mean = as.numeric(changePoints$mean), maximum = as.numeric(changePoints$maximum))
  message(sprintf(
    "Time-varying covariates through day %d: %s; change points per index date: mean %.2f, maximum %.0f",
    endDay,
    paste(sprintf(
      "analysis %.0f: %.0f rows fetched, %.0f events, %.0f intervals",
      analysisCounts$analysisId, analysisCounts$rawRows, analysisCounts$events, analysisCounts$intervals
    ), collapse = "; "),
    changePoints["mean"], changePoints["maximum"]
  ))
  return(list(
    endDay = endDay,
    lagDays = lagDays,
    counts = list(analyses = analysisCounts, changePointsPerIndexDate = changePoints)
  ))
}

# Converts the output of one FeatureExtraction temporal-sequence settings object (CovariateData
# `covariateData`) into intervals, in its own Andromeda (table timeVaryingIntervals), and returns its
# references and counts. `cohorts` (rowId, daysToObsEnd) is copied into it. A row of time bin timeId holds the records of days (-timeId - 1) * timeInterval
# + 1 to -timeId * timeInterval, so its event day is the last day of the bin (exact for timeInterval =
# 1). FeatureExtraction does not stop at the end of observation, so events after daysToObsEnd are dropped,
# as are those after endDay - lagDays. Rows without a time (demographics, for example) are dropped with a
# message. Binary analyses give "everSinceIndex" covariates, the others "lastValue" covariates; analysis
# IDs are raised by 50 (.featureExtractionAnalysisIdShift).
.convertTemporalCovariateData <- function(covariateData, cohorts, timeInterval, endDay, lagDays) {
  shift <- .featureExtractionAnalysisIdShift
  if (!"timeId" %in% colnames(covariateData$covariates)) {
    # An empty result has no timeId column
    .andromedaExecute(covariateData, "ALTER TABLE covariates ADD COLUMN timeId DOUBLE;")
  }
  rowCounts <- .andromedaSql(covariateData, "
    SELECT covariateRef.analysisId,
      COUNT(*) AS n,
      SUM(CASE WHEN covariates.timeId IS NULL THEN 1 ELSE 0 END) AS withoutTime
    FROM covariates
    INNER JOIN covariateRef
      ON covariates.covariateId = covariateRef.covariateId
    GROUP BY covariateRef.analysisId;")
  rowCounts$n <- as.numeric(rowCounts$n)
  rowCounts$withoutTime <- as.numeric(rowCounts$withoutTime)
  if (sum(rowCounts$withoutTime) > 0) {
    message(sprintf(
      "Dropping %.0f rows of FeatureExtraction temporal covariates without a time (analysis IDs %s): they do not vary over time",
      sum(rowCounts$withoutTime), paste(rowCounts$analysisId[rowCounts$withoutTime > 0], collapse = ", ")
    ))
  }
  keptAnalysisIds <- rowCounts$analysisId[rowCounts$n > rowCounts$withoutTime]
  analysisIdList <- if (length(keptAnalysisIds) == 0) "NULL" else paste(keptAnalysisIds, collapse = ", ")

  covariateData$timeVaryingCohorts <- cohorts
  .andromedaExecute(covariateData, sprintf("
    CREATE TABLE timeVaryingSpec AS
    SELECT covariateRef.covariateId + %1$d AS covariateId,
      covariateRef.analysisId + %1$d AS analysisId,
      CASE WHEN analysisRef.isBinary = 'N' THEN 'lastValue' ELSE 'everSinceIndex' END AS transform,
      CAST(NULL AS INTEGER) AS windowDays,
      CAST(NULL AS DOUBLE) AS valueMin,
      CAST(NULL AS DOUBLE) AS valueMax
    FROM covariateRef
    INNER JOIN analysisRef
      ON covariateRef.analysisId = analysisRef.analysisId
    WHERE covariateRef.analysisId IN (%2$s);", shift, analysisIdList))
  .andromedaExecute(covariateData, sprintf("
    CREATE TABLE timeVaryingEvents AS
    SELECT CAST(covariates.rowId AS INTEGER) AS rowId,
      covariates.covariateId + %1$d AS covariateId,
      CAST(-covariates.timeId * %2$d AS INTEGER) AS eventDay,
      CAST(-covariates.timeId * %2$d AS INTEGER) AS eventEndDay,
      CAST(covariates.covariateValue AS DOUBLE) AS eventValue
    FROM covariates
    INNER JOIN timeVaryingCohorts
      ON covariates.rowId = timeVaryingCohorts.rowId
    WHERE covariates.timeId IS NOT NULL
      AND -covariates.timeId * %2$d <= timeVaryingCohorts.daysToObsEnd
      AND -covariates.timeId * %2$d <= %3$d;", shift, as.integer(timeInterval), endDay - lagDays))
  covariateData$timeVaryingCohorts <- NULL
  .timeVaryingIntervals(covariateData, "timeVaryingEvents", "timeVaryingSpec", "timeVaryingIntervals", endDay, lagDays)
  events <- .countByAnalysis(covariateData, "timeVaryingEvents", "timeVaryingSpec")
  intervals <- .countByAnalysis(covariateData, "timeVaryingIntervals", "timeVaryingSpec")
  counts <- tibble(
    analysisId = as.numeric(keptAnalysisIds) + shift,
    rawRows = (rowCounts$n - rowCounts$withoutTime)[match(keptAnalysisIds, rowCounts$analysisId)]
  )
  counts$events <- events$n[match(counts$analysisId, events$analysisId)]
  counts$intervals <- intervals$n[match(counts$analysisId, intervals$analysisId)]
  counts$events[is.na(counts$events)] <- 0
  counts$intervals[is.na(counts$intervals)] <- 0
  covariateData$timeVaryingEvents <- NULL

  ref <- .andromedaSql(covariateData, sprintf("
    SELECT timeVaryingSpec.covariateId,
      covariateRef.covariateName,
      timeVaryingSpec.analysisId,
      covariateRef.conceptId,
      timeVaryingSpec.transform
    FROM timeVaryingSpec
    INNER JOIN covariateRef
      ON timeVaryingSpec.covariateId = covariateRef.covariateId + %d
    ORDER BY timeVaryingSpec.covariateId;", shift))
  covariateData$timeVaryingSpec <- NULL
  ref <- tibble(
    covariateId = as.numeric(ref$covariateId),
    covariateName = as.character(ref$covariateName),
    analysisId = as.numeric(ref$analysisId),
    conceptId = as.numeric(ref$conceptId),
    transform = as.character(ref$transform),
    isBinary = dplyr::if_else(ref$transform == "lastValue", "N", "Y"),
    source = rep("featureExtraction", nrow(ref))
  )
  analysisRef <- .andromedaSql(covariateData, sprintf(
    "SELECT * FROM analysisRef WHERE analysisId IN (%s) ORDER BY analysisId;", analysisIdList
  ))
  analysisRef <- tibble(
    analysisId = as.numeric(analysisRef$analysisId) + shift,
    analysisName = paste0("TimeVarying", analysisRef$analysisName),
    domainId = as.character(analysisRef$domainId),
    startDay = rep(0, nrow(analysisRef)),
    endDay = rep(as.numeric(endDay), nrow(analysisRef)),
    isBinary = as.character(analysisRef$isBinary),
    missingMeansZero = as.character(analysisRef$missingMeansZero)
  )
  return(list(ref = ref, analysisRef = analysisRef, counts = counts))
}

# The number of rows of `tableName` per analysis (column analysisId of `specTable`, by covariateId), in
# `andromeda`.
.countByAnalysis <- function(andromeda, tableName, specTable) {
  counts <- .andromedaSql(andromeda, sprintf("
    SELECT %2$s.analysisId,
      COUNT(*) AS n
    FROM %1$s
    INNER JOIN %2$s
      ON %1$s.covariateId = %2$s.covariateId
    GROUP BY %2$s.analysisId;", tableName, specTable))
  counts$n <- as.numeric(counts$n)
  return(counts)
}

# Turns the events of `eventsTable` into the intervals of table `intervalsTable` (the columns of the
# timeVaryingCovariates table), in `andromeda`, by the transform of each covariate in `specTable`
# (covariateId, transform, windowDays, and valueMin and valueMax for "lastValueInRange", NULL for an
# infinite bound). A record of day d acts from day d + lagDays:
# - everSinceIndex: from the first event day plus the lag to endDay;
# - withinLast: days d + lagDays to d + windowDays - 1 + lagDays of each event day d;
# - current: days s + lagDays to e + lagDays of each span s..e;
# - lastValue: the value of each event day (the mean of the day) from that day plus the lag to the day
#   before the next event day plus the lag, or endDay;
# - lastValueInRange: 1 on the days of lastValue whose value lies in [valueMin, valueMax].
# Intervals are clipped to days 0..endDay; the runs of withinLast, current and lastValueInRange are merged
# when they overlap or touch, so the intervals of a row and covariate do not overlap. Duplicate clipped
# spans are removed first, so that ORDER BY startDay, endDay is a total order within a row and covariate
# and the two windows of the merge order them alike. Zero values are not stored.
.timeVaryingIntervals <- function(andromeda, eventsTable, specTable, intervalsTable, endDay, lagDays) {
  .andromedaExecute(andromeda, sprintf("
    CREATE TABLE %3$s AS
    WITH events AS (
      SELECT events.rowId,
        events.covariateId,
        events.eventDay,
        events.eventEndDay,
        events.eventValue,
        spec.transform,
        spec.windowDays,
        spec.valueMin,
        spec.valueMax
      FROM %1$s events
      INNER JOIN %2$s spec
        ON events.covariateId = spec.covariateId
    ),
    lastValues AS (
      SELECT rowId,
        covariateId,
        transform,
        valueMin,
        valueMax,
        eventDay + %5$d AS startDay,
        COALESCE(LEAD(eventDay) OVER (PARTITION BY rowId, covariateId ORDER BY eventDay) - 1 + %5$d, %4$d) AS endDay,
        value
      FROM (
        SELECT rowId,
          covariateId,
          eventDay,
          transform,
          valueMin,
          valueMax,
          AVG(eventValue) AS value
        FROM events
        WHERE transform IN ('lastValue', 'lastValueInRange')
        GROUP BY rowId, covariateId, eventDay, transform, valueMin, valueMax
      ) daily
    ),
    spans AS (
      SELECT DISTINCT rowId,
        covariateId,
        GREATEST(startDay, 0) AS startDay,
        LEAST(endDay, %4$d) AS endDay
      FROM (
        SELECT rowId, covariateId, eventDay + %5$d AS startDay, eventDay + windowDays - 1 + %5$d AS endDay
        FROM events
        WHERE transform = 'withinLast'
        UNION ALL
        SELECT rowId, covariateId, eventDay + %5$d AS startDay, eventEndDay + %5$d AS endDay
        FROM events
        WHERE transform = 'current'
        UNION ALL
        SELECT rowId, covariateId, startDay, endDay
        FROM lastValues
        WHERE transform = 'lastValueInRange'
          AND (valueMin IS NULL OR value >= valueMin)
          AND (valueMax IS NULL OR value <= valueMax)
      ) unclipped
      WHERE GREATEST(startDay, 0) <= LEAST(endDay, %4$d)
    ),
    islands AS (
      SELECT rowId,
        covariateId,
        startDay,
        endDay,
        SUM(newIsland) OVER (PARTITION BY rowId, covariateId ORDER BY startDay, endDay ROWS UNBOUNDED PRECEDING) AS island
      FROM (
        SELECT rowId,
          covariateId,
          startDay,
          endDay,
          CASE
            WHEN startDay <= MAX(endDay) OVER (PARTITION BY rowId, covariateId ORDER BY startDay, endDay ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) + 1
              THEN 0
            ELSE 1
          END AS newIsland
        FROM spans
      ) flagged
    ),
    intervals AS (
      SELECT rowId, covariateId, MIN(eventDay) + %5$d AS startDay, %4$d AS endDay, 1.0 AS covariateValue
      FROM events
      WHERE transform = 'everSinceIndex'
      GROUP BY rowId, covariateId
      UNION ALL
      SELECT rowId, covariateId, GREATEST(startDay, 0) AS startDay, LEAST(endDay, %4$d) AS endDay, value AS covariateValue
      FROM lastValues
      WHERE transform = 'lastValue'
      UNION ALL
      SELECT rowId, covariateId, MIN(startDay) AS startDay, MAX(endDay) AS endDay, 1.0 AS covariateValue
      FROM islands
      GROUP BY rowId, covariateId, island
    )
    SELECT CAST(rowId AS INTEGER) AS rowId,
      CAST(covariateId AS DOUBLE) AS covariateId,
      CAST(startDay AS INTEGER) AS startDay,
      CAST(endDay AS INTEGER) AS endDay,
      CAST(covariateValue AS DOUBLE) AS covariateValue
    FROM intervals
    WHERE startDay <= endDay
      AND covariateValue != 0;", eventsTable, specTable, intervalsTable, as.integer(endDay), as.integer(lagDays)))
  invisible(NULL)
}
