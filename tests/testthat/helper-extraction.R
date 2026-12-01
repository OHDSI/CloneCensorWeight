# Fixtures and the reference implementation for the extraction tests (test-extraction*.R).

# Cohort IDs of the Eunomia design built by createExtractionTestDatabase().
extractionIds <- list(
  targetId = 101, # all ankle sprains (concept 81151) of persons with person_id divisible by 10, plus extractionBoundary
  treatmentId = 102, # ibuprofen (1177480) drug eras, plus hand-made eras for prior-use edge cases
  comparatorTreatmentId = 103, # acetaminophen (1125315) drug eras
  outcomeIds = c(3, 1) # Eunomia's GI bleed and celecoxib cohorts (Eunomia::createCohorts), plus extractionBoundary
)

# Offsets (days relative to the first index date) of hand-made treatment eras, one per person, and
# whether they are prior use when the lookback is 365 days: an era is prior use when it overlaps days
# -365 to -1.
extractionEdgeEras <- data.frame(
  startOffset = c(-400, -500, 0, -1, -10),
  endOffset = c(-365, -366, 10, 5, 0),
  priorUse = c(TRUE, FALSE, FALSE, TRUE, TRUE)
)

# Hand-made persons for the boundaries of eligibility and of the outcome window, each with one entry in
# the eligible cohort. Their person IDs are odd, so they have no death records. `entries` gives the
# expected result of each entry (kept or dropped) under three sets of arguments:
# - keptDefault: the default arguments (washout 365 days, prior-use lookback 365 days);
# - keptStudy: washoutPeriod = 0, firstOnly = FALSE, priorUseLookback = 180, studyStartDate = "19800101"
#   and studyEndDate = "20101231";
# - keptWashout100: washoutPeriod = 100 and removeSubjectsWithPriorTreatment = FALSE.
# "secondObsPeriod" has two observation periods with a gap; its index date is 100 days into the second,
# and the first holds a treatment era (days -251 to -176) and an outcome (day -220).
# `outcomes` (outcome cohort 3) are stored when the outcome is in the index observation period.
extractionBoundary <- list(
  entries = data.frame(
    personId = seq(990001, by = 2, length.out = 11),
    case = c(
      "washoutExact", "washoutShort", "obsStart", "studyStart", "beforeStudyStart", "studyEnd",
      "afterStudyEnd", "cohortEndAfterStudyEnd", "outcomeAtObsEnd", "outcomeAtObsStart", "secondObsPeriod"
    ),
    cohortStartDate = as.Date(c(
      "2004-12-31", "2004-12-30", "2004-01-01", "1980-01-01", "1979-12-31", "2010-12-31",
      "2011-01-01", "2010-06-01", "2003-01-01", "2003-01-01", "2005-06-09"
    )),
    cohortEndDate = as.Date(c(
      "2005-01-31", "2005-01-30", "2004-01-31", "1980-01-31", "1980-01-30", "2011-01-30",
      "2011-01-31", "2011-03-01", "2003-01-31", "2003-01-31", "2005-06-30"
    )),
    keptDefault = c(TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE),
    keptStudy = c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, TRUE, FALSE),
    keptWashout100 = c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE)
  ),
  observationPeriods = data.frame(
    case = c(
      "washoutExact", "washoutShort", "obsStart", "studyStart", "beforeStudyStart", "studyEnd",
      "afterStudyEnd", "cohortEndAfterStudyEnd", "outcomeAtObsEnd", "outcomeAtObsStart", "secondObsPeriod",
      "secondObsPeriod"
    ),
    startDate = as.Date(c(
      "2004-01-01", "2004-01-01", "2004-01-01", "1975-01-01", "1975-01-01", "2005-01-01",
      "2005-01-01", "2005-01-01", "2001-01-01", "2001-01-01", "2001-01-01", "2005-03-01"
    )),
    endDate = as.Date(c(
      "2012-12-31", "2012-12-31", "2012-12-31", "1985-12-31", "1985-12-31", "2015-12-31",
      "2015-12-31", "2015-12-31", "2008-12-31", "2008-12-31", "2004-12-31", "2012-12-31"
    ))
  ),
  outcomes = data.frame(
    case = c(
      "outcomeAtObsEnd", "outcomeAtObsEnd", "outcomeAtObsStart", "outcomeAtObsStart", "secondObsPeriod",
      "secondObsPeriod"
    ),
    outcomeDate = as.Date(c("2008-12-31", "2009-01-01", "2001-01-01", "2000-12-31", "2004-11-01", "2005-04-01")),
    stored = c(TRUE, FALSE, TRUE, FALSE, FALSE, TRUE)
  ),
  eras = data.frame(
    case = "secondObsPeriod",
    startDate = as.Date("2004-10-01"),
    endDate = as.Date("2004-12-15")
  )
)

# The person ID of a case in extractionBoundary.
boundaryPersonId <- function(case) {
  return(extractionBoundary$entries$personId[match(case, extractionBoundary$entries$case)])
}

# Inserts the persons, observation periods, eligible-cohort entries, treatment eras (cohort 102) and
# outcomes (cohort 3) of extractionBoundary.
insertExtractionBoundaryRows <- function(connection) {
  sqlDate <- function(x) sprintf("CAST('%s' AS DATE)", format(x, "%Y%m%d"))
  entries <- extractionBoundary$entries
  periods <- extractionBoundary$observationPeriods
  outcomes <- extractionBoundary$outcomes
  eras <- extractionBoundary$eras
  insertCohortSql <- "INSERT INTO main.cohort (cohort_definition_id, subject_id, cohort_start_date, cohort_end_date) VALUES (%d, %d, %s, %s);"
  sql <- c(
    sprintf(
      "INSERT INTO main.person (person_id, gender_concept_id, year_of_birth, month_of_birth, day_of_birth, race_concept_id, ethnicity_concept_id) VALUES (%d, %d, 1950, 1, 1, 0, 0);",
      entries$personId,
      rep(c(8507L, 8532L), length.out = nrow(entries))
    ),
    sprintf(
      "INSERT INTO main.observation_period (observation_period_id, person_id, observation_period_start_date, observation_period_end_date, period_type_concept_id) VALUES (%d, %d, %s, %s, 44814724);",
      990000L + seq_len(nrow(periods)),
      boundaryPersonId(periods$case),
      sqlDate(periods$startDate),
      sqlDate(periods$endDate)
    ),
    sprintf(insertCohortSql, extractionIds$targetId, entries$personId, sqlDate(entries$cohortStartDate), sqlDate(entries$cohortEndDate)),
    sprintf(insertCohortSql, extractionIds$treatmentId, boundaryPersonId(eras$case), sqlDate(eras$startDate), sqlDate(eras$endDate)),
    sprintf(insertCohortSql, 3L, boundaryPersonId(outcomes$case), sqlDate(outcomes$outcomeDate), sqlDate(outcomes$outcomeDate))
  )
  DatabaseConnector::renderTranslateExecuteSql(
    connection = connection,
    sql = paste(sql, collapse = "\n"),
    progressBar = FALSE,
    reportOverallTime = FALSE
  )
}

# Creates a copy of the Eunomia GiBleed database with Eunomia's cohorts 1-4, the cohorts in
# `extractionIds`, and death records (none in Eunomia): death on the last day of observation for
# persons with person_id divisible by 20, a second, earlier death record (100 days before the end of
# observation) for those divisible by 40, and a death on the first day of observation (before most
# index dates) for those divisible by 30. Hand-made treatment eras (extractionEdgeEras) are added for
# five persons whose first index date has 365 days of prior observation and no other prior use. The
# hand-made persons of extractionBoundary are added last.
# Returns the connection details, with the persons of the edge cases as attribute "edgePersons".
createExtractionTestDatabase <- function() {
  databaseFile <- tempfile(fileext = ".sqlite")
  connectionDetails <- tryCatch(
    suppressMessages(Eunomia::getEunomiaConnectionDetails(databaseFile = databaseFile)),
    error = function(e) NULL
  )
  if (is.null(connectionDetails)) {
    testthat::skip("Eunomia GiBleed data could not be loaded")
  }
  suppressMessages(Eunomia::createCohorts(connectionDetails))
  connection <- DatabaseConnector::connect(connectionDetails)
  on.exit(DatabaseConnector::disconnect(connection))
  sql <- "
    INSERT INTO main.cohort (cohort_definition_id, subject_id, cohort_start_date, cohort_end_date)
    SELECT @target_id, person_id, condition_start_date, MAX(COALESCE(condition_end_date, condition_start_date))
    FROM main.condition_occurrence
    WHERE condition_concept_id = 81151 AND person_id % 10 = 0
    GROUP BY person_id, condition_start_date;

    INSERT INTO main.cohort (cohort_definition_id, subject_id, cohort_start_date, cohort_end_date)
    SELECT @treatment_id, person_id, drug_era_start_date, drug_era_end_date
    FROM main.drug_era
    WHERE drug_concept_id = 1177480;

    INSERT INTO main.cohort (cohort_definition_id, subject_id, cohort_start_date, cohort_end_date)
    SELECT @comparator_treatment_id, person_id, drug_era_start_date, drug_era_end_date
    FROM main.drug_era
    WHERE drug_concept_id = 1125315;

    INSERT INTO main.death (person_id, death_date, death_type_concept_id)
    SELECT person_id, observation_period_end_date, 32817
    FROM main.observation_period
    WHERE person_id % 20 = 0;

    INSERT INTO main.death (person_id, death_date, death_type_concept_id)
    SELECT person_id, DATEADD(DAY, -100, observation_period_end_date), 32817
    FROM main.observation_period
    WHERE person_id % 40 = 0;

    INSERT INTO main.death (person_id, death_date, death_type_concept_id)
    SELECT person_id, observation_period_start_date, 32817
    FROM main.observation_period
    WHERE person_id % 30 = 0;"
  DatabaseConnector::renderTranslateExecuteSql(
    connection = connection,
    sql = sql,
    target_id = extractionIds$targetId,
    treatment_id = extractionIds$treatmentId,
    comparator_treatment_id = extractionIds$comparatorTreatmentId,
    progressBar = FALSE,
    reportOverallTime = FALSE
  )

  # Persons for the hand-made eras: first index date with 365 days of prior observation and no
  # treatment era overlapping days -365 to -1, and not dying on the first day of observation.
  tables <- fetchExtractionTables(connection)
  firstIndex <- tables$target[order(tables$target$subjectId, tables$target$cohortStartDate), ]
  firstIndex <- firstIndex[!duplicated(firstIndex$subjectId), ]
  firstIndex <- merge(firstIndex, tables$observationPeriods, by.x = "subjectId", by.y = "personId")
  firstIndex <- firstIndex[
    firstIndex$cohortStartDate >= firstIndex$observationPeriodStartDate + 365 &
      firstIndex$cohortStartDate <= firstIndex$observationPeriodEndDate &
      firstIndex$subjectId %% 30 != 0,
  ]
  priorUse <- merge(firstIndex, tables$exposures, by = "subjectId", suffixes = c("", "Exposure"))
  priorUse <- priorUse[
    priorUse$cohortStartDateExposure < priorUse$cohortStartDate &
      priorUse$cohortEndDateExposure >= priorUse$cohortStartDate - 365,
  ]
  candidates <- sort(setdiff(firstIndex$subjectId, priorUse$subjectId))
  edgePersons <- candidates[seq_len(nrow(extractionEdgeEras))]
  for (i in seq_along(edgePersons)) {
    DatabaseConnector::renderTranslateExecuteSql(
      connection = connection,
      sql = "
        INSERT INTO main.cohort (cohort_definition_id, subject_id, cohort_start_date, cohort_end_date)
        SELECT @treatment_id, subject_id, DATEADD(DAY, @start_offset, first_index), DATEADD(DAY, @end_offset, first_index)
        FROM (
          SELECT subject_id, MIN(cohort_start_date) AS first_index
          FROM main.cohort
          WHERE cohort_definition_id = @target_id AND subject_id = @subject_id
          GROUP BY subject_id
        ) tmp;",
      treatment_id = extractionIds$treatmentId,
      target_id = extractionIds$targetId,
      subject_id = edgePersons[i],
      start_offset = extractionEdgeEras$startOffset[i],
      end_offset = extractionEdgeEras$endOffset[i],
      progressBar = FALSE,
      reportOverallTime = FALSE
    )
  }
  insertExtractionBoundaryRows(connection)
  attr(connectionDetails, "edgePersons") <- edgePersons
  return(connectionDetails)
}

# Fetches the raw tables the reference implementation needs, by direct SQL on the CDM.
fetchExtractionTables <- function(connection, ids = extractionIds) {
  query <- function(sql, ...) {
    result <- DatabaseConnector::renderTranslateQuerySql(connection, sql, snakeCaseToCamelCase = TRUE, ...)
    for (column in grep("Date$", colnames(result), value = TRUE)) {
      result[[column]] <- as.Date(result[[column]])
    }
    return(result)
  }
  return(list(
    target = query(
      "SELECT subject_id, cohort_start_date, cohort_end_date FROM main.cohort WHERE cohort_definition_id = @id;",
      id = ids$targetId
    ),
    exposures = query(
      "SELECT cohort_definition_id, subject_id, cohort_start_date, cohort_end_date FROM main.cohort WHERE cohort_definition_id IN (@ids);",
      ids = c(ids$treatmentId, ids$comparatorTreatmentId)
    ),
    outcomes = query(
      "SELECT cohort_definition_id, subject_id, cohort_start_date FROM main.cohort WHERE cohort_definition_id IN (@ids);",
      ids = ids$outcomeIds
    ),
    observationPeriods = query(
      "SELECT person_id, observation_period_start_date, observation_period_end_date FROM main.observation_period;"
    ),
    deaths = query("SELECT person_id, death_date FROM main.death;"),
    persons = query("SELECT person_id, gender_concept_id, year_of_birth FROM main.person;")
  ))
}

# Reference implementation of the extraction (in R, from the raw tables): returns the expected
# cohorts, treatments, outcomes and attrition (before sampling).
computeExpectedExtraction <- function(tables,
                                      args,
                                      treatmentIds = c(extractionIds$treatmentId, extractionIds$comparatorTreatmentId),
                                      outcomeIds = extractionIds$outcomeIds) {
  counts <- function(description, x) {
    data.frame(
      description = description,
      targetPersons = as.numeric(length(unique(x$subjectId))),
      comparatorPersons = 0,
      targetExposures = as.numeric(nrow(x)),
      comparatorExposures = 0
    )
  }
  lookback <- args$priorUseLookback
  cohorts <- tables$target
  attrition <- counts("Original cohorts", cohorts)
  if (args$firstOnly) {
    cohorts <- cohorts[order(cohorts$subjectId, cohorts$cohortStartDate), ]
    cohorts <- cohorts[!duplicated(cohorts$subjectId), ]
    attrition <- rbind(attrition, counts("First cohort entry only", cohorts))
  }
  cohorts <- merge(cohorts, tables$observationPeriods, by.x = "subjectId", by.y = "personId")
  cohorts <- cohorts[
    cohorts$cohortStartDate >= cohorts$observationPeriodStartDate &
      cohorts$cohortStartDate <= cohorts$observationPeriodEndDate &
      as.numeric(cohorts$cohortStartDate - cohorts$observationPeriodStartDate) >= args$washoutPeriod,
  ]
  attrition <- rbind(attrition, counts(sprintf("%d days of prior observation", args$washoutPeriod), cohorts))
  toDate <- function(x) as.Date(x, format = "%Y%m%d")
  if (args$studyStartDate != "" || args$studyEndDate != "") {
    if (args$studyStartDate != "") {
      cohorts <- cohorts[cohorts$cohortStartDate >= toDate(args$studyStartDate), ]
    }
    if (args$studyEndDate != "") {
      cohorts <- cohorts[cohorts$cohortStartDate <= toDate(args$studyEndDate), ]
    }
    attrition <- rbind(attrition, counts("Restrict to study period", cohorts))
  }
  exposures <- tables$exposures[tables$exposures$cohortDefinitionId %in% treatmentIds, ]
  if (args$removeSubjectsWithPriorTreatment && lookback > 0) {
    priorUse <- merge(cohorts, exposures, by = "subjectId", suffixes = c("", "Exposure"))
    priorUse <- priorUse[
      priorUse$cohortStartDateExposure <= priorUse$cohortStartDate - 1 &
        priorUse$cohortEndDateExposure >= priorUse$cohortStartDate - lookback,
    ]
    key <- paste(cohorts$subjectId, cohorts$cohortStartDate)
    cohorts <- cohorts[!key %in% paste(priorUse$subjectId, priorUse$cohortStartDate), ]
    attrition <- rbind(attrition, counts(sprintf("No prior treatment use in the %d days before index", lookback), cohorts))
  }

  cohorts <- cohorts[order(cohorts$subjectId, cohorts$cohortStartDate), ]
  cohortEnd <- cohorts$cohortEndDate
  observationEnd <- cohorts$observationPeriodEndDate
  if (args$studyEndDate != "") {
    cohortEnd <- pmin(cohortEnd, toDate(args$studyEndDate))
    observationEnd <- pmin(observationEnd, toDate(args$studyEndDate))
  }
  deaths <- stats::aggregate(deathDate ~ personId, data = tables$deaths, FUN = min)
  deathDate <- deaths$deathDate[match(cohorts$subjectId, deaths$personId)]
  expectedCohorts <- data.frame(
    rowId = seq_len(nrow(cohorts)),
    personSeqId = match(cohorts$subjectId, sort(unique(cohorts$subjectId))),
    personId = as.character(cohorts$subjectId),
    treatment = 1L,
    cohortStartDate = cohorts$cohortStartDate,
    daysFromObsStart = as.integer(cohorts$cohortStartDate - cohorts$observationPeriodStartDate),
    daysToCohortEnd = as.integer(cohortEnd - cohorts$cohortStartDate),
    daysToObsEnd = as.integer(observationEnd - cohorts$cohortStartDate),
    daysToDeath = as.integer(deathDate - cohorts$cohortStartDate)
  )
  index <- data.frame(
    rowId = expectedCohorts$rowId,
    subjectId = cohorts$subjectId,
    indexDate = cohorts$cohortStartDate,
    daysFromObsStart = expectedCohorts$daysFromObsStart,
    daysToObsEnd = expectedCohorts$daysToObsEnd
  )

  treatments <- merge(index, exposures, by = "subjectId")
  treatments$daysToStart <- as.integer(treatments$cohortStartDate - treatments$indexDate)
  treatments$daysToEnd <- as.integer(treatments$cohortEndDate - treatments$indexDate)
  treatments <- treatments[treatments$daysToStart <= treatments$daysToObsEnd & treatments$daysToEnd >= -lookback, ]
  expectedTreatments <- unique(data.frame(
    rowId = treatments$rowId,
    treatmentId = as.numeric(treatments$cohortDefinitionId),
    daysToStart = treatments$daysToStart,
    daysToEnd = treatments$daysToEnd
  ))

  outcomes <- merge(index, tables$outcomes[tables$outcomes$cohortDefinitionId %in% outcomeIds, ], by = "subjectId")
  outcomes$daysToEvent <- as.integer(outcomes$cohortStartDate - outcomes$indexDate)
  outcomes <- outcomes[-outcomes$daysToEvent <= outcomes$daysFromObsStart & outcomes$daysToEvent <= outcomes$daysToObsEnd, ]
  expectedOutcomes <- unique(data.frame(
    rowId = outcomes$rowId,
    outcomeId = as.numeric(outcomes$cohortDefinitionId),
    daysToEvent = outcomes$daysToEvent
  ))

  return(list(
    cohorts = expectedCohorts,
    treatments = expectedTreatments,
    outcomes = expectedOutcomes,
    attrition = attrition
  ))
}

# Sorts the rows of a data frame by all its columns and drops row names, for comparisons.
sortExtractionRows <- function(x) {
  x <- as.data.frame(x)
  x <- x[do.call(order, unname(as.list(x))), , drop = FALSE]
  rownames(x) <- NULL
  return(x)
}

# Small covariate settings for the extraction tests: gender and 5-year age group.
extractionCovariateSettings <- function() {
  return(FeatureExtraction::createCovariateSettings(
    useDemographicsGender = TRUE,
    useDemographicsAgeGroup = TRUE
  ))
}

# Hand-made records for the time-varying covariate tests, with days relative to the index date of the
# person of `role`: "A", followed for years, and "B", whose observation ends on the index date (so the
# record of day 1 is after the end of observation). Measurement 3027018, drug 956874, visit 9203 and
# condition 4329847 have no other records in Eunomia; viral sinusitis (40481087) has some, of other
# persons or outside days 0..60.
extractionTimeVaryingRecords <- list(
  condition = data.frame(
    role = c("A", "A", "A", "A", "A", "B"),
    conceptId = c(40481087, 40481087, 40481087, 4329847, 4329847, 40481087),
    day = c(-5, 3, 10, -3, 2, 1)
  ),
  drug = data.frame(role = "A", conceptId = 956874, day = c(5, 10), endDay = c(7, 12)),
  visit = data.frame(role = "A", conceptId = 9203, day = -1, endDay = 2),
  measurement = data.frame(
    role = "A",
    conceptId = 3027018,
    day = c(-40, -10, 2, 5, 5, 9),
    value = c(90, 100, 150, 130, 140, 120)
  )
)

# Inserts the records of extractionTimeVaryingRecords. `persons` has columns role, personId and indexDate.
insertTimeVaryingRecords <- function(connection, persons) {
  records <- extractionTimeVaryingRecords
  sqlDate <- function(role, day) {
    sprintf("CAST('%s' AS DATE)", format(persons$indexDate[match(role, persons$role)] + day, "%Y%m%d"))
  }
  personId <- function(role) persons$personId[match(role, persons$role)]
  id <- function(x) 990000000 + seq_len(nrow(x))
  sql <- c(
    sprintf(
      "INSERT INTO main.condition_occurrence (condition_occurrence_id, person_id, condition_concept_id, condition_start_date, condition_type_concept_id) VALUES (%.0f, %.0f, %.0f, %s, 32020);",
      id(records$condition), personId(records$condition$role), records$condition$conceptId, sqlDate(records$condition$role, records$condition$day)
    ),
    sprintf(
      "INSERT INTO main.drug_exposure (drug_exposure_id, person_id, drug_concept_id, drug_exposure_start_date, drug_exposure_end_date, drug_type_concept_id) VALUES (%.0f, %.0f, %.0f, %s, %s, 38000177);",
      id(records$drug), personId(records$drug$role), records$drug$conceptId, sqlDate(records$drug$role, records$drug$day), sqlDate(records$drug$role, records$drug$endDay)
    ),
    sprintf(
      "INSERT INTO main.visit_occurrence (visit_occurrence_id, person_id, visit_concept_id, visit_start_date, visit_end_date, visit_type_concept_id) VALUES (%.0f, %.0f, %.0f, %s, %s, 44818517);",
      id(records$visit), personId(records$visit$role), records$visit$conceptId, sqlDate(records$visit$role, records$visit$day), sqlDate(records$visit$role, records$visit$endDay)
    ),
    sprintf(
      "INSERT INTO main.measurement (measurement_id, person_id, measurement_concept_id, measurement_date, measurement_type_concept_id, value_as_number, unit_concept_id) VALUES (%.0f, %.0f, %.0f, %s, 5001, %.1f, 8876);",
      id(records$measurement), personId(records$measurement$role), records$measurement$conceptId, sqlDate(records$measurement$role, records$measurement$day), records$measurement$value
    )
  )
  DatabaseConnector::renderTranslateExecuteSql(
    connection = connection,
    sql = paste(sql, collapse = "\n"),
    progressBar = FALSE,
    reportOverallTime = FALSE
  )
}
