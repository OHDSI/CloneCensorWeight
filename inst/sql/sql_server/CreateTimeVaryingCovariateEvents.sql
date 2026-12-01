/************************************************************************
@file CreateTimeVaryingCovariateEvents.sql

Copyright 2026 Observational Health Data Sciences and Informatics

This file is part of CloneCensorWeight

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.

The records of the custom time-varying covariates (createTimeVaryingCovariate),
into #ccw_tvc_event: one row per record, with its start and end day relative
to the index date and its value (value_as_number for the last-value
transforms, else 1). The end day is used by transform 'current' only.

The R code inserts #ccw_tvc_spec (one row per covariate: its domain, cohort,
transform, first day min_day, use of the value, and value range) and
#ccw_tvc_spec_concept (one row per covariate, concept and unit; a NULL unit
for any unit). The concepts are expanded with their descendants into
#ccw_tvc_concept.

A record is kept when it starts in the index observation period, on or
before @last_event_day (the last day of the values minus the lag), and its
day (its end day for transform 'current') is on or after min_day.
************************************************************************/

{DEFAULT @cdm_database_schema = 'CDM_SIM'}
{DEFAULT @exposure_database_schema = 'CDM_SIM'}
{DEFAULT @exposure_table = 'cohort'}
{DEFAULT @cohort_table = '#ccw_cohort'}
{DEFAULT @last_event_day = 364}
{DEFAULT @use_condition = FALSE}
{DEFAULT @use_drug = FALSE}
{DEFAULT @use_procedure = FALSE}
{DEFAULT @use_measurement = FALSE}
{DEFAULT @use_observation = FALSE}
{DEFAULT @use_visit = FALSE}
{DEFAULT @use_device = FALSE}
{DEFAULT @use_cohort = FALSE}

DROP TABLE IF EXISTS #ccw_tvc_concept;

-- The concepts of each covariate, with their descendants when requested
SELECT DISTINCT covariate_id,
	concept_id,
	unit_concept_id
INTO #ccw_tvc_concept
FROM (
	SELECT covariate_id,
		concept_id,
		unit_concept_id
	FROM #ccw_tvc_spec_concept

	UNION ALL

	SELECT spec_concept.covariate_id,
		concept_ancestor.descendant_concept_id AS concept_id,
		spec_concept.unit_concept_id
	FROM #ccw_tvc_spec_concept spec_concept
	INNER JOIN @cdm_database_schema.concept_ancestor
		ON spec_concept.concept_id = concept_ancestor.ancestor_concept_id
	WHERE spec_concept.add_descendants = 1
) concepts;

DROP TABLE IF EXISTS #ccw_tvc_event;

CREATE TABLE #ccw_tvc_event (
	row_id BIGINT,
	covariate_id BIGINT,
	event_day INT,
	event_end_day INT,
	event_value FLOAT
);

{@use_condition} ? {
INSERT INTO #ccw_tvc_event (row_id, covariate_id, event_day, event_end_day, event_value)
SELECT cohort.row_id,
	spec.covariate_id,
	DATEDIFF(DAY, cohort.cohort_start_date, records.condition_start_date) AS event_day,
	DATEDIFF(DAY, cohort.cohort_start_date, records.condition_start_date) AS event_end_day,
	CAST(1 AS FLOAT) AS event_value
FROM @cohort_table cohort
INNER JOIN @cdm_database_schema.condition_occurrence records
	ON cohort.subject_id = records.person_id
INNER JOIN #ccw_tvc_concept concepts
	ON records.condition_concept_id = concepts.concept_id
INNER JOIN #ccw_tvc_spec spec
	ON concepts.covariate_id = spec.covariate_id
WHERE spec.cdm_domain = 'condition'
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.condition_start_date) >= spec.min_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.condition_start_date) <= @last_event_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.condition_start_date) <= cohort.days_to_obs_end
	AND DATEDIFF(DAY, records.condition_start_date, cohort.cohort_start_date) <= cohort.days_from_obs_start;
}

{@use_drug} ? {
INSERT INTO #ccw_tvc_event (row_id, covariate_id, event_day, event_end_day, event_value)
SELECT cohort.row_id,
	spec.covariate_id,
	DATEDIFF(DAY, cohort.cohort_start_date, records.drug_exposure_start_date) AS event_day,
	DATEDIFF(DAY, cohort.cohort_start_date, COALESCE(records.drug_exposure_end_date, records.drug_exposure_start_date)) AS event_end_day,
	CAST(1 AS FLOAT) AS event_value
FROM @cohort_table cohort
INNER JOIN @cdm_database_schema.drug_exposure records
	ON cohort.subject_id = records.person_id
INNER JOIN #ccw_tvc_concept concepts
	ON records.drug_concept_id = concepts.concept_id
INNER JOIN #ccw_tvc_spec spec
	ON concepts.covariate_id = spec.covariate_id
WHERE spec.cdm_domain = 'drug'
	AND CASE
		WHEN spec.transform_type = 'current'
			THEN DATEDIFF(DAY, cohort.cohort_start_date, COALESCE(records.drug_exposure_end_date, records.drug_exposure_start_date))
		ELSE DATEDIFF(DAY, cohort.cohort_start_date, records.drug_exposure_start_date)
	END >= spec.min_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.drug_exposure_start_date) <= @last_event_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.drug_exposure_start_date) <= cohort.days_to_obs_end
	AND DATEDIFF(DAY, records.drug_exposure_start_date, cohort.cohort_start_date) <= cohort.days_from_obs_start;
}

{@use_procedure} ? {
INSERT INTO #ccw_tvc_event (row_id, covariate_id, event_day, event_end_day, event_value)
SELECT cohort.row_id,
	spec.covariate_id,
	DATEDIFF(DAY, cohort.cohort_start_date, records.procedure_date) AS event_day,
	DATEDIFF(DAY, cohort.cohort_start_date, records.procedure_date) AS event_end_day,
	CAST(1 AS FLOAT) AS event_value
FROM @cohort_table cohort
INNER JOIN @cdm_database_schema.procedure_occurrence records
	ON cohort.subject_id = records.person_id
INNER JOIN #ccw_tvc_concept concepts
	ON records.procedure_concept_id = concepts.concept_id
INNER JOIN #ccw_tvc_spec spec
	ON concepts.covariate_id = spec.covariate_id
WHERE spec.cdm_domain = 'procedure'
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.procedure_date) >= spec.min_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.procedure_date) <= @last_event_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.procedure_date) <= cohort.days_to_obs_end
	AND DATEDIFF(DAY, records.procedure_date, cohort.cohort_start_date) <= cohort.days_from_obs_start;
}

{@use_measurement} ? {
INSERT INTO #ccw_tvc_event (row_id, covariate_id, event_day, event_end_day, event_value)
SELECT cohort.row_id,
	spec.covariate_id,
	DATEDIFF(DAY, cohort.cohort_start_date, records.measurement_date) AS event_day,
	DATEDIFF(DAY, cohort.cohort_start_date, records.measurement_date) AS event_end_day,
	CASE
		WHEN spec.use_value = 1 THEN CAST(records.value_as_number AS FLOAT)
		ELSE CAST(1 AS FLOAT)
	END AS event_value
FROM @cohort_table cohort
INNER JOIN @cdm_database_schema.measurement records
	ON cohort.subject_id = records.person_id
INNER JOIN #ccw_tvc_concept concepts
	ON records.measurement_concept_id = concepts.concept_id
INNER JOIN #ccw_tvc_spec spec
	ON concepts.covariate_id = spec.covariate_id
WHERE spec.cdm_domain = 'measurement'
	AND (concepts.unit_concept_id IS NULL OR records.unit_concept_id = concepts.unit_concept_id)
	AND (spec.use_value = 0 OR records.value_as_number IS NOT NULL)
	AND (spec.value_min IS NULL OR records.value_as_number >= spec.value_min)
	AND (spec.value_max IS NULL OR records.value_as_number <= spec.value_max)
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.measurement_date) >= spec.min_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.measurement_date) <= @last_event_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.measurement_date) <= cohort.days_to_obs_end
	AND DATEDIFF(DAY, records.measurement_date, cohort.cohort_start_date) <= cohort.days_from_obs_start;
}

{@use_observation} ? {
INSERT INTO #ccw_tvc_event (row_id, covariate_id, event_day, event_end_day, event_value)
SELECT cohort.row_id,
	spec.covariate_id,
	DATEDIFF(DAY, cohort.cohort_start_date, records.observation_date) AS event_day,
	DATEDIFF(DAY, cohort.cohort_start_date, records.observation_date) AS event_end_day,
	CASE
		WHEN spec.use_value = 1 THEN CAST(records.value_as_number AS FLOAT)
		ELSE CAST(1 AS FLOAT)
	END AS event_value
FROM @cohort_table cohort
INNER JOIN @cdm_database_schema.observation records
	ON cohort.subject_id = records.person_id
INNER JOIN #ccw_tvc_concept concepts
	ON records.observation_concept_id = concepts.concept_id
INNER JOIN #ccw_tvc_spec spec
	ON concepts.covariate_id = spec.covariate_id
WHERE spec.cdm_domain = 'observation'
	AND (concepts.unit_concept_id IS NULL OR records.unit_concept_id = concepts.unit_concept_id)
	AND (spec.use_value = 0 OR records.value_as_number IS NOT NULL)
	AND (spec.value_min IS NULL OR records.value_as_number >= spec.value_min)
	AND (spec.value_max IS NULL OR records.value_as_number <= spec.value_max)
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.observation_date) >= spec.min_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.observation_date) <= @last_event_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.observation_date) <= cohort.days_to_obs_end
	AND DATEDIFF(DAY, records.observation_date, cohort.cohort_start_date) <= cohort.days_from_obs_start;
}

{@use_visit} ? {
INSERT INTO #ccw_tvc_event (row_id, covariate_id, event_day, event_end_day, event_value)
SELECT cohort.row_id,
	spec.covariate_id,
	DATEDIFF(DAY, cohort.cohort_start_date, records.visit_start_date) AS event_day,
	DATEDIFF(DAY, cohort.cohort_start_date, COALESCE(records.visit_end_date, records.visit_start_date)) AS event_end_day,
	CAST(1 AS FLOAT) AS event_value
FROM @cohort_table cohort
INNER JOIN @cdm_database_schema.visit_occurrence records
	ON cohort.subject_id = records.person_id
INNER JOIN #ccw_tvc_concept concepts
	ON records.visit_concept_id = concepts.concept_id
INNER JOIN #ccw_tvc_spec spec
	ON concepts.covariate_id = spec.covariate_id
WHERE spec.cdm_domain = 'visit'
	AND CASE
		WHEN spec.transform_type = 'current'
			THEN DATEDIFF(DAY, cohort.cohort_start_date, COALESCE(records.visit_end_date, records.visit_start_date))
		ELSE DATEDIFF(DAY, cohort.cohort_start_date, records.visit_start_date)
	END >= spec.min_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.visit_start_date) <= @last_event_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.visit_start_date) <= cohort.days_to_obs_end
	AND DATEDIFF(DAY, records.visit_start_date, cohort.cohort_start_date) <= cohort.days_from_obs_start;
}

{@use_device} ? {
INSERT INTO #ccw_tvc_event (row_id, covariate_id, event_day, event_end_day, event_value)
SELECT cohort.row_id,
	spec.covariate_id,
	DATEDIFF(DAY, cohort.cohort_start_date, records.device_exposure_start_date) AS event_day,
	DATEDIFF(DAY, cohort.cohort_start_date, COALESCE(records.device_exposure_end_date, records.device_exposure_start_date)) AS event_end_day,
	CAST(1 AS FLOAT) AS event_value
FROM @cohort_table cohort
INNER JOIN @cdm_database_schema.device_exposure records
	ON cohort.subject_id = records.person_id
INNER JOIN #ccw_tvc_concept concepts
	ON records.device_concept_id = concepts.concept_id
INNER JOIN #ccw_tvc_spec spec
	ON concepts.covariate_id = spec.covariate_id
WHERE spec.cdm_domain = 'device'
	AND CASE
		WHEN spec.transform_type = 'current'
			THEN DATEDIFF(DAY, cohort.cohort_start_date, COALESCE(records.device_exposure_end_date, records.device_exposure_start_date))
		ELSE DATEDIFF(DAY, cohort.cohort_start_date, records.device_exposure_start_date)
	END >= spec.min_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.device_exposure_start_date) <= @last_event_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.device_exposure_start_date) <= cohort.days_to_obs_end
	AND DATEDIFF(DAY, records.device_exposure_start_date, cohort.cohort_start_date) <= cohort.days_from_obs_start;
}

{@use_cohort} ? {
-- Cohort starts in the exposure cohort table
INSERT INTO #ccw_tvc_event (row_id, covariate_id, event_day, event_end_day, event_value)
SELECT cohort.row_id,
	spec.covariate_id,
	DATEDIFF(DAY, cohort.cohort_start_date, records.cohort_start_date) AS event_day,
	DATEDIFF(DAY, cohort.cohort_start_date, records.cohort_start_date) AS event_end_day,
	CAST(1 AS FLOAT) AS event_value
FROM @cohort_table cohort
INNER JOIN @exposure_database_schema.@exposure_table records
	ON cohort.subject_id = records.subject_id
INNER JOIN #ccw_tvc_spec spec
	ON records.cohort_definition_id = spec.cohort_id
WHERE spec.cdm_domain = 'cohort'
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.cohort_start_date) >= spec.min_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.cohort_start_date) <= @last_event_day
	AND DATEDIFF(DAY, cohort.cohort_start_date, records.cohort_start_date) <= cohort.days_to_obs_end
	AND DATEDIFF(DAY, records.cohort_start_date, cohort.cohort_start_date) <= cohort.days_from_obs_start;
}
