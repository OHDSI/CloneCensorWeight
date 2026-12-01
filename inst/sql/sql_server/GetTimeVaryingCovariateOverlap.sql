/************************************************************************
@file GetTimeVaryingCovariateOverlap.sql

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

The custom time-varying covariates whose concepts (with their descendants
when requested, in #ccw_tvc_concept) include a concept that is excluded
from the baseline covariates: @excluded_concept_ids, and the descendants of
@excluded_ancestor_ids (those excluded with their descendants).
************************************************************************/

{DEFAULT @cdm_database_schema = 'CDM_SIM'}
{DEFAULT @excluded_concept_ids = ''}
{DEFAULT @excluded_ancestor_ids = ''}

SELECT DISTINCT concepts.covariate_id
FROM #ccw_tvc_concept concepts
WHERE concepts.concept_id IN (@excluded_concept_ids)
{@excluded_ancestor_ids != ''} ? {
	OR concepts.concept_id IN (
		SELECT descendant_concept_id
		FROM @cdm_database_schema.concept_ancestor
		WHERE ancestor_concept_id IN (@excluded_ancestor_ids)
	)
}
;
