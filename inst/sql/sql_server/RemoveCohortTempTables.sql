/************************************************************************
@file RemoveCohortTempTables.sql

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

With time_varying, also drops the temp tables of the custom time-varying
covariates (CreateTimeVaryingCovariateEvents.sql).
************************************************************************/

{DEFAULT @sampled = FALSE}
{DEFAULT @time_varying = FALSE}

TRUNCATE TABLE #ccw_cohort;

DROP TABLE #ccw_cohort;

{@sampled} ? {
TRUNCATE TABLE #ccw_sample;

DROP TABLE #ccw_sample;
}

{@time_varying} ? {
TRUNCATE TABLE #ccw_tvc_spec_concept;

DROP TABLE #ccw_tvc_spec_concept;

TRUNCATE TABLE #ccw_tvc_spec;

DROP TABLE #ccw_tvc_spec;

TRUNCATE TABLE #ccw_tvc_concept;

DROP TABLE #ccw_tvc_concept;

TRUNCATE TABLE #ccw_tvc_event;

DROP TABLE #ccw_tvc_event;
}
