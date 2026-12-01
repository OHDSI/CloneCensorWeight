/************************************************************************
@file GetTimeVaryingCovariateEvents.sql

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

The events of the custom time-varying covariates, from the records in
#ccw_tvc_event (CreateTimeVaryingCovariateEvents.sql): the first day for
transform 'everSinceIndex'; one event per day, with the mean value of the
day, for 'withinLast' and the last-value transforms; the distinct spans for
'current'. The intervals are built from them locally.
************************************************************************/

SELECT events.row_id,
	events.covariate_id,
	MIN(events.event_day) AS event_day,
	MIN(events.event_day) AS event_end_day,
	CAST(1 AS FLOAT) AS event_value
FROM #ccw_tvc_event events
INNER JOIN #ccw_tvc_spec spec
	ON events.covariate_id = spec.covariate_id
WHERE spec.transform_type = 'everSinceIndex'
GROUP BY events.row_id,
	events.covariate_id

UNION ALL

SELECT events.row_id,
	events.covariate_id,
	events.event_day,
	events.event_day AS event_end_day,
	AVG(events.event_value) AS event_value
FROM #ccw_tvc_event events
INNER JOIN #ccw_tvc_spec spec
	ON events.covariate_id = spec.covariate_id
WHERE spec.transform_type IN ('withinLast', 'lastValue', 'lastValueInRange')
GROUP BY events.row_id,
	events.covariate_id,
	events.event_day

UNION ALL

SELECT DISTINCT events.row_id,
	events.covariate_id,
	events.event_day,
	events.event_end_day,
	events.event_value
FROM #ccw_tvc_event events
INNER JOIN #ccw_tvc_spec spec
	ON events.covariate_id = spec.covariate_id
WHERE spec.transform_type = 'current';
