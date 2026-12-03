-- Rendered by v9_height.py inside the Controlled Tier workspace.
WITH people AS (
  SELECT p.person_id, DATE(p.birth_datetime) AS dob,
         CASE WHEN LOWER(c.concept_name) IN ('male','sex at birth: male') THEN 'M'
              WHEN LOWER(c.concept_name) IN ('female','sex at birth: female') THEN 'F'
              WHEN LOWER(c.concept_code) IN ('sexatbirth_male','sexatbirth_female')
                THEN IF(LOWER(c.concept_code)='sexatbirth_male','M','F')
              END AS sex
  FROM `__CDR__.person` p
  LEFT JOIN `__CDR__.concept` c ON c.concept_id=p.sex_at_birth_concept_id
  /* OPTIONAL_PILOT_ROSTER */
), first_height AS (
  SELECT m.person_id, m.value_as_number AS height_cm, m.measurement_date
  FROM `__CDR__.measurement` m
  JOIN people p USING(person_id)
  WHERE m.measurement_concept_id=3036277 AND m.measurement_source_concept_id=903133
    AND m.unit_concept_id=8582 AND m.value_as_number BETWEEN 100 AND 250
    AND m.measurement_date BETWEEN DATE_ADD(p.dob, INTERVAL 18 YEAR) AND DATE '2025-01-01'
  QUALIFY ROW_NUMBER() OVER (
    PARTITION BY m.person_id ORDER BY m.measurement_date, m.measurement_datetime, m.measurement_id
  )=1
)
SELECT CAST(p.person_id AS STRING) AS id, p.sex,
       DATE_DIFF(DATE '2025-01-01', p.dob, DAY)/365.2425 AS common_age,
       DATE_DIFF(h.measurement_date, p.dob, DAY)/365.2425 AS measurement_age, h.height_cm
FROM people p LEFT JOIN first_height h USING(person_id)
