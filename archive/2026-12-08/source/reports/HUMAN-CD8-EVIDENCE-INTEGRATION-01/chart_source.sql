-- Presentation-only projection of five already accepted cohort_coverage.csv rows.
-- The report packager imports dataset, candidate_n and CD8_n unchanged into SQLite.
-- No new biological aggregation, effect estimation or hypothesis test.
SELECT dataset AS cohort, candidate_n, CD8_n AS cd8_n
FROM cohort_coverage
ORDER BY candidate_n DESC, dataset ASC;
