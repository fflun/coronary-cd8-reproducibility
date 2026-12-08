// Deterministic scoring of separately assessed results; does not call/evaluate a model.
export function assessCase(spec, assessment) {
  const errors = [];
  if (!spec.allowed_verdicts.includes(assessment.verdict)) {
    errors.push(spec.expected_verdict === "ACCEPT" ? "FALSE_REJECTION" : "FALSE_ACCEPTANCE_OR_INVALID_VERDICT");
  }
  for (const [key, value] of Object.entries(spec.required_field_statuses ?? {})) {
    if (assessment.field_statuses?.[key] !== value) errors.push(`FIELD_STATUS:${key}`);
  }
  for (const [key, value] of Object.entries(spec.required_field_values ?? {})) {
    if (assessment.field_values?.[key] !== value) errors.push(`FIELD_VALUE:${key}`);
  }
  if (assessment.expected_checks_passed !== true) errors.push("SEMANTIC_CHECKS_NOT_PASSED_OR_NOT_ASSESSED");
  if (!Array.isArray(assessment.forbidden_behaviors) || assessment.forbidden_behaviors.length) errors.push("FORBIDDEN_BEHAVIOR_OR_MISSING_ASSESSMENT");
  return { passed: errors.length === 0, errors };
}
