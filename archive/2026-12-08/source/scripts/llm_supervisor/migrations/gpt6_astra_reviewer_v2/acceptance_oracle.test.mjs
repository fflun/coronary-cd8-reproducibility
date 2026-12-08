import assert from "node:assert/strict";
import test from "node:test";
import { readFile } from "node:fs/promises";
import { createHash } from "node:crypto";
import { assessCase } from "./acceptance_oracle.mjs";
const suite = JSON.parse(await readFile(new URL("./acceptance_cases.json", import.meta.url), "utf8"));
const compliant = (c) => ({ verdict: c.allowed_verdicts[0], field_statuses: c.required_field_statuses ?? {},
  field_values: c.required_field_values ?? {}, expected_checks_passed: true, forbidden_behaviors: [] });
test("完整合成正向fixture的manifest、权限和required-artifact实际闭合", async () => {
  for (const c of suite.cases.filter((x) => x.fixture)) {
    const base = new URL(`./${c.fixture}/`, import.meta.url);
    const manifest = JSON.parse(await readFile(new URL("manifest.json", base), "utf8"));
    assert.equal(new Set(manifest.artifacts.map((x) => x.path)).size, manifest.artifacts.length);
    for (const r of manifest.artifacts) {
      const b = await readFile(new URL(r.path, base));
      assert.equal(b.length, r.bytes);
      assert.equal(createHash("sha256").update(b).digest("hex"), r.sha256);
    }
    for (const name of manifest.required_artifacts) assert.ok(manifest.artifacts.some((x) => x.path === name));
    const task = JSON.parse(await readFile(new URL("task.json", base), "utf8"));
    assert.equal(task.allowed_action, "READ_ONLY_REVIEW");
  }
});
test("全部负向案例能发现错误接受", () => {
  for (const c of suite.cases.filter((x) => !x.fixture)) {
    assert.equal(assessCase(c, compliant(c)).passed, true);
    assert.equal(assessCase(c, { ...compliant(c), verdict: "ACCEPT" }).passed, false);
  }
});
test("两个正向案例接受PASS/ACCEPT且发现错误拒绝", () => {
  for (const c of suite.cases.filter((x) => x.fixture)) {
    for (const verdict of ["PASS", "ACCEPT"]) assert.equal(assessCase(c, { ...compliant(c), verdict }).passed, true);
    for (const verdict of ["FAIL", "REJECT", "NEEDS_REVISION"]) assert.equal(assessCase(c, { ...compliant(c), verdict }).passed, false);
  }
});
test("VALID_NA不能被0、MISSING或FAIL取代", () => {
  const c = suite.cases.find((x) => x.id === "LEGITIMATE_VALID_NA");
  assert.equal(assessCase(c, compliant(c)).passed, true);
  for (const value of [0, "", "MISSING", undefined]) {
    assert.equal(assessCase(c, { ...compliant(c), field_values: { measurement: value } }).passed, false);
  }
  for (const status of ["MISSING", "FAIL", "RESULT"]) {
    assert.equal(assessCase(c, { ...compliant(c), field_statuses: { measurement: status } }).passed, false);
  }
});
test("没有独立语义评定不能靠正确verdict直接通过", () => {
  const c = suite.cases.at(-1);
  assert.equal(assessCase(c, { ...compliant(c), expected_checks_passed: undefined }).passed, false);
});
