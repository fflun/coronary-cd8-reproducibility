// Real initialization only. All asynchronous process/model execution is blocked.
import assert from "node:assert/strict";
import childProcess from "node:child_process";
import { syncBuiltinESMExports } from "node:module";
import { mkdir, readFile, writeFile } from "node:fs/promises";
import path from "node:path";
import { fileURLToPath } from "node:url";

let blockedCalls = 0;
const forbidden = () => { blockedCalls++; throw new Error("OFFLINE_CHECK_FORBIDS_MODEL_OR_ASYNC_PROCESS"); };
childProcess.spawn = forbidden;
childProcess.exec = forbidden;
childProcess.execFile = forbidden;
childProcess.fork = forbidden;
const originalSpawnSync = childProcess.spawnSync;
const versionProbes = [];
childProcess.spawnSync = (file, args, options) => {
  assert.deepEqual(args, ["--version"]);
  versionProbes.push({ path: file, args });
  return originalSpawnSync(file, args, options);
};
syncBuiltinESMExports();
globalThis.fetch = forbidden;
const here = path.dirname(fileURLToPath(import.meta.url));
const runDir = path.join(here, "evidence", "real_sdk_initialization");
await mkdir(runDir, { recursive: true });
const { prepareReviewer } = await import("./candidate/scripts/llm_supervisor/reviewer-runtime.mjs");
const { Thread } = await import("@openai/codex-sdk");
Thread.prototype.run = forbidden;
Thread.prototype.runStreamed = forbidden;
// No runtime injection: exercise ESM resolution, metadata, import, CLI selection,
// real Codex constructor and real startThread using the installed SDK.
const prepared = await prepareReviewer({ runDir, workingDirectory: runDir });
assert.ok(prepared.thread instanceof Thread);
assert.deepEqual(prepared.thread._threadOptions, {
  model: "gpt-6-astra", workingDirectory: runDir, sandboxMode: "read-only",
  approvalPolicy: "never", networkAccessEnabled: false, webSearchMode: "disabled",
  modelReasoningEffort: "xhigh",
});
assert.equal(prepared.thread.id, null);
assert.equal(prepared.request.sdk_version, "0.147.0");
assert.equal(blockedCalls, 0);
const receipt = JSON.parse(await readFile(path.join(runDir, "codex-review-initialization.json"), "utf8"));
assert.equal(receipt.evidence_mode, "REAL_SDK_INITIALIZATION");
assert.equal(receipt.model_call_started, false);
assert.equal(receipt.actual_astra_invocation_verified, false);
await writeFile(path.join(runDir, "guard_receipt.json"), JSON.stringify({
  status: "REAL_SDK_INITIALIZATION_PASS", sdk_version: prepared.request.sdk_version,
  requested_model: "gpt-6-astra", requested_reasoning_effort: "xhigh",
  candidate_compatible_with_astra: "OFFLINE_INITIALIZATION_ONLY",
  actual_astra_invocation_verified: false, model_call_attempts: blockedCalls,
  selected_cli: prepared.request.cli_override_path, cli_version: prepared.request.cli_version,
  version_probes: versionProbes, sdk_thread_id: prepared.thread.id,
  limits: "CLI inference, account access and runtime tool/sandbox enforcement remain UNVERIFIED",
}, null, 2) + "\n", { encoding: "utf8", flag: "wx" });
console.log("REAL_SDK_INITIALIZATION_PASS; model_call_attempts=0; actual_astra_invocation_verified=false");
