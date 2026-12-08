import { readFile, readdir, stat, writeFile } from "node:fs/promises";
import { spawnSync } from "node:child_process";
import path from "node:path";
import { fileURLToPath } from "node:url";

export function sanitizeMessage(value) {
  return String(value ?? "Unknown error")
    .replace(/Bearer\s+[^\s,;"']+/gi, "Bearer [REDACTED]")
    .replace(/\bsk-[a-zA-Z0-9_-]+/g, "[REDACTED]")
    .replace(/((?:api[_-]?key|token|password|secret)\s*[=:]\s*)[^\s,;"']+/gi, "$1[REDACTED]")
    .replace(/(https?:\/\/)[^\s/@]+:[^\s/@]+@/gi, "$1[REDACTED]@")
    .slice(0, 2000);
}

export function sanitizedError(error) {
  const safe = new Error(sanitizeMessage(error?.message ?? error));
  safe.code = /^[A-Z0-9_]+$/.test(error?.code ?? "") ? error.code : "REVIEWER_ERROR";
  return safe;
}

async function jsonNew(file, data) {
  await writeFile(file, JSON.stringify(data, null, 2) + "\n", { encoding: "utf8", flag: "wx" });
}

export async function persistReviewerFailure(runDir, request, stage, error, threadId = null) {
  const safe = sanitizedError(error);
  const failure = { ...request, status: "REVIEW_FAILED", failure_stage: stage,
    error_code: safe.code, error_message: safe.message, thread_id: threadId,
    observed_model: null, model_verification: "UNVERIFIED",
    actual_astra_invocation_verified: false, scientific_acceptance: "NOT_PERFORMED" };
  try {
    await jsonNew(path.join(runDir, "codex-review-failure.json"), failure);
  } catch (receiptError) {
    // A receipt-storage problem must be visible, but cannot erase the original error.
    const combined = new Error(`${safe.message}; failure receipt: ${sanitizeMessage(receiptError.message)}`);
    combined.code = "FAILURE_RECEIPT_WRITE_FAILED";
    throw combined;
  }
}

export function buildReviewerOptions(workingDirectory) {
  if (typeof workingDirectory !== "string" || !path.isAbsolute(workingDirectory)) {
    throw Object.assign(new Error("Reviewer working directory must be absolute"), { code: "INVALID_REVIEW_DIRECTORY" });
  }
  return Object.freeze({ model: "gpt-6-astra", workingDirectory,
    sandboxMode: "read-only", approvalPolicy: "never", networkAccessEnabled: false,
    webSearchMode: "disabled", modelReasoningEffort: "xhigh" });
}

function resolveSdk() {
  if (typeof import.meta.resolve !== "function") {
    throw Object.assign(new Error("ESM resolution requires Node.js 18.19+; SDK was not upgraded"), { code: "ESM_RESOLVER_UNAVAILABLE" });
  }
  return import.meta.resolve("@openai/codex-sdk");
}

async function readMetadata(entry) {
  const file = path.join(path.dirname(fileURLToPath(entry)), "..", "package.json");
  const metadata = JSON.parse(await readFile(file, "utf8"));
  if (metadata.name !== "@openai/codex-sdk") {
    throw Object.assign(new Error("Resolved package is not @openai/codex-sdk"), { code: "SDK_METADATA_MISMATCH" });
  }
  return metadata;
}

async function findCli(entry) {
  const candidates = [];
  if (process.env.CODEX_CLI_PATH) candidates.push(process.env.CODEX_CLI_PATH);
  else if (process.platform === "win32") {
    const modules = path.resolve(path.dirname(fileURLToPath(entry)), "..", "..");
    const suffix = path.join("vendor", "x86_64-pc-windows-msvc", "bin", "codex.exe");
    candidates.push(path.join(modules, "codex-win32-x64", suffix));
    for (const item of await readdir(modules, { withFileTypes: true })) {
      if (item.isDirectory() && item.name.startsWith(".codex-win32-x64-")) candidates.push(path.join(modules, item.name, suffix));
    }
  } else return { path: null, version: null, probes: [], status: "SDK_DEFAULT_NOT_PROBED" };
  const probes = [];
  for (const file of candidates) {
    try {
      const info = await stat(file);
      if (!info.isFile()) throw Object.assign(new Error("CLI path is not a file"), { code: "INVALID_CLI_FILE" });
      const result = spawnSync(file, ["--version"], { encoding: "utf8", timeout: 5000, windowsHide: true });
      if (result.status === 0 && result.stdout?.startsWith("codex-cli ")) {
        probes.push({ path: file, status: "VERSION_PROBED", version: result.stdout.trim() });
        return { path: file, version: result.stdout.trim(), probes, status: "VERSION_PROBED" };
      }
      probes.push({ path: file, status: "UNUSABLE", error_code: result.error?.code ?? "CLI_VERSION_FAILED" });
    } catch (error) { probes.push({ path: file, status: "UNUSABLE", error_code: error.code ?? "CLI_PROBE_FAILED" }); }
  }
  throw Object.assign(new Error("No configured/local CLI passed the bounded --version probe"), { code: "CLI_UNAVAILABLE" });
}

// This function never calls run/runStreamed. startThread only constructs the SDK object.
// Overrides are for fault-injection tests and always produce OFFLINE_TEST_DOUBLE receipts.
export async function prepareReviewer({ runDir, workingDirectory, taskPath = null, candidatePaths = [] }, overrides) {
  const deps = { resolveSdk, readMetadata, importSdk: (entry) => import(entry), findCli,
    buildOptions: buildReviewerOptions,
    createClient: (Codex, cli) => new Codex(cli.path ? { codexPathOverride: cli.path } : undefined),
    createThread: (client, options) => client.startThread(options), ...overrides };
  const request = { schema_version: 2,
    evidence_mode: overrides ? "OFFLINE_TEST_DOUBLE" : "REAL_SDK_INITIALIZATION",
    requested_model: "gpt-6-astra", requested_reasoning_effort: "xhigh", reasoning_effort: "xhigh",
    sdk_version: null, observed_model: null, model_verification: "UNVERIFIED",
    actual_astra_invocation_verified: false, candidate_compatible_with_astra: "NOT_YET_CHECKED",
    scientific_acceptance: "NOT_PERFORMED",
    sandbox_mode: "read-only", approval_policy: "never", network_access_enabled: false,
    web_search_mode: "disabled", task_file: taskPath, candidate_files: candidatePaths };
  let stage = "REQUEST_RECEIPT";
  const requestPath = path.join(runDir, "codex-review-request.json");
  try {
    await jsonNew(requestPath, { ...request, status: "REQUEST_PREPARED" });
    stage = "SDK_RESOLUTION";
    const sdkEntry = await deps.resolveSdk();
    stage = "SDK_METADATA";
    request.sdk_version = (await deps.readMetadata(sdkEntry)).version ?? null;
    stage = "SDK_IMPORT";
    const { Codex } = await deps.importSdk(sdkEntry);
    stage = "CLI_RESOLUTION";
    const cli = await deps.findCli(sdkEntry);
    request.cli_override_path = cli.path ?? null;
    request.cli_version = cli.version ?? null;
    request.cli_version_status = cli.version ? "VERSION_PROBED" : "NOT_VERIFIED";
    request.cli_probes = cli.probes ?? [];
    stage = "REVIEWER_CONFIG";
    const reviewOptions = deps.buildOptions(workingDirectory);
    stage = "CLIENT_INITIALIZATION";
    const client = deps.createClient(Codex, cli);
    stage = "THREAD_CONFIGURATION";
    const thread = deps.createThread(client, reviewOptions);
    request.candidate_compatible_with_astra = overrides ? "TEST_DOUBLE_ONLY" : "OFFLINE_INITIALIZATION_ONLY";
    stage = "INITIALIZATION_RECEIPT";
    await jsonNew(path.join(runDir, "codex-review-initialization.json"), {
      ...request, status: "INITIALIZATION_COMPLETE_NO_MODEL_CALL", review_options: reviewOptions,
      thread_id: thread.id ?? null, model_call_started: false, sdk_entry: sdkEntry,
    });
    return { thread, request, requestPath, reviewOptions };
  } catch (error) {
    await persistReviewerFailure(runDir, request, stage, error);
    throw sanitizedError(error);
  }
}
