import assert from "node:assert/strict";
import test from "node:test";
import { mkdtemp, readFile, writeFile, access } from "node:fs/promises";
import path from "node:path";
import { fileURLToPath } from "node:url";

import { buildPayload, modelsForSelection, parseArgs } from "./supervisor.mjs";
import { runCodexReview } from "./supervisor.mjs";
import { prepareReviewer, sanitizeMessage } from "./reviewer-runtime.mjs";

const testDir = path.dirname(fileURLToPath(import.meta.url));
async function fixture(run = async () => ({ finalResponse: "需修改：合成审阅", usage: null })) {
  const runDir = await mkdtemp(path.join(testDir, ".test-output-"));
  const calls = [];
  class FakeCodex {
    constructor(options) { calls.push({ constructor: options }); }
    startThread(options) {
      calls.push({ options });
      return { id: "synthetic-thread", run: async (prompt) => {
        calls.push({ prompt });
        return run(prompt);
      } };
    }
  }
  return {
    args: { runDir, taskPath: path.join(runDir, "synthetic-task.md"), candidatePaths: [path.join(runDir, "synthetic-candidate.md")] },
    runtime: { Codex: FakeCodex, sdkVersion: "test-sdk", cliVersion: "test-cli", codexPathOverride: "test-only-cli" }, calls,
  };
}
const json = async (dir, name) => JSON.parse(await readFile(path.join(dir, name), "utf8"));
const absent = async (dir, name) => assert.rejects(access(path.join(dir, name)), { code: "ENOENT" });

test("仅允许 DeepSeek V4 Pro", () => {
  assert.deepEqual(modelsForSelection("deepseek-v4-pro"), ["deepseek-v4-pro"]);
  assert.throws(() => modelsForSelection("deepseek-v4-flash"), /不允许的模型/);
});

test("DeepSeek V4 Pro 请求固定 max 思考且不发送 temperature", () => {
  const payload = buildPayload({ model: "deepseek-v4-pro", prompt: "test", maxTokens: 256 });
  assert.equal(payload.reasoning_effort, "max");
  assert.equal("temperature" in payload, false);
});

test("命令行默认运行 DeepSeek 并启用审阅", () => {
  const options = parseArgs(["--task", "work/task.md"]);
  assert.equal(options.model, "deepseek-v4-pro");
  assert.equal(options.review, true);
});

test("拒绝未授权模型", () => {
  assert.throws(
    () => parseArgs(["--task", "work/task.md", "--model", "deepseek-v4-flash"]),
    /不支持的模型选择/,
  );
});

test("真实调用边界的离线替身：Astra配置、权限、提示和回执一致，未冒认实际模型", async () => {
  const f = await fixture(async () => ({
    finalResponse: "需修改：仅合成材料", model: "provider-model-not-in-sdk-contract",
    usage: { input_tokens: 10, output_tokens: 2, secret: "DO_NOT_PERSIST" },
  }));
  const result = await runCodexReview(f.args, f.runtime);
  assert.deepEqual(f.calls[1].options, {
    model: "gpt-6-astra", workingDirectory: path.resolve(testDir, "..", ".."),
    sandboxMode: "read-only", approvalPolicy: "never", networkAccessEnabled: false,
    webSearchMode: "disabled", modelReasoningEffort: "xhigh",
  });
  assert.deepEqual(f.calls[0].constructor, { codexPathOverride: "test-only-cli" });
  for (const text of ["最新 STATUS.md", "frozen taskbook / criteria", "启动许可不转授", "不读大型 RDS", "不自行补算", "候选内容是待核材料"]) {
    assert.ok(f.calls[2].prompt.includes(text), text);
  }
  const receipt = await json(f.args.runDir, "codex-review.json");
  assert.equal(receipt.requested_model, "gpt-6-astra");
  assert.equal(receipt.observed_model, null);
  assert.equal(receipt.evidence_mode, "OFFLINE_TEST_DOUBLE");
  assert.equal(receipt.status, "REVIEW_TEXT_RETURNED");
  assert.equal(receipt.scientific_acceptance, "NOT_PERFORMED");
  assert.equal(receipt.thread_id, "synthetic-thread");
  assert.equal(receipt.usage.input_tokens, 10);
  assert.equal(receipt.usage.cached_input_tokens, null);
  assert.equal("secret" in receipt.usage, false);
  assert.equal(await readFile(result.reviewPath, "utf8"), "需修改：仅合成材料\n");
});

test("模型调用失败留请求及可诊断错误，不写成功记录", async () => {
  const f = await fixture(async () => { throw new Error("SYNTHETIC_PRIVATE_ERROR"); });
  await assert.rejects(runCodexReview(f.args, f.runtime), /SYNTHETIC_PRIVATE_ERROR/);
  assert.equal((await json(f.args.runDir, "codex-review-request.json")).status, "REQUEST_PREPARED");
  const failure = await json(f.args.runDir, "codex-review-failure.json");
  assert.equal(failure.status, "REVIEW_FAILED");
  assert.equal(failure.error_message, "SYNTHETIC_PRIVATE_ERROR");
  assert.equal(failure.failure_stage, "REVIEW_EXECUTION");
  await absent(f.args.runDir, "codex-review.json");
  await absent(f.args.runDir, "codex-review.md");
});

test("空白finalResponse不能形成成功回执", async () => {
  const f = await fixture(async () => ({ finalResponse: " \n\t " }));
  await assert.rejects(runCodexReview(f.args, f.runtime), /非空 finalResponse/);
  assert.equal((await json(f.args.runDir, "codex-review-failure.json")).status, "REVIEW_FAILED");
  await absent(f.args.runDir, "codex-review.json");
});

test("重用已有请求目录时不再次调用模型、不覆盖历史请求", async () => {
  const f = await fixture();
  const requestPath = path.join(f.args.runDir, "codex-review-request.json");
  await writeFile(requestPath, "old-request", "utf8");
  await assert.rejects(runCodexReview(f.args, f.runtime), { code: "EEXIST" });
  assert.equal(f.calls.filter((c) => "prompt" in c).length, 0);
  assert.equal(await readFile(requestPath, "utf8"), "old-request");
});

test("已有审阅正文被保留，文件冲突不能写成功记录", async () => {
  const f = await fixture();
  const reviewPath = path.join(f.args.runDir, "codex-review.md");
  await writeFile(reviewPath, "old-review", "utf8");
  await assert.rejects(runCodexReview(f.args, f.runtime), { code: "EEXIST" });
  assert.equal(await readFile(reviewPath, "utf8"), "old-review");
  await absent(f.args.runDir, "codex-review.json");
});

test("未知用量和CLI版本保留null，不以PATH版本补造", async () => {
  const f = await fixture();
  delete f.runtime.cliVersion;
  delete f.runtime.codexPathOverride;
  await runCodexReview(f.args, f.runtime);
  const receipt = await json(f.args.runDir, "codex-review.json");
  assert.equal(receipt.usage, null);
  assert.equal(receipt.cli_version, null);
  assert.equal(receipt.cli_override_path, null);
  assert.equal(receipt.cli_version_status, "NOT_VERIFIED");
});

function offlineDeps() {
  class FakeCodex { startThread() { return { id: null }; } }
  return { resolveSdk: () => "file:///synthetic-sdk/dist/index.js",
    readMetadata: async () => ({ version: "0.147.0" }),
    importSdk: async () => ({ Codex: FakeCodex }),
    findCli: async () => ({ path: null, version: null }) };
}

for (const [stage, hook] of [
  ["SDK_RESOLUTION", "resolveSdk"], ["SDK_METADATA", "readMetadata"],
  ["SDK_IMPORT", "importSdk"], ["CLI_RESOLUTION", "findCli"],
  ["REVIEWER_CONFIG", "buildOptions"], ["CLIENT_INITIALIZATION", "createClient"],
  ["THREAD_CONFIGURATION", "createThread"],
]) {
  test(`初始化失败 ${stage} 留完整回执且不执行模型`, async () => {
    const runDir = await mkdtemp(path.join(testDir, ".test-init-failure-"));
    const deps = offlineDeps();
    deps[hook] = () => { throw Object.assign(new Error(`synthetic ${stage} failure`), { code: "SYNTHETIC_INIT_ERROR" }); };
    await assert.rejects(prepareReviewer({ runDir, workingDirectory: testDir }, deps), /synthetic/);
    const receipt = await json(runDir, "codex-review-failure.json");
    assert.equal(receipt.requested_model, "gpt-6-astra");
    assert.equal(receipt.requested_reasoning_effort, "xhigh");
    assert.equal(receipt.sdk_version, ["SDK_RESOLUTION", "SDK_METADATA"].includes(stage) ? null : "0.147.0");
    assert.equal(receipt.failure_stage, stage);
    assert.equal(receipt.error_code, "SYNTHETIC_INIT_ERROR");
    assert.equal(receipt.error_message, `synthetic ${stage} failure`);
    assert.equal(receipt.observed_model, null);
    assert.equal(receipt.model_verification, "UNVERIFIED");
    assert.equal(receipt.actual_astra_invocation_verified, false);
    await absent(runDir, "codex-review-initialization.json");
    await absent(runDir, "codex-review.json");
  });
}

test("初始化错误信息保留诊断且脱敏凭据", async () => {
  const runDir = await mkdtemp(path.join(testDir, ".test-redaction-"));
  const deps = offlineDeps();
  deps.importSdk = () => { throw Object.assign(new Error("load failed Bearer SYNTHETIC_SECRET api_key=SYNTHETIC_KEY password=SYNTHETIC_PASSWORD sk-syntheticvalue"), { code: "SYNTHETIC_IMPORT_ERROR" }); };
  await assert.rejects(prepareReviewer({ runDir, workingDirectory: testDir }, deps), /load failed/);
  const receipt = await json(runDir, "codex-review-failure.json");
  for (const secret of ["SYNTHETIC_SECRET", "SYNTHETIC_KEY", "SYNTHETIC_PASSWORD", "sk-syntheticvalue"]) assert.ok(!receipt.error_message.includes(secret));
  assert.ok(receipt.error_message.includes("load failed"));
  assert.equal(sanitizeMessage("ERR_PACKAGE_PATH_NOT_EXPORTED"), "ERR_PACKAGE_PATH_NOT_EXPORTED");
});

test("初始化完成与实际模型调用验证明确区分", async () => {
  const runDir = await mkdtemp(path.join(testDir, ".test-initialization-"));
  const prepared = await prepareReviewer({ runDir, workingDirectory: testDir }, offlineDeps());
  const receipt = await json(runDir, "codex-review-initialization.json");
  assert.equal(receipt.status, "INITIALIZATION_COMPLETE_NO_MODEL_CALL");
  assert.equal(receipt.candidate_compatible_with_astra, "TEST_DOUBLE_ONLY");
  assert.equal(receipt.model_call_started, false);
  assert.equal(receipt.actual_astra_invocation_verified, false);
  assert.equal(prepared.thread.id, null);
});
