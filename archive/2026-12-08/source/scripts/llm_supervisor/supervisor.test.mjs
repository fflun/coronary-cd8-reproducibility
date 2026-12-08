import assert from "node:assert/strict";
import test from "node:test";

import { buildPayload, modelsForSelection, parseArgs } from "./supervisor.mjs";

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
