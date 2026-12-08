#!/usr/bin/env node

import { mkdir, readFile, readdir, stat, writeFile } from "node:fs/promises";
import { spawnSync } from "node:child_process";
import path from "node:path";
import process from "node:process";
import { fileURLToPath } from "node:url";

const ENDPOINT = "https://opencode.ai/zen/go/v1/chat/completions";
const ALLOWED_MODELS = new Set(["deepseek-v4-pro"]);
const REASONING_EFFORT = "max";
const DEFAULT_MAX_TOKENS = 8192;
const MAX_INPUT_BYTES = 512 * 1024;

const scriptDir = path.dirname(fileURLToPath(import.meta.url));
const projectRoot = path.resolve(scriptDir, "..", "..");

function usage() {
  return `用法：
  node scripts/llm_supervisor/supervisor.mjs --task <任务文件> [选项]

选项：
  --model deepseek-v4-pro                  可省略；当前仅允许 DeepSeek V4 Pro
  --context <文件>                         可重复，用于提供必要上下文
  --max-tokens <整数>                      默认 ${DEFAULT_MAX_TOKENS}
  --no-review                              跳过 Codex 只读审阅
  --help                                   显示帮助

安全约束：
  - DeepSeek 固定 reasoning_effort=max。
  - 候选结果写入 work/llm-runs/，不会直接应用到项目。
  - Codex 审阅线程使用 read-only 沙箱、禁用网络、禁止审批升级。
  - 不保存 API 密钥或模型 reasoning_content。`;
}

export function parseArgs(argv) {
  const options = {
    model: "deepseek-v4-pro",
    contexts: [],
    maxTokens: DEFAULT_MAX_TOKENS,
    review: true,
  };

  for (let index = 0; index < argv.length; index += 1) {
    const arg = argv[index];
    if (arg === "--help") options.help = true;
    else if (arg === "--no-review") options.review = false;
    else if (arg === "--task") options.task = argv[++index];
    else if (arg === "--model") options.model = argv[++index];
    else if (arg === "--context") options.contexts.push(argv[++index]);
    else if (arg === "--max-tokens") options.maxTokens = Number(argv[++index]);
    else throw new Error(`未知参数：${arg}`);
  }

  if (options.help) return options;
  if (!options.task) throw new Error("必须提供 --task <任务文件>。\n\n" + usage());
  if (!ALLOWED_MODELS.has(options.model)) {
    throw new Error(`不支持的模型选择：${options.model}`);
  }
  if (!Number.isInteger(options.maxTokens) || options.maxTokens < 128 || options.maxTokens > 32768) {
    throw new Error("--max-tokens 必须是 128 到 32768 之间的整数。");
  }
  return options;
}

function resolveInputFile(inputPath) {
  return path.resolve(projectRoot, inputPath);
}

async function readUtf8Input(inputPath, label) {
  if (!inputPath) throw new Error(`${label}路径为空。`);
  const absolutePath = resolveInputFile(inputPath);
  const buffer = await readFile(absolutePath);
  if (buffer.length > MAX_INPUT_BYTES) {
    throw new Error(`${label}过大：${inputPath}（上限 ${MAX_INPUT_BYTES} bytes）。`);
  }
  if (buffer.includes(0)) throw new Error(`${label}不是 UTF-8 文本文件：${inputPath}`);
  return { absolutePath, text: buffer.toString("utf8") };
}

export function modelsForSelection(selection) {
  if (!ALLOWED_MODELS.has(selection)) throw new Error(`不允许的模型：${selection}`);
  return [selection];
}

export function buildPayload({ model, prompt, maxTokens }) {
  if (!ALLOWED_MODELS.has(model)) throw new Error(`不允许的模型：${model}`);
  return {
    model,
    reasoning_effort: REASONING_EFFORT,
    messages: [
      {
        role: "system",
        content: [
          "你是本项目的下游代码执行者，输出将由 Codex 审阅。",
          "只处理明确的代码或简单任务，不声称运行过你无法访问的本地数据、脚本或测试。",
          "严格区分：已验证（有本地证据）、待验证（模型输出或转述）、计划（尚未运行）。",
          "不得索取、输出或写入 API key、Token、密码或服务器凭据。",
          "不得建议删除、移动或覆盖原始数据。",
          "若任务涉及单细胞分析，不得用单个 marker 代替完整注释，不得把细胞当作独立生物学重复。",
          "优先给出可审阅的最小补丁或完整代码块，并列出假设、验证命令和尚未验证事项。",
        ].join("\n"),
      },
      { role: "user", content: prompt },
    ],
    max_tokens: maxTokens,
  };
}

async function callWorker({ apiKey, model, prompt, maxTokens }) {
  const payload = buildPayload({ model, prompt, maxTokens });
  const response = await fetch(ENDPOINT, {
    method: "POST",
    headers: {
      Authorization: `Bearer ${apiKey}`,
      "Content-Type": "application/json",
    },
    body: JSON.stringify(payload),
    signal: AbortSignal.timeout(5 * 60 * 1000),
  });

  const responseText = await response.text();
  let data;
  try {
    data = JSON.parse(responseText);
  } catch {
    throw new Error(`${model} 返回了非 JSON 响应（HTTP ${response.status}）。`);
  }
  if (!response.ok) {
    const message = data?.error?.message ?? `HTTP ${response.status}`;
    throw new Error(`${model} 请求失败：${message}`);
  }

  const message = data?.choices?.[0]?.message;
  if (!message || typeof message.content !== "string") {
    throw new Error(`${model} 响应缺少 choices[0].message.content。`);
  }

  return {
    model,
    content: message.content.trim(),
    reasoningContentPresent:
      typeof message.reasoning_content === "string" && message.reasoning_content.length > 0,
    finishReason: data.choices[0].finish_reason ?? null,
    responseId: data.id ?? null,
    usage: data.usage ?? null,
  };
}

function createRunId(now = new Date()) {
  return now.toISOString().replace(/[:.]/g, "-");
}

async function writeWorkerResult(runDir, result) {
  const slug = result.model.replace(/[^a-z0-9-]/gi, "_");
  const markdownPath = path.join(runDir, `${slug}.md`);
  const metadataPath = path.join(runDir, `${slug}.json`);
  await writeFile(markdownPath, result.content + "\n", "utf8");
  await writeFile(
    metadataPath,
    JSON.stringify(
      {
        model: result.model,
        reasoning_effort: REASONING_EFFORT,
        reasoning_content_present: result.reasoningContentPresent,
        finish_reason: result.finishReason,
        response_id: result.responseId,
        usage: result.usage,
      },
      null,
      2,
    ) + "\n",
    "utf8",
  );
  return markdownPath;
}

async function findCodexCliOverride() {
  if (process.env.CODEX_CLI_PATH) return process.env.CODEX_CLI_PATH;
  if (process.platform !== "win32") return undefined;

  const openaiModules = path.join(scriptDir, "node_modules", "@openai");
  const binarySuffix = path.join(
    "vendor",
    "x86_64-pc-windows-msvc",
    "bin",
    "codex.exe",
  );
  const candidates = [path.join(openaiModules, "codex-win32-x64", binarySuffix)];
  try {
    const entries = await readdir(openaiModules, { withFileTypes: true });
    for (const entry of entries) {
      if (entry.isDirectory() && entry.name.startsWith(".codex-win32-x64-")) {
        candidates.push(path.join(openaiModules, entry.name, binarySuffix));
      }
    }
  } catch {
    return undefined;
  }

  for (const candidate of candidates) {
    try {
      const details = await stat(candidate);
      if (!details.isFile() || details.size < 10 * 1024 * 1024) continue;
      // npm timeouts can leave a large but incomplete executable. Probe it before use.
      const probe = spawnSync(candidate, ["--version"], {
        encoding: "utf8",
        timeout: 5000,
        windowsHide: true,
      });
      if (probe.status === 0 && probe.stdout.startsWith("codex-cli ")) return candidate;
    } catch {
      // Try the next candidate.
    }
  }
  return undefined;
}

async function runCodexReview({ runDir, taskPath, candidatePaths }) {
  const { Codex } = await import("@openai/codex-sdk");
  const codexPathOverride = await findCodexCliOverride();
  const codex = new Codex(codexPathOverride ? { codexPathOverride } : undefined);
  const thread = codex.startThread({
    workingDirectory: projectRoot,
    sandboxMode: "read-only",
    approvalPolicy: "never",
    networkAccessEnabled: false,
    modelReasoningEffort: "xhigh",
  });

  const relativeTask = path.relative(projectRoot, taskPath);
  const relativeCandidates = candidatePaths.map((candidate) => path.relative(projectRoot, candidate));
  const prompt = [
    "只读审阅以下下游模型候选结果；不要修改任何文件，也不要调用网络。",
    `任务文件：${relativeTask}`,
    `候选结果：${relativeCandidates.join(", ")}`,
    "首先读取 AGENTS.md、任务文件和候选结果。",
    "审阅代码正确性、范围遵循、凭据安全、可复现性、统计与单细胞方法学风险。",
    "不得把候选模型的陈述当作已验证结果；只有本地文件、测试或日志能支持已验证。",
    "输出：结论（接受/需修改/拒绝）、逐候选比较、关键问题、建议采用方案、需要运行的验证命令。",
  ].join("\n");

  const result = await thread.run(prompt);
  if (!result.finalResponse) throw new Error("Codex 审阅没有返回 finalResponse。");
  const reviewPath = path.join(runDir, "codex-review.md");
  await writeFile(reviewPath, result.finalResponse.trim() + "\n", "utf8");
  return { reviewPath, threadId: thread.id ?? null };
}

async function main() {
  const options = parseArgs(process.argv.slice(2));
  if (options.help) {
    console.log(usage());
    return;
  }

  const apiKey = process.env.OPENCODE_API_KEY;
  if (!apiKey) throw new Error("当前进程未配置 OPENCODE_API_KEY。请重启终端或 Codex 后再试。");

  const task = await readUtf8Input(options.task, "任务文件");
  const contexts = [];
  for (const contextPath of options.contexts) {
    contexts.push(await readUtf8Input(contextPath, "上下文文件"));
  }

  const promptParts = [`# 任务\n\n${task.text.trim()}`];
  for (const context of contexts) {
    promptParts.push(
      `# 上下文：${path.relative(projectRoot, context.absolutePath)}\n\n${context.text.trim()}`,
    );
  }
  const prompt = promptParts.join("\n\n");

  const runDir = path.join(projectRoot, "work", "llm-runs", createRunId());
  await mkdir(runDir, { recursive: true });
  await writeFile(path.join(runDir, "task.md"), task.text, "utf8");
  await writeFile(
    path.join(runDir, "run.json"),
    JSON.stringify(
      {
        created_at: new Date().toISOString(),
        endpoint: ENDPOINT,
        models: modelsForSelection(options.model),
        reasoning_effort: REASONING_EFFORT,
        task_file: path.relative(projectRoot, task.absolutePath),
        context_files: contexts.map((item) => path.relative(projectRoot, item.absolutePath)),
        codex_review_requested: options.review,
      },
      null,
      2,
    ) + "\n",
    "utf8",
  );

  const results = await Promise.all(
    modelsForSelection(options.model).map((model) =>
      callWorker({ apiKey, model, prompt, maxTokens: options.maxTokens }),
    ),
  );
  const candidatePaths = [];
  for (const result of results) candidatePaths.push(await writeWorkerResult(runDir, result));

  let review = null;
  if (options.review) review = await runCodexReview({ runDir, taskPath: task.absolutePath, candidatePaths });

  console.log(
    JSON.stringify(
      {
        status: "ok",
        run_directory: runDir,
        workers: results.map((result) => ({
          model: result.model,
          reasoning_effort: REASONING_EFFORT,
          reasoning_content_present: result.reasoningContentPresent,
        })),
        codex_review: review?.reviewPath ?? null,
      },
      null,
      2,
    ),
  );
}

const invokedDirectly = process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url);
if (invokedDirectly) {
  main().catch((error) => {
    console.error(`错误：${error.message}`);
    process.exitCode = 1;
  });
}
