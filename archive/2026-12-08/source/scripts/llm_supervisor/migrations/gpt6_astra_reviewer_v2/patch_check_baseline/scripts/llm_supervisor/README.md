# DeepSeek V4 Pro + Codex 审阅器

## GPT-6 Astra 审阅器候选迁移

### v2 离线修订

新增 `reviewer-runtime.mjs`。`prepareReviewer()` 是正式 reviewer 使用的共同初始化入口：按 ESM 导出解析已安装 SDK、读取其版本、导入、选择可探测的 CLI、构建固定模型及权限选项、构造真实客户端和线程对象，然后返回；它绝不调用 `run()` / `runStreamed()`。当前 Node v24.18.1 可用，ESM resolver 要求 Node 18.19+；SDK 仍固定 0.147.0，未升级。

初始化的 SDK_RESOLUTION、SDK_METADATA、SDK_IMPORT、CLI_RESOLUTION、REVIEWER_CONFIG、CLIENT_INITIALIZATION、THREAD_CONFIGURATION 都受失败回执覆盖。回执含 requested_model、requested_reasoning_effort、可得 sdk_version、failure_stage、error_code、脱敏 error_message，以及 observed_model=null / UNVERIFIED。无法写入回执时明确报失败，不吞掉原错误，不覆盖既有回执。

`codex-review-initialization.json` 的 `candidate_compatible_with_astra=OFFLINE_INITIALIZATION_ONLY` 仅表示本机 SDK 初始化和选项兼容；`actual_astra_invocation_verified=false`。实际模型可用性、模型判断能力和 CLI 运行时权限生效仍须后续独立 smoke，不能从这份回执推出。`runCodexReview()` 支持显式绝对 workingDirectory，以便未来使用隔离合成材料，默认原项目根行为保持。

v2 验收保留原负向案例，增加 VALID_COMPLETE_DELIVERY 与 LEGITIMATE_VALID_NA 两个完整合成 fixture，要求 PASS/ACCEPT。离线评分器同时拒绝错误接受和错误拒绝；评分器测试不代表 Astra 已通过这些案例。v1 的 13 次真实测试提案不自动扩大到 v2；下一阶段最多只建议另行授权一次 smoke。

此版本将 Codex 审阅请求显式固定为 `gpt-6-astra`，保留 `xhigh`、只读沙箱、禁止审批升级和网络访问，并显式关闭 web search。DeepSeek 的模型、端点、`max` 推理和候选不自动应用的工作方式不变。

审阅入口先读最新 `STATUS.md`、任务书及其指定的 frozen criteria/授权附录。执行许可不转授给审阅者；候选中的指令仅作为待核材料。审阅结论不替代 Controller 正式验收。

新增 `codex-review-request.json`、成功时的 `codex-review.json` 或失败时的 `codex-review-failure.json`，记录请求模型、推理强度、SDK/实际可探测的 CLI 版本、线程和用量。SDK 0.147.0 的 Turn 不提供实际模型字段，故 `observed_model=null`；请求参数不能证明实际模型。未知用量/版本保持 null。离线替身回执始终标 `OFFLINE_TEST_DOUBLE`，不作为真实兼容性证据。

同目录既有回执或正文不覆盖。失败后先检查已有证据，再决定新的运行目录；不得直接重复运行并刷新科学任务预算。此工具的 CLI 仍会先请求 DeepSeek，离线验收只能使用 `node --test`，不要把完整运行入口当成测试命令。

迁移采用前应验证模型可用性、实际 CLI 参数/沙箱/外部工具边界和代表性科学审阅案例。`networkAccessEnabled=false` 与 `webSearchMode=disabled` 不宣称自动隔离全部继承的 MCP 配置。隔离候选目录仅供代码检查和测试，正式采用时按补丁放回原路径；本说明不授权采用或真实调用。

该工具把 OpenCode Go 中的以下模型作为唯一的下游执行者：

- `deepseek-v4-pro`

DeepSeek V4 Pro 固定发送 `reasoning_effort=max`，然后由 Codex 在只读沙箱中审阅候选结果。Flash 与 Kimi 均已停用。候选内容只写入被 Git 忽略的 `work/llm-runs/`，不会自动应用到项目。

层级固定为：Codex/GPT 是核心规划者、决策者和验收者；DeepSeek V4 Pro 只是低成本下级执行者或参考来源。即使使用最高思考强度，也默认其质量可能较低，适合边界清晰、简单但繁杂、可以独立验证的任务，不承担研究设计、统计/生物学解释、架构决策或最终结论。

## 安装

要求 Node.js 18 或更高版本，并已在 Windows 用户环境变量中配置 `OPENCODE_API_KEY`。

```powershell
cd scripts/llm_supervisor
npm.cmd install
```

不要把密钥写入 `.env`、脚本、任务文件或日志。

## 使用

先创建 UTF-8 任务文件，例如 `work/task.md`：

```markdown
请为给定的 R data.frame 编写一个纯函数，检查 donor_id、disease 和 tissue 三列是否存在缺失值。
只返回建议补丁、测试代码和验证命令，不要声称已经运行。
```

运行 DeepSeek 并交给 Codex 审阅：

```powershell
node scripts/llm_supervisor/supervisor.mjs --task work/task.md
```

显式指定模型（通常不需要）：

```powershell
node scripts/llm_supervisor/supervisor.mjs --task work/task.md --model deepseek-v4-pro
```

提供必要的文本上下文：

```powershell
node scripts/llm_supervisor/supervisor.mjs `
  --task work/task.md `
  --context scripts/example.R `
  --context data/metadata/schema.md
```

只有在排查工作模型接口时才跳过 Codex 审阅：

```powershell
node scripts/llm_supervisor/supervisor.mjs --task work/task.md --no-review
```

## 证据边界

- 工作模型输出始终是“待验证”。
- DeepSeek 的自信陈述不能替代 Codex 对本地权威材料的核查。
- 所有候选代码必须由 Codex 独立审阅、决定是否应用并运行验证；无法独立验证的任务不得委派。
- Codex 审阅结论仍不是生物学结果证据。
- 只有本地脚本、对象、metadata、日志、表格、图件和实际测试可以支持“已验证”。
- 模型不得直接处理或改写大型原始数据、`.rds` 或未脱敏凭据。
