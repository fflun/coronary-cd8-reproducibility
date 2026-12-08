# v1 P1/P2 审阅意见保留

来源：本任务上一轮只读审阅的对话结论；本文件为 v2 新增的来源说明，不改写 v1 报告或 verification。

- P1：v1 使用 createRequire(...).resolve()，与 SDK 0.147.0 仅提供 import 导出的配置不兼容。原审阅离线复现 ERR_PACKAGE_PATH_NOT_EXPORTED；替身测试绕过了初始化，初始化也不在失败回执捕获范围。本轮同错误复现日志位于 evidence/v1_p1_esm_failure.log（预期 exit1），不调用模型。
- P2：v1 六案例缺少明确应当 ACCEPT 的完整合格候选，无法排除过度拒绝。原始 acceptance_cases.json 永久保留；v2 独立增加两个正向fixture及双向误判检测。

v1 candidate、candidate.patch、原报告、verification、日志和 artifact manifest 均保留；v2 baseline.json 对 v1 文件逐项锁定，末次检查见 evidence/final_integrity.json。
