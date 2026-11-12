# M1 集成处置决定（2026-11-12）

## 决定

**M1 从“已冻结的研究级先验工具”降级为“leaky-split 历史对照”。** 它不再是可引用的集成模型，不能用于候选排序、泛化声明或论文主结果。M2 family-cold 重训是唯一替代路径；M2 完成前不存在“无泄漏集成”。

状态已写入 `configs/catpred_ensemble_protocol.json` 的 `status` 与 `disposition` 字段（amendment 2）。

## 三个独立缺陷

### 1. official split 不是 family-cold

`artifacts/catpred-baseline/split-leakage-audit.json`：

- test 2,316 行中 **2,226 行（96.1%）** 与 train 共享 20% 序列簇；
- train/test 之间有 **1,343 条完全相同的序列**；
- 即使把阈值放宽到 99% cluster，仍有 1,939 行共享。

因此 M1 的 1.1064 / 1.1047 是在序列级泄漏的分片上得到的，不能作为泛化证据。

### 2. conditional 成员是 test 自拟合

`configs/catpred_retractions.json` 记录了完整证据。conditional 成员的 1.2125 不是 held-out；条件置零消融也不能证明 T/pH 被真实使用。

### 3. 集成诊断脚本把 4 个成员算成了 “mean_of_3”

修复前 `scripts/ensemble_diagnostic.py`：

- `preds` 实际包含 chunk、unfrozen、t30、conditional 四个成员；
- `ensemble = torch.stack(list(preds.values())).mean(dim=0)` 是 **4 成员平均**；
- `ensemble_mean_of_4_with_t30` 重复同一计算，所以两个 1.1064 完全相等；
- `test_records()` 把 `temp`/`ph` 永远设为 `None`，conditional 成员实际在“条件全缺失”模式下评估，得到 1.2895，而不是 1.2125。

修复后：`preds` 只保留协议定义的三个成员；t30 进入 `extra_members`，单独报告；conditional 的 T/pH 从 test CSV 解析，缺失才置零；输出记录 `member_count`、`condition_coverage` 和 `conditional_checkpoint_sha256`。conditional checkpoint 若仍在 `configs/catpred_retractions.json` 中，脚本默认拒绝运行。

## 允许与禁止

允许：

- 作为“official-split 泄漏对照”引用，必须同时标注 split 泄漏与 conditional 自拟合；
- 作为历史 artifact 保留，不删除。

禁止：

- 称为 frozen / governed / M1 tool；
- 用于候选排序、酶设计建议、论文主结果；
- 与 M2 family-cold 数字混在同一张表里；
- 在未重跑 conditional 的情况下重新计算集成或校准。

## 替代路径

1. 先完成 conditional 的干净重跑（seed 7/42/123 + family-cold），确认 `loader_isolation_verified: true`，并且 `reaction` 与 CLI 基线同为 `reaction_smiles`。
2. 完成 M2 的 chunk / conditional / ESM2-t12-frozen 三个成员在 `kcat-split-familycold.json` 上的独立 test 评估。
3. 只有三个成员都有独立 test 记录后，才起草 **M2 ensemble protocol**；新协议不得复用 M1 的 official-split 数字，也不得把 M1 作为先验。

## 最终重算（2026-11-12，仍为 leaky-split 参考）

条件化对齐重跑完成后，`ensemble_diagnostic.py` 已用干净 checkpoint 重算：

| 项 | 值 |
|---|---:|
| 成员 chunk / unfrozen / conditional | 1.2076 / 1.2302 / 1.2117 |
| 三成员逐行集成 RMSE | **1.1399** |
| 加入 t30 的四成员对照 | 1.1358 |
| 条件化成员校准 scale | 1.2847（1σ 0.630 → 0.744） |
| 集成校准 scale | 1.5522（1σ 0.551 → 0.739） |

这些数字**仍然不能恢复 M1 的工具地位**：official split 的 2,226/2,316 test 行与 train 共享 20% cluster，全部数字仍是泄漏分片上的比较。M2 family-cold 已完成：chunk **1.5282**、ESM2-t12 **1.5445**、conditional **1.5589**、三成员集成 **1.5129**；相对 official split 的 1.1399，集成 RMSE 恶化 **0.373（33%）**。M1 继续只作历史/泄漏对照，不得与 M2 混表。

## 一句话

M1 的问题不是“分数不够高”，而是“分数来自哪里”无法成立；在 M2 完成前，任何 M1 数字都只能放在“泄漏对照”一栏。
