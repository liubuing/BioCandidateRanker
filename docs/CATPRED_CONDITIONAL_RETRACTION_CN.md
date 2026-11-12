# CatPred 条件化实验撤回记录（2026-11-12）

## 结论

`scripts/train_conditional_kcat.py` 在 2026-11-09 至 2026-11-12 期间产出的所有条件化指标，**不是 held-out 结果**。原因是每个 split 的 `Dataset` 类在循环内定义，闭包捕获循环变量 `pairs`；循环结束后 `pairs` 只剩最后一个 split（test），于是 `train`、`validation`、`test` 三个 loader 全部指向 test 分片。训练、早停、测试评估和“条件置零”消融都在同一批 test 行上完成。

本记录是撤回凭证，不是新结果。新结果只有在其 `result.json` 同时包含 `loader_isolation_verified: true`、独立的 `split_rows` 与 `validation_metrics`、以及 `checkpoint_sha256` 时才可引用。

## 证据

1. 代码：修复前 `scripts/train_conditional_kcat.py:196-212`，`_DS.__len__` / `__getitem__` 引用的是外层 `pairs`，而不是每轮绑定的局部副本。
2. seed 7：`conditional-seed7.log` 第 30 epoch 的 `val` 五项 `{1.2232, 0.8846, 0.6626, 0.772, 0.970}` 与 `artifacts/catpred-baseline/conditional-seed7/result.json` 的 `test_metrics` 逐项完全一致。
3. seed 123：同样的逐项一致。
4. family-cold conditional：`m2-conditional-seed42.log` 第 29 epoch 的 `val` 与 `artifacts/catpred-baseline/familycold/conditional-seed42/result.json` 的 `test_metrics` 逐项一致。
5. 旧 checkpoint 的 SHA256 已登记在 `configs/catpred_retractions.json`；消费脚本默认拒绝这些 checkpoint。

## 被撤回的数字

| 数字 | 原表述 | 状态 |
|---|---|---|
| 1.2004 ± 0.0307 | conditional 三种子 test RMSE | 撤回；实为 test 自拟合 |
| 1.2125 / 1.2232 / 1.1655 | 各 seed conditional test RMSE | 撤回 |
| 1.2912 / 1.3041 / 1.3768 | 条件置零消融，作为“T/pH 被使用”的证据 | 撤回 |
| 1.1064 / 1.1047 | M1 三成员集成 RMSE | 撤回；另叠加 official split 泄漏与 4 成员平均 bug |
| 1.6838 / 1.3594 | conditional 成员校准 scale | 撤回 |
| 1.2168 / 1.2331 / 1.2207 | “ensemble per seed” | 撤回；这是成员 RMSE 的算术平均，不是逐行集成 |
| 20 °C / 25 °C 最优点 | 10-HDA 条件活性面 | 撤回；表面由被撤回 checkpoint 生成，且未记录 checkpoint hash |

## 已做的修复

- 新增模块级 `_PairsDataset`，每个实例持有自己的 `pairs` 列表。
- 新增 `build_split_loaders(records, cond, collator, batch_size)` 工厂；构造后逐 split 校验 `len(loader.dataset) == len(records[split])`，不一致直接 `RuntimeError`。
- `--output-dir` 默认值改为 `artifacts/catpred-baseline/conditional-seed<seed>`，避免不同 seed 互相覆盖。
- `result.json` 新增 `feature_contract`、`condition_coverage`、`split_rows`、`best_epoch`、`validation_metrics`、`checkpoint_sha256`、`loader_isolation_verified`。
- 新增回归测试 `tests/test_train_conditional_kcat.py`，钉住 split 隔离与行数不匹配的 fail-closed 行为。
- `scripts/ensemble_diagnostic.py` 与 `scripts/predict_conditional_surface.py` 默认拒绝 `configs/catpred_retractions.json` 中的 checkpoint。

## 第二层撤回：反应上下文未对齐（2026-11-12 下午）

泄漏修复后的第一轮干净重跑（test 1.1827 / 1.2009 / 1.1951）仍然是**不可比**的：conditional 训练把 `reaction` 设为空字符串，而 CLI 训练的 chunk/ESM2 基线、以及 `ensemble_diagnostic.py` 都用 `reaction_smiles`。因此“conditional vs 无条件参照”和“三成员集成”混入了反应上下文差异；只有条件置零消融（同一上下文内）仍然有效。

修复：`train_conditional_kcat.py` 现在从 CSV 读取 `reaction_smiles` 并写入 `EnzymeSubstrateRecord.reaction`，与 CLI 适配器一致。第一轮干净重跑产物已复制到 `artifacts/catpred-baseline/superseded-20261112-context/`，checkpoint hash 登记在 `configs/catpred_retractions.json` 的第二条记录（`conditional-context-mismatch-20261112`）。四条 conditional 正在按对齐后的上下文重跑；**只有对齐版结果**可以与 CLI 基线比较或进入集成。

## 最终对齐结果（2026-11-12 完成）

四条 conditional 已在“无泄漏 loader + reaction_smiles 上下文对齐”下重跑完成：

| 运行 | best epoch | val RMSE | test RMSE | 条件置零消融 | 结论 |
|---|---:|---:|---:|---:|---|
| seed 7 | 30 | 1.1659 | **1.1783** | 1.2008 | T/pH −0.0225 |
| seed 42 | 23 | 1.2074 | **1.2117** | 1.2529 | T/pH −0.0412 |
| seed 123 | 30 | 1.1892 | **1.2053** | 1.2380 | T/pH −0.0327 |
| **三种子** | — | — | **1.1984 ± 0.0177** | 1.2306 | official split（有泄漏） |
| family-cold seed 42 | 2 | 1.5836 | **1.5589** | 1.5663 | family-cold 下 T/pH 无增益 |

可引用的表述：

- official split 上 conditional 三种子 1.1984 ± 0.0177，低于 chunk 1.2400 ± 0.0299 与 ESM2-t12 frozen 1.2743；但 official split 有 2,226/2,316 test 行与 train 共享 20% cluster，只能作 leaky-split 比较。
- family-cold 上 conditional 1.5589，**差于** chunk 1.5282；条件化没有带来 family-cold 泛化增益。M2 三成员 family-cold 集成为 1.5129，相对 official-split 集成 1.1399 恶化 0.373 RMSE（33%）；详见 `docs/CATPRED_M2_FAMILYCOLD_RESULTS_CN.md`。
- 条件置零消融稳定变差 0.02–0.04，说明 T/pH 信号被模型使用；但它是“使用了条件”，不是“条件带来泛化”。

## 重跑计划（已完成）

旧产物先复制到 `artifacts/catpred-baseline/retracted-20261112/` 保留审计，再原地重跑：

```bash
python -u scripts/train_conditional_kcat.py --seed 7 \
  --output-dir artifacts/catpred-baseline/conditional-seed7
python -u scripts/train_conditional_kcat.py --seed 42 \
  --output-dir artifacts/catpred-baseline/conditional-seed42
python -u scripts/train_conditional_kcat.py --seed 123 \
  --output-dir artifacts/catpred-baseline/conditional-seed123
python -u scripts/train_conditional_kcat.py --seed 42 \
  --output-dir artifacts/catpred-baseline/familycold/conditional-seed42 \
  --split-json artifacts/catpred-baseline/kcat-split-familycold.json
```

完成后才能重新计算 M1、校准、seed variance 和 10-HDA 活性面；并且 M1 仍受 official-split 泄漏限制，不能恢复为“冻结工具”。
