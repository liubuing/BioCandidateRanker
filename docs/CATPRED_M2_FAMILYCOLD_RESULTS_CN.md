# CatPred-DB M2 family-cold 结果（2026-11-12）

## 结论

在零簇重叠的 family-cold 划分上，三个成员的测试 RMSE 全部落在 **1.51–1.56**；official split 上的 1.14–1.24 不能复现。official split 的 2,226/2,316 test 行与 train 共享 20% 序列簇，这一泄漏把 RMSE 压低了约 **0.27–0.37**。

**M2 是目前唯一可以称为“无泄漏”的 CatPred-DB 数字；它仍然不是跨语料独立验证**（CatPred 7,177 条唯一序列中 5,174 条与 UniKP 共享 30/80 家族）。

## 划分

`artifacts/catpred-baseline/kcat-split-familycold.json`：

- 使用 CatPred-DB 自带 `sequence_20cluster` 列，整簇分配；
- 按簇数 80/10/10，seed 20261112；
- train / validation / test = **19,168 / 2,279 / 1,704 行**；
- 簇数 **2,047 / 256 / 256**，零簇重叠；
- 同源阈值比项目标准（30%）更严格：20% cluster。

## 结果

| 成员 | test RMSE | MAE | Pearson | 1σ coverage |
|---|---:|---:|---:|---:|
| chunk-seed42 | **1.5282** | 1.1726 | 0.3556 | 0.660 |
| esm2-t12-frozen-seed42 | 1.5445 | 1.1487 | 0.3302 | 0.728 |
| conditional-seed42 | 1.5589 | 1.2095 | 0.3011 | 0.766 |
| **三成员集成** | **1.5129** | 1.1541 | 0.3952 | 0.471 |

对照：

| 口径 | chunk | ESM2-t12 frozen | conditional | 集成 |
|---|---:|---:|---:|---:|
| official split（泄漏） | 1.2076 | 1.2743（三种子） | 1.2117 | 1.1399 |
| family-cold（无泄漏） | 1.5282 | 1.5445 | 1.5589 | 1.5129 |
| 落差 | +0.3206 | +0.2702 | +0.3472 | +0.3730 |

细节：

- family-cold 上 conditional 的 condition-zero 消融为 **1.5663**，比条件化本身（1.5589）略差，RMSE 差为 0.0074。单种子结果不足以证明 T/pH 有稳定的泛化收益。
- family-cold 集成相对最佳成员只改善 **0.0153**，远小于 official split 上集成相对最佳成员的 0.0678。
- 三个成员都是 seed 42 单种子；M2 目前没有三种子方差。不要把单种子差异解读为成员排序。
- 集成的 1σ coverage 只有 0.471，说明未校准的不确定性在 family-cold 上明显过窄；这不是校准声明。

## 与 M1 的关系

M1（official split 三成员集成 1.1399）继续只作 **leaky-split 历史对照**。M2 不是 M1 的“修正版”，而是不同划分、不同问题：

- M1 回答“在官方分片上能拟合到什么程度”；
- M2 回答“换到零簇重叠的家族后还剩多少”。

两者不能混表，也不能用 M2 反向挑 M1 的成员或 seed。

## 声明边界

可以说：

- “在 CatPred-DB 20% family-cold 划分上，三个成员 test RMSE 为 1.51–1.56；official-split 的 1.14–1.24 不能复现。”
- “条件化相对条件置零在 family-cold 单次运行中改善 0.0074 RMSE；尚无多种子或配对区间支持稳定收益。”
- “M2 集成为 1.5129，仅比最佳成员好 0.015。”

不能说：

- “M2 是跨语料独立验证”（72% CatPred 序列与 UniKP 共享家族）。
- “M2 证明某个成员更好”（单种子、差异小、无 family bootstrap）。
- “M2 的 coverage 已校准”（1σ 0.471）。
- “conditional 的 T/pH 有稳定泛化收益”（family-cold 仅有单种子的小幅差异）。

## 证据

- `artifacts/catpred-baseline/kcat-split-familycold.json`
- `artifacts/catpred-baseline/familycold/chunk-seed42/test_metrics.json`
- `artifacts/catpred-baseline/familycold/esm2-t12-frozen-seed42/test_metrics.json`
- `artifacts/catpred-baseline/familycold/conditional-seed42/result.json`
- `artifacts/catpred-baseline/familycold/benchmark.json`
- `artifacts/catpred-baseline/split-leakage-audit.json`
- `artifacts/catpred-baseline/familycold/cross-corpus-family-audit.json`
