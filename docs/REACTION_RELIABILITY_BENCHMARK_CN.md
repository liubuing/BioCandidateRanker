# Yeast-MetaTwin 反应可靠性基准：第一步方法工件

日期：2026-12-16。性质：新算法的第一步基准与特征管线，不是地下反应验证，也不是通路性能声明。

## 1. 做了什么

把清华 LiLab 的 Yeast-MetaTwin 候选反应空间改造成一个**可审计的反应可靠性基准**：

- 输入模型：`yeast-GEM.yml`（4,131 条已知反应）与 `Yeast-MetaTwin.yml`（7,512 条反应，其中 3,381 条地下候选）；
- 输入证据：部署目录已有的反应置信度、地下反应溯源、酶证据、代谢物结构映射四张表；
- 新增模块：`src/biocandidate/reaction_reliability.py`；
- 新增构建脚本：`scripts/build_reaction_reliability_benchmark.py`；
- 输出：`artifacts/reaction-reliability/`。

外部 `D:\biological\Metabolic model prediction` 全程只读；所有输入 SHA256 记录在 manifest。

## 2. 特征契约：盲特征与证据特征分离

### 盲特征（可用于可靠性模型）

- 反应物/产物数、代谢物数；
- GPR 有无、基因数、and/or 复杂度；
- 区室数、跨膜/过氧化物酶体/线粒体/ER；
- 公式覆盖率、电荷覆盖率；
- 元素平衡、电荷平衡、最大元素偏差、碳delta；
- 已知/地下代谢物数、已知代谢物比例、已知/地下反应邻居数；
- ATP/NAD/NADP/FAD/FMN/CoA/O₂/血红素/醌参与；
- 可逆性、上下界。

### 证据特征（只用于分析，不进入盲基线）

- 外部交叉引用、KEGG/MetaNetX 反应 ID；
- RXNdb direct match、规则相似度；
- EC 注释；
- 酶证据行数、唯一蛋白数、唯一 EC 数、蛋白映射率。

### 标签语义

标签不是“真/假”，而是证据层级：

| 层级 | 数量 | 含义 |
| --- | ---: | --- |
| `external_crossref` | 1,959 | 已策展/数据库交叉引用参考层 |
| `model_only` | 2,172 | 已知模型反应，但无外部交叉引用 |
| `prediction_provenance` | 3,330 | 有选定 RXNdb 溯源的地下候选 |
| `review_required` | 51 | 无选定 RXNdb 匹配，暂挂 |

**地下反应是候选，不是负样本。** 这是整个基准的声明边界。

## 3. 基线结果与必须说明的“虚高”

所有基线只用盲特征，按“相同代谢物集合”分组做 5 折 StratifiedGroupKFold，防止同一反应集合跨折泄漏。

### 3.1 四分类分层基线

- accuracy 0.9358，balanced accuracy 0.9440，macro-F1 0.9337；
- majority baseline macro-F1 0.1536。

**但不能把这当可靠性证据。** 已知/地下网络成员特征本身与证据层级强相关，四分类任务部分循环。文档和 JSON 都已标注。

### 3.2 已知反应内部：能否预测有无外部交叉引用

- 2,172 `model_only` vs 1,959 `external_crossref`；
- accuracy 0.8945，balanced accuracy 0.8954；
- ROC-AUC **0.9552**，AP **0.9323**。

这说明：即使在已知反应内部，化学计量、GPR、区室和网络结构等盲特征也携带“是否容易被外部数据库交叉引用”的真实信号。

### 3.3 地下反应内部：有溯源 vs 无溯源

- 3,330 `prediction_provenance` vs 51 `review_required`；
- AUC 1.000。

**这是平凡可分，不是模型胜利。** 无溯源样本恰好全是无 GPR、无公式、无已知代谢物的 `rxnu`。它适合做管线自检，不适合支撑可靠性声明。

### 3.4 困难子基准：地下规则匹配质量

只在 3,330 条 `prediction_provenance` 内，以 `rxndb_similarity >= 0.95` 为高相似度，其余为较低相似度：

- 高 2,488 / 低 842；
- accuracy 0.6991，balanced accuracy 0.6505，macro-F1 0.6347；
- ROC-AUC **0.7141**，AP **0.8683**。

单变量探索中，没有任何盲特征单独超过约 0.54 的方向性 AUC；信号来自特征交互。**这正好支持新算法不能靠一个阈值或一个规则，而要做多特征可靠性门控。**

## 4. 10H2DA 候选扩展反应审计

用同一特征管线审计了 10H2DA 的四条候选反应：

| 反应 | 元素平衡 | 电荷平衡 | GPR |
| --- | --- | --- | --- |
| CAND_T2DEC_THIOESTERASE_P | 通过 | 通过 | 无 |
| CAND_T2DEC_OMEGA_HYDROXYLASE_P | 通过 | 通过 | 无 |
| CAND_T2DEC_COA_OMEGA_HYDROXYLASE_P | 通过 | 通过 | 无 |
| CAND_10H2DA_COA_THIOESTERASE_P | 通过 | 通过 | 无 |

结论很明确：**四条路线在化学计量上可行，但酶学指派完全未验证。** 这就是下一步可靠性门控要解决的对象，而不是再跑一次 FBA。

## 5. 这一步在新算法中的位置

目标算法是“前序残差驱动的可靠性感知逆合成通路优化”。本次完成的是第一层：

```text
Yeast-MetaTwin 候选反应
  → 盲特征提取（本次完成）
  → 证据层级基准（本次完成）
  → 反应可靠性门控（下一步）
  → BioCandidateRanker 动力学后验
  → 机会约束通路优化
  → 通路级主动学习
```

下一步应做：

1. 在 `known_crossref` 与 `underground_rule_quality` 上训练校准的可靠性模型；
2. 加入 OOD/弃权，避免对 `rxnu` 类无信息样本强行给分；
3. 用前序残差和实验验证更新反应可靠性；
4. 把反应可靠性传播到通路成功率，而不是只输出反应分数。

## 6. 产物

- `artifacts/reaction-reliability/benchmark.csv`：7,512 行，盲特征 + 证据特征 + 标签；
- `candidate_extension_10h2da.csv`：4 条候选扩展反应；
- `summary.json`：证据层级、平衡率、GPR、网络连通统计；
- `baseline_metrics.json`：四分类 + 三个子基准；
- `oof_predictions.csv`、`oof_*.csv`：分组交叉验证预测；
- `manifest.json`：全部输入/输出 SHA256、环境版本、特征契约与声明边界。

## 7. 声明边界

- 证据层级不是生化真值；地下反应不是负样本；
- 平衡未知不等于不平衡；
- 基线是诊断，不是新算法性能声明；
- 本次没有验证任何地下反应，也没有预测通路产率；
- 外部项目只读，许可证与再分发权利仍需在论文开源前单独核实。
