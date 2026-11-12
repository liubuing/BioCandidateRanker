# 特征契约 v2 草案:温度与 pH 条件化

版本:0.2-draft
日期:2026-11-09（2026-11-12 修订）
状态:**草案,未冻结。** 原“已冻结为 M1 工具契约”的说法已撤回：条件化训练脚本存在
DataLoader 闭包泄漏，训练/早停/测试都在 test 分片上完成；official CatPred-DB split
也不是 family-cold。泄漏修复后的第一轮干净重跑又发现反应上下文未对齐（conditional
用空 reaction，CLI 基线用 reaction_smiles），已按对齐上下文重跑。证据与影响见
`docs/CATPRED_CONDITIONAL_RETRACTION_CN.md` 与 `configs/catpred_retractions.json`。
在对齐重跑完成前，本文中的条件化数字不得引用。
前置:`docs/10HDA_SMALL_MODEL_DATA_SPEC_CN.md`、`configs/catpred_baseline_protocol.json`
动因:CatPred-DB 入库审计显示温度覆盖 96.2%（train 18,043/18,751，144 个取值）、
pH 覆盖约 96.8%（227 个取值），第一次使“因子条件化的活性面模型”拥有许可干净、
规模足够的训练数据。注意：train 中只有 **89.13%** 的行位于 20–40 °C，≥60 °C 有
**1,100 行**；因此 25–37 °C 插值窗口是保守选择，不是“95% 数据都在 20–40 °C”。

## 1. 动机与目标

严格 v1 契约(`src/biocandidate/data/normalized_kinetics.py`)只接受序列、底物、上下文哈希桶
与可选 FBA 特征;测量条件(温度、pH)既不在行内也不进模型。CatPred-DB 的每一行都携带
`temperature` 与 `ph` 列,归一化转换器已把它们保留在 JSONL 的 provenance 里
(`artifacts/catpred-baseline/kcat-normalized.jsonl`)。契约 v2 的目标是把这两列提升为
**可选的条件化输入**,使模型能够输出 kcat = f(序列, 底物, T, pH) 的活性面,
同时保证 v1 checkpoint 与 v1 数据文件完全不受影响。

## 2. 字段定义

| 字段 | 类型 | 物理单位 | 合法范围 | 缺失表示 |
|---|---|---|---|---|
| `temperature_C` | float | 摄氏度 | -20 ≤ T ≤ 150 | 字段缺省或 `null` |
| `ph` | float | pH 单位 | 0 ≤ pH ≤ 14 | 字段缺省或 `null` |

位置:JSONL 行的顶层(与 `sequence`/`substrate_smiles` 平级),而不是埋在
`labels[].provenance` 里。v1 读取器忽略未知字段,因此 v2 行对 v1 完全向后兼容。

## 3. 模型侧约定(草案)

- 两个标量经**仿射标准化**(训练集 train 分区统计的 μ/σ,统计量写入 checkpoint)
  后,与一个 1 维“条件存在”指示位组成 **3 维张量**(2 个标准化值 + 1 个指示位),
  经小型 MLP 投影后加到上下文 token 上;文档旧称 `condition_dim=2` 只数了连续值,
  实际实现宽度为 3;
- **缺失即空条件**:缺失对编码为零向量,并额外输出一个 1 维"条件存在"指示位;
  禁止均值插补、禁止用 25 °C/7.0 之类的默认值填充(沿用数据字典第 1 节禁插补规则);
- 上下文哈希桶不变;`context_fields=4` 与 `fba_context_dim=8` 语义不变;
- checkpoint 必须记录 `feature_contract: "v2"` 与标准化统计量;v1 checkpoint
  (`feature_contract` 缺省)加载 v2 数据时忽略条件字段并警告。

## 4. 验证规则(失败关闭)

1. `temperature_C` 超出合法范围、或 `ph` 超出 [0, 14] → 整行拒绝并给 `reason_code`;
2. 同一 (序列, 底物, T, pH) 在 train 与 validation/test 重复出现 → 构建划分时即拒绝
   (条件化使"同条件泄漏"从抽象风险变成具体检查项);
3. provenance 里的原始 `temperature`/`ph` 字符串无法解析为浮点 → 行保留 v1 语义,
   条件标记为缺失,并计入缺失统计——**不静默丢弃行**;
4. 训练预检:若条件存在率低于 50%,命令行必须以 `--allow-low-coverage` 显式确认。

## 5. 与现有冻结资产的关系

- UniKP 语料无温度/pH 列:v1 行为对其完全不变;
- CatPred-DB kcat 基线(`catpred_baseline_protocol.json`)在 v1 契约下运行,
  作为"无条件化参照";
- 对齐后的条件化结果(2026-11-12,`reaction_smiles` 上下文与 CLI 一致):

| 运行 | test RMSE | 条件置零消融 |
|---|---:|---:|
| conditional seed 7 | 1.1783 | 1.2008 |
| conditional seed 42 | 1.2117 | 1.2529 |
| conditional seed 123 | 1.2053 | 1.2380 |
| **三种子均值 ± SD** | **1.1984 ± 0.0177** | 1.2306 |
| family-cold seed 42 | 1.5589 | 1.5663 |

结论:

1. **official split 上条件化有边际收益**：1.1984 低于 chunk 1.2400 与 ESM2-t12 frozen 1.2743；条件置零消融稳定变差 0.02–0.04，说明 T/pH 信号确实被使用。
2. **这个收益不能当作泛化证据**：official split 有 2,226/2,316 test 行与 train 共享 20% cluster；family-cold 下 conditional 1.5589 反而差于 chunk 1.5282，且消融 1.5663 略好于条件化。
3. 因此契约 v2 目前只能作为“条件输入接口 + 泄漏对照实验”，不能冻结为工具契约，也不能用于 10-HDA 专精头的初始化。
4. 10-HDA 活性面仍是 exploratory surface，不是专精先验；其 checkpoint 与 SHA256 记录在 `conditional_surface_summary.json`。

## 6. 开放问题(冻结前必须解决)

1. 条件化交互深度:拼接进上下文层(最简)还是作为 task-query 的调制信号(更强表达)?
   以 3 种子消融定夺;
2. 外推边界:T/pH 外推到训练分布之外(如 ≥60 °C 在 train 中有 1,100 行)时的校准声明;
   倾向于按因子分位报告区间,不做全域外推声明;
3. Km 端点纳入后,`log10_km` 的条件覆盖是否足够支撑同协议训练。
