# 10-HDA 领域构建：专精头 + 领域特征矩阵 + 合成冒烟（2026-11-28）

配套：`src/biocandidate/specialist.py`（专精头）、
`scripts/build_10hda_domain_20261128.py`（领域构建）、
`scripts/smoke_10hda_specialist_20261128.py`（合成冒烟）、
`tests/test_specialist.py`（7 项单测）。上游：
`docs/SUBSTRATE_CONTEXT_20261128_CN.md`（特征契约与稀释证据）、
`docs/10HDA_SMALL_MODEL_DATA_SPEC_CN.md` 0.2。

## 1. 做了什么

按 0.2 规格阶段 2，把 10-HDA 领域实例做成可运行的三个部件：

**专精头 `specialist.py`**：冻结先验之上的残差修正器（纯 numpy 岭回归，确定性）。
输入 = 先验 (mean, sd) + 21 维底物契约 + 族 one-hot；输出 = 有界修正
（|Δ|≤1.5 log10 安全轨）+ 可校准区间（`sqrt(prior_sd²+σ̂²)`，validation 上单标量
校准，沿用项目 scalar-calibration 语义）。治理内建：无 `prior_identity` 拒绝拟合、
<40 行拒绝拟合（对齐规格门槛）、save/load 带契约版本与身份校验、族冷时 one-hot
置零（未见族可预测）。

**领域特征矩阵**（`artifacts/10hda-small-model/domain/`）：

| 部件 | 规模 |
| --- | --- |
| roster（L1 shortlist 全 20 酶，含族/角色/档位/序列 SHA256） | 20 |
| 阶梯分层抽样（每（形态,链长）≤2，源自 2,000 行种子） | 223 底物 |
| 先验批量预测（workbench 安全路径，64/批） | 794 对 |
| 精选块（原 18 对，含 5 步 FBA 最低酶量） | 18 行 |
| **合计矩阵行**（`domain_pairs.csv`，37 列） | **812** |

**合成端到端冒烟**：文档化生成过程（`prior + 0.04×(chain−10) + 0.30×acid −
0.40×aldehyde + 族偏置 + N(0,0.5)`，刻意模拟残差分析实测的族内底物依赖结构），
走通 fit→validation 校准→族冷评估全路径：

| 指标 | 先验 | 专精头 |
| --- | --- | --- |
| 域内 RMSE（train 598/val 150） | 0.747 | **0.528（−29%）** |
| 2σ 覆盖（校准前→后） | 1.000 | → **0.947（标称 95%）** |
| 族冷 RMSE（硫酯酶+FAA 两族整族扣留，62 行） | 0.606 | **0.518（−15%）** |

族冷仍改善是关键读数：底物特征在未见家族上部分迁移（链长/形态信号跨族成立），
族 one-hot 归零不阻断预测——这正是"底物感知上下文"要补的信号。

## 2. 过程发现：C7A8S0 已从 UniProt 删除

为 roster 补序列时发现 SynBioFooDB 给出的 CYP153A 登录号 **C7A8S0（Marinobacter
aquaeolei）在 UniProt 当前为 deleted**（FASTA/JSON 均返回空，2026-11-28 验证；
Marinobacter 属名变动后其 cyp153 条目不再存在）。处置：以全长未审阅条目
**Q2MHE2（Acinetobacter sp. OC4 CYP153，497 aa）作临时替代锚点**，所有输出行
`replaced_accession=yes` 显式标记，manifest 记录替换原因；对照源论文
（10.1021/acs.jafc.5b03833）核实其材料后再定正式登录号。另：P77712（fadM）
官方序列即 132 aa（此前怀疑截断是误判），Q9WWW2（AlkJ，552 aa）完整。

## 3. 声明边界

- 冒烟是**合成标签的机械性验证**：拟合出的头不含任何生物学信息，不得用于排序、
  报告或选择；`synthetic_smoke.json` 全文标注 SYNTHETIC。
- 领域矩阵是推理 roster 与输入装配：无标签、无训练、先验未动；先验输出未校准
  （sd≈1.3），不是排序。
- 阶梯行使用 UniProt 代表序列 + 模板反应串（非实测构建体）；FBA 酶量仅 5 步有值。
- 真实标签到位（≥300 直接行，0.2 规格门槛）前，专精头不接受任何正式拟合。

## 4. 下一步

1. 标签采集按 `docs/10HDA_SMALL_MODEL_DATA_SPEC_CN.md` B 节 + F4 回流规范执行；
   到位后 `SpecialistHead.fit(rows, prior_identity=<checkpoint sha256>)` 即为正式路径；
2. 消融协议：无底物特征 vs 有底物特征 vs 仅族 one-hot，三种子，同冻结划分；
3. C7A8S0 替代登录号的源论文核实（并入 TDR 请求 1 的核实项）。

## 5. 可追溯产物

- `artifacts/10hda-small-model/domain/roster.csv`、`domain_pairs.csv`（812 行）、
  `manifest.json`（全部输入 SHA256）、`synthetic_smoke.json`（合成，全文标注）
- 序列缓存新增：Q9WWW2、P77712、Q2MHE2（`artifacts/10h2da-yeast-prediction/sequences/`）
