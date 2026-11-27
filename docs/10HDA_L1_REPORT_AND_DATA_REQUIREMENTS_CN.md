# 10-HDA 候选优先级：L1 报告与实验数据汇总规范

日期：2026-11-14
版本：v1.0
性质：项目内部报告 + 实验数据规范。L1 分诊表是决策辅助，不是经验证的排序器。

---

## 1. 执行摘要

1. **目标**：为王浆酸（10-HDA）路线建立一个可用的候选酶优先级工具，先缩小候选范围，再用小成本实验验证排序方向。
2. **现有资产**：冻结的 `log10(kcat)` 预测（18 个酶-底物对）、Yeast-MetaTwin FBA 酶量账本、SynBioFooDB C10 文献筛查、MetaTwin 对比结论。
3. **L1 结果**：20 个分诊条目（8 A / 8 B / 4 C），其中 **7 个基因优先安排**；生产侧首选 TES1，消耗侧首选 FOX2/SFA1/POT1/POX1，HFD1 采用“文献优先于模型”的覆盖。
4. **能主张什么**：把 134 个 C10 候选缩到 7 个优先基因，并给出理由、不确定性、建议动作。
5. **不能主张什么**：模型能可靠排序；能预测滴度；能替代湿实验。所有预测 sd≈1.25–1.35，排序差异大多小于一个 sd。
6. **需要的决定**：确认目标产物（10-HDA 还是 10-oxo/sebacate）；选择 pilot 家族；批准 3–5 万元、6–8 周的预实验。

---

## 2. 目标产物决定角色

本报告默认目标是 **10-HDA 积累**。在这个目标下：

| 角色 | 基因 | 工程动作 |
|---|---|---|
| 生产侧 | CYP52M1、TES1/PTE1、FAA2、CYP153A、AlkJ | 过表达 |
| 消耗侧 | POX1、FOX2、POT1、SFA1、ADH1/ADH2、HFD1、ALD2/3/6 | 敲低/敲除 |
| 对照 | CYP505 | 区域选择性对照 |

如果目标是 **10-oxo 或 sebacate**，SFA1/ADH/ALDH 的角色翻转为过表达。**这个决定必须先做**，否则构建体会做反。ADH pilot 的测定本身不受影响（都是测同一批酶对 10-HDA/10-oxo 的 kcat），只是解释方向不同。

---

## 3. 证据基础与方法

### 3.1 预测

- 模型：`artifacts/full-homology-baseline/best.pt`（ESM-2 多模态 `log10(kcat)`；历史同源冷 test RMSE 1.3916，Pearson 0.381）。
- 输入：任务 1 的 11 个酶-底物对（10H2DA 路径）和任务 2 的 7 个酶-底物对（10HDA 末端氧化）。
- 不确定性：原始模型 sd，未校准；无 conformal 区间。

### 3.2 FBA 酶量账本

- 模型：Yeast-MetaTwin（SHA256 `7b257623...`）。
- 输出：维持锚点通量（0.274011）所需的最低酶量（mg/gDW）。
- 用途：判断“过表达谁最可能提通量”，不是实测表达量。

### 3.3 文献与对比

- SynBioFooDB C10 筛查：170 个命中化合物、453 条制造记录、134 个唯一 UniProt、36 篇文献。
- MetaTwin 对比：路线 A/B 不可分；消耗风险真实；HFD1 排序分歧。

### 3.4 分诊评分

- 生产侧：`0.4 × kcat 百分位 + 0.3 × (1 − FBA 酶量百分位) + 0.2 × 文献 + 0.1 × 可测性`。
- 消耗侧：`0.5 × kcat 百分位 + 0.3 × 文献 + 0.2 × 可测性`。
- 分数只用于同角色内排序，不跨角色比较；A/B/C 档允许人工覆盖（例如 CYP52M1 路线 A 因 assay 难度降为 B，HFD1 因文献证据升为 A）。

---

## 4. L1 结果

### 4.1 生产侧（过表达）

| 优先级 | 基因（UniProt） | 底物 | 预测 kcat (s⁻¹) | FBA (mg/gDW) | 动作与理由 |
|---:|---|---|---:|---:|---|
| A1 | TES1/PTE1（P41903） | 10-HO-dec-2-enoyl-CoA | 7.7 | **0.381** | 过表达；kcat 高、FBA 负担最低 |
| A1 | TES1/PTE1（P41903） | dec-2-enoyl-CoA | 6.5 | 0.449 | 过表达；共用硫酯酶步骤 |
| A2 | CYP52M1（B8QHP1） | dec-2-enoyl-CoA（路线 B） | 3.7 | 1.212 | 过表达；通路瓶颈，酶量约为路线 A 的一半 |

### 4.2 消耗侧（敲低/敲除）

| 优先级 | 基因（UniProt） | 底物 | 预测 kcat (s⁻¹) | 动作与理由 |
|---:|---|---|---:|---|
| A3 | FOX2（Q02207） | 10-HO-dec-2-enoyl-CoA | **28.6** | 敲低/敲除；消耗侧最高，可绕过 POX1 |
| A4 | SFA1（P32771） | 10-HDA | 23.0 | 敲低/敲除；10-HDA 末端氧化证据最强，assay 最容易 |
| A5 | POT1（P27796） | 3-oxodecanoyl-CoA | 15.0 | 敲低/敲除；β-氧化链缩短 |
| A6 | POX1（P13711） | decanoyl-CoA | 9.4 | 敲除；标准靶点，单敲可能不够 |
| A7 | HFD1（Q04458） | 10-oxodecanoate | 4.6 | 敲低/敲除；文献优先于模型 |

B 档（8 条目）：ADH1、ADH2、ALD2、FAA2（生产/消耗两条）、CYP52M1 路线 A、CYP153A、AlkJ。
C 档：ALD3、ALD6、CYP505（对照）、fadM（外排，非 kcat 排序）。

### 4.3 三条关键判断

1. **TES1 是低负担首选**：0.38–0.45 mg/gDW，现实酶量下不构成瓶颈。
2. **CYP52M1 是瓶颈但难做**：膜结合 P450，需 CPR/NADPH；路线 B 的酶量约为路线 A 的一半。
3. **消耗风险是定量的**：FOX2/SFA1/POT1/POX1 的预测 kcat 全部高于生产侧；单敲 POX1 可能被 FOX2 旁路。
4. **HFD1 是文献覆盖模型的案例**：模型 4.6 s⁻¹ 最低，但 MetaTwin 凭长链脂肪醛证据排第 1；差距 0.68 log≈4.8 倍，仍小于 sd（数值为 2026-11-28 C10 SMILES 修正后重跑值）。

---

## 5. L2 pilot 建议

### 5.1 推荐设计（ADH/ALDH 消耗侧）

- 家族：SFA1、ADH1、ADH2 + 5 个同源物 = 8 个构建体。
- 底物：10-HDA（商业可购）；可选 10-oxo 作为第二底物。
- 读出：NAD⁺/NADP⁺ 还原，340 nm 连续吸收。
- 规模：8 构建体 × 3 批独立蛋白 = 24 条测量（8 条合格记录）。
- 预注册：先冻结模型对 8 个构建体的排序，再测。
- 成功标准：纯度 ≥90%、初速底物消耗 ≤10%、批次 CV ≤25%、top-half 方向不反。

### 5.2 预算与周期

| 项目 | 金额（万元） |
|---|---:|
| 8 个构建体基因合成/克隆 | 0.8–1.6 |
| 底物/辅因子/耗材 | 0.3–0.6 |
| 表达/纯化耗材 | 0.8–1.5 |
| 酶标仪机时与通用耗材 | 0.5–1.0 |
| 小计 | 2.4–4.7 |
| 20% 预备费 | 0.5–0.9 |
| **合计** | **2.9–5.6（报 3–5 万）** |

周期：6–8 周（基因合成 2–3 周 + 表达纯化 3 周 + 测定/分析 2 周）。

### 5.3 为什么不先做 CYP52M1

膜蛋白、需要 CPR/NADPH/去垢剂，体外重建失败率高；一旦 assay 失败，无法区分“模型错”和“体系错”。CYP52M1 留到 panel 阶段。

---

## 6. 需要汇总的实验数据类型

这一节是给实验组的**数据交付规范**。目标不是“越多越好”，而是每一行都能追溯到构建体、底物、批次、原始文件，并能直接进入 `log10_kcat` / `log10_km` / `log10_kcat_per_km` 标签。

### 6.1 数据包总览

| 文件 | 作用 | 最低要求 |
|---|---|---|
| `constructs.csv` | 构建体清单 | 每个构建体一行；精确最终链 |
| `sequences.fasta` | 最终测定链序列 | 与 constructs 一一对应 |
| `protein_batches.csv` | 表达/纯化批次 | 每构建体 ≥3 批 |
| `assay_conditions.csv` | 测定条件 | 每 campaign 恒定 |
| `raw_rates.csv` | 原始初速 | 每记录 ≥8 个浓度点 |
| `kinetics_fit.csv` | 拟合参数 | Vmax/Km/kcat/kcat/Km + R² |
| `negatives_attempts.csv` | 阴性/失败/删失 | 逐条保留，不删除 |
| `campaigns.csv` | 活动元数据 | 每 campaign 一行 |
| `provenance.json` | 来源/许可/哈希 | 逐行可追溯 |
| `in_vivo.csv`（可选） | 发酵/滴度 | 每批次时间序列 |

### 6.2 构建体与序列数据

| 字段 | 说明 | 必填 |
|---|---|---|
| `construct_id` | 唯一 ID（基因_变体_标签） | 是 |
| `gene` / `uniprot` | 基因名与 UniProt | 是 |
| `parent_construct` | 亲本构建体 | 否 |
| `mutations` | HGVS 或位点列表 | 是（如有） |
| `tag` / `linker` / `cleavage_site` | 标签、接头、酶切位点 | 是（如使用） |
| `mature_termini` | 成熟端 N/C 边界 | 是（如适用） |
| `oligomeric_state` | 单体/二聚体/复合体 | 是 |
| `expression_host` / `plasmid` | 表达宿主与质粒 | 是 |
| `sequence_sha256` | FASTA 文件哈希 | 是 |

**硬规则**：必须是实际测活性的那条链，不是 UniProt 代表序列；标签、linker、切割 scar、突变、加工末端必须完整；没有精确序列的构建体直接淘汰。

### 6.3 蛋白生产与质控

| 字段 | 说明 | 接受标准 |
|---|---|---|
| `batch_id` | 独立表达/纯化批次 | 每构建体 ≥3 批 |
| `expression_condition` | 宿主、温度、诱导 OD、时长 | 记录完整 |
| `purification_method` | 亲和/离子交换/凝胶过滤 | 记录完整 |
| `tag_cleavage` | 是否切除、酶/条件 | 记录完整 |
| `buffer` | 储存缓冲液完整组成 | 记录完整 |
| `concentration_mg_ml` | 总蛋白浓度 | A280/BCA，注明方法 |
| `active_enzyme_nM` | 活性酶浓度 | 必须测，不能只用总蛋白 |
| `purity_percent` | SDS-PAGE/Coomassie 纯度 | ≥90% |
| `yield_mg_l` | 纯化产量 | 记录 |
| `storage` / `freeze_thaw` | 储存条件与冻融次数 | 记录 |

### 6.4 测定条件

| 字段 | 说明 |
|---|---|
| `campaign_id` | 同一文献/同一实验活动 |
| `substrate_cid` / `substrate_smiles` | PubChem CID 或异构 SMILES |
| `cofactor` / `cofactor_conc` | NAD⁺/NADP⁺/FAD/O₂ 等 |
| `buffer` / `pH` / `temperature` | 完整组成、pH、实测温度 |
| `ionic_strength` / `additives` | 盐、金属、去垢剂、DMSO |
| `enzyme_conc_nM` | 活性酶浓度 |
| `detection` / `wavelength` / `path_length` | 读出方式与光程 |
| `plate` / `instrument` | 板型、仪器 |
| `calibration` / `blanks` | 标准曲线、空白、零底物对照 |

### 6.5 原始初速与拟合

| 字段 | 说明 | 接受标准 |
|---|---|---|
| `substrate_conc_uM` | 非零浓度系列 | ≥8 个点 |
| `time_points` | 时间序列 | ≥4 个点在线性范围 |
| `initial_rate_uM_min` | 初速 | 底物消耗 ≤10% |
| `replicate` | 技术重复 | 每点 ≥2 孔 |
| `blank` | 无酶/零底物 | 每板 |
| `consumption_percent` | 初速窗口内消耗 | ≤10% |
| `linear_range` | 线性范围 | 记录 |
| `raw_file` | 原始仪器文件路径/哈希 | 必填 |
| `model` | Michaelis-Menten/Hill/其他 | 记录 |
| `Vmax` / `Km` / `kcat` / `kcat_per_km` | 拟合参数 + 单位 | 必填 |
| `R2` / `parameter_CI` | 拟合质量 | 必填 |
| `saturation_evidence` | 最高浓度 ≥5×Km | 必填 |

**硬规则**：`kcat = Vmax / [E]active`；不能从单点速率直接推 kcat；不能插值或填补缺失条件；不能把模型预测当标签。

注：初速窗口消耗的 CSV 字段名为 `substrate_consumption_percent`。

### 6.6 阴性、失败与删失

| 字段 | 说明 |
|---|---|
| `status` | inactive / not_detected / failed_expression / failed_purification / censored |
| `detection_limit` | 检测限（删失行必填） |
| `reason` | 失败原因、观察到的现象 |
| `evidence` | 原始文件、胶图、色谱 |
| `retained` | 必须为 true；不删除任何 attempted 行 |

### 6.7 活动元数据

| 字段 | 说明 |
|---|---|
| `campaign_id` | 同一文献/同一表/同一条件 |
| `lab` / `operator` | 实验室与操作者 |
| `date` | 测定日期 |
| `protocol_version` | 方案版本 |
| `deviations` | 偏离记录 |
| `instrument` / `environment` | 仪器与环境条件 |

### 6.8 体内/发酵数据（可选）

| 字段 | 说明 |
|---|---|
| `strain` / `plasmid` | 菌株与质粒 |
| `medium` / `scale` | 培养基与规模 |
| `time` / `OD600` / `glucose` | 时间序列 |
| `product_titer` / `byproducts` | 10-HDA 滴度与副产物 |
| `DCW` | 细胞干重 |
| `replicate` | 生物学重复 |

### 6.9 来源、许可与身份

| 字段 | 说明 |
|---|---|
| `doi` / `pmid` | 文献标识 |
| `source_type` | 实验/文献/公开数据库 |
| `license` | 数据许可与再分发边界 |
| `row_mapping` | 表/图/行号到记录的映射 |
| `sha256` | 原始文件哈希 |
| `acquisition_date` | 获取日期 |

### 6.10 验收门槛（汇总）

- 纯度 ≥90%（SDS-PAGE/Coomassie）。
- 初速窗口内底物消耗 ≤10%。
- ≥8 个非零底物浓度；最高浓度 ≥5×拟合 Km。
- ≥4 个时间点确认线性。
- 每点 ≥2 技术孔；每构建体 ≥3 批独立蛋白。
- 技术重复 CV 通常 ≤15%；批次间 kcat CV 通常 ≤25%。
- 每板有无酶空白、零底物对照、产物标准曲线、参考酶。
- 所有 attempted 行保留；阴性/删失不删除。
- 精确构建体序列 + 定义底物 + 逐行 provenance 缺一不可。

---

## 7. 数据治理与盲法

1. **先冻结再测**：构建体名单、底物、条件、模型 checkpoint、预测排序先冻结，写入 SHA256 清单。
2. **盲预测**：模型预测先存入 `blind-predictions.csv`，实验方看不到预测。
3. **独立保管人**：标签由非建模团队成员保管，只揭示一次。
4. **一次性评估**：panel 结束后只评估一次；不因结果不显著改主终点或反复扩样。
5. **失败也保留**：表达失败、纯化失败、未检出、失活全部进入 `negatives_attempts.csv`，不删除。

---

## 8. 时间线与需要导师决定的事

| 阶段 | 时间 | 交付 |
|---|---|---|
| L1 | 已完成 | 20 个分诊条目 + 本报告 |
| L2 pilot | 6–8 周 | 8 构建体 × 3 批；24 条测量；方向性结论 |
| L3 panel | 20–24 周 | 8+2 家族；108–128 条；盲法评估 |

**需要决定**：

1. 目标产物：10-HDA 还是 10-oxo/sebacate？
2. Pilot 家族：ADH/ALDH（推荐）、TES1（更 relevant，贵）、CYP52M1（最难）。
3. 批准 3–5 万元预实验，并指定 1 名实验人员。
4. 为 panel 指定独立数据保管人。

---

## 9. 证据路径

- 分诊表：`configs/10hda_candidate_shortlist.json`、`artifacts/10hda-small-model/l1_shortlist.csv`
- 决策简报：`docs/10HDA_DECISION_BRIEF_CN.md`
- 预测：`artifacts/10h2da-yeast-prediction/task1_10h2da_pathway-predictions.json`、`task2_10hda_terminal_oxidation-predictions.json`
- FBA：`artifacts/fusion-yeast-pilot/pilot_results.json`
- 文献：`artifacts/external/synbiofoodb/c10_screen/`、`docs/SYNBIOFOODB_INTAKE_20261031_CN.md`
- 对比：`docs/10H2DA_YEASTMETWIN_COMPARISON_20261004_CN.md`
- Panel：`docs/PANEL_PROTOCOL_20261020_CN.md`、`docs/PANEL_DATA_DICTIONARY_20261020_CN.md`、`docs/PANEL_G0_BLOCKERS_CN.md`

---

## 10. 边界声明

- 本报告是决策辅助，不是经验证的排序器；模型 sd≈1.3，A 档内部差异大多小于一个 sd。
- 没有 Km 头，不能算 kcat/Km；10-HDA 的亲和性维度缺失。
- FBA 是模拟值；酶量是维持锚点通量的最低需求，不是实测表达量。
- 文献证据（HFD1）在模型之上；这是“模型 + 机制 + 文献”的分诊，不是模型胜出。
- Pilot 只证明 assay 可行和方向不反；统计上的排序验证需要 panel。
