# 脂肪酸衍生品生物制造设计基础设施：数据规格（草案）

版本：0.2（0.1：2026-10-24）
日期：2026-11-28
配套协议：`configs/10hda_small_model_data_protocol.json`
状态：**草案，未冻结**。门槛与字段冻结前不得开始正式标签采集，也不得生成任何对外声明。
文件名沿用 0.1 的 `10HDA_SMALL_MODEL_DATA_SPEC_CN.md`（十余处文档与脚本按路径引用），定位以本文标题与第 1 节为准。

**0.2 变更记录**：应 2026-11-28 定位决定，本模型从"10-HDA 专精小模型"升格定义为
"**脂肪酸衍生品生物制造的设计基础设施**"，10-HDA 为首证案例；化学空间从 C10 中心
扩为 C4–C18 脂肪酸衍生品（显式纳入二酸与 ω-羟基酸形态，服务癸二酸/壬二酸等产品线）；
锚点家族扩充（CYP153 细菌 ω-羟化酶、Y. lipolytica 同工酶、细菌末端氧化级联）；
provenance 增加多机构贡献字段（省级协作数据接口）。数据门槛（≥300 行等）不变。

## 1. 定位与模型定义

本基础设施是**面向脂肪酸衍生品生物制造的设计层**：在冻结的 BioCandidateRanker
先验（ESM-2 多模态 log10(kcat) 检查点）之上，训练一个小型重排序/校准头，使其在
**C4–C18 脂肪酸衍生品化学空间**（酸、醇、醛、CoA 硫酯、二酸、ω-羟基酸及氧化态相邻物）
内给出比通用先验更有区分度、区间更窄的候选酶排序，并把校准后的动力学区间经酶约束
FBA 传导为通量区间（融合试点已建立管线）。

**首证案例与产品线**：首个验证案例是王浆酸（10-HDA，(E)-10-hydroxydec-2-enoic acid）；
同一化学空间与锚点家族覆盖的产品线包括癸二酸/壬二酸等链长二酸、ω-羟基酸、中链脂肪
酸及其酯。该覆盖面是**范围声明，不是能力声明**——每个产品线的可用性以各自域内证据为准，
基础设施定位不扩大第 6 节的声明边界。

模型要修复通用先验在此空间已证实的三个短板
（`docs/10H2DA_YEASTMETWIN_COMPARISON_20261004_CN.md`）：

1. 底物特异性信号被 EC 上下文哈希稀释（HFD1 排序错误）；
2. 排序差距全部淹没在未校准 sd≈1.28–1.35 内；
3. 只看 kcat、不看表达与消耗侧，体内结论缺失。

本规格只覆盖数据需求。训练、评估与声明边界由配套协议承载。

## 2. 与现有项目工件的关系

| 工件 | 用途 |
|---|---|
| `artifacts/10h2da-yeast-prediction/`（15 候选酶 FASTA、10 底物 SMILES、预测 JSON） | 候选池起点与"专精化是否有增益"的直接对照基线 |
| `artifacts/fusion-yeast-pilot/`（kcat 约束 FBA 试点、设计矩阵增补件） | 校准区间→通量区间的传导管线；F1–F4 实验族即本规格的标签采集入口之一 |
| `artifacts/external/synbiofoodb/c10_screen/`（C10 筛查：134 个带 UniProt 的候选酶） | 锚点家族候选池扩充（CYP153A、AlkJ 级联、fadM/ydiI/ybgC/tesB 硫酯酶、fadB/fadA）与文献线索 |
| `configs/10hda_small_model_data_protocol.json` | 本规格的机器可读镜像与验收门槛 |
| strict v1 normalized-kinetics 适配器 | 标签摄入格式（`evidence: "direct"` + provenance JSON + 单位换算） |
| 校准框架（`fit-calibration`） | 小模型校准头的实现路径，仅用 validation 拟合 |
| MMseqs2 30%/80% 冻结参数 | 家族划分与防泄漏证据 |
| `artifacts/royal_jelly_acid/`、Yeast-MetaTwin 模型 | 仅体内产率扩展（F 节）时使用 |

### 2.1 先验身份：两个角色不能混

本规格的“专精先验”只有一个：

- **专精先验（specialty prior）**：`artifacts/full-homology-baseline/best.pt`（UniKP 语料训练的 ESM-2 多模态 `log10_kcat` checkpoint）。专精头、家族划分、先验排序基线都以它为准；训练前冻结其 SHA256。

另有一个**探索性条件活性面模型**，不是专精先验：

- **探索模型（exploratory surface model）**：`artifacts/catpred-baseline/conditional-seed42/best.pt`（CatPred-DB 语料、T/pH 条件化）。它只用于回答“温度/pH 是否值得进入契约 v2”，不参与 10-HDA 专精头的初始化、训练或验收；其 checkpoint 目前因 DataLoader 泄漏被撤回，重跑前不得生成任何表面。

两者语料、端点、划分、许可都不同，禁止把 CatPred-DB 条件模型的预测当作专精先验基线，也禁止把 `full-homology-baseline` 的预测混入条件活性面。`scripts/predict_conditional_surface.py` 的输出必须记录 `prior_role: exploratory_conditional_surface_not_specialty_prior` 与 checkpoint SHA256。2026-11-12 对齐重跑后，活性面已用 `conditional-seed42` 的干净 checkpoint（SHA256 `4860fcef...`）重新生成，共 360 行；它仍是探索性表面，不是专精模型输出。

## 3. 数据类型清单

### A. 模型输入数据（每一行训练/推理样本都需要）

- **A1 精确构建体序列**：FASTA，每条带 `final_chain_id`；配套突变列表（HGVS 或位点）、
  N/C 端标签、接头、酶切位点、成熟端边界（未知写 `unknown` 并说明）、寡聚态。
  必须是实际测过活性的那条链，不是 UniProt 代表序列；来源物种与表达宿主分开记录。
- **A2 底物结构**：异构 SMILES + PubChem CID（无 CID 给 InChI/结构），RDKit 解析校验。
  同一分子的酸/醇/醛/CoA 硫酯形态分别建档。聚合物与未定义混合物不合格。
- **A3 反应上下文**：EC number（到亚型）、反应方程、辅因子（NAD⁺/NADP⁺/O₂/CoA）、
  可逆性与生理方向、酶家族（按 C1 的锚点家族表）。
- **A4 测定条件**：pH、实测温度、缓冲完整组成（含浓度）、读出方式、酶浓度、
  底物饱和/偶联酶非限速证据。同一 campaign 内恒定。
- **A5（可选）宿主上下文**：FBA 通量与介质、蛋白丰度。仅 F 节扩展需要。

### B. 标签数据（核心瓶颈）

| 类型 | 换算目标 | 要求 |
|---|---|---|
| B1 kcat 直接测量 | `log10_kcat`（log10 s⁻¹） | 原始线性值 + 单位；`evidence: "direct"` |
| B2 Km 直接测量 | `log10_km`（log10 M） | 同上 |
| B3 kcat/Km 直接测量 | `log10_kcat_per_km`（log10 M⁻¹s⁻¹） | 同上 |
| B4 阴性行 | `inactive` | 测过但无活性；逐条保留证据 |
| B5 删失/未检出 | `censored` / `not_detected` | 检测限单独字段；禁止写 0 |
| B6 逐行 provenance JSON | — | DOI/PMID、表/图号、原始值与单位、条件、采集日期 |

禁止 UniKP/DLKcat/CataPro/CatPred 预测值进入任何标签字段。
B1–B3 目标合计 300–500 行；B4 无最低门槛但必须尽力采集并如实声明缺口。

### C. 结构性数据（决定模型"专精"而非"背题"）

- **C1 锚点家族 × 底物阶梯**：选 6–8 个有测定数据的酶家族做锚点。0.2 起锚点池按
  底盘与来源扩充：
  - ADH/ALDH 锚点涵盖酵母同工酶（SFA1/ADH1/ADH2、HFD1/ALD2–6）与细菌末端氧化级联
    （AlkJ 类，SynBioFooDB 筛查所得），来源物种按 A1 的"来源物种/表达宿主"分开记录；
  - CYP ω-羟化锚点设两个：真核 CYP52（CYP52M1）与细菌 CYP153（CYP153A，C7A8S0）；
  - 底盘范围显式含 *Yarrowia lipolytica* 同工酶（脂肪酸衍生品发酵的主力底盘之一）；
  - 硫酯酶、酰基-CoA 合成酶、β-氧化锚点同 0.1（TES1/FAA2/POX1-FOX2-POT1 类）。
  每个锚点家族配一条链长/不饱和度阶梯（C4→C18，覆盖 ≥3 个链长、≥2 种化学形态）；
  **0.2 起化学形态显式纳入二酸（dicarboxylic acid）与 ω-羟基酸**，二酸线重点覆盖
  C9–C18（壬二酸/癸二酸/十二二酸）。模型从相邻链长外推 C10 特异性，而不是记住
  10-HDA 行。
  锚点扩充后、冻结前，必须用 MMseqs2 冻结参数（30%/80%/mode 0）对扩充后的全部
  锚点序列**重跑家族划分**并归档结果；不得沿用 0.1 的簇归属。
- **C2 campaign 结构**：同一文献同一表、同 pH/温度/底物/读出的候选组；
  每组 ≥5 个构建体（跨文献同条件拼接可以，但拼接证据逐项记录）。
- **C3 家族归属与防泄漏**：每条序列的 MMseqs2 簇归属（30% identity / 80% coverage /
  coverage mode 0，冻结参数）；对小模型自身训练行与评估 campaign 的家族重叠为零；
  对 UniKP 开发集的重叠**允许且必须如实记录**（见第 6 节声明边界）。
- **C4 构建体↔测量精确映射**：来源 schema 列 → FASTA ID 逐行映射；
  缺失、歧义或多候选映射即失败关闭，该行不入库。

### D. 治理与来源数据

- **D1 逐源许可记录**：CC0 / CC-BY-4.0 优先；BRENDA 衍生行仅限本地训练，
  不得进入公开档案（沿用 `configs/data_license_inventory.json` 分类与口径）。
- **D2 采集 manifest**：每源 SHA256、字节数、DOI、采集时间、采集人，
  沿用 acquisition manifest 格式。0.2 起增加**多机构贡献字段**：
  `source_institution`（数据来源机构）、`measurement_lab`（实际测定实验室）、
  `sequence_provider`（序列提供方，可与测量方不同）。
  这是省级/多实验室协作的数据接口：任何贡献方的行进入同一 provenance 与
  验收链，不因来源机构不同而放宽或收紧门槛。
- **D3 排除/持有记录**：每条被拒行给 `reason_code`
  （license、saturation_missing、homology_hit、construct_unresolved、substrate_undefined、
  condition_missing）；零静默删除。
- **D4 冻结划分文件**：train/validation/test 按家族划分，label-independent，
  冻结后不得重切；validation 是唯一校准拟合集。

### E. 评估侧数据

- **E1 预注册先验身份**：冻结 BCR checkpoint 的 SHA256 写入协议文件；
  小模型所有对照都在同一先验上进行。
- **E2 campaign 级指标**：spearman、pairwise accuracy、top-10% enrichment，
  campaign 内计算后宏平均。
- **E3 双基线**：随机排序；同一先验未特化的原始排序
  （`task1/task2-*-predictions.json` 已提供）。
- **E4 校准集**：仅 validation；报告校准前后区间宽度与覆盖率。

### F. 扩展项（仅"体内产率排序"目标需要）

paxDb/文献蛋白丰度、菌株滴度弱标签、FBA 通量上下文。
未冻结；纳入前不得进入任何冻结文件。

## 4. 采集文件清单

| 文件 | 粒度 | 说明 |
|---|---|---|
| `hda_families.csv` | 家族 | 锚点家族表：`family_id`、代表 accession、EC、家族定义、对 UniKP 开发集命中数、状态（primary/backup/excluded） |
| `hda_constructs.csv` | 构建体 | 字段对齐 `panel_constructs.csv`：突变、标签、接头、成熟端、表达/纯化、寡聚态、`final_chain_id` |
| `hda_substrate_ladder.csv` | 底物 | `substrate_id`、化学名、PubChem CID、异构 SMILES、链长、不饱和度、化学形态（acid/alcohol/aldehyde/thioester/other） |
| `hda_records.csv` | 构建体 × 底物 × 条件 | 正式测量行：原始值+单位、三个 log10 端点、pH、温度、读出、`evidence`、`provenance_id` |
| `hda_negatives.csv` | 每次尝试 | 阴性/删失/未检出：检测限、`reason_code`、证据 |
| `hda_campaigns.csv` | campaign | `campaign_id`、来源、恒定条件清单、成员记录 ID、`source_institution`、`measurement_lab` |
| `hda_sequences.fasta` | 最终链 | 精确氨基酸序列 |
| `hda_provenance.json` | 数据集 | 逐源许可、SHA256、DOI、采集时间；每交付文件哈希 |
| `hda_split.json` | 记录 | 冻结的家族感知划分 |

通用约定沿用 `docs/PANEL_DATA_DICTIONARY_20261020_CN.md` 第 1 节
（ISO 8601、禁插补、禁字符串数值、ID 稳定唯一、交付件 SHA256、交付版无本地路径）。

## 5. 验收门槛（草案，冻结前可修订）

| 门槛 | 草案值 |
|---|---|
| 直接测量行（B1–B3 合计） | ≥300（目标 500） |
| 锚点家族 | ≥6（目标 8） |
| 每家族阶梯底物 | ≥4 个，跨 ≥3 链长、≥2 形态 |
| campaign 组 | ≥5 组，每组 ≥5 构建体 |
| 阴性行 | 无最低门槛；缺口必须如实声明 |
| 逐行要求 | `evidence: "direct"` + provenance + 精确构建体 + 可解析 SMILES，缺一即拒 |
| 训练↔评估家族重叠 | 0（MMseqs2 30/80 冻结参数） |
| 先验身份 | 训练开始前冻结于协议文件 |
| 盲测 | checkpoint 与选样先冻结；一次最终评估；偏差在揭盲前登记 |
| 校准 | 仅 validation 拟合；报告前后对比 |

## 6. 许可与声明边界

- 数据许可：CC0/CC-BY-4.0 优先；BRENDA 衍生行仅本地使用；
  任何公开交付沿用 `data_license_inventory.json` 的 release_paths 治理。
- **声明边界**：本模型可声明的只有"**域内特化增益**"——在同一冻结先验上，
  特化头相对通用先验在脂肪酸衍生品相关 campaign 内的排序/校准改善（首证案例为
  10-HDA，后续产品线各自单独取证）。
  它**不是**同源冷泛化声明（评估家族对 UniKP 开发集可有同源，这是设计前提并如实记录）；
  **不是**绝对活性预测能力声明（活性头未训练）；**不是**产率、发酵或工业放大声明；
  **不是**湿实验推荐。"设计基础设施"与产品线覆盖面是**研发组织定位与范围声明**，
  不构成任何性能或可用性声明。阴性数据缺口与未校准区间必须随任何结果一并报告。
- 本规格是草案：字段、门槛、文件清单均未冻结；冻结前采集的行只能作为演练数据，
  不得进入正式训练集。

## 7. 离线入库与检查

2026-11-28 增加了正式拟合前的离线检查。公开来源的直接实测可以按本规格审查。
现有领域矩阵只提供候选、结构描述和先验预测，SynBioFooDB 的制造记录可以用于找原文。
当前专精数据交付路径还没有通过检查的实测文件，预检会报告缺项。

```powershell
$env:PYTHONPATH = 'src'
python -m biocandidate.specialist_intake `
  --records artifacts/10hda-small-model/hda_records.jsonl `
  --checkpoint artifacts/full-homology-baseline/best.pt
```

JSONL 是现有交付表连接后供程序读取的版本。用仓库的 `normalized_kinetics` v1 标签格式，
同一次测量的直接端点放在同一行。每行附 `measurement_id`、`source_locator`、`family_id`、
`campaign_id`、`split`、`reaction` 和 `assay_conditions`，后者包含 `ph`、`temperature_c`、
`readout`、`buffer`。已知批次填 `batch_id`。训练和校准用的 `kcat` 行附 `prior_kcat`，
含 `mean`、`sd`、`checkpoint_sha256`，三者来自绑定的先验。由 `kcat` 和 `Km` 算出的比值
单列记录推导依据。未检出和删失保存在 `hda_negatives.csv`。

检查报告分开统计独立测量和各端点，拒绝重复来源行、混合测定条件的候选组，以及跨划分重复的
家族 ID、候选组、确切序列和已登记批次。家族归属仍需冻结前实际运行 MMseqs2 确定。
通过检查需审定并冻结协议，记录 `frozen_inputs.records_sha256` 和
`frozen_inputs.prior_checkpoint_sha256`。`fit_kcat` 用训练集拟合、验证集校准，测试数据仅做
入库检查。`Km` 和效率端点能入库计数，分别训练与验收。前瞻盲测仍按 E 节执行。

专精头可选用简单的长度和氨基酸组成特征及其与底物的交互，能在同底物同家族内对不同序列给出
不同修正。用 `evaluate_campaigns` 比较先验和专精头的组内排序；区间验证同时报覆盖率和宽度。
有相关性的同批测量需要另看独立实验组上的覆盖。当前合成测试仅验证程序行为。
