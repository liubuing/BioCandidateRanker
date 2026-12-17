# 公开数据深入研究计划：四条工作流

2026 年 12 月 16 日。状态：首批运行完成，四条工作流已集成复跑。

本计划把项目当前的四个科学阻塞点转成可复现的公开数据研究：外部基准、文献测量偏倚、家族移位校准与主动学习、10-HDA 机制与宿主 ecFBA。所有代码位于新增的 `src/biocandidate/public_research/`，产物位于 gitignored 的 `artifacts/public-research-20261216/`。

## 治理边界

- 不修改 v12 清单中的 38 个冻结文件。
- 不写 `configs/`，不调用 `finalize()`，不写正式准入账本。
- 不使用实验室基准锁定流记录做预测或训练。
- 不把 UniKP 测量行写入公开研究产物；UniKP 只用于内部重叠审计。
- BRENDA 编译数据按 CC BY 4.0 署名使用；原始论文图表与补充材料仍按各自许可处理。
- SABIO-RK 只作内部非商业研究补充，不公开再分发原始导出。
- 预测、FBA 通量、工艺滴度、相对活性和 fitness 不标成直接动力学测量。

## 运行

```powershell
python scripts\run_public_research.py next
python scripts\run_public_research.py next --offline
python scripts\run_public_research.py all
python scripts\run_public_research.py brenda
python scripts\run_public_research.py benchmark
python scripts\run_public_research.py literature
python scripts\run_public_research.py calibration
python scripts\run_public_research.py active-learning
python scripts\run_public_research.py hda
python scripts\run_public_research.py ecfba
```

默认输出根目录是 `artifacts/public-research-20261216/`。每次运行写 `manifest.json` 与 `SUMMARY_CN.md`，记录工作流状态、声明边界和产物 SHA256。

运行 ecFBA 需要项目已有的 `simulation` extra（`cobra>=0.30`）。本机已安装。不要用 `python -I` 跑完整 CLI：隔离模式会排除用户站点中的 cobra，使 ecFBA 误报 `missing_cobra`。BRENDA archive 只作为数据解析，不执行其中任何代码；正常项目解释器即可。

## 工作流 1：BRENDA 2026.1 审计与多轴无泄漏外部基准

### 数据

- BRENDA 2026.1 官方 JSON archive，优先复用本地已绑定 SHA256 的副本。
- CatPred-DB（CC BY 4.0）。
- UniProt、Rhea、PDB、AlphaFold 用于实体与结构上下文。
- SABIO-RK 仅作条件补充。

### 分析

1. 解析 `turnover_number`、`km_value`、`kcat_km_value`，保留文献、commentary、EC、序列/accession、底物、条件与原始单位。
2. 复现现有 89,524 条 turnover annotation 等计数，并明确“数据库条目 ≠ 独立测量”。
3. 跨 BRENDA/CatPred 去重，绑定同一原始实验的多个来源指针。
4. 构建 pair-cold、enzyme-cold、substrate/scaffold-cold、family-cold、enzyme×substrate double-cold、campaign-cold 划分。
5. 对 DOI、条件、taxon、endpoint 等其余轴做交叉泄漏审计。
6. 输出median/mean等简单基线，作为后续模型比较的底线。

### 产物

- `brenda/audit.json`
- `brenda/normalized.jsonl`
- `benchmark/protocol.json`
- `benchmark/splits.json`
- `benchmark/leakage_audit.json`
- `benchmark/metrics.json`

## 工作流 2：公开全文测量偏倚金标准

### 数据

- `source-review.json` 的 408 个注释处置。
- `public-primary-source-review-ledger.json`。
- final85 的 85 个测量级审核。
- 来源目录的 `candidate_records.csv`、`normalized-kinetics.jsonl`、homology audit 与原文 XML/SI。

### 分析

1. 建立 `public-fulltext-evidence-review/1` 双层契约：注释级 disposition 与测量级 review。
2. 文章许可、测量表许可、存储许可分开记录。
3. 保留 source locator、证据哈希、实际测定链、底物 CID/SMILES、条件、endpoint 与 reason codes。
4. 统计 Bradford 总蛋白分母、固定终点误当初速、Smax/Km 不足、共底物未饱和、实际链缺失、许可缺口、数据库与原文冲突。
5. 同一曲线的 kcat、Km、kcat/Km 只计一个 measurement；阴性、未检出、删失和拟合失败保留。

### 产物

- `literature/annotations.jsonl`
- `literature/measurements.jsonl`
- `literature/gold_seed.jsonl`
- `literature/bias_report.json`

## 工作流 3：家族移位校准与主动学习

### 数据

- CatPred-DB family-cold train/validation/test。
- 现有三个 family-cold 检查点与 `scripts/familycold_benchmark.py` 的预测函数。
- 冻结 `calibration.py` 的 Gaussian 与 split-conformal 校准器（只 import，不修改）。

### 分析

1. 生成一次 row-level mean/sd/label 缓存，绑定序列簇、底物 scaffold 与 split。
2. 校准只使用 calibration 分区；test 标签仅用于最终评估。
3. 比较 identity、scalar、affine variance、normalized split conformal 与分层 Mondrian 校准。
4. 报告 RMSE、MAE、PCC、coverage、NLL、interval score、interval width 与 family bootstrap CI。
5. 主动学习回顾模拟比较 random、greedy、uncertainty、diversity、expected improvement；候选特征与 mean/sd 不读标签，逐批揭示标签。
6. 若主动学习不优于随机，如实报告。

### 产物

- `calibration/predictions.jsonl`
- `calibration/results.json`
- `active_learning/plan.json`
- `active_learning/learning_curve.json`

## 工作流 4：10-HDA 机制与宿主 ecFBA

### 10-HDA

合并路线 A/B、末端氧化、domain roster、SynBioFooDB C10 筛查与各批证据审查，建立“路线—角色—反应—底物形态—酶—证据等级—开放门槛”矩阵。Rhea/UniProt/PDB 映射必须有来源；AlphaFold 只作预测结构线索，UniProt 代表序列不能代替实际测定链。

产物：`hda/candidate_matrix.json`、`hda/mechanism_map.md`。

### 宿主 ecFBA

- 契约：`HostCondition`、`EnzymeCapacity`、`ECFBAResult`。
- 容量上界：`min(native_upper_bound, kcat × E × 3600 × saturation)`。
- 共享酶：`sum(v_i / kcat_i) <= E × 3600`，避免同工酶/多反应重复使用酶池。
- 支持总蛋白预算与低/中/高情景。
- 测定条件与宿主条件不匹配时，只允许显式 `assumed_transfer`。
- 先复现 Yeast-MetaTwin 0.274011 锚点和路线 A/B、POX1 扫描；缺实测丰度/通量时输出 readiness/blocker，不声称体内定量。

产物：`host/readiness.json`、`host/scenarios.json`、`host/blocker.json`（如适用）。

## 首批实际结果

### BRENDA 与基准

- BRENDA 生成 **308,900** 条研究行：89,524 条 turnover、174,718 条 Km、44,658 条 kcat/Km；1,888 条重复注释分布在 1,242 个重复组。
- 所有行保留原始值/单位、文献、commentary、EC、accession、底物、pH/温度、JSON pointer、归档哈希与 CC BY 4.0 许可；全部标记为数据库注释，不声称独立测量。
- BRENDA archive 的蛋白记录没有内嵌序列，因此 `rows_with_sequence=0`；131,635 行保留 accession，后续可用 UniProt 做有来源的序列补全，但不能把 accession 冒充实测构建体。
- CatPred-DB：kcat 23,151 行；Km 41,174 行去重后 41,168 行。六个轴的声明轴交叉泄漏均为 0。
- family-cold test 的 global median 基线：kcat MAE 1.2493 / RMSE 1.6335；Km MAE 1.0545 / RMSE 1.3317。
- campaign-cold 使用明确代理键，不声称为文献 campaign 独立；double-cold 的连通分量使 split 较倾斜，已在工件中记录。

### 文献金标准

- 408 条注释处置、85 条测量审核；36 passed / 49 pending；注释升级为测量 0，新增准入 0。
- 实际测定链明确 44/85；初速字段有记录 48/85；活性酶分母门 84 pass / 1 remain；固定共底物 18 pass / 67 missing；共底物饱和 2 pass / 4 remain / 69 missing。
- 测量表许可 85 条 CC-BY-4.0；存储许可 85 条未知，未从文章许可推导。
- Route3 仍为 `planned_not_executed`，贡献测量 0。

### 校准与主动学习

- 预测缓存 3,983 行：calibration 570、AL 候选池 1,140、AL 评估 569、test 1,704；缓存中的 test 标签全部为 null。
- test 为 1,704 行 / 256 个序列簇；集成 RMSE 1.5129、MAE 1.1541、PCC 0.3952，family-bootstrap RMSE 95% CI [1.3716, 1.6823]。
- 1σ 覆盖率从 identity 的 0.739 提升到 scalar 的 0.832；scalar 95% 区间覆盖率 0.9677。RMSE 不变，校准只改善区间，不改变点预测。
- Mondrian 稀疏分层问题明显：序列簇 test 全部无对应校准簇，区间无界；scaffold 95% 分层有 43.8% 的 test 行无界。
- 主动学习最终 RMSE：random 1.3779、greedy 1.4525、uncertainty 1.3880、diversity 1.3661、expected improvement 1.4639。只有 diversity 优于随机，配对差值 -0.01175，95% CI [-0.01962, -0.00563]。

### 10-HDA 与宿主 ecFBA

- HDA 矩阵 164 行：18 条任务候选、146 条 SynBioFooDB 工程注释，其中 33 条精确 C10；合并 10 份证据审查。正式标签和准入动力学记录均为 0。
- Rhea/PDB/AlphaFold 无直接来源时保持 null；UniProt 序列明确标记为数据库/代表序列，不是实测链。
- 酵母模型哈希校验通过；锚点复现 0.2740112124，与 0.274011 匹配。
- 路线 A/B 开放 POX1 均为 0.2740112124；关闭 POX1 均为 0.2661937361。低酶量情景 A=0.0723386738、B=0.1338457084；中/高酶量回落至约 0.2740112052。
- readiness 明确 `ready_for_quantitative_in_vivo=false`：缺同条件实测 kcat、实测酶丰度、体内路线/消耗通量和总蛋白预算。

## 下一步决策层：序列解析、证据回收、面板与 NEXT_ACTIONS

2026-12-16 新增 `next` 研究层，把前四条工作流的结果转成可执行行动。

### 序列与构建体解析

- 317,512 条映射覆盖全部 308,900 条 BRENDA 输入行，计数守恒。
- 11,535 个唯一 accession 中，1,284 个取得 UniProt 参考序列；10,251 个仍未解析。
- 1,833 条缓存条目：1,284 resolved、534 deleted/Inactive、6 noncanonical、9 not-found。
- actual assayed construct 仍为 0；所有 UniProt 记录只标为 reference/representative。
- 联网批次在预算处停止，缓存可续跑；`--offline` 可完整复用。

### 针对性证据回收

- 457 张确定性 ticket：49 条 pending 测量 + 408 条注释。
- 测量优先级：P0=8、P1=33、P2=8。
- P0：6 条 CM-CDT 恢复为 3 条独立 `-M` 版本链；2 条 F3 冲突保持 pending。
- P1：15 条 RacX 重建为 2 条完整 N/C-His 标签链，实际全链 MMseqs2 重跑 0 hits；18 条 FERM-HCT 因 vector tag/junction 不唯一保持 unresolved。
- P2：8 条作者请求草稿，发送 0、回复 0。
- 63 条 proposed gate delta，自动应用 0；结论变更 0、准入变更 0、新测量 0。
- 证据盘点 166 个文件，实际解析 39 份 XML/PDF/DOCX/XLSX/ZIP。

### 实验面板

- Temporal 与 10-HDA 分开评估。
- 10-HDA 的 958 条候选全部被硬约束排除：actual chain 缺失、协议不合格、成本未知、材料未知；另排除 1 条正式基准候选。
- 面板状态如实为 `blocked`，没有伪造候选或“最优实验”。

### NEXT_ACTIONS

- 决策报告状态为 `partial`：417 条在线回收行动、8 条作者请求行动、0 条可执行湿实验行动。
- 湿实验线保持阻塞，直到 actual chain、精确底物、条件、材料和预算由 owner 确认。
- closed-loop 只生成请求骨架；真实结果仍必须走 `ExperimentResult` / `run_cycle`，先评分再更新。

## 验证

```powershell
python -m pytest tests/test_public_research_*.py -q
python -m ruff check .
python scripts\verify_software_release.py --manifest configs\software_implementation_release_v12.json
```

另外检查：38 个冻结文件 SHA256 不变、`configs/` 无 diff、输出中无 UniKP 测量行、无 locked-lane 记录、无 `finalize()` 调用。

2026-12-16 最终验证：公开研究测试 **104 passed**；下一步决策层聚焦测试 **58 passed**；全量 pytest **979 passed / 8 subtests passed**；路径清理后的酵母 ecFBA 集成测试 **1 passed**；v12 校验器 `valid=true`；38 个冻结文件 SHA256 全部一致；`configs/` 无 diff；新增研究包与测试 ruff 全通过。仓库级 `ruff check .` 另有 9 个与本工作无关的未使用 import 告警，位于当天 reaction-reliability 系列提交 `ca36d7e`–`f45e31b` 的 `reaction_reliability.py`、`reaction_reliability_model.py` 和基准脚本；本次未修改这些文件。

## 已知边界

- 公开数据库条目不等于独立实验；去重与条件匹配是主要难点。
- 家族冷校准改善不等于跨语料外部泛化。
- 主动学习回顾模拟不能替代前瞻性湿实验。
- 10-HDA 候选矩阵不是正式标签，也不能绕过 0.2 协议。
- ecFBA 在缺乏同条件实测 kcat、酶丰度和通量时只能输出模型情景。
