# SynBioFooDB 接入报告：10-HDA 覆盖核查与 C10 酶候选筛选（2026-10-31）

来源：[SynBioFooDB](https://synbiofoodb.biodesign.ac.cn)（TIB CAS Biodesign 中心，[NAR 2026 论文](https://academic.oup.com/nar/advance-article/doi/10.1093/nar/gkag1073/9002505)，论文 CC BY 4.0，数据库免注册、CSV/ZIP 批量下载）。性质：外部数据源接入与筛查，无标签入库，无冻结门槛变更。

## 1. 结论（对上一轮评估的落地验证）

1. **质变假设被数据否定**：精确目标 10H2DA（库内 id 73349，PubChem CID 5312738，与本项目沿用同一 CID）与 10-羟基癸酸（id 72994，CID 74300）在化合物层均有条目（FoodAtlas 来源），但 `has_bio_manufacturing=0`、`computed-candidate-routes` 与 `computed-alternatives` 返回空、genes 端点为空——**库内没有任何针对这两个目标的制造记录或途径酶**。它对模型侧的提升与预判一致：不是质变。
2. **定向增量被证实**：C8–C12 脂肪酸化学空间的相邻化合物（十二二酸、十二羟酸、癸酸、辛酸、壬二酸、3-羟癸酸等）有 453 条制造记录，筛出 **134 个带 UniProt 的酶候选（146 行，113 行来自食物底盘）**、36 篇文献。这些直接喂给 10-HDA 专精模型规格的锚点家族候选池，并生成 4 条 TDR 请求（已追加至 `docs/TARGETED_DATA_REQUESTS.md`）。

## 2. 接入与身份

| 数据集 | 大小 | SHA256（前 16 位） |
| --- | --- | --- |
| `compounds.csv` | 21,299,028 B | `78600dc533af7e78` |
| `biomanufacturing.csv` | 53,207,799 B | `6e4539f56ed5af3e` |
| `pathways.zip` | 78,804,535 B | `53ff2eb3a4360fa2` |

存放：`artifacts/external/synbiofoodb/datasets/`（gitignored 数据树，模式同 iML1515/iJO1366 资产）；解析前强制 SHA256 校验（fail-closed）。站点版本 `20260924-ketcher-portal`，接入日期 2026-10-31，站点当时统计：74,237 化合物、2,002 条文献途径（970 化合物）、20,011 条 performance 记录、48,215 条基因改造记录、5,592 篇文献、314 个微生物宿主。`pathways.zip` 解压 73,223/73,226 成功（3 个失败为超长 SMILES 文件名的多酚/ATP 预测途径，与 C10 无关）。API 探明的端点与下载 URL 记录在 `artifacts/external/synbiofoodb/intake/`。

## 3. 筛查方法与结果

脚本：`scripts/curate_synbiofoodb_c10_20261031.py`（RDKit 结构筛查：C8–C12、仅含 C/H/O、含羧酸 + 羟基/醛/酮/第二羧酸；锚定 CID 5312738/74300 必含）。输出在 `artifacts/external/synbiofoodb/c10_screen/`。

- 命中化合物 170 个（含辛酸 166 条记录、十二二酸 31、癸酸 28、壬二酸 26、12-羟十二酸 18、3-羟癸酸 14 等；Chorismate 等非脂肪酸 C10 环系也被宽松筛入，下游按家族过滤，无碍）。
- 453 条制造记录：gene_modification 314 / performance 72 / production 67；宿主分布 E. coli 257、**S. cerevisiae 51、C. tropicalis 13**（经典 ω-羟化底盘）、C. glutamicum 26 等。
- **家族相关的关键新候选**（对照 15 酶既有 roster 全部为新增）：

| 家族（专精模型锚点） | 候选 | 来源化合物 |
| --- | --- | --- |
| CYP ω-羟化 | **CYP153A（C7A8S0，Marinobacter aquaeolei）**——CYP52M1 之外已知中长链 ω-羟化活性的最近替代 | 十二二酸 |
| ADH/ALDH（末端氧化） | AlkJ（Q9WWW2）、CamA/CamB（P16640/P00259）、AlkL（Q9L4M5）、mll1207（Q98L27）、AHR（P27250） | 12-羟十二酸等 |
| 硫酯酶（产物释放） | fadM（P77712）、ydiI（P77781）、ybgC（P0A8Z3）、tesB（P0AGG2） | 癸酸/辛酸 |
| β-氧化（消耗侧） | fadB/fadA（Q1I7D4/Q1I7D5） | 3-羟十二酸 |
| 既有 roster 独立佐证 | **PTE1（P41903）**在 3-羟十二酸输出中被再次独立记录 | 3-羟十二酸 |

## 4. 下游去向

1. **TDR**：4 条请求已追加至 `docs/TARGETED_DATA_REQUESTS.md`（CYP153A 锚点、末端氧化级联、硫酯酶链长面板、fadB/fadA 消耗侧），全部按共享交付契约要求行级测量与精确构建体；源文献为工艺类论文，**未必含酶动力学数据**，请求时先问有无逐行酶测定，无则按策略记录跳过。
2. **专精模型 roster**：上述候选并入 `docs/10HDA_SMALL_MODEL_DATA_SPEC_CN.md` 的锚点家族候选池（A1 需精确构建体序列，采集时按 spec 验收）。
3. 不入库任何标签：库内定量字段全部为滴度/得率/速率（工艺层），与 kcat/Km 无关。

## 5. 声明边界

- SynBioFooDB 记录为发酵工程注释，非酶学测量；本接入不产生任何模型输入或验证结论。
- 外部站点全程只读；未注册、无 API key；许可与版本已记录于 `c10_screen/summary.json` 的 intake 块。
- 筛查脚本属策展工具，不修改任何冻结工件；`fba_context.py` 等冻结面未触碰。
