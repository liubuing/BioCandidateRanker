# 10‑HDA 专精模型 300 条实测数据进度

2026 年 12 月 1 日。正式数据 **0/300 条**，通过验收的锚点家族和测定组均为 0。按草案 0.2 需要至少 **6 个锚点家族、5 个测定组**，每个入库组至少有 5 个不同构建体。每家族的底物阶梯至少有 4 个底物、3 个链长、2 种化学形态。审计尚未允许拟合，专精模型精度仍待独立实测。

## 公开来源已经核到哪里

| 来源 | 已查到的内容 | 当前入库阻塞 |
| --- | --- | --- |
| 本地 CatLog 快照 | 从 205,808 条目录筛出带原始论文标识的 226 个目录键，归为 45 个文献索引组。134 个键有 kcat，217 个有 Km，两列有重叠 | 可用索引字段未显示任何同底物、同条件、至少 5 条不同参考序列的文献组。目录用于定位原始表。[目录](https://catlog.structf.studio/browse) |
| Hugging Face CatPred‑DB | 本地有公开版 kcat 和 Km 表，含序列、反应或底物，以及部分 pH 和温度 | 下载表缺逐行原实验表定位和完整条件，无法按当前规则直接核实来源独立性及成组测定条件。[存档](https://huggingface.co/datasets/RosettaCommons/CatPred-DB/blob/main/README.md) |
| 2026‑11‑28 的 13 条候选 | 逐条重审。Atf1p 补回原有 3 条的 kcat 和完整测定链，补表另找到 7 个同范围拟合块 | Atf1p 的完整偶联条件和部分底物浓度范围待补，且构建体数不足。ptTES1 的实际链和测定条件有缺项或冲突。SMc03960 保留原候选，当前未重新确认出版社来源。[Atf1p 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC5484351/) · [ptTES1 原文](https://doi.org/10.1186/s13068-018-1309-3) · [SMc03960 原文](https://doi.org/10.1042/BCJ20253120) |
| TrLipE 与 TLL | TrLipE 的 6 个底物组有 19、19、19、19、19、16 个有数值的构建条件，共 111 个。TLL 原表另有 11 个构建条件 | 这两篇使用对硝基苯酚脂肪酸酯，当前锚点名单未列普通脂肪酶。每篇仅一类底物化学形态，实际表达链和部分测定证据仍缺。[TrLipE 原表](https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2023.1193955/full) · [TLL 原表](https://www.mdpi.com/1422-0067/23/16/8963) |
| 酵母 ScADH、CYP153 与酵母 FAA/POX | ScADH 有 6 个实测构建体。CYP153A 2021 年稳态动力学表有 4 个构建体。FAA1 的原文有针对油酸的浓度梯度。POX 系列文献覆盖 5 个同工酶 | ScADH 的固定 NAD 浓度分 3 档，每档仅 2 个构建体。CYP153A 的其余筛查结果缺同类动力学端点。FAA1 的油酸梯度只对单个构建体。POX 链长谱来自细胞提取物，不能按单酶绝对周转率入库。[ScADH 作者全文](https://www.researchgate.net/publication/14736618_Inversion_of_substrate_specificity_of_yeast_alcohol_dehydrogenase) · [CYP153A 原文](https://doi.org/10.1021/acscatal.0c05193) · [FAA1 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2223485/) · [POX 原文](https://journals.asm.org/doi/10.1128/jb.181.17.5140-5148.1999) |

同一曲线的 kcat、Km 和计算得到的效率按一条实测条件计。上述目录键、条件格和旧候选之间可能有重复。审计按独立来源和测定条件去重。公开来源的查找范围以本轮索引筛查与原文复核为限。

## 先把第一个可扩展测定组跑通

第一批试点按 **酵母 ADH 同一家族的 6 个构建体 × 4 个底物 = 24 个拟测条件**排。初始候选取已有实测先例的 ScADH WT、T48S、W57M、W93A、T48S/W93A、T48S/W57M/W93A，完整实际链及家族归属在建组时确认。正丁醇、正己醇和正辛醇有原表先例。己醛的逆向反应是待验证的第四组，用来探查第二种化学形态。四个候选结构已用项目的阶梯分类核对，覆盖三个链长、两种化学形态。 [ScADH 作者全文](https://www.researchgate.net/publication/14736618_Inversion_of_substrate_specificity_of_yeast_alcohol_dehydrogenase)

| 组 | 碳链 | 反应与读数 | 开跑前确认 |
| --- | --- | --- | --- |
| ADH‑C4‑OH | C4 正丁醇 | 醇氧化，测初速并用产物对照确认 | 同组 6 个构建体适用同一辅因子浓度及缓冲条件 |
| ADH‑C6‑OH | C6 正己醇 | 醇氧化，测初速并用产物对照确认 | 验证底物的实际浓度范围、初速区和固定组分饱和性 |
| ADH‑C8‑OH | C8 正辛醇 | 醇氧化，测初速并用产物对照确认 | 验证溶解性与空白，确保高浓度点可可靠定量 |
| ADH‑C6‑CHO | C6 己醛 | 醛还原，单独成组 | 用初速和产物证据验证整组反应，再进入正式梯度 |

每组以 **至少 5 个可验收构建体**为通过目标。先确认同一组内固定组分、读出和完整的酶量及构建信息，再做浓度梯度。原始信号、空白、重复、拟合和未检出结果按[自做实验方案](10HDA_SELF_RUN_EXPERIMENT_CN.docx)交付。按该方案每个正式条件 54 个反应测量位，24 个条件约需 **1,296 个反应测量位**，另计对照与复测。先用小试确认范围和读数，耗材按正式可运行的组分批安排。

## 扩批时按组结账

1. 按当前名单核实至少 6 个可区分锚点家族。每个家族先验证 4 个真实可测底物，满足 3 个链长和 2 种形态后再扩大。当前审计按游离酸和对应羧酸根合并计算阶梯覆盖，仍保留原始结构用于测定匹配。硫酯酶等窄底物家族的第二种形态需要先实证。
2. 8 个家族各排 6 个底物，每个底物先排 8 个构建体，合计 **48 个组、384 个条件**。备用的 96 个条件优先排在这 48 个组内，每组预留 2 个构建体。先补到 5 个过关构建体，再按家族和分区的缺口加测。若每组最终只有 5 条，总计 240 条，仍需追加 60 条。
3. 每次收到实测后重算 `300 − 正式独立行数`，同时检查家族、单组构建数、底物阶梯和训练／校准／盲测覆盖。单条有效但组未达标的候选继续保留。达到数量和结构条件后重新聚类，冻结协议、数据与先验身份，再做拟合和盲测。

公开来源仍优先核对锚点酶的整组原始数据。目前没有可下调实验缺口的已过审公开面板。后续用新增实测交付逐批减少缺口。 [审计快照与各来源文件哈希](../artifacts/10hda-small-model/specialist-progress-20261201.json)

## 第二轮公开增量与实验回填

| 锚点方向 | 第二轮证据 | 当前需要补什么 |
| --- | --- | --- |
| 酵母 ADH 和 ALDH | 新审 5 篇来源，登记 5 个完整官网正文可核的拟合条件和 27 个有原表索引的待审条件。Ganzhorn 1987 的 Table V 已核定 C4–C6 各只有 4 个构建体 | 原表索引候选需要完整构建、条件和数值核对。Hill 拟合的 K₀.₅ 保留其原义。Creaser 1990 的多构建线索仍缺可核原表和许可证据。[ADH/ALDH 审查](../artifacts/10hda-small-model/public-evidence-20261201/batch2-adh-aldh-review.json) · [Ganzhorn 原表核对](../artifacts/10hda-small-model/public-evidence-20261201/batch2-ganzhorn-table-v-check.json) |
| 植物 ACX4 和 CYP52M1 | ACX4 从原始研究核出 4 个带 kcat、Km 的脂酰‑CoA 条件和完整测定链。CYP52M1 另有 2 个 C18 Km 候选 | ACX4 只有 1 个构建体，测定温度、初速和氧的记录待核。CYP52M1 的原表速率按微粒体蛋白质量归一，保留原口径。[β 氧化及 CYP 审查](../artifacts/10hda-small-model/public-evidence-20261201/batch2-omega-beta-review.json) |
| Macs 脂酰‑CoA 合成酶 | 原论文 Table 3 和补充表 S2 核对到 5 个对 2‑甲基丁酸有数值的构建体，分别记录作者的表观周转率、CoA 的 Km 与碳底物的 Km | 原文没有给出每个构建体每次拟合的固定底物浓度和完整表达链。羟肟酸读数会响应目标产物和酰基腺苷酸，仍需证据分开两个贡献。[核证报告](../artifacts/10hda-small-model/public-evidence-20261201/batch2-acyl-coa-review.json) · [公开原文与补充材料](https://www.mdpi.com/2075-1729/13/8/1643) |

本地 STRENDA 快照的 134 个索引项按目标酶名和常见目标物种筛查，未出现相符项。第二轮各来源的候选保留供审查，正式缺口仍为 300 条。 [索引筛查](../artifacts/10hda-small-model/public-evidence-20261201/batch2-strenda-index-screen.json) · [第二轮审计与文件核对单](../artifacts/10hda-small-model/public-evidence-20261201/batch2-progress.json)

[首批 ADH 回填工作簿](../outputs/01a104ed-cc72-74a0-9492-faacfa1bf2c1/10HDA_ADH_pilot_record.xlsx)预排了 6 个构建体、4 个测定组和 24 个条件编号。按条件编号关联独立蛋白批次、原始仪器文件、曲线和拟合记录。填写实际测定链和同组固定条件后再做组内初审。组进度取自结果表的初审行，正式入库由项目审计确认。
