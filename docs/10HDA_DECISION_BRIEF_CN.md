# 10-HDA 候选酶分诊与验证建议（L1 决策简报）

日期：2026-11-12
对象：导师 / 10-HDA 项目负责人
性质：**决策辅助，不是经验证的排序器**。所有模型数字均为未校准的 `log10(kcat)` 先验，sd≈1.25–1.35；不能单独作为克隆或敲除依据。

---

## 0. 一句话

现有资产可以把 C10 候选从 134 个缩到 **20 个分诊条目（8 A / 8 B / 4 C）**，其中 **7 个基因优先安排**，并给出“先做哪个、为什么、怎么用 3–5 万元验证”的方案；但“模型能可靠排序”这件事尚未成立，需要一次 6–8 周的 pilot 和一次 20–24 周的 panel。

---

## 1. 先确认目标产物（否则角色会反）

本简报默认目标是 **10-HDA 积累**。在这个目标下：

- **生产侧**（过表达）：CYP52M1、TES1/PTE1、FAA2、CYP153A、AlkJ
- **消耗侧**（敲低/敲除）：POX1、FOX2、POT1、SFA1、ADH1/ADH2、HFD1、ALD2/3/6
- **对照**：CYP505（区域选择性对照）

如果目标其实是 **10-oxo 或 sebacate**，SFA1/ADH/ALDH 的角色要从“敲除”翻成“过表达”。这一步必须先确认，否则后面所有构建体都会做反。

---

## 2. 优先安排：7 个基因（A 档）

**表 1. 生产侧（过表达）。**

| 优先级 | 基因（UniProt） | 底物 | 预测 kcat (s⁻¹) | FBA (mg/gDW) | 动作与理由 |
|---:|---|---|---:|---:|---|
| A1 | TES1/PTE1（P41903） | 10-HO-dec-2-enoyl-CoA | 7.7 | **0.381** | 过表达；kcat 高、FBA 负担最低，两条路线共用 |
| A1 | TES1/PTE1（P41903） | dec-2-enoyl-CoA | 6.5 | 0.449 | 过表达；同上，共用硫酯酶步骤 |
| A2 | CYP52M1（B8QHP1） | dec-2-enoyl-CoA（路线 B） | 3.7 | 1.212 | 过表达；通路瓶颈，路线 B 酶量约为路线 A 的一半 |

**表 2. 消耗侧（敲低/敲除）。**

| 优先级 | 基因（UniProt） | 底物 | 预测 kcat (s⁻¹) | 动作与理由 |
|---:|---|---|---:|---|
| A3 | FOX2（Q02207） | 10-HO-dec-2-enoyl-CoA | **28.6** | 敲低/敲除；消耗侧最高，可绕过 POX1 |
| A4 | SFA1（P32771） | 10-HDA | 23.0 | 敲低/敲除；10-HDA 末端氧化证据最强，assay 最容易 |
| A5 | POT1（P27796） | 3-oxodecanoyl-CoA | 15.0 | 敲低/敲除；β-氧化链缩短，与 FOX2 协同 |
| A6 | POX1（P13711） | decanoyl-CoA | 9.4 | 敲除；标准靶点，单敲可能不够（FOX2 旁路） |
| A7 | HFD1（Q04458） | 10-oxodecanoate | 4.6 | 敲低/敲除；**文献优先于模型**：MetaTwin 排第 1，模型排最后 |

**B 档（8 条目）**：ADH1、ADH2、ALD2、FAA2（生产/消耗两条）、CYP52M1 路线 A、CYP153A、AlkJ。
**C 档**：ALD3、ALD6、CYP505（对照）、fadM（外排，非 kcat 排序）。

完整 20 行见 `artifacts/10hda-small-model/l1_shortlist.csv`；机器可读版见 `configs/10hda_candidate_shortlist.json`。

---

## 3. 三条关键判断

### 3.1 生产侧：TES1 是“低负担”首选，CYP52M1 是“瓶颈但难做”

- TES1 预测 kcat 6.5–7.7 s⁻¹，FBA 最低酶量 0.38–0.45 mg/gDW；在现实酶量下不构成瓶颈。
- CYP52M1 路线 B 预测 3.7 s⁻¹，FBA 1.21 mg/gDW；路线 A 只有 2.0 s⁻¹、2.24 mg/gDW。**路线 B 的酶量约为路线 A 的一半**，与 MetaTwin 的“路线 A/B 并行验证”一致。
- 但 CYP52M1 是膜结合 P450，需要 CPR/NADPH，体外重建难；**不适合做第一个 pilot**。

### 3.2 消耗侧：风险是定量的，不是定性的

- FOX2 28.6、SFA1 23.0、POT1 15.0、POX1 9.4 s⁻¹，全部高于生产侧 CYP52M1（2.0–3.7）和 TES1（6.5–7.7）。
- 这解释了为什么“只敲 POX1”可能不够：FOX2/POT1 可以绕过。
- 如果目标是 10-HDA 积累，**SFA1/ADH 的末端氧化是直接消耗**，且 assay 最容易（NAD(P)H 340 nm），是性价比最高的 pilot 入口。

### 3.3 HFD1：这是“模型必须让位于文献”的案例

- 模型给 HFD1 4.6 s⁻¹，是四个醛脱氢酶里最低；MetaTwin 凭长链脂肪醛的策展证据把它排第 1。
- 两者差距 0.68 log≈4.8 倍，但仍小于未校准 sd≈1.3，**排序本身不可判优**。（数值为 2026-11-28 C10 SMILES 修正后重跑值。）
- 本分诊表把 HFD1 放在 A7，理由是文献证据 + 通路逻辑，而不是模型分数。这也是 pilot 最值得优先复核的一个分歧点。

---

## 4. 建议的 L2 pilot：3–5 万元、6–8 周

### 4.1 推荐方案：SFA1/ADH/ALDH 消耗侧（最容易落地）

- **家族**：SFA1、ADH1、ADH2 + 5 个同源物 = 8 个构建体
- **底物**：10-HDA（商业可购）
- **读出**：NAD⁺/NADP⁺ 还原，340 nm 连续吸收
- **规模**：8 构建体 × 3 批独立蛋白 = 24 条测量（8 条合格记录）
- **预注册**：先冻结模型对 8 个构建体的排序，再测
- **成功标准**：纯度 ≥90%、初速底物消耗 ≤10%、批次 CV ≤25%、top-half 方向不反
- **产出**：一张“先敲哪个基因”的排序表 + 模型方向是否可信的初步证据

### 4.2 备选方案：TES1 生产侧（更 relevant，但更贵）

- 8 个 TES1 同源物；底物为酰基-CoA（贵、不稳定）；需要 HPLC 或 DTNB 耦合
- 预算 4–6 万元；适合在 ADH pilot 通过后做

### 4.3 为什么不建议第一个做 CYP52M1

膜蛋白、需要 CPR/NADPH/去垢剂，体外重建失败率高；一旦 assay 失败，无法区分“模型错”还是“体系错”。CYP52M1 留到 panel 阶段。

### 4.4 预算拆分（ADH pilot）

| 项目 | 金额（万元） |
|---|---:|
| 8 个构建体基因合成/克隆 | 0.8–1.6 |
| 10-HDA、NAD⁺/NADP⁺、缓冲/耗材 | 0.3–0.6 |
| 表达/纯化耗材 | 0.8–1.5 |
| 酶标仪机时与通用耗材 | 0.5–1.0 |
| 小计 | 2.4–4.7 |
| 20% 预备费 | 0.5–0.9 |
| **合计** | **2.9–5.6（报 3–5 万）** |

周期：6–8 周（基因合成 2–3 周 + 表达纯化 3 周 + 测定/分析 2 周）。

---

## 5. 需要导师决定的四件事

1. **确认目标产物**：10-HDA，还是 10-oxo/sebacate？（决定 ADH/ALDH 是敲除还是过表达）
2. **选 pilot 家族**：ADH/ALDH（推荐，快）、TES1（更 relevant，贵）、CYP52M1（最 relevant，难）。
3. **批 3–5 万元预实验**，并指定 1 名做表达/纯化/酶标的人。
4. **为后续 panel 指定独立数据保管人**（现在只需点头，不占工时）。

---

## 6. 边界（必须和导师说清楚）

- 本分诊表**不是经验证的排序器**；模型 sd≈1.3，A 档内部差异大多小于一个 sd。
- 没有 Km 头，不能算 kcat/Km；10-HDA 的亲和性维度缺失。
- FBA 是模拟值，酶量是“维持锚点通量”的最低需求，不是实测表达量。
- 文献证据（HFD1）在模型之上；这不是“模型赢了”，而是“模型 + 机制 + 文献”的分诊。
- pilot 只证明 assay 可行和方向不反；**统计上的排序验证需要 panel（108–128 条）**。

---

## 7. 下一步（两周）

| 周 | 动作 | 交付 |
|---|---|---|
| W1 | 确认目标产物与 pilot 家族；锁定 8 个构建体；询价 | 构建体清单 + 报价 |
| W1 | 冻结 pilot 预注册（模型排序 + 成功标准） | `pilot_preregistration.json` |
| W2 | 确认表达/纯化/读出；下单基因合成 | 实验方案 + 采购单 |
| W2 | 给 1–2 位合作者发信（用现成草稿） | 外协记录 |

---

## 8. 证据路径

- 预测：`artifacts/10h2da-yeast-prediction/task1_10h2da_pathway-predictions.json`、`task2_10hda_terminal_oxidation-predictions.json`
- FBA：`artifacts/fusion-yeast-pilot/pilot_results.json`
- 文献：`artifacts/external/synbiofoodb/c10_screen/c10_candidate_enzymes.csv`、`docs/SYNBIOFOODB_INTAKE_20261031_CN.md`
- 分诊表：`configs/10hda_candidate_shortlist.json`、`artifacts/10hda-small-model/l1_shortlist.csv`
- 对比与分歧：`docs/10H2DA_YEASTMETWIN_COMPARISON_20261004_CN.md`
- Panel 设计：`docs/PANEL_PROTOCOL_20261020_CN.md`、`docs/PANEL_G0_BLOCKERS_CN.md`
