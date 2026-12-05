# v2 前瞻基准治理说明：四角色与八步冻结流程

- 文档性质：治理参考说明（非协议本体）。正式约束以冻结文件为准，本文逐条引用其哈希。
- 绑定协议：`configs/temporal_absolute_kinetics_protocol_v2.json`，sha256 `746643c20300651d8dbf2ef39263dba112154e4e291fa72c6b9f57ee2e9e6a51`，状态 `ADOPTED_AND_FROZEN_PENDING_PROSPECTIVE_COHORT`，冻结于 2026-12-02。
- 绑定队列注册：`artifacts/external/public-database-pilot-20261118/v2-cohort-registration-20261202.json`，cohort_id `temporal-absolute-kinetics-v2-prospective-cohort-001`。
- 上位 v1（仍冻结、未改动）：`configs/temporal_absolute_kinetics_protocol.json`，sha256 `a9ebdc022d77925ebdf32abd016e4ab09fae6a1ab4421dde7bb675107742e36f`。
- 开发集语料（泄漏门比对基准）：sha256 `13643b0b36374f8d3f64d8b014882cf1b3b58946eeaae2b9dcd59e8b2c2d6719`。
- 全程零预测：在最终选择冻结之前，禁止对任何候选/测试记录跑模型预测（`no_predictions`）。

---

## 一、为什么需要这套治理

v2 把基准从"凑够 300 条"改成"200 条 + 30 个可报家族 + top5 家族记录占比 ≤0.35"，并且**只承认前瞻队列**：v1 下失败的记录不原地放宽门重评，147 条仍是 curation pool，v2 必须用一批新队列独立重过全门、独立冻结 checkpoint 后**一次性**评测。

这套流程的唯一目的，是防止"看了测试集误差再回头调模型/换种子/扩删样本"这类事后作弊，让最终那个数字可信。它靠两件事保证：**先冻结、后评测**，以及**一个不参与建模的人持钥匙**。

---

## 二、四个角色

| 角色 | 职责 | 关键分权 |
|---|---|---|
| **负责人（owner）** | 授权与裁决：批准协议冻结、批准补数方案、裁决边界类别（如离散寡糖）、指定独立数据保管人、对最终落账负责 | 唯一有权授权改门/改协议的人；改门必须留授权回执 |
| **湿实验负责人（wet_lab_lead）** | 第3路自测（Ta-P7/Ta-V6 等）与原始材料：活性位点滴定、饱和滴定、初速窗、链控制、原始仪器导出 | 产出带完整溯源的实测记录；不碰模型 |
| **计算负责人（computation_lead）** | 同源审计（MMseqs 泄漏门）、准入落账、家族划分与 cap 裁定、冻结样本名单与模型 checkpoint、统计预注册 | 建模与冻结的人；**不得自己解锁测试标签** |
| **独立数据保管人（independent_data_custodian）** | 持冻结哈希与解锁权；核对"冻结先于评测"；解锁测试标签；监督单次评测；归档全链哈希 | **不参与建模**；由负责人指定第三方或项目内非建模成员担任 |

分权的核心：**建模的人（计算负责人）和持钥匙的人（保管人）必须分开**。计算负责人把样本名单和 checkpoint 冻成哈希后，自己不能再改；要跑评测，得由保管人核对哈希、确认冻结时间早于评测时间，才解锁测试标签。这样"偷偷调完模型再假装没调"在流程上做不到。

---

## 三、八步前瞻冻结流程

下表与决策点4（`protocol-v2-draft-20261201/V2-DECISION-POINTS-REFINED-CN.md`）及队列注册 `process.steps` 一致。

| 步骤 | 动作 | 主责 | 冻结物 / 回执 |
|---|---|---|---|
| **1** | 注册前瞻协议 v2：200 / 30 可报家族 / top5≤0.35 / holdout 0.30 拆分 / cap20 / SD_d 0.3 / δ 0.280 写死 | 负责人授权，计算负责人落 configs | v2 JSON + sha256（**已完成**：`746643c2…`） |
| **2** | 全队列对开发集 sha `13643b0b…` 重跑泄漏门（MMseqs 0.3/0.8/mode0，版本钉死 `5d152c6…`），temporal≥2023-01-01、license 门同步执行 | 计算负责人 | 泄漏审计回执（逐记录） |
| **3** | 均衡补数（按继承终审后修订，约 +53 起）逐条溯源、独立重过全 v2 门；`readiness passes=true` 才继续 | 湿实验负责人 + 计算负责人 | 准入日志 + readiness 回执 |
| **4** | 冻结最终样本名单（record 级哈希）、家族划分与 cap 裁定顺序（source_id 字典序，`cap_uses_labels=false`）、家族冷 holdout 拆分种子（0.30）——**全部在任何预测之前** | 计算负责人 | selection freeze manifest + sha |
| **5** | 冻结主模型 checkpoint（planned_comparators：`train_mean`/`morgan_mlp`/`late_concat`/`task_query`/`DLKcat`〔仅训练重叠不可得时〕）与统计方案；**此时才允许测 SD_d**（实测 <0.25 或 >0.35 按预注册规则处置，禁止看新测试集误差后回调） | 计算负责人 | checkpoint sha + 统计预注册 |
| **6** | 独立数据保管人核对步骤4/5哈希与时间戳（证明冻结先于评测）→ 解锁测试标签 → **单次**运行全部预注册对比（不分批看） | 独立数据保管人 | custody 回执 + 单次评测日志 |
| **7** | 无论阴阳性**一次性完整落账**（含失败/撤回/CI），禁止只报好看的那次 | 负责人 | final journal + sha |
| **8** | 全链哈希 + 时间戳归档，供外部复核"冻结先于评测" | 独立数据保管人 | 归档 manifest |

### 硬性禁止（违反即评测无效）

- 看到新测试集误差后：扩样 / 删样 / 换种子 / 换 checkpoint / 提前停止 / 重跑——**一律禁止**。
- 步骤3未过门（readiness 未 true）→ **无评测**。
- 步骤4/5之前任何模型预测 → **违规**。
- 不得把 v1 失败记录在同一池里放宽门重评冒充 v2 合格（`non_rescue`）。

### 正式协议 freeze_policy 六条（逐字）

1. `candidate_metadata_and_homology_may_be_audited_before_freeze: true`（冻结前可审元数据与同源）
2. `model_predictions_are_prohibited_before_final_selection_freeze: true`（最终选择冻结前禁预测）
3. `labels_may_not_drive_record_caps_or_family_selection: true`（标签不得驱动 cap 或家族选择）
4. `primary_model_checkpoint_and_metrics_must_be_frozen_before_evaluation: true`（主 checkpoint 与指标须先于评测冻结）
5. `one_final_evaluation_only: true`（只允许一次最终评测）
6. `failed_readiness_gate_means_no_model_evaluation: true`（readiness 未过即无评测）

---

## 四、独立数据保管人专题（重点）

### 4.1 这个角色到底干什么

一句话：**一个不参与建模的人，替你拿着"测试集答案"的钥匙，并证明你在看答案之前就把模型和样本名单冻死了。**

具体三件事：
1. **持冻结哈希**：步骤4的样本名单、步骤5的 checkpoint，冻成 SHA256 后由保管人持有。计算负责人此后改不了（改了哈希就对不上）。
2. **核验冻结先于评测**：步骤6里，保管人比对哈希与时间戳，确认"冻结时间 < 评测时间"，才解锁测试标签。
3. **监督单次盲态判分**：解锁后只跑一次全部预注册对比，不分批看、不挑好看的报。步骤8归档全链哈希供外部复核。

### 4.2 独立性硬约束

- **不参与建模**：保管人不能是训练/调模型的人，否则"自己冻自己解"失去意义。
- **由负责人指定**：可以是项目外第三方，也可以是项目内**不碰模型**的成员（如只做湿实验或只做数据录入的人）。
- **持钥匙但不看内容调模型**：保管人解锁的是"跑评测"的权限，不是拿测试标签去反馈给建模。

### 4.3 人选选项（按独立性从强到弱）

| 选项 | 独立性 | 适用 |
|---|---|---|
| 项目外第三方（合作者/同事/外部评审） | 最强 | 有可信任的非建模合作者时首选 |
| 项目内非建模成员（湿实验/数据录入人员） | 中 | 团队内有人不碰模型时可行 |
| **单人项目次优：负责人自 custody + 哈希时间戳链** | 受限 | 暂无第二人时的过渡方案 |

### 4.4 单人项目的次优方案与诚实边界

如果项目目前只有你一个人，没有第二人可指定，**次优做法**是：
- 由你自己承担 custody，但把步骤4/5的冻结哈希 + 时间戳写成**不可篡改的链**（append-only journal，每次冻结留 pre-write 字节快照，像本项目账本那样）。
- 评测脚本只读冻结哈希、单次运行、完整落账，用**程序约束**代替"第二人监督"。
- **必须在最终材料里诚实写明**：独立性受限（self-custody），冻结先于评测靠哈希时间戳链与单次评测脚本保证，而非独立第三方监督。不得宣称有独立保管人。

这不是理想方案，但比"假装独立"诚实。一旦有非建模合作者，应升级为真正的独立保管人。

### 4.5 什么时候才需要这个角色

**只在步骤4–6需要**，也就是队列凑到 200、要冻结样本名单和 checkpoint、准备跑最终评测的时候。当前队列起点上界 98、距 200 还缺 102，**保管人现在不阻塞任何工作**。你可以等到补数接近完成时再指定人选。

---

## 五、当前状态与下一步

- 步骤1 **已完成**：v2 冻结（`746643c2…`）+ 队列注册（cohort-001，起点上界 98，缺 102）。
- 步骤2–3 **待执行**：全队列泄漏门重跑 + 均衡补数。补数大头靠第3路自测（公开池 146 组广筛已 0 干净准入；最强候选 idx59 MUN-1 经 SI 恢复重开仍卡 Bradford 总蛋白分母固有 hold + 范围未印）。
- 第3路 bench 执行包已交付：`route3-execution-package-20261202/`（E-64 活性位点滴定 + Smax≥5×Km 梯度 + 初速窗 + 两臂链控制 + 5 pH 扩展；三档入库率倒推需 25/42/53 条）。材料清单全项待用户确认。
- 继承 85 条终审已正式落账：36 passed / 49 pending（journal `613cf083…`，账本 SHA 已变更为 `d5655fb9…`，未来批脚本须用新值）。
- **独立数据保管人：待负责人指定**（不阻塞当前；见第四节）。

###  claim boundary（逐字引用 v2）

> Until every readiness gate passes, collected records are a curation pool and not an external benchmark. No model may be selected or tuned from this pool.

在所有 readiness 门通过之前，收集到的记录只是 curation pool，不是外部基准；不得从这个池里选择或调任何模型。

---

## 六、引用文件清单

| 文件 | 用途 |
|---|---|
| `configs/temporal_absolute_kinetics_protocol_v2.json` | 正式冻结协议（freeze_policy / 门 / non_rescue） |
| `configs/temporal_absolute_kinetics_protocol.json` | 上位 v1（仍冻结） |
| `artifacts/external/public-database-pilot-20261118/v2-cohort-registration-20261202.json` | 队列注册 + process.steps + roles |
| `artifacts/external/public-database-pilot-20261118/protocol-v2-draft-20261201/V2-DECISION-POINTS-REFINED-CN.md` | 决策点4八步表格与角色定义原始出处 |
| `artifacts/external/public-database-pilot-20261118/route3-execution-package-20261202/` | 第3路 bench 执行包 |
| `configs/public_kinetics_quality_reviews_20261202_inherited_final85.json` | 继承 85 终审 journal |
| `configs/public_kinetics_admissions.json` | 准入账本（append-only，SHA `d5655fb9…`） |