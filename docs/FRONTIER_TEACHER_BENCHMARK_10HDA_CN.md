# 第一梯队动力学教师分歧基准：10-HDA 首轮结果

日期：2026-12-17。配套：`src/biocandidate/frontier_teachers.py`、
`scripts/run_frontier_teacher_benchmark.py`。

## 1. 本轮做了什么

在 18 个 10-HDA 候选酶—底物对上，首次并行运行三个可用的动力学来源：

- BioCandidateRanker 冻结先验；
- UniKP Mode B（3 个冻结种子）；
- CataPro Mode B（3 个冻结种子）。

CatPred Mode B 已注册，但候选没有匹配 PDB，状态为 `blocked_missing_candidate_pdb`；没有伪造结构，也没有强行推理。

所有模型输出统一为 `TeacherPrediction(candidate_id, teacher, seed, log10_kcat)`，教师注册表记录版本、许可、输入/输出契约、状态与 artifact 路径。

## 2. 资产与特征

| 教师 | 特征 | 权重 |
| --- | --- | --- |
| UniKP Mode B | UniKP SMILES Transformer 1024 + ProtT5 1024 | 本地 3 个 ExtraTrees 模型 |
| CataPro Mode B | ProtT5 1024 + MolT5 768 + MACCS 167 | 本地 3 个 kcat head |
| BCR prior | 自有序列/分子/上下文多模态 | 冻结 checkpoint |

ProtT5、MolT5、UniKP SMILES 特征均按输入哈希缓存，权重 SHA256 写入 manifest。

## 3. 教师一致性

| 教师对 | Spearman | Pearson | p 值 |
| --- | ---: | ---: | ---: |
| BCR ↔ UniKP | **0.765** | 0.751 | 0.00022 |
| BCR ↔ CataPro | **0.271** | 0.284 | 0.276 |
| CataPro ↔ UniKP | 0.519 | 0.437 | 0.027 |

解读：

- BCR 与 UniKP 排序高度一致，说明两者共享较多训练分布/表示偏好；
- CataPro 与另外两者明显不同，不能简单平均；
- 三方分歧不是随机噪声，而是具有家族特异性。

## 4. 最大分歧候选

| 候选 | BCR | UniKP | CataPro | 教师标准差 |
| --- | ---: | ---: | ---: | ---: |
| ALD3 / 10-oxodecanoate | 1.326 | 0.770 | -0.167 | **0.616** |
| ALD2 / 10-oxodecanoate | 1.342 | 0.699 | -0.029 | **0.560** |
| HFD1 / 10-oxodecanoate | 0.658 | 0.602 | -0.507 | **0.537** |
| ALD6 / 10-oxodecanoate | 1.231 | 0.960 | 0.158 | 0.456 |
| ADH1 / 10-HDA | 1.245 | 1.243 | 0.281 | 0.454 |
| TES1 / 10-HO-dec-2-enoyl-CoA | 0.884 | 0.562 | -0.145 | 0.430 |
| ADH2 / 10-HDA | 1.207 | 1.265 | 0.331 | 0.427 |
| TES1 / dec-2-enoyl-CoA | 0.814 | 0.548 | -0.093 | 0.381 |

### 关键模式

1. **ALDH 家族**：BCR 与 UniKP 明显高于 CataPro；
2. **TES1 家族**：同样呈 BCR/UniKP 高、CataPro 低；
3. **ADH 家族**：BCR 与 UniKP 接近，CataPro 系统性偏低；
4. **HFD1**：三方严重分歧，CataPro 预测最低。该候选正是 MetaTwin 证据排序与 BCR 分歧的核心，必须由 F1a 实测裁决。

这证明：**教师可靠性是家族/底物域相关的，不能用全局平均权重。**

## 5. 对下一步的直接意义

第一版可靠性门控不应问“哪个模型平均最好”，而应问：

- 当前家族/底物下，哪个教师历史残差最小；
- 教师之间是否一致；
- 当前输入是否落在某教师熟悉域；
- 实验账本里是否已有同类数据。

建议门控特征：

- 三方预测均值、标准差、极差；
- 家族 one-hot；
- 底物化学形态；
- 各教师与 BCR 的差值；
- 前序残差；
- OOD 指标。

## 6. 产物

- `artifacts/frontier-teachers/teacher_registry.json`；
- `teacher_predictions.csv`：18 × 7（含种子）预测；
- `teacher_disagreement.csv`：每候选三方均值、标准差、极差；
- `disagreement_summary.json`：一致性与 top 分歧；
- `manifest.json`：输入、权重、输出 SHA256；
- 特征缓存保留本地，不纳入 git。

## 7. 声明边界

- 18 个候选没有真实 kcat 标签，本轮不判断任何教师正确；
- 分歧只说明可靠性不确定，不是性能排名；
- CatPred 因缺 PDB 未运行；
- 本轮没有训练门控、没有融合预测、没有验证通路；
- 下一步是用前序残差拟合可靠性门控，并比较“简单平均 vs 门控融合”。
