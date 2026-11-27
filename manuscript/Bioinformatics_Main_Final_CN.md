# 泄漏控制下的酶动力学预测器重基准

[作者匿名审稿]

## 摘要

**动机：** 酶转换数（kcat）的机器学习预测器正被用于候选酶优先级排序，而每个新框架报告的排行榜位置都比前一个更高。这些排名通常来自随机或部分留出划分，其中测试酶可能与训练酶共享序列同源性。一个已报告的优势有多少能在泄漏控制下存活，以及绝对 kcat 预测能否迁移到候选排序，尚未被系统测量。

**结果：** 我们审计了四个已发表预测器，并在冻结的 MMseqs2 30% 一致性同源冷划分上重新基准化。已发表的 UniKP/DLKcat 语料包含全部测试序列（1,646/1,646）；CataPro 已发表表与测试集共享 1,127/1,646 个精确序列-底物对（68.5%）；CatPred-DB 官方划分将 2,226/2,316 条测试行（96.1%）置于训练中同样出现的 20% 序列簇。将所有方法在同一冻结训练分区上重新训练后，测试 RMSE 聚集在 1.3876–1.4093（CataPro、CatPred、本模型、UniKP），所有 RMSE 差值的家族级配对 bootstrap 区间均包含零，DLKcat 则崩塌至 1.7138。在零簇重叠的家族冷划分上，三成员集成从 1.1399 退化到 1.5129（+0.373 RMSE，33%），条件化温度/pH 变体在冷划分上的单种子收益尚不足以证明稳定泛化。向 EnzEngDB 活动排序（Spearman 0.071）和 IMDH 突变景观（−0.166）的零样本迁移不优于随机。唯一可复现的正结果是表征层面的：使用冻结 ESM-2 时，随着底物和反应上下文的加入，RMSE 从 1.5025 降至 1.4454 再降至 1.3916；而从零训练的编码器没有融合增益（1.4699 vs. Morgan 指纹 MLP 的 1.4756）。

**结论：** kcat 预测中已报告的排行榜位置在泄漏控制下不可复现。公平评估使现代方法之间呈现平手，而绝对 kcat 精度不能确立候选排序效用。在 kcat 模型可用于酶优先级排序之前，需要前瞻性、端点匹配、家族冷的评估活动。

**数据与代码：** 全部代码、冻结评估协议、审计脚本和撤回台账已存入公开归档（DOI 于录用时填入）。log10(kcat) 开发语料库不再分发；提供从本地获取副本重建冻结划分的脚本。所评估的外部基准（EnzEngDB v1，CC BY 4.0；Lunzer IMDH 景观，CC0）按原许可署名再分发。

**补充信息：** 支持信息随投稿一并提交。

---

## 1 引言

酶动力学参数，特别是催化转换数 kcat，是代谢工程、酶发现和系统生物学的基础（Bar-Even et al., 2011; Kroll et al., 2023）。kcat 的测定缓慢且昂贵，因此计算预测器越来越多地被用于决定哪些酶变体值得测定（Schomburg et al., 2004）。一个新预测器通常通过在一个留出测试集上比前代更低的误差来证明其价值。

这种证明的强度取决于测试集本身。当测试蛋白与训练蛋白共享序列同源性时，模型可以通过回忆近重复序列而非学习动力学来取得成功。这个问题在机器学习中以泄漏（leakage）之名被充分记录（Kaufman et al., 2012; Kapoor and Narayanan, 2023），蛋白质基准也早已使用同源感知划分来避免它（Rost, 1999）。然而，kcat 预测论文很少报告其测试集与被比较方法的训练语料有多少重叠，而已报告的排名常被当作方法的稳定属性。

后果是实际的。如果排名是划分构建的产物，那么实验室在选择预测器进行候选优先级排序时，实际上是在根据噪声做选择。如果绝对 kcat 精度不意味着能够在工程活动内排序变体，那么即使一个准确的预测器也可能是当前决策的错误工具。

因此我们提出三个问题。第一，已发表的 kcat 证据有多少能在泄漏控制下存活？第二，在相同同源冷训练分区上重新训练现代预测器后，它们的误差是否会分开？第三，绝对 kcat 预测能否迁移到对酶工程重要的候选排序端点？

我们用冻结的重基准设计回答这些问题。我们审计四个已发表预测器与评估集之间的序列、对、簇和家族级重叠；在一个冻结训练分区上按已发表设置重新训练 UniKP、DLKcat、CataPro 和 CatPred；评估零簇重叠的家族冷划分；并测试向两个外部排序端点的零样本迁移。我们还用匹配对照分解模态贡献，因为从零训练的多模态模型可能仅通过与仅底物基线打平就显得有效。

本文贡献为：(1) 泄漏审计，显示已发表 kcat 评估集在序列、对和簇层面与其训练语料重叠；(2) 同划分重基准，其中现代预测器统计上不可区分，DLKcat 是崩塌的例外；(3) 泄漏缺口的家族冷量化，并明确单种子与模型配置比较的限制；(4) 绝对 kcat 预测不迁移到两个候选排序端点的证据；(5) 可复现的协议与撤回台账，使这些主张可被检验而非仅被断言。我们不主张新的最优方法；本文的主张是关于当前证据支持什么。

---

## 2 方法

### 2.1 架构

BioCandidateRanker 将蛋白质序列、底物分子图和反应上下文编码到共享空间，并用任务特定查询标记融合；完整架构见补充方法，此处仅作摘要，因为它不是本文的主要变量。蛋白质序列由从头训练的分块 Transformer 或冻结 ESM-2 骨干（esm2_t6_8M_UR50D；Lin et al., 2023）加块池化编码。底物由带 GRU 更新的稀疏消息传递网络编码（Gilmer et al., 2017; Cho et al., 2014）。生物体、EC 号、酶类型和反应字符串被哈希到 4,096 个桶（Weinberger et al., 2009）。交叉注意力融合层将模态标记与可学习任务查询结合，逐任务头在异方差高斯似然下输出均值和对数方差（Nix and Weigend, 1994; Kendall and Gal, 2017）。可选八维 FBA 上下文接口存在，但在本文所有实验中未激活。

### 2.2 数据与泄漏审计

开发语料库来源于 UniKP/DLKcat 关联数据集（Li et al., 2022; Yu et al., 2023）：17,010 原始行，移除非正值和多组分 SMILES 后接受 16,838 行，395 个重复酶-底物对在 log10 尺度上以中位数聚合。数据源仅提供语料库级来源；记录级引用不可用。底层测量主要来自 BRENDA（Schomburg et al., 2004）。

我们定义四个重叠层级。*序列重叠*计数其蛋白质序列出现在已发表训练语料中的测试行。*对重叠*计数其精确（序列、规范底物 SMILES）对出现在该语料中的测试行。*簇重叠*计数被分配到 20% 序列簇（该簇同时包含训练行）的 CatPred-DB 测试行。*家族重叠*计数与 UniKP 开发语料共享 MMseqs2 30% 一致性/80% 覆盖率家族的 CatPred-DB 序列。精确匹配在去空白、大写化和 RDKit 规范化后计算；不使用模糊匹配。

### 2.3 冻结同源冷划分

蛋白质序列使用 MMseqs2（Steinegger and Söding, 2017；版本 5d152c612b6ad2a56f657b7a02c127eceaea2a75）以 30% 最小一致性、80% 覆盖率和覆盖模式 0 聚类。冻结划分将 2,204 个簇分配到训练/验证/测试分区：中位数聚合后 13,157 / 1,640 / 1,646 行。无测试簇与训练簇共享超过阈值的同源性。划分清单通过 SHA256 绑定到源文件身份（Pineau et al., 2021）。

### 2.4 家族冷划分

为检验结论能否在更严格的零重叠分区上存活，我们使用 CatPred-DB 自带的序列簇标签（Boorla and Maranas, 2025）。完整 20% 簇按簇数 80/10/10 分配，种子 20261112，产生 19,168 / 2,279 / 1,704 行和 2,047 / 256 / 256 个簇，零簇重叠。该划分比 UniKP 语料使用的 30% 一致性阈值更严格，也是本文唯一支持泄漏控制 CatPred-DB 比较的划分。

### 2.5 训练方案

所有模型使用 AdamW（Loshchilov and Hutter, 2019），权重衰减 0.01，梯度裁剪范数 1.0，异方差高斯 NLL 支持掩码多任务。ESM-2 实验使用批大小 4、梯度累积 8 个微批（有效批 32）、余弦退火带 2 轮预热（Loshchilov and Hutter, 2017），验证损失早停耐心 4。从头基线使用批大小 32 训练 3 轮。三个种子（7, 42, 123）在执行前冻结的方案下运行（Pineau et al., 2021; Bouthillier et al., 2021）。CatPred-DB 家族冷运行使用种子 42，因为该划分按设计为单种子；不对其主张种子方差。

### 2.6 基线与 Mode B 重训

基线包括：训练集均值；氨基酸组成 MLP；Morgan 半径-2 2048 位指纹 MLP（Rogers and Hahn, 2010）；两种特征集的岭回归变体；具有相同编码器和预算的晚拼接多模态模型；以及在冻结训练分区上按已发表设置重新训练的四个已发表预测器。UniKP 使用冻结 SMILES-Transformer 与 ProtT5 特征加 ExtraTrees 回归器（Yu et al., 2023）。DLKcat 使用固定上游提交与已发表超参数（Li et al., 2022）。CataPro 使用官方预测头与默认优化器，基于缓存 ProtT5 和 MolT5 特征，以固定验证集早停替代官方十折方案（Wang et al., 2025）。CatPred 使用适配管线（非标准残基映射为零嵌入、内存映射特征缓存、逐成员种子修订）围绕冻结 650M 参数 ESM-2 特征和官方集成推理；它不是上游训练的逐位复现（Boorla and Maranas, 2025）。

模型差异采用家族级配对 bootstrap 评估：测试分区的 219 个 MMseqs 家族有放回重采样 5,000 次（种子 20260918），同一重采样施加于所有模型和种子，逐种子指标取均值，种子不作为独立样本。未做多重比较校正，区间仅反映家族重采样；不含重训、重划分或数据偏移不确定性。

### 2.7 外部评估

**EnzEngDB v1**（Long et al., 2026；Zenodo DOI 10.5281/zenodo.17310823，CC BY 4.0）：462,092 实验 CSV 行，245,945 严格接受跨 160 个活动。冻结同源冷选择移除与 UniKP 有 MMseqs2 命中的序列，保留 6,423 行跨 51 个活动。指标在每个活动内计算并宏平均。

**Lunzer IMDH 景观**（Lunzer et al., 2005；Dryad DOI 10.5061/dryad.7nd70，CC0）：512 个完整六位点基因型的*E. coli* 3-异丙基苹果酸脱氢酶，具有 NAD 和 NADP 的拟合 ln(Km) 与 ln(kcat/Km)。全部 512 个变体都有 UniKP 同源物（67–69% 一致性），因此这是突变敏感性测试，不是同源冷验证。

### 2.8 可重复性与撤回治理

每个数据源、划分、检查点和评估输出都由 SHA256 文件身份绑定；源哈希改变则训练失败，检查点的训练清单或划分身份不符则评估拒绝。软件实现以 38 文件发布清单冻结。辅助实验由检查点级撤回台账覆盖：一个条件化温度/pH 实验在内部 loader 隔离审计后被撤回，其数字不用于本文。撤回作为发布的一部分被记录，而非静默删除。

---

## 3 结果

### 3.1 已发表评估划分与其训练数据重叠

我们首先测量每个评估集有多少可以从已发表训练语料中恢复（图 1；表 1）。对于 UniKP 和 DLKcat，1,646 条测试序列全部出现在已发表训练语料中，107 条测试行（6.5%）共享精确序列-底物对。对于 CataPro，1,232 条测试行（74.8%）共享序列，1,127 条（68.5%）共享精确对。CatPred-DB 官方划分不是家族冷：2,316 条测试行中的 2,226 条（96.1%）属于同时包含训练行的 20% 序列簇，1,343 条序列为完全重复。跨语料层面，7,177 条唯一 CatPred-DB 序列中的 5,174 条（72.1%）与 UniKP 开发语料共享 30%/80% MMseqs2 家族，1,704 条家族冷测试行中的 1,306 条（76.6%）落在这样的共享家族中。

**表 1.** 评估集与已发表训练语料的重叠。

| 评估集 | 比较对象 | 序列级 | 精确对或簇级 |
|---|---|---:|---:|
| UniKP/DLKcat 语料，1,646 测试行 | 已发表训练语料 | 1,646（100%） | 107 对（6.5%） |
| CataPro，1,646 测试行 | 已发表 kcat 表 | 1,232（74.8%） | 1,127 对（68.5%） |
| CatPred-DB 官方，2,316 测试行 | 官方训练划分 | — | 2,226 行在共享 20% 簇中（96.1%） |
| CatPred-DB 家族冷，1,704 测试行 | UniKP 30%/80% 家族 | 5,174/7,177 唯一序列（72.1%） | 1,306 行在共享家族中（76.6%） |

这些不是边际重叠。在已发表划分上评估的模型可以通过识别训练序列而得分，基于此类划分的排行榜不是动力学学习能力的比较。簇级审计最具后果：即使是一个 2025 框架随附的划分，也将其 96% 的测试行置于训练中见过的簇。

### 3.2 同划分重训消除表观排名

为把方法质量与划分质量分开，我们在同一冻结训练分区上重新训练全部四个已发表预测器，并在同一 1,646 行测试集上各评估一次（表 2；图 2）。CataPro、CatPred、我们的 ESM-2 模型和 UniKP 聚集在 0.022 RMSE 之内：1.3876、1.3893、1.3916 和 1.4093。DLKcat 是例外，为 1.7138 且种子方差很大，这与其依赖无法在同源冷划分下存活的特征一致。

**表 2.** 同划分重基准，三种子，1,646 测试行。

| 模型 | RMSE | MAE | Pearson |
|---|---:|---:|---:|
| 训练集均值 | 1.5101 | 1.1795 | 0.0000 |
| Morgan 指纹 MLP | 1.4756 ± 0.0024 | 1.1469 ± 0.0022 | 0.2566 ± 0.0188 |
| 从头多模态 | 1.4699 ± 0.0064 | 1.1268 ± 0.0063 | 0.2471 ± 0.0282 |
| ESM-2 多模态（历史实现） | 1.3916 ± 0.0183 | 1.0708 ± 0.0117 | 0.3810 ± 0.0222 |
| ESM-2 多模态（当前代码） | 1.4173 ± 0.0357 | 1.0962 ± 0.0306 | 0.3677 ± 0.0177 |
| UniKP Mode B | 1.4093 ± 0.0094 | 1.0785 ± 0.0041 | 0.3777 ± 0.0222 |
| CatPred Mode B（适配版） | 1.3893 ± 0.0175 | 1.0744 ± 0.0144 | 0.3897 ± 0.0279 |
| CataPro Mode B | 1.3876 ± 0.0195 | 1.0650 ± 0.0105 | 0.4320 ± 0.0004 |
| DLKcat Mode B | 1.7138 ± 0.1415 | 1.3351 ± 0.1251 | 0.1463 ± 0.0764 |

RMSE 差值的家族级配对 bootstrap 区间全部包含零：对 CatPred 为 +0.0023 [−0.0555, +0.0634]，对 CataPro 为 +0.0080 [−0.0731, +0.0967]，对 UniKP 为 −0.0137 [−0.0717, +0.0511]（模型减比较对象）。既未确立优越性，也未确立等效性。当前代码重训比历史实现差 0.0257 RMSE；该差异被如实报告，而不是合并进单一的“本文”行，因为它反映实现变化，而非科学增益。

实际后果是，已发表排序（CataPro > CatPred > UniKP > DLKcat）不能作为方法属性被复现。可复现的是一个约 0.02 RMSE 范围内的方法簇，以及一个在同源性受控时失败的遗留方法。

### 3.3 家族冷评估抹去约三分之一的表观精度

UniKP 测试划分在 30% 一致性下是同源冷，但仍包含 219 个家族，且在模型开发过程中被观察过。为获得更严格的零簇重叠估计，我们在 CatPred-DB 20% 家族冷划分上重新训练三个成员，并与它们的官方划分对应结果比较（表 3；图 3）。

**表 3.** 官方划分与家族冷 RMSE（家族冷运行为种子 42）。

| 成员 | 官方划分（泄漏） | 家族冷（20% 簇） | 变化 |
|---|---:|---:|---:|
| 分块 Transformer | 1.2076 | 1.5282 | +0.3206 |
| ESM-2 t12，冻结 | 1.2743 | 1.5445 | +0.2702 |
| 条件化温度/pH | 1.2117 | 1.5589 | +0.3472 |
| 三成员集成 | 1.1399 | 1.5129 | +0.3730 |

每个成员损失 0.27–0.35 RMSE，集成损失最大：1.1399 → 1.5129（+0.373，33%）。在官方划分上，条件化变体的 seed 42 RMSE 为 1.2117，略高于 chunk 的 1.2076；其三种子均值另为 1.1984 ± 0.0177，不能混作单种子排名；在家族冷划分上它最弱（1.5589），其条件置零消融（1.5663）略差于条件化模型（1.5589），差值为 0.0074 RMSE。温度/pH 信号是真实的——在泄漏划分上移除它损失 0.02–0.04 RMSE——但家族冷划分上的 0.0074 RMSE 改善仅来自单种子，尚不足以证明稳定收益。两种划分的 ESM-2 冻结设置也不同，因此不能将全部集成落差只归因于划分泄漏。

家族冷集成仅比最佳成员好 0.015 RMSE（1.5129 vs. 1.5282），而官方划分为 0.068。因此集成不能挽救冷划分结果。这些是单种子估计；成员差异不被解释为排序。

### 3.4 预训练表征而非融合承载模态增益

上述重基准评估的是完整系统。为追问哪个组件承载信号，我们固定训练预算并改变蛋白质编码器和输入（表 4）。

**表 4.** 冻结 UniKP 同源冷划分上的模态分解（三种子）。

| 模型 | RMSE | Pearson |
|---|---:|---:|
| Morgan 指纹 MLP | 1.4756 ± 0.0024 | 0.2566 ± 0.0188 |
| 从头多模态 | 1.4699 ± 0.0064 | 0.2471 ± 0.0282 |
| ESM-2 仅蛋白质 | 1.5025 ± 0.0064 | 0.2174 ± 0.0410 |
| ESM-2 蛋白质 + 底物 | 1.4454 ± 0.0156 | 0.2791 ± 0.0294 |
| ESM-2 蛋白质 + 底物 + 上下文 | 1.3916 ± 0.0183 | 0.3810 ± 0.0222 |

使用从头编码器时，多模态模型与仅底物 Morgan 指纹 MLP 统计上不可区分（1.4699 vs. 1.4756）。在该数据规模下，蛋白质模态没有贡献可测量的互补信号。将编码器替换为冻结 ESM-2 后情况改变：仅蛋白质 1.5025，加入底物降至 1.4454，加入反应上下文降至 1.3916，三个种子方向一致。增益是表征层面的，不是架构层面的。这是审计后存活的唯一正面机制结果，也与预训练蛋白质表征携带动力学预测有用信号的报告一致（Rives et al., 2021; Hie et al., 2022）。

### 3.5 不确定性区间未校准

异方差训练相比固定方差目标降低点 RMSE 0.032 ± 0.005，但所得区间未校准。一 sigma 覆盖率为 0.66–0.70，对标称 0.68；二 sigma 覆盖率为 0.89–0.95，对标称 0.95。仅验证集标量校准（平均尺度 1.002 ± 0.051）未实质性改变测试 NLL 或覆盖率，分组交叉验证比较选择 identity 校准器而非 scalar 或 affine 替代。在家族冷划分上，集成的一 sigma 覆盖率为 0.471，远低于标称。因此区间应被读作相对置信度，而非决策级不确定性；保形方法需要独立的、前瞻的校准集。

### 3.6 绝对 kcat 不迁移到候选排序

外部测试追问 kcat 检查点能否在工程活动内排序变体（图 4）。在 51 个同源冷 EnzEngDB 活动上，零样本 kcat 代理达到宏平均 Spearman 0.071 和成对准确率 0.524，仅略高于随机（0 和 0.5）。用成对 logistic 损失训练的活动感知排序器达到 −0.026 ± 0.080 Spearman，没有训练模型超过随机十分位富集。在 512 基因型 IMDH 景观上，BioCandidateRanker 达到辅因子内 Spearman −0.166，DLKcat 为 −0.259；两者都差于随机，且该景观对进一步模型选择关闭。

这些失败不能用编码器质量解释：ESM-2 模型更高的内部 Pearson（0.38 vs. 0.25）没有改善外部排序。约束瓶颈是端点语义。EnzEngDB 适应度值混合了表达、稳定性和工艺条件活性；IMDH 排序取决于 Km 与 kcat/Km 的权衡。仅 kcat 预测器没有在活动所选择的量上训练，任何在 kcat 目标上的架构搜索都无法修复这种错配。

---

## 4 讨论

### 4.1 泄漏控制下什么存活

三件事存活。第一，预训练蛋白质表征在同源冷划分下改善 kcat 预测，且改善按模态排序：蛋白质、底物、上下文。第二，现代预测器在同一分区上重新训练后统计上不可区分；诚实的总结是平手，不是排名。第三，绝对 kcat 精度不是候选排序能力。第一是一个适度的正面机制结果；第二和第三是边界结果，约束领域应如何解读自己的排行榜。

不存活的是排行榜本身。DLKcat 的已发表位置在同源冷划分下崩塌，2022–2025 框架聚集在约 0.02 RMSE 内。已发表排序是在泄漏下计算的上界参照，不是方法的可复现属性。

### 4.2 排行榜为何消散

审计中可见三种机制。序列和簇泄漏让模型可以回忆近重复；CatPred-DB 官方划分是最清楚的案例，96% 测试行位于训练中见过的簇。不等的表征容量混淆方法比较：CatPred 使用 650M 参数 ESM-2 特征，而本文评估的模型使用 8M 参数编码器，因此 RMSE 差异不能归因于融合架构。评估功效有限：219 个家族下，0.02–0.07 RMSE 差异的配对 bootstrap 区间宽到足以包含零，因此“无显著差异”也不是等效。

家族冷实验显示，官方划分上的较低误差没有延续到未共享序列簇的测试组。然而，条件化变体并非官方划分 seed 42 的最佳成员；两种划分的 ESM-2 冻结设置也不同。因此，这些单种子对照不能单独证明泄漏更有利于复杂模型，或把全部集成落差归因于共享簇。

### 4.3 候选排序需要什么

外部结果表明，kcat 预测器不能通过改变损失或加排序头就被改造成排序工具。缺的是端点匹配监督：在同一构建体、底物和测定条件下测量的绝对 kcat、Km 和 kcat/Km，且家族数足以支持家族冷划分。还需要前瞻设计：候选名单和检查点在看到标签前冻结，预测盲存，活动只评估一次。当前公共池（209 条接受记录、28 个家族）低于其自身 300 条/30 家族就绪门槛，且从未被评分；为补齐缺口设计的湿实验 panel（8+2 家族、64 构建体、108–128 条）尚未获得资金或冻结。

校准是第二个要求。本文报告的区间在家族冷划分上过窄，在泄漏划分上标量重标后过宽；报告不确定性的排序工具需要独立于训练和模型选择的校准集。

### 4.4 局限与基准纪律

UniKP 语料缺乏记录级引用，因此重叠审计可以确立序列和对级身份，但不能确立每条测量的来源。CatPred-DB 家族冷划分在该语料内零簇重叠，但其 72% 序列与 UniKP 共享家族，因此不是跨语料独立验证。家族冷运行是单种子，集成比较是描述性的。650M 参数 CatPred 特征意味着本架构的容量前沿未被测试。外部基准在评估后关闭；我们不在其上重新选择模型。

我们也报告一次针对自己的流程失败。一个辅助条件化温度/pH 实验最初在 loader 隔离 bug 下评估，训练和评估都使用了测试划分。受影响数字被撤回，loader 被修复，反应上下文与 CLI 基线对齐，四个运行全部重跑。撤回台账是发布的一部分。我们提及它，是因为用于审计已发表划分的同一纪律必须适用于我们自己的管线；一篇关于泄漏的论文如果隐藏自己的泄漏，就不可信。

---

## 5 结论

在泄漏控制评估下，现代 kcat 预测器统计上不可区分，已发表排行榜不可复现。可复现的增益来自预训练蛋白质表征，而不是多模态融合。绝对 kcat 精度不迁移到候选排序，差距是端点错配而非编码器质量。补齐该差距需要端点匹配、家族冷、前瞻收集的数据，以及盲法、一次性的评估；在此之前，kcat 预测应作为先验使用，而不是排序决策。

---

## 图注

**图 1. 已发表 kcat 评估集与其训练语料重叠。** 左：各评估集与对应已发表训练语料之间的序列级和精确序列-底物对重叠。右：CatPred-DB 唯一序列与家族冷测试行中，与 UniKP 30%/80% MMseqs2 家族共享的比例。数值来自冻结的重叠审计。

**图 2. 同划分重基准消除表观排名。** 在同一冻结同源冷训练分区上重新训练的各模型测试 RMSE。所有 RMSE 差值的家族级配对 bootstrap 区间均包含零；DLKcat 在同源冷划分下崩塌。误差棒为可获得的种子标准差。

**图 3. 家族冷评估抹去约三分之一的表观精度。** CatPred-DB 各成员及其集成的官方划分与零簇重叠家族冷 RMSE 对比。这些是单种子对照，ESM-2 冻结设置跨划分不同，尚未确立稳定的成员排名。

**图 4. 绝对 kcat 预测不迁移到候选排序。** EnzEngDB 与 IMDH 突变景观上的零样本和活动感知排序。两个端点均处于或低于随机排序期望；IMDH 景观对进一步模型选择关闭。

## 参考文献

Angelopoulos,A.N. and Bates,S. (2023) Conformal prediction: a gentle introduction. *Found. Trends Mach. Learn.*, **16**, 494–591.

Baltrušaitis,T., Ahuja,C. and Morency,L.P. (2019) Multimodal machine learning: a survey and taxonomy. *IEEE Trans. Pattern Anal. Mach. Intell.*, **41**, 423–443.

Bar-Even,A., Noor,E., Savir,Y., Liebermeister,W., Davidi,D., Tawfik,D.S. and Milo,R. (2011) The moderately efficient enzyme is evolutionary and physicochemical trend shaping kinetic parameters. *Biochemistry*, **50**, 4402–4410.

Beltagy,I., Peters,M.E. and Cohan,A. (2020) Longformer: the long-document transformer. *arXiv*, arXiv:2004.05150.

Boorla,V.S. and Maranas,C.D. (2025) CatPred: a comprehensive framework for deep learning in vitro enzyme kinetic parameters. *Nat. Commun.* DOI: 10.1038/s41467-025-57215-9.

Bouthillier,X., Delaunay,P., Bronzi,M. et al. (2021) Accounting for variance in machine learning benchmarks. In *Proceedings of Machine Learning and Systems*, **3**.

Burges,C., Shaked,T., Renshaw,E., Lazier,A., Deeds,M., Hamilton,N. and Hullender,G. (2005) Learning to rank using gradient descent. In *Proceedings of the 22nd International Conference on Machine Learning*, pp. 89–96.

Cho,K., van Merriënboer,B., Gulcehre,C., Bahdanau,D., Bougares,F., Schwenk,H. and Bengio,Y. (2014) Learning phrase representations using RNN encoder-decoder for statistical machine translation. In *Proceedings of EMNLP*, pp. 1724–1734.

Elnaggar,A., Heinzinger,M., Dallago,C., Rehawi,G., Wang,Y., Jones,L. et al. (2022) ProtTrans: toward understanding the language of life through self-supervised learning. *IEEE Trans. Pattern Anal. Mach. Intell.*, **44**, 7112–7127.

Gasteiger,J., Groß,J. and Günnemann,S. (2020) Directional message passing for molecular graphs. In *International Conference on Learning Representations*.

Gilmer,J., Schoenholz,S.S., Riley,P.F., Vinyals,O. and Dahl,G.E. (2017) Neural message passing for quantum chemistry. In *Proceedings of the 34th International Conference on Machine Learning*, pp. 1263–1272.

Guo,C., Pleiss,G., Sun,Y. and Weinberger,K.Q. (2017) On calibration of modern neural networks. In *Proceedings of the 34th International Conference on Machine Learning*, pp. 1321–1330.

Hie,B.L., Yang,K.K. and Kim,P.S. (2022) Evolutionary velocity with protein language models predicts evolutionary dynamics of diverse proteins. *Cell Syst.*, **13**, 274–285.e9. DOI: 10.1016/j.cels.2022.03.001.

Hutson,M. (2018) Artificial intelligence faces a replication crisis. *Science*, **359**, 864–865.

Jumper,J., Evans,R., Pritzel,A., Green,T., Figurnov,M., Ronneberger,O. et al. (2021) Highly accurate protein structure prediction with AlphaFold. *Nature*, **596**, 583–589.

Kapoor,S. and Narayanan,A. (2023) Leakage and the reproducibility crisis in machine-learning-based science. *Patterns*, **4**, 100804.

Kaufman,S., Rosset,S., Perlich,C. and Stitelman,O. (2012) Leakage in data mining: formulation, detection, and avoidance. *ACM Trans. Knowl. Discov. Data*, **6**, 1–21.

Kendall,A. and Gal,Y. (2017) What uncertainties do we need in Bayesian deep learning for computer vision? In *Advances in Neural Information Processing Systems*, pp. 5574–5584.

Kroll,A., Ranjan,S., Engqvist,M.K.M. and Lercher,M.J. (2023) Turnover number predictions for kinetically uncharacterized enzymes using machine and deep learning. *Nat. Commun.*, **14**, 4138. DOI: 10.1038/s41467-023-39840-4.

Kuleshov,V., Fenner,N. and Ermon,S. (2018) Accurate uncertainties for deep learning using calibrated regression. In *Proceedings of the 35th International Conference on Machine Learning*, pp. 2796–2804.

Li,F., Yuan,L., Lu,H. et al. (2022) Deep learning-based kcat prediction enables improved enzyme-constrained model reconstruction. *Nat. Catal.*, **5**, 662–672. DOI: 10.1038/s41929-022-00798-z.

Lin,Z., Akin,H., Rao,R., Hie,B., Zhu,Z., Lu,W. et al. (2023) Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science*, **379**, 1123–1130.

Long,Y., Abbasinejad,F., Li,F.-Z. et al. (2026) Enzyme Engineering Database (EnzEngDB): a platform for sharing and interpreting sequence–function relationships across protein engineering campaigns. *Nucleic Acids Res.*, **54**, D564–D571. DOI: 10.1093/nar/gkaf1142. Dataset: DOI 10.5281/zenodo.17310823.

Loshchilov,I. and Hutter,F. (2017) SGDR: stochastic gradient descent with warm restarts. In *International Conference on Learning Representations*.

Loshchilov,I. and Hutter,F. (2019) Decoupled weight decay regularization. In *International Conference on Learning Representations*.

Lunzer,M., Miller,G.J., Felsheim,R. and Dean,A.M. (2005) The evolutionary biochemistry of an adaptive landscape. *Science*, **310**, 1779–1783.

Madani,A., Krause,B., Greene,E.R., Subramanian,S., Mohr,B.P., Holton,J.M. et al. (2023) Large language models generate functional protein sequences across diverse families. *Nat. Biotechnol.*, **41**, 1099–1106.

Nix,D.A. and Weigend,A.S. (1994) Estimating the mean and variance of the target probability distribution. In *Proceedings of the IEEE International Conference on Neural Networks*, pp. 55–60.

Orth,J.D., Thiele,I. and Palsson,B.O. (2010) What is flux balance analysis? *Nat. Biotechnol.*, **28**, 245–248.

Pineau,J., Vincent-Lamarre,P., Sinha,K., Larivière,V., Beygelzimer,A., d'Alché-Buc,F. et al. (2021) Improving reproducibility in machine learning research. *J. Mach. Learn. Res.*, **22**, 1–20.

Rives,A., Meier,J., Sercu,T., Goyal,S., Lin,Z., Liu,J. et al. (2021) Biological structure and function emerge from scaling unsupervised learning to 250 million protein sequences. *Proc. Natl Acad. Sci.*, **118**, e2016239118.

Rogers,D. and Hahn,M. (2010) Extended-connectivity fingerprints. *J. Chem. Inf. Model.*, **50**, 742–754.

Rost,B. (1999) Twilight zone of protein sequence alignments. *Protein Eng.*, **12**, 85–94.

Schomburg,I., Chang,A., Ebeling,C., Gremse,M., Heldt,C., Huhn,G. and Schomburg,D. (2004) BRENDA, the enzyme database: updates and major new developments. *Nucleic Acids Res.*, **32**, D431–D433.

Schütt,K.T., Unke,O.T. and Gastegger,M. (2018) Equivariant message passing for the prediction of tensorial properties and molecular spectra. In *Proceedings of the 38th International Conference on Machine Learning*, pp. 9377–9388.

Starr,T.N. and Thornton,J.W. (2016) Epistasis in protein evolution. *Protein Sci.*, **25**, 1204–1218.

Steinegger,M. and Söding,J. (2017) MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nat. Biotechnol.*, **35**, 1026–1028.

Vaswani,A., Shazeer,N., Parmar,N., Uszkoreit,J., Jones,L., Gomez,A.N. et al. (2017) Attention is all you need. In *Advances in Neural Information Processing Systems*, pp. 5998–6008.

Vovk,V., Gammerman,A. and Shafer,G. (2005) *Algorithmic Learning in a Random World*. Springer.

Wang,Z., Xie,D. et al. (2025) Robust enzyme discovery and engineering with deep learning using CataPro. *Nat. Commun.*, **16**. DOI: 10.1038/s41467-025-58038-4.

Weinberger,K., Dasgupta,A., Langford,J., Smola,A. and Attenberg,J. (2009) Feature hashing for large scale multitask learning. In *Proceedings of the 26th International Conference on Machine Learning*, pp. 1113–1120.

Wu,Z., Ramsundar,B., Feinberg,E.N., Gomes,J., Geniesse,C., Pappu,A.S. et al. (2018) MoleculeNet: a benchmark for molecular machine learning. *Chem. Sci.*, **9**, 513–530.

Yang,K.K., Wu,Z. and Arnold,F.H. (2019) Machine-learning-guided directed evolution for protein engineering. *Nat. Methods*, **16**, 687–694.

Yu,H. et al. (2023) UniKP: a unified framework for the prediction of enzyme kinetic parameters. *Nat. Commun.*, **14**, 8505. DOI: 10.1038/s41467-023-44113-1.
