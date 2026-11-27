# Author Summary（PLOS Computational Biology 必投稿件）

> 要求：150–200 词，避免行话，面向非本领域读者。以下英文为投稿版本；中文为对照参考，不随稿件提交。
> 2026-11-12：按框架 A（评估研究）重写。

## English（投稿用，约 170 词）

Enzymes speed up the chemistry of life, and their turnover number, kcat, tells
engineers how fast a candidate enzyme works. Because measuring kcat is slow,
computer models now predict it and are used to choose which enzymes to test.
New models often claim to beat older ones, but those claims are usually made
on test enzymes that resemble the ones used for training.

We checked four published predictors. All of them had test enzymes that
overlapped their training data, sometimes almost completely. When we retrained
every method on the same fully separated data, they performed almost
identically. On an even stricter split with no shared sequence clusters,
accuracy dropped by about a third, and the more complex conditional model showed no
established generalization advantage. The models also failed to rank real
enzyme-engineering experiments. One positive finding survived: pretrained
protein representations help, even though the multimodal architecture is not
the reason. We release the audit tools and frozen protocols so that future
claims can be checked.

*Word count: 170.*

## 中文对照（内部参考）

酶加速生命体内的化学反应，转换数 kcat 告诉工程师一个候选酶工作得多快。由于测量 kcat 很慢，计算模型现在被用来预测它，并决定先测哪些酶。新模型常声称超过旧模型，但这些声称通常是在与训练数据相似的测试酶上做出的。

我们检查了四个已发表预测器。它们的测试酶都与训练数据重叠，有些几乎完全重叠。当我们在同一份完全分离的数据上重新训练所有方法时，它们的表现几乎相同。在更严格的、没有共享序列簇的划分上，精度下降约三分之一，而更复杂的条件化模型未显示出已确立的泛化优势。这些模型也无法排序真实的酶工程实验。唯一存活的正结果是：预训练蛋白质表征有帮助，尽管多模态架构并不是原因。我们发布审计工具和冻结协议，使未来的声称可以被检验。

## 写作依据（逐句对应稿件）

| 句子 | 出处 |
|---|---|
| 四个已发表预测器 | UniKP、DLKcat、CataPro、CatPred（表 2） |
| 测试数据重叠 | 表 1：100% 序列、68.5% 对、96.1% 簇 |
| 同划分重训几乎相同 | 表 2：1.3876–1.4093，所有区间跨零 |
| 严格划分下降三分之一 | 表 3：集成 1.1399 → 1.5129（+33%） |
| 条件化收益不确定 | 表 3 与消融：家族冷仅有单种子小幅收益 |
| 排序失败 | EnzEngDB 0.071、IMDH −0.166 |
| 预训练表征正结果 | 表 4：1.5025 → 1.4454 → 1.3916 |
