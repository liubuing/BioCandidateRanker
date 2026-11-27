# 第四批公开动力学来源审查（持续推进）

当前本批完成入池 **13 条**，全池 **226 条 / 43 个全局家族 / 75 种底物**。
距离冻结门槛仍差 **74 条**；尚未完成，未运行模型预测或评估。

本批已入池来源：Riff-Diff 原始实验论文
[10.1038/s41586-025-09747-9](https://doi.org/10.1038/s41586-025-09747-9)，
首次发表 2025-12-03，原始测量表许可 CC-BY-4.0。

| 表 S4 行 | 底物 | 审查结果 |
|---|---|---|
| RAD2、RAD12、RAD26、RAD29、RAD34 | rac-methodol | 5 条入池 |
| RAD29 N178A、RAD32 Y99F | rac-methodol | 2 条入池；参考残基和原始引物翻译均核对 |
| RAD14、RAD15 | rac-methodol | 标签切除不完全，暂缓 |
| RAD29 Y120F | rac-methodol | 序列表第 120 位为 D，与突变名称冲突，暂缓 |
| RAD29 Y23F | rac-methodol | 引物表记录 Y23A，暂缓 |
| 其余有限拟合与生物学重复 | rac-methodol | 范围不足或重复；未新增计数 |
| MBH18、MBH48 | 两底物反应 | 全局拟合不能拆成两条；实测范围未达到对应 Km 的 5 倍，未入池 |

原始构建按表 S1 序列加 TEV 切除后的 `SG` 残基确定，并与表 S2 完整质量核对。
突变体只使用能与原始序列和引物一致对应的替换，不推测修正作者编号。
底物保持论文明确的外消旋定义，使用无指定立体构型的 PubChem CID 9816279，
没有把外消旋测量写成某一单独对映体的测量。

每个构建按原表顺序采用首次有限拟合。后续生物学重复不再形成独立记录，
也不利用重复测量选择更高 kcat 或更容易通过范围门槛的数值。
RAD17 首批未报告有限拟合，重复批次的有限拟合也因底物范围不足而未入池。

证据与复算入口：

- `scripts/curate_riff_public_kinetics.py`：51 个原始表行的处置和入池证据。
- `artifacts/external/temporal-absolute-kinetics/europepmc-PMC12727513/`：原始材料、候选 CSV、规范化记录、实际测量链及源审计。
- `artifacts/external/public-database-pilot-20261118/batch4-riff-admission-receipt.json`：7 条增量回执。
- `artifacts/external/temporal-global-family-audit-20261120-batch4-riff/readiness-audit.json`：Riff-Diff 批次的历史全池审计，220 条。
- `artifacts/external/temporal-global-family-audit-20261120-batch4-metabolic/readiness-audit.json`：当前全池聚类、家族上限及质量排除审计；唯一就绪阻断为 `226 < 300`。
- `configs/public_kinetics_admissions.json`：累积入池账本，保留既有记录与历史快照。

后续入池的另外三个来源：

| 来源 | 独立记录数 | 本次核对的关键证据 |
|---|---:|---|
| [NagS，2025](https://doi.org/10.1371/journal.pbio.3003514) | 4 | WT 两底物及 S54A、S91A；完整保留标签、基因终止位点、引物翻译、PDB 和参考序列；其余有限拟合范围不足 |
| [LguE，2025](https://doi.org/10.1128/jb.00115-24) | 1 | KDPG 原始连续偶联测量；明确偶联酶不过载；完整 pET-28a N 端及引物保留的天然终止密码子 |
| [D2HDH，2025](https://doi.org/10.1038/s42003-025-08587-7) | 1 | NADPH 条件下的碳底物拟合；83 min⁻¹ 只换算一次；308 aa 实验构建；固定和变化底物均通过范围核对 |

D2HDH 的另一 NADPH 参数块用于交叉核查，没有再加一条记录。
NADH 条件不满足范围门槛，没有入池。Lgu 来源的其他参数仍需补证，
尤其 LguH 末端引物与参考序列不一致，未推测修正。

累计 40 篇原始论文（38 篇原始 XML、2 篇官方网页读取）的结论汇总在
`artifacts/external/public-database-pilot-20261118/public-primary-source-review-ledger.json`；
与发现清单对账后，394 个来源组尚未完成原始来源审查，37 组已处理或暂停。
这些是来源组数，不是合格记录数，也不代表 394 组都能提供可入池数据。

`batch4-combined-admission-receipt.json` 合并本批 7+4+2 条回执，并核对累积账本和当前全局保留清单。
公开网页人工核对结果明确标成审查转录；没有将自动审批超时写成原始 API 下载成功。

下一批 15 篇公开论文的原始文件下载在自动审批环节连续超时，允许的一次重试也未启动。
这没有产生逐文件 HTTP 结果；对应文件未标成下载成功。只读下载此前已有用户授权，
没有要求用户重复授权，也没有绕过系统审批或网页验证码。
阻断和明确的下载清单保存在 `batch5-acquisition-blocker.json` 与
`batch5-targeted-primary-manifest.json`。官方网页读取另审了两篇来源：
DJ-1/HchA 的完整保留标签与逐条范围尚未解决；PchEHA 表 3 虽有 28 个拟合，
27 个不满足实际 80 mM 上限相对于 Km 的要求，余下一条还存在酶量、采样时间和
报告 kcat 不相容的问题。因此没有新增入池，未猜测单位更正。

数据池证据哈希管理保留两个历史不可读测试临时目录的扫描错误。
这与本批源文件的哈希完成情况分开报告，不声称全工作区完整盘点已经通过。

后续继续核查其他公开原始来源，只有完成许可、完整测量链、底物结构、
动力学语义、范围、同源性和全局上限审核后才更新上述正式数量。
