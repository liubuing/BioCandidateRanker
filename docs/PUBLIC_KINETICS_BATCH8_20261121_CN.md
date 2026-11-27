# 第八批公开原始测量审查

正式池增加菜豆 HHHT 的三个反应测量，现为 **249 条 / 46 个家族 / 81 种底物，还差 51 条**。原有合格记录全部保留，八条 CtNDT 暂挂继续排除，未运行预测。

原文 DOI `10.7717/peerj.19037`，首发 2025-02-20，CC-BY-4.0。保留 Table 4 的供体滴定估计：caffeoyl-CoA / D-glucaric acid，3.4±0.1 s⁻¹；feruloyl-CoA / D-glucaric acid，6.0±0.1 s⁻¹；caffeoyl-CoA / mucic acid，1.3±0.1 s⁻¹。每个供体/受体反应只保留一条，配对的受体滴定参数块仅用于核对饱和条件。

原文明确 NdeI/XhoI、pET28a 和 TAA 终止密码子，GenBank ON240067.1 保存完整合成 CDS。核对翻译得到 449 aa 天然链，加保留的 N 端 20 aa 标签后为 469 aa。没有通过质量数四舍五入修剪构建体；原文 52.6 kDa 只是近似值。完整构建体在固定 MMseqs 版本、0.3 identity、0.8 双侧覆盖条件下没有开发集命中。

三组反应的供体最高浓度 100 µM、固定受体 20 mM，分别达到两类底物报告 Km 的至少五倍。另三组固定受体未达到五倍，保留排除记录，没有改选配对参数块救回。原始 `s007.xlsx` 提供技术重复的初始斜率，独立确认浓度上限；其中两张供体表实际有十二个浓度点，而正文条件表写十一点，此差异已记录，不修改原文。蛋白浓度按原文 SDS-PAGE/BSA 比较方法保留，原文披露的 DnaK 共纯化没有通过猜测纯度系数修正。

Figure 1 明确画出反式羟基肉桂酰-CoA、meso-mucic acid 和 D-glucaric acid。名称检索得到的无双键构型 CoA 条目不作正式结构；另取明确反式 PubChem 条目并保留其证据。两个供体参数块不重复计数为六条记录。

本批六篇定向来源中，四篇取得并审查原文：一篇部分准入、一篇因 CC-BY-NC-ND 许可排除、两篇暂挂。光控体系含非天然 AzoF 残基和两亚基复合物，不能换成普通 Phe 或省略亚基来满足现有构建体格式。另两篇原文接口各在一次重试后仍 HTTP 500，官方网页回退遇到 CAPTCHA，未绕过、未计为已完成原文审查。累计台账 70 篇，其中 69 篇 XML、一篇仅网页；队列 364 组待审、67 组暂停或已处理。

正式收据为 `artifacts/external/public-database-pilot-20261118/batch8-hhht-admission-receipt.json`。全局审计在 `artifacts/external/temporal-global-family-audit-20261121-batch8-hhht/readiness-audit.json`，无来源阻断，唯一数量阻断为 249 < 300。当前日志与审计 SHA 分别为 `916a24f9fb79922d2fba160b50f2d298f1111493d40241e0984afd4dcb6615f5`、`6c4e1749d3926051447f3758a0d02c7d1fc1fdd2ae50fc7d911690becedbcbcb`。新增脚本的来源断言、标准化加载通过；相关 19 项准入/全局/工作清单测试及 Ruff 通过，v12 历史身份验证有效。
