# 第十一批公开原文审查

当前质量口径为 **251 条、48 个全局家族、82 种底物，还差 49 条**。本批新增 AlinE4 一条，全部既有合格记录经全局聚类继续保留；八条 CtNDT 暂挂仍排除。尚未达到 300 条，不运行预测或评估。

原文 [Disordered N-termini enhance the thermostability of SGNH-hydrolase family polyesterases](https://doi.org/10.1002/pro.70402) 为 CC-BY-4.0，在线发表于 2025-12-22。本次采用该文重新纯化、独立测定的 Table 3 数据，不重复导入该酶的旧文数值。

AlinE4 对 4-nitrophenyl butyrate 的 kcat 为 15.0 ± 1.4 s⁻¹、Km 为 194 ± 55 µM。Methods 2.5 明确给出最终七点浓度 50–1000 µM，最高为平均 Km 的 5.1546 倍，符合既定门槛。连续吸光度读数采用最初 30–100 秒线性段。Table 3 的 pH 8.0 优先于一般活性测试的 pH 8.5；温度按原文保留“室温”，不换算成未经报告的摄氏数值。

原始 Word 附件 Table S1 的完整编码 DNA 含明确终止密码子，翻译为 198 aa，包含保留的 LEHHHHHH 尾部。对此实际链进行固定版本 MMseqs2 检索，无开发集命中；随后全局聚类新增一个家族。正文 Table 3 引用 Figure S14，但下载的原始 Word 附件只到 S13，因此不声称看到了该动力学曲线；测量范围的证据是正文明确列出的最终浓度。同表另七条均未达到 5 倍 Km，不入池。

本批另四篇原文暂挂，逐篇原文哈希、附件和处置保存在 `batch11-primary-review.json`：

| 来源 | 尚缺证据 |
| --- | --- |
| PMC12921842，古菌 ArRha | 完整带标签构建及整个拟合范围内的初速线性证据 |
| PMC11901676，肠道 GH78 | 数值化底物测量范围和完整实测构建；原文确有初速声明，不将其误写为缺失 |
| PMC11808261，BsADC | 数值化测量范围、初速线性及自加工后的实测链对应关系 |
| PMC13488298，KPHMT | 原位制备共底物的实际饱和依据、构建闭合及酶量单位矛盾 |

PMC10952378 两次 HTTP500，未取得原文，不计入完成审查。累计登记 83 篇原文，其中 82 篇下载 XML、一篇网页原文；发现队列为 353 组未审、78 组已处理或暂停，总共 431 组、2844 条发现注释不变。发现注释不等于合格测量。

前一批 mini-cAMPase 的 21 项候选继续暂挂：完整 59 aa /79 aa 构建已解析，但逐项测量属于哪种纯化制备尚未闭合。联系问题仅为草稿，未发送任何外部消息。

当前证据身份：

- 准入回执：`artifacts/external/public-database-pilot-20261118/batch11-aline4-admission-receipt.json`。
- 全局审计：`artifacts/external/temporal-global-family-audit-20261121-batch11-aline4/readiness-audit.json`，SHA256 `5d635bcb22e46e8f0b5495c1d62f7972ce6b339ddd1aeca8cc05fd9bcf426518`。
- 准入日志：`configs/public_kinetics_admissions.json`，SHA256 `700963244ac87ce9f58d1cd43ec0febccf632b33e66008f06f7e1bb9b2154468`。

继续优先审查尚未处理的原始公开测量；旧暂挂只有取得新证据才重启。不使用百炼 CLI，不把预测、结构文件或重复拟合作为新增标签。
