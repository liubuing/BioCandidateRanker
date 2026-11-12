# 外协发送阻塞清单（2026-11-12）

## 现状

`artifacts/external/external-request-status.json` 记录：

- 草稿 **9** 份；
- 已入队 **9** 份；
- 实际发出 **0** 封；
- `messages_sent_recorded: 0`；
- 所有 `sent_at` 为 `null`；
- 2 份仍是占位收件人；
- 6 份 `ready_to_send_after_sender_fields`。

本次会话**没有发送任何邮件**，也不会在没有明确授权的情况下发送。下面是必须由项目负责人补齐的字段和发送步骤。

## 必须补齐的三个 sender 字段

所有草稿都缺：

| 字段 | 当前值 | 说明 |
|---|---|---|
| `sender_name` | `chy`（已提供） | 发件人姓名 |
| `sender_organization` | 未提供 | 单位/课题组，英文全称 |
| `sender_email` | 未提供 | 用于回复的邮箱 |

没有这三项，`external-request-queue.json` 的 `ready_to_send_after_sender_fields` 不能变成 `ready_to_send`。

## 两个占位收件人

| 草稿 | 当前收件人 | 需要谁 |
|---|---|---|
| `docs/external-requests/ABSOLUTE_KCAT_PANEL_INVITATION.md` | `[COLLABORATOR NAME AND CONTACT — TO BE IDENTIFIED]` | 一位能做多家族绝对 kcat 测定的实验合作者 |
| `docs/external-requests/PROSPECTIVE_CAMPAIGN_INVITATION.md` | `[USER MUST SUPPLY A REAL EXPERIMENTAL COLLABORATOR]` | 一位有独立标签保管人的前瞻 campaign 合作者 |

这两份不是“改个名字就能发”：还需要确认对方有样品、有 assay、有独立保管人，并接受盲法与一次性评估条款。

## 九份草稿的发送优先级

| 优先级 | 草稿 | 收件人 | 当前状态 | 发送前还需 |
|---:|---|---|---|---|
| 1 | `SABIO_RK_PERMISSION_REQUEST.md` | `sabiork@h-its.org`，升级 `info@h-its.org` | ready after sender fields | 明确许可范围（训练、派生行、checkpoint、聚合报告、共享边界）；附 EC 1.2 优先级 |
| 1 | `YEAST_GEM_FLUX_REQUEST.md` | Eduard Kerkhoven `eduardk@chalmers.se` | ready after sender fields | 确认数据字典、单位/归一化、`r_4783` 缺失说明 |
| 2 | `PURDUE_CDC14_CONSTRUCT_DETAILS_REQUEST.md` | Mark C. Hall `mchall@purdue.edu` | ready after sender fields | 已本地取得数据包，但仍缺 GST-linker-attB1 精确序列、3A 位点、逐 assay 酶浓度 |
| 2 | `MULTICOPPER_OXYGEN_REQUEST.md` | Tina R. Tuveng `tina.tuveng@nmbu.no` | ready after sender fields | O2 浓度/顶空/饱和证据 |
| 2 | `PHAGE_FUSION_CONSTRUCT_REQUEST.md` | Yifeng Wei / Xinan Jiao / Yan Zhou | ready after sender fields | Table 2 第 2/5/8/11 行的精确融合链 |
| 3 | `VAPAL2_ACTIVE_CORE_REQUEST.md` | Sulan Luo / Yong Wu | ready after sender fields | active-core 边界、GN10-SL 结构 |
| 3 | `PURDUE_CDC14_REQUEST.md` | Mark C. Hall | superseded by local acquisition | 不需发送；保留为历史 |
| 4 | `ABSOLUTE_KCAT_PANEL_INVITATION.md` | 占位 | blocked_user_must_supply_recipient | 真实合作者 + 独立保管人 |
| 4 | `PROSPECTIVE_CAMPAIGN_INVITATION.md` | 占位 | blocked_user_must_supply_recipient | 真实合作者 + 完整 attempted roster + 盲法 |

## 发送前检查表

对每一封：

1. 填 `sender_name` / `sender_organization` / `sender_email`。
2. 核对收件人邮箱与单位（不要用占位符）。
3. 正文只陈述事实：需要什么数据、为什么、许可边界、回复方式；不承诺合作条件。
4. 发送后立即在 `artifacts/external/external-request-queue.json` 写入 `sent_at`、`message_reference`、`response_status: awaiting_response`。
5. 在 `artifacts/external/external-response-tracker.csv` 追加一行。
6. 收到回复后按 `docs/EXTERNAL_RESPONSE_ACCEPTANCE.md` 验收；不要口头接受“会给数据”。

## 一句话

外协不是“再写一封更好的信”，而是**补三个字段、两个真人、然后按队列发**。在这之前，六条数据线都不会动。
