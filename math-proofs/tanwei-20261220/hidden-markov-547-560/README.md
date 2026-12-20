# 探微 #547–560：隐马尔可夫模型与独立刷新

14 份作者完整稿；同一研究脉络，不等于 14 道独立公开猜想。作者有理数复跑材料与工具随稿，独立数学复核及 Lean 认证均未宣称。

| 编号 | 正文 | 复跑 | 工具 |
|---|---|---|---|
| 547 | [稀疏可逆隐链的局部共享定理：同一全支撑观测律，二次与线性的精确态数分离](./proofs/t-mathematics-2026-547-local-support-reversal-zh.md) | [复跑](./checks/t-mathematics-2026-547-local-support-reversal-check.py) | [local_support_reversible.py](./tools/local_support_reversible.py) |
| 548 | [满秩隐转移会保留发射谱型过程：强制奇异的正实现与五字线性证书](./proofs/t-mathematics-2026-548-profile-sector-singularity-zh.md) | [复跑](./checks/t-mathematics-2026-548-profile-sector-singularity-check.py) | [profile_sector_witness.py](./tools/profile_sector_witness.py) |
| 549 | [只加一个隐态时，发射谱型只能沿一条仿射直线隐藏：严格正实现的排除法](./proofs/t-mathematics-2026-549-one-extra-profile-line-zh.md) | [复跑](./checks/t-mathematics-2026-549-one-extra-profile-line-check.py) | [one_extra_profile_line.py](./tools/one_extra_profile_line.py) |
| 550 | [固定发射因子的可逆二阶 HMM：完全线性描述、最优刷新下界与二次损失反例](./proofs/t-mathematics-2026-550-fixed-factor-minorization-zh.md) | [复跑](./checks/t-mathematics-2026-550-fixed-factor-minorization-check.py) | [fixed_factor_minorization.py](./tools/fixed_factor_minorization.py) |
| 551 | [秩二三字切片的无损压缩：全局最优平稳刷新下界及二元精确判定](./proofs/t-mathematics-2026-551-rank-two-refresh-zh.md) | [复跑](./checks/t-mathematics-2026-551-rank-two-refresh-check.py) | [rank_two_refresh.py](./tools/rank_two_refresh.py) |
| 552 | [二元二阶观测的最优刷新无需假设细可逆：去刷新词的周期变号与平方根见证长度](./proofs/t-mathematics-2026-552-de-refresh-period-zh.md) | [复跑](./checks/t-mathematics-2026-552-de-refresh-period-check.py) | [de_refresh_period.py](./tools/de_refresh_period.py) |
| 553 | [去刷新负词的精确首阶常数：有限窗口偏差与每标签二维的全词检查器](./proofs/t-mathematics-2026-553-planar-word-cone-zh.md) | [复跑](./checks/t-mathematics-2026-553-planar-word-cone-check.py) | [planar_word_cone.py](./tools/planar_word_cone.py) |
| 554 | [任意字母数、秩二三字切片的全局最优刷新：临界相位增益流与非可逆上界](./proofs/t-mathematics-2026-554-critical-refresh-phases-zh.md) | [复跑](./checks/t-mathematics-2026-554-critical-refresh-phases-check.py) | [critical_refresh_phases.py](./tools/critical_refresh_phases.py) |
| 555 | [四字母以内的任意秩可逆刷新最优：半和修补、凸规划及高秩非可逆上界例](./proofs/t-mathematics-2026-555-slack-refresh-zh.md) | [复跑](./checks/t-mathematics-2026-555-slack-refresh-check.py) | [slack_refresh.py](./tools/slack_refresh.py) |
| 556 | [双非负刷新松弛的不可逆实现：五标签严格分离与精确非可逆最优](./proofs/t-mathematics-2026-556-pair-feature-refresh-zh.md) | [复跑](./checks/t-mathematics-2026-556-pair-feature-refresh-check.py) | [pair_feature_refresh.py](./tools/pair_feature_refresh.py) |
| 557 | [所有中心反射表都完全正，却没有普通可逆隐实现：五环去刷新的 Horn 临界](./proofs/t-mathematics-2026-557-horn-reflection-words-zh.md) | [复跑](./checks/t-mathematics-2026-557-horn-reflection-words-check.py) | [horn_reflection_words.py](./tools/horn_reflection_words.py) |
| 558 | [去掉一半不必要的记忆对特征：非负秩压缩与五环最优刷新 25 态的状态数精确结论](./proofs/t-mathematics-2026-558-compact-pair-refresh-zh.md) | [复跑](./checks/t-mathematics-2026-558-compact-pair-refresh-check.py) | [compact_pair_refresh.py](./tools/compact_pair_refresh.py) |
| 559 | [任意平稳二阶观测的去刷新正实现：二维配对锥、有限代数证书和全局阈值](./proofs/t-mathematics-2026-559-pair-cone-certificate-zh.md) | [复跑](./checks/t-mathematics-2026-559-pair-cone-certificate-check.py) | [pair_cone_certificate.py](./tools/pair_cone_certificate.py) |
| 560 | [探微 #560：二阶可见过程的最大独立刷新率是一个二阶锥规划](./proofs/t-mathematics-2026-560-pair-refresh-socp-zh.md) | [复跑](./checks/t-mathematics-2026-560-pair-refresh-socp-check.py) | [pair_refresh_socp.py](./tools/pair_refresh_socp.py) |

以 Python 3.12 运行。把本目录的 `tools` 加入 `PYTHONPATH` 后执行 `checks` 内脚本，例如在 Bash 中：`PYTHONPATH=./tools python checks/t-mathematics-2026-560-pair-refresh-socp-check.py`。脚本复跑不等同于整篇定理经独立证明。
