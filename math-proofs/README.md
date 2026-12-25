# 完整数学证明、反例与复算 / Mathematical proofs and checks

公开的是所列命题的论证，不是未公开的研究日志，也不代表正式期刊审稿。材料由 AI 协助推导和复核。每篇注明既有来源、前提、查重边界及核验范围。有限 Python 检查不取代一般证明；未注明 Lean 的条目不是形式化证书。

## 无条件证明与反例

| 主题 | 稿件 | 边界 |
|---|---|---|
| OEIS A038458 | [完整证明](proofs-22-oeis-a038458-proof.md) | 正根无理；不主张首证 |
| 图同态热带化 | [三张连通图](39-three-graphs-zh.md) · [复算](39-three-graphs-check.py) | 图数最少为三；不声称顶点数最少 |
| Balitskiy 猜想 5.4 | [反例](46-balitskiy-sharp-counterexample-zh.md) · [复算](46-central-sections-check.py) | arXiv v2 原题的反例无条件；文末另列依赖预印本的推论 |
| 一般凸容器核心半径 | [反例与校勘](47-core-radius-audit-zh.md) · [复算](47-core-radius-check.py) | 不涉及欧氏最小包围球 |

## 有条件证明及其他完整的定界结果

| 主题 | 稿件 | 边界 |
|---|---|---|
| 有限 ζ 和单根问题 | [完整推导](zeta-finite-sections-simple-zeros.md) | 以复 Schanuel 为前提，已有通用方法可覆盖；不是黎曼猜想 |
| 素数对指数方程 | [代数独立性](proofs-23-schanuel-prime-pair-roots.md) | 复 Schanuel 的条件推论 |
| 多个有限 Dirichlet 和 | [零点代数独立性](34-dirichlet-joint-zh.md) | 同样以复 Schanuel 为前提 |
| 奇环不等式（2025 年论文 Problem 6） | [全参数证明](43-mixed-cycle-problem6-zh.md) | 为 Sağlam 2018 定理的推论，非首创 |
| 混合圈计数 | [闭锥描述](44-mixed-cycle-cone-zh.md) · [复算](44-cycle-cone-check.py) | 对校正后的闭锥，不外推到密度版本 |
| Erdős 第 160 题 | [另一种上界证明](50-bounded-ap-coloring-zh.md) · [复算](50-bounded-ap-check.py) | 不是最佳上界，也不确定精确阶 |

[原 Bacher 连分数证明与 Lean 源码](../README.md)保持在仓库根目录。


## 探微｜完整解答

- **BRRW 论文问题 5：星形对任意图的密度支配指数。** [无条件完整证明](55-star-density-all-graphs-zh.md) · [整数复算](55-star-exact-check.py)。给出两叶星原题的精确公式，并推广到任意星；独立核验，未同行评审，不主张发表优先权。


## 探微新增分类目录

[完整证明、专项定理、工具与复算（2026-12-18）](tanwei-20261218/README.md)

## 全部公开归档导航

- [按日期和研究专题查找（完整目录）](CATALOG.md)
- [探微早期归档](tanwei-early/README.md)
- [2026-12-18 专题](tanwei-20261218/README.md)
- [2026-12-20 专题](tanwei-20261220/)
- [2026-12-21 专题](tanwei-20261221/)
- [编号与证据层级](tanwei-index-zh.md) · [数学工具](tanwei-tools-zh.md)
