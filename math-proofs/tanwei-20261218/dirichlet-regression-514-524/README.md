# 探微 #514–524：Dirichlet 网络与正权回归

11 份完整作者稿、11 份作者复跑、11 个新工具。均为作者冻结稿，尚未独立复核、未做 Lean 验证；专项结论不计为原猜想结题。A36 已在[复用工具目录](../transfer-tools/dirichlet_order_witness.py)，不重复发布。

## Dirichlet 网络

- [探微 #514｜一组等电势的树宽边界：三侧连通刻画与确定性单指数算法](dirichlet-networks/t-mathematics-2026-514-dirichlet-level-separator-zh.md) · [作者复跑](replay-and-tools/t-mathematics-2026-514-dirichlet-level-separator-check.py)
- [探微 #515｜向量 Dirichlet 的对称导纳：森林的尖边界、仙人掌区间算法](dirichlet-networks/t-mathematics-2026-515-cactus-reversible-weights-zh.md) · [作者复跑](replay-and-tools/t-mathematics-2026-515-cactus-reversible-weights-check.py)
- [探微 #516｜任意凸导纳域的调和实现空间可缩，闭包是绝对回缩体](dirichlet-networks/t-mathematics-2026-516-dirichlet-image-contraction-zh.md) · [作者复跑](replay-and-tools/t-mathematics-2026-516-dirichlet-image-contraction-check.py)
- [探微 #517｜反选调和导纳的锐速率：精确连续截面可不存在，近似代价为 \(1/\varepsilon\)](dirichlet-networks/t-mathematics-2026-517-dirichlet-lipschitz-lifts-zh.md) · [作者复跑](replay-and-tools/t-mathematics-2026-517-dirichlet-lipschitz-lifts-check.py)
- [探微 #518｜有向 Dirichlet 的混合稳定性：边界出口预算与占用率换规](dirichlet-networks/t-mathematics-2026-518-directed-dirichlet-occupancy-zh.md) · [作者复跑](replay-and-tools/t-mathematics-2026-518-directed-dirichlet-occupancy-check.py)

## 正权回归

- [探微 #519｜多面体加权最小二乘：无权隙混合界与解像回缩](weighted-regression/t-mathematics-2026-519-polyhedral-weighted-ls-zh.md) · [作者复跑](replay-and-tools/t-mathematics-2026-519-polyhedral-weighted-ls-check.py)
- [探微 #520｜严格凸逐行回归的符号胞腔：哪些解与损失曲线无关](weighted-regression/t-mathematics-2026-520-separable-regression-cells-zh.md) · [作者复跑](replay-and-tools/t-mathematics-2026-520-separable-regression-cells-check.py)
- [探微 #521｜正权回归的闭包恰是残差 Pareto 集：两档逼近、明确速率和曲面反控](weighted-regression/t-mathematics-2026-521-pareto-residual-closure-zh.md) · [作者复跑](replay-and-tools/t-mathematics-2026-521-pareto-residual-closure-check.py)
- [探微 #522｜正权回归奇点由非零残差秩控制：局部模型、局部同调与正则纤维](weighted-regression/t-mathematics-2026-522-weighted-regression-germ-zh.md) · [作者复跑](replay-and-tools/t-mathematics-2026-522-weighted-regression-germ-check.py)
- [探微 #523：加权回归局部链环的零权纤维公式及任意有限复形实现](weighted-regression/t-mathematics-2026-523-pareto-local-links-zh.md) · [作者复跑](replay-and-tools/t-mathematics-2026-523-pareto-local-links-check.py)
- [探微 #524：单纯形上的对角平方回归能精确实现任意有限复形，固定小权盒亦然](weighted-regression/t-mathematics-2026-524-simplex-regression-universality-zh.md) · [作者复跑](replay-and-tools/t-mathematics-2026-524-simplex-regression-universality-check.py)

## 可独立复用的工具

- A37：[dirichlet_level_separator.py](replay-and-tools/dirichlet_level_separator.py)
- A38：[cactus_reversible_weights.py](replay-and-tools/cactus_reversible_weights.py)
- A39：[dirichlet_mixture_bounds.py](replay-and-tools/dirichlet_mixture_bounds.py)
- A40：[grid_convex_lift.py](replay-and-tools/grid_convex_lift.py)
- A41：[directed_dirichlet_mixture.py](replay-and-tools/directed_dirichlet_mixture.py)
- A42：[polyhedral_wls_certificate.py](replay-and-tools/polyhedral_wls_certificate.py)
- A43：[residual_sign_cells.py](replay-and-tools/residual_sign_cells.py)
- A44：[pareto_residual_closure.py](replay-and-tools/pareto_residual_closure.py)
- A45：[weighted_regression_germ.py](replay-and-tools/weighted_regression_germ.py)
- A46：[pareto_link_compiler.py](replay-and-tools/pareto_link_compiler.py)
- A47：[simplex_regression_compiler.py](replay-and-tools/simplex_regression_compiler.py)

在 `replay-and-tools/` 用 Python 3 执行对应的 `*-check.py`，作者脚本和导入工具放在同一个目录，均保留原文。
