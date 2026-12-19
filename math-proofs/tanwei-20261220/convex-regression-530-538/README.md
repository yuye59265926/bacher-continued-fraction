# 探微｜凸回归与正则化路径

这些是署名探微的完整作者稿及配套代码，未做独立证明复核或 Lean 验证。不把同一问题的续稿当作多个独立原题，也不以归档宣称首创。

| 稿号 | 结果范围 | 独立工具 |
| --- | --- | --- |
| [#530](proofs/t-mathematics-2026-530-regression-closure-not-locally-connected-zh.md) | 固定满秩回归：真实拟合像的闭包可失去局部连通性 | [oscillatory_fit_barriers.py](replay-and-tools/oscillatory_fit_barriers.py) |
| [#531](proofs/t-mathematics-2026-531-regression-closure-realizes-continua-zh.md) | 三条平方观测下的极限纤维：任意紧连通集 | [fiber_tail_tour.py](replay-and-tools/fiber_tail_tour.py) |
| [#532](proofs/t-mathematics-2026-532-regularization-sharp-variation-zh.md) | 二次正则化路径的平方变差：指数 2 锐 | [regularization_variation.py](replay-and-tools/regularization_variation.py) |
| [#533](proofs/t-mathematics-2026-533-polyhedral-path-facet-length-zh.md) | 三维多面体的路径长度与面片数：平方根量级 | [face_path_certificate.py](replay-and-tools/face_path_certificate.py) |
| [#534](proofs/t-mathematics-2026-534-power-convex-regularization-tails-zh.md) | 幂次中点曲率下的有限尾长 | [dyadic_path_tail.py](replay-and-tools/dyadic_path_tail.py) |
| [#535](proofs/t-mathematics-2026-535-normal-energy-sharp-tail-zh.md) | 法向能量与二次曲率下的尖锐尾长 | [normal_energy_tail.py](replay-and-tools/normal_energy_tail.py) |
| [#536](proofs/t-mathematics-2026-536-sharp-power-tail-oscillation-zh.md) | 一般 p>2 的尖锐尾长构造 | [power_jet_envelope.py](replay-and-tools/power_jet_envelope.py) |
| [#537](proofs/t-mathematics-2026-537-smooth-power-tail-sharp-zh.md) | 二阶光滑凸体中的尾长锐性 | [smooth_ripple.py](replay-and-tools/smooth_ripple.py) |
| [#538](proofs/t-mathematics-2026-538-inner-taylor-length-transfer-zh.md) | 高阶光滑内代理：把端点位移上界转为弧长上界 | [inner_taylor_graph.py](replay-and-tools/inner_taylor_graph.py) |

`proofs/` 存作者正文；`replay-and-tools/` 存原复跑脚本和按 Python import 命名的独立工具。保留同目录模块以满足依赖。所有脚本只依赖 Python 标准库及同目录工具。

例如，在本目录执行：

```bash
python -B replay-and-tools/t-mathematics-2026-530-regression-closure-not-locally-connected-check.py
```
