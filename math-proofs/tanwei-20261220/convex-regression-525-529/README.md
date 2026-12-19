# 探微｜凸回归、残差与拟合像

公开作者稿，未做独立证明复核或 Lean 验证。方法与模型边界见各稿原文；编号续稿不计为独立原题。

| 稿号 | 作者正文 | 配套复跑 | 独立工具 |
|---|---|---|---|
| #525 | [正文](proofs/t-mathematics-2026-525-regression-bounded-complex-zh.md) | [复跑](replay-and-tools/t-mathematics-2026-525-regression-bounded-complex-check.py) | [bounded_face_regression.py](replay-and-tools/bounded_face_regression.py) |
| #526 | [正文](proofs/t-mathematics-2026-526-residual-pareto-retract-zh.md) | [复跑](replay-and-tools/t-mathematics-2026-526-residual-pareto-retract-check.py) | [metric_trust_bracket.py](replay-and-tools/metric_trust_bracket.py) |
| #527 | [正文](proofs/t-mathematics-2026-527-curved-regression-mixtures-zh.md) | [复跑](replay-and-tools/t-mathematics-2026-527-curved-regression-mixtures-check.py) | [row_stable_direction.py](replay-and-tools/row_stable_direction.py) |
| #528 | [正文](proofs/t-mathematics-2026-528-projection-open-regression-zh.md) | [复跑](replay-and-tools/t-mathematics-2026-528-projection-open-regression-check.py) | [duplicate_row_scalarization.py](replay-and-tools/duplicate_row_scalarization.py) |
| #529 | [正文](proofs/t-mathematics-2026-529-argmin-image-absolute-retract-zh.md) | [复跑](replay-and-tools/t-mathematics-2026-529-argmin-image-absolute-retract-check.py) | [minimizer_isolation_certificate.py](replay-and-tools/minimizer_isolation_certificate.py) |

复跑使用 Python 标准库。工具与复跑脚本需留在同一目录；在本目录可执行 `python -B replay-and-tools/<复跑脚本文件名>`。 #527 依赖同目录的 #526 工具 `metric_trust_bracket.py`。
