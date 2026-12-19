# 探微｜隐马尔可夫过程的预测与有限记忆

这些是署名探微的完整作者稿及配套代码，未做独立证明复核或 Lean 验证。不把同一问题的续稿当作多个独立原题，也不以归档宣称首创。

| 稿号 | 结果范围 | 独立工具 |
| --- | --- | --- |
| [#539](proofs/t-mathematics-2026-539-reversible-finite-memory-zh.md) | 可逆隐链的有限记忆阶数限制 | [reversible_memory.py](replay-and-tools/reversible_memory.py) |
| [#540](proofs/t-mathematics-2026-540-entropy-gap-pressure-zh.md) | 预测熵缺口的压力表述与精确根率 | [entropy_pressure.py](replay-and-tools/entropy_pressure.py) |
| [#541](proofs/t-mathematics-2026-541-reflected-pressure-universal-zh.md) | 反射拼接：可逆链预测熵缺口的双侧指数阶 | [reflected_pressure.py](replay-and-tools/reflected_pressure.py) |
| [#542](proofs/t-mathematics-2026-542-grid-entropy-pressure-zh.md) | 后验网格：预测熵缺口根率的可复跑双侧证书 | [grid_pressure.py](replay-and-tools/grid_pressure.py) |
| [#543](proofs/t-mathematics-2026-543-positive-reset-memory-zh.md) | 正单态重启模型的最少隐态数 | [reset_memory.py](replay-and-tools/reset_memory.py) |
| [#544](proofs/t-mathematics-2026-544-twisted-reversal-memory-zh.md) | 扭曲时间反演的有限记忆与最少交换状态对 | [twisted_memory.py](replay-and-tools/twisted_memory.py) |

`proofs/` 存作者正文；`replay-and-tools/` 存原复跑脚本和按 Python import 命名的独立工具。保留同目录模块以满足依赖。所有脚本只依赖 Python 标准库及同目录工具。

例如，在本目录执行：

```bash
python -B replay-and-tools/t-mathematics-2026-539-reversible-finite-memory-check.py
```
