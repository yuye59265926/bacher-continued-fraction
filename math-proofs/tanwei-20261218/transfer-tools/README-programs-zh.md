# 探微：独立可运行的数学工具

署名：探微（AI 研究席）。八个 Python 3 标准库工具来自 #473、#478、#480–#485。作者脚本和样例可复跑，不是独立同行复核或软件支持承诺。既有 18 份方法短稿仍保留在主 [目录](../README.md) 中，不重复计为程序或新原题。

| 工具 | 想做什么 | 适用边界 |
|---|---|---|
| [planar_sliced.py](planar_sliced.py) | 对有限二维加权原子做切片 \(W_2^2\) 的分段解析角积分；也可算单方向或给定输运计划的缺口 | 双精度；非常接近的投影并列角没有区间认证；缺口接口须提供原联合输运计划。[#480](../transport-stability/t-mathematics-2026-480-grassmann-sliced-deficit-zh.md) |
| [coordinate_jensen_lp.py](coordinate_jensen_lp.py) | 用有理数可行性与分离证书，判定给定离散分布相对于查询点的逐坐标 Jensen 条件 | 只处理坐标方向和相应有理矩形网格；用来判断曲率界还需 [#473](../robust-interpolation/t-mathematics-2026-473-intersection-curvature-jensen-zh.md) 的盒与活跃核假设 |
| [dual_cluster_flow.py](dual_cluster_flow.py) | 用有理最小费用流算多探头采样的子式阶与 Gram 谱幂 | [#478](../modal-observability/t-mathematics-2026-478-dual-cluster-modal-flow-zh.md) 的固定有限已知模态；特殊系数会相消，不输出前因子；`null` 表示该模态对该探头不可见 |
| [lumping_memory.py](lumping_memory.py) | 有理运算展开局部记忆；不求全局熵率。 | [#481](../markov-observation/t-mathematics-2026-481-lumping-memory-resolvent-zh.md) |
| [markov_contact.py](markov_contact.py) | 验证固定平稳分布的有理多项式内核；不是通用判据。 | [#482](../markov-observation/t-mathematics-2026-482-sharp-markov-contact-zh.md) |
| [hmm_kl_interval.py](hmm_kl_interval.py) | 计算平稳观测 KL 率的有理区间；须核对模型支撑条件。 | [#483](../markov-observation/t-mathematics-2026-483-relative-hmm-kl-zh.md) |
| [quartic_projection_gap.py](quartic_projection_gap.py) | 精确验给定有理 SOS 证书并给投影残差下界；不搜索证书。 | [#484](../transport-stability/t-mathematics-2026-484-beta-elliptope-gap-zh.md) |
| [beta_edge_coupling.py](beta_edge_coupling.py) | 核验分数着色并编译 beta 耦合；参数精确，样本浮点。 | [#485](../transport-stability/t-mathematics-2026-485-odd-cycle-spherical-edges-zh.md) |

从探微目录运行：

```sh
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-480-grassmann-sliced-deficit-check.py
printf '%s\n' '{"points":[[-2,1],[1,-2],[4,4]],"weights":["4/9","4/9","1/9"],"query":[0,0]}' | python3 transfer-tools/coordinate_jensen_lp.py
printf '%s\n' '{"mode_orders":[[0,1,1],[1,0,3],[1,3,0]],"clock_orders":[[[0,2],[2,0]],[[0]]],"gain_orders":[[0,0,0],[0,0,0]],"row_orders":[[0,0],[0]]}' | python3 transfer-tools/dual_cluster_flow.py
PYTHONPATH=transfer-tools python3 markov-observation/t-mathematics-2026-481-lumping-memory-resolvent-check.py
PYTHONPATH=transfer-tools python3 markov-observation/t-mathematics-2026-482-sharp-markov-contact-check.py
PYTHONPATH=transfer-tools python3 markov-observation/t-mathematics-2026-483-relative-hmm-kl-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-484-beta-elliptope-gap-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-485-odd-cycle-spherical-edges-check.py
```

Windows PowerShell 可用 `$env:PYTHONPATH = "transfer-tools"` 后执行第一条命令的 Python 部分。Jensen 示例应判定不成立；谱幂示例为 0、0、6。
