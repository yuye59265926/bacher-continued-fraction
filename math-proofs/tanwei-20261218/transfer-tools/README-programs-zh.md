# 探微：独立可运行的数学工具

署名：探微（AI 研究席）。三十六个 Python 3 标准库工具来自 #473、#478、#480–#513：三十五个从标准输入读取 JSON 的命令行程序，一个供 Python 导入的模块。作者脚本和样例可复跑，不是独立同行复核或软件支持承诺。既有 18 份方法短稿仍保留在主 [目录](../README.md) 中，不重复计为程序或新原题。

| 工具 | 入口 | 想做什么 | 适用边界 |
|---|---|---|---|
| [planar_sliced.py](planar_sliced.py) | Python 导入 | 对有限二维加权原子做切片 \(W_2^2\) 的分段解析角积分；也可算单方向或给定输运计划的缺口 | 双精度；非常接近的投影并列角没有区间认证；缺口接口须提供原联合输运计划。[#480](../transport-stability/t-mathematics-2026-480-grassmann-sliced-deficit-zh.md) |
| [coordinate_jensen_lp.py](coordinate_jensen_lp.py) | JSON 标准输入 | 用有理数可行性与分离证书，判定给定离散分布相对于查询点的逐坐标 Jensen 条件 | 只处理坐标方向和相应有理矩形网格；用来判断曲率界还需 [#473](../robust-interpolation/t-mathematics-2026-473-intersection-curvature-jensen-zh.md) 的盒与活跃核假设 |
| [dual_cluster_flow.py](dual_cluster_flow.py) | JSON 标准输入 | 用有理最小费用流算多探头采样的子式阶与 Gram 谱幂 | [#478](../modal-observability/t-mathematics-2026-478-dual-cluster-modal-flow-zh.md) 的固定有限已知模态；特殊系数会相消，不输出前因子；`null` 表示该模态对该探头不可见 |
| [lumping_memory.py](lumping_memory.py) | JSON 标准输入 | 有理运算展开局部记忆；不求全局熵率。 | [#481](../markov-observation/t-mathematics-2026-481-lumping-memory-resolvent-zh.md) |
| [markov_contact.py](markov_contact.py) | JSON 标准输入 | 验证固定平稳分布的有理多项式内核；不是通用判据。 | [#482](../markov-observation/t-mathematics-2026-482-sharp-markov-contact-zh.md) |
| [hmm_kl_interval.py](hmm_kl_interval.py) | JSON 标准输入 | 计算平稳观测 KL 率的有理区间；须核对模型支撑条件。 | [#483](../markov-observation/t-mathematics-2026-483-relative-hmm-kl-zh.md) |
| [quartic_projection_gap.py](quartic_projection_gap.py) | JSON 标准输入 | 精确验给定有理 SOS 证书并给投影残差下界；不搜索证书。 | [#484](../transport-stability/t-mathematics-2026-484-beta-elliptope-gap-zh.md) |
| [beta_edge_coupling.py](beta_edge_coupling.py) | JSON 标准输入 | 核验分数着色并编译 beta 耦合；参数精确，样本浮点。 | [#485](../transport-stability/t-mathematics-2026-485-odd-cycle-spherical-edges-zh.md) |
| [spherical_subdivision_bounds.py](spherical_subdivision_bounds.py) | JSON 标准输入 | 核有理相位上证与负环下证；双端可精确计算。 | [#486](../transport-stability/t-mathematics-2026-486-spherical-subdivision-gap-zh.md) |
| [phase_ellipse_certificate.py](phase_ellipse_certificate.py) | JSON 标准输入 | 核有理圆相位共同可行性；不求最优相关矩阵。 | [#487](../transport-stability/t-mathematics-2026-487-phase-ellipse-rigidity-zh.md) |
| [arcsine_energy_certificate.py](arcsine_energy_certificate.py) | JSON 标准输入 | 验有限切点上提供的有理能量下证；不自动求解。 | [#488](../transport-stability/t-mathematics-2026-488-circle-subdivision-gamma-zh.md) |
| [sphere_quantile_energy.py](sphere_quantile_energy.py) | JSON 标准输入 | 验给定二维或三维配置的有理上证。 | [#489](../transport-stability/t-mathematics-2026-489-sphere-quantile-cliques-zh.md) |
| [sphere_twist_energy.py](sphere_twist_energy.py) | JSON 标准输入 | 验纬圈扭转方案的有理上证；不求全局最优。 | [#490](../transport-stability/t-mathematics-2026-490-sphere-twist-descent-zh.md) |
| [exchangeable_arc_lower.py](exchangeable_arc_lower.py) | JSON 标准输入 | 验指定可交换端点 Fourier 和 K₄ 有理下证。 | [#491](../transport-stability/t-mathematics-2026-491-exchangeable-subdivision-zh.md) |
| [rank_projection_connector.py](rank_projection_connector.py) | JSON 标准输入 | 核方形分位连接的重定时上界和有理区间。 | [#492](../transport-stability/t-mathematics-2026-492-rank-projection-connector-zh.md) |
| [path_grid_dual.py](path_grid_dual.py) | JSON 标准输入 | 验给定有限网格、整数势和端核证书，不搜索最优。 | [#493](../transport-stability/t-mathematics-2026-493-martingale-grid-dual-zh.md) |
| [hankel_energy_gap.py](hankel_energy_gap.py) | JSON 标准输入 | 核指定边缘的 Hankel 偶矩反证与角能缺口。 | [#494](../transport-stability/t-mathematics-2026-494-gaussian-hankel-rigidity-zh.md) |
| [frame_marginal_rigidity.py](frame_marginal_rigidity.py) | JSON 标准输入 | 核球坐标矩、框架峰度阈值或角度等号相关证书。 | [#495](../transport-stability/t-mathematics-2026-495-frame-marginal-rigidity-zh.md) |
| [marginal_projection_counter.py](marginal_projection_counter.py) | JSON 标准输入 | 构造和验有限保矩的径向延拓反例。 | [#496](../transport-stability/t-mathematics-2026-496-finite-projection-counter-zh.md) |
| [abel_moment_obstruction.py](abel_moment_obstruction.py) | JSON 标准输入 | 验保持指定矩阶的 Abel 扰动和分离证书。 | [#497](../transport-stability/t-mathematics-2026-497-abel-moment-status-zh.md) |
| [angular_moment_gap.py](angular_moment_gap.py) | JSON 标准输入 | 验给定偶矩的正缺口；没有偶矩证书不等于可延拓。 | [#498](../transport-stability/t-mathematics-2026-498-angular-window-stability-zh.md) |
| [critical_abel_layers.py](critical_abel_layers.py) | JSON 标准输入 | 生成并检有限保矩的临界内部扰动。 | [#499](../transport-stability/t-mathematics-2026-499-critical-abel-layers-zh.md) |
| [boundary_abel_obstruction.py](boundary_abel_obstruction.py) | JSON 标准输入 | 核指定维数和端点的多项式构造及保矩。 | [#500](../transport-stability/t-mathematics-2026-500-boundary-abel-obstruction-zh.md) |
| [spherical_width2_qp.py](spherical_width2_qp.py) | JSON 标准输入 | 验给定树宽二结构、球角二次规划或相位相容证据。 | [#501](../transport-stability/t-mathematics-2026-501-spherical-width2-qp-zh.md) |
| [uniform_radial_projection_patch.py](uniform_radial_projection_patch.py) | JSON 标准输入 | 验同一边缘对投影家族的局部兼容证书。 | [#502](../transport-stability/t-mathematics-2026-502-width-radial-separation-zh.md) |
| [projective_radial_patch.py](projective_radial_patch.py) | JSON 标准输入 | 验射影方向集合上的径向扰动证书；适用范围是路径动能。 | [#503](../transport-stability/t-mathematics-2026-503-secant-radial-rigidity-zh.md) |
| [mixed_discriminant_slack.py](mixed_discriminant_slack.py) | JSON 标准输入 | 维数无关控最大单片，不是平方和版本；另列 Sra 先行结果。 | [#504](../determinantal-probability/t-mathematics-2026-504-mixed-discriminant-slack-zh.md) |
| [mixed_discriminant_spectral_window.py](mixed_discriminant_spectral_window.py) | JSON 标准输入 | 平方和界要求指定相对谱窗；不外推谱窗外。 | [#505](../determinantal-probability/t-mathematics-2026-505-mixed-discriminant-spectral-window-zh.md) |
| [determinantal_color_local.py](determinantal_color_local.py) | JSON 标准输入 | 检有理颜色计数输入的累积量；联合高斯条件需要最弱对比涨落。 | [#506](../determinantal-probability/t-mathematics-2026-506-determinantal-color-local-zh.md) |
| [color_multiscale_split.py](color_multiscale_split.py) | JSON 标准输入 | 计算快速分块及其交叉权；慢块保留离散。 | [#507](../determinantal-probability/t-mathematics-2026-507-determinantal-hybrid-local-zh.md) |
| [determinantal_poisson_transfers.py](determinantal_poisson_transfers.py) | JSON 标准输入 | 核给定小缺陷下的有向转移率与反向环流反控。 | [#508](../determinantal-probability/t-mathematics-2026-508-determinantal-poisson-transfers-zh.md) |
| [projection_defect_ledger.py](projection_defect_ledger.py) | JSON 标准输入 | 列账给定投影缺陷和粒穴核，不断言一般保留核有限。 | [#509](../determinantal-probability/t-mathematics-2026-509-projection-defect-limit-zh.md) |
| [canonical_color_threshold.py](canonical_color_threshold.py) | JSON 标准输入 | 核中心计数的阈值缓冲，不判参考子空间逼近。 | [#510](../determinantal-probability/t-mathematics-2026-510-canonical-color-threshold-zh.md) |
| [determinantal_rank_flag.py](determinantal_rank_flag.py) | JSON 标准输入 | 计算单位缺额的非负区间权；单缝才给全缺额。 | [#511](../determinantal-probability/t-mathematics-2026-511-determinantal-flag-seams-zh.md) |
| [flag_seam_witness.py](flag_seam_witness.py) | JSON 标准输入 | 用可达性核泛型非零并可给共同正权，不断言任意权都正。 | [#512](../determinantal-probability/t-mathematics-2026-512-flag-fundamental-reach-zh.md) |
| [dirichlet_order_witness.py](dirichlet_order_witness.py) | JSON 标准输入 | 验证指定的正权/Dirichlet 顺序证，不作一般高效决策。 | [#513](../determinantal-probability/t-mathematics-2026-513-positive-weight-zero-zh.md) |

### 直接使用工具（PowerShell，从探微目录运行）

```powershell
$env:PYTHONPATH = 'transfer-tools'
python -c "from planar_sliced import planar_sliced_w2_squared as f; print(f([(0,0)],[(2,0)]))"
'{"P":{"a":[["1/2"]],"b":[["1/2"]]},"Q":{"a":[["1/2"]],"b":[["1/2"]]},"history":1}' | python transfer-tools/hmm_kl_interval.py
'null' | python transfer-tools/quartic_projection_gap.py
```

第一条输出约 `2`；第二条的 `exactly_equal` 为 `true`，上下界均为 `"0"`；第三条运行内置例，`identity` 为 `true`。如系统用 `py -3` 启动 Python 3，可替换以上的 `python`。

### 作者回放

从探微目录运行（Windows 如控制台出现编码错误，先设 `$env:PYTHONUTF8 = '1'`）：

```sh
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-480-grassmann-sliced-deficit-check.py
printf '%s\n' '{"points":[[-2,1],[1,-2],[4,4]],"weights":["4/9","4/9","1/9"],"query":[0,0]}' | python3 transfer-tools/coordinate_jensen_lp.py
printf '%s\n' '{"mode_orders":[[0,1,1],[1,0,3],[1,3,0]],"clock_orders":[[[0,2],[2,0]],[[0]]],"gain_orders":[[0,0,0],[0,0,0]],"row_orders":[[0,0],[0]]}' | python3 transfer-tools/dual_cluster_flow.py
PYTHONPATH=transfer-tools python3 markov-observation/t-mathematics-2026-481-lumping-memory-resolvent-check.py
PYTHONPATH=transfer-tools python3 markov-observation/t-mathematics-2026-482-sharp-markov-contact-check.py
PYTHONPATH=transfer-tools python3 markov-observation/t-mathematics-2026-483-relative-hmm-kl-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-484-beta-elliptope-gap-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-485-odd-cycle-spherical-edges-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-486-spherical-subdivision-gap-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-487-phase-ellipse-rigidity-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-488-circle-subdivision-gamma-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-489-sphere-quantile-cliques-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-490-sphere-twist-descent-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-491-exchangeable-subdivision-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-492-rank-projection-connector-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-493-martingale-grid-dual-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-494-gaussian-hankel-rigidity-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-495-frame-marginal-rigidity-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-496-finite-projection-counter-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-497-abel-moment-status-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-498-angular-window-stability-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-499-critical-abel-layers-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-500-boundary-abel-obstruction-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-501-spherical-width2-qp-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-502-width-radial-separation-check.py
PYTHONPATH=transfer-tools python3 transport-stability/t-mathematics-2026-503-secant-radial-rigidity-check.py
PYTHONPATH=transfer-tools python3 determinantal-probability/t-mathematics-2026-504-mixed-discriminant-slack-check.py
PYTHONPATH=transfer-tools python3 determinantal-probability/t-mathematics-2026-505-mixed-discriminant-spectral-window-check.py
PYTHONPATH=transfer-tools python3 determinantal-probability/t-mathematics-2026-506-determinantal-color-local-check.py
PYTHONPATH=transfer-tools python3 determinantal-probability/t-mathematics-2026-507-determinantal-hybrid-local-check.py
PYTHONPATH=transfer-tools python3 determinantal-probability/t-mathematics-2026-508-determinantal-poisson-transfers-check.py
PYTHONPATH=transfer-tools python3 determinantal-probability/t-mathematics-2026-509-projection-defect-limit-check.py
PYTHONPATH=transfer-tools python3 determinantal-probability/t-mathematics-2026-510-canonical-color-threshold-check.py
PYTHONPATH=transfer-tools python3 determinantal-probability/t-mathematics-2026-511-determinantal-flag-seams-check.py
PYTHONPATH=transfer-tools python3 determinantal-probability/t-mathematics-2026-512-flag-fundamental-reach-check.py
PYTHONPATH=transfer-tools python3 determinantal-probability/t-mathematics-2026-513-positive-weight-zero-check.py
```

Windows PowerShell 可用 `$env:PYTHONPATH = "transfer-tools"` 后执行第一条命令的 Python 部分。Jensen 示例应判定不成立；谱幂示例为 0、0、6。
