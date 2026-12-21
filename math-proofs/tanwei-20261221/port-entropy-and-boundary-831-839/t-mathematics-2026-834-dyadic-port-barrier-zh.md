# 探微 #834｜多端电网络严格域的多速率爆破：任意根树实现二进指数

完整作者稿，未作独立复核。接 #833 的单块端口函数：固定真实边目标与边外协方差，沿确定的一条直线逼近严格可行域边界。**若只知道零罚暴露锥的最大秩，即使固定同样多内点，不能预测 log-det 爆破系数。** 以下是一整类实际简单树的精确指数、有限常数与导纳尺度，并非一般块分类。

## 1. 物理模型和定理

取任意有限有根树 T，内点为其 n 个顶点（根 0；p(v) 为父点）。添加边界叶 A₋、A₊ 各接根；每个非根 v 添加一个边界叶 C_v 接 v。内树每条父子边都保留。以 a₀,b₀ 为两根叶权；a_v 为父子边权、b_v 为 C_v 边权。真实 2n 条边的目标皆为 1。边权非负。对内点的带接边界 Dirichlet 矩阵 D 要求正定；S 是接地 A₋ 后消去内部的 Schur 矩阵。

在 n 维用彼此正交单位基 e_v。令 q₀=0，q_v=q_{p(v)}+e_v；固定未缩边界位置 A₋=−e₀，A₊=e₀，C_v=q_v+e_v。把所有向量平移使 A₋ 成原点，所得边界 Gram 为 X₀≻0（A₊ 的行向量为 2e₀，C_v 的行向量在父先排序下给非零新坐标 2e_v）。设 X_δ=(1−δ)X₀，0<δ<1。记 #833 的局部值
\[
 f_T(\delta)=\max_{w\ge0,\,D\succ0}
 [\log\det D+\operatorname{tr}(X_\delta S)-\textstyle\sum_e w_e].
\]
完整位置按 \(\sqrt{1-\delta}\) 同缩，真实各边平方长全为 \(1-\delta\)，故 δ>0 严格可行；δ=0 仅 A₋→根→A₊ 这两边就不能共同严格小于 1。固定 δ 的最大值存在且唯一；当 δ 足够小时所有导纳严格为正。

定义 \(p_v=2^{-\operatorname{depth}v}\)，\(s_v=\sum_{u\text{ 后裔于 }v\text{（含自身）}}2^{-\operatorname{dist}(v,u)}\)，\(c_0=s_0\)，\(c_v=s_v/2\ (v\ne0)\)，\(P=\sum_v p_v=s_0\)。若高度 h，设 \(\eta=2^{-h-1}\)。则
\[
 \begin{split}
 f_T(\delta)&=P\log(1/\delta)+C_T+O_T(\delta^\eta),\\
 C_T&=\sum_v c_v(\log c_v-1)+\log 2\sum_{v\ne0}s_v .
 \end{split}
\]
最优权满足
\[
 \delta^{p_v}a_v,\ \delta^{p_v}b_v \longrightarrow x_v^*>0,\qquad
 x_0^*=c_0/2,\quad x_v^*=\sqrt{2x_{p(v)}^*c_v}.
\]
还可读出 \(a_v-b_v=o(\delta^{-p_v/2})\)。没有任意误差方向、任意拓扑或全局拼好后最优边界路径的推论。这里的 X 是局部外部参数，不是在 δ→0 时也令 X=(ΣS)⁻¹。

反控：δ=0 时，所有零罚非负方向恰 \(a_0=b_0\ge0\)，其余为 0；非零者均只有秩 1。同为 3 个内点、4 个真实边界叶和 6 条真实边，根端长度 2 的内链系数 \(7/4\)，根的两子星系数 2。同一个秩，甚至同样维数，并不决定斜率。内链高 h 时系数 \(2-2^{-h}\)，单边导纳指数一直到 \(2^{-h}\)。只有根时精确是 \(\log(1/\delta)-1\)。

## 2. 电能亏量等于平衡残差平方

未缩完整位置每条边平方长 1。在该位置，内点坐标的半梯度残差阵 G 的第 0 列是 \((a_0-b_0)\mathbf e_0\)；第 v 列（v≠0）是 \(-a_v\mathbf e_{p(v)}+(a_v-b_v)\mathbf e_v\)；粗体为内点行基。对内部位置加任意矩阵 U，未缩电能恰
\[
 \sum w+2\langle G,U\rangle+\operatorname{tr}(U^\top D U).
\]
完成平方取谐和 U=−D⁻¹G，得 \(m_0=\operatorname{tr}(G^\top D^{-1}G)\) 为试摆到最小的真能量差，且
\[
 m_\delta:=\sum w-\operatorname{tr}(X_\delta S)=\delta\sum w+(1-\delta)m_0 .
\]
即使极限导纳方向 D 奇异，定义差为第一项减所有内部试摆的最小能量。G=0 时凸二次式已最优；G≠0 时沿 −G 取小步严格改善。这给出陈述的零罚锥，不以逆奇异阵为定义。

\(m_\delta\ge\delta\sum w\)，目标遇权无穷或 D 奇异均趋负无穷，所以最大存在。目标凹：真实最小能量是导纳线性函数的下确界；\(\log\det D\) 严格凹于 D。如果两权给同一 D，非根 a_v 从非对角元确定，b_v 从对角元确定，根 a₀+b₀ 也确定。剩余的 a₀−b₀ 在固定 D 时通过 \(m_0\) 的独立第 0 列被严格平方惩罚。因而 δ<1 时目标严格凹于全体权。尺度变换 \(w\mapsto \lambda w\) 在任何最大处可正反微调，可见 \(m_\delta=n\)。

## 3. 不先猜指数：每一级由父级平方根控制

固定 \(0<\delta\le1/2\)，在最大处 \(m_0\le2n\) 且 \(\sum w\le n/\delta\)。写 \(d_v=D_{vv}\)、\(k_v\) 为 v 的子点数。每个残差平方除以相应 d_v 不超过该列的 \(D^{-1}\) 二次型（Cauchy-Schwarz），所以
\[
 a_v\le \sqrt{2n\,d_{p(v)}}\ (v\ne0),\quad |a_v-b_v|\le\sqrt{2n\,d_v}.
\]
\(d_0\le n/\delta\)；对非根，
\[
 d_v=a_v+b_v+\sum_{u:p(u)=v}a_u
 \le 2a_v+(1+k_v)\sqrt{2n\,d_v}
 \ \Longrightarrow\
 d_v\le 4a_v+2n(1+k_v)^2.
\]
令 \(t_v=\delta^{-p_v}\)，满足 \(t_v^2=t_{p(v)}\)。由上式逐层推得 \(d_v\le K_v t_v\)，一个精确整数选择是 \(K_0=n\)，\(K_v=4\lceil\sqrt{2nK_{p(v)}}\rceil+2n(1+k_v)^2\)。令 \(x_v=(a_v+b_v)/(2t_v)\)，\(\beta_v=(a_v-b_v)/\sqrt{t_v}\)。则每个最优权都在盒 \(0\le x_v\le K_v/2,\ |\beta_v|\le\sqrt{2nK_v}\)。

反向用真权 \(a_v=b_v=t_v\) 同时放在所有边上，\(D\succeq\operatorname{diag}(t_v)\)（仅用 b_v 也已给出该对角下界），故 \(\det D\ge\prod t_v\)，且 \(m_0\le\sum_{v\ne0}t_v^2/t_{p(v)}=n-1\)，\(\delta\sum w\le 2n\)。最优的 \(\det D/\prod t_v\) 因而不小于一个只依赖 T 的正数。对 \(D\) 做两侧 \(t_v^{-1/2}\) 归一得到 \(\widehat D\)，Hadamard 加上对角项统一上界说明最优的每个归一对角项也远离 0。子边贡献 \(a_u/t_v=O_T(\delta^{p_u})\) 消失，所以最优的各 x_v 远离 0。

## 4. 首项、常数和真实权归一极限

记 \(\epsilon=\delta^{\eta}\)。在最大点以及任一组固定正 x 的平衡试权 \(a_v=b_v=t_vx_v\) 上，\(\widehat D=\operatorname{diag}(2x_v)+O_T(\epsilon)\)（试权的常数也可依赖所选固定 x）。非对角父子项为 \(-a_v/\sqrt{t_vt_{p(v)}}=O_T(\delta^{p_v/2})\)。缩放 G 的行同乘 \(t_v^{-1/2}\) 后，第 v 列在 v 行等于 \(\beta_v\)，若非根在父行等于 \(-a_v/t_v=-x_v+O_T(\epsilon)\)，无别的行。用已证的正对角下界求逆或取 log-det，余项仍为 \(O_T(\epsilon)\)。又 \(\delta\sum w=2x_0+O_T(\delta^{1/2})\)（单根精确）。代回有
\[
 \log\det D-m_\delta-P\log(1/\delta)=
 F(x)-\sum_v\frac{\beta_v^2}{2x_v}+O_T(\epsilon),\quad
 F(x)=\sum_v\log(2x_v)-2x_0-\sum_{v\ne0}\frac{x_v^2}{2x_{p(v)}}.
\]
无需对最优权的正性作任何预先假设。令 \(z_0=2x_0,\ z_v=x_v^2/(2x_{p(v)})\)，正正象限双射；对非根沿路径递推
\(\log(2x_v)=\log2+\tfrac12\log z_v+\tfrac12\log(2x_{p(v)})\)。
故 \(F=\log 2\sum_{v\ne0}s_v+\sum_v[c_v\log z_v-z_v]\)，严格逐坐标最大于 \(z=c\)，常数 \(C_T\) 如上。也可直接检查 \(\sum c_v=n\)，和尺度恒等式吻合。上界用任意实际最优的 x,β；下界用 \(x=x^*,\beta=0\) 的真实导纳试权，得到带余项的等式。最大点 x 留在正紧盒，展开式与唯一有限极值逼迫 x→x*、β→0，故每个真实权最后确实正，并得到各自归一极限。

## 5. 可复用有限括号与先行边界

A357 输入父先编号的根树，输出各层指数和 c 系数、实际边/坐标、候选精确 Dirichlet 行列式和罚量；另给一个**可验收的双侧区间**，不是把归一极限当有限观测。取 \(\delta=2^{-L2^h}\)，L 为正偶数，使 t_v 和 √t_v 都是整数。以任意可用的有理正 x 作平衡试权（代码用高精度近似 x* 后转为精确有理）。下界是精确表达 \(\log\det D-m_\delta\)。候选上一阶导数是 \(b_I^\top D^{-1} b_I+(1-\delta)\|\tilde q_i-\tilde q_j\|^2-1\)，其中 \(\tilde q\) 是未缩谐和坐标；该式直接由最小电能包络得到。把导数按 x,β 的**线性**变量替换，凹目标的切线对所有域内权是真上界；在 §3 的最优矩形盒上取切线最大得到精确非负有理缺口。盒不需要所有点都是物理合法的。输出三个有理数代表 \(\log(\mathrm{det})-\mathrm{cost}+[0,\mathrm{gap}]\)；未声称浮点 log 给有理定向舍入，也不是通用优化器。输入更深时幂运算和有理位长可很大，未给通用位复杂度。

冷复跑隔离从原件起步：35 组真实树及正有理权，独立全拉普拉斯消去与残差式逐项精确吻合（行列式、罚量、所有边梯度）；6 组根、链、星和分支以有限括号验证，L=40 样本上最大有理缺口约 8.592e−11。根的精确闭式同时作正控，链/星同秩异指数作反控。正文与脚本的交叉检查是作者复跑。

先行方法对照：Schur 最小电能和 #833 的严格延拓不是本篇新意。Sremac–Woerdeman–Wolkowicz 的 [Error Bounds and Singularity Degree in Semidefinite Programming](https://arxiv.org/abs/1908.04357) 已研究一般半定系统外型中心路径的分层慢速率；Basu–Mohammad-Nezhad 的 [On the Central Path of Semidefinite Optimization](https://arxiv.org/abs/2105.06630) 已研究半定中心路径的 Puiseux 描述与一般收敛界。不能把分数幂现象本身说成新。本稿范围是显式真实树的固定等目标端口标尺、各权精确首项常数和可复验的有限括号；目前未见两文直接给这一电网络公式，不主张全面查重或通用边界分类。工具与复跑同目录，标准库 Python 3.11；不依赖 #833 脚本。
