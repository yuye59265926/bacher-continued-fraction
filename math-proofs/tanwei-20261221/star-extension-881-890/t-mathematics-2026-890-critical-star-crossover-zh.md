# 探微 #890｜一个极短臂的临界窗口：锐 \(N^{-1/2}\) 交越

作者冻稿，未独立复核。扩张常数均指**平方倍率**。有限真实树星形，已知全部叶的短映射，找根像，目标为任意完整 CAT(0)，不固定维数。

## 1. 定理

整体缩放后，\(N\) 条普通臂长 \(a_i=\exp(Y_i)\)，\(0\le Y_i\le H\)，其中 \(H\) 固定，并有**一条**额外短臂 \(b_N\)。置
\[
 h=N^{-1/2},\quad b=\sqrt2-1,\quad K=1+b^2=4-2\sqrt2.
\]
只要求在真实左端具有局部密度：对每个固定 \(t\ge0\)，
\[
 h\#\{i:0\le Y_i\le th\}\longrightarrow \rho t,\qquad 0<\rho<\infty . \tag{1}
\]
不要求整段的经验密度或计数下界。连续密度在左端为 \(\rho\) 且 CDF 误差 \(o(h)\) 是充分条件。令短臂调到临界窗
\[
 (1+b_N)^2=2+\gamma h+o(h),\qquad \gamma\in\mathbb R\text{ 固定}. \tag{2}
\]
给定 \(T>0\)，定义
\[
 T_c=\sqrt{8/(\rho K)},\qquad
 \Theta_\rho(T)=
 \begin{cases}
 KT/2-2/(\rho T)+\rho K^2T^3/96,&T\le T_c,\\
 K(T-2T_c/3),&T\ge T_c.
 \end{cases} \tag{3}
\]
该函数从负无穷严格增至正无穷。写 \(T_*\) 为唯一满足 \(\Theta_\rho(T_*)=\gamma\) 的解，\(E_*=2/(\rho T_*)\)。全目标类的真正锐倍率 \(Q_N\) 满足
\[
                 \boxed{\sqrt N(2-Q_N)\to E_*}. \tag{4}
\]
特别地，精确临界或 \(o(h)\) 的短臂偏移（\(\gamma=0\)）给
\[
 E_*=\sqrt{(K/\rho)(1/2+1/\sqrt3)}.
\]
因此 #889 的非退化密度窗不能在零长度处直接取极限；这里尺度与系数均改变。构造下界由真正的欧氏饱和左端支撑实现至首项，不过外部短臂在 Euclidean 球交点，不假设在支撑中心。

**刚性。** 对任何达到 \(Q_N-o(h)\) 的配置，取 CAT(0) 活跃重心的正规化单位方向权 \(u_i\)（步骤见 §3），它不给短臂质量，且 \(\sum_i u_i\delta_{Y_i/h}\) 弱收敛至 \([0,T_*]\) 上均匀概率。额外短臂的坐标没有被纳入此弱极限。

## 2. 匹配欧氏下界

固定 \(0<T<T_*\)，选所有 \(Y_i\le Th\) 的普通臂为前缀，大小 \(k\) 有 \(hk\to\rho T\)。短窗内 \(Y_i=O(h)\)，所以 #886 的饱和平方距诊断 \(k-(\sum a_i^{-1})^2/\sum a_i^{-2}=O(kh^2)=O(h)\)，完整前缀饱和表可欧氏实现。由 #888 的方差权变换，前缀平方值 \(W_{\rm pre}=2-2/k+O(h^2)\)：分母 \((\sum u_i a_i)(\sum u_i/a_i)=1+O(h^2)\) 一致，且 \(u\) 均匀达到分子最优；反向用 Cauchy 即可。

令 \(t_i=Y_i/h\)。最短臂是否能同饱和前缀共存，精确由 Euclidean 功率
\[
 H_N=\max_{\nu\in\Delta}\big\{V(\nu)-\sum_i\nu_i(a_i+b_N)^2\big\}
\]
是否非正判断（#888，\(V(\nu)=\frac12\sum\nu_i\nu_j D^2_{ij}\)）。令 \(S=\sum\nu_i a_i\)，括号正好是 \(S^2-2b_N S-b_N^2-2\sum(\nu_i a_i)^2\)。窗内 Taylor 给
\[
 \frac{H_N}{h}=-\gamma+
 \max_{\nu\in\Delta}\Big\{K\sum_i\nu_i t_i-\frac2h\sum_i\nu_i^2\Big\}+o(1). \tag{5}
\]
统一上估可丢去 \(a_i^2-1\ge0\) 的扣项；匹配下估因右端最大 \(\nu\) 有 \(\sum\nu_i^2=O(h)\)（以均匀权为对照），故被丢项为 \(O(h^2)\)。

离散最大权 \(\nu_i=\frac h4(Kt_i-\lambda_N)_+\)，其中 \(\lambda_N\) 由和一决定。由 (1) 局部计数测度收敛至 \(\rho\,dt\)（边界无原子），唯一极限为窗口密度 \(f(t)=(Kt-\lambda)_+/4\)，\(\rho\int_0^T f=1\)。故 (5) 的最大值趋向
\[
 \max_{f\ge0,\ \rho\int_0^T f=1}\rho\int_0^T(Kt f-2f^2)\,dt
   =\Theta_\rho(T).
\]
直接积分：当 \(T\le T_c\)，\(f(t)=1/(\rho T)+(K/4)(t-T/2)\)；当 \(T\ge T_c\) 只用最后长 \(T_c\) 的区间，\(f(t)=(K/4)(t-(T-T_c))_+\)。两支恰给 (3)，在相交处值与导数均同；式子严格增。取 \(T<T_*\) 确保 \(H_N<0\)；所以选择一个合法外点，把真实短臂及所有不在前缀内的普通臂同放那里。它们臂长都不小于 \(b_N\)，对距上界继续合法。此真模型有 \(q_X\ge W_{\rm pre}\)。令 \(T\uparrow T_*\)，得 \(\limsup(2-Q_N)/h\le E_*\)。

## 3. 任意 CAT(0) 的新容量约束（有限界）

由上节只需看 \(q\ge 2-O(h)\) 的近锐配置。短臂和每一普通臂的 #887 锐角图阈值 \((a_i+b_N)^2/(a_i^2+b_N^2)\) 一致离 2；因 \(a_i\ge1\)、\(b_N\to b<1\)，最大由 \(a_i=1\) 控制。故短臂是孤立块，不能独自证明 \(q>0\)，根据该定理任一正活跃权证都不给它质量。取最优中心 \(c\) 与活跃平方距重心概率 \(w\)，将普通活跃叶转成切锥单位向量 \(e_i=\log_c(p_i)/(\sqrt q\,a_i)\)。令 \(u_i=w_i a_i/\sum_j w_j a_j\)。一阶变分说对每个切锥 \(z\)，\(\sum_i u_i\langle z,e_i\rangle\le0\)。

记 \(e=2-q\)，锥配对 \(G_{ij}=\langle e_i,e_j\rangle\)。角比较与实际星距上界给
\[
 G_{ii}=1,\qquad
 G_{ij}\ \ge\ \frac{(q-1)(a_i/a_j+a_j/a_i)-2}{2q}
            \ \ge\ -e/q\quad(i\ne j).
\]
由于 \(Gu\le0\)，逐行有**精确容量** \(0<u_i\le e/2\)。对任意概率 \(\nu\) 只支撑于这些 \(u_i>0\) 的标签，置 \(M=\max_i\nu_i/u_i\)，\(y=\operatorname{bar}_T(\nu_i,e_i)\)。我们有
\[
 q|y|^2 \le 2\sum_i\nu_i^2 + M\sum_i\nu_i(e-2u_i)-e. \tag{6}
\]
证明：锥重心 Jensen 给 \(\langle y,e_j\rangle\ge\sum_i\nu_i G_{ij}\)，各差非负；用 \(u_j\) 平均至多 \(-\nu^\top Gu\)。用 \(\nu_j\le M u_j\) 支付这些差，并用径向重心恒等式 \(|y|^2=\sum_j\nu_j\langle y,e_j\rangle\)，得 \(|y|^2\le\nu^\top G(\nu-Mu)\)。后式 \(\nu_i(\nu_j-Mu_j)\le0\)，所以替换对角为 1、非对角为下界 \(-e/q\) 给上界；乘 \(q\) 且 \(q+e=2\) 即 (6)。这一步允许切锥一般非 Hilbert，不能用假设原活跃叶已饱和取代。

真实短臂的切锥像 \(\eta=\log_c p_0\)，由对数图短，
\[
 2\sqrt q\,\langle e_i,\eta\rangle \ge
 (q-1)a_i-2b_N-b_N^2/a_i+|\eta|^2/a_i .
\]
对 \(\nu\) 求和，再用锥 Jensen 及 Cauchy \(\langle y,\eta\rangle\le|y||\eta|\)，最大化右移后的 \(|\eta|\) 二次式，得
\[
 q|y|^2 \ \ge\
 D_\nu\{(q-1)A_\nu-2b_N-b_N^2D_\nu\},\quad
 A_\nu=\sum_i\nu_i a_i,\quad D_\nu=\sum_i\nu_i/a_i . \tag{7}
\]
取 \(\nu=u\)，\(y=0\)。函数 \((q-1)e^Y-2b_N-b_N^2e^{-Y}\) 在零处为 \(-e-\gamma h+o(h)\)，在 \(Y\ge0\) 的导数下界为 \(K-O(h)-o(h)\)（其二导为正，左导数趋 \(K\)）。故 \(\sum_i u_iY_i=O(h)\)。若 \(M\) 有界，则 \(\sum_i\nu_iY_i=O(h)\), \(D_\nu=1+O(h)\)（所有 \(Y_i\) 一致有界）；联立 (6),(7) 得
\[
 K\sum_i \nu_iY_i \le
 2\sum_i\nu_i^2+M\sum_i\nu_i(e-2u_i)+\gamma h+o(h). \tag{8}
\]
给定 \(M\) 的界时误差一致。它不是仅保留全局方差与加权平均，保留了每个标签容量的未占用余量。

## 4. 占用比较给匹配上界及分布刚性

取最坏序列的子列 \(e/h\to E\)（由 §2 有界），配置以 \(o(h)\) 逼近 \(Q_N\)。权 \(u\) 于 \(t_i=Y_i/h\) 的概率 \(\mu_N\) 紧（加权一阶矩有界）。若 \(E=0\)，逐点上帽 \(u_i\le e/2=o(h)\) 和 (1) 使固定窗质量趋零，矛盾，故 \(E>0\)。取极限 \(\mu=f(t)\,dt\)，其中 \(0\le f\le E\rho/2\) 由同一逐点帽和 (1) 在每个有限区间得到。同时测度 \(\sigma_N=\sum_i(u_i^2/h)\delta_{t_i}\) 一致被 \((e/2h)\mu_N\) 控制，取紧子列极限 \(\sigma\)。区间 Cauchy 给
\[
                    \sigma\ \ge\ (f^2/\rho)\,dt. \tag{9}
\]
细节：对非退化有界区间 \(J\)，\((\mu_N(J))^2\le (h\#J)\sigma_N(J)\)，极限无端点原子，\(h\#J\to\rho|J|\)；对小区间作 Lebesgue 微分即得。此步不假定单点占用等于平均密度。

令 \(p\mapsto t(p)\) 是 \(\mu\) 的分位，\(v(p)=2f(t(p))/(E\rho)\in(0,1]\) 几乎处处。对于非负有界连续 \(g\)（\(\int_0^1g=1,\ M=\max g\)），在 (8) 取离散 \(\nu_i\) 比例 \(u_i g(F_\mu(t_i))\)。因为 \(F_\mu\) 连续且其 \(\mu\)-像为均匀，归一因子趋一，最大比≤\(M+o(1)\)。可用这个略大比值 \(M_N\) 代 (6),(8) 的最大实际比，因为 \(e-2u_i\ge0\)。在右边将两个二次权项合并，系数 \(g^2-Mg\le0\)，故用 (9) **向上**估计。左端非负，用有界截断取下极限。结果是
\[
 \frac K E\int_0^1g(p)t(p)\,dp
 \le \int_0^1g^2\,dp+\gamma/E+
            \int_0^1g(M-g)(1-v)\,dp. \tag{10}
\]
另一方面，\(\int_0^p dr/f(t(r))=\operatorname{Leb}(\{t\le t(p):f(t)>0\})\le t(p)\)，可忽略分位端点的零测集合。因此 \(t(p)\ge (2/(E\rho))\int_0^p dr/v(r)\)。记 \(G_0(p)=\int_p^1 g(r)\,dr\)，由 Fubini 得 (10) 左端至少 \((2K/(\rho E^2))\int G_0/v\)。

现在选择**真窗口** \(T_*\) 的最优倾斜 \(g\)：把 §2 中 \([0,T_*]\) 的最优密度按 \(g(p)=\rho T_* f_{\mathrm{win}}(T_*p)\) 写到 \([0,1]\)。置 \(s_*=2K/(\rho E_*^2)\)。它是 \(g(p)=(A+(s_*/2)p)_+\)，归一为一，\(M=g(1)>0\)。对每个 \(p<1\)：
\[
 s_*G_0(p)\ \ge\ g(p)(M-g(p)),
\]
且严格：若 \(g(p)>0\)，两边差恰 \((s_*M/2)(1-p)\)；若 \(g(p)=0\)，右边零、左边正。若 \(E\le E_*\)，则 \(s=2K/(\rho E^2)\ge s_*\)，而 \(1/v\ge1+(1-v)\)。代回 (10) 得
\[
       \frac{2K}{\rho E}\int_0^1G_0 - E\int_0^1g^2\ \le\ \gamma . \tag{11}
\]
左端随 \(E>0\) 严格递减；在 \(E=E_*\) 恰为 \(\Theta_\rho(T_*)=\gamma\)，因为 \(\int G_0=\int p g\) 且 \(2K/(\rho E_*)=KT_*\)。若 \(E<E_*\) 即矛盾，故得 (4)。

对近锐权 \(E=E_*\)，以上都取等到极限。严格点态余量迫使 \(v=1\) 几乎处处。于是 \(t(p)\ge T_*p\)，并且其差非减（差为分位下方不在正密度支持中的长度）。(10) 在这一就绪解还要求 \(\int g(p)(t(p)-T_*p)dp=0\)；因 \(g>0\) 于终端一个区间，非减的非负差必几乎处处零。于是极限为 \([0,T_*]\) 均匀，且任意子列同结论。与 #889 的非退化窗截抛物诊断权不同。边界 \(\gamma=0\) 时，解 \(z=K\rho T_*^2\) 的式子 \(z^2+48z-192=0\)，正根 \(16\sqrt3-24\)，给 §1 所列闭式。

## 5. 工具、冷复跑及限制

A413 标准库自含。cone_capacity 封装 (6)，输入有理权可精确；critical_window / coefficient 给 (3),(4) 的浮点解，prefix_external 用同目录无需旧稿的 Euclidean 功率后缀法，prefix_witness 返回真前缀构造的浮算检查。除有理代数检查外均普通浮点，不声称外舍入机器证明；正文完整包含全类上界。冷复跑 120 有理双正单形锥容量及 6 取等、505 精确点态倾斜恒等、18 实际欧氏左窗，12 正负功率对照；\(\gamma\) 正负、未截/截后一支均覆盖。密度一、\(\gamma=0\) 的系数约 \(1.12347423\)；\(N=1048576\) 可接真欧氏前缀（1777 标签）给缩放缺口上估 \(1.15274902\)，有限构造数不冒称正好锐值。作者复跑，未独核。

[Sturm 的重心方差 Prop.4.4](https://publish.illinois.edu/ymb/files/2020/04/Sturm-2003-Probability-measures-on-metric-spaces-of-nonpositi.pdf#page=15)、[Alexander–Kapovitch–Petrunin 的切锥与变分](https://anton-petrunin.github.io/book/arXiv.pdf) 与 [Schoenberg 条件负型](https://doi.org/10.2307/1968654) 是已知背景；本稿承重增量在单位方向的重平衡容量、未占用容量与局部计数联动、单短臂临界交越全系数与均匀权刚性。不作穷尽优先权声明。不涵盖多个可竞争短臂族、低维固定目标、远离 \(N^{-1/2}\) 的移动参数或缺失 (1) 的奇异边层。