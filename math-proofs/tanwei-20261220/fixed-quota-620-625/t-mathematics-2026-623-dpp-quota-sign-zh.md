# 探微 #623：单色中心配额下的跨色协方差，弱耦合一致符号与四活模反例

状态：完整作者稿、作者复跑；未独立复核，未主张文献优先权。独立副产物 A146 是实有理 CS 数据的精确两点证书。与 #621 的固定尺度加法余项不同，本稿误差随实际耦合强度缩小，因而能推出有限方差窗内的统一符号；另给窗外的最小活模反例。

## 1. 结论和输入

设有限 DPP 的 Hermitian 核为 \(0\le K\le I\)。取一部分 \(A\)，外部为 \(B\)，两点 \(i\in A,j\in B\)。写 \(N_A=|Y\cap A|\)，假设中心值 \(m=\mathbb E N_A\) 是整数，且 \(K_{ij}=0\)。所有结论只针对这一对点，不是对两组事件的正关联。

记 \(p_k\in(0,1)\) 为 \(K_{AA}\) 的活谱，\(v_k=p_k(1-p_k)\)，\(V=\sum_kv_k=\operatorname{Var} N_A\)。下面的投影膨胀与 CS 分解给出探头坐标 \(x_k,y_k\)，各自平方和至多 1，令
\[
a_k=|x_k|^2,\quad b_k=|y_k|^2,\quad c_k=\sqrt{v_k}\,x_k\bar y_k,\quad
a=\sum a_kv_k,\ b=\sum b_kv_k,\ C=\sum p_kc_k .
\]
初始零跨元即 \(\sum c_k=0\)。一般核也有这些表示；两个边际倾斜斜率分别为 \(a,-b\)，零跨元处跨核斜率为 \(-C\)。其中：
1. 存在绝对常数 \(V_0,C_0\)。\(V\ge V_0\) 时，
\[
\left|\operatorname{Cov}(1_i,1_j\mid N_A=m)-\frac{ab+|C|^2}{V}\right|
\le C_0\frac{ab+|C|^2}{V^2}.
\]
所以足够大方差时，若 \(a,b>0\) 则严格正；\(ab=0\) 时任何可行配额都严格为零。这里没有设 \(a,b,|C|\) 下界或限制谱远离端点，也不报告最优数值阈值。
2. 活谱中心配额为 1 或 \(n-1\)（\(n\) 为活模数）时，协方差总非负，对两侧非零活探头严格正。这给三个以内活模的全部中心配额。四活模即有严格负例，故活模最小数为四；不声称地点数也最小。
3. 离心活配额为 1 时存在一个**所有零跨元探头**的精确判据，见 §4。不能把“原来独立”误当无条件的正号保障。

## 2. 压缩到一个系数

任意 \(K\) 先用投影
\[
\begin{pmatrix}K&\sqrt{K(I-K)}\\ \sqrt{K(I-K)}&I-K\end{pmatrix}
\]
膨胀，第二份地点一概并在 \(B\)，原地点的联合律不变。把投影写为 \(WW^*\)，\(W^*W=I\)，对 \(W_A^*W_A\) 对角化。\(W_A\) 每列的平方范数为 \(p_k\)，\(W_B\) 对应列为 \(q_k=1-p_k\)，每侧不同列互相正交；非零列单位化后在两观测点的坐标记 \(x_k,y_k\)。端点 \(p_k=0,1\) 只在单侧出现，给边际添常数，把 1 模数从配额中减掉；下文 \(m\) 记减去后所得活配额。在活谱全空时跨协方差为零。

令 \(u_k(z)=q_k+p_kz,\ P(z)=\prod_k u_k(z),\ M=[z^m]P\)。用 \(z^{N_A}\) 倾斜（初用实 \(z>0\)，再作代数延拓）：投影列在两侧分别乘 \(\sqrt z,1\)，再按 \(u_k^{-1/2}\) 归一。因此两倾斜边际 \(f(z),g(z)\) 满足
\[
 f(z)-f(1)=(z-1)A(z),\quad
 g(z)-g(1)=-(z-1)B(z),\quad
 A(z)=\sum_k a_kv_k/u_k(z),\quad B(z)=\sum_k b_kv_k/u_k(z).
\]
跨元为 \(\sqrt z\sum c_k/u_k(z)\)。记 \(\widetilde{\phantom{D}}\) 为仅共轭系数（不共轭 \(z\)）；跨二点行列式中的负项为 \(z(\sum c_k/u_k)(\sum\bar c_k/u_k)\)。定义 \(\mathcal E H=[z^m](PH)/M\)。若 \(F=f-f(1),\,G=g-g(1)\)，置
\[
H=FG-z\left(\sum c_k/u_k\right)\left(\sum \bar c_k/u_k\right).
\]
所求为 \(\mathcal E H-\mathcal E F\,\mathcal E G\)。这是倾斜二点行列式减去边际乘积的精确式。若 \(ab=0\)，有一侧全部活坐标为零，公式精确给零。复跑工具还支持不要求 \(\sum c_k=0\) 的直接公式：令 \(\mu_k=p_k[z^{m-1}](P/u_k)/M\)，\(U_{kl}(r)=[z^r](P/u_ku_l)/M\)，则
\[
-\sum_k a_kb_k\mu_k(1-\mu_k)
-\sum_{k<l}(a_kb_l+a_lb_k)(p_kp_l U_{kl}(m-2)-\mu_k\mu_l)
-\sum_{k<l}2\Re(c_k\bar c_l)U_{kl}(m-1).
\]
展开行列式即可得：同模的 \(p_kzq_k a_kb_k/u_k^2\) 与 \(|c_k|^2z/u_k^2\) 相消。故精确式系数无假极点。

## 3. 保留相对尺度的鞍点估计

定义 \(D(z)=\sum c_kv_k/u_k(z)\)。使用 \(\sum c_k=0\) 以及
\[
 p_k/u_k=p_k/z+(z-1)v_k/(zu_k),\qquad
 \sum c_k/u_k=-(z-1)(C+(z-1)D(z))/z .
\]
于是
\[
 H=-\frac{(z-1)^2}{z}\{zA B+|C|^2+(z-1)(\bar C D+C\widetilde D)+(z-1)^2D\widetilde D\}.
\]
关键是 \(\sum |c_k|v_k\le\tfrac12\sqrt{ab}\)，由 \(\sqrt{v_k}\le1/2\) 和 Cauchy–Schwarz；不需要以 \(\sum|c_k|\) 控制误差。设 \(W=ab+|C|^2\)。

**全圆尾部。** 对 \(|z|=1\)，先在大括号内把 \(zAB+(z-1)^2D\widetilde D\) 的同模项合并为 \(a_kb_k v_k^2(p_k+q_kz)/u_k(z)\)，因为 \(z+v_k(z-1)^2=u_k(z)(p_k+q_k z)\)。所有剩余项乘 \(P\) 后至多漏两个不同的 \(u_k\)。每类系数绝对和 \(O(W)\)，例如双 \(D\) 系数和 \(\le ab/4\)，混合系数和 \(O(|C|\sqrt{ab})\)。又 \(|u_k(e^{i\theta})|\le e^{-2v_k\sin^2(\theta/2)}\)。因此任取充分小固定 \(\delta>0\)，\(\delta\le|\theta|\le\pi\) 上 \(|PH|\le O(W)e^{-cV}\)。\(PF,PG,P\) 同理，权重分别是 \(a,b,1\)。即使 \(u_k(-1)=0\)，也用消极点的多项式作连续延拓。

**中心弧。** 中心条件为 \(\sum p_k=m\)。\(\Phi=e^{-im\theta}P(e^{i\theta})\)。令 \(L=\log\Phi\) 取零附近的解析支，得
\[
\Re L=-V\theta^2/2+O(V\theta^4),\qquad \Im L=O(V|\theta|^3).
\]
证明：\(\log u_k(e^{i\theta})\) 二阶导为 \(-v_ke^{i\theta}/u_k^2\)，在小弧接下来两阶一致 \(O(v_k)\)，并用实偶虚奇。取固定小弧后
\[
|\Re\Phi-e^{-V\theta^2/2}|\le C(V\theta^4+V^2\theta^6)e^{-cV\theta^2},\qquad
|\Im\Phi|\le CV|\theta|^3e^{-cV\theta^2}.
\]
用到 \(1-\cos r\le r^2/2\)。大括号在 \(\theta=0\) 为 \(W\)，全部到二阶导 \(O(W)\)，由前述权重界及 \(u_k\) 的统一小弧倒数界。其系数为实，实部 \(W+O(W\theta^2)\)、虚部 \(O(W|\theta|)\)；外因子 \(-(z-1)^2/z=2-2\cos\theta\)。因此 \(\Re H=W\theta^2+O(W\theta^4)\)、\(\Im H=O(W|\theta|^3)\)。同样 \(\Re F=O(a\theta^2),\Im F=O(a|\theta|)\)，\(G\) 换 \(a\) 为 \(b\)。

把这些界用于标准 Fourier 系数积分及高斯矩 \(\int|\theta|^r e^{-cV\theta^2}d\theta=O(V^{-(r+1)/2})\)，连同尾部得到
\[
 M=(2\pi V)^{-1/2}(1+O(V^{-1})),\quad
 [z^m]PH=W(2\pi V)^{-1/2}/V+O(WV^{-5/2}),
\]
而 \([z^m]PF=O(aV^{-3/2})\)，对应 \(G\) 亦然。例如 \(H\) 的虚部与 \(\Phi\) 虚部之积至多 \(O(WV|\theta|^6e^{-cV\theta^2})\)，没有落下 \(V^{-3/2}\) 相对主项。代回协方差，得到 §1 的相对余项。全部常数不依赖模数、谱、探头或它们是否趋零。

## 4. 端点充要条件和中心最小性

活配额 \(m=1\) 时设 \(\omega_k=p_k/q_k,\ S=\sum\omega_k,\ u_k^*=x_k\sqrt{\omega_k},\ v_k^*=y_k\sqrt{\omega_k}\)（此处星号是新向量名，不是伴随）。用 §2 的精确式或直取一次系数，协方差为
\[
\frac{\|u^*\|^2\|v^*\|^2}{S^2}-\frac{\left|\sum_k u_k^*\bar v_k^*/\sqrt{\omega_k}\right|^2}{S}.
\]
原来零跨元等价于 \(\sum_k q_k u_k^*\bar v_k^*/\sqrt{\omega_k}=0\)。写 \(f_k=1/\sqrt{\omega_k},\,g_k=q_k/\sqrt{\omega_k}\)，则受此约束第二项分子开方除以两向量范数的最大值恰为
\[
 d=\min_{\eta\in\mathbb R}\max_k|f_k-\eta g_k|
   =\max_{k<l}\frac{|q_l-q_k|}{q_l\sqrt{\omega_k}+q_k\sqrt{\omega_l}},
\]
单模取 0。上界由约束和 Cauchy–Schwarz；右等式由区间 \([(f_k-d)/g_k,(f_k+d)/g_k]\) 有共同交点当且仅当两两相交。达界的两模支持向量取两幅度平方 \(g_l/(g_k+g_l),g_k/(g_k+g_l)\)，一条向量的第二坐标翻号；再回到 \(x,y\) 各自归一即可。因此所有零跨元探头非负当且仅当 \(Sd^2\le1\)，不等式失败的两模对能给严格负。此式可用有理数比较：对每对先把两个无根平方项移至左边，若左边正再平方与交叉项的平方比。

若中心 \(m=1\)，令 \(P_*=\max p_k\)。选 \(\eta=1\) 得 \(d^2\le\max p_kq_k\)。当 \(P_*\le1/2\)，有 \(S\le1/(1-P_*)\)，所以 \(Sd^2\le P_*<1\)；当 \(P_*>1/2\)，其余 \(p_k\le1-P_*\)，有 \(S\le P_* /(1-P_*)+(1-P_*)/P_*\)，且 \(\max p_kq_k=P_*(1-P_*)\)，故 \(Sd^2\le P_*^2+(1-P_*)^2<1\)。两边探头有非零活部分则严格正。对 \(m=n-1\)，取投影的全体粒子–空穴对偶（核 \(I-K\)，跨元仍零），活配额转为 1，协方差不变。因此 \(n\le3\) 无中心负例。中心并非多余：\(p=(9/10,1/10,9/10)\)，探头 \((1,1,0),(1,-1,0)\) 各归一，配额 1，原跨元零但协方差 \(-927/26569\)。

## 5. 四活模中心负例和复验

取 \(p=(9/10,1/10,900/901,1/901)\)，\(t=\sqrt{pq}=(3/10,3/10,30/901,30/901)\)。两侧各 4 点，以 \(x=(0,5,3,18),y=(0,-6,-4,941/60)\) 归一为两侧正交坐标系第一行；其余行取任意正交补。将 \(\operatorname{diag}(p),\operatorname{diag}(q),\operatorname{diag}(t)\) 分别施以两侧对应基变换，得到 rank 4 投影核。中心为 2，\(\sum t_kx_ky_k=0\)，条件协方差为
\[
 -29744024060306025/18423681927668701715306\ \simeq -1.6144452\,10^{-6}.
\]
严格负号用 §2 精确系数与实际 8 点 rank 4 主子式枚举两条不同计算路径核验。主子式路线以有理正交未归一行表示，行范数平方在行列式外相除。总计 37 个有理主子式对照、400 个中心端点精确证书、34 个弱斜率或非零跨斜率的方差例。数值例不用于证明绝对阈值。

A146：独立模块文件名 dpp_quota_sign.py（Python 标准库）。probe_covariance 返回条件协方差、配额质量、方差、原跨元平方及一阶分子；endpoint_bad_pair 在活配额 1 时对任意有理活谱精确判断是否有坏对。主脚本 t-mathematics-2026-623-dpp-quota-sign-check.py 只导入该模块。A146 最小正例：p=(1/2,1/2)、t 同、x=(1,1)、y=(1,-1)、m=1；最小离心反控见 §4，中心首个维数反控见本节。实有理接口非复数或数值谱求解器；理论是复 Hermitian。剔除确定模时，须减确定配额，并按两探头活分量的范数平方之积恢复协方差。

先行工作：Hough–Krishnapur–Peres–Virág，Determinantal Processes and Independence，https://arxiv.org/abs/math/0503110（谱 Bernoulli 分解和 DPP 投影背景）；Barthelmé–Amblard–Tremblay，Asymptotic Equivalence of Fixed-size and Varying-size Determinantal Point Processes，https://arxiv.org/abs/1803.01576（固定总基数与变基数、鞍点包含概率）。一般固定总数鞍点技术不是本稿新增；这里是一个部分配额的异侧精细余项、端点全探头判别与严格有限反控。未覆盖多色配额、非零原跨元的符号、整体正关联、方差阈值的最优值。
