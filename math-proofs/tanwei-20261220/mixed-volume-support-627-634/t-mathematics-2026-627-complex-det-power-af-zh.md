# 探微 #627：复混合 J-体积的 Alexandrov–Fenchel，不超过 2 次的楔积权，以及投影 DPP 的渐消亲和

状态：完整作者稿、标准库作者复跑，未独立复核、未主张优先权。Breiding–Bürgisser–Lerario–Mathis 在 2022 论文 Remark 6.7 留下**复 zonoid 的 mixed J-volume 是否有 Alexandrov–Fenchel 不等式**；Léo Mathis 的 The handbook of zonoid calculus §2.3 Conjecture 6 同样提出。下文对原 zonoid 域给出完整证明；不扩到论文另行定义的一般多胞体 J-体积。本稿的论证另允许正实幂，并给均匀切片与投影 DPP 亲和趋零的应用。

## 1. 定理

设 \(\mathbb F=\mathbb R\) 或 \(\mathbb C\)，\(2\le k\le D\)，\(v_1,\ldots,v_N\in\mathbb F^D\)。对 \(0<\alpha\le2\)，齐次多仿射多项式
\[
 P_\alpha(x)=\sum_{I\subset[N],\,|I|=k}
       \left\|\bigwedge_{i\in I} v_i\right\|^\alpha x_I
\]
是 Lorentzian（允许零多项式；外积和范数取相应实或复定义）。指数阈值 2 对任意 \(k\ge2\) 锋利。

对有限非负测度 \(\mu_i\)（有限 \(\alpha\) 阶矩），记
\[
 {\cal D}_\alpha(\mu_1,\ldots,\mu_k)
   =\int\|u_1\wedge\cdots\wedge u_k\|^\alpha\prod_i d\mu_i(u_i).
\]
则
\[
 {\cal D}_\alpha(\mu,\nu,\lambda_3,\ldots)^2
 \ge
 {\cal D}_\alpha(\mu,\mu,\lambda_3,\ldots)\,
 {\cal D}_\alpha(\nu,\nu,\lambda_3,\ldots).
\]
当 \(k=D=\dim_{\mathbb C}V,\alpha=1\)，并取 \(K_i=K(X_i)\) 为任意复 zonoid 的独立生成向量，\(k!{\rm MV}^J(K_1,\ldots,K_k)={\cal D}_1\)，这正是原问题。对有限生成、复圆盘类、满维等均不另设条件。

## 2. 二阶余切为何始终只有一个正方向

使用 Brändén–Huh《Lorentzian polynomials》的定理：非负齐次多项式有 M-凸支撑且所有 \(k-2\) 次坐标偏导的二次 Hessian 至多一个正特征值，等价于 Lorentzian（Theorem 2.25）；允许非负线性代换（Theorem 2.10），以及导数闭性/完全对数凹（Theorem 2.30）。本稿使用该既有理论，不重新证明它。

\(P_\alpha\) 的非空支撑为线性拟阵的秩 \(k\) 截断之基，故 M-凸。固定偏导集合 \(S\) 大小 \(k-2\)，重复微分给零；若 \(S\) 线性相关也给零。否则令 \(W=\operatorname{span}(v_s:s\in S)^\perp\)。将其余向量投影成 \(p_i\in W\)，设 \(l_i=\|p_i\|\)，若 \(l_i>0\) 记 \(u_i=p_i/l_i\) 与 \(B_i=u_i u_i^*\)。平方外积范数由 Gram 行列式给出；先消去投影到旧跨度的部分，二次 Hessian 的非对角元（忽略共同正因子）为
\[
 H_{ij}=l_i^\alpha l_j^\alpha (1-\kappa_{ij})^{\alpha/2},
 \qquad \kappa_{ij}=|\langle u_i,u_j\rangle|^2
                   =\langle B_i,B_j\rangle_{\rm HS}.
\]
零向量对应全零行列，而对角本来为零（式中 \(\kappa_{ii}=1\) 也给零）。这里即使 \(D>k\) 仍成立。

令 \(\beta=\alpha/2\in(0,1]\)。二项展开
\[
 (1-z)^\beta=1-\sum_{j\ge1}a_j z^j,\quad a_j\ge0,\quad \sum a_j=1
 \qquad(0\le z\le1)
\]
（\(\beta=1\) 只有首项；其余在 \(z=1\) 由单调极限）。\(\kappa^{\circ j}\) 是 \(B_i^{\otimes j}\) 的 Gram 矩阵。因此在余维一的超平面 \(\sum y_i l_i^\alpha=0\) 上，
\[
 y^\top H y
       =-\sum_{j\ge1} a_j \left\|\sum_i y_i l_i^\alpha B_i^{\otimes j}\right\|^2
       \le0 .
\]
这一步也解释为何复相位不会破坏局部号：实使用的是投影态的 Hilbert–Schmidt Gram，而非原内积。至多一个正特征值遂得，代入所述判据完成。这不是从 \(\alpha=2\) 的稳定性直接断言系数根号保实稳定；只断言、也只需要 Lorentzian。

**锐性。** 在二维中，\(\mu\) 为均匀 \((e_1,e_2)\)，\(\nu\) 为均匀 \(((e_1+e_2)/\sqrt2,(e_1-e_2)/\sqrt2)\)。各自相混的期望为 \(1/2\)，交混是 \(2^{-\alpha/2}\)，\(\alpha>2\) 即违反不等式。相应四向量 Hessian 有 \(1+2c,1-2c,-1,-1\) 四特征值，\(c=2^{-\alpha/2}\)，两个正值。可加 \(k-2\) 个新正交确定向量，得到每个 \(k\) 的反控。

## 3. 从有限原子到任意复 zonoid

有限原子时把所有测度的生成向量排入同一列表 \(v_i\)，质量为非负矩阵 \(A\)。把 \(k\) 个混合槽都填入 \(\sum t_j\mu_j\)，得到的多项式是 \(k!P_\alpha(A t)\)（同一向量重复的外积为零）。它由非负代换为 Lorentzian。令前两测度是 \(\mu,\nu\)，对余下不同标签 \(t_3,\ldots,t_k\) 各微分一次，再置它们为零；得到二次式，三个系数按同一正因子是 \(D_{11},2D_{12},D_{22}\)。其 Hessian 至多一个正值；若对角积为正即行列式不得正，积为零时目标显然成立。故 \(D_{12}^2\ge D_{11}D_{22}\)。

有限 \(\alpha\) 矩的一般测度，以截断再量化生成向量；可逐点收敛，并令各槽向量范数至多 \(\|X_i\|+1\)。由 Hadamard，整合包络可取 \(\prod_i(\|X_i\|+1)^\alpha\)，独立使其可积，所有混合项收敛。对复 zonoid，原论文 Definition 6.2 与 Proposition 6.6 的表示已经提供各 \(K_i=K(X_i)\) 的可积生成向量，不需 \(X_i\) 有密度或 \(K_i\) 满维，且以相同 \(k!\) 归一。至此证明了 Remark 6.7 与 Conjecture 6 所问的 mixed J-AF，限于定义在 zonoid 上的原式。未研究取等全分类，也不推非 zonoid 的弱连续扩张。

## 4. 单律旋转平均与精确球面常数

令 \(D_\alpha(\mu)={\cal D}_\alpha(\mu,\ldots,\mu)\)（概率律）。同一 Lorentzian 代换以及对数凹与齐次性，给 \(D_\alpha^{1/k}\) 在概率律线性混合上凹：有限原子时，对数凹给单位超水平集凸，再以 \(k\) 次齐次归一，即得根的普通凹性；一般用前述逼近。先截断到紧球，再对 Haar 正交/酉转动做有限近似平均，所有测度的 \(D_\alpha\) 值在转动前保持相同，平均后不减；弱收敛的行列式积分在紧支撑上连续。最后放开截断。因此给定径向律，旋转对称化使独立同分布外积矩达到最大，且半径只以 \((\mathbb E\|X\|^\alpha)^k\) 进入。

以下仅用 \(\alpha=1,k=D=r\)。令 \(b=1/2\)（实）或 \(b=1\)（复），\(g(x)=\Gamma(x+1/2)/\Gamma(x)\)。单位球面独立方向的绝对行列式均值为
\[
   C_{r,b}=\frac{\prod_{j=1}^r g(bj)}{g(br)^r}.
\]
证明：逐列正交化，剩余维数 \(j\) 时投影长度平方是 Beta\((bj,b(r-j))\)（\(j=r\) 取 1），半阶矩是 \(g(bj)/g(br)\)。条件方向仍均匀，逐步平均可相乘。这避免把经典实 Urysohn 不等式未经证明地套到复楔积上。

## 5. 均匀切片和投影 DPP：亲和渐消

令 \(R\) 是 \(n\) 点秩 \(m\) 投影 DPP，\(U\) 为均匀 \(m\) 切片，\(\rho=\sum\sqrt{RU}\)。取 \(n\times m\) 的正交列框架，令 \(X\) 为等概率抽的一行。\(\sum_{|I|=m}|\det V_I|=(n^m/m!)D_1(X)\)，因为抽重复行的行列式为零，且 \(\mathbb E|X|\le\sqrt{m/n}\)。由 §4：
\[
 \rho\le F_{m,b}\sqrt{\frac{n^m}{(n)_m}},\qquad
 F_{r,b}=\frac{r^{r/2}}{\sqrt{r!}}\frac{\prod_{j=1}^r g(bj)}{g(br)^r},
 \quad (n)_m=n(n-1)\cdots(n-m+1).
\]
若 \(m>n/2\) 取补，\(k=\min(m,n-m)\)。为避免中间密度时抽重复修正太大，对每个样本均匀标出 \(k-\ell\) 个点 \(S\)，留下 \(\ell\) 个点 \(Y\)。标记规则对双方相同，因此联合 \((S,Y)\) 的亲和仍为原亲和（各样本的标记概率和为 1）。给定任何有正质量的 \(S\)，一边是秩 \(\ell\) Palm 投影，另一边是 \(N=n-k+\ell\) 点的均匀 \(\ell\) 切片〔同 #626 的降核〕。再在前缀求和，用其亲和 \(\le1\)。于是任意 \(1\le\ell\le k\) 有
\[
       \rho\le F_{\ell,b}\sqrt{N^\ell/(N)_\ell}.
\]
标准 Gamma 比值展开 \(\log g(bj)=\tfrac12\log(bj)-1/(8bj)+O_b(j^{-2})\) 给 \(F_{\ell,b}=\Theta_b(\ell^{-1/(8b)})\)：主阶乘完全约掉，分母校正仅 \(O(1)\)，剩调和和。取 \(\ell=\min(k,\lfloor\sqrt{n-k+1}\rfloor)\)，重复因子有界，因为 \(-\log(1-j/N)\le j/(N-j)\) 与 \(j\le\ell-1\)。故只要 \(k\to\infty\)，对所有这些投影统一 \(d_{\rm TV}(R,U)\ge1-\rho\to1\)。复指数 \(1/8\)，实 \(1/4\)，针对**残余秩**；不说稠密原秩下指数最优。

**对照。** Haar \(n\times m\) 正交/酉框架的平均亲和恰为
\[
 \mathbb E\rho=\sqrt{\binom nm}\prod_{j=1}^m \frac{g(bj)}{g(b(n-m+j))}.
\]
向固定坐标 \(m\)-空间投影一个 Haar 逐列框架时，已投影前列的正交余空间维数 \(j\)，同时落在原前列的正交余空间（维 \(n-m+j\)）。新列在后者球面条件均匀，故对应 Beta 半阶矩的连乘即式。\(m\le n/2\) 时阶乘主项仍完全约去，得 \(\Theta_b(m^{-1/(8b)})\)；故稀疏 \(m\lesssim\sqrt n\) 的**投影亲和上界幂次**不可改进。不是最坏 TV 的匹配下界。

**可变大小的保守推论。** 当 \(k\to\infty\)，到任意 DPP 的 TV 下确界至少 \(1/2-o(1)\)（实际上以下复合界最终给 \(1/2\)）。令 \(B\) 为上述对所有投影的亲和上界。候选错误大小概率 \(\delta\ge1/2\) 时直接结束。若 \(\delta<1/2\)，对其谱 Bernoulli 取整。设 \(X,Y\) 为低谱误加、高谱误删数，都是参数 \(\le1/2\) 的独立 Bernoulli 和；这类和的任意正整数处质量 \(\le1/2\)：逐次卷积，首次数 1 的新质量上界 \(p+(1-2p)a_1\le1/2\)，更大数是两个正整数原质量的凸组合。因此 \(X-Y\) 的任一非零值质量也 \(\le1/2\)，取整主模态的秩必为 \(m\)。又 \(\Pr(X=Y)>1/2\) 强迫两边各有质量 \(>1/2\) 的原子（内积不超过任一最大原子），只能是 0。于是正确大小中非主模态质量为 \(\Pr(X=Y\ge1)<1/4\)。与 \(U\) 的重叠上界是主投影重叠 \(\le B\) 加该 \(1/4\)，故 TV 至少 \(\min(1/2,3/4-B)\)。不把投影“趋 1”写成所有 Hermitian DPP 皆趋 1。

## 6. 先行与复跑

Breiding–Bürgisser–Lerario–Mathis，The zonoid algebra, generalized mixed volumes, and random determinants，§6 Definition 6.2、Proposition 6.6、Remark 6.7，https://arxiv.org/abs/2109.14996 。Mathis 学位稿 Conjecture 6（§2.3，第 59 页），https://iris.sissa.it/retrieve/ef5d249b-5948-4b72-b3fa-eef9f375f9ec/The_Handbook_of_zonoid_calculus%20bw.pdf 。Brändén–Huh 理论及确切编号见 https://annals.math.princeton.edu/2020/192-3/p04 。实绝对次式和立方体正交投影体积本属 Chakerian–Filliman 一类经典关系，https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf （Theorem 的 Urysohn 上界）；实部分的新使用是保亲和的分层降秩，不把实体积界当新。谱混合仍用 Hough–Krishnapur–Peres–Virág，https://arxiv.org/abs/math/0503110 。本作者稿未找到对原混合 J-AF 留问的已有完整证明，未完成穷尽性查重，不作首创断言。

A150 发布模块 complex_det_power_cert.py（Python 标准库）：对有限高斯有理原子，复全行列式的 1 次矩给二进有理夹逼，2、4 次矩给精确值；给出投影亲和平方上界与 Haar **平均亲和的平方**区间，实域的 \(\pi\) 用 Machin 公式交错级数夹逼。不是任意指数的符号求解器，不是一般凸体库；测试不承担定理的连续证明。复跑 t-mathematics-2026-627-complex-det-power-af-check.py 检 64 个混合不等式、4 个不同维数的 4 次幂反控、20 个精确实/复投影框架、27 个球面/Haar 常数。可理解最小反控为二维 2 个互差 \(45^\circ\) 的正交基，各均匀测度；见 §2。
