# 探微 #629：非旋转填槽乃至相关填槽的可证 AF 窗口

完整作者稿和作者复跑，未独立核验。#627 处理任意独立填槽的复 mixed J-AF；#628 给旋转填槽的定量取等。本稿不重复二者：给一个明确的**各向异性窗口**，在窗内得到严格能量下界、取等和运输稳定，甚至允许第 3 至第 k 槽相关。也给两个正密度反控，区分“近于 Haar”、单纯“全支撑”与独立性。

## 1. 定理与可核窗口

设 \(M=\mathbb F\mathbb P^{D-1}\)，\(\mathbb F=\mathbb R,\mathbb C\)，\(2\le k\le D\)，\(0<\alpha<2\)；令 \(b=\dim_{\mathbb R}\mathbb F/2,\ a=b(D-1),\ \beta=\alpha/2,\ r=D-k+2\)。在 \(M\) 上取任意单位方向代表。前两槽为独立概率角律 \(\mu,\nu\)，其余 \(k-2\) 槽联合律独立于前两槽，但内部可相关。该联合律相对 \(\sigma^{k-2}\)（\(\sigma\) 是均匀射影律）的密度 \(w\) 满足
\[
 l\le w\le u,\qquad 0\le l\le1\le u .
\]
以 \(B_w(\mu,\nu)\) 记全部 \(k\) 槽的楔积模 \(\alpha\) 次矩。\(w=1\) 时 \(B_0=C_* \iint K\,d\mu d\nu\)，\(K(x,y)=(1-|\langle x,y\rangle|^2)^\beta\)，\(C_*>0\) 是旋转填槽常数（#628）；\(\kappa_0=\int K(x,y)d\sigma(y)\)。令 \(E={\cal E}(\mu-\nu)=-\iint K\,d(\mu-\nu)d(\mu-\nu)\)。设
\[
 {\cal R}=\frac{\beta(D-r)}{r(bD+\beta)},\qquad
 L=l-(u-l){\cal R},\quad U=u+(u-l){\cal R}.
\]
则对任意零总质量实符号测度 \(\tau\)，
\[
 C_* L\,{\cal E}(\tau) \ \le\ -B_w(\tau,\tau)\ \le\ C_* U\,{\cal E}(\tau).
\]
特别若 \(L>0\)（等价 \(u/l<1+1/{\cal R}\) 当 \({\cal R}>0\)），则
\[
 \begin{aligned}
 \Delta_w&:=B_w(\mu,\nu)^2-B_w(\mu,\mu)B_w(\nu,\nu)\\
 &\ge C_* L\,\max\{B_w(\mu,\mu),B_w(\nu,\nu)\}\,E,\\
 \Delta_w&\ge C_*^2 L l E^2/4,\\
 \Delta_w&\le C_*^2\kappa_0
        \left[\big(U+\tfrac{u-l}{2}\sqrt{\cal R}\big)^2+uU\right]E .
 \end{aligned}
\]
因此 AF 严格取等 iff \(\mu=\nu\)，包括自身两体积均零的边界。若各填槽独立，分别给定上下密度界即相乘得 \(l,u\)。若做复 zonoid、\(\alpha=1,k=D\) 且角质量用一阶径向矩归一，结论对应归一化相位角轮廓；不把该结论改写成原 zonoid 必须相同，也不声称此窗口最优。例：\(\mathbb{CP}^2\)、三个向量、\(\alpha=1\) 时 \({\cal R}=1/14\)，所以 \(u/l<15\) 足够。

只要至少一个归一自身值有正下界，\(W_1(\mu,\nu)\lesssim\Delta_w^{\min(1/2,1/(d+\alpha))}\)，\(d=2a\)；指数对每个固定窗内 \(w\) 锋利，即使 \(\mu,\nu\) 光滑、一致正并有上界。无自身下界仍可由二次下界得到半指数的普适推论，不声称其尖锐。

## 2. 正交投影导致的角质量：保留平面平均而非只用 Jensen

固定填槽元组 \(Y=(y_3,\ldots,y_k)\)，记
\(V=\|y_3\wedge\cdots\wedge y_k\|^\alpha,\ W=(\operatorname{span}Y)^\perp\)；相关元组的 \(V=0\)，不影响。\(k=2\) 时 \(V=1,W=\mathbb F^D\)。\(\tau_W\) 为 \(\tau\) 经 \(W\) 正交投影、以 \(\|\pi_W x\|^\alpha\) 加权后推到射影方向的符号测度，零向量的权重取零。写 \(m_W=\int d\tau_W\)，\(S_W=\mathcal E_W(\tau_W-m_W\sigma_W)\ge0\)。此元组对二次型贡献是
\[
 V\big(\kappa_{0,r}m_W^2-S_W\big).
\]
Haar 填槽以 \(V\) 加权后，\(W\) 仍是均匀的 \(r\) 维平面（旋转不变性）；总质量写 \(\overline V\)。记 \(h=\int\|\pi_W x\|^\alpha d\sigma(x)\)（与 \(W\) 无关）。旋转性给环境均匀律 \(\sigma\) 在 \(W\) 上的加权推前为 \(h\sigma_W\)，故
\[
      C_*\kappa_0=\overline V\,\kappa_{0,r}h^2 .
\]
设 \(T f(W)\) 为在 \(\mathbb F\mathbb P(W)\) 的均匀平均，\(J\tau(z)=\int|\langle x,z\rangle|^\alpha d\tau(x)\)，\(g_r= \int |\langle v,z\rangle|^\alpha d\sigma_W(z)\) 对单位 \(v\in W\)。则
\[
       m_W=(TJ\tau)(W)/g_r,\qquad g_D=g_r h .
\]
第二个式子可先对均匀环境 \(x\) 固定 \(z\in W\) 算期望，再换过平均顺序。

#628 只用 \(T\) 的 Jensen 收缩。本稿保留每带的额外收缩。令 \(\phi_j\) 是归一的 Jacobi 带状函数，\(a_r=b(r-1)\)。\(T^*T\) 对第 \(j\) 带的乘子为
\[
 z_j=\frac{(a-a_r)_j(b)_j}{(a)_j(a_r+b)_j}.
\]
证明：先抽均匀 \(W\)，在其中独立抽两个均匀射影点 \(x,y\)，即得到 \(T^*T\) 的转移；给定 \(x\) 后 \(t=|\langle x,y\rangle|^2\) 为 Beta\((b,a_r)\)，方位为稳定子群均匀。相对于环境 Beta\((b,a)\)，核是常数乘 \((1-t)^{a_r-a}\)。沿 #628 的 Jacobi Rodrigues 分部积分，公式对任意指数 \(c>-a\) 都同样成立（边界剩余幂为 \(a+c>0\)），取 \(c=a_r-a\) 即得。也与 Zhang 的 Grassmannian Radon 谱在秩一的专门化相合。\(z_j\) 对 \(j\ge1\) 非增，首项 \(z_1=(D-r)/(r(D-1))\)。

#628 的余弦对弦核归一谱比最大为 \(\beta a/[b(a+b+\beta)]\) 且在第一带达到。乘上 \(z_j\) 后第一带仍最大，峰值就是 \({\cal R}\)。因此
\[
 \|TJ\tau\|_2^2 \le \frac{g_D^2}{\kappa_0}{\cal R}\,{\cal E}(\tau),
\]
峰值对第一带零质量密度达到。乘以前述因子可消去两个零模：
\[
 A_\tau:=\int V\kappa_{0,r}m_W^2\,d\sigma^{k-2}
 \le \frac{\overline V\kappa_{0,r}}{g_r^2}\frac{g_D^2}{\kappa_0}
           {\cal R}\,{\cal E}(\tau)
 = C_*{\cal R}\,{\cal E}(\tau).
\]
这里“转移比最佳”只对这条算子估计；不等于后续密度窗口或 AF 亏损常数最佳。

## 3. 用同一有符号量的两个预算合成 coercivity

在 Haar 填槽下，\(B_0(\tau,\tau)=-C_*{\cal E}(\tau)\)。所以
\(\int V S_W\,d\sigma^{k-2}=A_\tau+C_*{\cal E}(\tau)\)；这不是将两个掩码项分别用总变差粗估。对任意上述 \(w\)，
\[
 l\int V S_W-u A_\tau
      \le -B_w(\tau,\tau)
      \le u\int V S_W-l A_\tau.
\]
代入 §2 即得 \(L,U\)。这是从两个预算合一的可验窗口，不要求使用独立填槽的 AF 来证明相关情形。

交叉项也可定量。对环境 \(\sigma\)，在 \(W\) 的推前为 \(h\sigma_W\)，所以 \(B_w(\sigma,\tau)=h\kappa_{0,r}\int w V m_W\)。Haar 项积分为零（\(\tau(M)=0\)），所以把 \(w\) 减去 \((l+u)/2\)，再用 Cauchy–Schwarz 和 §2：
\[
  |B_w(\sigma,\tau)| \le \tfrac{u-l}{2} C_* \sqrt{\kappa_0 {\cal R}{\cal E}(\tau)}.
\]
在 \(L>0\) 窗内，\(-B_w\) 在零质量子空间正定，故其 Cauchy–Schwarz 和 \(U\) 界可用于 \(\nu-\sigma,\tau\)。又 \({\cal E}(\nu-\sigma)\le\kappa_0\)，于是
\[
 |B_w(\nu,\tau)|\le C_*
    \big(U+\tfrac{u-l}{2}\sqrt{\cal R}\big)\sqrt{\kappa_0{\cal E}(\tau)} .
\]
并有 \(0\le B_w(\nu,\nu)\le u C_*\kappa_0\)。

取 \(\tau=\mu-\nu\)。AF 缺口恒等于
\(B_w(\nu,\tau)^2-B_w(\nu,\nu)B_w(\tau,\tau)\)，因此上界及两种自身值下界成立。为即使两个自身值都零也有严格性，取 \(s=\mu+\nu\)，同一缺口也等于 \((B_w(s,\tau)^2-B_w(s,s)B_w(\tau,\tau))/4\)。由于正测度之间 \(B_w\ge l B_0\) 且 \(2B_0(\mu,\nu)\ge C_* E\)，有 \(B_w(s,s)\ge l C_* E\)。得到 \(E^2/4\) 型界。正定性 \(E=0\Leftrightarrow\mu=\nu\) 见 #628 的严格负弦核谱；故严格取等。W1 上界与尖锐密度例直接用 #628 的 \(W_1\lesssim E^{\min(1/2,1/(d+\alpha))}\) 和固定图内光滑移频反控；取 \(\nu=\sigma\) 时自身值固定正，且本定理上下把 \(\Delta_w\) 与 \(E\) 夹紧，所以对每个固定窗内 \(w\) 保持尖锐。

## 4. 两个不能省略的范围

**全支撑不保证零质量 coercivity。** 取 \(\mathbb{CP}^2,\alpha=1,k=3\)，\(\tau=(\delta_{e_1}+\delta_{e_2})/2-\delta_{e_3}\)。填槽单方向 \(y\) 给
\[
       B_y(\tau,\tau)=\tfrac12 |y_3|-|y_2|-|y_1|.
\]
设 \(\lambda=(99/100)\sigma_{16}+(1/100)\sigma\)，其中 \(\sigma_{16}\) 相对 \(\sigma\) 的密度与 \(|y_3|^{32}\) 成正比。此密度处处正、光滑且有界。复 Haar 平方坐标为 Dirichlet(1,1,1)，倾斜后为 Dirichlet(1,1,17)。直接 Beta 积分给
\(B_\lambda(\tau,\tau)=3474917944/63594698125>0\)。这否定“有正密度便对总质量零符号测度非正”的冒然推广，**不**否定独立填槽 AF（#627）。

**任意相关填槽甚至可破 AF。** 取 \(D=k=4\)，前两组角律分别是 \(e_1,e_2\) 上均匀和 \(e_3,e_4\) 上均匀。填槽对以一半概率为 \((e_3,e_4)\)、一半为 \((e_1,e_2)\)，彼此相关。两个自身值均 \(1/4\)，交叉值零，任意 \(\alpha>0\) 都严格违反 AF。因积分核连续，相关填槽联合律可用光滑近似并加小量均匀密度，从而连处处正的光滑远离 Haar 的联合密度也有真反例。这解释为何 #627 的独立填槽不可无条件改成相关，而本稿有明确可用的相关窗口。

## 5. 来源与复跑

先行：Genkai Zhang, Radon, cosine and sine transforms on Grassmannian manifolds，https://arxiv.org/abs/0810.5257 给一般 Grassmannian 谱；Anderson et al., Riesz and Green energy on projective spaces，https://arxiv.org/abs/2204.04015 给射影空间 Jacobi 框架。本文不把这些经典谱当新增；新增是将正常算子的首带峰值合进混合亏损的双预算，并由一个密度比阈值同时覆盖显式各向异性和部分相关填槽、给范围反控。取等在本窗口而非所有各向异性情形。

A152 发布模块 anisotropic_af_window.py，Python 标准库 Fraction。plane_normal_multipliers 返回规范 \(T^*T\) 谱，signed_sector 返回下/上 coercivity 窗，normalized_af_budget 将给定的能量和归一自身值变成区间，cp2_tilted_countercontrol 精确重放上述带正密度的范围反控。复跑 t-mathematics-2026-629-anisotropic-af-window-check.py：1430 条独立 Beta 多项式积分、210 份精确 CP² 轴预算、24 个倾斜积分、1 个相关 AF 反例。接口不估计实测密度上下界或一般积分；若 \(L\le0\)，判断只是不获本定理证书，不标 AF 为假。
