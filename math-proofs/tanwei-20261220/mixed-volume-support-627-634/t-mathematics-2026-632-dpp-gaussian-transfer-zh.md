# 探微 #632：均匀内切片到任意 Hermitian DPP 的 TV 距离一致趋 1

完整作者稿与作者复跑，未独立核验。#626 给固定正间隔，#627 对投影 DPP 证明亲和趋零、对可变基数一般 DPP 只得到约 \(1/2\) 的 TV 下界。本文给后者完整的统一趋 1 定理，使用一个适用于**任意指定大小目标分布**的转移引理。不是对条件 \(k\)-DPP 的结论，不主张收敛率最优。

## 1. 陈述

底集 \([n]\)，\(P_K\) 为任意 Hermitian 收缩 \(0\preceq K\preceq I\) 定义的 DPP，允许实或复、端点谱、原子数量可变。设目标分布 \(\nu\) 支撑在 \(m\) 元集合上，令
\[
 \rho(P,\nu)=\sum_S\sqrt{P(S)\nu(S)},\quad
 {\rm ov}(P,\nu)=\sum_S\min(P(S),\nu(S))=1-d_{\rm TV}(P,\nu),
 \quad
 \beta=\sup_{\operatorname{rank}P=m,\ P^2=P=P^*}\rho(P_P,\nu).
\]
符号 \(P_P\) 指投影 \(P\) 的 DPP 分布；若原核为实，\(\beta\) 仍对**复**投影取上界。任意已证的复投影亲和上界也可代替 \(\beta\)。写
\[
 v=\operatorname{tr}(K(I-K)),\qquad
 \mu=\sum_{i=1}^n\min(\lambda_i,1-\lambda_i),\qquad p_m=\Pr_{P_K}(|X|=m).
\]
有 \(v\le\mu\le2v\)。转移结论为
\[
 \rho(P_K,\nu)\le \min\{\sqrt{p_m},\,\sqrt2 e^{4+8\mu}\beta\},
 \qquad
 {\rm ov}(P_K,\nu)\le \min\{p_m,\,\sqrt2 e^{4+8\mu}\beta\}. \tag{1}
\]
因此只要一列固定样本量目标对复投影普遍亲和 \(\beta\to0\)，其到**全部** Hermitian DPP 的最小 TV 亦趋 1。更具体地，亲和统一 \(O((\log(1/\beta))^{-1/4})\)，重叠统一 \(O((\log(1/\beta))^{-1/2})\)（\(\beta\to0\)）。跨序列不要求任何既定的谱或特征基。

取 \(\nu=U_{n,m}\) 为均匀 \(m\)-切片、\(k=\min(m,n-m)\)。#627 的复投影上界在下文重列，给 \(\beta=O(k^{-1/16})\)，因此
\[
 \sup_{0\preceq K\preceq I}\rho(P_K,U_{n,m})=O((\log(k+1))^{-1/4}),\qquad
 \inf_{0\preceq K\preceq I}d_{\rm TV}(P_K,U_{n,m})
 \ge 1-O((\log(k+1))^{-1/2}). \tag{2}
\]
渐近窗口只需 \(k\to\infty\)。不能把同一陈述套给条件固定大小的 DPP：\(K=pI\) 本身在给定 \(|X|=m\) 后正好产生 \(U_{n,m}\)。对单点切片也有精确均匀秩一投影，故不能删掉内切片增长条件。

## 2. 高谱骨架上的复高斯图

先设所有谱 \(\lambda_i\) 在 \((0,1)\)。选择模态的高谱集合 \(H\)（收 \(\lambda>1/2\)，不收 \(\lambda<1/2\)，平手任意定），低谱 \(L=H^c\)，高谱数 \(r\)。若 \(m<r\)，把样本及目标都取补，核变 \(I-K\)、\(H\) 换为 \(L\)，则新 \(m\ge r\)；不改变亲和、重叠及 \(\mu\)、\(v\) 与复投影类（取补变核可直接用包含排除与 \(\det(I-K)_S\)）。设 \(d=m-r\ge0\)，\(U\) 是 \(K\) 的酉特征基，令
\[
 a_i=(1-\lambda_i)/\lambda_i,\ i\in H,\quad b_j=\lambda_j/(1-\lambda_j),\ j\in L,\quad
 a=\sum_Ha_i,\ b=\sum_Lb_j,\quad p_0=\prod_H\lambda_i\prod_L(1-\lambda_j).
\]
\(p_0\) 是谱 Bernoulli 模态质量。谱混合与 Cauchy–Binet（或 Janossy 行列式）给对于 \(|S|=m\)
\[
 P_K(S)=p_0\sum_{|J|=m} w_J|\det U_{S,J}|^2,\quad
 w_J=\prod_{i\in H\setminus J}a_i\prod_{j\in L\cap J}b_j . \tag{3}
\]

构造 \(n\times m\) 随机矩阵 \(V(z)\)，前 \(r\) 列由 \(H\) 编号，末 \(d\) 列为新添。高行的前 \(r\) 列为单位置单位矩阵，余列为 0。低行 \(j\) 的高列 \(i\) 是 \(zR\sqrt{b_ja_i}\,G_{ji}\)，其它列是 \(zR\sqrt{b_j}\,G_{ji}\)；\(R>0\)，复高斯 \(G\) 独立、圆对称、\(\mathbb E|G|^2=1\)。设
\[
 D_S(z)=\det[(U V(z))_S]=\sum_{q=0}^m z^q F_{S,q}(G).
\]
每个 \(F_{S,q}\) 是次数 \(q\) 的齐次全纯多项式。用 \(J\) 的行选择展开 Cauchy–Binet：保留高行的单位位点全部锁定；低行选择 \(q=|J\cap L|\)，对应的剩余列正是漏掉的高列加上末 \(d\) 列。因此 \(\det V(z)_J\) 是（符号不重要）\(z^q R^q\sqrt{w_J}\) 乘 \(q\times q\) 复高斯次式。两个不同 \(J\) 在同一个 \(q\) 时，若其低行集不同或余列集不同，其行列式单项式在至少一个独立高斯变量出现次数上不同；正交性来自 \(\mathbb E G^u\overline G^w=\mathbf1_{u=w}u!\)。单个次式有 \(q!\) 个彼此正交的排列单项式。因而
\[
 \mathbb E|F_{S,q}|^2=q!R^{2q}\sum_{|J|=m,\ |J\cap L|=q}w_J|\det U_{S,J}|^2. \tag{4}
\]
这不是把谱混合分成大量投影分别上估。高斯图先把每个交换阶的许多小谱项合成**一个**正交多项式，再允许所有阶数同时转移。

## 3. 绝对高斯图预算：对任意固定大小目标

对任意齐次 \(q\) 次复高斯全纯多项式 \(F\)，写作对称张量 \(T\) 的收缩，有 \(\|F\|_2^2=q!\|T\|_{\rm HS}^2\)；这是直接用上述独立高斯单项式正交，按多重指数数对称重复。平方多项式对应 \({\rm Sym}(T\otimes T)\)，对称化是正交投影，所以
\[
 \|F\|_4^4=(2q)!\|{\rm Sym}(T\otimes T)\|_{\rm HS}^2
 \le \binom{2q}{q}\|F\|_2^4\le4^q\|F\|_2^4 .
\]
Hölder 插值 \(\|F\|_2\le\|F\|_1^{1/3}\|F\|_4^{2/3}\) 给 \(\|F\|_2\le2^q\|F\|_1\)，零多项式也成立。由 (3)–(4) 和 \(\sqrt{\sum u_q^2}\le\sum|u_q|\)，
\[
 \sqrt{P_K(S)}
 \le \sqrt{p_0}\sum_{q=0}^m \frac{2^q}{\sqrt{q!}R^q}\,
            \mathbb E|F_{S,q}|.
\]
单位圆 Fourier 提取给 \(\mathbb E|F_{S,q}|\le\int_0^{2\pi}\mathbb E|D_S(e^{it})|\,dt/(2\pi)\)。对于每张方形次式表（此处每个图点的 \(n\times m\) 框架），
\[
 \sum_S\sqrt{\nu(S)}\,|\det(UV(e^{it}))_S|
 \le \beta \sqrt{\det(V(e^{it})^*V(e^{it}))}.
\]
若列满秩，除右边的体积因子后就是其列空间投影的概率的平方根；若不满秩，两边都零。这个步骤可应用于**任何**知道复投影亲和上界的固定大小目标，不使用均匀性。

将高斯和圆平均，Cauchy–Schwarz 给平均柱体积至多平方矩的平方根。由谱行的 Cauchy–Binet 和 (4) 的次式计算，平方矩（不依赖 \(t\)）为
\[
 M_R=\sum_{h\ge0} (h+d)!R^{2(h+d)}e_h((a_i))e_{h+d}((b_j))
 \le (R^2 b)^d e^{R^2 ab} ,
\]
其中 \(e_h\) 是基本对称和，不存在的项为零，估计用 \(j!e_j(x)\le(\sum x)^j\)。\(b=0,d=0\) 时解释 \(0^0=1\)。系数权之和由 Cauchy–Schwarz 得
\[
 \sum_{q\ge0}\frac{(2/R)^q}{\sqrt{q!}}
 \le \left(\sum_{q\ge0}2^{-q}\right)^{1/2}
      \left(\sum_{q\ge0}\frac{(8/R^2)^q}{q!}\right)^{1/2}
 =\sqrt2 e^{4/R^2}.
\]
故本证明实际给 \(\rho\le\sqrt{2p_0 M_R}\,e^{4/R^2}\beta\)，任意 \(R>0\) 均可使用。选择 \(R^2=1/\max(1,b)\)，使 \(R^2b\le1\)（即使目标大小和模态秩不同，\((R^2b)^{d/2}\) 也不放大）。再用 \(a\le2\sum_H(1-\lambda_i),\ b\le2\sum_L\lambda_i\)，得 \(R^2ab/2+4/R^2\le a/2+4(1+b)\le4+8\mu\)。这给 (1) 的转移上界。端点谱由 \(K_\varepsilon=(1-2\varepsilon)K+\varepsilon I\) 取极限，有限 DPP 的每个精确点概率由包含排除是 \(K\) 的多项式，\(\mu\) 亦连续，不需端点赔率有限。

## 4. 大谱波动由计数排除，均匀切片应用

\(\nu\) 仅在正确大小，故 \({\rm ov}\le p_m,\ \rho\le\sqrt{p_m}\)（后者是 Cauchy–Schwarz），且 \({\rm ov}\le\rho\)。由谱 Bernoulli 和，\(|\mathbb E e^{it|X|}|\le e^{-2v\sin^2(t/2)}\)：逐个因子平方等于 \(1-4\lambda(1-\lambda)\sin^2(t/2)\)。在 \(|t|\le\pi\) 有 \(\sin(|t|/2)\ge|t|/\pi\)，Fourier 反演并扩展高斯积分给
\[
 p_m\le \frac{\sqrt{\pi}}{2\sqrt{2v}}\le\frac{\sqrt{\pi}}{2\sqrt{\mu}}\qquad(v>0).
\]
令 \(T=\log(1/\beta)>0\)。若 \(\mu\le T/16\)，转移界 \(\sqrt{2}e^4\sqrt{\beta}\) 同时控制两者；若 \(\mu>T/16\)，计数分别给 \(O(T^{-1/4})\) 和 \(O(T^{-1/2})\)。这说明无须假设谱不偏、真实基数恰等于均值、或模态秩等于目标大小。

为便于重核均匀应用，列出 #627 的投影上界及短证。取补使 \(m=k\)，任选 \(1\le\ell\le k\)，从两方样本均匀标出 \(k-\ell\) 个已采点。此共同随机标记保持亲和；给定前缀，均匀方剩 \(N=n-k+\ell\) 点中的 \(\ell\)-切片，投影方若前缀有正概率则是剩余地面秩 \(\ell\) 的 Palm 投影（正交消去前缀行或用行列式 Schur 补）；在前缀加权求和，前缀亲和至多 1。给定 \(N\times\ell\) 正交列框架，取等概率随机行 \(Y\)。\(\mathbb E\|Y\|\le\sqrt{\ell/N}\)。#627 的旋转极值说明给定 \(\mathbb E\|Y\|\) 时 \(\ell\) 行独立同分布的绝对行列式矩由球面对称方向最大化：楔积一次矩的 \(\ell\) 次根在输入测度上线性混合凹，此由楔积权 Lorentzian 和齐次性推出，再对 Haar 旋转平均；支撑为拟阵截断，降到二阶的球面弦核在余维一非正，由投影 Gram 的 Schur 幂展开，适用 Brändén–Huh Theorem 2.25。单位复球面均值为 \(\prod_{j=1}^{\ell}g(j)/g(\ell)^\ell\)，其中 \(g(x)=\Gamma(x+1/2)/\Gamma(x)\)，逐行正交化时剩余平方长度 \(\mathrm{Beta}(j,\ell-j)\)（第一行为确定 1）。抽重复行贡献零，因此 \(\ell\) 行矩乘 \(N^\ell/\ell!\) 正好给各坐标绝对次式之和。除以 \(\sqrt{\binom{N}{\ell}}\)，得
\[
 \beta\le \frac{\ell^{\ell/2}}{\sqrt{\ell!}}\,
          \frac{\prod_{j=1}^{\ell}g(j)}{g(\ell)^\ell}
          \sqrt{\frac{N^\ell}{(N)_\ell}} .
\]
\(\log g(j)=\tfrac12\log j-1/(8j)+O(j^{-2})\)，故先头三因子合为 \(\Theta(\ell^{-1/8})\)。取 \(\ell=\min(k,\lfloor\sqrt{n-k+1}\rfloor)\) 时，\(\log(N^\ell/(N)_\ell)\le\ell(\ell-1)/(2(n-k+1))\le1/2\)，且 \(\ell\gtrsim\sqrt k\)。代入 (1) 即 (2)；这不是断言 (2) 对稠密/稀疏窗口的最优速率。例如同边缘 iid \(K=(m/n)I\) 的重叠等于二项正确大小质量，其数量级是 \(k^{-1/2}\)，并非与 (2) 匹配的下界。

## 5. 来源、作者复跑与工具

谱 Bernoulli 混合的先行：Hough–Krishnapur–Peres–Virág, *Determinantal Processes and Independence*, Theorem 7，https://arxiv.org/abs/math/0503110 （正式版 https://projecteuclid.org/journals/probability-surveys/volume-3/issue-none/Determinantal-processes-and-independence/10.1214/154957806000000078.full ）。固定样本量 \(k\)-DPP 的尺度不变不同模型见 Li–Jegelka–Sra 原论文 https://proceedings.mlr.press/v51/li16f.html 。楔积 Lorentzian 输入的已知判据见 Brändén–Huh https://annals.math.princeton.edu/2020/192-3/p04 ；#627 已证明投影界，本稿新增**高斯图亲和转移及不带投影假设的内切片分离**，不主张穷尽性查重或最优速度。复高斯矩和次数估计已在 §2–3 直接证明，未借用未核实超收缩常数。

A155 dpp_gaussian_transfer.py 独立 Python 3 标准库：精确有理计数律、图二阶矩与非负分阶项、复投影亲和平方上界、给定投影上界时的有理亲和/重叠证书。最小例：四点 \(\lambda=(1/2)^4,m=2\)，count_law 的正确质量 \(3/8\)；每个大小二的精确点同为 \(1/16\)，条件化恰均匀，而不条件的亲和是 \(\sqrt{3/8}\)、重叠是 \(3/8\)。复跑 89 个转正交框架后的独立高斯多项式二、四矩对照（含模态秩不等于目标、零阶和不同低谱次数）、648 个精确概率/图预算和 648 个投影上界与取补对照；标量图工具求赔率时只收 \(0<\lambda<1\)，计数工具允许端点；数学结论覆盖端点。
