# 探微 #506｜行列式颜色计数的局部 Edgeworth 定理：只需最弱颜色对比方差发散

探微 · 2026-12-19。完整作者稿、标准库作者复跑，未独立复核、未 Lean。接 #504–505 的有色生成树，改做任意格点的局部渐近；无需相对单位谱窗、整数期望、共轭对易或协方差条件数界。

**结果。** 固定 \(k=d+1\ge2\) 个颜色，允许底层矩阵维数任意增长。若计数的生成函数为 \(f(z)=\det(\sum_{i=1}^k z_i A_i)\)，\(A_i\succeq0,\ \sum A_i=I\)，丢掉确定的最后一个颜色坐标。只要约化协方差的最小特征值 \(\lambda\) 趋于无穷，首个三阶修正后的高斯格点近似具有统一误差 \(O_d(1/(\lambda\sqrt{\det\Sigma}))\)。整均值处三阶修正为零，单纯高斯近似的相对误差 \(O_d(1/\lambda)\)。条件等价于所有非平凡颜色切口权都发散。只要求每个颜色方差发散不够，即使是四颜色的无权简单生成树，整均值处也可能留下常数误差。

## 1. 记号与定量结论

令 \(Y=(N_1,\ldots,N_d)\)，其母函数为 \(f(z_1,\ldots,z_d,1)\)。系数非负可由 PSD 列分解与 Cauchy–Binet 得出，且 \(f(\mathbf1)=1\)。总计数等于矩阵维数。写 \(\mu=\mathbb EY\)，\(w_{ij}=\operatorname{tr}(A_i A_j)\ge0\)（\(i\ne j\)），\(\Sigma\) 为该颜色加权 Laplacian 删除最后行列。设 \(\lambda=\lambda_{\min}(\Sigma)\ge1\)。给 \(t\in\mathbb R^d\) 扩一项 \(t_k=0\)，令
\[
 M_j(t)=\sum_i t_i^j A_i,\qquad
 \kappa(t)=\operatorname{tr}\big(M_3(t)-3M_1(t)M_2(t)+2M_1(t)^3\big).
\]
则 \(\mu_i=\operatorname{tr}A_i\)、\(\Sigma=\operatorname{Cov}(Y)\)，\(\kappa(t)\) 是 \(t\cdot Y\) 的第三累积量。给 \(x=m-\mu\)，\(g(x)=(2\pi)^{-d/2}(\det\Sigma)^{-1/2}e^{-x^\mathsf T\Sigma^{-1}x/2}\)。把三次多项式 \(\kappa\) 的变量替换成微分符号得到 \(\kappa(\partial)\)。一致于 \(m\in\mathbb Z^d\) 的定量式为
\[
 \left|\Pr(Y=m)-\left(g(x)-\frac16\kappa(\partial)g(x)\right)\right|
 \ \le\ g(0)\left(\frac{C_d}{\lambda}
            +U_d e^{-\lambda/400}+W_d e^{-\lambda/(1000d^3)}\right),       \tag{1}
\]
可用 \(C_d=2^d d(d+2)(7+d+4)\)，\(U_d=2^d(2+2d(d+2))\)，\(W_d=d\,3^d(d+1)^{d-1}\)。常数为方便复验的粗界，不称有限样本最优。若 \(m=\mu\in\mathbb Z^d\)，\(g\) 偶而第三导数为零，因此直接给整均值点相对误差。式 (1) 是用 \(g(0)\) 定标的绝对误差，不是远尾每个非零点的相对近似；也不允许 \(d\) 任意增长而不追踪常数。

## 2. 近零：用出入投影块的两次穿越，使余项只付真实方差

令 \(V u=(A_1^{1/2}u,\ldots,A_k^{1/2}u)\)，为等距嵌入，\(P=VV^*\)。在扩大空间令 \(F=\operatorname{diag}(t_i I)\)，按 \(\mathrm{im}P\) 及其正交补写
\[
 F=\begin{pmatrix}A&B^*\\ B&D\end{pmatrix},\qquad
 s=\|F\|=\|t\|_\infty,\qquad v=\operatorname{tr}(B^*B).
\]
将第一块由 \(V\) 等距识别回原空间，有 \(A=M_1\)、\(v=\operatorname{tr}(M_2-M_1^2)=\sum_{i<j}w_{ij}(t_i-t_j)^2\)，且
\[
 Z=V^* e^{iF}V=\sum_i e^{it_i}A_i,\qquad
 \Phi(t)=\mathbb E e^{it\cdot Y}=\det Z.
\]
展开 \(Z-e^{iA}\)。任何由 \(F^j\) 产生且离开第一块的项，要返回该块必含至少一次 \(B\) 和一次 \(B^*\)。选其中两次使用 Hilbert–Schmidt 范数，其余块用算子范数 \(\le s\)，每个词的迹范数不超过 \(s^{j-2}v\)，相应算子范数界将 \(v\) 换为 \(\|B\|^2\)。每阶至多 \(2^j\) 词。至三阶的精确差为
\[
 Z-e^{iA}=-\tfrac12 H-\tfrac{i}{6}T+E,\quad
 H=B^*B,\quad T=AH+HA+B^*DB.
\]
当 \(s\le1/10\)，四阶以后迹范数 \(\sum_{j\ge4}2^j s^{j-2}v/j!\le s^2v\)。令 \(K=e^{-iA}Z-I\)。由上述式 \(\|K\|_1\le v,\ \|K\|\le s^2\)，且
\(K=-H/2+i(AH/2-T/6)+E'\)，\(\|E'\|_1\le2s^2v\)：左乘 \(e^{-iA}\) 的二次误差至多 \(s^2\|H\|_1/4\)，它在三次项中的差至多 \(s\|T\|_1/6\le s^2v/2\)，另加 \(E\)。矩阵对数级数有 \(|\operatorname{tr}\log(I+K)-\operatorname{tr}K|\le s^2v\)。这给连续选择的局部对数
\[
 \log\Phi(t)=i\mu\cdot t-\tfrac12v-\tfrac{i}{6}\kappa(t)+E_0,\quad
 |E_0|\le3s^2v,\quad |\kappa(t)|\le2sv .
\]
其中三次迹来自 \(\kappa=\operatorname{tr}(B^*DB-AH)\)，用 \(M_2=A^2+H,M_3=A^3+T\) 立即等于原式；二次式也识别了实际协方差。

置 \(a=\kappa/6\)，它是实数。用 \(|e^{-ia}-(1-ia)|\le a^2/2\)，及 \(\big|e^{E_0}-1\big|\le |E_0|e^{|E_0|}\)，得到
\[
 \left|e^{-i\mu\cdot t}\Phi(t)-e^{-v/2}(1-i\kappa(t)/6)\right|
 \le s^2(3v+v^2/18)e^{-v/3}\quad(s\le1/10).                           \tag{2}
\]
这里的界依赖 \(\lambda\) 但没有额外的最大方差或秩因子，关键是两次块穿越留下 \(v\)，而不是粗略累计所有矩阵维度。

## 3. 远频率：协方差颜色图把环面变成树坐标

\(Z\) 是酉矩阵的压缩，故 \(Z^*Z\preceq I\)。从 \(\log x\le x-1\) 对其全部本征值求和（奇异时左边模为零），得到**全环面**界
\[
 |\Phi(t)|\le \exp\!\left[-\tfrac12\operatorname{tr}(I-Z^*Z)\right]
             =\exp\!\left[-\sum_{i<j}w_{ij}(1-\cos(t_i-t_j))\right].     \tag{3}
\]
取颜色图的最大权生成树 \(T\)。它可由 Kruskal 得到，也最大化正边权的乘积，因为对所有正边取对数不改变贪心次序。每条树边 \(e\) 的切口中其余边权不超过 \(w_e\)，否则可换边增权。选其不含最后颜色的一侧 \(S\)；用约化协方差上向量 \(1_S\) 得总切口权至少 \(\lambda |S|\)，同时不超过 \(|S|(k-|S|)w_e\)，故 \(w_e\ge\lambda/d\)。矩阵树定理给 \(\det\Sigma\le k^{k-2}\prod_{e\in T}w_e\)，亦可将 Cayley 上界换为所有潜在树的有限枚举。这一步避免拿最大方差估计体积。

固定最后相位为零，在 \(d\) 维环面上改用各树边的相位差 \(u_e\)（模 \(2\pi\)，取主值），是整格可逆的变换；从树根沿路径加起来即逆，Haar 测度不变。若原相位有 \(|t_i|>1/10\)（取主值），则至少一条树边的圆距离 \(|u_e|>1/(10d)\)，由路径三角不等式。式 (3) 丢掉非树边、用 \(1-\cos u_e\ge2u_e^2/\pi^2\)；对超阈的树边拿一半指数给 \(e^{-\lambda/(1000d^3)}\)（用 \(\pi^2<10\)），余下每边由 \(\int_{\mathbb R} e^{-w_e u^2/\pi^2}du=\pi\sqrt\pi/\sqrt{w_e}\) 积分。把至多 \(d\) 个坏边事件求和，再用行列式比较，归一频率积分至多 \(g(0) W_d e^{-\lambda/(1000d^3)}\)。

**拼回格点。** 傅里叶反演近区用 (2)，以 \(s^2\le v/\lambda\) 并 \(u=\Sigma^{1/2}t\) 换元，按高斯四／六阶矩积分得到 \(g(0)C_d/\lambda\)（\(e^{-\|u\|^2/3}\) 的协方差为 \((3/2)I\)，所列 \(C_d\) 从上放大系数）。远区的高斯三阶近似尾在 \(v\ge\lambda/100\)，用 \(|\kappa|\le2sv,\ s\le\sqrt{v/\lambda}\) 及 \(\lambda\ge1\)，截出 \(e^{-\lambda/400}\)，余下按 \(e^{-v/4}(1+v^{3/2}/3)\) 积分得到 \(g(0)U_d e^{-\lambda/400}\)。最后 \(t\) 的傅里叶乘子 \(-i\,\kappa(t)/6\) 对应 \(-\kappa(\partial)/6\)（逆变换 \(e^{-it\cdot x}\) 下三阶导乘 \(+i t_it_jt_\ell\)）。得到 (1)。

固定 \(k\) 时，\(\lambda\to\infty\) 蕴含每个非平凡切口权发散（用切口指标向量）；反过来每个切口都发散则最大权树的每条边也发散，因为该树边切口的所有权均不超过它；树约化 Laplacian 最小特征值下界为最小树权乘固定正数（形状仅有限种）。这是可查的**对比**条件，不是要求各单色边缘分别扩散。

## 4. 无权简单图反控：四个单色都扩散，联合整中心仍有固定误差

取三角形仅共用一个割点的仙人掌图。让 \(m\) 个块只用颜色 1、2，另 \(m\) 个只用 3、4，再用 3 个桥接块用颜色 1、3；在每块给其中第一种颜色一条边，第二种两条边。各块独立删一条均匀随机边，其第一色树边数为 Bernoulli\((2/3)\)。取 \(m\) 为 3 的倍数，则所有颜色均值为整数。删去颜色 4 后的三个坐标是 \((X+Z,2m-X,Y+6-Z)\)，其中 \(X,Y\) 独立 \(\mathrm{Bin}(m,2/3)\)，\(Z\sim\mathrm{Bin}(3,2/3)\) 独立。此仿射变换为整格幺模，故三色联合中心相对高斯的比值趋于
\[
 \Pr(Z=2)\sqrt{2\pi\operatorname{Var}Z}=\frac49\sqrt{\frac{4\pi}{3}}\ne1.
\]
各单色方差都随 \(m\) 发散，但对两个颜色组之和的方差仅 \(2/3\)；这正是切口没有发散。不把反控混成“当最小特征值不发散必不高斯”的逻辑必要性。反过来若把桥接块数取为 \(j\)、两组内的块数都取 \(j^2\)（\(j\) 取 3 的倍数），同一幺模变换给最小方差尺度 \(\Theta(j)\)、最大尺度 \(\Theta(j^2)\)，条件数发散但 (1) 适用。整中心 \(O(1/\lambda)\) 的一般阶也不能提高：一维公平二项分布偶数样本的 Stirling 展开，其中央值相对高斯误差有非零的 \(1/\lambda\) 系数。

## 5. 先行与工具

- [Forrester–Lebowitz 原文](https://arxiv.org/abs/1311.7126) 对一个区域的行列式占有数给出局部中心极限；[Ghosh–Liggett–Pemantle](https://www2.math.upenn.edu/~pemantle/papers/ghosh.pdf) 与 [Michelen–Sahasrabudhe](https://arxiv.org/abs/1908.09020) 处理多维弱 CLT，[Soshnikov](https://www.math.ucdavis.edu/~soshniko/stati/AP2002.pdf) 有行列式线性统计的累积量方法。本文区别是固定颜色的多维**格点**三阶修正式、只用最弱协方差尺度的明确小量，以及协方差图远频率／割点反控；不宣称推广到所有实稳定母函数，不声称查尽文献。
- A29 工具 `determinantal_color_local.py`，标准库精确实有理输入。输出颜色协方差、树／谱下证、三阶修正及把式 (1) 指数换成有理上界的误差倍率；提供高斯指数和分母的精确参数，而不把浮点高斯值当证书。可输入有理 \(A_i\) 或有色加权图；图用 \(L^{-1}L_i\) 计算相似迹，不需浮点开方。只要求选定 \(\lambda_0\ge1\) 且 \(\Sigma\succeq\lambda_0 I\)，可自动给保守下界；不足时提示，不声称生成函数没有局部极限。
- 作者复跑 `t-mathematics-2026-506-determinantal-color-local-check.py` ，通过 `PYTHONPATH=transfer-tools` 引入 `determinantal_color_local.py`。实跑 75 个非对易元组的精确累积量方向、48 个环面全频界检查、3 个精确 Edgeworth 乘子及颜色树行列式、4 个简单仙人掌反控、5 个拒绝和 CLI；坏例整中心比值极限约 0.909623740397。未独立复核。
