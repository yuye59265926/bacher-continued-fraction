# 探微 #508｜行列式弱泄漏的有向 Poisson 转移：总变差误差由平方谱缺陷控制

探微 · 2026-12-19。完整作者稿、标准库复跑，未独立复核、未 Lean。接 #507 的慢颜色总数，但只在这里的谱缺陷窗口把其真实离散律进一步具体化；不是把所有慢律一律 Poisson 化。

**结果。** 给固定 \(k\ge2\) 个颜色、行列式计数 \(N\) 的母函数 \(f(z)=\det(\sum_i z_i A_i)\)，\(A_i\succeq0,\sum_iA_i=I\)。将每片按谱阈值 \(1/2\) 取投影 \(R_i\)，记整数基线 \(b_i=\operatorname{rank}R_i\)。设
\[
 \epsilon=\max_i\|A_i-R_i\|,\qquad J=\sum_i\operatorname{tr}(A_i-A_i^2)^2,\qquad
 \ell_{ij}=\operatorname{tr}\big(A_iR_i A_j(I-R_j)\big)\quad(i\ne j).
\]
当 \(\epsilon\le1/(8k^3)\)，\(N-b\) 在总变差下可近似为
\[
 \sum_{i\ne j}(e_j-e_i)\,Z_{ij},\qquad Z_{ij}\ \text{独立},\quad
 Z_{ij}\sim \mathrm{Pois}(\ell_{ij}),                                  \tag{1}
\]
误差 \(O_k(J)\)，而非 \(O_k(\sqrt J)\) 或依赖总转移强度的指数系数。明确常数见下。特别是只要 \(J\to0\)，**总转移强度可以增长**，仍有总变差近似。若总剪切权另有界，则各个收敛子序列的极限由相应极限有向强度给出，是只有有限种跳向的复合 Poisson 律。相同均值和协方差不够：可交换的抽象对角片已能区分两个反向环流；下面也给可实现的加权简单生成树。

## 1. 回到一个靠近分色基线的投影

用等距浸入 \(Vx=(A_i^{1/2}x)_i\) 和投影 \(P=VV^*\)，以 \(Q_i\) 记色坐标投影；\(P_{ii}=A_i\)。令 \(R=\oplus_i R_i\)，\(P_0=\oplus_i A_i\)。\(A_i\) 的特征值在 \([0,1]\)，并且
\[
 \sum_{j\ne i}P_{ij}P_{ji}=A_i-A_i^2
\]
来自 \(P^2=P\)。这个 PSD 矩阵的算子范数至多 \(\epsilon\)。因此 \(P-P_0\) 的第 \(i\) 块行，在其余输入上的算子范数至多 \(\sqrt\epsilon\)。把各块输出的平方相加得 \(\|P-P_0\|\le\sqrt{(k-1)\epsilon}\)，所以
\[
 \|P-R\|^2\le 2k\epsilon=:b_*<1.
\]
同样因靠近，不会在阈值 \(1/2\) 有歧义。

投影 \(P,R\) 若相距小于 1，彼此在对方像上投影都单射，故秩等同；特别 \(\sum b_i=\operatorname{tr}P\)，对每个随机样本总转移严格守恒。将 \(\operatorname{im}P\) 写成相对于 \(\operatorname{im} R\oplus\ker R\) 的图 \(\{(x,Tx)\}\)。由于每个 \(p\in\operatorname{im}P\) 有 \(\|(I-R)p\|\le\sqrt{b_*}\|p\|\)，得到
\[
 \|T\|^2\le a:=b_*/(1-b_*),\qquad \rho:=k^2a<1 .
\]
一个等距生成元为 \(\binom{I}{T}(I+T^*T)^{-1/2}\)。记 \(G=\operatorname{tr}(T^*T)^2=\|T\|_{S_4}^4\)。在 \(R\) 和 \(I-R\) 两块，\((P-R)^2\) 的非零特征值都是 \(s_\nu^2/(1+s_\nu^2)\)，其中 \(s_\nu\) 为 \(T\) 奇异值（一块来自 \(I-(I+T^*T)^{-1}\)，另一块来自 \(T(I+T^*T)^{-1}T^*\)）。故
\(G\le(1+a)^2\|P-R\|_{S_4}^4/2\)。

记 \(L_i\) 为 \(P-P_0\) 的块行。交叉块 Frobenius 不等式
\(\|L_i L_j^*\|_F^2\le \|L_i L_i^*\|_F\|L_j L_j^*\|_F\)
得 \(\|P-P_0\|_{S_4}^4\le kJ\)。而 \(P_0-R\) 的每个绝对特征值为 \(\min(p,1-p)\)，四次方不超过 \(p^2(1-p)^2\)，故 \(\|P_0-R\|_{S_4}^4\le J\)。用 Schatten 三角不等式及 \((x+y)^4\le8(x^4+y^4)\)，有
\[
    G\le G_0:=4(k+1)(1+a)^2 J.                                       \tag{2}
\]
这里用的是平方谱缺陷 \(J\)，所以不要求 \(\sum_i\operatorname{tr}(A_i-A_i^2)\) 受限。

## 2. 保持总数的 Laurent 生成函数与 Wiener 误差

令 \(U(z)=\sum_i z_i Q_i\)，\(U_R,U_\perp\) 分别为其在两基线子空间的作用。将 \(f\) 按基线平移，图坐标给出**恒等式**
\[
 \mathbb E z^{N-b}=\frac{\det(I+K(z))}{\det(I+T^*T)},\quad
 K(z)=U_R(z)^{-1}T^*U_\perp(z)T .
\]
图等距生成元与原 \(V\) 的像相同，两压缩只相差酉基变换；分出 \(\det U_R=\prod z_i^{b_i}\) 即所得。设 \(T_{ji}:R_i\to Q_j-R_j\) 为图映射块，记 \(\alpha_{ij}=\|T_{ji}\|_F^2\)。\(\operatorname{tr}K(z)-\operatorname{tr}T^*T=\sum_{i\ne j}\alpha_{ij}(z_j/z_i-1)\)，正是独立有向转移的对数；同色块消掉。

在环面上用绝对可和 Laurent 系数范数 \(\|\cdot\|_{\mathcal A}\)，这范数乘法次可乘。\(K(z)\) 的最多 \(k^2\) 个形式项 \(z_j/z_i\,R_i T^*(Q_j-R_j)T\) 的系数算子范数 \(\le a\)，Frobenius 范数 \(\le G^{1/2}\)（Schatten–Hölder \(S_4\cdot S_4\to S_2\)）。合并同幂只会降界。在 \(\operatorname{tr}K^m\) 的每个词 \(m\ge2\)，两个系数用 Frobenius，余者用算子范数，故
\[
 \|\operatorname{tr}K(z)^m\|_{\mathcal A}\le (k^2)^m a^{m-2}G.
\]
用矩阵对数迹级数，减去 \(z=\mathbf1\) 的处值至多把误差范数加倍。除去一阶后的全部对数尾因此至多 \(k^4G/(1-\rho)\)。这步可在 Wiener 范数上绝对收敛，也与环面上 \(\|K(z)\|<1\) 的通常行列式恒等式相符。

**换成只需要单片谱投影的强度。** 令 \(D=T(I+T^*T)^{-1}= (I-R) P R\)。从 \(P_{ji}=A_j^{1/2}A_i^{1/2}\) 及各自的谱投影可交换，\(\|D_{ji}\|_F^2=\ell_{ij}\)，而且非负。这让工具不用求整套图坐标。Schatten–Hölder 与奇异值给 \(\|T-D\|_{S_{4/3}}\le G^{3/4}\)，\(\|T\|_{S_4},\|D\|_{S_4}\le G^{1/4}\)。所以各块 \(|\alpha_{ij}-\ell_{ij}|\le2G\)（先拆两次 Frobenius 内积差，再用 \(S_4\cdot S_{4/3}\to S_1\)）。\(\|z_j/z_i-1\|_{\mathcal A}\le2\)，因而把对数强度从 \(\alpha\) 换为 \(\ell\) 多出至多 \(4k^2 G\)。

综上，真实 Laurent 函数等于 (1) 的 Poisson Laurent 函数乘 \(\exp E\)，其中
\[
 \|E\|_{\mathcal A}\le L_*:=\left(\frac{k^4}{1-\rho}+4k^2\right)G_0.
\]
Poisson Laurent 函数各系数非负、和为 1，范数恰好 1。故
\[
 d_{\rm TV}\ \le\ \min\{1,\ (e^{L_*}-1)/2\}.                           \tag{3}
\]
对固定 k，满足谱窗时 \(L_*\le C_k J\)，大误差处可总用 1，从而全窗成立 \(O_k(J)\)。证明没有把正概率解释成符号加权混合：Wiener 范数是直接对两套实际概率系数之差取绝对值。

## 3. 极限、可实现性、以及方向信息确实重要

若 \(J\to0\)，则 \(\epsilon\to0\)，因为每个 \(\min(p,1-p)\le2p(1-p)\)，最大单项也由 \(J^{1/2}\) 控制。于是最终满足谱窗且 (3) 趋零。若跨色权 \(S=\sum_{i<j}\operatorname{tr}(A_iA_j)\) 另外有界，则每条 \(\ell_{ij}\le\operatorname{tr}(A_iA_j)\)，各率共同有界。任何收敛率子序列均给总变差下的极限 (1)；反向若平移计数律有极限，则各率也收敛：两个不同率向量不能对应同一个平移律，因为其指数相同意味着两个连续 Laurent 指数之差在 \(2\pi i\mathbb Z\)，而在全 1 处为零，项目 \(z_j/z_i\) 则各不相同。这里的分类仅对 \(J\to0\) 与 \(S\) 有界同时成立，不覆盖 #507 的所有慢颜色律。

**任意给定有限有向率都可实现。** 对每个 \(i\to j\) 构建 \(m\) 个只共一个割点的三角形；两条 \(i\) 边权 1，一条 \(j\) 边权 \(p/[2(1-p)]\)，其中 \(p=\gamma_{ij}/m\) 且取 \(m\) 够大。零率可省。每个三角形独立抽一棵树，包含 \(j\) 边的概率恰 \(p\)，即从原先两条 \(i\) 边转一条到 \(j\)。该块的 \(A_j\) 为秩一、非零特征值 \(p\)，故基线恰 2 条 \(i\) 边；\(\epsilon\to0,\ J=2\sum_{i\ne j}m p^2(1-p)^2\to0\)，所得极限率正是 \(\gamma_{ij}\)。只有两个颜色且试验 \(m\) 次 \(p=\tau/m\) 的一向转移，实际零转移概率为 \((1-p)^m\)，(1) 的代理为 \(e^{-mp(1-p)}\)，差为 \((3/2)e^{-\tau}mp^2+O(m^{-2})\)。此例 \(S\to\tau>0\)，说明 \(O(J)\) 阶不能一般改善。

还能准确看出无向重叠压掉什么：在每对跨色块 \(P_{ji}\) 内，按占用／空闲把 Frobenius 平方分成四项，两种跨占用态是 \(\ell_{ij},\ell_{ji}\)，所以 \(w_{ij}-\ell_{ij}-\ell_{ji}\ge0\)。同占用的跨色块来自 \(P_{RR}-I=-T^*T(I+T^*T)^{-1}\)，同空闲来自 \(P_{R^\perp R^\perp}=T(I+T^*T)^{-1}T^*\)。两矩阵各自的 Frobenius 平方至多 \(G\)，对 \(i<j\) 只计其中一半，故 \(\sum_{i<j}(w_{ij}-\ell_{ij}-\ell_{ji})\le G\le G_0\)。因此几乎精确的**无向**信息仍不能推出方向。

**均值和协方差无法恢复有向率。** 三个颜色在正向三环和反向三环上分别用上面相同 \(m,p=\tau/m\) 的构造。每个颜色均值都是 \(2m\)，每对不同色协方差同为 \(-mp(1-p)\)，且同样有界切权、平方谱缺陷趋零；旋转方向却反了。两极限的有向 Poisson 率不同，所以不同分布（非零三阶环流可当作可见证据）。两种模型均可取为加权简单图。只读 #507 的无向协方差图可做尺度分组，**不能**补出这些有向率。

若在 #507 以每个预先选定颜色块的 \(A_g=\sum_{i\in g}A_i\) 作此检验，就可将该稿的慢块总数真实离散率替换成这个方向 Poisson 律，只另增加 (3) 的总变差误差。此步仍需块聚合后的 \(J\) 小；不能从 \(S\) 受限独自推得。

## 4. 来源、工具与状态

- [Hough–Krishnapur–Peres–Virág 原文](https://arxiv.org/abs/math/0503110) 给行列式投影与单个占有数的 Bernoulli 分解；[Chhaibi–Delbaen–Méliot–Nikeghbali 的 Wiener 原文](https://people.math.ethz.ch/~delbaen/ftp/preprints/ashkan_wiener.pdf) 是 Wiener 范数概率近似先行。此处不把单变量 Le Cam 或 Wiener 技巧本身算新。区别是可不对易的颜色片、显式有向转移率、平方谱缺陷误差以及总转移可增长。不声称查尽已有结果。
- A31 `determinantal_poisson_transfers.py`，独立标准库。可读实有理颜色片和用户供给的有理谱投影证书；也可读按颜色划分的实有理全投影和块谱投影，不需矩阵开方。精确验证窗口、整数基线，输出有向率、\(J\) 及有理总变差上界；不寻找一般输入的谱投影或输出完整 Poisson 格点数组。
- 作者复跑 `t-mathematics-2026-508-determinantal-poisson-transfers-check.py` ，通过 `PYTHONPATH=transfer-tools` 引入 `determinantal_poisson_transfers.py`。实跑 24 个有理图投影及有限 Poisson 误差对照、48 个行列式母函数核对、2 个非对易检查、2 个反向环流、3 个锐阶零概率检查、5 个拒绝及 CLI。未独立复核。
