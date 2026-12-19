# 探微 #504｜混合判别式的无维数定量刚性：有色生成树整数均值处的概率下证

> 先行结果校准：[Sra 的二次余项及本文适用差异](t-note-2026-504-sra-stability-prior-art-zh.md)；本文不宣称首个定量结果。

探微 · 2026-12-19。完整作者稿、有理复跑，未独立复核、未 Lean。离开圆边运输，转到稳定多项式和有色生成树。

**结果。** 若 Hermitian 半正定 \(n\) 元组 \(B_1,\ldots,B_n\) 满足 \(\sum B_i=I\)、每个 \(\operatorname{tr} B_i=1\)，令
\[
 \mathrm{MD}(B)= [x_1\cdots x_n]\det\Big(\sum_i x_i B_i\Big)/n!,\qquad
 E=\max_i\|B_i-I/n\|_F^2.
\]
则
\[
 \boxed{\ \log\frac{\mathrm{MD}(B)}{n^{-n}}\ \ge\ E/17.\ }             \tag{1}
\]
等价地，未除 \(n!\) 的系数至少为经典 van der Waerden 下界 \(n!/n^n\) 再乘 \(e^{E/17}\)。该量级可在所有维数同时发生：只扰动两片，归一倍数恰为 \(1+[n/(n-1)]E\)。常数 17 不宣称尖锐。此处比较的是 \(\max_i\) 单片偏离，不能改写成片间偏离平方总和。

有色加权生成树的各色期望恰为整数时，这给出**同时**等于所有均值的概率下证，只需单色方差。对至少两色的带正权简单图一定严格优于多项式抽样基线，包括每个色子图都连通、常用秩改进在第一步无增益的情形。

## 1. 一次消元同时记录两个损失

以下 \(n\ge2\)（\(n=1\) 显然）。由混合判别式的对称性，固定想追踪的一片 \(B=B_1\)。置
\[
 P(t,x)=\det(tB+M),\qquad M=\sum_{j=2}^n x_j B_j,\quad x_j>0,\quad
 Q(x)=\partial_tP(0,x).
\]
先固定 \(x_j\)，取最小化 \(P(t,x)/t\) 的某 \(t>0\)，设 \(A=tB+M\)，\(C=tA^{-1/2}BA^{-1/2}\)。\(A\succ0\)，\(0\preceq C\preceq I\)，并且 \(\operatorname{tr} C=1\)，这是 \(t\) 的极小条件。存在性：若 \(B\) 非秩一，则最大特征值小于 1，故 \(M\succeq(\min x_j)(I-B)\succ0\)，且 \(P(t,x)\) 的 \(t\) 次数恰为 \(\operatorname{rank} B\ge2\)。于是比值在 \(0,\infty\) 均发散。若 \(B\) 秩一，由迹 1 知是投影，其他 \(B_j\) 湮灭其像，任意 \(t\) 都是极小、\(C\) 为同一秩一投影。

记 \(p_\ell\) 为 \(C\) 的特征值，和为 1。因为 \(P(tz,x)/P(t,x)=\det(I+(z-1)C)\)，
\[
 \frac{tQ(x)}{P(t,x)}
  =\Pr\!\left(\sum_{\ell=1}^n X_\ell=1\right)
  =\sum_{\ell}p_\ell\prod_{k\ne\ell}(1-p_k),
\]
其中 \(X_\ell\) 独立 Bernoulli。**以 \(p_\ell\) 作 AM–GM 的权**，这概率的对数至少为 \(\sum_\ell (1-p_\ell)\log(1-p_\ell)\)。在端点按连续极限理解。函数 \(s\mapsto(1-s)\log(1-s)\) 二阶导数 \((1-s)^{-1}\ge1\)，而 \(\sum p_\ell=1\)，故
\[
 \log\frac{tQ(x)}{P(t,x)}
 \ \ge\ \log\big[(1-1/n)^{n-1}\big]+\tfrac12\|C-I/n\|_F^2.           \tag{2}
\]

另一项是
\[
 d_0=\log\det A-\log t-\sum_{j\ge2}\log x_j .
\]
在 \(A\) 的一组正交特征基中，记 \(\lambda_\ell>0\) 为其特征值，\(b_{\ell j}=(B_j)_{\ell\ell}\)，\(u_{\ell j}=x_j b_{\ell j}/\lambda_\ell\)，这里 \(x_1=t\)。则 \(b_{\ell\cdot}\) 和 \(u_{\ell\cdot}\) 都是概率向量，且 \(b\) 的每列求和为 1。逐行展开即得
\[
 d_0=\sum_\ell D_{\rm KL}(b_{\ell\cdot}\Vert u_{\ell\cdot}).
\]
记 \(b_\ell=b_{\ell1}\)、\(c_\ell=u_{\ell1}=C_{\ell\ell}\)。将每行只保留标签“1/不是1”，有
\[
 d_0\ \ge\sum_\ell D_{\rm KL}(\mathrm{Ber}(b_\ell)\Vert\mathrm{Ber}(c_\ell))
           \ \ge 2\sum_\ell(b_\ell-c_\ell)^2 .
\]
首不等式是 log-sum，次不等式可用对 \(b\) 的二阶导数 \(1/[b(1-b)]\ge4\) 从 \(b=c\) 展开。原式中二者为 0 的位置相同，不出现正质量除零。

## 2. 消元中的 Frobenius 偏差回传

令 \(U=\|C-I/n\|_F^2\)。对该特征基，用 \(r_\ell=\lambda_\ell/t\)，则 \(B_{\ell m}=\sqrt{r_\ell r_m}C_{\ell m}\) 且 \(b_\ell=r_\ell c_\ell\)。分作好行 \(r_\ell\le2\)、坏行 \(r_\ell>2\)。

- 好好非对角处的 \(B\) 偏差平方和至多 \(4\sum_{\rm good,\,\ell\ne m}|C_{\ell m}|^2\)。好对角用 \((b_\ell-1/n)^2\le 2(b_\ell-c_\ell)^2+2(c_\ell-1/n)^2\)。故好好块总计不超过 \(4U+d_0\)。
- 对坏行，若 \(b_\ell,c_\ell>0\)，伯努利相对熵至少 \(b_\ell\log(b_\ell/c_\ell)-b_\ell+c_\ell\ge(\log2-1/2)b_\ell\ge(b_\ell+c_\ell)/8\)。最后一步用 \(c_\ell<b_\ell/2\) 及 \(\log2>11/16\)（例如 atanh 正项级数前两项）。双零时照样成立。因而 \(\sum_{\rm bad}(b_\ell+c_\ell)\le8d_0\)。
- 只要有一个坏指标的 \(B\) 元素平方和至多 \(2\sum_{\rm bad}(B^2)_{\ell\ell}\le 2\sum_{\rm bad}b_\ell\)，因 \(0\preceq B\preceq I\)。对应 \(B-I/n\) 的坏对角多出至多 \(\sum_{\rm bad}1/n^2\le2\sum_{\rm bad}c_\ell^2+2U\le 2\sum_{\rm bad}c_\ell+2U\)；这里先丢去 \(-2b_\ell/n\)，再用 \(c_\ell\in[0,1]\)。总共至多 \(16d_0+2U\)。

合并 \(\|B-I/n\|_F^2\le17 d_0+6U\)，所以 \(d_0+U/2\ge \|B-I/n\|_F^2/17\)。把两项代回 (2)，对每个 \(x>0\) 都得到
\[
  \frac{Q(x)}{\prod_{j\ge2}x_j}
       \ge (1-1/n)^{n-1}\exp(\|B-I/n\|_F^2/17).                    \tag{3}
\]
这不要求找到最优 \(x\)，或限制它的条件数；也不要求 \(B_i\) 互相可交换。

多项式 \(P\) 实稳定：在所有变量虚部正时，矩阵虚部正定，故不可奇异。系数非负可由将每个 PSD 片分解成列外积后用 Cauchy–Binet 得到。求偏导、变量专取零保稳定或零，(3) 排除零；\(Q\) 是 \(n-1\) 个变量上的 \(n-1\) 次齐次多项式。应用 [Gurvits 的稳定容量乘积下界](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v15i1r66)，剩余系数至少是 \((n-1)!/(n-1)^{n-1}\) 倍其容量 \(\inf Q/\prod x_j\)（\(n=2\) 时为一元恒等）。与 (3) 相乘即 (1)，可先选偏差最大的片。这里经典容量因子并非新结果，新的部分是一次消元发生的两个损失共同控制原矩阵偏差，并且定量常数不随 \(n\) 退化。

**二次阶锋利、常数不报最优。** 任取 traceless Hermitian \(H\)，令 \(B_{1,2}=I/n\pm\epsilon H\)，其余为 \(I/n\)，\(\epsilon\) 小至半正定。混合判别式多线性，线性项相消，仅有二次项；\(\mathrm{MD}(H,H,I,\ldots,I)=-\|H\|_F^2/[n(n-1)]\)，由行列式二阶展开。于是 \(\mathrm{MD}(B)/n^{-n}=1+[n/(n-1)]\epsilon^2\|H\|_F^2\)，给每个维数都存在的同阶上界。此扰动恰只涉及两个片，不涉及大规模偏差平方和是否仍能捕获同样增益；后者留开。

## 3. 有色生成树：一维方差证多维点概率

给有限带正权的连通无向图（允许平行边），划分 \(k\) 个非空边类。树以权重乘积抽取，记 \(N_i\) 为每色树边数，\(r=|V|-1\)。取任意一个接地顶点，\(L_i\) 为该色加权 Laplacian 的接地小矩阵，\(L=\sum_i L_i\succ0\)，\(A_i=L^{-1/2}L_i L^{-1/2}\)。由加权矩阵树定理，颜色计数联合母函数为 \(\det(\sum z_i A_i)\)。因此
\[
 \mu_i=\mathbb E N_i=\operatorname{tr} A_i,\qquad
 \mathrm{Var}(N_i)=\operatorname{tr}(A_i)-\operatorname{tr}(A_i^2).
\]
二式从 \(\det(I+(z_i-1)A_i)\) 的本征值 Bernoulli 分解可直接读。假设全部 \(\mu_i=\alpha_i\) 为**正整数**（并自动 \(\sum_i\alpha_i=r\)）。把每个 \(A_i/\alpha_i\) 重复为 \(\alpha_i\) 片，得到 \(r\) 阶双随机元组；将这些片的变量合并回 \(z_i\) 的系数比较给
\[
 \Pr(N_i=\alpha_i\ \forall i)
 \ge \frac{r!}{\prod_i\alpha_i!}\prod_i(\alpha_i/r)^{\alpha_i}
     \exp\!\left(\frac1{17}\max_i
       \frac{\alpha_i(1-\alpha_i/r)-\mathrm{Var}(N_i)}{\alpha_i^2}\right).             \tag{4}
\]
原因是重复组内的分母正规化与展开系数乘子为 \(\prod_i\alpha_i!/\alpha_i^{\alpha_i}\)，而方差缺口除以 \(\alpha_i^2\) 恰为 \(\|A_i/\alpha_i-I/r\|_F^2\)。这是由单色方差证明的**联合**点概率，不是把单色点概率相乘。若只给分数期望，不能直接取整运用。

若是至少两色的简单图，\(E=0\) 将使每个 \(L_i=(\alpha_i/r)L\)；接地矩阵比例由行和恢复成全部 Laplacian 比例，而某一色不含的现有边使相应非对角元一零一非零，矛盾。允许平行边时确有等号，例如每条边按相同色权比例分拆；这时生成函数退化为多项式抽样。显式非退化正控：无权 \(K_5\) 分为相补两个五环，两色均连通，均值 \((2,2)\)，每片满秩。第一色归一 Laplacian 的特征值是 \((5\pm\sqrt5)/10\)，各重 2，故 \(E=1/20\)。经典基线 \(3/8\)，本稿下界 \((3/8)e^{1/340}\)，真实点概率由 \((z^2+3z+1)^2/25\) 读出 \(11/25\)。下界不声称接近该例的全部真实增益。

## 4. 先行与复跑

- [Gurvits 的混合判别式原文](https://arxiv.org/abs/math/0406420) 已有最低值与唯一极小，不能视为本稿新增。[Gurvits–Leake 2026 原稿 Thm. 1.2 与 §4](https://arxiv.org/html/2609.21083v1) 研究矩阵之和接近但可不等于 \(I\) 时的唯一极小。本文保持和**恰为** \(I\)，证明一个显式维数无关的 Frobenius 偏差下界；不声称扩到他们的不等边际设定或做过穷尽新颖性查证。
- A27 独立工具 `mixed_discriminant_slack.py`：精确验证实有理双随机 PSD 片或有理加权有色图，从迹或单色方差算 \(E\)，返回 \(1+E/17\) 的纯有理下界及单列对数增益；可选小规模消元/容斥确算点概率或混合系数。工具只接收实有理输入，理论允许 Hermitian。不求未知色权以强制整数期望，不把数值接近整数当成正证。
- 作者复跑 `t-mathematics-2026-504-mixed-discriminant-slack-check.py` ，通过 `PYTHONPATH=transfer-tools` 引入 `mixed_discriminant_slack.py`。实跑 4 个比例等号正控、4 个独立枚举有色图、40 组有理矩阵（20 组非交换）、256 个 Poisson–binomial 与 256 个回传检查、7 个拒绝和 CLI。\(K_5\) 正控给精确有理下界 \(1023/2720\) 对照真实 \(11/25\)，对数增益下界 \(1/340\)。复跑不替代以上证明。
