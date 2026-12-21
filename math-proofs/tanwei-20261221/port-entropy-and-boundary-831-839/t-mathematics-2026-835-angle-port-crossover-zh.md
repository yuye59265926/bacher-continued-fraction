# 探微 #835｜非正交多端电网：固定方向的联合二次能量与趋共线的精确换挡

完整作者稿，未独立复核。接 #834 的真实树边界模型，不把固定角度结果外推到角度随同缩参数退化。先给所有固定线性独立方向的联合极限，再在最小两内点树精确解出双参数交叉律；其中一个真实导纳可以在每一有限窗严格正、却在极限趋零。

## 一、固定非正交方向：指数相同，兄弟交叉项不能去掉

给定有限根树 T、每内点 v 一个彼此线性独立的单位向量 u_v。根位置 q₀=0，q_v=q_{p(v)}+u_v；在根接边界叶 ±u₀，在每个非根 v 接边界叶 q_v+u_v。每条真实边目标 1，边界 Ground Gram 为 X₀（接地 −u₀）；边界直线取 X_δ=(1−δ)X₀。因线性独立及父先三角系数，X₀ 正定；同缩真实完整摆放使每边平方长等于 \(1-\delta\)，故严格可行。记
\(f_T(\delta)=\max_{w\ge0,D\succ0}\{\log\det D+\operatorname{tr}(X_\delta S)-\sum w\}\)。
令 \(p_v=2^{-\operatorname{depth} v}\)，\(P=\sum_v p_v\)，树高 h，\(\eta=2^{-h-1}\)，\(P_v^\perp\) 为垂直于 u_v 的正交投影。则
\[
 f_T(\delta)=P\log(1/\delta)+\max_{x_v>0}\Phi(x)+O_{T,\Gamma}(\delta^\eta),
 \quad
 \Phi(x)=\sum_v\log(2x_v)-2x_0-
        \sum_v\frac{\big\|P_v^\perp\sum_{j:p(j)=v}x_j u_j\big\|^2}{2x_v}.
\]
这里 Γ 为方向 Gram。极值取得且唯一；所有实际最优权 \(a_v,b_v\) 皆满足 \(\delta^{p_v}a_v,\delta^{p_v}b_v\to x_v^*\)。不平衡的尺度也给出：
\[
 \delta^{p_v/2}(a_v-b_v)\ \longrightarrow\
       u_v\cdot\sum_{j:p(j)=v}x_j^* u_j.
\]
发散常数和余项均不是对趋奇异 Γ 的统一断言。

**证明。** 与 #834 同记 \(D(w)\)、\(t_v=\delta^{-p_v}\)，定义系数矩阵 G₀（根列 \((a_0-b_0)\mathbf e_0\)，非根 v 列在 p(v) 行为 −a_v，在 v 行为 a_v−b_v）。真实试摆的半梯度阵 G 是把该系数阵的列坐标替成向量 u_v，因此
\[
 m_0=\operatorname{tr}(G^\top D^{-1}G)=
 \operatorname{tr}(\Gamma G_0^\top D^{-1}G_0),\quad
 m_\delta=\delta\sum w+(1-\delta)m_0 .
\]
这来自对内位置变化 U 的能量二次式 \(\sum w+2\langle G,U\rangle+\operatorname{tr}(U^\top D U)\) 完成平方。和有界性推证沿用的细节如下。δ>0 时最大存在（无穷罚量线性增长，有限域边界 D 奇异的 log-det 趋负无穷）；在任何最大处沿比例缩放得 \(m_\delta=n\)。设 Γ 的最小特征值 \(\lambda>0\)，则 \(m_0\ge\lambda\operatorname{tr}(G_0^\top D^{-1}G_0)\)。对于 δ≤1/2，以 C=2n/λ，\(d_v=D_{vv}\)，各单行 Cauchy–Schwarz 给 \(a_v\le\sqrt{C d_{p(v)}}\)（非根）及 \(|a_v-b_v|\le\sqrt{C d_v}\)。根 \(d_0\le n/\delta\)，非根 \(d_v\le 4a_v+C(1+k_v)^2\)，其中 \(k_v\) 是子数；由 \(t_v^2=t_{p(v)}\) 递推 \(d_v=O_{T,\Gamma}(t_v)\)。这也控制最优的 \(x_v=(a_v+b_v)/(2t_v)\) 及 \(\beta_v=(a_v-b_v)/\sqrt{t_v}\)。反向试 \(a_v=b_v=t_v\)，有 \(D\succeq\operatorname{diag}(t_v)\)、\(m_0\le\lambda_{\max}(\Gamma)(n-1)\)、\(\delta\sum w\le2n\)。因此最优的行列式除以 \(\prod t_v\) 有统一正下界。Hadamard 加上对角上界及子边贡献 \(a_j/t_v=o(1)\) 使最优的每个 x_v 远离 0。

把 D 按行列各乘 \(t_v^{-1/2}\)，其结果是 \(\operatorname{diag}(2x_v)+O_{T,\Gamma}(\delta^\eta)\)，因为父子非对角是 \(-a_j/\sqrt{t_vt_j}\)。G 只按行乘 \(t_v^{-1/2}\)，第 v 行就是 \(\beta_v u_v-\sum_{j:p(j)=v}(a_j/t_j)u_j\)，其中 \(a_j/t_j=x_j+O_{T,\Gamma}(\delta^\eta)\)。在已知正紧盒上，归一 log-det 和能量能以该误差替换成其对角形式。又 \(\delta\sum w=2x_0+O(\delta^{1/2})\)，得到
\[
 \log\det D-m_\delta-P\log(1/\delta)=
 \sum_v\log(2x_v)-2x_0-
 \sum_v\frac{\|\beta_vu_v-\sum_{j:p(j)=v}x_j u_j\|^2}{2x_v}
 +O_{T,\Gamma}(\delta^\eta).
\]
对任意固定正 x 和任意固定有限 β 取 \(a_v=t_v x_v+\sqrt{t_v}\beta_v/2\)、\(b_v=t_v x_v-\sqrt{t_v}\beta_v/2\)，δ 足够小保证全部为正；上述代入展开同样成立（常数可依赖固定试权）。右侧逐顶点消去 β 即为 Φ，消去时 β 唯一等于给出的投影系数。任取真实最优序列的一个正紧盒极限，对照任意固定试权可知它最大化该极限式，故最大确实取得。Φ 严格凹：平方范数除以正变量是凸透视，合并 \(\sum\log(2x_v)\) 严格凹。故所有序列的极限唯一，且可用固定唯一极值试权给出匹配 \(O(\delta^\eta)\) 下界。最优权因共同正首项而最终全正。若需有限 δ 最优唯一：\(\log\det D\) 对 D 严格凹；给定同一 D 只剩根的两臂分配自由，G 关于 \(a_0-b_0\) 的非零变化在固定 \(D^{-1}\) 下给严格平方项。□

**真实兄弟交叉反控。** 三内点的根两子树，根方向与两子各正交，两个子方向夹余弦 \(\rho\in(-1,1)\)。两种父子角保持完全相同，子方向间 \(\rho\) 可自由变。由严格凹和交换对称，两个子系数同为 y，控制项为 \((1+\rho)y^2/x_0\)。先令 \(y^2=x_0/(1+\rho)\)，再优化 x₀ 得 \(x_0=1,\ y=(1+\rho)^{-1/2}\) 及常数 \(\log(8/(1+\rho))-3\)。故不能把各父子夹角作为充分数据。指数仍为 2，改变的是导纳前因子和值常数。

## 二、两内点最小树：全角度有限公式

根内点 0、子内点 1。三边界位置为 \(-u,+u,2v\)，子试摆在 v；u,v 为单位，\(\gamma=u\cdot v\in[-1,1]\)，\(\sigma=1-\gamma^2\)，0<δ<1。a,b 分别为根去 −u,+u 的边权，c 为内枝，d 为子接 2v 的边权。和上相同 X_δ，允许本节单独讨论正半定 Gram 的共线端点（δ>0 仍有严格试摆）。置
\[
 r=\frac{(1-\delta)\sigma}{\delta},\quad
 x=\frac{2}{3+\sqrt{9+48r}},\quad R=\frac1{\delta(2/3+x)}.
\]
唯一最优为
\[
  a=\tfrac R2(1-x+2\gamma x),\quad b=\tfrac R2(1-x-2\gamma x),
  \quad c=d=2xR,
  \qquad f=2\log(1/\delta)+\log\frac{4x}{(2/3+x)^2}-2 .
\]
若 \(|\gamma|<1\) 四真权全正；精确 \(\gamma=1\) 才有 b=0，\(\gamma=-1\) 才有 a=0。此处允许开一条根叶边，未声称开后整网三物理边界仍互连：局部要求是 D 正定。

**证明。** 写 \(A=a+b,\ \xi=a-b,\ H=c+d,\ k=cd/H\)（D 正定时 H>0）。先消子残差得精确
\[
 \det D=H(A+k),\qquad
 m_0=(c-d)^2/H+\|\xi u-2kv\|^2/(A+k).
\]
也可由 \(D=\left(\begin{smallmatrix}A+c&-c\\-c&H\end{smallmatrix}\right)\) 及两行残差 \(\xi u-cv,(c-d)v\) 直接展开。固定 A,H,k，最优 \(\xi\) 为 \(2\gamma k\) 在 [−A,A] 上的投影。于是罚量 m₀ 的最小值是
\(H-4k+[4\sigma k^2+(2|\gamma|k-A)_+^2]/(A+k)\)。
固定 A,H 增 k 时，m₀ 不增：在截断前其导数是 \(-4+4\sigma(1-A^2/(A+k)^2)\le0\)，截断后是 \(-(5+4|\gamma|)A^2/(A+k)^2\le0\)，分段相接。与此同时 log-det 严格增加，\(\delta(A+H)\) 不变。于是唯一需要的 \(k=H/4\)，即 c=d。令 R=A+k、x=k/R，0<x≤1。缩放 R 时最大取 R=2/M(x)，其中
\[
 M(x)=\delta(1+3x)+(1-\delta)[4\sigma x^2+((1+2|\gamma|)x-1)_+^2].
\]
故只要最小化 \(M(x)/\sqrt x\)。未加末项的唯一极小满足 \(12rx^2+3x=1\)，因此 x≤1/3，而截断墙位于 \(1/(1+2|\gamma|)\ge1/3\)。加非负末项不会动已经未受罚的唯一极小。代回 \(M=\delta(4/3+2x)\)、\(\xi=2\gamma k\)，得到闭式与正性。□

## 三、角度跟着窗口退化时的两个不同阈值

令 δ→0，\(\sigma\sim K\delta^\alpha>0\)（K>0，α≥0，α=0 时需 K≤1）。余弦可能趋 −1；以下称靠共线消失的一臂为小臂，正号时就是 b。

- **0≤α<1：** r→∞，\(x\sim1/\sqrt{12r}\)。根双臂同为 \((3/4)\delta^{-1}(1+o(1))\)，两子边为 \((\sqrt3/(2\sqrt K))\delta^{-(1+\alpha)/2}(1+o(1))\)。值的对数系数为 \((3+\alpha)/2\)，加项为 \(\log(9/\sqrt{12K})-2+o(1)\)。
- **α=1：** r→K，\(x\to2/(3+\sqrt{9+48K})<1/3\)。四权都为正前因子乘 δ⁻¹，值的对数系数为 2。真正交叉窗是**正弦平方与 δ**同阶。
- **α>1：** r→0，x→1/3，且 \(1-3x=12rx^2\)。大臂及两子边均为 \((2/3)\delta^{-1}(1+o(1))\)，而小臂
\[
 \tfrac R2(1-(1+2|\gamma|)x)
      =R(6rx^2+\sigma x/(1+|\gamma|))
      \sim (2K/3)\delta^{\alpha-2}.
\]
因此 α 在 1 和 2 之间时小臂仍发散，α=2 才有有限正极限，α>2 趋零，尽管在每个有限 δ 都没有开边。值的对数系数仍为 2、加项为 \(\log(4/3)-2+o(1)\)。

这区分了值的尺度换挡与真导纳消失，两者不在同一窗口。不能把“给定角度下正”理解为“沿改角路径同样有正下界”。除了显式二内点树，不把该双阈值推广到其他图或多组近共线方向。

## 四、工具、复跑与先行边界

A358 独立标准库：\(\delta,\gamma\) 有理时，\(\texttt{fit}\) 返回二次域精确真权与 \(\det D\)，不靠浮点判断开边。近共线数值接口 \(\texttt{stable}\) 可直接给极小 \(\sigma\)（避免舍入成 1 的余弦），且用无相消的小臂公式；Decimal 输出不是区间证书。最小调用 \(\texttt{stable("1e-20","3e-40")}\)，小臂接近 2。另有 \(\texttt{sibling_profile}\) 精确核三内点的交叉前因子。作者从冷档用全拉普拉斯两行方程独立构造核验算式：126 个有理角与窗口的二次域 KKT 全通过（含共线端点），96 个非最优真实权的目标罚量式精确通过，7 个角度尺度窗、3 个兄弟控制。并非第三方独立复核。工具不负责一般树 Φ 的数值求解。

电网络的最小能量 Schur 消元是既有操作，参看 [Dörfler–Bullo, Kron Reduction of Graphs with Applications to Electrical Networks](https://arxiv.org/abs/1102.2950)；一般半定路径的分数指数现象也有专门研究，见 [Sremac–Woerdeman–Wolkowicz](https://arxiv.org/abs/1908.04357)。#834 已给定正交布置的二进指数与常数；本稿补的是固定非正交的真实联合项（同父子角也可异常数）和上述趋共线**精确有限公式、两个不同尺度**。未在这两篇作者来源见到该同一电网公式，不主张文献穷尽。
