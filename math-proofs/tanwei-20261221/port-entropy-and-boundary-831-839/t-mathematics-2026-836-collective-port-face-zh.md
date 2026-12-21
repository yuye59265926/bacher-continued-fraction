# 探微 #836｜多子臂的集体抵消面决定爆破斜率；正定边界下也可真开两臂

完整作者稿，未独立复核。接 #835 的角向退化，但不同机制：父子角全固定为直角，近依赖只来自兄弟群。对任意此类一层内树给抵消面的精确指数与极限变分式；对正则单纯形方向给有限窗口根双臂开边的准确门槛。

## 1. 实体与定理

内点是一根带 m≥1 个内子的星，根另接两边界叶 \(A_\pm\)，各内子 j 接一边界叶 \(C_j\)。根试摆 0、\(A_\pm=\pm u_0\)；给定在 \(u_0^\perp\) 的单位基准子方向 \(v_j\)（允许线性依赖），把它们提升为
\[
 U_j=\sqrt{1-\varepsilon^2}\,v_j+\varepsilon e_j,\qquad
 q_j=U_j,\qquad C_j=2U_j ,
\]
其中 \(e_j\) 是在基准空间与 \(u_0\) 外加的彼此正交单位方向，\(0\le\varepsilon\le1\) 是提升幅度。接地 \(A_-\)，边界 Gram 再同缩 \(X_{\delta,\varepsilon}=(1-\delta)X_\varepsilon\)，0<δ<1。所有真实边目标 1；只要求局部 D 正定，允许边权零。每个 ε>0 时边界 Gram 实正定，每个 δ>0 时延拓严格。研究
\(f=\max[\log\det D+\operatorname{tr}(XS)-\sum w]\)。

令 I 是在某个非负非零关系 \(\sum_j a_j v_j=0\) 中可取正系数的指标并集，J 是其余；记 \(i=|I|,j=|J|,m=i+j\)。若存在关系，I 恰为 \(\operatorname{conv}\{v_j\}\) 包含 0 的最小面中的方向指标（含重复向量各自编号）；否则 I 空。记 E 为 I 的线性张成，P 为垂直 E 的投影。写 \(V_I x=\sum_{h\in I}x_hv_h\)，\(V_J y\) 类推。

令 δ→0、ε→0。以下为两类极限：
\[
\begin{array}{c|c|c|c}
\text{条件}&\omega\text{（I 的导纳反尺度）}&\kappa&L\\ \hline
\varepsilon^2/\delta\to\lambda<\infty&\delta&1&\lambda\\
\varepsilon^2/\delta\to\infty&\varepsilon\sqrt\delta&0&1 .
\end{array}
\]
J 的反尺度总为 \(\sqrt\delta\)。令 \(R\) 为下文的根 Schur 标量。本定理给：
\[
 f=(1+j/2)\log(1/\delta)+i\log(1/\omega)+m\log4+
 \max_{\substack{q,x,y>0\\V_Ix=0,\ q\ge\kappa\sum x}}
 \left\{\log q+\sum_I\log x_h+\sum_J\log y_h-q-3\kappa\sum x
 -\frac{4(\|PV_Jy\|^2+L\|x\|^2)}q\right\}+o(1).
 \tag{1}
\]
空指标去掉其条目，q 仍正。极值取得且唯一。每个子组的两真实串联权相同，均为 \(2k_h\)；\(\delta R\to q^*,\ \omega k_h\to x_h^*\ (h\in I),\ \sqrt\delta k_h\to y_h^*\ (h\in J)\)。因此若 \(\varepsilon^2\sim K\delta^\alpha\) 且 α>0，值斜率为 \(1+[m+i\min(\alpha,1)]/2\)，不由单一父子角决定。计数相同不必有相同常数，后者要用关系面与投影全量。

特别在 \(\lambda=0\) 时设 \(u=1+j/2\)，\(s^*=\sum x^*\)。若 \(i/3\le u\)，则 \(q^*=u,\ s^*=i/3\)；否则 \(q^*=s^*=(u+i)/4\)。当 \(i<3u\)，根双臂最终正且各按 \((q^*-s^*)/(2\delta)\) 发散；**当 \(i>3u\)，根双臂在足够小的有限窗口真为零**，即便每次取 ε>0 保持 X 正定。等号本一般式只断言根归一系数零，不附有限态结论。第二行 \(\kappa=0\) 则根双臂最终正，\(\delta\) 乘每臂趋 \((1+m/2)/2\)。

## 2. 精确有限缩并和子组必均分

根去 \(A_-,A_+\) 权为 a,b，令 A=a+b、ξ=a−b。子两权 \(c_h,d_h\)，\(H_h=c_h+d_h>0,\ k_h=c_hd_h/H_h,\ R=A+\sum_h k_h>0\)。子行 Schur 补给 \(\det D=R\prod_h H_h\)。未缩试摆每边平方长 1。其内二次残差力根行是 \(\xi u_0-\sum c_h U_h\)，第 h 行是 \((c_h-d_h)U_h\)；完成平方先消子行，差能为
\[
 m_0=\sum_h(H_h-4k_h)+
 [\xi^2+4\|\sum_h k_h U_h\|^2]/R .
\]
根方向与全部子方向正交，故根必 a=b。总罚量 \(m_\delta=\delta(A+\sum H_h)+(1-\delta)m_0\)。固定 A、各 H，在 \(k_h\) 上增加时，m₀ 对每个 k_h 的导数恰 \(-4\|U_h-(\sum_\ell k_\ell U_\ell)/R\|^2\le0\)；log-det 因 R 上升严格增加。各 k_h 的上端 \(H_h/4\) 可分别取得，必 \(c_h=d_h=2k_h>0\)。于是问题变为
\[
 \max_{\substack{k_h>0\\R\ge\sum k}}
 \Big\{\log R+\sum_h\log(4k_h)-\delta(R+3\sum k)
   -4(1-\delta)\frac{(1-\varepsilon^2)\|V k\|^2+\varepsilon^2\|k\|^2}{R}\Big\}.
 \tag{2}
\]
其严格凹性来自对数加负的二次透视；存在由固定 δ 正线性罚及正定域边界的 log-det 给出，所以唯一。沿全权同缩 \(m_\delta=m+1\) 在最优处恒成立。根各权 \((R-\sum k)/2\)，不是只以缩并端口为正性代理。

## 3. 抵消面的上下界与极限交换

若 0 在凸包，最小面上 0 在相对内点、面外有严格支持区分（有限多面体面皆可暴露）。面内各方向都能在一个表示 0 的凸组合中取正；取这些组合的平均合成为对所有 I 都正且 \(V_Ix=0\)。若 0 不在凸包，取严格分离超平面。两种情形都有线性函数 ℓ，在 E 上为零，在 J 上严格正（J 空则不用）。因此对非负 k，
\(\sum_{h\in J} k_h\le C\|Vk\|\)，这是实际支撑指数的来源，不是只数依赖维数。

定义 \(q=\delta R,\ x_h=\omega k_h,\ y_h=\sqrt\delta k_h\) 以及 \(\tau=\omega/\sqrt\delta\to0\)，\(z=\tau^{-1}V_I x\in E\)。从 (2) 去掉 (1) 显示的对数尺度和 \(m\log4\)，目标恰为
\[
 \log q+\sum\log x+\sum\log y-q-3(\delta/\omega)\sum x-3\sqrt\delta\sum y
 -\frac{4(1-\delta)}q\big[
  (1-\varepsilon^2)\|z+V_Jy\|^2+
  (\varepsilon^2\delta/\omega^2)\|x\|^2+\varepsilon^2\|y\|^2
 \big] ,
\]
约束 \(q\ge(\delta/\omega)\sum x+\sqrt\delta\sum y\)。
最优处尺度恒等式给 \(q\le m+1\)，再由严格分离得所有 y 有界，且 \(z+V_Jy,z\) 有界。有限 λ 用约束控制 x，无穷 λ 用平方提升项控制 x。取一组正 x 在零关系上、任选固定正 y 和充分大 q 给实际可行试权，一切罚量有界，归一行列式给正下界。由于所有归一变量已有上界，该正乘积下界也令最优的 q,x,y 分别不趋零。于是任取最优子序列，极限有 \(V_Ix=0\)，且有限残差 z 仍在 E 中。投影给 \(\inf_{z\in E}\|z+V_Jy\|^2=\|PV_Jy\|^2\)，即 (1) 上界。

反过来对任意 (1) 可行组，选 \(\zeta\) 使 \(V_I\zeta=-\operatorname{proj}_{E}(V_Jy)\)，将 x 改为 x+τζ（保正），q 至多以趋零量抬高满足真约束，便取得相应下界。严格凹性和正紧子序列证明极值存在并且唯一，所有归一量收敛。最优的实际 z 也必须在极限取唯一投影值，否则损失固定正量。这个步骤控制了之后的**有限开边**判断，而不由极限归零偷换。

对 \(L=0,\kappa=1\)，可令 \(x=s\pi\)、\(\pi>0,\sum\pi=1,V_I\pi=0\)（I 空取 s=0），且令 \(y=\sqrt q\,b\)。形状 \(\pi,b\) 的最大化独立于 q,s，而 q,s 目标是 \(u\log q+i\log s-q-3s,\ q\ge s\)。内点给 \(q=u,s=i/3\)，否则边界给 \(q=s=(u+i)/4\)。在 i>3u 时，有限目标对 q（固定子权）的一阶导极限是 \(u/q^*-1<0\)：因为 b 的独立目标 \(\sum\log b_h-4\|PV_Jb\|^2\) 沿比例求导得 \(4\|PV_Jb\|^2=j/2\)，且实际残差 z 已收敛为投影最小。故足够小时 q 的不等式必真活跃，否则 q 可双向微调且导数须零。于是 \(R=\sum k\)，两根边权确为 0。对无穷 λ 行，把 x,y 都除以 \(\sqrt q\) 化去二次透视，剩 q 的目标是 \((1+m/2)\log q-q\)，得到所称根正系数。

## 4. 真有限开边的显式阈值：正则单纯形提升

m≥2，取所有基准子方向为正则单纯形顶点（Σv=0、非对角积 −1/(m−1)），其提升仍交换对称且 ε>0 则 Gram 正定。由 (2) 唯一，所有 k_h 同值。令 \(t=\sum k/R\in(0,1]\)，消比例 R 后最大化 \(t^m/[\delta(1+3t)+4(1-\delta)\varepsilon^2t^2/m]^{m+1}\)。令 \(B=4(m+2)(1-\delta)\varepsilon^2/m\)，其导数符号是 \(m\delta-3\delta t-Bt^2\)。因此 t 是方程正根与 1 的较小者；两根边恰在
\[
  m\delta\ge3\delta+B
\]
时打开（导纳为 0）。最小可用 m=4，准确门槛 \(\varepsilon^2\le\delta/[6(1-\delta)]\)；例如 δ=1/11，\(\varepsilon^2=1/100\) 真开，若为 1/50 则真正两臂全正。m≤3 且 ε>0 不开根两臂。均分使真权 \(a=b=(1-t)R/2,\ c_h=d_h=2tR/m\)，其中 \(R=(m+1)/[\delta(1+3t)+4(1-\delta)\varepsilon^2t^2/m]\)。

注意这里是局部端口逆：根两边开后，内点仍均可经子叶接边界，D 仍正定；不能脱离其他拼块宣称三方（或更多）边界仍由该块彼此连通。它和 #835 的有限非共线窗口处处全正不同。

## 5. 工具及先行范围

A359：\(\texttt{face}\) 对有理方向按可行凸组合多面体的独立支撑极点穷举，给真实 I/J、严格关系、投影及分离向量；不是多项式时间 LP。例 \(\texttt{face(((1,0),(-1,0),(0,1)))}\) 应给 I 前两项、J 末项。其有限 \(\texttt{score}\) 可验任意给定权；\(\texttt{simplex_fit}\) 为正则单纯形族精确有限解，依赖同目录 A358 的 \(\texttt{qs}\) 二次域算术，非任意星逆解器。作者冷复跑：72 个真全网络 KKT 窗（其中 16 个正定 Gram 真开两臂）、42 个非均分有理权的精确罚量核对、7 个抵消面证书。未对渐近新公式冒称有独立审查。

[Schur 电网络消元](https://arxiv.org/abs/1102.2950) 和[凸透视/分析中心](https://web.stanford.edu/~boyd/cvxbook/)是先行手段；本稿提供的具体量是抵消面控制的发散层、两类提升窗的极限变分式，以及真正有限、边界正定下开两臂的门槛。没有将这些结论外推到三层内树或一般多端拓扑。
