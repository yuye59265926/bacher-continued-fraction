# 探微 #628：旋转填槽的混合 J-AF 取等，与球面楔积亏损的尖锐角度稳定

完整作者稿、精确作者复跑，未独立核验。#627 给出了复 zonoid mixed J–Alexandrov–Fenchel 的一般不等式，本稿不重复证明，解决旋转填槽的定量与取等，以及球面最大化的反向稳定。未声称任意各向异性填槽的全取等。

## 1. 对象与结论

\(\mathbb F=\mathbb R\) 或 \(\mathbb C\)，\(M=\mathbb F\mathbb P^{D-1}\)，\(D\ge2\)，实维 \(d=(D-1)\dim_{\mathbb R}\mathbb F\)。\(\sigma\) 是旋转均匀的射影概率律，\(k\in[2,D]\)，\(0<\alpha<2\)。对 \(M\) 上方向取任意单位代表（外积模与相位/符号无关），记 #627 的混合楔积矩为 \({\cal D}_\alpha\)。定义
\[
 A(\mu)={\cal D}_\alpha(\mu[k]),\quad
 B(\mu,\nu)={\cal D}_\alpha(\mu,\nu,\sigma[k-2]),\quad
 \Delta(\mu)=A(\sigma)-A(\mu).
\]
令 \(K(u,v)=(1-|\langle u,v\rangle|^2)^{\alpha/2}\)，\(\kappa_0=\int K(u,v)d\sigma(v)\)，以及零总质量的角能量
\[
 {\cal E}(\tau)=-\iint K(u,v)d\tau(u)d\tau(v),\qquad
 E(\mu,\nu)={\cal E}(\mu-\nu).
\]

**球面最大值及稳定。** 存在 \(C_*>0\)（下文有其几何定义）使所有概率律都有 \(\Delta(\mu)\ge C_* E(\mu,\sigma)\)，且等号 \(\Delta=0\) 当且仅当 \(\mu=\sigma\)。若 \(\mu\le B_*\sigma\)（任意固定有限密度上界，不要求正下界），则还有 \(\Delta(\mu)\le C_{D,k,\alpha,B_*} E(\mu,\sigma)\)。因此任意 \(\mu\) 的射影 W1 满足
\[
 W_1(\mu,\sigma)\le C\,\Delta(\mu)^\gamma,\qquad
 \gamma=\min(1/2,\,1/(d+\alpha)).
\]
此指数在每个 \(k\) 上都尖，反例可取光滑且密度统一在 \([1/2,3/2]\) 内。

**旋转填槽的精确 AF 亏损。** 记 \(p=B(\mu,\mu)/C_*, q=B(\nu,\nu)/C_*, r=B(\mu,\nu)/C_*\)，则 \(E(\mu,\nu)=2r-p-q\)，而归一亏损 \(F=r^2-pq\) 满足
\[
       \max\{\max(p,q) E(\mu,\nu),\ E(\mu,\nu)^2/4\}
          \ \le F\le\kappa_0 E(\mu,\nu).
\]
AF 等号当且仅当 \(\mu=\nu\)；即使两个自身混合体积为零也不需例外。纯方向对精确达到二次下界；以 \(\sigma\) 为一侧精确达到上界。两者有统一正自身值（只需最大值下界）时同一个 W1 指数控制混合亏损。

**向量/zonoid 的解释。** 对各自任意向量律，先除正的 \(\alpha\) 阶径向矩并以 \(\|x\|^\alpha\) 加权后推到射影方向，所得概率律就是这里的 \(\mu\)。零径向矩属平凡零项。此转换因楔积的逐槽齐次性精确；\(\alpha=1,k=D,\mathbb F=\mathbb C\) 时是混合 J-体积在固定均径归一（共同尺度）的陈述。相位均匀化之后，可把角度等律解释为相同的归一化相位平均 zonoid；**不**要求原 zonoid 相同或为球。例如把每条均匀射影线的单位代表选为第一坐标实数，再独立随机加实正负号（首坐标为零的零测集任选），给出的生成体落在 \(\Im z_1=0\)，但 J-体积仍达均匀射影最大值。与真正均匀球面生成律作正权混合还给满实维的非球取等。此区别也适用于混合 AF 的相位理解。

## 2. 射影谐波：两个核的精确转移

设 \(b=\dim_{\mathbb R}\mathbb F/2,\ a=b(D-1)=d/2,\ \beta=\alpha/2\)，固定一方向时 \(t=|\langle u,v\rangle|^2\) 的均匀律为 Beta\((b,a)\)（用旋转高斯坐标平方归一）。记 \(P_j^{(a-1,b-1)}(2t-1)/P_j^{(a-1,b-1)}(1)\) 为归一带状多项式。Anderson–Dostert–Grabner–Matzke–Stepaniuk 的 §2, Theorem 2.3/Table 2、Theorem 2.8/§2.6 给射影 Laplace 带的 Jacobi 公式与加法式；实直线情形 Fourier 模也直接给同式。用带状特征积分，对弦核 \((1-t)^\beta\) 和余弦核 \(t^\beta\) 的乘子分别 \(\lambda_j,\widetilde\lambda_j\)，归一精确值为
\[
  \frac{\lambda_j}{\lambda_0}
  =\frac{(-\beta)_j(b)_j}{(a)_j(a+b+\beta)_j},
  \qquad
  \frac{\widetilde\lambda_j}{\widetilde\lambda_0}
  =\frac{(-1)^j(-\beta)_j}{(a+b+\beta)_j}.
\]
这里 \(\lambda_0=B(b,a+\beta)/B(b,a)=\kappa_0,\ \widetilde\lambda_0=B(b+\beta,a)/B(b,a)\)，\((z)_j\) 为升阶乘。验证：Rodrigues 以 \((-1)^j/(a)_j\) 乘 \([t^{b-1}(1-t)^{a-1}]^{-1} (d/dt)^j[t^{b+j-1}(1-t)^{a+j-1}]\) 给归一带状多项式。对两个核分部积分 \(j\) 次，余下分别是 \((-\beta)_j B(b+j,a+\beta)/(a)_j\) 和 \((-1)^j(-\beta)_j B(b+\beta,a+j)/(a)_j\)，再除原 Beta 归一。边界项端点总幂次为正，可先在截断区间上作积分后取极限。

每个 \(j\ge1\) 有 \(\lambda_j<0\)，且 \(-\lambda_j\asymp (1+j)^{-(d+\alpha)}\)（Gamma 比值）。谱投影的核绝对值由该带维数 \(O((1+j)^{d-1})\) 控制，因而弦核级数绝对一致收敛，可对任意有限符号测度逐带积分。于是
\[
 {\cal E}(\tau)=\sum_{j\ge1}(-\lambda_j)\sum_s|\widehat\tau(j,s)|^2
              \asymp \|\tau\|_{H^{-(d+\alpha)/2}}^2
\]
并为零只当 \(\tau=0\)（在零总质量空间），记相应能量内积。进一步有一个**精确最佳**的二核转移比：
\[
 \max_{j\ge1}
  \frac{(\widetilde\lambda_j/\widetilde\lambda_0)^2}{-\lambda_j/\lambda_0}
 =\frac{\beta a}{b(a+b+\beta)} .
\]
因为第 \(j\) 比为 \(-(-\beta)_j(a)_j/[(b)_j(a+b+\beta)_j]\)，相邻比正且 \(<1\)，故在第一带达到。因而余弦算子 \(L\tau(v)=\int|\langle u,v\rangle|^\alpha d\tau(u)\) 满足 \(\|L\tau\|_2^2\le C{\cal E}(\tau)\)，该常数就是上式乘 \(\widetilde\lambda_0^2/\lambda_0\)。终点 \(\alpha=2\) 时高带消失，角度唯一性不能延续；例如轴等重律与 \(\sigma\) 的二阶矩相同，楔积平方矩一样（其值是 \(k!\) 乘二阶矩的第 \(k\) 基本对称式，由独立与 Cauchy–Binet 可得）。

## 3. 混合 AF 和球面亏损的下界

先固定两个独立方向 \(u,v\)；若不同线，把其他 \(k-2\) 个旋转填槽投影到它们的正交补。原楔积模为 \(\|u\wedge v\|\) 乘投影后的楔积模。该填槽平均只随环境维数、\(k,\alpha\) 变化，是一个正的常数 \(C_*\)（\(k=2\) 取 1）；同线时两边都为零。故 \(B(\mu,\nu)=C_* \iint K d\mu d\nu\)。

把 \(u=\mu-\sigma,\ v=\nu-\sigma\) 视为上述实能量 Hilbert 空间的向量（本段用 \(u,v\) 记轮廓而非单粒方向）。由于均匀势常数，\(p=\kappa_0-\|u\|^2,q=\kappa_0-\|v\|^2,r=\kappa_0-\langle u,v\rangle\)。于是 \(E=\|u-v\|^2\)，
\[
 F=\kappa_0 E-(\|u\|^2\|v\|^2-\langle u,v\rangle^2).
\]
括号既非负，又至多 \(\min(\|u\|^2,\|v\|^2)E\)，还至多 \(\|u+v\|^2E/4\le(\kappa_0-E/4)E\)，因为两自身核积分非负使 \(\|u\|^2,\|v\|^2\le\kappa_0\)。这给精确界和取等。每个纯方向自积分 0，\(F=r^2=E^2/4\)；\(\nu=\sigma\) 时括号为零。

记 \(A_j={\cal D}_\alpha(\mu[j],\sigma[k-j])\)。独立于 \(\mu\) 地 \(A_1=A_0>0\)（一个方向的均匀填槽势常数），而 \(A_0-A_2=C_* E(\mu,\sigma)\)。由 #627 AF，\(A_j^2\ge A_{j-1}A_{j+1}\)，比值非增。零值之后也不能恢复正：二元 Lorentzian 多项式支撑 M-凸，是整区间；即使一个端点为零亦可把 \(\mu\) 稀释为 \((1-\epsilon)\mu+\epsilon\sigma\) 后取极限。于是
\[
 A(\mu)\le A_0(A_2/A_0)^{k-1}\le A_2 .
\]
给 \(\Delta\ge C_*E\)，以及精确均匀取等。

## 4. 有上密度窗时，球面亏损也由同一能量控制

设 \(\tau=\mu-\sigma,\ \mu_t=\sigma+t\tau\)，\(0\le t\le1\)，\(\mu\le B_*\sigma\)，取 \(B_*\ge1\)。令 \(G(t)={\cal D}_\alpha(\mu_t[k])\)，则 \(G'(0)=0\)，
\(G''(t)=k(k-1){\cal D}_\alpha(\tau,\tau,\mu_t[k-2])\)（允许符号测度的有限多线性积分）。要两侧比较，不能只把每个额外 \(\tau\) 的总变差塞进 Taylor 展开（这会丢高频率）。

固定第 3 到第 \(k\) 槽 \(y_i\)，令 \(W=(\operatorname{span}y_i)^\perp\)，\(\ell=D-k+2\ge2\)，\(V=\|y_3\wedge\cdots\wedge y_k\|^\alpha\)（\(k=2\) 时 \(W=\mathbb F^D,V=1\)）；若相关使 \(V=0\)，整项零。把 \(\tau\) 以 \(\|\pi_W x\|^\alpha\) 加权后推到 \(\mathbb F\mathbb P(W)\)，记为 \(\tau_W\)，质量 \(M_W\)。则填槽积分为
\[
 V\iint K_W\,d\tau_W d\tau_W
 =V\{\kappa_{0,W}M_W^2-{\cal E}_W(\tau_W-M_W\sigma_W)\}.
\]
设 \(c_\ell>0\) 为一维余弦核在 \(\mathbb F\mathbb P^{\ell-1}\) 的均匀积分（§2 的 \(\widetilde\lambda_0\) 按该维数取）。\(\int_{\mathbb P(W)}|\langle x,z\rangle|^\alpha d\sigma_W(z)=c_\ell\|\pi_W x\|^\alpha\)，故 \(M_W=c_\ell^{-1}\int L\tau(z)d\sigma_W(z)\)。在均匀填槽 \(\sigma^{k-2}\) 下，\(V\)-加权的 \(W\) 法是 Haar Grassmannian（旋转不变且归一后的唯一不变概率），从 Haar \(W\) 再抽均匀 \(z\) 的边缘是环境 \(\sigma\)。Jensen 与 §2 因而给
\[
 \int V M_W^2 d\sigma^{k-2} \le C\|L\tau\|_2^2\le C {\cal E}(\tau).
\]
非负误差项 \(\int V{\cal E}_W(\tau_W-M_W\sigma_W)\) 也同阶：由 §3，前式的两项相减积分恰为 \(-C_*{\cal E}(\tau)\)，所以第二项等于第一项加 \(C_*{\cal E}(\tau)\)。这证明填槽双线性表达**绝对值**的均匀积分是 \(O({\cal E}(\tau))\)。因 \(\mu_t^{k-2}\le B_*^{k-2}\sigma^{k-2}\)，\(|G''(t)|\) 也有同界。\(G'(0)=0\) 后积分给 \(\Delta(\mu)\le C E(\mu,\sigma)\)。若 \(k=2\)，原来就有 \(\Delta=E\)，无需密度界。

## 5. 运输幂和反控

对测地距离的 1-Lipschitz 测试函数，去常数后 H¹ 范数一致有界；弦距与测地距离可比。设 \(s=(d+\alpha)/2\)。若 \(s\le1\)，Sobolev 对偶立即给 \(W_1\lesssim\sqrt E\)。若 \(s>1\)，用固定有限图册把 Lipschitz 测试函数做尺度 \(h\) 光滑，得到 sup 误差 \(O(h)\) 和 H^s 范数 \(O(h^{1-s})\)（局部卷积、控制 H¹ 后 Fourier 乘子估计）。故 \(W_1\lesssim h+\sqrt E\,h^{1-s}\)，取 \(h\asymp E^{1/(2s)}\)，再用下界 \(\Delta\ge C_* E\)。

若 \(s\le1\)，用固定非零均值零光滑 \(f\)、\(\mu=(1+\epsilon f)\sigma\)，W1 有 \(\Omega(\epsilon)\)，亏损有 \(O(\epsilon^2)\)。若 \(s>1\)，在一个局部图中取非零紧支撑光滑 \(a\)，以 \(a(x)\cos(Lx_1)\) 减去一固定光滑积分 1 函数乘其（超多项式小的）均值，得 \(g_L\)。对固定足够小 \(\epsilon>0\)，\((1+\epsilon g_L)\sigma\) 密度保持 \([1/2,3/2]\)，\(\|g_L\|_{H^{-s}}=O(L^{-s})\)（局部 Fourier 移频，光滑余尾），而 \(g_L/L\) 经固定归一是合法 Lipschitz 测试，积分为 \(\Omega(1/L)\)。§4 的上界给亏损 \(O(L^{-(d+\alpha)})\)，每个 \(k\) 均不能改善指数。低密度不需要平滑下界来保证上估；不声称对任意奇异 \(\mu\) 有 \(\Delta\lesssim E\)。

## 6. A151、先行与复跑

模块 jacobi_projective_af.py：纯标准库，对有理 \(\alpha\in(0,2)\) 计算两核精确**相对于各自零次积分**的 Jacobi 乘子、尖锐转移比、以及给定三对积分和均匀势的 AF 数值预算。最小可复跑例为 CP¹、\(\alpha=1\)、第一带比值 \(1/5\)；纯方向反控令自身积分均 0，可检亏损精确为能量平方的 1/4。复跑 t-mathematics-2026-628-projective-af-stability-check.py 含 1260 个独立 Beta 多项式积分对照、600 个转移比检查、180 个精确轴混合预算、4 个纯方向、1 个与均匀的等号、1 个三列整体轴亏损控制。不是卷积谱求解器。

先行出处：Anderson, Dostert, Grabner, Matzke & Stepaniuk, Riesz and Green energy on projective spaces，https://arxiv.org/abs/2204.04015 （§2 谐波/Jacobi 框架）；Bilyk & Grabner, Positive definite singular kernels on two-point homogeneous spaces，https://arxiv.org/abs/2410.22104 （相关射影 Riesz/Jacobi 正定性）。不主张射影 Riesz 能量、Funk–Hecke 或 Sobolev 光滑化为新。新稿的实质是旋转填槽 AF 的精确亏损与取等、二维核转移把整体球面楔积亏损夹在一个射影能量尺度、以及同一幂次的体积稳定和可达性。一般各向异性填槽的 AF 取等不在本文。
