# 探微 #630：独立全支撑填槽的复混合 AF 取等，及远离 Haar 时的锚定稳定

完整作者稿及作者复跑，未独立复核。承接 #627 的复混合 J-AF、#628 的旋转取等、#629 的近 Haar 窗口。这里不再要求接近 Haar，但必须区分**独立全支撑**（取等）和**独立两侧密度界**（定量）；不把结论扩到相关填槽。

## 1. 陈述

设环境为 \(\mathbb F\mathbb P^{D-1}\)，\(\mathbb F=\mathbb R,\mathbb C,\ 2\le k\le D,\ 0<\alpha<2\)，概率方向律取任意单位代表。第 3 至第 \(k\) 槽为相互独立的角度概率 \(\lambda=(\lambda_3,\ldots,\lambda_k)\)，记
\[
 B_\lambda(\mu,\nu)
 ={\cal D}_\alpha(\mu,\nu,\lambda_3,\ldots,\lambda_k),\qquad
 G_\lambda(\mu,\nu)=B_\lambda(\mu,\nu)^2
                 -B_\lambda(\mu,\mu)B_\lambda(\nu,\nu).
\]
\(\sigma\) 为 Haar 射影律，\(C_*\) 为 #628 的 Haar 填槽常数，\(\kappa_0\) 为弦核的均匀势。弦核角能量 \(E={\cal E}(\mu-\nu)\) 同 #628。若来自原向量，要先以 \(\|x\|^\alpha\) 加权并除以该径向矩，再推到射影空间；零矩槽为独立平凡情形。

1. **全支撑精确取等。** 若每个填槽 \(\lambda_i\) 的拓扑支撑是整个射影空间（不需密度；可数稠密原子也可），则 \(G_\lambda=0\) 当且仅当 \(\mu=\nu\)。在复 zonoid、\(\alpha=1,k=D\)，这是归一角轮廓相同，不要求原体相位相同。
2. **固定方向降维版本。** 若一部分填槽是线性独立的确定方向，先投影到其正交补并按投影长度的 \(\alpha\) 次加权；只要求其余填槽在降维后的射影支撑全。只要前两槽投影质量非零，等号恰为投影后的归一角轮廓相同，不必原角轮廓相同。固定向量相关或前槽投影质量为零时是平凡零等号。
3. **任意远离 Haar 的两侧密度窗口。** 若每个 \(\lambda_i\) 相对 \(\sigma\) 密度介于共同常数 \(0<l\le1\le u<\infty\)，不需 \(u/l\) 接近1。若 \(\max(B_\lambda(\mu,\mu),B_\lambda(\nu,\nu))\ge\eta>0\)，则
\[
 c_{D,k,\alpha,l,u,\eta}\,E
     \ \le\ G_\lambda(\mu,\nu)\ \le\
 C_{D,k,\alpha,l,u}\,E .
\]
常数可具体选择，见 §5。继而以 \(d=\dim_\mathbb R\mathbb F\mathbb P^{D-1}\) 计，W1 对 AF 亏损的幂 \(\min(1/2,1/(d+\alpha))\) 成立，并可在每个固定填槽下用一致正的光滑前槽密度达到。非退化自身下界是定量命题假设，不是定性取等假设。#629 中超窗后的未锚定二次型可为正，与这里的锚定结论不矛盾。

## 2. 锚定二次型的基本事实

将每个槽线性延拓到有限实符号测度（角空间紧）。对任一独立填槽双线性型 \(B\)，任取正测度 \(s\) 且 \(B(s,s)>0\)，定义
\[
      Q_{B,s}(t)=B(t,s)^2/B(s,s)-B(t,t).
\]
由 #627 AF 得 \(Q_{B,s}\ge0\) 对所有符号 \(t\)：先用能支配 \(\epsilon |t|\) 的锚 \(s+\epsilon'|t|\)，用正对 \((s+\epsilon'|t|)+\epsilon t,\ s+\epsilon'|t|\) 展开 AF，再让 \(\epsilon'\downarrow0\)。因此 \(s^\perp\) 上 \(-B\) 半正，适用 Cauchy–Schwarz。若 \(B(t,s)=B(t,t)=0\)，则 \(B(t,\cdot)=0\)：先在 \(s^\perp\) 上由 Cauchy–Schwarz 消掉，再加 \(s\) 分量。\(Q_{B,s}\) 对给 \(t\) 添加任意 \(s\) 倍数不变。

## 3. 一个填槽的等号传递

先令所有填槽全支撑。此时相异射影原子 \(x\ne y\) 有 \(B_\lambda(\delta_x,\delta_y)>0\)：可选其余方向使全部线性独立，再取开邻域，独立全支撑使该事件正质量。因此自身值为零恰在纯射影原子。两前槽都是纯射影点时，等号 iff 同一线；只一个自身为零且另一为正时交值正、无等号。故以下可取 \(\nu\) 正自身值。

若 AF 取等，令 \(s_0=\mu-c\nu,\ c=B_\lambda(\mu,\nu)/B_\lambda(\nu,\nu)\)。由 §2，\(s_0\) 在 \(B_\lambda\) 的核内。任选第 \(i\) 个填槽 \(\lambda_i\)，写 \(B_z\) 为只把它改成方向原子 \(\delta_z\) 的形式。关键是利用**楔积矩的槽对称性**交换该槽和一个前槽：
\[
        B_z(s_0,\lambda_i)=B_\lambda(s_0,\delta_z)=0 \quad\text{对所有 }z.
\]
同时 \(B_z(\lambda_i,\lambda_i)>0\)：固定 \(z\) 后，另外的 \(k-1\) 个全支撑独立方向可在一组开邻域中补成线性独立。因此 \(B_z(s_0,s_0)\le0\)，其按 \(\lambda_i\) 平均却为零（原二次值），故由连续和全支撑对每个 \(z\) 都为零。再次用 §2，\(s_0\) 在每个 \(B_z\) 的核中。于是把填槽改成 Haar，\(s_0\) 仍在核内。其余填槽各做一次，得到 Haar 情形。

对 Haar 形式，一次跟 \(\sigma\) 配对即知 \(s_0\) 总质量为零（均匀势正）；二次配对由 #628 的严格弦核谱得 \(s_0=0\)。概率归一后 \(c=1\)，即 \(\mu=\nu\)。反向显然。若一部分填槽为确定线，用固定向量的楔积将其他槽投影到正交补，并按投影长度幂推前；原体积只是共同常数乘投影体积。全支撑原角测度的非零投影加权角测度仍全支撑正交补：每个非空开集从位于正交补内的单位点有一个正投影长度开邻域原像。于是得到 §1 的降维版。例：固定 \(e_3\) 时，\(\{e_1,e_2\}\) 两线等重与 \(\{e_1+e_3,e_2+e_3\}\) 两线等重有同一归一投影角轮廓，原轮廓不同却取等。

## 4. 锚定亏损的单槽传递（不限接近 Haar）

现在每个填槽只要求 \(\lambda_i\ge l\sigma\)，\(l>0\)，这一节尚不要上界。锚统一取 \(\sigma\)。设 \(A_0={\cal D}_\alpha(\sigma[k])=C_*\kappa_0>0\)，\(a_0=l^{k-1}A_0\)。所有二次型核在单位样本上取值至多 1。按填槽密度下界，\(B_\lambda(\sigma,\sigma)\ge a_0\)，且任何单槽替换 \(B_z\) 都有 \(B_z(\lambda_i,\lambda_i)\ge a_0\)。后一式在其余 \(k-3\) 槽与两个 \(\lambda_i\) 各抽出 Haar 部分（共 \(k-1\)），固定 \(z\) 时所有其他 Haar 给相同 \(A_0\)。任一已替换为 Haar 的槽仍有原下界 \(l\)。

给定符号 \(t\)，先减一个 \(\sigma\) 倍数，得到 \(t_0\) 使 \(B_\lambda(t_0,\sigma)=0\)。写 \(\delta=Q_{B_\lambda,\sigma}(t)=-B_\lambda(t_0,t_0)\)。令
\[
 a_z=B_z(\lambda_i,\lambda_i),\qquad f_z=B_z(t_0,\lambda_i)=B_\lambda(t_0,\delta_z),
 \quad \gamma_z=t_0-(f_z/a_z)\lambda_i .
\]
利用 \(B_\lambda(\delta_z,\delta_z)=0\)，将 \(\delta_z\) 投影到锚正交超平面，在 \(-B_\lambda\) 下应用 Cauchy–Schwarz 得 \(|f_z|^2\le\delta/a_0\)。\(\gamma_z\) 在局部锚 \(\lambda_i\) 正交超平面，\(d_z=-B_z(\gamma_z,\gamma_z)\ge0\)。原填槽平均给
\[
 \int d_z\,d\lambda_i(z)=\delta+\int f_z^2/a_z\,d\lambda_i(z)
           \le (1+a_0^{-2})\delta.
\]
故 \(\int d_zd\sigma(z)\le D_0\delta,\ D_0=(1+a_0^{-2})/l\)。若 \(B'\) 把 \(\lambda_i\) 改为 Haar，则 \(-B'(t_0,t_0)\le D_0\delta\)。交叉项：由局部 \(-B_z\) 在 \(\lambda_i^\perp\) 上 Cauchy–Schwarz，\(|B_z(\gamma_z,\sigma)|\le\sqrt{d_z/a_0}\)，并且 \(|f_z/a_z|\le \sqrt\delta/a_0^{3/2}\)。求平均得
\[
 |B'(t_0,\sigma)|\le
       \left(\sqrt{D_0/a_0}+a_0^{-3/2}\right)\sqrt\delta .
\]
\(B'(\sigma,\sigma)\ge a_0\) 及 \((p+q)^2\le2p^2+2q^2\) 给
\[
       Q_{B',\sigma}(t)\le C_{\rm step}\,Q_{B_\lambda,\sigma}(t),
       \quad C_{\rm step}=D_0+2D_0/a_0^2+2/a_0^4 .
\]
反复替换 \(k-2\) 次得锚定型全局下界
\[
 Q_{B_\lambda,\sigma}(t)\ge
        C_* C_{\rm step}^{-(k-2)}\,{\cal E}\big(t-t(M)\sigma\big),
\]
因为 Haar 锚定型恰等于右边的能量乘 \(C_*\)（替换因子除外）。这个界仅需密度地板、并无接近 Haar 条件；它约束的是锚定后的亏损，不是 #629 的未锚定二次型。

## 5. 从锚定亏损回到双侧 AF

添加上界 \(\lambda_i\le u\sigma\)，写 \(l_*=l^{k-2},u_*=u^{k-2}, {\cal R}\) 为 #629 的首带转移常数，\(U=u_*+(u_*-l_*){\cal R}\)。由 #629 **不带窗口假设的双边预算**，对任意零质量 \(x\)，\(|B_\lambda(x,x)|\le C_*U\,{\cal E}(x)\)，所以同样有极化界 \(|B_\lambda(x,y)|\le C_*U\sqrt{{\cal E}(x){\cal E}(y)}\)。这一绝对界只用上下密度，不要求零质量非正。#629 的同一交叉预算给对任意概率 \(\nu\)
\[
 |B_\lambda(x,\nu)|\le M\sqrt{{\cal E}(x)},\qquad
 M=C_*\sqrt{\kappa_0}\big(U+(u_*-l_*)\sqrt{\cal R}/2\big)
\]
（把 \(\nu=\sigma+(\nu-\sigma)\)，而后者能量至多 \(\kappa_0\)）。

不妨 \(g=B_\lambda(\nu,\nu)\ge\eta\)。取 \(t=\mu-c\nu\)，\(c=B_\lambda(\mu,\nu)/g\)，\(t^\circ=t-t(M)\sigma\)，\(\delta'=G_\lambda/g=-B_\lambda(t,t)\)。在 \(\nu^\perp\) 上作 Cauchy–Schwarz 得
\[
 Q_{B_\lambda,\sigma}(t)\le
   \delta'\,B_\lambda(\nu,\sigma)^2/[g B_\lambda(\sigma,\sigma)]
   \le G_\lambda/(\eta^2 a_0).
\]
因为 \(B_\lambda(t,\nu)=0\)，\(|1-c|=|B_\lambda(t^\circ,\nu)|/B_\lambda(\sigma,\nu)\le M\sqrt{{\cal E}(t^\circ)}/a_0\)，这里 \(B_\lambda(\sigma,\nu)\ge l_* C_*\kappa_0\ge a_0\)。再用 \(\mu-\nu=t^\circ+(1-c)(\sigma-\nu)\) 的能量三角得
\[
 E\le
   \frac{(1+M\sqrt{\kappa_0}/a_0)^2 C_{\rm step}^{k-2}}
        {C_*\eta^2a_0}\,G_\lambda .
\]
上界直接以 \(x=\mu-\nu\) 展开 \(G_\lambda=B_\lambda(x,\nu)^2-g B_\lambda(x,x)\) 得 \((M^2+C_*U)E\)。由 #628 的 Sobolev 与 W1 界，\(\mu,\nu\) 双方概率时仍用同一个零质量测度的论证；取 \(\nu=\sigma\) 的低振幅或局部高频例可保持 \(\eta>0\) 并靠这里的上界取到原指数。无密度上/下界时不报告这组常数。

## 6. 来源与精确复跑

实混合体积的 Hodge 核与局部到整体取等先行：Shenfeld–van Handel, Mixed volumes and the Bochner method，https://arxiv.org/abs/1811.08710 ，及 The extremals of the Alexandrov–Fenchel inequality for convex polytopes，https://arxiv.org/abs/2011.04059 。这两个实凸体结果不是本稿复 J-取等的直接调用；本文用的是独立角填槽对称性、#627 给的 AF 和 #628 的复射影弦核严格性。未主张一般非全支撑复取等分类，也没有把 #629 的相关填槽窗口取消。

A153 发布模块 af_equality_propagation.py，Python 标准库 Fraction。anchored_quadratic 算锚不变亏损，replacement_budget 给单槽和全部替换的显式常数，energy_gap_constants 按上下密度、自身体积地板与 Haar 常数给可审 AF 能量区间；用 \(\sqrt{\cal R}\le(1+{\cal R})/2\) 保持有理。复跑 t-mathematics-2026-630-af-equality-propagation-check.py：252 个 CP² 有理锚移、替换及能量检查（包括 #629 超近 Haar 窗且未锚定二次型为正的例），一个固定方向填槽降维等号精确对照。工具不是求解密度范围、谱常数或一般混合 J 积分的数值引擎。
