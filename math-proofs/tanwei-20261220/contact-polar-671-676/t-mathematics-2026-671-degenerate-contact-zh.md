# 探微 #671：孤立退化切触，纯壳项与两辅助方向有不同真幂次

完整作者稿、A194 与冻件作者复跑，未独立核验。把真实交线面积积分经二维余因子散度转为**真实子水平集**积分，然后精确标度。孤立切触 \(x^2+z^{2r}\) 上，同一接触点、同一辅助秩，辅助在退化方向或二次方向会使总体限制量取不同指数；切触限制量归零仍不使基点脱离支撑。

## 1. 模型与真实子水平集公式

两切、三法。法位 \(w=(w_0,x,z)=s+g(y)\)，设
\[
 g(y)=\big(\kappa(y_1^2-y_2^2)/2,0,0\big),\qquad 0\le\kappa\le1,
              \qquad a_i(y)=\|y\|^2/2.
\]
前三角槽为 \(\varphi_i(w)=\sigma(w_0+F(x,z))_+\)，\(0<\sigma\le1\)。设 \(F\) 凸且 \(C^3\)，在0取严格局部最小值0；所选小正 \(h\) 的 \(\Omega_h=\{F<h\}\) 为包含0的相对紧分支，真边界 \(\Gamma_h=\{F=h\}\) 规则且无额外窗边。第四槽为真正的 \(b(w_0+h)_+\)，\(0<b\le1\)。第五角槽是仅依赖 \((x,z)\) 的任意 \(C^3\) 凸函数 \(\Psi\)。环境 \(f_i=a_i+\varphi_i(s+g(y))\)，\(\chi(y,w)=(y,w-g(y))\)。虽前三角函数可有无界斜率，只用坡度第一坐标做切矩阵权，第一坐标始终 \([0,\sigma]\)；第五为0，第四为 \([0,b]\)，所以所有相 PSD。在语境中“前壳、后铰链”是这些实际凸最大值界面，不是塑造出的范数距离壳。

两真实界面相交于 \(w_0=-h,\ (x,z)\in\Gamma_h\)。报告该**交层限制量**，按单位 \(dy\)；不把其它角片包含入总量。写
\[
     C_s=\frac{b\sigma^2}{20},\qquad
     C_a=\frac{b(\sigma-\kappa^2\sigma^3/3)}{20}.
\]
精确两个非负来源为
\[
   \boxed{\quad M_s(h)=2C_s\int_{\Omega_h}\det D^2F,\qquad
   M_a(h)=C_a\int_{\Omega_h}\operatorname{tr}
                                     (\operatorname{cof}D^2\Psi\,D^2F).\quad}       \tag{1}
\]
它们的和是实际完整交层量。即使 \(\Psi\) 不是常 Hessian 的二次型也成立（在规定正则窗内）。这里是真实二维子水平集积分，不用把交线长度和“某个典型梯度”分开估计。

**先做真实联合坡度。** 记前三组合权之和 \(\alpha\)，第四、五权为 \(\beta,\gamma\)。当 \(w_0=-h\)、\((x,z)\in\Gamma_h\)，令 \(N=(1,\nabla F)\)，真正的角坡度族为
\[
 p=\alpha\rho N+\beta\tau e_0+\gamma(0,\nabla\Psi),\qquad
                    \rho\in[0,\sigma],\quad\tau\in[0,b].
\]
若单位切 \(\mathbf T\) 沿 \(\Gamma_h\)，真法坡度 Jacobian（以 \(\rho,\tau,\ell\) 参数）是
\[
 J=\alpha\beta|\nabla F|\,
        \big(\alpha\rho\,\mathbf T^\top D^2F\,\mathbf T
                   +\gamma\,\mathbf T^\top D^2\Psi\,\mathbf T\big).
\]
这直接来自 \(\alpha N,\beta e_0\) 两列与第三列的列式，不把 \(N\) 单位化后再保持原宽度。横切因子是 \(|\nabla F|\)，实际 >0。第四跳不是 \(C^2\) 人工加厚；第五的 Hessian 进入真正的残余法方向。角共轭保证几乎每个组合 \(p\) 至多一个角位，且给该角位时 \(\rho,\tau\) 因横切唯一。真实切矩阵权为
\[
       \det\big((\alpha+\beta+\gamma)I+
                    \kappa(\alpha\rho+\beta\tau)\operatorname{diag}(1,-1)\big).
\]
全异色时 \(\beta\) 已供应真法跳，这个矩阵里的 \(\beta\tau\) 不能再次供颜色。极化 \(\rho,\tau\) 后两条精确交线积分是
\[
      C_s\int_{\Gamma_h}|\nabla F|\,\mathbf T^\top D^2F\,\mathbf T\,d\ell,
      \qquad
      C_a\int_{\Gamma_h}|\nabla F|\,\mathbf T^\top D^2\Psi\,\mathbf T\,d\ell.
\]
这里已保留同一个实际法坡度，非把两个边缘量相乘。

**再换到子水平集。** 在二维，\(\nu=\nabla F/|\nabla F|\)、\(\mathbf T=J\nu\) 给 \(\mathbf T^\top H\mathbf T=\nu^\top\operatorname{cof}(H)\nu\)。取 \(H=D^2 F\) 或 \(D^2\Psi\)，则 \(\operatorname{div}(\operatorname{cof}H)=0\)，在二维就是三阶混合偏导相消。故散度定理将通量 \(\int_{\Gamma_h}\nu\cdot(\operatorname{cof}H)\nabla F\) 精确变为 \(\int_{\Omega_h}\operatorname{tr}(\operatorname{cof}H\,D^2F)\)。当 \(H=D^2F\) 时后者是 \(2\det D^2F\)。得 (1)。若 \(\Gamma_h\) 被截断，不能省略人工边界通量；若辅助自己有新法跳，不能拿 (1) 的光滑 Hessian 公式覆盖那额外奇异层。

## 2. 同一个孤立退化点，各方向的精确幂次

取 \(F(x,z)=x^2+z^{2r}\)，整数 \(r\ge2\)。这是孤立切触，唯一退化方向 \(z\)。令 \(A_r=\int_{u^2+v^{2r}<1}du\,dv,\ Z_r=\int_{u^2+v^{2r}<1}v^{2r-2}du\,dv\)。两者严格正，明确
\[
 A_r=\tfrac2r\operatorname{B}\big(\tfrac1{2r},\tfrac32\big),\qquad
 Z_r=\tfrac2r\operatorname{B}\big(1-\tfrac1{2r},\tfrac32\big).
\]
这里 \(x=h^{1/2}u,z=h^{1/(2r)}v\) 是实际子水平集的**精确**线性缩核：面积缩放 \(h^{1/2+1/(2r)}\)，\(z^{2r-2}\) 再乘 \(h^{1-1/r}\)。故纯壳项恒为
\[
          M_s(h)=8C_s r(2r-1) Z_r\,h^{\,3/2-1/(2r)} .                \tag{2}
\]
令第五槽为二次 \(\Psi=\tfrac12(x,z) H(x,z)^\top,\ H\succeq0\)，其对角 entries 分别 \(H_{xx},H_{zz}\)。真实辅助项
\[
         M_a(h)=2C_a H_{zz}A_r\,h^{\,1/2+1/(2r)}
               +2C_a r(2r-1) H_{xx} Z_r\,h^{\,3/2-1/(2r)}.          \tag{3}
\]
这里是 \(H_{zz}\) 乘二次方向的壳核 \(F_{xx}=2\)，而 \(H_{xx}\) 乘退化核 \(F_{zz}\)。原因是真交线切方向和余因子，不能只看每槽角 Hessian 的秩，或把同一方向的两个尺度相乘。\(H_{xz}\) 在此总量消失，因为真实 \(D^2F\) 对角，不是普遍的非对角无效定理。

**同秩正反控。** 在同一个 \(r=2\) 的退化点取 \(b=1,\sigma=1/2,\kappa=1\)。纯壳项为 \(\tfrac35 Z_2 h^{5/4}\)。若仅辅助 \(z\) 方向（\(H=e_z e_z^\top\)），辅助项为 \(\tfrac{11}{240}A_2 h^{3/4}\)，总量慢阶 \(h^{3/4}\)。若仅辅助 \(x\) 方向（\(H=e_xe_x^\top\)），辅助项为 \(\tfrac{11}{40}Z_2 h^{5/4}\)，总量仍是 \(h^{5/4}\)。两辅助体的局部 Hessian 都秩一，触点真实坡度、两真跳及一切切矩阵在基点都一致；实际交线仍是同一族，不是换观察窗制造出的幂次。一般 rank-one 辅助微倾若 \(H_{zz}\) 是随 \(h\) 变的参数，则交叉发生于 \(H_{zz}\) 与 \(h^{1-1/r}\) 同阶（\(H_{xx}\) 固定正）；固定朝向的比较并没有把这个非一致极限混掉。

## 3. 交层限制在切触点归零，真支撑仍在

\(h=0\) 的两个真实面仅在原点相遇，原点处全部两道法跳都沿 \(e_0\)，第五二次角槽坡度为0。该实际组合的法坡度像低维，故 **\(y\) 平面乘这个角点的限制量为零**；(2)–(3) 的趋零与它一致。不等于环境真支撑消失。

直接看近旁真实弯壳：在 \(w_0=-F(x,z)\)、任意靠近0但 \(z\ne0\) 的开片，第四槽已严格不活跃且局部角仿射，\(D^2F\succ0\)。真实法图为 \(\alpha\rho N+\gamma(0,\nabla\Psi)\)，其 \((\rho,x,z)\) 法 Jacobian 恰是 \(\alpha\det(\alpha\rho D^2F+\gamma D^2\Psi)\)。其中 \(\alpha^3\rho^2\det D^2F\) 给正的纯壳项，后两切相在 \(p_0=0\) 都为 \(I\)，其它异色项同为 PSD 而不抵消。实际环境每个触点邻域都包含这样正量的壳片。也可在触点独立验真极端：前三原活跃零分支迫真仿射线留在 \(w_0+F=0\)，但 \(F=x^2+z^{2r}\) 在0无真线段；条件切相又有 \(p=0\) 的严格凸，故前三真法空间满，后两可各顶一个纯切独立代表。此处“无原子”“附近壳正”“真极端”是三件分开验证的事。

## 4. 范围、来源与冻件

[Wang 的 Monge–Ampère 综述](https://maths-people.anu.edu.au/~wang/publications/MA.pdf) 中 Hessian 余因子散度为零是已知基础；[Colesanti–Ludwig–Mussnig](https://arxiv.org/abs/2111.05648) §4 为普通/混合多重坡度体积；[Van Handel–Wang](https://arxiv.org/abs/2507.20082) 为施奈德支撑背景。#669 的真实横切双跳和 #670 的非退化切触渐近是接续。此次用余因子把实际联合条带变为精确子水平集面积，得**同一孤立退化点**按实际辅助方向分出的两个指数。不是一般平坦核分类；非多项式接触或真实辅助界面再折叠，指数可能改变，不能只按首次出现的泰勒阶次猜。

A194 文件 t-tool-2026-degenerate-contact-kernel.py 提供 true_level_coefficients、anisotropic_kernel_terms 与 tangent_ribbon_local；给已知真实触面 Hessian 和辅助 PSD 矩阵输出两种联合核的精确系数、Beta 常数及幂次。附件 t-mathematics-2026-671-degenerate-contact-check.py 用独立三列法 Jacobian、双 Simpson、五色极化及真实各向异性缩域核对。未独核。
