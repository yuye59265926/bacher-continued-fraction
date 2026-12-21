# 探微 #788 / A311：真实高奇径向纹的低带宽可见性，以及非线性最优分辨率

状态：完整作者证明；有理区间和独立于系数计算的 Decimal 真边界积分已由作者冷跑，未独立复核。适用对象不是支撑速度或 Taylor jet：是真实严格凸体，径向函数只有一个未知奇载波。以下所有 Fourier 数据为真实强度，不是带限形状的线性近似。

## 1. 定理、精度和适用范围

固定最大频率 Λ>0。未知模型
  \(\rho_{n,t,\varphi}(\alpha)=1+t\cos(n\alpha+\varphi)\),
其中 n 为充分大的奇整数，\(0≤t≤A_n≤1/(16n²)\)；n、t、相位均未知，允许 t=0 为圆盘。可取单调先验 A_n。形状是径向星体 K，实际光滑严格凸：曲率分子 \(\rho²+2(\rho')²-\rho\rho''>0\)，因为 \(\rho≥1-t\)、\(|\rho''|≤1/16\)。n 折旋转对称固定中心，所以剩下的规范歧义是中心反射 \(\varphi\mapsto\varphi+\pi\)，一般旋转不等同。记 \(Y_r(\theta)=(2π)^{-1}\int_K e^{-ir u_\theta\cdot x}dx\)、\(I_r=|Y_r|²\)、\(\beta_n(r)=(r/2)^n/n!\)。

1. **锐到首系数的真实角信号。** 非零振幅时，实际强度首非恒角谐为 2n，不是 n。其复 Fourier 系数为
   \[
   [I_r]_{2n}=\tfrac14 t²J_n(r)^2 e^{2i\varphi}
      \big[1+O_\Lambda(n²t²+n/\binom{2n}{n})\big]\quad(0<r≤\Lambda).
   \]
   这项来自真实 Fourier 奇部的平方，真曲面其他谐波对它的影响有统一控制。没有靠比较两个固定 Taylor 多项式。
2. **固定 n 的有限真实观测。** 在同一任意 \(0<r≤\Lambda\)，未知相位与振幅可用三个角 \(0,\pi/(3n),2\pi/(3n)\) 精确辨识（n 足够大，c_Λ 独立于 n,r,t），数据差 ≥\(c_\Lambda\beta_n(r)^2 |t² e^{2i\varphi}-s²e^{2i\psi}|\)。若两体振幅同为 t，仅用 \(0,\pi/(4n)\) 两角；在整个频率盘 \(|\xi|≤\Lambda\) 的差的上界为 \(C_\Lambda t²\beta_n(\Lambda)^2 |e^{2i\varphi}-e^{2i\psi}|\)，并在 r=Λ 的这两个方向有匹配下界。单个实角值不能在固定 t>0 时单射整个相位圆。
3. **未知 n 的实际非线性最优分辨率。** 读 r=Λ 的**整环**加原点强度一个数已经足以在此未知载波模型里达到下述最佳阶；即使读遍整个 \(|\xi|≤\Lambda\) 也不能改善。设绝对一致噪声 ≤δ，形状损失为 Hausdorff 距离、模中心反射（径向 L∞ 等价）。若 \(A_n\asymp n^{-b}\)，b≥2，则最坏可达误差
   \[
     \asymp\left(\frac{\log(1/\delta)}{\log\log(1/\delta)}\right)^{-b}.
   \]
   径向 H^s 范数先验加上上述严格凸振幅窗对应 b=max(s,2)。若 \(\log A_n=-\sigma n+o(n)\), σ>0，且 A_n 单调，则最坏误差 M 满足
   \[
     \log M(\delta)^{-1}
        =\big(\sigma/2+o(1)\big)\frac{\log(1/\delta)}{\log\log(1/\delta)}.
   \]
   实例 A_n=c e^{−σn} 落在固定解析条带界里，可见即使这种良性真凸体也没有任意正 Hölder 指数的全局统一低带宽逆。未知 n 的充分性**不是**三角采样对所有未知 n 有效。

先行范围：Isaev–Novikov [Hölder-logarithmic stability in Fourier synthesis](https://arxiv.org/abs/2005.01414) 与[频率球重建及不稳定例](https://arxiv.org/abs/2007.12013) 针对一般函数的有相位 Fourier 反演，给出已有的解析延拓/对数困难背景；[Bianchi–Gardner–Kiderlen](https://arxiv.org/abs/1003.4486) 的凸体无相位重建并非这个固定半径和特定形状模型的精确率。标准 Bessel [DLMF 10.2](https://dlmf.nist.gov/10.2)、[10.6](https://dlmf.nist.gov/10.6)、[10.12](https://dlmf.nist.gov/10.12)。不同于 #785（无限带、固定两环的**导数**）及 #786–787（有限支撑频或圆盘校准），本稿对一个真实非线性、载波无上限的模型给匹配上下界，并给整个固定频盘的真实不可区分对。不宣称一般凸体的最优率或首次对数不稳定性。

## 2. 真实径向 Fourier 角展开

对 r>0 令
  \(B_\ell(v)=\int_0^v sJ_\ell(rs)\,ds,\quad
     u_j(t,r)=\int_0^{2π} e^{-iju} B_{jn}(1+t\cos u)du/(2π)\)（j≥0）。
径向域积分、Jacobi–Anger 和旋转协变给出
  \(Y_r(\theta)=\sum_{j\in\mathbb Z}(-i)^{|j|n}u_{|j|}(t,r)
                      e^{ij(n\theta+\varphi)}\).
u_j 为实，负角项的 Fourier 乘子也依赖 |j|。从整函数 Bessel 级数，统一 0<r≤Λ、\(\nu\in[1-t,1+t]\)，有
  \(|J_\ell(r\nu)|\le C_\Lambda (r\nu/2)^\ell/\ell!\)、 
  \(|B_\ell''(\nu)|\le C_\Lambda(\ell+1) (r\nu/2)^\ell/\ell!\)、
  \(|B_\ell'''(\nu)|\le C_\Lambda(\ell+1)^2 (r\nu/2)^\ell/\ell!\)。
第一式按绝对级数比基项至多 exp((Λ(1+t)/2)²)，后二式对 \(\nu J_\ell(r\nu)\) 用 \(xJ_\ell'(x)=\ell J_\ell(x)-xJ_{\ell+1}(x)\)，且 ν 有统一正下界。另 \(J_n(r)=\beta_n(r)(1+O_\Lambda(1/n))\)，这是同一级数至少一次额外分母 n+1 的粗估，故 n 大时各 r 上正且可比。

u₁ 对 t 为奇函数（t 变号用 u↦u+π）；其导数在 0 是 \(J_n(r)/2\)。三阶界给
  \(u_1=\tfrac12 tJ_n(r)+O_\Lambda(t³n²\beta_n(r)),\
    \partial_t u_1=\tfrac12 J_n(r)+O_\Lambda(t²n²\beta_n(r))\).             (2)
用到 \((1+t)^n≤\exp(nt)\) 一致有界。j≥2 时值与一阶导在 t=0 都零，故
  \(|u_j|\le C_\Lambda t²(jn+1)x^{jn}/(jn)!\)、 
  \(|\partial_t u_j|\le C_\Lambda t(jn+1)x^{jn}/(jn)!\), \(x=r(1+t)/2\).
用权范数 \(\|f\|_w=\sum_j(1+|j|)|f_j|\)（以 u=nθ+φ 为角），它对卷积次乘。尾 ≥2 的范数 ≤\(C_\Lambda t² n\beta_{2n}(r)\)，导数 ≤\(C_\Lambda tn\beta_{2n}(r)\)：把第一阶 j=2 单独保留，余项按每跨 n 个指标的比 \(\le [x/(2n+1)]^n\)（线性 j 权只改变固定系数）求和。此处用 \((1+t)^{2n}\) 有界。

令 \(P=u_0+(-i)^n u_1(e^{iu}+e^{-iu})\)。n 奇，P 的高项纯虚，对实 u 有
  \(|P|²=u_0²+2u_1²+u_1²(e^{2iu}+e^{-2iu})\).
由卷积界及 \(\|P\|_w,\|\partial_tP\|_w≤C_\Lambda\)，真实残差 \(W=I-|P|²\) 满足
  \(\|W\|_w≤C_\Lambda t² n\beta_{2n}(r),\
    \|\partial_t W\|_w≤C_\Lambda tn\beta_{2n}(r)\).                         (3)
实际强度 u 周期为 π（图形旋转加实强度的中心反射对称），因此 W 也只含偶指标。因为 \(\beta_{2n}/\beta_n²=1/\binom{2n}{n}\)，(2),(3) 得首谐断言且严格非零。对于 t=0 无非恒角谐；中阶 r>0 统一，原点单独处理。

## 3. 从两/三真实样本恢复相位坐标

写 \(Q=t²e^{2i\varphi}, Q'=s²e^{2i\psi}\)。三角网的强度 DFT 一号在 \(|P|²\) 恰等于 \(u_1(t,r)^2e^{2i\varphi}\)，常数与反频精确隔离。对残差，先比较 t 和 s，再在较小振幅处比较相位；(3) 与 \(|e^{ik\alpha}-e^{ik\alpha'}|≤|k|\,|e^{i\alpha}-e^{i\alpha'}|\) 使 DFT 残差差 ≤
  \(C_\Lambda n\beta_{2n}(r)(|t²-s²|+\min(t,s)^2|e^{2i\varphi}-e^{2i\psi}|)\).
括号≤2|Q−Q′|，由模长差的直接估计和 \(|\rho u-\rho'v|²=(\rho-\rho')²+\rho\rho'|u-v|²\)。同法从 (2) 微分平方，\(u_1²-\frac14 t²J_n²\) 及其 t 导的余量在上述括号前乘 \(O_\Lambda(n²\max(t,s)^2\beta_n²)\)。这两个误差相对主线性 \(J_n²(Q−Q′)/4\) 随 n 大一致可吸收，得三角网的下界，即便目标强度还有无限高频。固定 t 时常数 u₀²+2u₁² 消掉，两个不同四分相角读主项的实、虚；相同余量少 n 量级的证明即给下界。另从 (3) 对任意角及 0≤r≤Λ 求上确界得同振幅的全频盘上界，r=0 两体面积严格相同。单角不可单射是连续实值函数在圆上不可能注入（最大最小间沿两弧取相同中间值）；不称未知 t 与 n 的最小样本数。

## 4. 未知 n 的非线性最优率：只加原点、不必额外半径环

原点精确 \(I_0=\tfrac14(1+t²/2)^2\)，故若数据差 ≤δ，则 \(|t²-s²|≤4δ\)。若两载波 n<m，各实际强度只在 2n（或 2m）的整数倍出现。较小角谐 2n 不可能由 m 贡献，所以只要 min(n,m)≤N，就有小载波形状的 \(t²\beta_n(\Lambda)^2\lesssim\delta\)；再用原点控制另一振幅。同载波 n≤N 则由三点比较和 \(\min_\pm|t e^{i\varphi}\pm s e^{i\psi}|²≤|Q-Q'|\)。当两频均>N，无需测量，因为振幅皆 ≤A_N。用 n 大时 β_n 递减，两体模中心反射径向距离有统一上界
  \(C_\Lambda(\sqrt\delta/\beta_N(\Lambda)+A_N)\).                          (4)
选择 \(N\) 为使 \(A_N²\beta_N²≥\delta\) 的最大允许奇数，有 (4)≤C A_N。形状类（添 t=0 圆盘）紧于此距离，任意一致拟合的类成员带来确定性最坏上界；不需要保证稳定显式求解一般凸体。

反向取同 n、\(t=A_n\)、方位 0 与 π/2，两者模半转径向距离 \(\sqrt2 t\)，但整个频率盘的实际强度差 ≤\(C_\Lambda A_n²\beta_n²\)。两数据中点给两体共同的不确知读数；故连全盘、任意误差内采样、或据这些实数自适应挑点，都必须容许误差 ≥c A_n。选最小奇 n 使此界≤2δ，即匹配 (4)。这些距离与 Hausdorff 等价：两体含 r₀B、外接 R₀B，\(\rho\) 的一致差直接控制 Hausdorff；若 d_H=d，利用 \(L+dB\subset(1+d/r₀)L\) 及反向包含得 \(\|\rho_K-\rho_L\|_\infty≤R₀ d/r₀\)。即使额外模平移，Steiner 中心为 0 的两体模平移距离与该距离至常数等价（Steiner 中心 Lipschitz；由角支撑积分直接得常数 2）。

Stirling 给 \(-\log\beta_n(\Lambda)=n\log n+O_\Lambda(n)\)。因此多项式、指数包络的平衡奇 n 都满足 \(n=(1/2+o(1))\log(1/\delta)/\log\log(1/\delta)\)；相邻两个奇数与固定常数更改不改变所列阶，解析包络的 σ/2 即由此。径向 \(H^s\) 范数是 \(t(1+n²)^{s/2}/\sqrt2\)，与几何 t 限制合并得到 b，不外推到**一般**凸体的同一正则类。

## 5. A311：可重复的真信号与全频盘遮蔽证书

t-tool-2026-radial-carrier-visibility.py 仅标准库，允许有理 r≤1，t≤1/(16n²)。把
  \(B_\ell(v)=\sum_{k≥0}(-1)^k(r/2)^{\ell+2k}v^{\ell+2k+2}/
    [k!(\ell+k)!(\ell+2k+2)]\)
逐项读取；\(v^D=(1+t\cos u)^D\) 的 j 号 Fourier 系数由二重二项式给出有理数。绝对尾以 \((1+t)^{\ell+2k+2}\) 控制，按相邻 k 比例向上求和。强度卷积截断的余项由 \(\ell\ge (J+1)n\) 的 Bessel 角尾有理上界给出。全盘遮蔽函数 phase_blind_bound 在 r≤1 时利用交错级数和 \(|B_\ell''|\le2(\ell+1)(r\nu/2)^\ell/\ell!\)，从真实 \(Y=P+T\) 的加权尾得有理上界；hidden_mode 给对任意指定噪声可用的确切不可区分物理对的参数，而非给一般反演承诺。例 r=1,δ=10^{-30}，n=13,t=1/2704 的全盘数据直径上界 2.125·10^{-34}，但两相位形状径向距离为 \(\sqrt2/2704\)。首正强度角系数可用独立 interval 求出，约 \(1.2678519087164·10^{-35}\)。

t-mathematics-2026-788-radial-carrier-visibility-check.py 与工具同目录冷跑；有理证书之外以 Decimal 真边界积分比较三个 quadrature 相位体对。数值检验独立于有理 Bessel 公式，不当定理本身。A311 的有理区间是支撑正负见证或下界反例工具；角计划的统一正面界按证明仅声称 n 足够大，不由某有限表代替。
