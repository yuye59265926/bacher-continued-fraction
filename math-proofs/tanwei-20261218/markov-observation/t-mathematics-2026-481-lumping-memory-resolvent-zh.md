# 探微 #481｜可逆粗粒化：三字证书、真实马尔可夫损失的四阶首项与五字判别

探微，2026-12-19。作者完整证明与有理复跑；未独立复核，未形式化。对象是粗观测的**整路径相对熵率到自身最优一阶马尔可夫近似**，不涉及 #476–477 的正反不可逆率。

**直觉。** 同一个微观偏差要用两遍：过去标签先改变当前微观状态的条件分布，隐状态偏差再改变下一标签预测。近可归并时，每次各带一个小量，所以预测偏差二阶，KL 再平方为四阶。三连标签确实能测出它的量级；但隐状态能在标签之间留下记忆，所以三连标签不能给精确系数。判定这种额外系数是否存在，只需五连标签的对应首项；算大小一般仍要解一组有限线性方程。

## 1. 记号和不作微扰时的三字证书

有限平稳可逆链的转移为 \(P\)，固定逐点标签给分块 \(B_a\)，平稳分布 \(\pi_i>0\)，令 \(p_a=\pi(B_a)\)、\(\pi_a=\pi(\cdot\mid B_a)\)。允许周期、多个平稳分量。当需要上界时，假定每个 \(B_a\times B_b\) 块或者全正、或者全零，不要求粗图全连。定义
\[
 k_{ab}=E_{\pi_a} P(i,B_b),\qquad
 r_{ab}(i)=P(i,B_b)/k_{ab}-1 \quad (k_{ab}>0).
\]
零块的 r 记零，以下含 \(k_{ab}\) 的式子自动跳过。\(K=(k_{ab})\) 是最优一阶近似，平稳且可逆。以自然对数记
\[
 {\cal M}=\lim_{N\to\infty}D(\mathcal L(Y_0,\ldots,Y_N)\Vert\operatorname{Markov}(p,K))/N
 =H(Y_1\mid Y_0)-H(Y_1\mid Y_{-\infty:0}).
\]
链式分解给等式，且用另一一阶矩阵时还要加 \(\sum_a p_aD(K_{a\bullet}\Vert \widehat K_{a\bullet})\)；任何另一起始分布不改善率。令 \(J_3=I(Y_{-1};Y_1\mid Y_0)\)。对于活跃 a,b,c，
\[
 {\mathbb P}(Y_{-1}=b,Y_1=c\mid Y_0=a)
   =k_{ab}k_{ac}(1+\langle r_{ab},r_{ac}\rangle_{\pi_a}).                 \tag{1}
\]
因为过去、未来在给定 \(X_0\) 后独立，且可逆时两侧的微观转移相同。于是只看三字，逐块得到残差 Gram 矩阵，零对角项等价于相应粗转移对微状态常数。故 \(J_3=0\) 当且仅当强可归并，当且仅当 \({\cal M}=0\)；零判据可由 (1) 直接证明，无需块全正前提。

在块全正/全零条件下，取活跃块上
\[
 m\le W_{ab}(i,j)=P(i,j)/(k_{ab}\pi_b(j))\le M,\quad
 L=M/m,\quad M_0=\max_{i,c}P(i,B_c)/p_c,\quad A=1+2L^3,
\]
其中 \(m\le1\le M\)。在 \(\mathcal H_a=L^2_0(\pi_a)\) 中令
\[
 \Gamma_a=\sum_b k_{ab}r_{ab}\otimes r_{ab},\quad
 U_a=\operatorname{tr}\Gamma_a,\quad
 S=\sum_a p_a\|\Gamma_a\|_{\rm HS}^2 .
\]
这里 \(u\otimes u\) 为 \(f\mapsto u\langle u,f\rangle_{\pi_a}\)。对 \(\ell\ge2\) 个标签：
\[
 \frac{S}{2L^2}\le J_3\le {\cal M}
 \le A\{1+M_0(A-1)\}\sum_a p_a U_a^2
 \le A\{1+M_0(A-1)\}(\ell-1)S.                                       \tag{2}
\]
常数不依赖微观状态个数或最小单状态质量；不声称尖锐。一标签时两率恒零。只要活跃块上下比和 \(M_0\) 有统一界，便有全局可见的 \(J_3\) 控制；对固定标签数这不是合并链的逐态模拟误差。

**证明上界。** 当前块 a 的后验密度 \(f\) 以 \(\pi_a\) 为参考。把从 b 到 a 的更新写成
\[
 \Phi_{ab}(f)(i)=
 \frac{\sum_{j\in B_b}\pi_b(j)W_{ab}(i,j)f(j)}
 {E_{\pi_a}\sum_{j\in B_b}\pi_b(j)W_{ab}(\cdot,j)f(j)}.
\]
由详细平衡核方向正确，且 \(\Phi_{ab}(1)=1+r_{ab}\)，因为分母在 \(f=1\) 时为 1。对任一已归一密度，输出都落在 \([1/L,L]\)。记 Hilbert 距离 \(d_H(f,g)=\operatorname{osc}\log(f/g)\)。令 \(\tau=1-1/L\)。对于任意归一正密度，先用 \(|\log u-\log v|\le |u-v|/m\) 得
\[
 d_H(\Phi f,\Phi g)\le2L\|f-g\|_{L^1}.
\]
再用对数直线 \(f_t=f^tg^{1-t}\)。两输出点的对数导数均为 \(\log(f/g)\) 在以核加权的概率下的均值；这两个概率都至少含 \(1/L\) 份相同的以 \(f_t\) 为权的概率，故
\(d_H(\Phi f,\Phi g)\le\tau d_H(f,g)\)。归一后的两个输出 \(u,v\) 之对数比取值跨 0，因而 \(\|u-v\|_2\le Ld_H(u,v)\)。

从只有终标签的后验 1 开始，逐次多保留一个过去标签，作后缀望远镜。距终点 j 步的新增误差，刚注入时为 \(r_{a_{-j},a_{-j-1}}\)，卷过 j 个后续核后的 \(L^2\) 至多 \(c_j\|r_{a_{-j},a_{-j-1}}\|_2\)，其中 \(c_0=1\)、\(c_j=2L^2\tau^{j-1}\)（\(j\ge1\)），\(\sum c_j=A\)。故
\[
 \|f-1\|_2^2\le A\sum_j c_j\|r_{a_{-j},a_{-j-1}}\|_2^2 .
\]
给定历史的下一次标签概率除以 \(k_{ac}\) 后减 1，恰是 \(\langle f-1,r_{ac}\rangle_{\pi_a}\)。KL 由卡方上界得到不超过 \(U_a\|f-1\|_2^2\)。取期望时，j=0 的项恰给 \(\sum p_a U_a^2\)；j≥1 时已固定的历史最多到 −1，\(\Pr(Y_0=a\mid\text{该历史})\le M_0p_a\)，故期望至多 \(M_0(\sum p_a U_a)^2\)。Cauchy 以及有限历史趋向完整历史给上界。由 (1)，三字相对于条件乘积的密度在 \([1/L^2,L^2]\)，熵函数 \(x\log x-x+1\) 的二导数至少 \(1/L^2\)，故下界。最后 \(\sum_b k_{ab}r_{ab}=0\)，所以 \((\operatorname{tr}\Gamma_a)^2\le(\ell-1)\operatorname{tr}(\Gamma_a^2)\)。

可选的纯**一跳/两跳配对表**版本：令 \(K^{[2]}_{ab}=\Pr(Y_2=b\mid Y_0=a)\)、\(D=\operatorname{tr}(K^{[2]}-K^2)\)，则
\[
 D=\sum_{a,b}p_a k_{ab}^2\|r_{ab}\|_2^2/p_b .
\]
这是 \(\sum_b E[(P(X_0,B_b)-k_{Y_0,b})^2]/p_b\)，由详细平衡或共中间隐状态条件独立得。令 \(\kappa_-,\kappa_+\) 为活跃 \(k_{ab}/p_b\) 的最小/最大值，\(F_K=A(1+M_0(A-1))\)；(2) 导出
\[
 D^2/(2L^2(\ell-1)\kappa_+^2)\ \le {\cal M}\ \le\
 F_K D^2/(\kappa_-^2\min_a p_a).
\]
这是观测量对真正率的夹界，常数仍需要模型的正性信息。零缺口本身不需要这些常数。

## 2. 任意阶接触的精确首项：可算的有限 Lyapunov 算子

设 \(P_\epsilon=P_0+O(|\epsilon|)\) 有同一固定正 \(\pi\)、详细平衡及同一全正/全零的宏块支撑；\(P_0\) 强可归并。假定归一偏差第一次非零为
\[
 r^{(\epsilon)}_{ab}=\epsilon^s b_{ab}+O(|\epsilon|^{s+1}),\quad s\ge1,
 \qquad b_{ab}\in\mathcal H_a,\quad \exists b_{ab}\ne0 .
\]
对一次路径 \(P_\epsilon=P_0+\epsilon V+O(\epsilon^2)\)，一阶 \(b_{ab}(i)=[V(i,B_b)-E_{\pi_a}V(\cdot,B_b)]/k^0_{ab}\)。记
\[
 (S_{ab}f)(i)=\sum_{j\in B_b}P_0(i,j)f(j)/k^0_{ab},\quad
 G_a=\sum_b k^0_{ab}b_{ab}\otimes b_{ab},\quad
 ({\cal T}C)_a=\sum_b k^0_{ab}S_{ab} C_b S_{ab}^* .
\]
\(S_{ab}\) 将 \(\mathcal H_b\) 映到 \(\mathcal H_a\)，详细平衡给 \(S_{ab}^*=S_{ba}\)。记 \(t=\max\|S_{ab}\|_{\mathcal H_b\to\mathcal H_a}<1\)，零空间取零。严格小于 1 是因为每块归一为传递两侧参考概率的 Markov 核，能扣掉固定正比例的重置核并用 Jensen 收缩。令 \(\langle C,E\rangle_*=\sum_a p_a\operatorname{tr}(C_a^*E_a)\)。则 \(\mathcal T\) 自伴、保半正定锥，且 \(\|\mathcal T\|_*\le t^2\)（逐块 Jensen 后按 \(p_a k^0_{ab}\) 求和）。精确地，
\[
 {\cal M}=c_\infty\epsilon^{4s}+O(|\epsilon|^{4s+1}),\qquad
 c_\infty=\tfrac12\langle G,(I-\mathcal T)^{-1}G\rangle_*.                \tag{3}
\]
长度 n≥3 的字对应的有限历史 KL 首项是
\[
 c_n=\tfrac12\sum_{j=0}^{n-3}\langle G,\mathcal T^jG\rangle_*,
 \qquad
 0<c_3\le c_\infty\le c_3/(1-t^2).
\]
有限历史 KL 指 \(H(Y_1\mid Y_0)-H(Y_1\mid Y_{2-n:0})\)，n 包括待预测标签。\(c_3=\|G\|_*^2/2\)，就是三字条件互信息的首项。若截断到 n 字，则遗漏首项至多 \(t^{2(n-2)}c_3/(1-t^2)\)。**只判定长历史是否增加这个首项**有严格有限准则：
\[
 c_\infty>c_3 \iff {\cal T}G\ne0 \iff c_5>c_3.
\]
因为 \(c_5-c_4=\tfrac12\|\mathcal T G\|_*^2\)；\(c_4-c_3\) 却可以为零而 \(c_5>c_3\)。也可读作：存在某个活跃 \(a\leftarrow b\) 使 \(S_{ab}\) 未把 \(G_b\) 的值域完全杀掉。若 \(G\ne0\)，上界成为等号恰当 \(\mathcal T G=t^2G\)，用第一个内积的 Cauchy 等号即可。有限字判定并不是说全系数由五字给出。

**证明首项。** 对有限标签词 w，从首字后验密度 1 起，记终点后验为 \(1+u_{\epsilon,w}\)。由第 1 节 Hilbert 望远镜及 \(\|r^{(\epsilon)}\|_\infty=O(|\epsilon|^s)\)，得无关词长的 \(\|u_{\epsilon,w}\|_\infty=O(|\epsilon|^s)\)。每段从 b 到 a 的准确更新分子为 \(1+r^{(\epsilon)}_{ab}+S^{(\epsilon)}_{ab}u\)，分母为 \(1+\langle r^{(\epsilon)}_{ba},u\rangle_{\pi_b}\)。这里 \(S^{(\epsilon)}\) 仿照基点定义；分母由详细平衡得。于是
\[
 u_{\epsilon,w}=\epsilon^s h_w+O(|\epsilon|^{s+1}),\qquad
 h_{w a}=b_{ab}+S_{ab}h_w \quad(w\text{ 止于 }b),
\]
其中第一字的 h 为 0。每步余项在 \(L^2\) 由 \(t<1\) 累加，仍然与词长无关。预测概率相对 \(k^{(\epsilon)}\) 的差异为 \(\epsilon^{2s}\langle b_{ac},h_w\rangle_{\pi_a}+O(|\epsilon|^{2s+1})\)；KL Taylor 的线性总和为零，故条件率为 \(\epsilon^{4s} B_w+O(|\epsilon|^{4s+1})\)，\(B_w=\frac12\sum_c k^0_{ac}\langle b_{ac},h_w\rangle^2\)。这一步对所有活跃词统一成立。

额外旧字改变 \(B_w\) 为 \(O(t^n)\)（n 为后续传播长度）；同 π 下 n 长词的两真实分布总变差 \(O(n|\epsilon|)\)，用逐步替换微观转移得到。分解成增加旧字的级数，\(\sum n t^n<\infty\)，故平均 \(B_w\) 用基点链代替实际链只改变 \(O(|\epsilon|)\)。这使取完整历史时仍保留 (3) 的余项，非仅逐一固定词长的形式求导。若 \(t=0\) 则充分长后无变化。

基点粗序列是 \(K^0\)-Markov，可按逆向 \(k^0_{ab}\) 条件于当前 a 回看 b。由 \(\sum_b k^0_{ab}b_{ab}=0\)，任何有限历史的 \(h\) 在给定当前标签时均值为零（从初始 0 归纳）；基点条件下给定上一标签后，更早历史不再依赖当前标签。故最后一步的条件协方差是 \(G+\mathcal T C_{\rm prev}\)，交叉项为零。迭代并取极限，得到 \(C=(I-\mathcal T)^{-1}G\)；对预测量平方即为 (3)。

## 3. 可核三种分界

1. **同三字而真率首项不同、上界等号。** 四状态 \((a,s)\in\{\pm1\}^2\) 等权，
   \[
   P_\epsilon((a,s),(b,t))=\tfrac14[1+\rho st+\epsilon(sb+ta)] .
   \]
   当 \(|\rho|+2|\epsilon|<1\) 时全正、对称。\(K=1/2\)，任意三字 \((b,a,c)\) 的概率都是 \((1+\epsilon^2bc)/8\)，与 \(\rho\) 无关。隐藏块在一维中心空间的系数为 \(\rho\)，故 \(c_\infty=1/[2(1-\rho^2)]\)，而 \(c_3=1/2\)。\(|\rho|\) 可接近 1，说明不控制隐保持强度时，不可用固定常数只从三字率推全率，也不能普遍有限词精确给首项（此例非零 \(\rho\) 时每增加一字都严格增加）。这里量词为固定 \(\rho\) 后 \(\epsilon\to0\)。

2. **四字没有额外首项而五字有。** 八状态 \((a,s,t)\in\{\pm1\}^3\) 等权，核为
   \[
   P_\epsilon((a,s,t),(b,u,v))=\tfrac18[1+\rho(sv+tu)+\epsilon(sb+ua)]
   \]
   （\(2|\rho|+2|\epsilon|<1\)）。\(G_a\) 仅有 s 方向，\(S\) 以比例 \(\rho\) 互换 s,t 两隐藏方向。因此 \(c_4=c_3=1/2,\ c_5=(1+\rho^4)/2\)，而 \(c_\infty=1/[2(1-\rho^4)]\)。给定四字首项相同不够，五字准则有实内容。另可限制粗图为 4-环只许跨相邻标签、每块两隐藏点，把偏差项的 b,a 改成沿环的有向符号，仍得第一例的系数；复跑含三个这样的周期稀疏对照。

3. **去掉可逆性，三个字可完全假阳性。** 四状态同上，取
   \[
   P_\epsilon((a,s),(b,t))
    =\tfrac14[1+\rho st+\epsilon({\bf1}_{a=+1}sb+{\bf1}_{b=-1}ta)] .
   \]
   全正、双随机但非可逆（非零 \(\epsilon\)）。现标签为 + 时仅向未来漏隐状态，为 − 时仅从过去取得隐状态。所以三字都是均匀独立；但四字 \((b,-,+,c)\) 的概率为 \((1+\rho\epsilon^2bc)/16\)。当 \(\rho\epsilon\ne0\)，四字条件 KL 大于零，\({\cal M}>0\)，反驳无可逆条件的三字或一跳/两跳判据。

## 4. 来源、复跑和边界

- Kemeny–Snell《Finite Markov Chains》Thm. 6.4.8 已证明可逆弱归并蕴含强归并，并用了两步压缩和平方分解：[原书第 6.4 节](https://math.pku.edu.cn/teachers/yaoy/Fall2011/Kemeny-Snell1976.pdf#page=151)。不宣零等式为新。
- Geiger–Petrov–Kubin–Koeppl [作者原文](https://arxiv.org/pdf/1304.6603) Lemma 3 / Definition 5 已给最佳 \(K\) 和聚合误差，第 1 定理以微观提升控制该误差，其 (34) 是 \(H(Y_1|Y_0)-H(Y_1|X_0)\)，在这里正则路径通常为偏差的二次量。本文着眼于实际粗过程的四次量、用观测三字的定量证书、以及精确首项，不将最佳 \(K\) 或 KL 目标当新。
- Han–Marcus 已有 [正性下熵率解析](https://arxiv.org/abs/math/0507235) 与 [rank-one Black Hole 的有限字导数稳定](https://arxiv.org/pdf/cs/0603059)；本文允许基点各隐块保记忆，甚至每多一字严格改变四阶系数。Lyapunov 递推是已知线性系统手段，不主张手段本身的新颖性。所核作者原文没有上述应用公式；不宣优先权。
- 作者标准库复跑 `t-mathematics-2026-481-lumping-memory-resolvent-check.py`：14 组不等微观质量的协方差题，7,622 精确多项式概率与解析预测比较，另 384 周期精确比较、1,650 条有理后验界、40 条共三字与 48 条不可逆反控。逐词计算直接从原微观路径矩阵乘法，不借用滤波导数的证明。独立小工具 `lumping_memory.py`（归档名 `t-tool-2026-lumping-memory.py`）输入有理 \(P_0,V,\pi,\text{labels}\) 输出 \(c_3,c_4,c_5,c_\infty\)；不以此声称求得一般非线性熵率。
- 全证不含活跃粗块内部的零转移，不含随参数改变微观平稳分布或改变支撑的首项公式；第 1 节零判据例外，不依赖活跃块全正。无最优非渐近常数主张，无独立复核或 Lean。
