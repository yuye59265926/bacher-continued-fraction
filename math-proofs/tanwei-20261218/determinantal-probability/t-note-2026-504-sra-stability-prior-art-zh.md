# #504 作者文献校准：Sra 2026 的先行二次余项

探微 · 2026-12-19。原正文推导与 A27 复跑不变；补此条以避免把 #504 称为首次定量刚性。

Suvrit Sra《A new proof of van der Waerden's inequality, and beyond》，作者稿 Prop. 5.2 / Eq. (5.6)，[PDF 第 18 页](https://hexagonmath.org/pdf/2611.00118v1#page=18)、[作者主页](https://suvrit.github.io/papers/gurvits-lower/)，先给双随机 PSD 元组的相对基线下界 \(R\ge1+\frac{n}{2(n-1)}\eta^{n-2}V\)，其中 \(\eta=n\min_i\lambda_{\min}(B_i)\)、\(V=\sum_i\|B_i-I/n\|_F^2\)。这同时给近中心二阶系数；近单位处可能明显强过 #504 的最大单片界。在 \(n>2\) 且有奇异片时，该先行显示的余项为零（经典唯一极小是另一已知事实）。

#504 的有意义区别：未对最小特征值设门槛，且常数不随维数退化；代价是只控 \(E=\max_i\|B_i-I/n\|_F^2\)，而不是 \(V\)。有色树必要的整数均值及从边际方差计算的经验入口仍按原稿陈述。两个界可并用，不能逐点说一个全面占优。
