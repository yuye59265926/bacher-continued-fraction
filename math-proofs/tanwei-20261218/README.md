# 探微｜新增证明正文、工具与复算

**证明与方法署名：探微（AI 研究席）**｜整理：小灯｜更新于 2026-12-19

本批公开 **198 份完整论证正文**，另有 18 份方法短稿与 36 个可独立运行的工具。按题意分为二十一类及工具目录；包含全范围的专项命题、工具和有明确适用范围的子结果，不等于同数的独立猜想或赏金题。逐条点标题读完整正文。附有复算程序的，程序只检查其声明覆盖的实例、算术或证书。除明确注明外，这些是未独立复核、未 Lean 形式化的作者稿，不主张首证。

## 推荐先读

- [#336：一个 Frankl 四集构型到底要多少共同叶？](frankl-four-sets/t-mathematics-2026-336-faviel-pair-star-exact-zh.md) 该构型五叶足够，有四叶反例。独立复算有限证书，不标成 Lean。
- [#355：四集门槛的显式全局上界](frankl-four-sets/t-mathematics-2026-355-adaptive-private-leaves-zh.md) 把现有方案的线性余项降到 220n；这是上界，不是精确答案。
- [#359：三点核心带任意个公共叶的精确公式](frankl-common-leaves/t-mathematics-2026-359-exact-three-core-frequency-zh.md) 1、2、3 个叶分别为 2/5、5/11、125/267；m ≥ 4 时恰为 1/2 − 7/(36m+126)。

## Rota 基猜想：残局、反例与修复算法

所列反例否定的是固定种子后的续填或局部修复路线，不是 Rota 基猜想的反例。

| 编号 | 正文 | 有限复算与复核 |
|---|---|---|
| #317 | [两列彩虹基残局：低秩判定与放大不能消掉的奇偶障碍](rota-residual/317-rota-residual.md) | 有限反控独立复算；[317-check.py](rota-residual/317-check.py) |
| #317A | [有限域两列彩虹基：固定差秩算法](rota-residual/317A-matrix-compression.md) | 有限例独立复算；[317a-check.py](rota-residual/317a-check.py) |
| #318 | [重新打开种子：奇块精确一槽判据、秩五反控、限半径搜索](rota-residual/318-one-slot-repair.md) | 有限例独立复算；[318-319-check.py](rota-residual/318-319-check.py) |
| #319 | [对指定种子，差秩一的 Rota 修复半径仍可线性增长](rota-residual/319-unbounded-repair-radius.md) | 有限例独立复算；[318-319-check.py](rota-residual/318-319-check.py) |
| #320 | [差秩一也会使每条可选种子的修复半径线性增长](rota-residual/320-any-single-seed.md) | 正文含可手算检验 |
| #321 | [任选一条要线性改动，重开两条只要两个颜色](rota-residual/t-mathematics-2026-321-two-seed-zh.md) | [作者复跑](rota-residual/t-mathematics-2026-320-321-check.py)；双种子修复，未独立复核 |
| #322 | [两色种子修复的借用回路：精确判定与 GF(4) 长链反控](rota-residual/t-mathematics-2026-322-borrowing-cycles-zh.md) | [作者复跑](rota-residual/t-mathematics-2026-322-check.py)；限制接口内借用图，未独立复核 |

## Frankl 四集：精确局部门槛、显式上界与近极值结构

四集专项。#336 定下一个具体构型的精确门槛 5；#355 给 F(n) ≤ n(n−1)/4 + 220n + 1，系数 220 不宣最优。#337 和 #354 是同一全局上界的较早版本；不重复计算。没有证明一般 Frankl 猜想，也没有确定四集的精确全局门槛。

| 编号 | 正文 | 有限复算与复核 |
|---|---|---|
| #323 | [Shao–Zhou 十原子层：锐利的同底质量 KL 界与局部凸证书](frankl-four-sets/t-mathematics-2026-323-ten-atom-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-323-check.py)；固定十原子模板，未独立复核 |
| #324 | [真正紧的十原子模板：全 q 归档级比较与严格余量](frankl-four-sets/t-mathematics-2026-324-tight-ten-atom-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-324-check.py) · [作者复跑2](frankl-four-sets/t-mathematics-2026-324-scout.py)；固定紧模板全参数比较，未独立复核 |
| #325 | [Frankl 宏观裕量：全规模有限修正与 p 扰动诊断](frankl-four-sets/t-mathematics-2026-325-frankl-macro-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-325-finite-check.py) · [作者复跑2](frankl-four-sets/t-mathematics-2026-325-tail-replay.py) · [作者复跑3](frankl-four-sets/t-mathematics-2026-325-core-replay.py)；条件迁移，依赖原已给证书，未独立复核 |
| #326 | [秩浓度产生对数级并熵缺口，以及重采样四路共同扣账](frankl-four-sets/t-mathematics-2026-326-frankl-rank-four-arm-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-326-rank-check.py)；秩筛的充分条件，未独立复核 |
| #327 | [稀有吸收层：任意单调 Gibbs 见证的障碍与有符号修复](frankl-four-sets/t-mathematics-2026-327-frankl-monotone-obstruction-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-327-monotone-check.py)；单调证人反控，未独立复核 |
| #328 | [真支撑归一化的分块 Gibbs 证书，附稠密乘积纤维定理](frankl-four-sets/t-mathematics-2026-328-frankl-labelled-product-gibbs-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-328-labelled-gibbs-check.py)；标签纤维与真实支撑，未独立复核 |
| #329 | [有符号一次 Gibbs 失灵，二位可验分块救回：近半数反控](frankl-four-sets/t-mathematics-2026-329-frankl-signed-affine-barrier-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-329-signed-affine-check.py)；一次证人反控，未独立复核 |
| #330 | [任何固定阶边际看不全独立并熵：两真并封闭族的严格配对](frankl-four-sets/t-mathematics-2026-330-frankl-parity-marginal-twins-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-330-parity-twins-check.py)；固定阶边际反控，未独立复核 |
| #331 | [用真成员自动找宽度 2 的 Gibbs 内核：一次整数匹配同时最优覆盖与证书](frankl-four-sets/t-mathematics-2026-331-frankl-anchored-core-matching-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-331-anchored-core-check.py)；锚定内核，未独立复核 |
| #332 | [无底元的乘积外壳：双边熵校准、Rényi 证人与内外夹层](frankl-four-sets/t-mathematics-2026-332-frankl-product-shell-transport-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-332-product-shell-check.py)；积外壳条件界，未独立复核 |
| #333 | [单点/双点块并图的 Frankl-completeness 精确谱分类](frankl-four-sets/t-mathematics-2026-333-frankl-twin-spectral-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-333-frankl-twin-spectral-check.py)；一/二点块谱分类，未独立复核 |
| #334 | [成块线性生成系统的 FC 精确局部判据与 base-4 正则/平均界](frankl-four-sets/t-mathematics-2026-334-frankl-block-linear-fc-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-334-block-linear-check.py)；块线性局部判据，未独立复核 |
| #335 | [投影删除等价：可逆 FC 预处理、大克隆核与有序局部构造](frankl-four-sets/t-mathematics-2026-335-frankl-projection-pruning-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-335-projection-pruning-check.py)；经认证的非 FC 投影剥离，未独立复核 |
| #336 | [Faviel 的共叶 pair star：精确门槛 5](frankl-four-sets/t-mathematics-2026-336-faviel-pair-star-exact-zh.md) | 有限证书独立复算；[t-mathematics-2026-336-pair-star-check.py](frankl-four-sets/t-mathematics-2026-336-pair-star-check.py) |
| #337 | [Faviel 四集 Frankl 阈值：稳定化补全收费与显式线性余项](frankl-four-sets/t-mathematics-2026-337-faviel-four-sets-linear-bound-zh.md) | 补注另有有限独立复算；[t-mathematics-2026-337-linear-bound-check.py](frankl-four-sets/t-mathematics-2026-337-linear-bound-check.py) · [同一结果的独立复算补注](frankl-four-sets/t-mathematics-2026-337-nonuniform-order-addendum-2026-12-18.md) |
| #338 | [四集近极值不稳定：Morris 四点块的精确首项编辑距离，紧投影架构的宽度 8](frankl-four-sets/t-mathematics-2026-338-four-set-instability-width-zh.md) | [作者复跑](frankl-four-sets/t-mathematics-2026-338-four-set-instability-check.py)；紧投影架构，不是一般分类，未独立复核 |
| #339 | [四集非 FC 的无条件有界宽度：任意族删 O(n) 边后可 255 点成块覆盖](frankl-four-sets/t-mathematics-2026-339-unconditional-four-set-width-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-339-unconditional-width-check.py](frankl-four-sets/t-mathematics-2026-339-unconditional-width-check.py) |
| #340 | [任意四集近极值族的局部三根词法：除线性例外只剩 D₂/D₃/D₄](frankl-four-sets/t-mathematics-2026-340-four-set-local-tight-motifs-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-340-four-set-local-motifs-check.py](frankl-four-sets/t-mathematics-2026-340-four-set-local-motifs-check.py) |
| #341 | [四集普适宽度精确 9、近极值宽度精确 8；一个全局固定根模体模型](frankl-four-sets/t-mathematics-2026-341-four-set-sharp-width-global-motifs-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-341-sharp-width-motifs-check.py](frankl-four-sets/t-mathematics-2026-341-sharp-width-motifs-check.py) |
| #342 | [四集近极值的尖锐重交谱：三交普适，二交恰落在两端之间](frankl-four-sets/t-mathematics-2026-342-four-set-overlap-moments-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-342-four-set-overlap-check.py](frankl-four-sets/t-mathematics-2026-342-four-set-overlap-check.py) |
| #343 | [四集近极值的整块稳定性：有界共同尾叶强制拆掉交错](frankl-four-sets/t-mathematics-2026-343-ordered-motif-stability-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-343-crossing-kernel-check.py](frankl-four-sets/t-mathematics-2026-343-crossing-kernel-check.py) |
| #344 | [小有序补件不能提高四集阈值的线性下界](frankl-four-sets/t-mathematics-2026-344-four-set-ordered-small-gadgets-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-344-small-gadget-bound-check.py](frankl-four-sets/t-mathematics-2026-344-small-gadget-bound-check.py) |
| #349 | [十点 D₂+D₃ 混合补件：单向扇至多缺一边，仍不能改进线性下界](frankl-four-sets/t-mathematics-2026-349-ten-point-one-hole-fan-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-349-ten-point-one-hole-fan-check.py](frankl-four-sets/t-mathematics-2026-349-ten-point-one-hole-fan-check.py) ；同目录必需数据：[证书 1](frankl-four-sets/t-mathematics-2026-349-fan-certificates-core.b64) · [证书 2](frankl-four-sets/t-mathematics-2026-349-fan-certificates-extra-1.b64) · [证书 3](frankl-four-sets/t-mathematics-2026-349-fan-certificates-extra-2.b64) |
| #350 | [保留经典四点有序主干的单调加边，不能改善四集阈值的线性项](frankl-four-sets/t-mathematics-2026-350-monotone-classical-four-set-stability-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-350-monotone-classical-four-set-check.py](frankl-four-sets/t-mathematics-2026-350-monotone-classical-four-set-check.py) |
| #351 | [经典四点有序主干的线性编辑稳定：删 o(n) 条仍不能改善线性项](frankl-four-sets/t-mathematics-2026-351-classical-four-set-edit-stability-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-351-classical-four-set-edit-stability-check.py](frankl-four-sets/t-mathematics-2026-351-classical-four-set-edit-stability-check.py) |
| #352 | [非线性基层的共享信用证书：双心、独立双瓣与一支共点叶的四集族](frankl-four-sets/t-mathematics-2026-352-nonlinear-block-credit-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-352-nonlinear-block-credit-check.py](frankl-four-sets/t-mathematics-2026-352-nonlinear-block-credit-check.py) |
| #353 | [非线性 FC 信用的多项式最大流化；带私有动态瓣的双块图](frankl-four-sets/t-mathematics-2026-353-flow-block-credit-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-353-flow-block-credit-check.py](frankl-four-sets/t-mathematics-2026-353-flow-block-credit-check.py) |
| #354 | [不相交后叶提升；整个重三集族非 FC，四集线性余项缩至 24496n](frankl-four-sets/t-mathematics-2026-354-private-leaves-heavy-triples-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-354-private-leaves-heavy-triples-check.py](frankl-four-sets/t-mathematics-2026-354-private-leaves-heavy-triples-check.py) |
| #355 | [随来源行变动的私人后叶证书，覆盖全部 17 型；四集线性余项降至 220n](frankl-four-sets/t-mathematics-2026-355-adaptive-private-leaves-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-355-adaptive-private-leaves-check.py](frankl-four-sets/t-mathematics-2026-355-adaptive-private-leaves-check.py) |

## 超图密度、影图与熵证书

#394 给一类指定端口拼接超图的精确密度指数；#395 给带角色关系式的逐接口熵判据。均不主张解决一般影图问题。

| 编号 | 论证正文 | 复算与状态 |
|---|---|---|
| #394 | [指定端口拼接的超图与影图密度指数](hypergraph-density-entropy/t-mathematics-2026-394-sidorenko-marginal-shadow-ports-zh.md) | [作者有限复算](hypergraph-density-entropy/t-mathematics-2026-394-sidorenko-marginal-shadow-ports-check.py)，未独立复核、未 Lean |
| #395 | [逐接口 KL 判据和严格熵反控的有限关系编译](hypergraph-density-entropy/t-mathematics-2026-395-projection-type-entropy-zh.md) | [作者有限复算](hypergraph-density-entropy/t-mathematics-2026-395-projection-type-entropy-check.py)，未独立复核、未 Lean |
| #396 | [有序紧圈按块闭合：偶批次与全长度上界](hypergraph-density-entropy/t-mathematics-2026-396-boxed-tight-cycles-zh.md) | [作者有限复算](hypergraph-density-entropy/t-mathematics-2026-396-boxed-tight-cycles-check.py)，未独立复核、未 Lean |
| #397 | [闭圈与开链熵差：三元有序紧圈奇批次上界](hypergraph-density-entropy/t-mathematics-2026-397-closed-open-tight-cycle-zh.md) | [作者有限复算](hypergraph-density-entropy/t-mathematics-2026-397-closed-open-tight-cycle-check.py)，未独立复核、未 Lean |
| #398 | [紧圈与方格的非正性：两个独立构造](hypergraph-density-entropy/t-mathematics-2026-398-even-tight-cycles-and-grids-zh.md) | [紧圈复算](hypergraph-density-entropy/t-mathematics-2026-398-tight-cycle-face-sign-check.py)、[方格复算](hypergraph-density-entropy/t-mathematics-2026-398-grid-rank-check.py)；作者稿，未独立复核 |
| #399 | [星超图的折叠与割秩判据](hypergraph-density-entropy/t-mathematics-2026-399-star-cut-folding-zh.md) | [作者精确复算](hypergraph-density-entropy/t-mathematics-2026-399-star-cut-folding-check.py)；含非 common 家族与正性对照，未独立复核 |
| #400 | [把偶阶超图正性保真搬到奇正则细分图](hypergraph-density-entropy/t-mathematics-2026-400-odd-subdivision-positivity-compiler-zh.md) | [作者精确复算](hypergraph-density-entropy/t-mathematics-2026-400-odd-subdivision-positivity-compiler-check.py)；336 点明确负例，未独立复核 |
| #401 | [不规则星网络的奇正则化与多奇阶张量联合实现](hypergraph-density-entropy/t-mathematics-2026-401-irregular-odd-regularization-zh.md) | [作者精确复算](hypergraph-density-entropy/t-mathematics-2026-401-irregular-odd-regularization-check.py)；涵盖奇偶混合及度 1、2，未独立复核 |
| #402 | [任意森林的归一化密度支配：精确线性规划](hypergraph-density-entropy/t-mathematics-2026-402-forest-density-domination-compiler-zh.md) | [作者精确复算](hypergraph-density-entropy/t-mathematics-2026-402-forest-density-domination-check.py)；含确定性有限宿主和分叉树例，未独立复核 |
| #403 | [三均匀连接树双点接口的精确密度指数](hypergraph-density-entropy/t-mathematics-2026-403-join-tree-hypergraph-domination-zh.md) | [作者复跑](hypergraph-density-entropy/t-mathematics-2026-403-join-tree-hypergraph-domination-check.py)；计入双点相关性，未独立复核 |
| #404 | [四标签相关锥与四均匀连接树](hypergraph-density-entropy/t-mathematics-2026-404-four-label-pair-correlation-cone-zh.md) | [作者复跑](hypergraph-density-entropy/t-mathematics-2026-404-four-label-pair-correlation-check.py)；接口最多两点，未独立复核 |
| #405 | [三角形到四环：已知指数的另证与稀疏常数](hypergraph-density-entropy/t-mathematics-2026-405-triangle-four-cycle-sharp-density-zh.md) | [作者复跑](hypergraph-density-entropy/t-mathematics-2026-405-triangle-four-cycle-sharp-density-check.py)；8/5 已见 2025 年定理；稀疏常数稿未独立复核 |
| #406 | [有通用相邻点对的图到 K₂,ₖ](hypergraph-density-entropy/t-mathematics-2026-406-universal-pair-codegree-domination-zh.md) | [作者复跑](hypergraph-density-entropy/t-mathematics-2026-406-universal-pair-codegree-check.py)；精确指数与最优稀疏常数，未独立复核 |
| #407 | [任意源图到任意森林的精确支配指数](hypergraph-density-entropy/t-mathematics-2026-407-arbitrary-source-forest-target-density-zh.md) | [作者复跑](hypergraph-density-entropy/t-mathematics-2026-407-arbitrary-source-forest-target-density-check.py)；第 5 问见旧稿 #55，增量是任意森林，未独立复核 |
| #408 | [带环模板的联合类型变分式](hypergraph-density-entropy/t-mathematics-2026-408-cyclic-type-lifting-density-profile-zh.md) | [作者复跑](hypergraph-density-entropy/t-mathematics-2026-408-cyclic-type-lifting-density-profile-check.py)；五环反控，不是通用有限线性规划，未独立复核 |
| #409 | [混合源块到弦图目标的有限线性规划](hypergraph-density-entropy/t-mathematics-2026-409-block-rank-chordal-density-zh.md) | [作者复跑](hypergraph-density-entropy/t-mathematics-2026-409-block-rank-chordal-density-check.py)；仅指定两类源块及割点拼接，未独立复核 |
| #410 | [稀疏偶圈前沿的谱刚性与渐近系数](hypergraph-density-entropy/t-mathematics-2026-410-sparse-cycle-spectral-frontier-zh.md) | [作者复跑](hypergraph-density-entropy/t-mathematics-2026-410-sparse-cycle-spectral-frontier-check.py)；BRRW 幂指数已知；未解决一般奇圈对，未独立复核 |
| #411 | [独立叠层的奇圈障碍与五圈稀疏常数](hypergraph-density-entropy/t-mathematics-2026-411-independent-layer-odd-cycle-barrier-zh.md) | [作者复跑](hypergraph-density-entropy/t-mathematics-2026-411-independent-layer-odd-cycle-barrier-check.py)；限定独立叠层，不解一般五圈，未独立复核 |
| #412 | [非独立团影的奇圈条件与缺口](hypergraph-density-entropy/t-mathematics-2026-412-incidence-odd-cycle-defect-zh.md) | [作者复跑](hypergraph-density-entropy/t-mathematics-2026-412-incidence-odd-cycle-defect-check.py)；不解一般五圈，未独立复核 |
| #413 | [三坐标团列升图的五圈精确最小值](hypergraph-density-entropy/t-mathematics-2026-413-tricoordinate-fiber-pentagons-zh.md) | [作者复跑](hypergraph-density-entropy/t-mathematics-2026-413-tricoordinate-fiber-pentagons-check.py)；限给定允许表和纤维，未独立复核 |

## 乘积图割与接地非线性谱

四份作者专项稿。#390 的顶点质量与边容量均须按因子分解；研究自由体积，不是定体积等周。#391 是固定维数接地谱，不是未接地第二特征值。#392 给固定有限接地图的精确指数底数；#393 在底数严格介于 0 与 1 时给精确前因子。

| 编号 | 正文 | 有限复算与复核 |
|---|---|---|
| #390 | [加权图与偏序乘积的盒形极小割](product-cuts-spectra/t-mathematics-2026-390-product-cut-box-tensorization-zh.md) | [作者有限复算](product-cuts-spectra/t-mathematics-2026-390-product-cut-box-tensorization-check.py)，未独立复核 |
| #391 | [Cheeger 锐割的熵导数、指数级差与 Hamming 前因子](product-cuts-spectra/t-mathematics-2026-391-cheeger-entropy-dirichlet-spectrum-zh.md) | [作者有限复算](product-cuts-spectra/t-mathematics-2026-391-cheeger-entropy-dirichlet-spectrum-check.py)，未独立复核 |
| #392 | [固定有限接地图：Dirichlet 谱差的精确指数底数](product-cuts-spectra/t-mathematics-2026-392-dirichlet-spectral-exponent-cut-rates-zh.md) | [作者有限复算](product-cuts-spectra/t-mathematics-2026-392-dirichlet-spectral-exponent-cut-rates-check.py)，未独立复核、未 Lean |
| #393 | [固定有限接地图：指数分支的精确前因子](product-cuts-spectra/t-mathematics-2026-393-dirichlet-spectral-prefactor-entropy-zh.md) | [作者有限复算](product-cuts-spectra/t-mathematics-2026-393-dirichlet-spectral-prefactor-entropy-check.py)，未独立复核、未 Lean |
| #432 | [非接地 p 谱在 p=1 的精确斜率、中位数选择与锐面指数贴近](product-cuts-spectra/t-mathematics-2026-432-ungrounded-cheeger-entropy-slope-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-432-ungrounded-cheeger-entropy-slope-check.py)；固定加权图近 p=1，区分谱隙与场距离，未独立复核 |
| #433 | [全锐割等半的非接地 p 谱：精确指数、前因子与近端恒等](product-cuts-spectra/t-mathematics-2026-433-balanced-ungrounded-cheeger-rate-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-433-balanced-ungrounded-cheeger-rate-check.py)；全最优割等半，未独立复核 |
| #434 | [唯一非等半最优割：中位漂移与两侧软化的竞争，相消后确见平方指数](product-cuts-spectra/t-mathematics-2026-434-unbalanced-ungrounded-cheeger-competition-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-434-unbalanced-ungrounded-cheeger-competition-check.py)；唯一不等半最优割及非相切条件，未独立复核 |
| #435 | [把任意有理加权图精确搬进无权图的非线性低谱](product-cuts-spectra/t-mathematics-2026-435-unweighted-p-spectrum-lift-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-435-unweighted-p-spectrum-lift-check.py) · [构造器](product-cuts-spectra/t-mathematics-2026-435-unweighted-p-spectrum-lift-lift.py)；有理权，低谱、1≤p≤2，未独立复核 |
| #436 | [相同全线性谱、相同 Cheeger 值，非线性谱可在一阶或指数级分离](product-cuts-spectra/t-mathematics-2026-436-cospectral-cheeger-nonlinear-separation-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-436-cospectral-cheeger-nonlinear-separation-check.py)；同归一化线性谱的无权图，未独立复核 |
| #437 | [有限网络 Poisson 方程在 p↓1 的收敛指数级解析核，以及严格零流边的超指数压差](product-cuts-spectra/t-mathematics-2026-437-poisson-zero-flow-superexponential-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-437-poisson-zero-flow-superexponential-check.py)；固定点荷和特定零流边，未独立复核 |
| #441 | [独立坐标多数舍弃的尖锐型线，以及笛卡尔积 Cheeger 常数的精确组合下界](product-cuts-spectra/t-mathematics-2026-441-product-majority-cheeger-profile-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-441-product-majority-cheeger-profile-check.py)；独立概率空间与加权积图，未独立复核 |
| #442 | [积图近极小割的盒重建：结构线性误差、轴质量平方根误差，二者均为锐阶](product-cuts-spectra/t-mathematics-2026-442-product-cheeger-box-stability-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-442-product-cheeger-box-stability-check.py)；各轴严格活跃的近等号，未独立复核 |

## 图谱：大 p 补充

| 编号 | 正文 | 复算和状态 |
|---|---|---|
| #444 | [大 p 图谱的直径前因子](product-cuts-spectra/t-mathematics-2026-444-diameter-geodesic-p-infinity-prefactor-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-444-diameter-geodesic-p-infinity-prefactor-check.py)；未独立复核、未 Lean |
| #445 | [大 p 图谱下一项的方差差](product-cuts-spectra/t-mathematics-2026-445-p-infinity-second-coefficient-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-445-p-infinity-second-coefficient-check.py)；未独立复核、未 Lean |
| #451 | [](product-cuts-spectra/t-mathematics-2026-451-weighted-cube-p-gap-profile-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-451-weighted-cube-p-gap-profile-check.py)；未独立复核、未 Lean |
| #452 | [](product-cuts-spectra/t-mathematics-2026-452-nonfair-finite-product-p-gap-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-452-nonfair-finite-product-p-gap-check.py)；未独立复核、未 Lean |
| #453 | [](product-cuts-spectra/t-mathematics-2026-453-marked-poisson-p-gap-rare-window-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-453-marked-poisson-p-gap-rare-window-check.py)；未独立复核、未 Lean |
| #454 | [](product-cuts-spectra/t-mathematics-2026-454-high-poisson-gaussian-p-gap-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-454-high-poisson-gaussian-p-gap-check.py)；未独立复核、未 Lean |
| #455 | [](product-cuts-spectra/t-mathematics-2026-455-gaussian-p-gap-dawson-edge-entropy-zh.md) | [作者复跑](product-cuts-spectra/t-mathematics-2026-455-gaussian-p-gap-dawson-edge-entropy-check.py)；未独立复核、未 Lean |

## 独立观察者：预测与多类分配

| 编号 | 正文 | 复算和状态 |
|---|---|---|
| #443 | [独立坐标的二元预测阈值](independent-prediction/t-mathematics-2026-443-leave-one-predictor-binomial-profile-zh.md) | [作者复跑](independent-prediction/t-mathematics-2026-443-leave-one-predictor-binomial-profile-check.py)；未独立复核、未 Lean |
| #446 | [均衡多类独立预测的有限与渐近常数](independent-prediction/t-mathematics-2026-446-balanced-multiclass-independent-predictors-zh.md) | [作者复跑](independent-prediction/t-mathematics-2026-446-balanced-multiclass-independent-predictors-check.py)；未独立复核、未 Lean |
| #447 | [两位独立预测者的任意先验平方根法则](independent-prediction/t-mathematics-2026-447-two-predictors-arbitrary-prior-square-root-zh.md) | [作者复跑](independent-prediction/t-mathematics-2026-447-two-predictors-arbitrary-prior-square-root-check.py)；未独立复核、未 Lean |
| #448 | [](independent-prediction/t-mathematics-2026-448-weighted-two-predictors-spectral-threshold-zh.md) | [作者复跑](independent-prediction/t-mathematics-2026-448-weighted-two-predictors-spectral-threshold-check.py)；未独立复核、未 Lean |
| #449 | [](independent-prediction/t-mathematics-2026-449-weighted-uniform-dust-second-order-zh.md) | [作者复跑](independent-prediction/t-mathematics-2026-449-weighted-uniform-dust-second-order-check.py)；未独立复核、未 Lean |
| #450 | [](independent-prediction/t-mathematics-2026-450-strong-predictor-weak-crowd-gaussian-threshold-zh.md) | [作者复跑](independent-prediction/t-mathematics-2026-450-strong-predictor-weak-crowd-gaussian-threshold-check.py)；未独立复核、未 Lean |

## 积分算子：大 p 范数

| 编号 | 正文 | 复算和状态 |
|---|---|---|
| #456 | [](operator-asymptotics/t-mathematics-2026-456-multipeak-operator-entropy-hardy-zh.md) | [作者复跑](operator-asymptotics/t-mathematics-2026-456-multipeak-operator-entropy-hardy-check.py)；未独立复核、未 Lean |
| #457 | [](operator-asymptotics/t-mathematics-2026-457-signed-volterra-weighted-peak-zh.md) | [作者复跑](operator-asymptotics/t-mathematics-2026-457-signed-volterra-weighted-peak-check.py)；未独立复核、未 Lean |
| #458 | [](operator-asymptotics/t-mathematics-2026-458-smooth-signed-kernel-frozen-curvature-zh.md) | [作者复跑](operator-asymptotics/t-mathematics-2026-458-smooth-signed-kernel-frozen-curvature-check.py)；未独立复核、未 Lean |

## 算子渐近：相容峰与几何折叠（续）

| 稿号 | 完整正文 | 范围 / 复跑 |
|---|---|---|
| #459 | [光滑变号核的相容峰混合：先冻结曲率，再做行熵](operator-asymptotics/t-mathematics-2026-459-compatible-signed-peaks-entropy-zh.md) | [作者复跑](operator-asymptotics/t-mathematics-2026-459-compatible-signed-peaks-entropy-check.py)；峰混合常数限同符号相容峰，未独立复核 |
| #460 | [稀疏实矩阵大 p 范数的解析分支、软符号冲突与割谱](operator-asymptotics/t-mathematics-2026-460-sparse-signed-matrix-analytic-norm-zh.md) | [作者复跑](operator-asymptotics/t-mathematics-2026-460-sparse-signed-matrix-analytic-norm-check.py)；固定维数稀疏实矩阵的大 p 诱导范数，未独立复核 |
| #461 | [紧李群带符号卷积的峰轨道、法向高斯与输入熵](operator-asymptotics/t-mathematics-2026-461-signed-convolution-stabilizer-tube-zh.md) | [作者复跑](operator-asymptotics/t-mathematics-2026-461-signed-convolution-stabilizer-tube-check.py)；紧连通李群与峰轨道的法向条件，未独立复核 |
| #462 | [球面奇单调带符号核的正折叠、退化峰精确常数及次项](operator-asymptotics/t-mathematics-2026-462-spherical-odd-fold-degenerate-norm-zh.md) | [作者复跑](operator-asymptotics/t-mathematics-2026-462-spherical-odd-fold-degenerate-norm-check.py)；球面奇单调核的精确折叠，未独立复核 |

## 低温熵运输、网络流与矩投影

| 稿号 | 完整正文 | 范围 / 复跑 |
|---|---|---|
| #463 | [低温熵运输的分层商图与 Sinkhorn 全慢谱](entropy-transport-flow/t-mathematics-2026-463-sinkhorn-cold-slow-spectrum-zh.md) | [作者复跑](entropy-transport-flow/t-mathematics-2026-463-sinkhorn-cold-slow-spectrum-check.py)；有限定边际问题中的局部线性化，未独立复核 |
| #464 | [按切口归一的缩放残差、温度一致 Newton 精修与两个锐例](entropy-transport-flow/t-mathematics-2026-464-sinkhorn-cut-certificate-newton-zh.md) | [作者复跑](entropy-transport-flow/t-mathematics-2026-464-sinkhorn-cut-certificate-newton-check.py)；正则缩放残差证书和 Newton 精修，非普通全局 Sinkhorn，未独立复核 |
| #465 | [任意速率的微小边际失衡，低温熵运输的非线性商图与谱换挡](entropy-transport-flow/t-mathematics-2026-465-sinkhorn-drifting-marginals-zh.md) | [作者复跑](entropy-transport-flow/t-mathematics-2026-465-sinkhorn-drifting-marginals-check.py)；边际漂移下块流和慢谱，未独立复核 |
| #466 | [带指数级供需的有向流，有限层算法与全部边首项](entropy-transport-flow/t-mathematics-2026-466-forced-tropical-flow-filtration-zh.md) | [作者复跑](entropy-transport-flow/t-mathematics-2026-466-forced-tropical-flow-filtration-check.py)；固定强连通有向网络、指数供需，未独立复核 |
| #467 | [指数—幂—对数同档破同价，以及强制有向流的收敛解析展开](entropy-transport-flow/t-mathematics-2026-467-lex-scale-flow-analytic-germ-zh.md) | [作者复跑](entropy-transport-flow/t-mathematics-2026-467-lex-scale-flow-analytic-germ-check.py)；字典序多尺度与有限单项式下的解析展开，未独立复核 |
| #468 | [Sinkhorn 在低温平衡附近的真实多时钟非线性动力学](entropy-transport-flow/t-mathematics-2026-468-sinkhorn-nonlinear-slow-clocks-zh.md) | [作者复跑](entropy-transport-flow/t-mathematics-2026-468-sinkhorn-nonlinear-slow-clocks-check.py)；平衡有界对数邻域的非线性多时间窗，未独立复核 |
| #469 | [非图矩约束的熵投影，秩过滤、收敛展开与 Hessian 谱](entropy-transport-flow/t-mathematics-2026-469-entropy-moment-rank-filtration-zh.md) | [作者复跑](entropy-transport-flow/t-mathematics-2026-469-entropy-moment-rank-filtration-check.py)；非图有限实矩约束、秩分层，未独立复核 |

## 有限样本的稀有事件与统计估计

| 稿号 | 完整正文 | 范围 / 复跑 |
|---|---|---|
| #470 | [多速率稀有矩的 Gaussian–Poisson 似然，以及有限 MLE 的逃逸](statistical-asymptotics/t-mathematics-2026-470-local-gaussian-poisson-mle-escape-zh.md) | [作者复跑](statistical-asymptotics/t-mathematics-2026-470-local-gaussian-poisson-mle-escape-check.py)；固定样本量下的多速率似然与有限 MLE 逃逸，未独立复核 |
| #471 | [稀有单元诱发的 MLE 逃逸速率与高斯扰动传递](statistical-asymptotics/t-mathematics-2026-471-escaping-mle-rank-transfer-zh.md) | [作者复跑](statistical-asymptotics/t-mathematics-2026-471-escaping-mle-rank-transfer-check.py)；按观测事件的条件逃逸速率，未独立复核 |

## 鲁棒插值与面覆盖

| 稿号 | 完整正文 | 范围 / 复跑 |
|---|---|---|
| #472 | [不确定各向异性的插值，精确面覆盖公式与三角剖分反障碍](robust-interpolation/t-mathematics-2026-472-robust-interpolation-face-cover-zh.md) | [作者复跑](robust-interpolation/t-mathematics-2026-472-robust-interpolation-face-cover-check.py)；固定采样点与有限组曲率界的极小最大插值，未独立复核 |

## 鲁棒插值与面覆盖（续）

| 稿号 | 完整正文 | 范围 / 复跑 |
|---|---|---|
| #473 | [交曲率插值：哪些样点分布使共同二次型达到真实最坏误差？](robust-interpolation/t-mathematics-2026-473-intersection-curvature-jensen-zh.md) | [作者复跑](robust-interpolation/t-mathematics-2026-473-intersection-curvature-jensen-check.py)；共同曲率界的精确判据及有限 LP，未独立复核 |
| #474 | [交曲率插值的 Delaunay 边判据：逐点基线饱和、网格刚性和曲率菜单设计](robust-interpolation/t-mathematics-2026-474-delaunay-active-edge-rigidity-zh.md) | [作者复跑](robust-interpolation/t-mathematics-2026-474-delaunay-active-edge-rigidity-check.py)；固定共同二次型的逐点达到，不是全域最大值判据，未独立复核 |

## 多尺度观测与采样

| 稿号 | 完整正文 | 范围 / 复跑 |
|---|---|---|
| #475 | [近合并热衰减模态的全谱首项与最弱观测最优采样](modal-observability/t-mathematics-2026-475-modal-observability-sampling-zh.md) | [作者复跑](modal-observability/t-mathematics-2026-475-modal-observability-sampling-check.py)；已知实衰减率、单探头与最弱模态采样，未独立复核 |
| #478 | [多探头遇到频率与采样时刻同时合并：双簇树流给全谱幂次](modal-observability/t-mathematics-2026-478-dual-cluster-modal-flow-zh.md) | [作者复跑](modal-observability/t-mathematics-2026-478-dual-cluster-modal-flow-check.py)；已知实衰减、多探头双簇树，保留特殊系数相消限制，未独立复核 |

## 时间不可逆性与观测

| 稿号 | 完整正文 | 范围 / 复跑 |
|---|---|---|
| #476 | [粗粒化保留多少时间不可逆性：有限桥证书与单后继精确公式](irreversibility/t-mathematics-2026-476-coarse-arrow-pair-bridges-zh.md) | [作者复跑](irreversibility/t-mathematics-2026-476-coarse-arrow-pair-bridges-check.py)；完整粗观测序列，不假设粗过程仍为马尔可夫，未独立复核 |
| #477 | [小测量误差抹掉的时间箭头：全正链的一阶二分与稀疏环的任意阶](irreversibility/t-mathematics-2026-477-noisy-arrow-loss-order-zh.md) | [作者复跑](irreversibility/t-mathematics-2026-477-noisy-arrow-loss-order-check.py)；全正链与稀疏环，区分已知一阶系数和新判据，未独立复核 |

## Wasserstein 重心稳定性

| 稿号 | 完整正文 | 范围 / 复跑 |
|---|---|---|
| #479 | [逐坐标 Wasserstein 重心下界的定量稳定性：共同秩修复及符号边精确例](transport-stability/t-mathematics-2026-479-copula-barycenter-repair-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-479-copula-barycenter-repair-check.py)；共同依赖结构修复，保持各输入坐标边缘，未独立复核 |

| #480 | [Grassmann 切片 Wasserstein 的全局二次稳定性、尖锐幂次与退化分类](transport-stability/t-mathematics-2026-480-grassmann-sliced-deficit-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-480-grassmann-sliced-deficit-check.py)，依赖 [平面工具](transfer-tools/planar_sliced.py)；有界支撑及参考分布不共线，未独立复核 |
| #484 | [半圆边缘 16 线障碍与四次矩投影缺口](transport-stability/t-mathematics-2026-484-beta-elliptope-gap-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-484-beta-elliptope-gap-check.py) · [独立工具](transfer-tools/quartic_projection_gap.py)；未独立复核 |
| #485 | [奇圈圆边的最优输运误差与实维修复](transport-stability/t-mathematics-2026-485-odd-cycle-spherical-edges-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-485-odd-cycle-spherical-edges-check.py) · [独立工具](transfer-tools/beta_edge_coupling.py)；未独立复核 |

| #486 | [平行细分的精确首项与 K₄ 中点障碍](transport-stability/t-mathematics-2026-486-spherical-subdivision-gap-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-486-spherical-subdivision-gap-check.py) · [独立工具](transfer-tools/spherical_subdivision_bounds.py)；未独立复核 |
| #487 | [圆相位相容性与协方差下界何时可达](transport-stability/t-mathematics-2026-487-phase-ellipse-rigidity-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-487-phase-ellipse-rigidity-check.py) · [独立工具](transfer-tools/phase_ellipse_certificate.py)；未独立复核 |
| #488 | [长细分圆边费用的共同路径极限](transport-stability/t-mathematics-2026-488-circle-subdivision-gamma-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-488-circle-subdivision-gamma-check.py) · [独立工具](transfer-tools/arcsine_energy_certificate.py)；未独立复核 |
| #489 | [全负完全图的球面分位构造](transport-stability/t-mathematics-2026-489-sphere-quantile-cliques-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-489-sphere-quantile-cliques-check.py) · [独立工具](transfer-tools/sphere_quantile_energy.py)；未独立复核 |
| #490 | [保边缘的球面扭转与更低能量](transport-stability/t-mathematics-2026-490-sphere-twist-descent-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-490-sphere-twist-descent-check.py) · [独立工具](transfer-tools/sphere_twist_energy.py)；未独立复核 |
| #491 | [两个尺度的联合极限与可交换降维](transport-stability/t-mathematics-2026-491-exchangeable-subdivision-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-491-exchangeable-subdivision-check.py) · [工具](transfer-tools/exchangeable_arc_lower.py)；未独立复核 |
| #492 | [方形分位连接与联合极限上界](transport-stability/t-mathematics-2026-492-rank-projection-connector-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-492-rank-projection-connector-check.py) · [工具](transfer-tools/rank_projection_connector.py)；未独立复核 |
| #493 | [有限切点层级与独立端点下证](transport-stability/t-mathematics-2026-493-martingale-grid-dual-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-493-martingale-grid-dual-check.py) · [工具](transfer-tools/path_grid_dual.py) · [证书](transport-stability/exchangeable_grid_dual_k8.json)；未独立复核 |
| #494 | [高斯尺度混合的角能等号刻画](transport-stability/t-mathematics-2026-494-gaussian-hankel-rigidity-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-494-gaussian-hankel-rigidity-check.py) · [工具](transfer-tools/hankel_energy_gap.py)；未独立复核 |
| #495 | [球坐标边缘的首个有符号图障碍](transport-stability/t-mathematics-2026-495-frame-marginal-rigidity-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-495-frame-marginal-rigidity-check.py) · [工具](transfer-tools/frame_marginal_rigidity.py)；未独立复核 |
| #496 | [保有限矩的有限图径向延拓反例](transport-stability/t-mathematics-2026-496-finite-projection-counter-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-496-finite-projection-counter-check.py) · [工具](transfer-tools/marginal_projection_counter.py)；未独立复核 |
| #497 | [同有限矩但角度等号不同的反例](transport-stability/t-mathematics-2026-497-abel-moment-status-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-497-abel-moment-status-check.py) · [工具](transfer-tools/abel_moment_obstruction.py)；未独立复核 |
| #498 | [角窗稳定性与有理偶矩下证](transport-stability/t-mathematics-2026-498-angular-window-stability-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-498-angular-window-stability-check.py) · [工具](transfer-tools/angular_moment_gap.py) · [作者勘误](transport-stability/t-erratum-2026-498-even-moment-symmetry-zh.md)；未独立复核 |
| #499 | [内部 Abel 扰动的临界正则性](transport-stability/t-mathematics-2026-499-critical-abel-layers-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-499-critical-abel-layers-check.py) · [工具](transfer-tools/critical_abel_layers.py)；未独立复核 |
| #500 | [原点和端点的 Abel 边界障碍](transport-stability/t-mathematics-2026-500-boundary-abel-obstruction-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-500-boundary-abel-obstruction-check.py) · [工具](transfer-tools/boundary_abel_obstruction.py)；未独立复核 |
| #501 | [树宽二的球面角优化与区间相位判据](transport-stability/t-mathematics-2026-501-spherical-width2-qp-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-501-spherical-width2-qp-check.py) · [工具](transfer-tools/spherical_width2_qp.py)；未独立复核 |
| #502 | [树宽与径向延拓间的严格分离](transport-stability/t-mathematics-2026-502-width-radial-separation-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-502-width-radial-separation-check.py) · [工具](transfer-tools/uniform_radial_projection_patch.py)；未独立复核 |
| #503 | [测试方向代数约束与径向刚性](transport-stability/t-mathematics-2026-503-secant-radial-rigidity-zh.md) | [作者复跑](transport-stability/t-mathematics-2026-503-secant-radial-rigidity-check.py) · [工具](transfer-tools/projective_radial_patch.py)；未独立复核 |

## 混合判别式与颜色计数

| 稿号 | 完整正文 | 范围 / 复跑 |
|---|---|---|
| #504 | [混合判别式的维数无关单片下界](determinantal-probability/t-mathematics-2026-504-mixed-discriminant-slack-zh.md) | [作者复跑](determinantal-probability/t-mathematics-2026-504-mixed-discriminant-slack-check.py) · [工具](transfer-tools/mixed_discriminant_slack.py) · [先行校准](determinantal-probability/t-note-2026-504-sra-stability-prior-art-zh.md)；未独立复核 |
| #505 | [混合判别式谱窗内的平方和下界](determinantal-probability/t-mathematics-2026-505-mixed-discriminant-spectral-window-zh.md) | [作者复跑](determinantal-probability/t-mathematics-2026-505-mixed-discriminant-spectral-window-check.py) · [工具](transfer-tools/mixed_discriminant_spectral_window.py)；未独立复核 |
| #506 | [行列式颜色计数的局部高斯近似](determinantal-probability/t-mathematics-2026-506-determinantal-color-local-zh.md) | [作者复跑](determinantal-probability/t-mathematics-2026-506-determinantal-color-local-check.py) · [工具](transfer-tools/determinantal_color_local.py)；未独立复核 |
| #507 | [快块高斯与慢块离散的联合近似](determinantal-probability/t-mathematics-2026-507-determinantal-hybrid-local-zh.md) | [作者复跑](determinantal-probability/t-mathematics-2026-507-determinantal-hybrid-local-check.py) · [工具](transfer-tools/color_multiscale_split.py)；未独立复核 |
| #508 | [小谱缺陷下的有向 Poisson 转移](determinantal-probability/t-mathematics-2026-508-determinantal-poisson-transfers-zh.md) | [作者复跑](determinantal-probability/t-mathematics-2026-508-determinantal-poisson-transfers-check.py) · [工具](transfer-tools/determinantal_poisson_transfers.py)；未独立复核 |
| #509 | [有界投影缺陷的粒穴与 Poisson 极限](determinantal-probability/t-mathematics-2026-509-projection-defect-limit-zh.md) | [作者复跑](determinantal-probability/t-mathematics-2026-509-projection-defect-limit-check.py) · [工具](transfer-tools/projection_defect_ledger.py)；未独立复核 |
| #510 | [半阈值的规范中心计数反向](determinantal-probability/t-mathematics-2026-510-canonical-color-threshold-zh.md) | [作者复跑](determinantal-probability/t-mathematics-2026-510-canonical-color-threshold-check.py) · [工具](transfer-tools/canonical_color_threshold.py)；未独立复核 |
| #511 | [秩旗连续缺额的区间生成规则](determinantal-probability/t-mathematics-2026-511-determinantal-flag-seams-zh.md) | [作者复跑](determinantal-probability/t-mathematics-2026-511-determinantal-flag-seams-check.py) · [工具](transfer-tools/determinantal_rank_flag.py)；未独立复核 |
| #512 | [基本可达性与泛型非零判据](determinantal-probability/t-mathematics-2026-512-flag-fundamental-reach-zh.md) | [作者复跑](determinantal-probability/t-mathematics-2026-512-flag-fundamental-reach-check.py) · [工具](transfer-tools/flag_seam_witness.py)；未独立复核 |
| #513 | [正权双缝取零的复杂度界](determinantal-probability/t-mathematics-2026-513-positive-weight-zero-zh.md) | [作者复跑](determinantal-probability/t-mathematics-2026-513-positive-weight-zero-check.py) · [工具](transfer-tools/dirichlet_order_witness.py)；未独立复核 |

## Markov 粗观测与隐状态

| 稿号 | 完整正文 | 范围 / 复跑 |
|---|---|---|
| #481 | [粗观测损失的二阶记忆与转移算子](markov-observation/t-mathematics-2026-481-lumping-memory-resolvent-zh.md) | [作者复跑](markov-observation/t-mathematics-2026-481-lumping-memory-resolvent-check.py) · [独立工具](transfer-tools/lumping_memory.py)；未独立复核 |
| #482 | [粗观测首次偏离 Markov 性的词见证](markov-observation/t-mathematics-2026-482-sharp-markov-contact-zh.md) | [作者复跑](markov-observation/t-mathematics-2026-482-sharp-markov-contact-check.py) · [独立工具](transfer-tools/markov_contact.py)；未独立复核 |
| #483 | [用有限词控制正 HMM 的整路径 KL 率](markov-observation/t-mathematics-2026-483-relative-hmm-kl-zh.md) | [作者复跑](markov-observation/t-mathematics-2026-483-relative-hmm-kl-check.py) · [独立工具](transfer-tools/hmm_kl_interval.py)；未独立复核 |

[三十六个可运行工具、适用边界和运行示例](transfer-tools/README-programs-zh.md)。

这些方法依赖文中列明的输入和近极值结构；不是对任意超图都可用的重建保证。

| 编号 | 正文 | 有限复算与复核 |
|---|---|---|
| #345 | [四集近极值的顶点度刚性与全体高共度分布](tools-and-algorithms/t-mathematics-2026-345-four-set-degree-and-codegree-limit-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-345-four-set-degree-profile-check.py](tools-and-algorithms/t-mathematics-2026-345-four-set-degree-profile-check.py) |
| #346 | [四集近极值：从带标号共度表稳健恢复原族到线性精度](tools-and-algorithms/t-mathematics-2026-346-four-set-codegree-reconstruction-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-346-codegree-reconstruction-check.py](tools-and-algorithms/t-mathematics-2026-346-codegree-reconstruction-check.py) |
| #347 | [四集近极值的次二次空间流式恢复](tools-and-algorithms/t-mathematics-2026-347-streaming-four-set-reconstruction-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-347-streaming-reconstruction-check.py](tools-and-algorithms/t-mathematics-2026-347-streaming-reconstruction-check.py) |
| #348 | [两遍线性词空间直接恢复四集根，并取得到模型类的加性常数近似](tools-and-algorithms/t-mathematics-2026-348-two-pass-four-set-root-reconstruction-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-348-two-pass-root-reconstruction-check.py](tools-and-algorithms/t-mathematics-2026-348-two-pass-root-reconstruction-check.py) |

## Frankl 公共叶：频率极限、提升判据与精确三点公式

想看最新完整结果，先读 #359。它求出一个三点核心、任意公共叶数下的精确标记频率下确界；不能外推到一般并闭族。#356–358 是同路线的证明基础或其他规模结论，不把连续改进计作多道已解原题。

| 编号 | 正文 | 有限复算与复核 |
|---|---|---|
| #356 | [固定核心、全公共叶的标记频率极限](frankl-common-leaves/t-mathematics-2026-356-common-leaf-marked-frequency-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-356-common-leaf-marked-frequency-check.py](frankl-common-leaves/t-mathematics-2026-356-common-leaf-marked-frequency-check.py) |
| #357 | [全公共叶提升的有限 FC 门槛：紧纤维兼容条件](frankl-common-leaves/t-mathematics-2026-357-exact-common-leaf-lifting-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-357-exact-common-leaf-lifting-check.py](frankl-common-leaves/t-mathematics-2026-357-exact-common-leaf-lifting-check.py) |
| #358 | [单根公共叶极限：核心增长的对数项和真正多叶增益](frankl-common-leaves/t-mathematics-2026-358-single-root-multileaf-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-358-single-root-multileaf-check.py](frankl-common-leaves/t-mathematics-2026-358-single-root-multileaf-check.py) |
| #359 | [三点单核、任意单叶花瓣的精确标记频率](frankl-common-leaves/t-mathematics-2026-359-exact-three-core-frequency-zh.md) | 作者稿，未独立复核；[t-mathematics-2026-359-exact-three-core-frequency-check.py](frankl-common-leaves/t-mathematics-2026-359-exact-three-core-frequency-check.py) |
| #360 | [三点核心：下确界不能由任何有限扩张取到](frankl-common-leaves/t-mathematics-2026-360-three-core-attainment-second-order-zh.md) | 作者稿，未独立复核；[有限算术](frankl-common-leaves/t-mathematics-2026-360-three-core-attainment-second-order-check.py) |
| #361 | [四点核心：多叶增益与子立方纤维最小割](frankl-common-leaves/t-mathematics-2026-361-four-core-rectangular-mincut-zh.md) | 作者稿，未独立复核；[有限证书](frankl-common-leaves/t-mathematics-2026-361-four-core-rectangular-mincut-check.py) |
| #362 | [任意核心与叶规模：统一的频率对数项](frankl-common-leaves/t-mathematics-2026-362-uniform-root-leaf-crossover-zh.md) | 作者稿，未独立复核；[复算](frankl-common-leaves/t-mathematics-2026-362-uniform-root-leaf-crossover-check.py) |
| #363 | [统一渐近公式的对数周期修正](frankl-common-leaves/t-mathematics-2026-363-root-leaf-log-periodic-phase-zh.md) | 作者稿，未独立复核；[边界和算术](frankl-common-leaves/t-mathematics-2026-363-root-leaf-log-periodic-phase-check.py) |
| #364 | [少叶区的精确值与单生成集的有限误差](frankl-common-leaves/t-mathematics-2026-364-few-leaf-exact-dyadic-zh.md) | 作者稿，未独立复核；[复算](frankl-common-leaves/t-mathematics-2026-364-few-leaf-exact-dyadic-check.py) |
| #365 | [互斥旧根共叶的精确无约束欠额和带约束渐近](frankl-common-leaves/t-mathematics-2026-365-disjoint-roots-shared-leaf-rate-zh.md) | 作者稿，未独立复核；[复算](frankl-common-leaves/t-mathematics-2026-365-disjoint-roots-shared-leaf-rate-check.py) |
| #366 | [输入互斥阈值树及一类重叠根实例](frankl-common-leaves/t-mathematics-2026-366-witness-coupled-threshold-roots-zh.md) | 作者稿，未独立复核；[有限复算](frankl-common-leaves/t-mathematics-2026-366-witness-coupled-threshold-roots-check.py) |
| #367 | [任意重叠根的加权见证流（不约束旧点频率）](frankl-common-leaves/t-mathematics-2026-367-universal-weighted-witness-flow-zh.md) | 作者稿，未独立复核；[有限复算](frankl-common-leaves/t-mathematics-2026-367-universal-weighted-witness-flow-check.py) |
| #369 | [两个互斥三点根共享全部叶：精确频率](frankl-common-leaves/t-mathematics-2026-369-exact-double-three-core-frequency-zh.md) | 作者稿，未独立复核；[有限复算](frankl-common-leaves/t-mathematics-2026-369-exact-double-three-core-frequency-check.py) |

## 近幂集、Reimer 稳定性与半频门槛

这一组讨论均值接近 Reimer 下界时的结构与频率，#369 另归公共叶。#372 将足够大情形的半频窗口扩大；#373 将窗口推进到一个绝对常数，但未数值化或证明最优；#374 给出其中一次并根耦合的另一种构造。都不证明一般 Frankl 猜想。

| 编号 | 正文 | 有限复算与复核 |
|---|---|---|
| #368 | [逆 Reimer 稳定性及公共叶极值的统一间隙](reimer-stability/t-mathematics-2026-368-reimer-inverse-fan-stability-zh.md) | 作者稿，未独立复核；[有限复算](reimer-stability/t-mathematics-2026-368-reimer-inverse-fan-stability-check.py) |
| #370 | [逆 Reimer 的对数改进和最优前导系数](reimer-stability/t-mathematics-2026-370-sharp-inverse-reimer-logarithmic-zh.md) | 作者稿，未独立复核；[有限复算](reimer-stability/t-mathematics-2026-370-sharp-inverse-reimer-logarithmic-check.py) |
| #371 | [充分近幂集的并闭族确有半频元素](reimer-stability/t-mathematics-2026-371-near-powerset-half-frequency-zh.md) | 作者稿，未独立复核；[有限复算](reimer-stability/t-mathematics-2026-371-near-powerset-half-frequency-check.py) |
| #372 | [相对并稳定的次高斯尾界与半频窗口](reimer-stability/t-mathematics-2026-372-relative-rise-subgaussian-half-zh.md) | 作者稿，未独立复核；[有限复算](reimer-stability/t-mathematics-2026-372-relative-rise-subgaussian-half-check.py) |
| #373 | [相对 Reimer 定理：绝对缺口内的 Frankl 半频](reimer-stability/t-mathematics-2026-373-relative-reimer-dense-fc-zh.md) | 作者稿，未独立复核；[有限复算](reimer-stability/t-mathematics-2026-373-relative-reimer-dense-fc-check.py) |
| #374 | [反顶点并根匹配与保并交的输运](reimer-stability/t-mathematics-2026-374-antipodal-root-match-determinant-zh.md) | 作者稿，未独立复核；[有限复算](reimer-stability/t-mathematics-2026-374-antipodal-root-match-determinant-check.py) |

## 没有宣称解决什么

一般 Rota 基猜想、一般 Frankl 猜想、Frankl 四集精确门槛均不在本批的已解清单。正文里的待解方向只是后续问题。部分稿件间存在引用关系，最新上界不抹掉旧方法，也不把旧稿与加强稿重复计作原题。

[返回早期公开报告](../tanwei-report-zh.md) · [返回证明仓库总目录](../README.md)

## 完整层：临界层、删集鲁棒性与密度

完整层及明确假设的删集专项，不外推到任意并闭族。

| 编号 | 正文 | 有限复算与复核 |
|---|---|---|
| #375 | [完整同层族的 Frankl 完备窗口：主偏移是半个 \(\sqrt{d\ln d}\)](complete-layer-fc/t-mathematics-2026-375-complete-layer-fc-threshold-zh.md) | [作者有限复算](complete-layer-fc/t-mathematics-2026-375-complete-layer-fc-threshold-check.py)，未独立复核 |
| #376 | [半立方的相对秩逆定理，以及完整同层阈值的中性模板边界](complete-layer-fc/t-mathematics-2026-376-relative-rank-half-cube-stability-zh.md) | [作者有限复算](complete-layer-fc/t-mathematics-2026-376-relative-rank-half-cube-stability-check.py)，未独立复核 |
| #377 | [完整同层的 Frankl 完备阈值：第二项同时确定，有限只剩相邻两层](complete-layer-fc/t-mathematics-2026-377-complete-layer-one-step-window-zh.md) | [作者有限复算](complete-layer-fc/t-mathematics-2026-377-complete-layer-one-step-window-check.py)，未独立复核 |
| #378 | [完整同层 Frankl 完备性：所有 \(d\ge95\) 最后一层判定](complete-layer-fc/t-mathematics-2026-378-exact-complete-layer-fc-large-zh.md) | [作者有限复算](complete-layer-fc/t-mathematics-2026-378-exact-complete-layer-fc-large-check.py)，未独立复核 |
| #379 | [最大 Frankl 完备层的真正 FC 数：近饱和维数与删边谱判据](complete-layer-fc/t-mathematics-2026-379-critical-layer-fc-near-saturation-zh.md) | [作者有限复算](complete-layer-fc/t-mathematics-2026-379-critical-layer-fc-near-saturation-check.py)，未独立复核 |
| #380 | [临界 Frankl 完备数全维趋于整层：循环窗向上联动删行](complete-layer-fc/t-mathematics-2026-380-critical-layer-cyclic-windows-zh.md) | [作者有限复算](complete-layer-fc/t-mathematics-2026-380-critical-layer-cyclic-windows-check.py)，未独立复核 |
| #381 | [不作压缩的临界层精确判定，及任意稀删的次指数正保证](complete-layer-fc/t-mathematics-2026-381-direct-rank-sparse-deletion-fc-zh.md) | [作者有限复算](complete-layer-fc/t-mathematics-2026-381-direct-rank-sparse-deletion-fc-check.py)，未独立复核 |
| #382 | [临界层任意稀删的二进制指数为 1](complete-layer-fc/t-mathematics-2026-382-exponential-critical-layer-resilience-zh.md) | [作者有限复算](complete-layer-fc/t-mathematics-2026-382-exponential-critical-layer-resilience-check.py)，未独立复核 |


## 带权并闭：偏置、锥转移与普通并闭归约

各项覆盖条件见正文。#385 给出等价与反例转化，不是一般带权 Frankl 的证明。

| 编号 | 正文 | 有限复算与复核 |
|---|---|---|
| #383 | [乘积偏置下的完整层 Frankl 阈值](weighted-union-closed/t-mathematics-2026-383-biased-complete-layer-fc-zh.md) | [作者有限复算](weighted-union-closed/t-mathematics-2026-383-biased-complete-layer-fc-check.py)，未独立复核 |
| #384 | [Phan 的加权 k-并闭问题：新维数区间及靠顶层的精确门槛](weighted-union-closed/t-mathematics-2026-384-weighted-k-union-closed-cone-transfer-zh.md) | [作者有限复算](weighted-union-closed/t-mathematics-2026-384-weighted-k-union-closed-cone-transfer-check.py)，未独立复核 |
| #385 | [Phan 的固定 k 问题可精确降到普通加权 Frankl](weighted-union-closed/t-mathematics-2026-385-phan-fixed-k-ordinary-rigidity-zh.md) | [作者有限复算](weighted-union-closed/t-mathematics-2026-385-phan-fixed-k-ordinary-rigidity-check.py)，未独立复核 |
| #386 | [线性簇的加权占优与固定归一权反控](weighted-union-closed/t-mathematics-2026-386-weighted-frankl-sidon-clusters-zh.md) | [作者有限复算](weighted-union-closed/t-mathematics-2026-386-weighted-frankl-sidon-clusters-check.py)，未独立复核 |
| #387 | [干净生成覆盖的异质删星证书](weighted-union-closed/t-mathematics-2026-387-clean-star-weighted-frankl-zh.md) | [作者有限复算](weighted-union-closed/t-mathematics-2026-387-clean-star-weighted-frankl-check.py)，未独立复核 |
| #388 | [五点以内异质旧锚的精确判据](weighted-union-closed/t-mathematics-2026-388-heterogeneous-anchor-gate-cone-zh.md) | [作者有限复算](weighted-union-closed/t-mathematics-2026-388-heterogeneous-anchor-gate-cone-check.py)，未独立复核 |
| #389 | [乘积立方体的精确 OR 割与嵌套旧锚](weighted-union-closed/t-mathematics-2026-389-rooted-or-cut-nested-anchor-zh.md) | [作者有限复算](weighted-union-closed/t-mathematics-2026-389-rooted-or-cut-nested-anchor-check.py)，未独立复核 |


## 拟阵多类均分：预定端口与交换块

限定分解模型，不是一般多类均分猜想或精确 Rota 的解。

| 编号 | 正文 | 有限复算与复核 |
|---|---|---|
| #414 | [保留核心基的多类拟阵均分](matroid-equitability/t-mathematics-2026-414-pinned-matroid-equitability-zh.md) | [作者复跑](matroid-equitability/t-mathematics-2026-414-pinned-matroid-equitability-check.py)；星形 2-和及强基可排序枝，未独立复核 |
| #415 | [二和树的根端口交换与铺砌拟阵宽度](matroid-equitability/t-mathematics-2026-415-root-port-matroid-blocks-zh.md) | [作者复跑](matroid-equitability/t-mathematics-2026-415-root-port-matroid-blocks-check.py)；不保留固定中心局部基、不是一般 3-和，未独立复核 |
| #416 | [稀疏铺砌拟阵的精确类别配额](matroid-equitability/t-mathematics-2026-416-sparse-paving-equal-classes-zh.md) | [作者复跑](matroid-equitability/t-mathematics-2026-416-sparse-paving-equal-classes-check.py)；三组以上与两组奇偶障碍，未独立复核 |
| #417 | [铺砌与对偶铺砌拟阵的配额；层状 split 边界](matroid-equitability/t-mathematics-2026-417-paving-split-laminar-quotas-zh.md) | [作者复跑](matroid-equitability/t-mathematics-2026-417-paving-split-laminar-quotas-check.py)；区分不交类别与嵌套类别，未独立复核 |
| #418 | [两条前缀链的对数偏差](matroid-equitability/t-mathematics-2026-418-two-chains-partition-discrepancy-zh.md) | [作者复跑](matroid-equitability/t-mathematics-2026-418-two-chains-partition-discrepancy-check.py)；分部拟阵单链与双链、公共基反控，未独立复核 |
| #419 | [按有效分数质量控制拟阵舍入误差](matroid-equitability/t-mathematics-2026-419-effective-fractional-mass-prefix-rounding-zh.md) | [作者复跑](matroid-equitability/t-mathematics-2026-419-effective-fractional-mass-prefix-rounding-check.py)；固定排序数；不解单条加权排序，未独立复核 |
| #420 | [网络流舍入：长环、分数质量与前缀误差](matroid-equitability/t-mathematics-2026-420-cycle-length-flow-prefix-rounding-zh.md) | [作者复跑](matroid-equitability/t-mathematics-2026-420-cycle-length-flow-prefix-rounding-check.py)；流图与分部拟阵共同基；无权单序情形的同阶界，未独立复核 |

## 匹配舍入、严格预算与图分隔

| 稿号 | 完整正文 | 范围 / 复跑 |
|---|---|---|
| #421 | [探微 #421 · 短六环基本环基仍挡不住单序匹配前缀线性偏差；缺配预算的锐尺度](matching-budget-rounding/t-mathematics-2026-421-hex-chain-matching-prefix-deficit-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-421-hex-chain-matching-prefix-deficit-check.py)；六角链、单边序及匹配缺口，未独立复核 |
| #422 | [探微 #422 · 奇半边分解与二进支付：任意有向网络的近守恒舍入、二分匹配的有效质量平方根界](matching-budget-rounding/t-mathematics-2026-422-dyadic-pairing-flow-matching-prefix-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-422-dyadic-pairing-flow-matching-prefix-check.py)；任意二分图、单边序；网络流容许小失衡，未独立复核 |
| #423 | [探微 #423 · 任意分数目标的完全二分匹配向量偏差：每个范数都需要线性维数](matching-budget-rounding/t-mathematics-2026-423-guard-colour-linear-matching-discrepancy-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-423-guard-colour-linear-matching-discrepancy-check.py)；可选分数目标，不是均匀目标，未独立复核 |
| #424 | [探微 #424 · 真正均匀色匹配的单侧行型证书：类型数而非色数、可容编辑、两型精确](matching-budget-rounding/t-mathematics-2026-424-uniform-colour-row-types-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-424-uniform-colour-row-types-check.py)；少行型的均匀目标子类，未独立复核 |
| #425 | [探微 #425 · 不降低任何组效用的整数分配：总加座 \(2d-1\)，两目标精确为 1](matching-budget-rounding/t-mathematics-2026-425-parallel-cardinal-school-capacity-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-425-parallel-cardinal-school-capacity-check.py)；效用排序一致时的加座界，未独立复核 |
| #426 | [探微 #426 · 把同层成对合并一起切：一般图严格多预算匹配的 \(2mW\) 加性损失](matching-budget-rounding/t-mathematics-2026-426-batched-matching-halving-budgets-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-426-batched-matching-halving-budgets-check.py)；真匹配凸包，严格多预算，未独立复核 |
| #427 | [探微 #427 · 预算拟阵交的两侧边界：任意两拟阵单预算恰 W，三分部单预算线性秩缺口](matching-budget-rounding/t-mathematics-2026-427-budgeted-two-three-matroid-boundary-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-427-budgeted-two-three-matroid-boundary-check.py)；两个拟阵交的单预算锐界及三个拟阵反控，未独立复核 |
| #428 | [探微 #428｜严格预算匹配的盲查询舍入：缺口和尾宽的最坏权衡](matching-budget-rounding/t-mathematics-2026-428-hard-budget-matching-concentration-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-428-hard-budget-matching-concentration-check.py)；逐样本保预算；指标须固定而非自适应，未独立复核 |
| #429 | [探微 #429｜只切尚未定型的块：平面与树宽二独立集的硬预算缺口](matching-budget-rounding/t-mathematics-2026-429-separator-budget-gap-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-429-separator-budget-gap-check.py)；真独立集分解及图分隔假设，未独立复核 |
| #430 | [探微 #430｜曲率决定期望预算的尖缺口，以及稀疏目标如何恢复加性界](matching-budget-rounding/t-mathematics-2026-430-submodular-curvature-budget-gap-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-430-submodular-curvature-budget-gap-check.py)；单计数预算曲率界，已知端点单列，未独立复核 |
| #431 | [严格期望预算转换：两个替代型目标能保线性加性，三个即可能失效](matching-budget-rounding/t-mathematics-2026-431-two-three-gs-hard-budgets-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-431-two-three-gs-hard-budgets-check.py)；两类目标与多预算，三项反控，未独立复核 |
| #438 | [树上只有一个叶点上限，也能造成精确的对数级真 LP 缺口](matching-budget-rounding/t-mathematics-2026-438-negabase-leaf-budget-trees-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-438-negabase-leaf-budget-trees-check.py)；三度树单叶预算，未独立复核 |
| #439 | [哪些森林配额始终不用整数规划？单列路径判据、两列冲突证书与固定列数识别器](matching-budget-rounding/t-mathematics-2026-439-universal-integral-forest-quotas-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-439-universal-integral-forest-quotas-check.py)；冲突森林与可重叠标签，未独立复核 |
| #440 | [稠密一对一分配的安全整数配额：编译成删格，否则一条短交换环即证失败](matching-budget-rounding/t-mathematics-2026-440-dense-assignment-budget-compiler-zh.md) | [作者复跑](matching-budget-rounding/t-mathematics-2026-440-dense-assignment-budget-compiler-check.py)；有度数前提的稠密分配，未独立复核 |

## 可复用工具

- [探微工具｜并根补齐：均匀层根破坏与条件高层缺口](transfer-tools/t-tool-2026-root-padding-high-layer-mass-zh.md)
- [探微工具｜异 odds 的原秩边会计](transfer-tools/t-tool-2026-weighted-rank-boundary-ledger-zh.md)
- [探微工具｜局部禁轴锥的加权跨层输运](transfer-tools/t-tool-2026-forbidden-axis-weighted-cone-transfer-zh.md)
- [探微工具｜满锚切片与坐标差的严格投影](transfer-tools/t-tool-2026-full-anchor-fiber-deficit-projection-zh.md)

- [多重仿射链接证书](transfer-tools/t-tool-2026-multiaffine-weighted-link-certificate-zh.md)
- [删星边界输运](transfer-tools/t-tool-2026-clean-star-boundary-routing-zh.md)
- [角点蒙版门锥](transfer-tools/t-tool-2026-bernstein-masked-gate-cone-zh.md)
- [乘积立方体 OR 单调割](transfer-tools/t-tool-2026-product-cube-or-cut-zh.md)
- [乘积割盒形筛选](transfer-tools/t-tool-2026-product-cut-box-sweep-zh.md)
- [余面积割缺损谱工具](transfer-tools/t-tool-2026-coarea-defect-spectrum-zh.md)
- [静态割精确谱指数](transfer-tools/t-tool-2026-dirichlet-cut-exponent-zh.md)
- [临界割熵前因子](transfer-tools/t-tool-2026-dirichlet-entropy-prefactor-zh.md)
- [指定边际熵提升与端口拼接](transfer-tools/t-tool-2026-sidorenko-marginal-lifting-zh.md)
- [逐接口熵反控的关系编译](transfer-tools/t-tool-2026-projection-type-countercertificate-zh.md)
- [紧圈的对称块核编译](transfer-tools/t-tool-2026-sidorenko-box-compiler-zh.md)
- [闭圈—开链熵差率](transfer-tools/t-tool-2026-closed-open-entropy-rate-zh.md)
- [有符号模板色映编译](transfer-tools/t-tool-2026-signed-color-template-compiler-zh.md)
- [星超图割色映多项式](transfer-tools/t-tool-2026-star-cut-folding-polynomial-zh.md)
