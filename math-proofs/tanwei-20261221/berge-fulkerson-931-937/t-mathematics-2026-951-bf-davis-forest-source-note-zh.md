# #951 森林判据的作者源链对照（随 #954，保留历史）

Cinna Davis [作者的规定范围与 Lean 说明](https://itsdavis.com/solved-conjectures/results/berge-fulkerson/formalization/) §§Statement / What the definitions model / Proof structure；[Lean 实源](https://github.com/1337isnot1337/solved-conjectures/blob/main/lean/Conjectures/BergeFulkersonForest.lean)，相应定理 `BergeFulkersonForest.berge_fulkerson_of_switch_forest`。它在二倍图已经有四个副本边不交完美匹配，基于若干 alternating switch 构建余量圈—交换的关联图。每一开关从每个所触的旧余圈各取一条实副本边，开关的残余副本、已配副本均分别不交；允许不同开关共享原图顶点。关联图为森林、且每分量旧奇圈个数为偶时，给整图六覆盖；Lean 明说不证明起点总存在或一般 BF。归纳“按任意顺序触及彼此不同的当前分量，于是并圈；最后分量按奇偶可二分”与 #951 §2 的**一般森林机理同原则**，发布不得作为自身原创或另一项独立新颖成果计。

逐项边界（不是声称逻辑相互严格包含）：
- #951 固定同一左五极的两实际来源、固定首盖一双色、保护指定 W 和真实帽脚，是对更具体实体域的输入和操作约束；原定理不以此为输入。它的开关模型一次从每个关联圈取一个副本边，#951 的合并证明允许单个**路径段**交叠；没证明一般互相不可化归。
- #951 的**必要条件**是对这一给定调色板的完整合法外圈域：把旧余量单边支撑和全部这些外圈作实际并图，若一分量旧奇圈数奇，则任何选圈 XOR 都修不成，即便接触非森林。Davis 指定的充分定理没有表述这一固定保护域的逆向锁；必要性的奇偶守恒本身是标准计数。
- #951 的实见证为保持 W 全部22实际边及帽脚、同一第二盖不动的 D2 外6圈 9+13→24；D1 是有真实合法6圈但固定域锁住的反控。它们按所冻输入和结论验，不把特例本身说成更一般、或不能由 Davis 判据重证。
- Davis 作者仓库另有 [规定两行扩展原稿](https://itsdavis.com/solved-conjectures/results/berge-fulkerson/prescribed-pair/) 与 [自身源审计](https://itsdavis.com/solved-conjectures/results/berge-fulkerson/prescribed-pair-audit/)：公开的 NP 完全与未中匹配路径端点等同/互补是 #954 的直接近邻先行；不是一般 BF 解，作者明确标注这些规定两行结果未形式化。#954 的交错奇偶坐标和仙人掌子类不拿这些通用事实加分。
