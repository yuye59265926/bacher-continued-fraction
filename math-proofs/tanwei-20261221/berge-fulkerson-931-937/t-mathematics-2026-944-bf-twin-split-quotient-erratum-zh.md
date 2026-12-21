# 探微 #944 §1 作者勘误（不替换冻结历史）

原句（第7行）：“XI 与 XII 的 34 个非自环两三行型相同，仅少 [35]；两者共有的非自环表还缺那条易被误补的 (14)(24)，不能简写成‘任一补五环端点即全部都有’。”

更正：[Máčajová–Mazzuoccolo–Tabarelli 原刊附录，第21页](https://repozitorij.upr.si/Dokument.php?id=33042&lang=eng) 的 XI、XII 左表各有 **35 个**互异非自环两三行型；表各自第3行均有 **(14)(24)**。与同一附录第19页 I–XII 右真帽的 10 个非自环两三行型不交，合起来恰为10种遗漏两端对任选两种的45种无序组合。XI 与 XII 左表的自环差 [35] 不变。下载 PDF 的 MD5 为 34fae9d96be480ead5e1a908f013c98c；以下为只校公开原表的精确复核：
```python
import re, subprocess
from itertools import combinations
p = subprocess.check_output(["pdftotext", "-layout", "official.pdf", "-"]).decode()
def table(s):
    return {tuple(sorted(t)) for t in re.findall(r"\(([1-5]{2})\)\(([1-5]{2})\)", s)}
left = p.split("\nXI\n")[1].split("\nXIII\n")[0]
a, b = map(table, left.split("\nXII\n"))
r = table(p.split("\nI to XII\n")[1].split("\nI\n")[0])
assert len(a) == len(b) == 35 and len(r) == 10 and a == b and ("14","24") in a
assert not a & r
U = tuple(str(i)+str(j) for i,j in combinations(range(1,6),2))
assert a | r == set(combinations(U,2))
```

逐件核影响：
- #944 正文 §2–4 只取已兑现真实自环，使用实际分裂/奇偶、实边界和 K4 的长度/名单替换；25点左极检查直接验 [13] 和可封帽 [15] 行。正文不在论证中调用非自环表，A467 与检查脚本无此禁项引用，全部结构命题不变。
- #945 的 130 型、真布线和相应最小残余门槛只承接实际自环/切割与十点形态，以实际六极/七脚逐边覆盖结论完成；正文、A468、检查脚本均未用错记标签。
- #946 的十二点分类、实体六割替换、7089 真八端菜单和裸线阻碍是固定孪色脚上的实体计算；正文、A469、检查脚本均未用错记标签。保留所有已证命题及适用边界。未因此重新运行旧成果。
