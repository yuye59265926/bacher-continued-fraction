"""A349 | masked real contractions near sqrt(3), and 3+4-block couplings.

diagnose(mask): mask[i] lists marked (-1) columns. Rules may exclude
norm <= sqrt(3+1/324) or <=sqrt(3+1e-6); inconclusive is not feasible.
A returned split gives row and column permutations to raw4 blocks.
construct(m,z): exact rational doubly stochastic M, m>=32, budget z up to
9*a+6*b where m=4*a+3*b and 0<=b<4. Requires A348 beside this file.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import runpy

DENSITY_SQUARED=F(3)+F(1,324)
SHAPE_SQUARED=F(3)+F(1,10**6)

def raw4():
    return [[F(0)]+[F(-1)]*3]+[[F(-1)]+[F(-1) if i==j else F(1,2)
         for j in range(3)] for i in range(3)]
def raw3():
    return [[F(1,2) if i==j else F(-1) for j in range(3)] for i in range(3)]

def diagnose(mask):
    raw=[tuple(x) for x in mask]; m=len(raw)
    if not m:
        raise ValueError("positive size required")
    for row in raw:
        if len(set(row))!=len(row) or any(type(j) is not int or not 0<=j<m for j in row):
            raise ValueError("invalid marked column index or duplicate")
    rows=list(map(set,raw)); cols=[set() for _ in rows]
    for i,row in enumerate(rows):
        for j in row: cols[j].add(i)
    hiR=[i for i,z in enumerate(rows) if len(z)==3]
    hiC=[j for j,z in enumerate(cols) if len(z)==3]
    z=sum(map(len,rows))
    def result(reason,witness=(),bound=DENSITY_SQUARED):
        return {"kind":"excluded","reason":reason,"witness":witness,
                "blocked_norm_squared":bound}
    for M,tag in ((rows,"row"),(cols,"column")):
        already={}
        for i,E in enumerate(M):
            if len(E)>3: return result("degree", (tag,i))
            if len(E)!=3: continue
            for j in E:
                if j in already:
                    return result("overlap", (tag,i,already[j],j))
                already[j]=i
        for i,E in enumerate(M):
            if len(E)>=3: continue
            seen={}
            for j in E:
                if j in already:
                    k=already[j]; seen[k]=seen.get(k,0)+1
                    if seen[k]>=2: return result("two-in-triple",(tag,i,k))
    p=0
    for i in hiR:
        for j in rows[i]:
            if len(cols[j])!=3: continue
            p+=1
            if all(len(rows[k])==2 for k in cols[j]-{i}):
                return result("paired-row-deficit",(i,j))
            if all(len(cols[k])==2 for k in rows[i]-{j}):
                return result("paired-column-deficit",(i,j))
    if 4*z>9*m:
        return result("density")
    if 4*z<9*m:
        return {"kind":"unresolved","marks":z}
    assert p==0 and len(hiR)==len(hiC)==m//4
    gid={i:cp for cp in hiC for i in cols[cp]}
    cid={j:rp for rp in hiR for j in rows[rp]}
    groups={}
    for i,cp in gid.items():
        choices=rows[i]-{cp}
        assert len(choices)==1
        j=next(iter(choices))
        a=cid[j]
        groups.setdefault(cp,{}).setdefault(a,[]).append((i,j))
    transpose={rp:[] for rp in hiR}
    for cp,cnt in groups.items():
        if len(cnt)==3:
            return result("three-way-row-split",(cp,tuple(cnt)),SHAPE_SQUARED)
        for rp in cnt: transpose[rp].append(cp)
    for rp,L in transpose.items():
        if len(L)==3:
            return result("three-way-column-split",(rp,tuple(L)),SHAPE_SQUARED)
    triples=[]
    for cp,cnt in groups.items():
        if len(cnt)==2:
            return result("split-cycle",(cp,tuple(cnt)),SHAPE_SQUARED)
        rp,matching=next(iter(cnt.items()))
        pairs=sorted(matching)
        triples.append(((rp,)+tuple(i for i,j in pairs),
                        (cp,)+tuple(j for i,j in pairs)))
    return {"kind":"split","blocks":tuple(sorted(triples))}

def construct(m,z=None):
    if type(m) is not int or m<32:
        raise ValueError("requires integer m>=32")
    b=(-m)%4
    a=(m-3*b)//4
    assert 4*a+3*b==m and a>=0
    ceiling=9*a+6*b
    if z is None: z=ceiling
    if type(z) is not int or not 0<=z<=ceiling:
        raise ValueError("z outside the supplied 3+4 witness")
    u=1<<(m.bit_length()+4)
    T=F(isqrt(3*u*u)+1,u)
    H=[raw4() for _ in range(a)]+[raw3() for _ in range(b)]
    left=ceiling-z
    for h in H:
        for row in h:
            for j,x in enumerate(row):
                if x==-1 and left:
                    row[j]+=F(1,m*len(h))
                    left-=1
    assert left==0
    mod=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-uniform-zero-menu.py")))
    return mod["center"](H,[T+(F(1,m) if ceiling>z else 0)]*len(H))
