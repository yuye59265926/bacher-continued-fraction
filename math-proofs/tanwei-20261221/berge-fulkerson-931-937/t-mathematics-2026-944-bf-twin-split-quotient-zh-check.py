"""#944 cold author replay, Python 3 standard library (not -O).
A467 plus #933 check's graph6/colour oracle functions and A457's cut audit.
The public graph6 row and BF labels are embedded; no catalogue download.
"""
from pathlib import Path
from runpy import run_path
from itertools import combinations,product
from collections import Counter,defaultdict
def local(x):return run_path(str(Path(__file__).with_name(x)))
A=local("t-tool-2026-bf-twin-split-quotient.py")
B=local("t-mathematics-2026-933-bf-pentagon-cross-seed-zh-check.py")
D=local("t-tool-2026-cubic-small-cycle-cuts.py")
SRC=b"]?@G?SGOGC?B_GO__@@A@_???C@????@?O?A??@H?????@HD?????A?_??`???E@c???????PG"
Z=(48,12,48,12,3,48,3,12,3,48,48,12,6,18,40,18,5,9,5,24,
   34,12,3,10,48,33,20,17,36,10,12,33,40,5,18,12,48,3,3,3)
ZCAP=(6,24,36,40,18,5,20,9,17,34,3,10,12,36,3,5,24,48,12,48,
      3,24,33,48,6,48,12,48,12,3,40,3,34,9,20,12,3,48,3,3)

def minloop(n,E):
    I=A["setup"](n,E,Z);full=(1<<len(E))-1;m=len(E)-5
    F=defaultdict(list)
    def go(V,B):
        if not V:
            F[B>>m].append(B);return
        bit=V&-V;i=bit.bit_length()-1;V-=bit
        for j in I[i]:
            a,b=E[j];u=a+b-i
            if u>=n:go(V,B|(1<<j))
            elif V>>u&1:go(V^(1<<u),B|(1<<j))
    go((1<<n)-1,0)
    V=F[28],F[1],F[2]
    assert tuple(map(len,V))==(7,11,15)
    H=defaultdict(list);C=Counter()
    for a,b,c in product(*V):
        if a&b&c:continue
        z=full^(a|b|c);t=(a&b)|(b&c)|(a&c)
        # If z=t=0, the identical pair of triples would itself give a 3-colouring.
        assert z!=t
        for p,q,r in H[t,z]:
            C[((a^p)|(b^q)|(c^r)).bit_count()]+=1
        H[z,t].append((a,b,c))
    assert sum(C.values())==144 and min(C)==19 and C[19]==4
    return min(C)

def extend(n,E,Z):
    pre=[-1 if max(e)<n else (g.bit_length()-1)//2 for e,g in zip(E,Z)]
    return next(B["edge_colours"](E,n,pre),None)

def check_body(l,order,forbidden):
    n,E,Z=A["k4_body"](l);r,=A["audit"](n,E,Z)["components"]
    assert n==10 and r["n2"]==6 and len(r["cut"])==6 and len(r["branch"])==4
    assert r["signs"] is None and len(r["odd"])==3
    c=extend(n,E,Z);assert (c is None)==forbidden
    if c:
        assert A["setup"](n,E,tuple(3<<(2*k) for k in c))
        assert all((3<<(2*k))==z for e,k,z in zip(E,c,Z) if max(e)>=n)
    J=list(E[:12]);W=list(Z[:12]);s=[u for u,v in E[12:]]
    assert sorted(order)==list(range(6)) and all(Z[12+i]==Z[12+j] for i,j in enumerate(order))
    K=J+[(a+n,b+n) for a,b in J]+[(s[i],n+s[j]) for i,j in enumerate(order)]
    assert len(tuple(D["cyclic_cubic_cuts"](20,K,lo=1,hi=5)))==0
    assert len(A["audit"](20,K,W+W+list(Z[12:]))["components"])==2

def main():
    N,G=B["graph6"](SRC);assert N==30
    cuts=tuple(D["cyclic_cubic_cuts"](30,G,lo=1,hi=5))
    assert len(cuts)==17 and all(len(e)==5 for e,_ in cuts)
    n,E=B["pole"](G,(6,7,15,14,10),0);assert n==25 and Z[-5:]==(12,48,3,3,3)
    # The replay's stubs go around the cap by 2 steps; in the printed
    # around-the-cap order these are [13] and [15], respectively.
    printed=lambda W: tuple(W[-5+(3*j)%5] for j in range(5))
    assert printed(Z)==(12,3,48,3,3) and printed(ZCAP)==(12,3,3,3,48)
    B['verify_cover'](n,E,ZCAP)
    for u,v in combinations(range(5),2):
        p=[-1]*(len(E)-5)+[1 if i==u else 2 if i==v else 0 for i in range(5)]
        assert next(B["edge_colours"](E,n,p),None) is None
    T=A["audit"](n,E,Z);R,=T["components"]
    assert len(T["split"])==minloop(n,E)
    assert (len(R["vertices"]),len(R["branch"]),R["n2"],len(R["cut"]))==(15,8,7,7)
    assert R["signs"] is None and R["odd"]==(0,2,8,11)
    assert Counter(a for j in R["odd"] for a in R["arcs"][j][:2])=={13:2,17:2,21:2,22:2}
    assert sum(len(R["arcs"][j][3])-1 for j in R["odd"])%2==1
    assert A["unmix"](n,E,Z,T)==Z
    n0,E0,Z0=A["k4_body"]((1,1,1))
    assert not A["audit"](n0,E0,A["unmix"](n0,E0,Z0,A["audit"](n0,E0,Z0)))["split"]
    check_body((2,2,2),(0,1,2,3,4,5),True)
    check_body((1,2,3),(0,1,2,4,3,5),False)
    print("PASS #944: exact non-3-colourable [13] pole; one minimum split core; sharp Petersen six-port body and list-only control")
if __name__=="__main__":main()
