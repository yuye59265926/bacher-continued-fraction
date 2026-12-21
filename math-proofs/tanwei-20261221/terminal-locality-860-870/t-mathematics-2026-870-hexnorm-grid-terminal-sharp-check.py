"""Author cold replay #870: A393 and A391/A390/A389/A387 adjacent."""
from fractions import Fraction as Q
from itertools import product,combinations
from pathlib import Path
import random,runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-hexnorm-terminal-sharp.py")))
build,place,norm,add,sub,scale,dot,clip,average=(A[k] for k in
    ("build","place","norm","add","sub","scale","dot","radial_clip","box_average"))
rng=random.Random(1799)
nt=ne=0
for k,n,M in ((2,2,1),(2,3,5),(3,2,4),(4,2,9)):
    d=build(k,n,M);T=d["targets"]
    Y={v:scale(d["s"],p) for v,p in d["Y"].items()}|T
    B={v:(0,0) for v in d["Y"]};work=Q(0)
    for v,w in d["spine"]:
        f=d["dual"][v,w];b=sub(d["Y"][w],d["Y"][v])
        assert norm(b)==dot(f,b)==1
        assert all(dot(h,b)<=Q(1,2) for h in A["g"] if h!=f)
        B[v]=add(B[v],f);B[w]=sub(B[w],f)
        work+=dot(f,sub(Y[w],Y[v]))
    for v,w in d["leaf"].items():
        f=scale(-1,d["dual_leaf"][v]);b=sub(d["base_leaves"][w],d["Y"][v])
        assert norm(b)==dot(f,b)==1
        assert all(dot(h,b)<=Q(1,2) for h in A["g"] if h!=f)
        B[v]=add(B[v],f);work+=dot(f,sub(Y[w],Y[v]))
    assert all(z==(0,0) for z in B.values())
    c=Q(1,64*(8*d["isoperimetric_radius"]+1))
    gap=work/len(d["edges"])-1
    assert gap>d["t"]/2 and gap**k*M>c**k
    for S in ([],list(T)[:M],rng.sample(list(T),M)):
        X,L=place(d,S)
        assert set(X)==set(Y) and len(L)==len(d["edges"])
        for v in S:assert X[v]==T[v]
        for (v,w),r in L.items():
            assert norm(sub(X[w],X[v]))==r<1
        nt+=1;ne+=len(L)

resolution=list(product(range(-5,6),repeat=2))
demos=[(tuple(map(Q,v)),clip(v,(Q(1,2),Q(-1,3)),Q(7,6))) for v in resolution]
for (u,pu),(v,pv) in combinations(demos,2):
    assert norm(sub(pu,pv))<=norm(sub(u,v))
    assert norm(sub(pu,(Q(1,2),Q(-1,3))))<=Q(7,6)

# Direct upper certificate, with very far constant points on anchor-free
# boxes before clipping. Different shifts really give different outputs.
count=0
for k,n,L in ((1,7,2),(2,5,2),(2,6,3),(3,4,2)):
    X=list(product(range(n),repeat=k))
    R=set(X)
    edges=[(v,tuple(a+int(i==j) for i,a in enumerate(v))) for v in X for j in range(k)
           if tuple(a+int(i==j) for i,a in enumerate(v)) in R]
    present={v:(Q(v[0],3),Q(sum(v[1:]),5)) for v in X}
    pins={X[0]:present[X[0]],X[-1]:present[X[-1]]}
    def local(V,E,Q0):
        return {v:present[v] if Q0 else (100,-17) for v in V}
    y,b=average(X,edges,pins,L,local)
    assert all(y[v]==p for v,p in pins.items())
    assert all(norm(sub(y[u],y[v]))<=b for u,v in edges)
    assert any(y[v]!=present[v] for v in X if v not in pins)
    count+=1
# Generic radial clipping is not universally nonexpansive: sup norm control.
a=(Q(1),Q(1));b=(Q(11,10),Q(9,10))
sup=lambda z:max(map(abs,z))
assert sup(sub(a,scale(1/sup(b),b)))>sup(sub(a,b))
print("%d true hex layouts, %d unit edges; %d exact clip pairs, %d true averaged box examples, non-hex radial failure control."%(nt,ne,len(demos)*(len(demos)-1)//2,count))
