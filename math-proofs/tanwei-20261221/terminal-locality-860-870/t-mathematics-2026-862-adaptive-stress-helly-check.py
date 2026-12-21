"""Author cold replay for #862. Python >= 3.10, only adjacent A385."""
from fractions import Fraction as Q
from math import floor,ceil
from pathlib import Path
import runpy
A = runpy.run_path(str(Path(__file__).with_name("t-tool-2026-adaptive-stress-window.py")))
add,sub,mul,dot = (A[k] for k in ("add","sub","mul","dot"))
certify,blocked,ni = (A[k] for k in ("certify","blocked_witness","norm_interval"))
z=(Q(0),Q(0))
def d2(u,v,diag):
    w=sub(u,v)
    return dot(w,w,diag)
def diameter2(V,diag):
    return max((d2(u,v,diag) for u in V for v in V),default=0)

def exact_audit(Y,r,rows,diag,caps,L,lam,D):
    n=len(Y)
    C=certify(r,rows,diag,L,caps)
    assert len(caps)==len(r)==n-1
    assert C["D"][0]==C["D"][1] and C["N"]==lam*C["D"][0]
    assert diameter2(Y+[p for row in rows for p,g,c in row],diag)<=D*D
    for i,(g,c) in enumerate(zip(r,caps,strict=True)):
        gl,gh=ni(g,diag)
        assert gl==gh and (not gl or sub(Y[i+1],Y[i])==mul(lam*c/gl,g))
    for i,row in enumerate(rows):
        for p,g,c in row:
            gl,gh=ni(g,diag)
            assert gl==gh and (not gl or sub(p,Y[i])==mul(lam*c/gl,g))
    a=min(caps); b=max(c for row in rows for p,g,c in row)
    m=floor(2*D/a)+1
    k=C["kappa"]
    for i in range(n+1-m):
        assert sum(k[i:i+m]) >= Q(1,8)
    bound=m*(ceil(16*L)+1)+2
    for p in C["pieces"].values():
        js=[i for i,j in p["leaf"]]
        assert not js or max(js)-min(js)+1<=bound
    # Proved norm enclosures, rather than acceptance within floating tolerance.
    inflation=Q(4)*b/(a*L*L)
    assert sum(w["hi"] for w in C["pieces"].values())<=C["D"][0]+inflation*C["spine_D"][0]
    assert C["best"] is not None
    d=C["pieces"][C["best"]]
    assert d["N"]>=lam/(1+inflation)*d["hi"]
    if lam>1+inflation:
        assert blocked(C) is not None
    return C

def honey(n,lam):
    diag=(1,3); u=((Q(1),Q(0)),(Q(-1,2),Q(1,2)),(Q(-1,2),Q(-1,2)))
    e=lambda i:mul((-1)**(i%2),u[i%3])
    r=[e(i) for i in range(n-1)]
    Y=[z]
    for v in r:
        Y.append(add(Y[-1],mul(lam,v)))
    rr=[z]+r+[z]
    rows=[]
    for i in range(n):
        gs=[sub(e(i-1),e(i))]
        if i==0:
            gs.append(mul(-1,e(-1)))
        if i==n-1:
            gs.append(e(n-1))
        rows.append([(add(Y[i],mul(lam,g)),g,Q(1)) for g in gs])
    return Y,r,rows,diag,[Q(1)]*(n-1),lam,6

def axis_square(n,lam,step):
    diag=(1,1); directions=((1,0),(0,1),(-1,0),(0,-1))
    fun=lambda i:directions[i//step%4]
    scale=lambda i:Q(1+(i//step)%2,2)
    r=[mul(scale(i),fun(i)) for i in range(n-1)]
    caps=[Q(1,2)+Q((i%step),2*step) for i in range(n-1)]
    # Opposite sides use same list of caps, so the actual displacement closes.
    Y=[z]
    for i,c in enumerate(caps):
        Y.append(add(Y[-1],mul(c*lam,fun(i))))
    rr=[z]+r+[z]; rows=[]
    for i in range(n):
        f=sub(rr[i],rr[i+1])
        raw=[(f[0],0),(0,f[1])]
        row=[]
        for j,g in enumerate(raw):
            if g!=z:
                gl,gh=ni(g,diag)
                c=Q(2+j,3)
                row.append((add(Y[i],mul(lam*c/gl,g)),g,c))
        rows.append(row)
    D=4*step+4
    return Y,r,rows,diag,caps,lam,D

positive=0
for f,ns in ((honey,(7,19,63,137,183)),(lambda n,l:axis_square(n,l,4),(10,26,52,111))):
    for n in ns:
        Y,r,rows,d,c,lam,D=f(n,Q(6,5))
        for L in (Q(1,2),Q(2),Q(7),Q(15,2),Q(13)):
            C=exact_audit(Y,r,rows,d,c,L,lam,D)
            positive+=int(blocked(C) is not None)
            if f is not honey:
                i=1
                assert r[0]==r[1] and rows[i]==[] and C["kappa"][i]==0
                assert C["height"][i]==C["height"][i+1]
                if L==2:
                    assert A["theta"](Q(i),L)!=A["theta"](Q(i+1),L)

# G can be positive even if aggregate force is zero. Also exercise irrational
# rational-vector norms and very small scales without a float or KKT assumption.
for j in (0,10,100,800):
    t=Q(1,2**j); a=(t,t); b=(-t,0); c=(0,-t)
    rr=[a,a,a,b,b,z]
    r=rr[1:-1]
    rows=[]
    for i in range(len(rr)-1):
        g=sub(rr[i],rr[i+1])
        rows.append([(mul(2,g),g,Q(1)),(b,b,Q(1)),(c,c,Q(1)),(a,a,Q(1))])
    # Reset virtual left edge to zero.
    g=mul(-1,r[0])
    rows[0]=[(mul(2,g),g,Q(1))]
    C=certify(r,rows,(1,1),2,bits=12)
    assert C["kappa"][1]>0
    lo,hi=ni(a,(1,1),12)
    assert lo*lo<dot(a,a,(1,1))<hi*hi and hi/lo<=1+Q(1,2**12)
    eta=1+Q(1,2**12)
    # Verify upper against an independent lower on true total cost using
    # a strictly larger comparison slack than the proven perturbation.
    assert sum(w["hi"] for w in C["pieces"].values())<=C["D"][0]+eta*eta*2*C["spine_D"][0]
try:
    certify([(1,0)],[[],[]],(1,1),2)
except ValueError:
    pass
else:
    raise AssertionError("unbalanced force accepted")
print("45 exact paired primal/dual windows; %d local cap-1 witnesses, 4 irrational-norm interval controls, and imbalance rejection."%positive)
