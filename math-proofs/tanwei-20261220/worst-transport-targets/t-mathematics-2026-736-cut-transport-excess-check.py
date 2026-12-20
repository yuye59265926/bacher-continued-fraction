"""#736/A259 author replay: exact cut targets and Euclidean means."""
from fractions import Fraction as F
from pathlib import Path
import itertools,random,sys
if "cut_transport_excess" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-cut-transport-excess.py")
    spec=util.spec_from_file_location("cut_transport_excess",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from cut_transport_excess import build,cut_certificate,score_raw,decode,size,euclidean
rng=random.Random(736);count=0
for n in range(2,8):
    E=[(i,j,rng.randrange(1,4)) for i in range(1,n+1) for j in range(i+1,n+1) if rng.randrange(3)]
    Q=build(n,E);z=max(itertools.product((0,1),repeat=n),key=lambda s:size(Q,s))
    W=size(Q,z)
    assert score_raw(Q,(0,)+z)==W
    assert cut_certificate(Q,z)["achieved_difference"]==F(W,Q["scale"])
    for _ in range(12):
        p=[F(rng.randrange(-15,16),3) for i in range(n+1)]
        r=decode(Q,p)
        assert score_raw(Q,p)<=r["cut_weight"]<=W
        assert cut_certificate(Q,r["cut"])["weight"]>=r["cut_weight"]
    count+=1
for E in ([],[(1,2)],[(1,2),(2,3),(1,3)]):
    I=build(3,E);J=euclidean(I)
    A,B,Y=J["alpha"],J["beta"],J["sites"]
    n=len(A[0][0])
    assert len(set(x for x,w in A+B))==len(A+B)
    assert all(sum(w*x[j] for x,w in A)==sum(w*x[j] for x,w in B) for j in range(n))
    assert sum(w*sum(z*z for z in x) for x,w in A)==sum(w*sum(z*z for z in x) for x,w in B)
    for y in Y:
        assert sum(w*sum((z-v)**2 for z,v in zip(x,y)) for x,w in A)==sum(w*sum((z-v)**2 for z,v in zip(x,y)) for x,w in B)
    # Check the squared row offsets and their expected signed shift.
    off=[]
    for PP,RR in ((A,I["alpha_raw"]),(B,I["beta_raw"])):
        at=0;V=F(0)
        for tag,row,h in RR:
            for _ in range(2*h):
                x,v=PP[at];at+=1
                c=[sum((z-u)**2 for z,u in zip(x,y))-b for y,b in zip(Y,row)]
                assert len(set(c))==1
                V+=v*c[0]
        off.append(V)
    assert off[0]-off[1]==J["baseline"]
    count+=1
Q=build(3,[(1,2),(1,3),(2,3)])
assert Q["scale"]==43 and Q["euclidean_baseline"]==F(18,43)
assert cut_certificate(Q,(0,0,0))["weight"]==2
count+=1
print("OK:",count,"graph families, exact decoders/plans, balanced moments and Euclidean rows")
