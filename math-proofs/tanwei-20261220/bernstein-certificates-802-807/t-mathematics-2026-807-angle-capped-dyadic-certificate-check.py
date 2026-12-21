"""Cold replay #807/A330; keep A328 with these files."""
from collections import Counter
from fractions import Fraction as F
from math import comb
from pathlib import Path
from random import Random
from runpy import run_path

D=Path(__file__).parent
U=run_path(str(D/"t-tool-2026-angle-capped-dyadic-certificate.py"))
V=run_path(str(D/"t-tool-2026-angle-bernstein-certificate.py"))
bern=V["bernstein"]
area=V["twice_area"]
build,balance,mesh_fan=(U[k] for k in ("build","balance","triangles"))

SLOTH={(4,0):21,(3,1):24,(3,0):-36,(2,2):18,(2,1):-24,
       (2,0):18,(1,3):12,(1,2):-12,(0,4):30}
PERT={(2,0):F(3,2),(1,3):-F(3,2),(0,6):2,(2,1):-F(1,4),
      (1,4):-F(1,8),(0,7):F(1,5)}
PURE={(2,0):1,(1,2):-2,(0,4):2}

def check_mesh(mesh, p=None, eps=0):
    tris=list(mesh_fan(mesh))
    assert sum(map(area,tris))==2
    sint=U["angle_sine_lower"](mesh.r,mesh.cap)
    E=Counter()
    for T in tris:
        A=area(T)
        assert A>0
        if p is not None:
            q=p|{(0,0):p.get((0,0),0)+eps}
            assert min(bern(q,T).values())>=0
        for i in range(3):
            a,b,c=T[i],T[(i+1)%3],T[(i+2)%3]
            A2=sum((a[j]-b[j])**2 for j in range(2))
            B2=sum((a[j]-c[j])**2 for j in range(2))
            assert A*A>=sint*sint*A2*B2
            if mesh.cap==0:
                assert 2*A*A>=A2*B2
            E[tuple(sorted((a,b)))]+=1
    for (a,b),n in E.items():
        assert n==(1 if any(a[j]==b[j] in (0,1) for j in range(2)) else 2)
    return len(tris)

def run():
    rng=Random(807)
    robust=0
    for p in (PURE,SLOTH,PERT):
        for _ in range(8):
            x,y=F(rng.randrange(4),8),F(rng.randrange(4),8)
            w,h=F(rng.randrange(1,5),8),F(rng.randrange(1,5),8)
            rect=(x,x+w,y,y+h)
            lo=U["box_lower"](p,rect)
            T=((x,y+h/5),(x+w/3,y+h),(x+F(3,4)*w,y+h/7))
            for D0 in (max(map(sum,p)),max(map(sum,p))+2):
                n=bern(p,T,D0)
                assert min(n.values())>=lo
                robust+=len(n)
    # Exact inherited-triangles counterexample: passing old diagonals do not
    # imply passing new diagonals when the rectangular split factors differ.
    q={(2,0):1,(1,1):-2,(0,2):1}
    for T in V["diagonal_triangles"]((0,1,0,1)):
        assert min(bern(q,T).values())>=0
    C0=((0,0),(F(1,4),0),(F(1,4),F(1,2)))
    assert min(bern(q,C0).values())==-F(1,16)
    assert U["box_lower"](q,(0,1,0,1))==-2
    lower=0
    for r,p,d in ((2,PURE,4),(2,SLOTH,4),(3,PERT,7)):
        for k in (5,7,9):
            delta=F(1,2**k)
            for Y in (F(1),2*delta,F(0)):
                a,b=F(0),2*delta
                T,idx=U["clip_boundary_window"](a,b,F(1,2),Y,delta,d,r)
                assert T[1][1]==delta and 0<=T[2][1]<=delta
                assert min(v[0] for v in T)>=0
                val=bern(p|{(0,0):delta**(2*r)},T,d)[idx]
                # Three relative slacks: need not be negative at this size for Sloth.
                q=bern(p,T,d)[idx]
                assert val==q+delta**(2*r)
                if p==PURE:
                    assert q==-2*T[2][0]*delta**r/(d*comb(d-1,r))
                if Y==0 and k>=7:
                    assert val<0
                lower+=1
    syn=0
    for r in (2,3,4):
        for cap in (0,1,2,5,9):
            current=(0,0,0)
            inner=[current]
            for _ in range(4):
                current=rng.choice(U["kids"](current,r,cap))
                inner.append(current)
            s=set(inner)
            leaves=tuple(v for c in inner for v in U["kids"](c,r,cap) if v not in s)
            raw=U["CappedCover"](r,cap,leaves,tuple(inner))
            bal=balance(raw)
            assert len(bal.internal)<=9*len(raw.internal)
            syn+=check_mesh(bal)
    cert=0
    for p,r,a,h in ((PURE,2,0,11),(PURE,2,1,14),(PURE,2,6,12),
                    (SLOTH,2,3,12),(PERT,3,2,10),(PERT,3,5,10)):
        e=F(1,2**h)
        raw=build(p,e,r,a)
        bal=balance(raw)
        assert len(bal.internal)<=9*len(raw.internal)
        cert+=check_mesh(bal,p,e)
    print("PASS #807/A330:",robust,"independent coefficients;",lower,"window probes;",
          syn,"halo-only triangles;",cert,"fully certified and angle-checked triangles;",
          "old diagonal fails control")
    for h in (16,24,32):
        rows=[]
        for a in (0,2,4,8,12):
            b=build(PURE,F(1,2**h),2,a)
            rows.append((a,len(b.leaves)))
        print("h",h,"(cap exponent, raw leaves)",rows)

if __name__=="__main__":
    run()
