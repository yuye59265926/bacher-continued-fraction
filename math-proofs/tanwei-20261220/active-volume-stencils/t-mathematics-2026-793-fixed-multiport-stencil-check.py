"""Cold author replay #793/A316. Uses A313 only for independent actual volumes."""
from pathlib import Path
from random import Random
import runpy

if "tensor_plan" not in globals():
    globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-fixed-multiport-stencil.py"))).items() if not k.startswith("__")})
if "a313" not in globals():
    a313=runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-active-volume-polarization.py")))


def val(p,x):
    return sum(v*monomial(x,a) for a,v in p.items())


def independent_multi_rank(d,r,e,mu,op):
    """Sparse polynomial derivative calculation, not the leading-term formula."""
    n=r+1
    D=d-1
    deg=(2,)+tuple(2*d**j for j in range(1,n))
    E=(e,)+(mu,)*r
    Fct=[]
    for direction in ("radial",)*(D if op=="radial" else 0)+(
            ("T",)*(D-1)+("R",) if op=="minkowski" else ()):
        # Terms indexed by (multi-degree in t,lambda, degree in z).
        P={((0,)*n,0):1-e/d,((1,)+(0,)*r,0):F(1)}
        for j in range(n):
            k=deg[j];b=E[j]
            exp=tuple(int(j==i and j!=0) for i in range(n))
            if direction=="radial":
                P[exp,k]=b
            elif direction=="T":
                P[exp,k]=(1-k)*b
            else:
                P[exp,k]=(1-k*k)*b
                idx=exp,k-2
                P[idx]=P.get(idx,0)+k*(k-1)*b
        Fct.append(P)
    Q={((0,)*n,0):F(d)}
    for P in Fct:
        M={}
        for (a,j),v in Q.items():
            for (b,k),w in P.items():
                idx=tuple(s+t for s,t in zip(a,b)),j+k
                M[idx]=M.get(idx,0)+v*w
        Q={idx:v for idx,v in M.items() if v}
    leads={}
    for (a,j),v in Q.items():
        if a not in leads or j>leads[a][0]:
            leads[a]=j,v
    return leads


def run():
    moments=0
    for a in ((1,), (4,), (1,1), (3,2), (0,2,1), (1,1,1),
              (2,1,2), (1,2,1,1), (0,0,1,1,1), (2,1,0,2,1)):
        n=len(a); D=sum(a)
        B=tuple((1,2) if i==0 else (-1,1) for i in range(n))
        P=tensor_plan(a,B)
        assert len(P)==minimal_size(a)
        assert sum(abs(w) for x,w in tensor_plan(a,B,ideal=True))==gain(a,B)
        assert check_minimal_geometry(a,[x for x,w in P]) is not None
        for b in powers(n,D):
            assert sum(w*monomial(x,b) for x,w in P)==int(a==b)
            moments+=1
    W=Random(793)
    witnesses=0
    for a in ((2,1),(1,1,1),(1,2,1),(0,1,1,1),(2,1,0,1)):
        D=sum(a);n=len(a);M=minimal_size(a)
        known=((D,)+(0,)*(n-1),)
        for s in (0,3,M-1):
            for j in range(7):
                P=[(1+F(W.randrange(9),8),)+tuple(F(W.randrange(-6,7),6)
                                                for _ in a[1:]) for _ in range(s)]
                H=finite_witness(a,P,known)
                assert H[a]==1 and known[0] not in H and all(val(H,x)==0 for x in P)
                witnesses+=1
    # Known lower-order coefficients are not covered by the homogeneous prior.
    assert finite_witness((1,),[(1,)],known=((0,),)) is None
    # The optimal set need not be Cartesian; perturbing only one row can
    # erase exactness even though its cardinality stays minimal.
    P=[(F(5,4),F(-1,2)),(F(5,4),F(1,2)),(F(7,4),F(-2,3)),(F(7,4),F(2,3))]
    G=check_minimal_geometry((1,1),P)
    assert G and all(val(p,x)==0 for p in G for x in P)
    assert finite_witness((1,1),P) is None
    P[-1]=(F(13,8),F(4,5))
    assert check_minimal_geometry((1,1),P) is None and finite_witness((1,1),P)
    # True physical volumes with two independently scaled masks.
    add,scale,vol=(a313[k] for k in ("plus","scale","zonal_volume"))
    tr=0
    for d in (3,4,5):
        f=(F(-1,1600*d),0,F(1,1600))
        g=(F(1,1800),0,F(1,1800))
        j=(0,F(1,1900),F(-1,1900))
        a=(d-3,1,1)
        plan=tensor_plan(a,((1,2),(-1,1),(-1,1)))
        # Compare signed extraction with full rational product interpolation.
        T=(tuple(1+F(i,d-1) for i in range(d)),)+(
           tuple(-1+F(2*i,d-1) for i in range(d)),)*2
        weights=[a313["lagrange"](L,k) for L,k in zip(T,a)]
        ref=tuple((tuple(x for x,w in A),prod(w for x,w in A))
                  for A in product(*(tuple(zip(L,W)) for L,W in zip(T,weights))))
        for op in ("radial","minkowski"):
            def sample(t,l,r):
                mask=add(add((t,),scale(g,l)),scale(j,r))
                h=add(add((1,),f),mask)
                return vol(h,d,op)-vol(mask,d,op)
            A=sum(w*sample(*x) for x,w in plan)
            B=sum(w*sample(*x) for x,w in ref)
            assert A==B
            tr+=1
    ranks=0
    for d in range(2,8):
        for r in (1,2,3):
            eps=F(1,10**6); mu=F(1,10**7)
            T=zonal_multi_leads(d,r,eps,mu)
            assert len({x[0] for x in T.values()})==len(T)
            for op,k in (("radial",1),("minkowski",2)):
                Q=independent_multi_rank(d,r,eps,mu,op)
                for b,v in T.items():
                    assert Q[b]==(v[0],v[k])
                    ranks+=1
    print(f"PASS #793/A316: {moments} exact grid moments, {witnesses} "
          f"bounded-node nulls with known mean, {tr} true two-mask volumes, "
          f"{ranks} physical leading-rank pivots, minimal skew set and "
          "lower-degree anchor failure.")

if __name__=="__main__":
    run()
