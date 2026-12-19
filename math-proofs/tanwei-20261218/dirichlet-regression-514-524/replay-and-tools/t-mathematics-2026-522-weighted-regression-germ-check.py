#!/usr/bin/env python3
"""Replay exact local regression models and named boundary examples."""
from fractions import Fraction as F
from contextlib import redirect_stdout
from os.path import dirname, join
import io, json, random, runpy, sys
from weighted_regression_germ import analyze
from residual_sign_cells import dot, solve, v
from pareto_residual_closure import analyze as closure


def recover(A,b,W):
    n=len(A[0]);A=[v(a) for a in A];b=v(b);W=v(W)
    G=[[sum(w*a[i]*a[j] for w,a in zip(W,A)) for j in range(n)] for i in range(n)]
    y=[sum(w*a[i]*z for w,a,z in zip(W,A,b)) for i in range(n)]
    return solve(G,y)


def check(D,O):
    if "generated_point" in O:
        W=O["global_weight_certificate"]["weights_by_power"]["2"]
        assert recover(D["A"],D["b"],W)==v(O["generated_point"])


def main():
    rng=random.Random(1852522)
    tested=0
    for n in range(2,7):
        for r in range(1,n+1):
            A=[];b=[]
            for i in range(r):
                a=[int(j==i) for j in range(n)]
                A.extend((a,a));b.extend((-1,1))
            for j in range(r,n):
                a=[0]*n;a[0]=a[j]=1
                c=a[:];c[j]=-1
                A.extend((a,c));b.extend((0,0))
            D={"A":A,"b":b,"point":[0]*n}
            base=analyze(D)
            assert base["rank_of_nonzeros"]==r and len(base["L_basis"])==n-r
            for _ in range(3):
                u=[F(rng.randrange(-3,4),40) for _ in range(r)]
                W=[F(rng.randrange(1,8)) for _ in range(2*(n-r))]
                E=analyze(dict(D,u=u,local_weights=W))
                x=v(E["generated_point"])
                expected=tuple(u)+tuple(u[0]*(v0-w)/(v0+w) for w,v0 in zip(W[::2],W[1::2]))
                assert x==expected
                check(D,E);tested+=1
    print("all ranks 1 through 6, exact conical sample lifts:",tested)

    for n in (2,3,4):
        for m in (n+1,n+2):
            A=[[t**j for j in range(n)] for t in range(m)]
            b=[t**n for t in range(m)]
            for _ in range(5):
                W=[rng.randrange(1,8) for _ in A]
                p=recover(A,b,W)
                D={"A":A,"b":b,"point":p}
                base=analyze(D)
                assert base["regular_ambient_interior"]
                step=F(base["u_radius"])/3
                u=[step]+[F(0)]*(n-1)
                O=analyze(dict(D,u=u))
                check(D,O)
                if m==n+1:
                    # Normalization and the rank-n balance fix a zero-dim fiber.
                    R=analyze(dict(D,u=[F(0)]*n))
                    w=v(R["global_weight_certificate"]["weights_by_power"]["2"])
                    assert tuple(z/sum(w) for z in w)==tuple(F(z,sum(W)) for z in W)
    print("30 generic-Vandermonde regular checks with zero-dimensional fiber controls")

    D={"A":[[1,0],[1,0],[1,1],[1,-1]],"b":[-1,1,0,0],"point":[0,0]}
    assert analyze(D)["rank_of_nonzeros"]==1
    for x in (F(-1,10),F(1,10),F(-1,5),F(1,5)):
        edge=closure(dict(D,point=(x,x)))
        assert edge["status"]=="closure_only"
        assert analyze(dict(D,point=(x,0)))["regular_ambient_interior"]
        assert closure(dict(D,point=(x,2*x)))["status"]=="dominated"
    assert closure(dict(D,point=(0,F(1,10))))["status"]=="dominated"
    for alpha in (F(-1,2),F(1,2)):
        for t in (F(1,10),F(1,100),F(1,1000)):
            p=(t,t*alpha)
            O=analyze(dict(D,point=p,u=[0,0]))
            w=v(O["global_weight_certificate"]["weights_by_power"]["2"])
            assert (w[3]-w[2])/(w[2]+w[3])==alpha
    print("double wedge closure, singular rank and discontinuous lift controls")

    R=analyze({"A":[[1,0],[0,1]],"b":[1,2],"point":[1,2],"u":[]})
    assert R["rank_of_nonzeros"]==0 and R["generated_point"]==["1","2"]
    for S in (dict(D,u=[100]),dict(D,u=["1/20"],local_weights=[0,1]),
              dict(D,C=[[1,0]],d=[1])):
        try:
            analyze(S)
        except ValueError:
            pass
        else:
            raise AssertionError("outside local/chart scope accepted")
    old=sys.argv[:];out=io.StringIO()
    try:
        sys.argv=["weighted_regression_germ.py","--example"]
        with redirect_stdout(out):
            runpy.run_path(join(dirname(__file__),"weighted_regression_germ.py"),run_name="__main__")
    finally:
        sys.argv=old
    D=json.loads(out.getvalue());O=analyze(D)
    check(D,O)
    assert O["generated_point"]==["1/10","1/20"]
    print("rank zero, 3 rejects and CLI passed")


if __name__=="__main__":
    main()
