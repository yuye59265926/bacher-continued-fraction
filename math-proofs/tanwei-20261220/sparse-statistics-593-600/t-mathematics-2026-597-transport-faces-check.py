"""Author replay #597/A120. Companion transport_faces.py."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random

from transport_faces import (candidate_grid,certify_map_family,compress_types,decompose,lift_certificate,line_flows,
                             matvec,sup,diff)


def set_weights(n,rng):
    raw=[rng.randrange(1,160) for _ in range(n)]
    return tuple(F(t,sum(raw)) for t in raw)


def witness(result,a,b):
    g=result["coupling"]
    assert tuple(sum(w for (i,j),w in g.items() if i==l) for l in range(len(a)))==tuple(a)
    assert tuple(sum(w for (i,j),w in g.items() if j==l) for l in range(len(b)))==tuple(b)
    assert result["cost"]<=result["bound"]
    assert sum(m for m,*_ in result["pieces"])==1


def face_extremes():
    diag={(0,0):F(1,2),(1,1):F(1,2)}
    swap={(0,1):F(1,2),(1,0):F(1,2)}
    plan=decompose((diag,swap,diag),2,2)
    assert len(plan)==1 and len(plan[0][1])==6 and all(e[-1]==F(1,2) for e in plan[0][1])
    g={(0,0):F(1,3),(1,1):F(1,3),(2,2):F(1,3)}
    h={(0,1):F(1,3),(1,2):F(1,3),(2,0):F(1,3)}
    p=decompose((g,h,h),3,3)
    assert len(p)==1 and all(e[-1]==F(1,3) for e in p[0][1])
    rng=Random(131)
    trials=0
    for q in range(2,5):
        for _ in range(20):
            perms= [tuple(rng.sample(range(q),q)) for _ in range(6)]
            weights=set_weights(len(perms),rng)
            all_plans=[]
            for h in range(3):
                order=tuple(rng.sample(range(len(perms)),len(perms)))
                g=defaultdict(F)
                for i,u in enumerate(order):
                    for j,dest in enumerate(perms[u]):
                        g[j,dest]+=weights[i]/q
                all_plans.append(dict(g))
            got=decompose(all_plans,q,q)
            reconstructed=[defaultdict(F) for i in range(3)]
            for alpha,vertex in got:
                for h,i,j,w in vertex:
                    reconstructed[h][i,j]+=alpha*w
            assert [dict(t) for t in reconstructed]==all_plans
            trials+=1
    return trials


def forwards():
    rng=Random(597)
    checks,trials=0,0
    for r in range(34):
        d=2+r%2
        n=2+(r%3==0)
        m=(d-1)*n+1
        maps=tuple((tuple(j**s for s in range(d)),) for j in range(m))
        x=[tuple(F(rng.randrange(-100,101),rng.randrange(1,33)) for _ in range(d))
           for _ in range(n)]
        y=[tuple(F(rng.randrange(-100,101),rng.randrange(1,33)) for _ in range(d))
           for _ in range(n)]
        a,b=set_weights(n,rng),set_weights(n,rng)
        cx=line_flows(x,a,y,b,maps)
        for p in (1,2,None):
            results=lift_certificate(x,a,y,b,maps,cx,p)
            witness(results,a,b)
            assert results["projected_cost"]>=0
            for mass,ee,xx,yy,_,_ in results["pieces"]:
                assert all(not any(matvec(maps[h],diff(xx[i],yy[j]))) for h,i,j,w in ee)
                checks+=1
            trials+=1
    return trials,checks


def compress():
    rng=Random(603)
    maps=(((1,0),),((0,1),),((1,1),))
    checks,types=0,0
    for case in range(15):
        y=((0,0),(7,3))
        b=(F(7,17),F(10,17))
        wide=tuple(dict.fromkeys(tuple(rng.randrange(-15,16) for _ in range(2))
                                 for _ in range(15)))
        original=dict(zip(wide,set_weights(len(wide),rng)))
        for p in (1,2,None):
            c=compress_types(original,y,maps,p)
            assert c["cost"]<=(c["right_norm"] if p is None else c["right_norm"]**p)*c["nearest_cost"]
            assert len(c["types"])<=len(y)**len(maps)
            grid=candidate_grid([[matvec(h,v) for v in y] for h in maps],maps)
            assert set(c["law"])<=set(grid) and len(grid)<=len(y)**len(maps)
            q=lift_certificate(tuple(c["law"]),tuple(c["law"].values()),y,b,maps,p=p)
            witness(q,tuple(c["law"].values()),b)
            checks+=1
            types+=len(c["types"])
    return checks,types


def exact_family_test():
    bad=(((1,0),),((0,1),))
    good=bad+(((1,1),),)
    x=certify_map_family(2,2,bad)
    assert not x["identified"] and x["left"]!=x["right"]
    for A in bad:
        a,b=defaultdict(F),defaultdict(F)
        for law,out in ((x["left"],a),(x["right"],b)):
            for v,w in law.items():
                out[matvec(A,v)]+=w
        assert a==b
    y=certify_map_family(2,2,good)
    assert y["identified"] and y["vertices_examined"]>0
    assert (y["vertices_examined"],y["min_positive_edge"],y["max_right_norm"])==(10,F(1,2),4)
    assert certify_map_family(3,1,bad)["identified"]
    return y["vertices_examined"]


def negatives_and_small():
    x=((0,0),(1,1))
    y=((0,1),(1,0))
    a=b=(F(1,2),F(1,2))
    maps=(((1,0),),((0,1),))
    assert all(not any(matvec(maps[h],diff(x[i],y[j])))
               for h,g in enumerate(line_flows(x,a,y,b,maps)) for i,j in g)
    try:
        lift_certificate(x,a,y,b,maps)
        raise AssertionError("unidentified diagonal passed")
    except ValueError as exc:
        assert "collapsed measures differ" in str(exc)
    maps=maps+(((1,1),),)
    for j in range(1,30):
        ep=F(1,2**j)
        u=((ep,ep*ep),(ep+ep*ep,ep-ep*ep))
        aa=(1-ep,ep)
        vv=lift_certificate(u,aa,x,a,maps,p=1)
        witness(vv,aa,a)
    # Vector observations are allowed when a labelled plan is supplied.
    v=(((1,0),(0,1)),)
    r=lift_certificate(x,a,y,b,v,({(0,0):F(1,2),(1,1):F(1,2)},),p=2)
    witness(r,a,b)
    assert r["cost"]==1
    return 30


if __name__=="__main__":
    a=face_extremes()
    b=forwards()
    c=compress()
    d=negatives_and_small()
    e=exact_family_test()
    print("A120 PASS: linked-face reconstructions=%d; transport certificates=%d,"
          " collapsed vertices=%d; type-compression certificates=%d,"
          " observed types=%d; tiny-mass/vector controls=%d; identifying-family vertices=%d" % ((a,)+b+c+(d,e)))
