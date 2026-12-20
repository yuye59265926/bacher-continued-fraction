"""#648: fixed isolated levels, unisolvent grids and curved atom density."""
from fractions import Fraction as Q
from random import Random
from math import factorial
from fixed_level_search import fixed_level_search,multi_indices,pvalue
from transverse_level_density import det,level_density


def pmul(p,q):
    o={}
    for a,v in p.items():
        for b,w in q.items():
            c=tuple(x+y for x,y in zip(a,b))
            o[c]=o.get(c,0)+v*w
    return {e:c for e,c in o.items() if c}


def grid_checks():
    rng=Random(648)
    count=0
    nzero=0
    for k in range(1,5):
        exps=list(multi_indices(k,1))
        for i in range(20):
            vec=[[{e:rng.randrange(-2,3) for e in exps} for _ in range(k)]
                 for _ in range(k)]
            if k>=2 and i%4==0:
                vec[-1]=vec[0]
            elif k==1 and i%4==0:
                vec[-1]=[{}]
            blocks=[[[pmul(a,b) for b in r] for a in r] for r in vec]
            start=(Q(0),)*k
            h=Q(1,32)
            ans=fixed_level_search(blocks,start,h)
            D=ans["degree_bound"]
            path=[tuple(h*j for j in a) for a in multi_indices(k,D)]
            witness=None
            for z in path:
                U=[[pvalue(p,z) for p in row] for row in vec]
                square=det(U)**2/factorial(k)
                if square:
                    witness=(z,square)
                    break
            if witness is None:
                assert ans["status"]=="identically_zero" and ans["checked"]==len(path)
                nzero+=1
            else:
                assert ans["status"]=="positive"
                assert (ans["point"],ans["mixed_det"])==witness
            count+=1
    assert count==80 and nzero>=20
    print(f"{count} exact polynomial rank-one chart comparisons; {nzero} zero certificates")


def isolated_atom():
    out=fixed_level_search([[ [{(2,):3}] ]],(0,),Q(1,16))
    assert out["point"]==(Q(1,16),) and out["mixed_det"]==Q(3,256)
    for z in map(Q,[-2,-1,0,1,2]):
        Qs=[(-z,-2*z,1)]
        Ns=[(1,0,z),(0,1,2*z)]
        H=[[[0,0,0],[0,0,0],[0,0,3*z*z]]]
        ans=level_density(Qs,Ns,H)
        assert ans["density"]==z*z/2
        assert 2*ans["density"]==z*z
    try:
        fixed_level_search([[ [{(2,):-1}] ]],(0,),Q(1,16))
    except ValueError:
        pass
    else:
        raise AssertionError("negative sampled block accepted")
    print("5 fixed isolated-level densities, 1 signed PSD rejection")


if __name__=="__main__":
    grid_checks()
    isolated_atom()

