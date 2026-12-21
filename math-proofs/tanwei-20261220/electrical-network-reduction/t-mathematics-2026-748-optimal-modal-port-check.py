"""Author replay #748 / A271, with the original A269 file alongside."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
import importlib.util
import sys

def load(name,file):
    if name in sys.modules:
        return sys.modules[name]
    spec=importlib.util.spec_from_file_location(name,Path(__file__).with_name(file))
    m=importlib.util.module_from_spec(spec)
    sys.modules[name]=m
    spec.loader.exec_module(m)
    return m

p=load("optimal_modal_port","t-tool-2026-optimal-modal-port.py")
a=load("short_spectral_certificate","t-tool-2026-short-spectral-certificate.py")


def external_restricted(E,m,B):
    n=len(B[0])
    outside=list(range(n,n+m))
    L=a._lap(n+m,a._edges(n+m,E))
    KB=[[sum(L[i][k]*w[k] for k in range(n)) for i in range(n)] for w in B]
    G=[[sum(x*y for x,y in zip(v,w)) for w in KB] for v in B]
    V=[[sum(v[i]*L[i][j] for i in range(n)) for j in outside] for v in B]
    R=a._solve(G,V)
    return [[L[u][v]-sum(V[k][i]*R[k][j] for k in range(len(B)))
             for j,v in enumerate(outside)] for i,u in enumerate(outside)]


def run():
    c=p.equal_three_path("1/4")
    assert (c.modal_factor,c.passive_factor,c.hard_two_group_factor,c.minimum_b_sq) == (
        F(7,3),F(35,13),F(35,11),F(1,27))
    E=[(0,1,F(1,4)),(1,2,F(1,4))]
    H=p.ModalPort(3,E,[1,1,1])
    assert H.modes_needed(F(7,3))==1 and H.modes_needed(F(23,10))==2
    good=H.restricted([[1,1,1],[1,0,-1]])
    assert not good.passive and good.reduced[0][2]==F(1,15)
    assert good.count_above(F(7,3))==0 and good.count_above(F(23,10))==1
    hard=H.restricted([[1,1,1],[1,1,-2]])
    assert hard.passive and hard.count_above(F(35,11))==0 and hard.count_above(3)==1
    u=F(1,5)
    passive=H.restricted([[1,1,1],[1+u,-2*u,-1+u]])
    assert passive.passive and passive.count_above(F(35,13))==1
    assert passive.count_above(F(11,4))==0
    mandated=H.restricted([[1,1,1],[1,-2,1]])
    assert mandated.count_above(5)==0 and mandated.count_above(F(49,10))==1

    H=p.ModalPort(3,[(0,1,1),(1,2,1)],[1,0,1])
    assert H.lift([[1,-1],[1,1]])==((1,0,-1),(1,1,1))
    assert H.modes_needed(2)==0 and H.modes_needed(F(19,10))==1
    assert H.restricted(H.lift([[1,-1],[1,1]])).count_above(1)==0

    rng=Random(748)
    for _ in range(75):
        aa=[F(rng.randint(1,9),rng.randint(1,7)) for i in range(2)]
        edges=[(0,1,aa[0]),(1,2,aa[1])]
        E=list(edges)
        m=rng.randint(2,4)
        for i in range(3):
            for j in range(m):
                E.append((i,3+j,F(rng.randint(1,7),rng.randint(1,5))))
        leaks=[sum(g for u,v,g in E if u==i and v>=3) for i in range(3)]
        model=p.ModalPort(3,edges,leaks)
        basis=[[1,1,1],[1,1,-2]]
        candidate=model.restricted(basis)
        assert candidate.passive
        G=a.response(3+m,E,range(3,3+m))
        R=external_restricted(E,m,basis)
        assert all(R[i][j]<=0 for i in range(m) for j in range(i+1,m))
        for t in (F(1),F(11,10),F(3,2),F(2),F(3),F(4)):
            assert a.inertia([[t*x-y for x,y in zip(q,r)] for q,r in zip(G,R)])[2] <= candidate.count_above(t)
            if model.modes_needed(t)>1:
                assert candidate.count_above(t)>0

if __name__=="__main__":
    run()
    print("#748 / A271: exact modal/passive/hard distinction, mandatory mode control,")
    print("hidden-port harmonic lifting and 75 exact exterior tests passed.")
