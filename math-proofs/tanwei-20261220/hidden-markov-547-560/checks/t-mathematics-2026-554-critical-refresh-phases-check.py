"""Author replay #554; requires critical_refresh_phases.py, planar_word_cone.py."""
from fractions import Fraction as Q
from critical_refresh_phases import audit,demo,boundary,cycle_gain
from planar_word_cone import shortest_negative,refresh_blocks,weight


def obs(D,t,w):
    return weight(*refresh_blocks(D["P"],D["pi"],D["labels"],t),w)


def compile_check(D):
    P,pi,E=D["P"],D["pi"],D["labels"]
    n=len(pi)
    assert all(sum(r)==1 for r in P)
    assert all(pi[x]*P[x][y]==pi[y]*P[y][x] for x in range(n) for y in range(n))
    assert min(P[x][y]/pi[y] for x in range(n) for y in range(n))==D["floor"]


def strict_pair():
    D=demo()
    compile_check(D)
    assert D["floor"]==Q(16,25)
    assert cycle_gain(D,[(0,0),(1,0),(2,0),(0,0)])==Q(117,7)
    assert cycle_gain(D,[(0,1),(2,1),(1,1),(0,1)])==Q(7,117)
    assert all(sum(row[y]-D["floor"]*D["pi"][y] for y,b in enumerate(D["labels"]) if b==a)>0
               for a in range(3) for row in D["P"])
    for d in (Q(1,100),Q(1,1000),Q(1,10000),Q(1,100000),Q(1,1000000),Q(1,10**10)):
        t=D["floor"]+d
        W=next((w for k in range(1,100)
                 if obs(D,t,(w:=(0,)+(1,2,0)*k+(0,)+(2,1,0)*k))<0),None)
        assert W is not None
        T,L,V=refresh_blocks(D["P"],D["pi"],D["labels"],t)
        X=shortest_negative(T,L,V,len(W))
        assert X["weight"]<0 and X["length"]<=len(W)
        print("delta, exact shortest, two-loop certificate:",d,X["length"],len(W))


def control_cases():
    D=boundary()
    compile_check(D)
    assert D["floor"]==Q(1,4)
    assert any(e["start"] is None and e["end"]==(0,1) for e in D["arcs"])
    assert any(e["start"]==(0,0) and e["end"] is None for e in D["arcs"])
    assert obs(D,D["floor"],(1,0,0,1))==0
    assert obs(D,D["floor"]+Q(1,1000),(1,0,0,1))<0
    # Flat-flat active block for a first-order non-iid law.
    D=audit([[(Q(1,2),(Q(3,4),Q(1,4)))],[(Q(1,2),(Q(1,4),Q(3,4)))]],[(0,1,1)])
    assert D["flat_blocks"]==((0,1),) and D["floor"]==Q(1,2)
    assert obs(D,Q(501,1000),(0,1))<0
    # Neutral active cycles: the symmetric four-state binary model of #552.
    r=(Q(1,10),Q(4,5),Q(1,5),Q(9,10))
    W=(Q(3,7),Q(1,14),Q(1,14),Q(3,7))
    A=[[(W[x],(1-r[x],r[x])) for x in (0,1)],[(W[x],(1-r[x],r[x])) for x in (2,3)]]
    # For 00 derivative magnitude 3; 01 source magnitude 1.
    # For 11 derivative magnitude 3; 10 source magnitude 1.
    D=audit(A,[(0,0,1),(0,1,6),(1,1,1)])
    assert D["floor"]==Q(1,10)
    assert cycle_gain(D,[(0,1),(0,0),(1,0),(1,1),(0,1)])==1
    assert obs(D,Q(11,100),(0,0,1,1,0,0,1,1,0))<0
    try:
        audit(A,[(0,0,1),(0,1,1),(1,1,1)])
    except ValueError as err:
        assert str(err)=="no nontrivial balanced multiplier certificate"
    else:
        raise AssertionError("wrong multipliers accepted")
    print("PASS boundary, neutral, flat, and invalid-balance controls")


if __name__=="__main__":
    strict_pair()
    control_cases()
