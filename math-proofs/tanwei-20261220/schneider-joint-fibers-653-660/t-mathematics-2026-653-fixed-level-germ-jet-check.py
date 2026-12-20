"""Author replay #653/A176: independent identities, sharp orders, weak-in gaps."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from fixed_level_germ_jet import (identity_test,curve_sides,verify_rational_arc,
                                  general_arc_degree_bound)
from transverse_level_density import level_density


def merge(*ps):
    ans={}
    for p in ps:
        for a,c in p.items():
            ans[a]=ans.get(a,0)+c
    return {a:c for a,c in ans.items() if c}


def shift(p,a,c):
    return {tuple(x+y for x,y in zip(b,a)):c*v for b,v in p.items() if c*v}


def identities():
    rng=Random(653176)
    count=0
    for k in (1,2,3):
        n=k+1
        z=(0,)*k+(1,)
        basis=[tuple(int(i==j) for i in range(n)) for j in range(n)]
        for _ in range(14):
            B=tuple(rng.choice(basis) for j in range(2))
            q=tuple(sum(v) for v in zip(*B))
            F=merge({z:1},{rng.choice(basis[:-1]):rng.randrange(-3,4)},
                    {q:rng.choice((-2,-1,1,2))})
            G=merge(shift(F,rng.choice(basis),rng.randrange(1,4)),shift(F,z,-2))
            h=tuple(rng.randrange(2) for j in range(k))
            c=rng.choice((-3,-1,1,5))
            H=merge(G,{h+(0,):c})
            ans=identity_test([F],k,[G,H])
            assert ans["identically_zero"]==(True,False)
            assert ans["restrictions"]==({}, {h:Q(c)})
            count+=1
    return count


def sharp():
    ncase=0
    for m,D,e in product((1,2,3),(2,3,4),(1,2)):
        n=m+1
        F=[]
        for i in range(m):
            F.append({tuple(int(j==i+1) for j in range(n)):1,
                      tuple(D*int(j==i) for j in range(n)):-1})
        H={(0,)*m+(e,):1}
        answer=curve_sides(F,[H,{}])
        B=e*D**m
        assert answer["bounds"]==(B,0)
        assert answer["leading"]==((B,Q(1)),None)
        assert answer["open_sides"]==((1,-1) if B%2==0 else (1,))
        ncase+=1
    return ncase


def controls():
    F=[{(0,1):1,(0,2):1,(1,0):-1}]
    H=[{(0,1):1,(1,0):-1,(2,0):1},F[0]]
    C=curve_sides(F,H)
    assert C["leading"]==((3,Q(2)),None) and C["open_sides"]==(1,)
    assert verify_rational_arc(F,1,H,[[0,1]],2)["mode"]=="inconclusive_order"
    assert verify_rational_arc(F,1,H,[[0,1]],3)["mode"]=="witness"

    # Actual curved level s=x^2/2 with a parabolic access wedge.
    F=[{(0,0,1):1,(2,0,0):Q(-1,2)}]
    H=[{(0,1,0):1,(2,0,0):-1}, {(0,1,0):-1,(2,0,0):2}]
    x=verify_rational_arc(F,2,H,[[0,1],[0,0,Q(3,2)]],2)
    assert x["mode"]=="witness" and x["normal_jet"]==({(2,):Q(1,2)},)
    assert x["leading"]==(("positive",(2,Q(1,2))),)*2
    assert verify_rational_arc(F,2,H,[[0,1],[0,0]],2)["mode"]=="reject_this_arc"
    assert level_density([(1,0,Q(1,10)),(0,1,0)],[(Q(-1,10),0,1)],
                         [[(5,0,0),(0,5,0),(0,0,0)]]*2)["density"]==Q(25,3)

    # An entire equality arc need not give a relatively open patch.
    y={(0,1):1}
    yminus={(0,1):-1}
    assert verify_rational_arc([],2,[y,yminus],[[0,1],[0]],2)["mode"]=="inconclusive_order"

    # Exact signs for algebraic witness (t, sqrt(2)*t+t^2/4):
    # h1=(sqrt(2)/2)t^3+t^4/16; h2=(1-sqrt(2)/2)t^3-t^4/16.
    # Leading signs follow from these rational square comparisons.
    assert Q(1,2)**2*2<1 and Q(1,2)>0
    H1={(0,2):1,(2,0):-2}
    H2={(0,2):-1,(2,0):2,(3,0):1}
    for slope in (Q(1),Q(3,2)):
        assert verify_rational_arc([],2,[H1,H2],[[0,1],[0,slope]],3)["mode"]=="reject_this_arc"

    # Singular base chart and budget are explicitly rejected.
    try:
        curve_sides([{(0,2):1,(1,0):-1}], [{(0,1):1}])
    except ValueError as exc:
        assert "Jacobian" in str(exc)
    else:
        raise AssertionError("singular level accepted")
    try:
        identity_test([{(0,1):1,(3,0):-1}],1,[{(0,3):1}],max_order=8)
    except ValueError as exc:
        assert "budget" in str(exc)
    else:
        raise AssertionError("budget ignored")
    assert general_arc_degree_bound(2,2)==8503056000000
    return 12


if __name__=="__main__":
    print("PASS #653 A176:",identities(),"exact restriction identities;",
          sharp(),"sharp order examples;",controls(),"access/density/boundary controls")
