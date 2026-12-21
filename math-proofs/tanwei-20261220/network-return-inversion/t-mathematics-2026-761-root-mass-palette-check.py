"""Author replay #761. Adjacent t-tool-2026-root-mass-palette.py."""
from fractions import Fraction as F
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
from sys import modules

if "a284" in modules:
    T=modules["a284"]
else:
    s=spec_from_file_location("a284",Path(__file__).with_name("t-tool-2026-root-mass-palette.py"))
    T=module_from_spec(s)
    modules["a284"]=T
    s.loader.exec_module(T)


def flatten(t):
    M=[]
    E=[]
    def go(t):
        m,C=t
        i=len(M)
        M.append(m)
        for w,U in C:
            j=go(U)
            E.append((i,j,w))
        return i
    go(t)
    return E,M


def path_case():
    star=T.canonical((1,((1,(1,())),(2,(1,())),(3,(1,())))))
    E,M=flatten(star)
    g=T.return_jets(4,E,M,0,6)
    m,w=T.path_from_jets(4,g)
    assert m==(F(1),F(18,7),F(50,133),F(1,19))
    assert w==(F(6),F(30,49),F(30,361))
    assert sum(m)==4 and m[0]==1
    P=tuple((i,i+1,w[i]) for i in range(3))
    assert T.exact_equal(4,E,M,0,4,P,m,0)
    x=(m[-1],())
    for j in range(2,-1,-1):
        x=(m[j],((w[j],x),))
    G=T.forward(star)
    assert T.forward(x)==T.return_resolvent(4,g)==G
    # Hidden modes: equal-weight star collapses to a two-point physical path.
    a,b=T.path_from_jets(2,T.return_jets(4,((0,1,1),(0,2,1),(0,3,1)),[1]*4,0,2))
    assert (a,b)==((1,3),(3,))
    assert T.exact_equal(4,((0,1,1),(0,2,1),(0,3,1)),[1]*4,0,2,((0,1,3),),a,0)
    return m,w


def palette_case():
    t=T.canonical((1,((3,(2,())),(11,(5,())),(19,(7,())))))
    u=T.canonical((2,((5,(3,())),(7,(5,((F(13,2),(7,())),(11,(11,()))))))))
    for X,D in ((t,[1,2,5,7]),(u,[2,3,5,7,11])):
        E,M=flatten(X)
        n=len(M)
        G=T.forward(X)
        assert T.return_resolvent(n,T.return_jets(n,E,M,0,2*n-2))==G
        assert T.palette_rational(G,n,D)==(X,)
    # No absolute mass scale can be read if the palette contains both scalings.
    a=T.canonical((1,((1,(1,())),(2,(1,())),(3,(1,())))))
    b=T.canonical((2,((2,(2,())),(4,(2,())),(6,(2,())))))
    assert T.forward(a)==T.forward(b)
    assert set(T.palette_rational(T.forward(a),4,[1,2]))=={a,b}
    return T.order(t),T.order(u)


if __name__=="__main__":
    print("PASS exact non-path/path collision, fixed root/total mass and hidden mode control:",path_case(),flush=True)
    print("PASS heterogeneous palette recovery, scaled ambiguity and finite resolvent:",palette_case(),flush=True)
