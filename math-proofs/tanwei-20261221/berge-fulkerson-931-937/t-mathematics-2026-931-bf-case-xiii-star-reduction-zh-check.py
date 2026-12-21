"""Author cold replay for #931; same-directory A454 only."""
from itertools import combinations,permutations
from pathlib import Path
import runpy

NAME="t-tool-2026-bf-fivecut-star-certificate.py"

def main():
    A=runpy.run_path(str(Path(__file__).with_name(NAME)))
    t=A['type_ii'];e=A['edge'];b=A['star_switches']
    star=A['STAR'];cert=A['sufficient_gluing'];disp=A['omitted']
    # MMT published Appendix, XIII: only known-present profiles needed.
    U=frozenset(t(e(p),e(q)) for p,q in
                [((1,3),(4,5)),((1,4),(3,5)),((1,5),(3,4))])
    assert U==b(2) and len(U)==3
    assert cert({star},U)==('star',0,2,tuple(sorted(U)))
    assert cert(U,{star})==('star',1,2,tuple(sorted(U)))
    assert all(cert({star},U-{x}) is None for x in U)
    V=set(A['TYPES']);assert len(V)==56
    for s in range(1,6):
        T=set()
        for q in combinations(set(range(1,6))-{s},2):
            a=e(q);d=a
            # Directly exchange the two bit masks of the selected colors
            # on the endpoints of a hypothetical Kempe path.
            S=list(star);S.remove(31);S.remove(1<<(s-1))
            S.extend((31^d,(1<<(s-1))^d));T.add(tuple(sorted(S)))
        assert T==b(s) and T<=V
    def relabel(P,q):
        return tuple(sorted(sum(1<<q[i] for i in range(5) if B>>i&1) for B in P))
    for q in permutations(range(5)):
        assert {relabel(P,q) for P in b(2)}==b(q[1]+1)
    M=A['real_pole_menu']
    cyc=M(5,[(0,1),(1,2),(2,3),(3,4),(4,0)],(0,1,2,3,4))
    assert len(cyc)==16 and star in cyc
    Q=list(e((i+1,(i+1)%5+1)) for i in range(5))
    assert {star}|{t(a,b) for a in Q for b in Q}==cyc
    assert all(cyc&b(s) for s in range(1,6))
    # If some other menu is already disjoint from a true pentagon
    # menu, this star squeeze cannot beat its own premise.
    assert cert(cyc,V-set(cyc)) is None
    path=M(3,[(0,1),(1,2)],(0,0,1,2,2))
    assert len(path)==10 and star not in path
    print("XIII forced common type, three printed possibilities:", sorted(map(disp,U)))
    print("author cold: 56 profiles, all 120 port relabelings, exact 16/10 pentagon/path menus and blind spot controls")

if __name__=='__main__':main()
