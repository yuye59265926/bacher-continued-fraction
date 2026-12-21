"""Cold replay #937. Same directory A460/A459/A457/#933 check required.
No Internet, extra input, SAT solver, or matching API. Frozen proof tree
is verified without re-running its search.
"""
from pathlib import Path
from runpy import run_path
from itertools import product

def local(f):return run_path(str(Path(__file__).with_name(f)))
A=local("t-tool-2026-bf-central-tutte-cuts.py")
B=local("t-mathematics-2026-933-bf-pentagon-cross-seed-zh-check.py")
C=local("t-tool-2026-cubic-small-cycle-cuts.py")

G36=b'c?HI@eO????A??OCa_?CP????K???O?GC?????BC??C???B?G???A_?`??????A@G??G???G?G??@G????@E?A????C??_G??@?_?????h'
CAP=(0,8,24,33,32)
MIX='1201210201221210201122100201201020101021221012000'
LEAF='1122021201210012201100122001021202121201001212000'
MIX_PROOF={"cycle":0,"matching":(16,41,40,44,24,18,19,48),
 "children":({"barrier":(7,15,16,19,20,24,30)},{"barrier":(7,14,15,17,20)})}
LEAF_PROOF={"barrier":(7,14,15,17,20)}

def uncolourable(n,E):
    G=B["graph"](n,E); pre=[-1]*len(G)
    for j,e in enumerate(i for i,q in enumerate(G) if n in q):pre[e]=j
    return next(B["edge_colours"](G,n+5,pre),None) is None

def direct(D):
    T=A["T"]; out=[]
    for bits in product((0,1),repeat=len(D["cycles"])):
        right=list(D["plain_right"])
        for k,L in zip(bits,D["cycles"]):
            if k:
                for j in L:right[j]=2-right[j]
        r=T["outer_complete"](D["n"],D["pole"],D["seed"],tuple(right),D["phase"])
        out.append(r["labels"])
    return tuple(out)

def report(leaves):
    return tuple((F,H["size_counts"],len(H["noncap_incidences"]),len(H["noncap_distinct"]),
                  tuple(sorted(q for q in set(H["noncap_incidences"])
                               if H["noncap_incidences"].count(q)==2))) for F,H in leaves)

def j5():
    m=5
    G=[(4*j,4*j+a) for j in range(m) for a in (1,2,3)]
    G += [(4*j+a,4*(j+1)+a) for j in range(m-1) for a in (1,2,3)]
    return G+[(4*(m-1)+1,1),(4*(m-1)+2,3),(4*(m-1)+3,2)]

def high_graph():
    """Five explicit proper (3,3) superedges on the opposite Petersen rim."""
    g=j5();data=[]
    for u,v in [(2,14),(2,14),(0,15),(4,16),(4,16)]:
        assert {u,v} not in [set(q) for q in g]
        lab={x:i for i,x in enumerate(x for x in range(20) if x not in (u,v))}
        inside=[(lab[a],lab[b]) for a,b in g if a in lab and b in lab]
        ports=[]
        for k in (u,v):
            ports+=sorted(lab[b] for e in g for a,b in (e,e[::-1]) if a==k)
        assert len(set(ports))==6
        data.append((inside,ports))
    H=[]
    for i,(E,ports) in enumerate(data):H.extend((18*i+x,18*i+y) for x,y in E)
    joins=[((1,2,0),(1,2,0)),((1,2,0),(2,1,0)),((1,2,0),(1,2,0)),
           ((2,0,1),(1,0,2)),((0,2,1),(0,2,1))]
    for j,(ol,orr) in enumerate(joins):
        a=(j-1)%5; L=data[a][1];R=data[j][1]
        for k in range(3):
            x=18*a+L[3+orr[k]]; y=18*j+R[ol[k]]
            if not k:H.extend(((90+j,x),(90+j,y)))
            else:H.append((x,y))
    H.extend((90+i,95+i) for i in range(5))
    H.extend((95+i,95+(i+2)%5) for i in range(5))
    return H

def high_control():
    # The sender's known uncolourability is independently replayed on the
    # 20-vertex donor and Petersen core, not a CSP claim about all 100 verts.
    for n0,Q in [(20,j5()),(10,[(i,(i+1)%5) for i in range(5)]+
        [(i,i+5) for i in range(5)]+[(i+5,5+(i+2)%5) for i in range(5)])]:
        pre=[-1]*len(Q)
        for j,k in enumerate(j for j,e in enumerate(Q) if 0 in e):pre[k]=j
        assert next(B["edge_colours"](Q,n0,pre),None) is None
    G=high_graph()
    Js=list(C["cyclic_cubic_cuts"](100,G,lo=1,hi=5))
    assert len(Js)==6 and all(len(J)==5 and min(len(H),100-len(H))==5 for J,H in Js)
    n,E=B["pole"](G,(36,40,44,48,51),0)
    a='1210201221120002211002211210210221021002210012211201212012010210121201201210122010122000121200121000122011202120110010002010201212221200021112000'
    b='1210201221120002211002211210210221021002210012211201212012010210121201201210122010122002012101020101020212101220110010002010201212221200021112000'
    seed0=tuple(map(int,a))
    for z,c in enumerate((seed0,tuple(map(int,b)))):
        D=A["instance"](n,E,c,4); assert len(D["cycles"])==z
        W={"barrier":(36,42,44)}
        (fixed,info),=A["verify_tree"](D,W,cut_premise=True)
        assert info["size_counts"]==(5,0,0) and info["noncap_distinct"]==(48,60,119,132,140)
        assert len(info["noncap_incidences"])==5
        assert not any(direct(D))
    c=A["T"]["turn"](n,E,seed0,0)["seed"]
    R=A["solve"](A["instance"](n,E,c,0))
    B["verify_cover"](n,E,R["labels"])
    print("100 simple-five: six trivial cyclic cuts, same five singletons",
          [q[0][0] for q in info["odd"]],"and next-seed real BF",R["choices"])

def main():
    _,G=B["graph6"](G36);n,E=B["pole"](G,CAP,0)
    assert uncolourable(n,E)
    assert not list(C["cyclic_cubic_cuts"](36,G,lo=1,hi=4))
    assert any(C["cyclic_cubic_cuts"](36,G,lo=5,hi=5,nonpentagonal=True))
    for c,W,want in [(MIX,MIX_PROOF,((9,7),(7,6))),(LEAF,LEAF_PROOF,((6,6),))]:
        D=A["instance"](n,E,tuple(map(int,c)),4)
        K=A["verify_tree"](D,W)
        assert tuple((len(H["noncap_incidences"]),len(H["noncap_distinct"])) for F,H in K)==want
        assert not any(direct(D))
        assert "labels" not in A["solve"](D)
        print("cold physical tree",report(K))
    high_control()
if __name__=="__main__":main()
