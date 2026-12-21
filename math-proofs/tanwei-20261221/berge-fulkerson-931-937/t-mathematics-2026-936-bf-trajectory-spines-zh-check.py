"""Author cold replay #936; same directory A459, A458, A457 and #933 check.
No separate data or network. #933 is imported for graph6, CSP and cover checks.
"""
from itertools import product
from pathlib import Path
from runpy import run_path

def from_here(f):return run_path(str(Path(__file__).with_name(f)))
S=from_here("t-tool-2026-bf-trajectory-spines.py")
R=from_here("t-tool-2026-bf-splice-relay.py")
B=from_here("t-mathematics-2026-933-bf-pentagon-cross-seed-zh-check.py")
C=from_here("t-tool-2026-cubic-small-cycle-cuts.py")

G34=b'aCHG????KO?A??O?_?QC?GO??A?_??@?G????O?gD????@`?C?G???oo?C???G?@D?????K??H??@??E???C?@??O??K??G'
CAP34=(18,21,20,24,25)
C34=tuple(map(int,'2120102212101210212002112100110200210202112000'))

G36=b'c?_W?c??K?C?P??B?C?A@_???AI?????D?????PH????A?CG?C??G?O??D?????F???O?AG??GO??O??_??CO???G?_?_?G?G??A???@_@'
CAP36=(3,7,6,33,32)
L36=tuple(map(int,'2001012211200221001212121200101220110122020112000'))
R36=tuple(map(int,'1220201100122112220101012102002112002011212001200'))

def rotate(n,E,i):
    return [tuple(v if v<n else n+(v-n-i)%5 for v in e) for e in E]

def structural(raw,cap):
    t,G=B["graph6"](raw);n,E=B["pole"](G,cap,0)
    F=B["graph"](n,E);pre=[-1]*len(F)
    for j,k in enumerate(k for k,e in enumerate(F) if n in e):pre[k]=j
    assert next(B["edge_colours"](F,n+5,pre),None) is None
    assert not list(C["cyclic_cubic_cuts"](t,G,lo=1,hi=4))
    assert any(C["cyclic_cubic_cuts"](t,G,lo=5,hi=5,nonpentagonal=True))
    return n,E

def run(n,E,c,i,k):
    ans=[c]
    for j in range(k-1):ans.append(S["turn"](n,E,ans[-1],i+j)["seed"])
    return ans

def independent_brute_ends(n,E,L,R,p):
    # Completely independent ordinary colour enumeration.
    def fibre(j):
        T=rotate(n,E,j)
        order=sorted(range(len(T)),key=lambda e:max(T[e]) if max(T[e])>=n else -1)
        for d in B["exact"]([T[e] for e in order],n):
            c=[None]*len(T)
            for e,x in zip(order,d):c[e]=x
            yield tuple(c)
    A=[a for a in fibre(p) if S["mask"](a,2)==S["mask"](L,1)]
    D=[d for d in fibre(p+3) if S["mask"](d,1)==S["mask"](R,2)]
    assert A and D
    x=S["mask"](R,1)
    v={(S["mask"](a,1)&x&S["mask"](d,2)).bit_count() for a in A for d in D}
    return len(A),len(D),v

def heawood_graft(n,E,c,k):
    u,v=E[k];assert c[k]==0
    X=[tuple(x if x<n else x+14 for x in q) for j,q in enumerate(E) if j!=k]
    col=[x for j,x in enumerate(c) if j!=k]
    H=[(n+a,n+7+(a+d)%7,h) for a in range(7) for h,d in enumerate((0,1,3)) if (a,d)!=(0,0)]
    H.extend(((u,n,0),(v,n+7,0)))
    return n+14,X[:-5]+[(a,b) for a,b,h in H]+X[-5:],tuple(col[:-5]+[h for a,b,h in H]+col[-5:])

def solve_cnf(k,clauses,frozen):
    def dfs(rows,seen):
        while True:
            q=next((row[0] for row in rows if len(row)==1),None)
            if q is None:break
            seen=seen|{q}
            rows=tuple(tuple(l for l in row if l!=-q) for row in rows if q not in row)
            if () in rows:return None
        if not rows:return tuple(int(j in seen) for j in range(1,k+1))
        q=rows[0][0]
        for x in (q,-q):
            out=dfs(((x,),)+rows,seen)
            if out is not None:return out
        return None
    return dfs(tuple((j+1 if x else -j-1,) for j,x in enumerate(frozen))+clauses,set())

def cnf_control(n,E,left,p):
    A=S["central_cnf"](n,E,left,p); total=0; status=set()
    for choice in product((0,1),repeat=len(A["cycles"])):
        d=list(A["plain_right"])
        for J,x in zip(A["cycles"],choice):
            if x:
                for j in J:d[j]=2-d[j]
        r=S["outer_complete"](n,E,left,tuple(d),p)
        x=solve_cnf(A["variables"],A["clauses"],choice)
        assert (x is not None)==(r["labels"] is not None)
        if x is not None:
            z=S["realize_central"](n,E,left,x,p);B["verify_cover"](n,E,z["labels"])
        status.add(x is not None);total+=1
    return total,status

def main():
    n,E=structural(G34,CAP34)
    C0=run(n,E,C34,0,20)
    d0=R["exact_relay"](n,E,C0[0]);d1=R["exact_relay"](n,rotate(n,E,1),C0[1])
    assert d0["cycles"] is None and d1["cycles"]==()
    B["verify_cover"](n,E,d1["labels"])
    ccount=0; statuses=set()
    for i in range(16):
        k,st=cnf_control(n,E,C0[i+1],i);ccount+=k;statuses|=st
        D=S["rolling"](n,E,C0[i:i+5],i)
        F=S["fixed_four"](n,E,D["majors"][:4],i)
        assert F["defect"].bit_count()==D["defects"][0].bit_count()
        for m in D["labels"]:
            if m is not None:B["verify_cover"](n,E,m)
    D=S["rolling"](n,E,C0[:5])
    assert tuple(x.bit_count() for x in D["defects"])==(3,10)
    assert (D["majors"][0]&D["majors"][1]&D["majors"][2]&D["majors"][3])>>5&1
    n0,E0,c0=heawood_graft(n,E,C34,5)
    cg=run(n0,E0,c0,0,5); P=S["rolling"](n0,E0,cg)
    F=S["fixed_four"](n0,E0,P["majors"][:4])
    k,=F["cycles"];assert k.bit_count()==14
    x=F["singletons"];y=tuple(r^k for r in x)
    assert y!=x and (y[0]&y[2]&y[4]).bit_count()==(x[0]&x[2]&x[4]).bit_count()==10
    assert P["defects"][0].bit_count()==10
    print("34 locked -> zero-cycle; adjacent star defects 3,10; graft 14-cycle adds 7")

    n,E=structural(G36,CAP36);p=4
    assert R36==S["turn"](n,E,L36,0)["seed"]
    values=[]
    for a,b in product((False,True),repeat=2):
        t=S["outer_complete"](n,E,L36,R36,p,saturate_left=a,saturate_right=b)
        values.append(t["defect"].bit_count())
    assert values==[9,1,6,0]
    assert t["uncovered"]==frozenset()
    assert (len(t["left"]["loops"]),len(t["right"]["loops"])) == (1,1)
    B["verify_cover"](n,E,t["labels"])
    s=independent_brute_ends(n,E,L36,R36,p)
    assert s==(2,2,{0,1,6,9}),s
    k,st=cnf_control(n,E,L36,p);ccount+=k;statuses|=st
    assert statuses=={False,True}
    print("36 #120739 plain middle, both outer saturations necessary",values,s)
    print("central CNF direct agreement on",ccount,"closures")

    # Binary edge-local identity without graphs, over every allowed word.
    total=0
    for W in product((0,1),repeat=6):
        if any(a and b for a,b in zip(W,W[1:])):continue
        m=tuple(1-a-b for a,b in zip(W,W[1:]))
        assert (W[0]&W[2]&W[4])+(W[1]&W[3]&W[5])==int(not any(m))
        assert (W[0]^W[5])==(1^m[0]^m[1]^m[2]^m[3]^m[4])
        total+=1
    print("edge-local binary words",total,"and 16 recorded genuine shifts")
if __name__=="__main__":main()
