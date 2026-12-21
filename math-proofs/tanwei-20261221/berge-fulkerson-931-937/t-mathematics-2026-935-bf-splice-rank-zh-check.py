"""Author replay of #935; same-directory A458, A457, #933 check.
A456 is needed only if running the earlier #933 check as main, not here.
No network or third-party package. All graph6 pieces needed are embedded.
"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

A=run_path(str(Path(__file__).with_name("t-tool-2026-bf-splice-relay.py")))
B=run_path(str(Path(__file__).with_name("t-mathematics-2026-933-bf-pentagon-cross-seed-zh-check.py")))
C=run_path(str(Path(__file__).with_name("t-tool-2026-cubic-small-cycle-cuts.py")))

# Base 18 order control from #932, used only as an explicit 5-pole.
E18=[(0,1),(0,2),(3,4),(1,3),(2,4),(8,10),(9,11),(5,6),(10,12),(5,10),
     (6,7),(8,11),(6,11),(9,12),(7,12),(3,8),(2,5),(0,13),(1,14),(7,15),(4,16),(9,17)]
DONOR=b'aC?G@cA?G??@?G?@o?A?@?C???WC?G?gC?G?@??G???`@??_??G???Bc?@??G??@O??A??A??HO????_???d?@?????G?@G'
C50=(0,2,2,1,1,2,2,0,1,1,0,1,2,0,0,0,0,1,2,1,2,0,0,1,1,0,2,2,0,0,1,0,1,2,1,
     1,0,2,1,0,2,1,2,0,2,1,2,0,2,0,2,1,1,2,1,0,0,2,2,0,1,1,1,2,2,1,2,0,0,0)
ROWS=[
(2067,
 b'a?HA@cO?C?CAa???O?A?A?G??CG?a???S?o??A@Gg???@?@B????_?@_?G????A@????G??_?G?C??O?@??_??O?C?????w',
 (1,5,24,25,6),'1210102200011012202002122111202112102002112000',1,1),
(14210,
 b'aCHG????KO?A??O?_?QC?GO??A?_??@?G????O?gD????@`?C?G???oo?C???G?@D?????K??H??@??E???C?@??O??K??G',
 (18,21,20,24,25),'2120102212101210212002112100110200210202112000',1,None),
(66848,
 b'c??O?e?OC?CBa???c??C?P??`?GG????`???A??G??_???QA?G???OG_?G?????X??G????@?g`????C???C??B?????AAG@_????@???H',
 (3,7,6,31,30),'1100212011022101220021122100201002112120202112000',4,None),
]
def make50():
    _,G=B["graph6"](DONOR)
    vv=sorted(set(range(34))-{0,3})
    lab={v:13+i for i,v in enumerate(vv)}
    inner=[(lab[u],lab[v]) for u,v in G if u in lab and v in lab]
    def ends(x):
        return [lab[v] for e in G for u,v in (e,e[::-1]) if u==x and v in lab]
    X=[tuple(x if x<13 else x+32 for x in e) for i,e in enumerate(E18) if i not in (10,6)]
    return 45,X[:-5]+inner+list(zip(E18[10]+E18[6],ends(0)+ends(3)))+X[-5:]

def is_uncolourable(n,E):
    F=B["graph"](n,E); pre=[-1]*len(F)
    for j,i in enumerate(i for i,q in enumerate(F) if n in q):pre[i]=j
    return next(B["edge_colours"](F,n+5,pre),None) is None

def brute_routes(n,E,R):
    ans={};by_set={}
    for r in range(len(R["optional"])+1):
        for S in combinations(range(len(R["optional"])),r):
            count={}
            for t in (R["roots"]+tuple(R["optional"][i][1] for i in S)):
                for i in t:count[i]=1-count.get(i,0)
            G={}
            for i,v in count.items():
                if v:
                    x,y=E[i]
                    G.setdefault(x,[]).append(y)
                    G.setdefault(y,[]).append(x)
            pairs=[]; remain=set(x for x in G if x>=n)
            while remain:
                v=min(remain); remain.remove(v); u=v; prev=-1
                while True:
                    new=[h for h in G[u] if h!=prev]
                    if not new:break
                    q,=new; prev,u=u,q
                assert u in remain
                pairs.append((v,u)); remain.remove(u)
            p=tuple(sorted(pairs)); ans.setdefault(p,r);by_set[S]=p
    return ans,by_set

def check_seed(n,E,c,res=None):
    if res is None:res=A["exact_relay"](n,E,c)
    R=res["relay"]
    if R["state"]=="open":
        assert len(res["cycles"])==0;B["verify_cover"](n,E,res["labels"]);return None
    ref,by_set=brute_routes(n,E,R)
    impl={route:len(c) for route,c in A["minimum_pairings"](n,E,c).items()}
    assert ref==impl,(ref,impl)
    best=min((i for q,i in ref.items() if q!=R["pair"]),default=None)
    assert (None if res["cycles"] is None else len(res["cycles"]))==best
    if res["cycles"] is not None:B["verify_cover"](n,E,res["labels"])
    return by_set

def tree_kernel():
    # Contact-scale stress test only, not a claim of realization by a 5-pole.
    r=1400
    lines=[1]+list(range(2,r+2))+[0]
    links=[(a,b,j) for j,(a,b) in enumerate(zip(lines,lines[1:]))]
    links+= [(2,r+2,len(links)),(r+2,r+3,len(links)+1)]
    R={"base":(0,1),"optional":(None,)*(r+2),"marks":(0,1),"links":tuple(links)}
    K=A["relay_kernel"](R)
    assert K["rank"]==0 and len(K["runs"])==1 and len(K["pruned"])==2
    assert tuple(A["representative_activations"](R,K))==((),tuple(range(r)))
    assert A["projection"](R,range(r))["connected"]
    assert not A["projection"](R,[i for i in range(r) if i!=73])["connected"]

def main():
    n,E=make50(); assert is_uncolourable(n,E)
    r=A["exact_relay"](n,E,C50); by_set=check_seed(n,E,C50,r);R=r["relay"]
    good=[s for s,p in by_set.items() if p!=R["pair"]]
    assert good==[(1,3),(0,1,3)]
    assert all({R["optional"][i][0] for i in s}=={1,2} for s in good)
    assert r["cycles"]==(1,3) and r["states"]==32
    F=B["graph"](n,E)
    delta=tuple(i for i,(u,v) in enumerate(F) if (13<=u<45)!=(13<=v<45))
    assert delta==(61,62,63,64)
    assert sum(13<=u<45 and 13<=v<45 for u,v in F)==46
    assert sum(not (13<=u<45 or 13<=v<45) for u,v in F)==25
    assert not list(C["small_cuts"](n+5,F,lo=1,hi=1))
    print("50-vertex mixed witness: two winning subsets, minimum",r["cycles"])
    total=0
    for id0,raw,cap,s,rank,expect in ROWS:
        t,G=B["graph6"](raw); n,E=B["pole"](G,cap,0); c=tuple(map(int,s))
        assert is_uncolourable(n,E)
        assert list(C["cyclic_cubic_cuts"](t,G,lo=1,hi=4))==[]
        assert any(C["cyclic_cubic_cuts"](t,G,lo=5,hi=5,nonpentagonal=True))
        p=A["find_relay"](n,E,c); assert p["selected"]["rank"]==rank
        if rank==1:
            v=p["selected"]["path"]; X=p["selected"]["contacts"]
            assert sorted(sum({a,b}=={x,y} for a,b,k in X)
                          for x,y in zip(v,v[1:]))==[1,2]
        r=A["exact_relay"](n,E,c)
        assert (None if r["cycles"] is None else len(r["cycles"]))==expect
        check_seed(n,E,c,r)
        for seed in B["exact"](E,n):
            check_seed(n,E,seed);total+=1
        print(t,id0,"rank",rank,"minimum",expect)
    tree_kernel()
    print("independent direct edge-route comparison for all",total,"fixture seeds; 1400-cycle kernel 2 representatives")
if __name__=="__main__":main()
