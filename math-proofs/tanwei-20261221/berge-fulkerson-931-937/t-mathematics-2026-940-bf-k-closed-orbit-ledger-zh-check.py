"""#940 author cold replay: two complete K orbits of the same #937 100-graph.
Requires A463,A462,A461,A460,A459,A457 and #933/#937 check in this folder.
No catalogue access, no SAT solver, no old-batch rerun.
"""
from pathlib import Path
from runpy import run_path
from collections import Counter

def local(f):return run_path(str(Path(__file__).with_name(f)))
F=local("t-mathematics-2026-937-bf-central-tutte-cuts-zh-check.py")
U=local("t-tool-2026-bf-k-closed-orbit-ledger.py")
K=local("t-tool-2026-bf-native-major-room-transport.py")
A,B,C,T=F["A"],F["B"],F["C"],F["A"]["T"]

S65=tuple(map(int,'1210201221120002211002211210210221021002210012211201212012010210121201201210122010122000121200121000122011202120110010002010201212221200021112000'))
S40=tuple(map(int,'1020101212102021202100211210210221021002210012211201212012010211200121200111202010122202101022101222100211020102112210002012201010001022201112000'))
OLD={0:(44,),10:(16,17,44,55,56,61,62,63,73,74,79,80,81,91,92,93),45:(44,),55:(44,)}
KEEP={0:(37,41,43,45),10:(37,41,45),45:(37,41,43,45),55:(37,41,45)}

def barrier(V,G,J,X):
    X=set(X);assert X<=V
    assert sum(len(Y)%2 for Y in A["components"](V-X,G,J))==len(X)+2

def checked(n,E,S,L,data):
    Q=U["orbit"](n,E,S,limit=L)
    assert len(Q)==L
    R=U["audit"](n,E,Q)
    stat=(len(R["touched"]),len(R["frozen"]),sum(x.bit_count() for x in R["pure"]),
          sum(x.bit_count() for x in R["saturated"]),R["pure"].count(0),
          R["saturated"].count(0),R["total_releases"],
          sum(x["cap"] for j,x in enumerate(R["ledger"]) if max(E[j])<n))
    assert stat==data,(stat,data)
    for i,c in enumerate(Q):
        F0=K["frame"](n,E,c,i%5)
        assert tuple(sorted(R["released"][i]))==F0["released"]
        if R["saturated"][i]==0:
            plan=U["star_certificate"](n,E,Q,0,i)
            assert plan is not None
            B["verify_cover"](n,E,plan)
    return Q,R

def real_revisit(n,E,Q,R):
    assert E[30]==(25,27)
    t=R["ledger"][30]
    assert t["fallen"]==(0,10,45,55) and t["risen"]==(9,44,54,64)
    assert t["gaps"]==((0,10,8),(10,35,8),(45,10,8),(55,10,8))
    assert t["cap"]==4
    for i in KEEP:
        W=K["frame"](n,E,Q[i],i%5);old,new=W["old"],W["new"];G=new["graph"]
        barrier(old["vertices"],G,W["old_edges"],OLD[i])
        assert 30 in W["released"]
        barrier(new["vertices"]-set(E[30]),G,W["new_edges"],KEEP[i])
        sol=K["choose"](W); assert sol["departures"]=={0:0,10:1,45:0,55:1}[i]
        B["verify_cover"](n,E,sol["labels"])
        D=K["next_native"](W);d=list(D["seed"])
        for h in sol["offs"]:
            for e in W["family"]["first"][h]:d[e]=2-d[e]
        D=A["instance"](n,E,tuple(d),i%5)
        chosen=sol["tested"][-1][1]
        realP=set(chosen["path"])^set(D["ref"])
        assert 30 not in realP
        q=A["alternating"](new,W["new_edges"],realP)
        assert 30 in q

def main():
    G=F["high_graph"]()
    cuts=tuple(C["cyclic_cubic_cuts"](100,G,lo=1,hi=5))
    assert len(cuts)==6 and all(len(e)==5 and min(len(S),100-len(S))==5 for e,S in cuts)
    n,E=B["pole"](G,(36,40,44,48,51),0)
    X,R=checked(n,E,S65,65,(145,0,754,370,17,38,756,970))
    real_revisit(n,E,X,R)
    checked(n,E,S40,40,(145,0,627,241,0,21,488,668))
    print("65 genuine steps: forced re-use of physical edge 30 at 0,10,45,55")
    print("40 genuine steps: all 145 edges reached, all pure stars fail, 21 saturated covers")
if __name__=="__main__":main()
