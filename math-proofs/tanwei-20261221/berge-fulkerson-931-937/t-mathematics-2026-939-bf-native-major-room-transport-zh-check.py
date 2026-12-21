"""Author replay #939: the single frozen #937 graph, six real K phases.
Uses A462/A461/A460/A459/A457 and #933/#937/#938 check in this directory.
No Internet, no solver dependency. Release lower leaves are frozen.
"""
from pathlib import Path
from runpy import run_path

def local(f):return run_path(str(Path(__file__).with_name(f)))
P=local("t-mathematics-2026-938-bf-k-family-migration-zh-check.py")
K=local("t-tool-2026-bf-native-major-room-transport.py")
A,B,T=P["A"],P["B"],P["T"]

Q5=(20,27,28,29,37,41,45)
Q10=(20,27,28,29,37,41,45,92)
FROZEN={
  5: (40,(0,15,16,29,37,41,45,91,92),Q5,
     {26:(20,21,27,28,29,37,41,45),36:(27,29,37,41,45),
      131:(20,27,28,29,37,41,45,86),137:(20,27,28,29,37,41,45,92)}),
  10: (30,(37,41,45),Q10,
     {27:(14,20,21,27,28,29,37,41,45,75,76,77,78,84,86,92),
      34:(20,27,28,29,32,37,41,45,92),42:(20,26,27,28,29,37,41,45,92),
      111:(16,17,20,27,28,29,37,41,45,74,79,80,81,85,92),
      117:(20,27,28,29,35,37,41,45,92)})}

def loss_tree(F,i):
    j,X,default,alt=FROZEN[i]
    return dict(forced=((j,X),),
                branches=tuple(((k,),alt.get(k,default)) for k in F["released"] if k!=j))

def check_odd(D,J,X):
    V=D["vertices"];X=set(X);G=D["graph"]
    assert X<=V
    assert sum(len(Y)%2 for Y in A["components"](V-X,G,J))==len(X)+2

def main():
    G=P["F"]["high_graph"]()
    cuts=list(P["C"]["cyclic_cubic_cuts"](100,G,lo=1,hi=5))
    assert len(cuts)==6 and all(len(Z)==5 and min(len(S),100-len(S))==5 for Z,S in cuts)
    n,E=B["pole"](G,(36,40,44,48,51),0);c=P["START"]
    for i in range(12):
        p=i%5;M=T["turn"](n,E,c,p)
        if i in (4,5,6,7,10,11):
            F=K["frame"](n,E,c,p)
            d=K["migration"](F)
            old,new=F["old"],F["new"]
            cases={4:None,5:3,6:0,7:None,10:3,11:0}
            assert d["release"]==cases[i]
            if i in FROZEN:
                tree=loss_tree(F,i); count=K["verify_release"](F,2,tree)
                assert count==((1,11) if i==5 else (1,18))
                check_odd(old,F["old_edges"],P["BARRIER"][i-1])
                # Minimum upper witness: an ordered native augment of three
                # formerly forbidden pairs in the physical new room.
                assert len(set(d["path"])&set(F["released"]))==3
                assert A["alternating"](new,F["new_edges"],d["matching"])==d["path"]
                mandatory=FROZEN[i][0]
                assert all(A["bit_matcher"](new["vertices"]-set(new["graph"][k]),
                         new["graph"],F["new_edges"]) is not None
                           for k in F["released"] if k!=mandatory)
                assert K["verify_release"](F,2,K["release_certificate"](F,2))==count
            if i in (6,11):
                assert d["inherited"] is not None and d["path"][:2]==F["seam"]
                w=K["lift_native"](F,d["path"]); assert w is not None
                B["verify_cover"](n,E,w["labels"])
            if i==4:
                assert F["foot"] not in new["vertices"]
            if i==7:
                assert F["foot"] in new["vertices"]
                check_odd(new,F["new_edges"],P["BARRIER"][7])
            if i in (5,6,10):
                Z=K["choose"](F)
                assert Z["departures"]=={5:None,6:0,10:1}[i]
                if Z["labels"] is not None:B["verify_cover"](n,E,Z["labels"])
                if i==10:
                    assert Z["offs"]==(1,)
                    base=K["next_native"](F)
                    assert len(A["verify_tree"](base,P["TREE"],cut_premise=True))==4
            print(i,len(old["vertices"]),len(new["vertices"]),"release",d["release"],
                  "seam present",F["foot"] in new["vertices"],flush=True)
        c=M["seed"]
    print("cold: 29 residual Tutte leaves, 2 forced pairs, 2 genuine seam lifts, 1 least departure")
if __name__=="__main__":main()
