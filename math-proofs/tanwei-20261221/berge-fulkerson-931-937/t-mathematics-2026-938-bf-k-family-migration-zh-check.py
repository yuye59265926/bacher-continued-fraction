"""Cold replay #938: only the frozen #937 100-vertex control; no new graph.
Needs A461, A460, A459, A457, #933 check and #937 check, in this folder.
"""
from pathlib import Path
from runpy import run_path
from itertools import product

def local(f):return run_path(str(Path(__file__).with_name(f)))
F=local("t-mathematics-2026-937-bf-central-tutte-cuts-zh-check.py")
K=local("t-tool-2026-bf-k-family-migration.py")
A,B,C,T=F["A"],F["B"],F["C"],F["A"]["T"]

START=tuple(map(int,'1210201221120002211002211210210221021002210012211201212012010210121201201210122010122000121200121000122011202120110010002010201212221200021112000'))
BARRIER={
 4:(44,),
 5:(18,22,24,25,27,29,31,32,33,37,41,45,86,92),
 7:(36,38,43,46,49,55),
 9:(16,17,44,55,56,61,62,63,73,74,79,80,81,91,92,93)}
P5=(140,141,59,58,61,0,23,10,24,38,35,44,45,31,39,27,119,131,137)
TREE={"cycle":1,"matching":(58,96,97,89,101,107,12,114,111,3,13,20,5,118,135,119,140,141,59,61,14,19,117,115,27,43,38,29,37,44,35,90,103,93),
      "children":(
       {"cycle":2,"matching":(58,96,97,89,101,107,12,114,111,3,13,20,5,118,38,135,119,42,140,31,45,9,17,23,116,26,46,35,61,59,141,90,103,93),
        "children":(
          {"barrier":(0,1,3,6,7,12,13,14,16,18,19,23,24,26,27,28,29,32,35,37,41,45,68,69,70,77,84,85,92)},
          {"barrier":(1,2,3,7,10,11,12,14,18,19,21,24,26,27,29,31,32,37,41,45,69,70,77,84,85,86,92)})},
       {"cycle":2,"matching":(58,96,97,89,101,107,12,114,111,3,13,20,5,118,37,135,119,43,140,29,44,36,9,17,23,116,28,47,61,59,141,90,103,93),
        "children":(
          {"barrier":(1,2,3,7,10,11,12,14,18,20,21,22,27,28,29,30,32,37,41,45,69,70,77,84,85,86,92)},
          {"barrier":(0,1,3,6,7,12,13,14,16,18,20,22,23,26,27,28,29,33,35,37,41,45,68,69,70,77,84,85,92)})})}
GAP=(140,141,59,58,61,116,23,114,13,3,17,5,118,20,12,9,37,28,47,31,42,34,45,119,135,111,96,89,101,97,107,90,103,93)

def check_release(H,J,P,missing):
    E=H["ref0"]["graph"]
    assert set(P)<=set(H["physical"]) and set(P)-set(J)==set(missing)
    assert sorted(v for j in P for v in E[j])==sorted(H["vertices"])

def main():
    G=F["high_graph"]()
    cuts=tuple(C["cyclic_cubic_cuts"](100,G,lo=1,hi=5))
    assert len(cuts)==6 and all(len(e)==5 and min(len(S),100-len(S))==5 for e,S in cuts)
    n,E=B["pole"](G,(36,40,44,48,51),0);c=START
    for t in range(11):
        p=t%5;M=T["turn"](n,E,c,p)
        if t in (4,5,6,7,9,10):
            H=K["family"](n,E,c,p); panel=tuple(K["successors"](H))
            U=K["merged"](H,panel); Z=K["profile"](H)
            for x,D in panel:
                v=T["turn"](n,E,D["seed"],(p+1)%5,back=True)
                assert v["companion"]==M["companion"]
            want={4:(None,None),5:(1,1),6:(0,0),7:(None,None),9:(None,None),10:(0,0)}[t]
            assert (Z["mu"],Z["nu"])==want
            if t in BARRIER:
                J=U if t==5 else H["physical"]
                a=K["audit_common"](H,J,BARRIER[t],cut_premise=True)
                for x,D in panel:
                    # Switch references genuinely change; no graph union is
                    # assumed to implement any one coherent choice.
                    model=dict(D,gates={j:None for j in J if j not in D["ref"]})
                    A["audit"](model,{},BARRIER[t],cut_premise=True)
                if t==9:
                    O=a["audit"]; assert O["size_counts"]==(17,0,1)
                    assert len(O["noncap_distinct"])==len(O["noncap_incidences"])==22
                    assert tuple((r["sizes"],r["changed"]) for r in a["transport"])==(((9,),9),((3,),3),((3,),3))
            if t==5:
                check_release(H,U,P5,(27,))
                v=dict(panel)[(0,)];J=A["allowed"](v,{j:0 for j in range(len(v["cycles"]))})
                check_release(H,J,P5,(27,))
            if t in (6,10):B["verify_cover"](n,E,Z["labels"])
            if t==10:
                flags=[]
                for x,D in panel:
                    labels=F["direct"](D)
                    flags.append((x,any(labels)))
                    for W in labels:
                        if W is not None:B["verify_cover"](n,E,W)
                assert flags==[((0,0),True),((0,1),False),((1,0),True),((1,1),False)]
                D=dict(panel)[(1,1)]; G0=A["allowed"](D,{})
                check_release(H,G0,TREE["matching"],())
                assert len(A["verify_tree"](D,TREE,cut_premise=True))==4
                S0=A["allowed"](D,{j:0 for j in range(len(D["cycles"]))})
                check_release(H,S0,GAP,(47,))
                # Frozen full matching and four negative leaves certify
                # (mu_x,nu_x)=(0,1), not merely a program's failed attempt.
            print("phase",t,"room",len(H["vertices"]),"distinct first switches",len(H["first"]),
                  "release",Z["mu"],Z["nu"],flush=True)
        c=M["seed"]
    print("one fixed high graph; tight rotations 9/3/3; strict coherent gap (0,1)")
if __name__=="__main__":main()
