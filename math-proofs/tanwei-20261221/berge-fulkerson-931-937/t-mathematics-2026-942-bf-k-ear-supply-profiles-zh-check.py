"""#942 author cold replay. Python 3 standard library (do not use -O).
Needs A465, A464, A463, A462, A461, A460, A459, A457 and the frozen
#940, #937 and #933 replay sources alongside. No earlier main is run.
"""
from pathlib import Path
from runpy import run_path

def local(a):return run_path(str(Path(__file__).with_name(a)))
A=local("t-tool-2026-bf-k-ear-supply-profiles.py")
M=local("t-tool-2026-bf-k-physical-ear-interface.py")
Q=local("t-mathematics-2026-940-bf-k-closed-orbit-ledger-zh-check.py")
SEED=tuple(map(int,"1010220101102210201220020210220101021210101220102112021120021022010120120122201012201022100122100222001210021102112122120121100111001022201120001"))
PURE=(6,9,3,9,3,4,18,4,18,4,6,11,3,11,3,4,20,4,20,4)
SAT=(0,2,0,2,0,0,15,0,4,0,0,2,0,2,0,0,17,0,4,0)

def main():
    G=Q["F"]["high_graph"]()
    cuts=tuple(Q["C"]["cyclic_cubic_cuts"](100,G,lo=1,hi=5))
    assert len(cuts)==6 and all(len(e)==5 and min(len(S),100-len(S))==5 for e,S in cuts)
    n,E=Q["B"]["pole"](G,(36,40,44,48,51),0)
    p=4;O=Q["U"]["orbit"](n,E,SEED,p,limit=20)
    H=Q["U"]["audit"](n,E,O,p)
    assert len(O)==20 and tuple(z.bit_count() for z in H["pure"])==PURE
    assert tuple(z.bit_count() for z in H["saturated"])==SAT
    assert A["mixed_capacity"](H["ledger"],E,n)==(164,275,220,219)
    L=[];F=[];bad=[];saturated=[]
    for t,u in enumerate(PURE):
        W=M["build"](n,E,O[(t+1)%20],p+t);P=set(W["P"][1])
        X,Y=(A["windows"](W,side) for side in "LR")
        assert X["internal"]==H["released"][(t+1)%20]&P
        assert Y["internal"]==H["captured"][(t+2)%20]&P
        ND,budgets,physical_cut=A["physical"](W,X,Y)
        b,d=ND;assert d==SAT[t]
        B=A["relax"](X,Y,u);assert (b,d) in B
        wl,wr=tuple(tuple(k for f,_,k in J["fragments"]) for J in (X,Y))
        L.append(min(u,sum(wl),sum(wr)));F.append(max(2,M["ear_floor"](W)))
        if not any(d>=2 for _,d in B):bad.append(t)
        if SAT[t]==0:
            z=M["realise"](W)["labels"];assert z is not None
            Q["B"]["verify_cover"](n,E,z);saturated.append(t)
        if t in (5,15):
            assert (wl,wr,u)==((10,3),(2,1,1,1,1,1,1),4)
            assert B=={(0,0)}
        if t==2:
            assert B=={(0,0),(1,2)}
            assert X["fragments"]==(((39,44),(52,59,57),2),)
            assert Y["fragments"]==(((40,46),(56,61,53),2),)
        if t in (1,3):
            assert D(W)=={134,136} and ND==(2,2) and physical_cut==6
            assert tuple(x[1] for x in budgets)==(0,0)
            assert tuple(x[2] for x in budgets)==((1,0) if t==1 else (0,1))
    assert min(L)==2 and sum(L)==134 and sum(F)==72 and all(u>=v for u,v in zip(L,F))
    assert bad==[5,15] and len(saturated)==12
    print("PASS #942: 20-step real orbit, scalar and profile separation, 12 real covers, two cap-free 2-chord foot patterns")

def D(W):return W["bad"]
if __name__=="__main__":main()
