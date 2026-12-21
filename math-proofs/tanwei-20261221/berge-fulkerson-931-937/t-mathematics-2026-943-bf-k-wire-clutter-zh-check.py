"""#943 author cold replay, Python 3 (no -O). A466, A464, A463,
A462, A461, A460, A459, A457, and #940/#937/#933 dependencies.
Neither old check mains nor any search run as part of this certificate.
"""
from pathlib import Path
from itertools import product
from runpy import run_path

def load(a):return run_path(str(Path(__file__).with_name(a)))
A=load("t-tool-2026-bf-k-wire-clutter.py")
M=load("t-tool-2026-bf-k-physical-ear-interface.py")
Q=load("t-mathematics-2026-940-bf-k-closed-orbit-ledger-zh-check.py")
C=tuple(map(int,"2001201202102112201120022101210221210102210012021201212012010212012101200101210022111220122012011210121200122002011101002012200200121010122012000"))

def main():
    G=Q["F"]["high_graph"]()
    cuts=tuple(Q["C"]["cyclic_cubic_cuts"](100,G,lo=1,hi=5))
    assert len(cuts)==6 and all(len(e)==5 and min(len(S),100-len(S))==5 for e,S in cuts)
    n,E=Q["B"]["pole"](G,(36,40,44,48,51),0)
    i=4
    W=M["build"](n,E,C,i)
    assert tuple(map(len,W["K"]))==(14,)
    H=A["frame"](W)
    L,X=A["portraits"](W,"left",H);R,Y=A["portraits"](W,"right",H)
    assert L==R==(0,) and tuple(k for k,_ in X)==tuple(k for k,_ in Y)==((),(0,))
    P=[a for _,a in X];S=[a for _,a in Y]
    assert not ((P[0]&P[1])&(S[0]&S[1]))
    assert len(set().union(*P)&set().union(*S))==15
    u,v=H["owner"][9],H["owner"][24]
    assert H["wires"][u]==(9,) and H["wires"][v]==(24,)
    assert E[9]==(11,13) and E[24]==(18,19)
    assert tuple(a&{u,v} for a in P)==({v},{u}) and tuple(a&{u,v} for a in S)==({u,v},{u,v})
    D=A["dual2"](P,S)
    assert D["complete"] and tuple(sorted((u,v))) in D["plus"] and (u,) in D["minus"] and (v,) in D["minus"]
    Z=A["contradiction"](D["clauses"]);assert A["verify_implication"](D["clauses"],Z)
    # A still smaller certificate using only the two recorded physical wires.
    a,b=sorted((u+1,v+1));F=((-a,),(-b,),(a,b))
    assert A["verify_implication"](F,A["contradiction"](F))
    matrix=[]
    for (x,px),(y,py) in product(X,Y):
        r=M["realise"](W,x,y);assert r["labels"] is None and bool(px&py)
        matrix.append(r["defect"].bit_count())
    assert tuple(matrix)==(7,8,6,4)
    O=Q["U"]["orbit"](n,E,C,0,limit=40);assert len(O)==40
    # A distinct eligible window of the same pure orbit really gives a glued cover.
    V=M["build"](n,E,O[2],1);H1=A["frame"](V)
    _,PL=A["portraits"](V,"left",H1);_,PR=A["portraits"](V,"right",H1)
    assert not PL[0][1]&PR[0][1]
    r=M["realise"](V); Q["B"]["verify_cover"](n,E,r["labels"])
    print("PASS #943: actual one-cycle bilateral wire obstruction without a common forced wire; real same-orbit cover")
if __name__=="__main__":main()
