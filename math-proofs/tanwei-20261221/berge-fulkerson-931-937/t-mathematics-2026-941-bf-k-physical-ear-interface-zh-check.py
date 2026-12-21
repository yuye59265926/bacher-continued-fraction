"""#941 author replay. Python 3 standard library; run normally, not with -O.
Requires A464, A463, A462, A461, A460, A459, A457 and the frozen #940,
#937 and #933 replay files in the same folder. No BFS or old replay runs.
"""
from pathlib import Path
from runpy import run_path
from collections import Counter
from itertools import product

def local(a):return run_path(str(Path(__file__).with_name(a)))
Q=local("t-mathematics-2026-940-bf-k-closed-orbit-ledger-zh-check.py")
M=local("t-tool-2026-bf-k-physical-ear-interface.py")
U='0210221001021200211220111210212001201200112210012120101001202121200122100122201010222102011021021222100212100012121022021221101010010022211001200'
U2='1020101212102021202100211201221010102201210221010221112211002000121201201200022110022102010121020121002210101022112200021201211212010202011200012'
F2='0210220101021210101220101002102101201221102210012120101001202122100212100222101020211101202011202111200122010201221102221221102020020011122001200'
P2='0210220101012210101220101012012001201220112210012120101001202121022100122110221012200022100120121022201012200120211202221220101011110122210001200'

def build(n,E,s,p):return M["build"](n,E,tuple(map(int,s)),p-1)
def matrix(n,E,W,h):
    Z=[]
    for a,b in product((0,1),repeat=2):
        q=M["realise"](W,(h,) if a else (), (h,) if b else ())
        Z.append(q["defect"].bit_count())
        if Z[-1]==0:Q["B"]["verify_cover"](n,E,q["labels"])
        else:assert q["labels"] is None
    return tuple(Z)

def main():
    F=Q["F"];G=F["high_graph"]()
    cuts=tuple(Q["C"]["cyclic_cubic_cuts"](100,G,lo=1,hi=5))
    assert len(cuts)==6 and all(len(J)==5 and min(len(S),100-len(S))==5 for J,S in cuts)
    n,E=Q["B"]["pole"](G,(36,40,44,48,51),0)
    for seed,want in [(Q["S65"],(65,38,1,280,357)),(Q["S40"],(40,21,0,181,223))]:
        O=Q["U"]["orbit"](n,E,seed,limit=want[0])
        W=[M["build"](n,E,O[(t+1)%len(O)],t) for t in range(len(O))]
        H=Counter(len(w["bad"]) for w in W)
        b=[M["ear_floor"](w,5) for w in W]
        assert all(f<=len(w["bad"]) for f,w in zip(b,W))
        assert (len(O),H[0],H[1],sum(b),sum(max(2,f) for f in b))==want
        if len(O)==65:
            Z,=tuple(t for t,w in enumerate(W) if len(w["bad"])==1)
            assert Z==34 and W[Z]["K"]==() and W[Z]["bad"]==W[Z]["locked_bad"]=={22}
        else:
            assert all(not w["bad"] or len(w["bad"])>=2 for w in W)
            assert sum(len(w["bad"]) for w in W)==241
    a=build(n,E,U,1);b=build(n,E,U2,3)
    assert a["bad"]=={97} and a["ears"]==(((97,),(69,72),1),)
    assert b["bad"]=={12} and b["ears"]==(((12,),(14,17),1),)
    assert tuple(map(len,a["K"]))==(30,) and tuple(map(len,b["K"]))==(14,)
    assert a["buckets"]==(((0,),(0,)),((0,),(0,)))
    assert b["buckets"]==(((),()),((0,),(0,)))
    assert matrix(n,E,a,0)==(1,6,0,4)
    assert matrix(n,E,b,0)==(1,3,1,3)
    f=build(n,E,F2,1);p=build(n,E,P2,1)
    X=M["four_feet"](f,1);Y=M["four_feet"](p,2)
    assert len(f["K"][1])==6 and f["bad"]=={4,19,73,104,112,113,128,138}
    assert len(p["K"][2])==12 and p["bad"]=={66,76,81,86}
    assert X["eligible"] and X["contacts"]==(2,36) and not X["removed"] and not X["repair"]
    assert X["out"]==(25,22) and X["inward"]==(26,21) and X["vertices"][-1]==21
    assert Y["eligible"] and Y["contacts"]==(28,42) and Y["removed"] and Y["repair"]
    assert Y["out"]==(67,90) and Y["inward"]==(70,93) and not Y["dirty"]
    assert Y["wire"]==(88,110,113,12,11,115,116,27,28,38,25,118,16,112,130)
    assert matrix(n,E,f,1)==(8,8,8,8) and matrix(n,E,p,2)==(4,0,6,2)
    print("PASS #941: physical ears, two singleton control matrices, literal four-foot splice, two verified covers, no singleton on 40-step orbit")

if __name__=="__main__":main()
