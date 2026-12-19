"""Author exact rational replay for #543. Put A66 beside this file as
reset_memory.py. It compares recurrence certificates against literal
word probabilities and an independent Hankel determinant formula.
"""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from itertools import product
import json
import sys
from reset_memory import audit,build,main,_det


def word_prob(P,word):
    if not word:
        return Q(1)
    n=len(P)
    row=[Q(int((i==n-1)==bool(word[0])),n) for i in range(n)]
    for a in word[1:]:
        row=[sum(P[i][j]*r for i,r in enumerate(row)) if (j==n-1)==bool(a) else Q(0)
             for j in range(n)]
    return sum(row)


def profiles():
    words=hazards=0
    for k in range(2,15):
        P=build(k)
        n=len(P); A=[r[:-1] for r in P[:-1]]
        lam=1-Q(1,2*k)
        out=audit(P)
        assert n==k+1 and out["order"]==k and out["tail"]==lam
        assert out["recurrence"]==[Q(0)]*(k-1)+[lam]
        assert _det(P)!=0 and all(sum(col)==1 for col in zip(*P))
        assert all(sum(row)==1 and min(row)>0 for row in P)
        b=out["hankel_minor"]
        seq=[word_prob(P,(0,)*i) for i in range(2*k+2)]
        C=seq[k]/lam**k
        end=seq[k-1]-C*lam**(k-1)
        assert end and b==C*lam**(2*k)*((-1)**(k*(k-1)//2))*end**k
        for j in range(k,2*k+1):
            assert seq[j+1]==lam*seq[j]
            assert word_prob(P,(1,)+(0,)*(j+1))/word_prob(P,(1,)+(0,)*j)==lam
            hazards+=2
        assert word_prob(P,(1,)+(0,)*k)/word_prob(P,(1,)+(0,)*(k-1))!=lam
        if k>=3:
            assert any(P[i][j]!=P[j][i] for i in range(n) for j in range(n))
        for w in product((0,1),repeat=7):
            assert word_prob(P,w)==word_prob(P,w[::-1])
            words+=1
    return words,hazards


def controls():
    iid=[[Q(1,3)]*3 for _ in range(3)]
    one=[[Q(3,10),Q(3,10),Q(2,5)],
         [Q(1,5),Q(2,5),Q(2,5)],
         [Q(7,20),Q(7,20),Q(3,10)]]
    inf=[[Q(x,50) for x in row] for row in ((26,12,12),(12,33,5),(12,5,33))]
    assert [audit(x)["order"] for x in (iid,one,inf)]==[0,1,"infinite"]
    old=sys.argv
    try:
        for args,k in ((["build","4"],4),(["audit",json.dumps([list(map(str,r)) for r in inf])],"infinite")):
            sys.argv=["reset_memory.py",*args]
            buf=StringIO()
            with redirect_stdout(buf):
                main()
            out=json.loads(buf.getvalue())
            assert (out["audit"] if args[0]=="build" else out)["order"]==k
    finally:
        sys.argv=old
    return 3,2


if __name__=="__main__":
    w,h=profiles()
    a,c=controls()
    print(f"13 positive k+1-state constructions; {w} observed word reversal checks; {h} tail/hazard identities")
    print("13 independent nonzero Hankel and fine invertibility checks")
    print(f"{a} iid/first/infinite controls; {c} CLI cases")
