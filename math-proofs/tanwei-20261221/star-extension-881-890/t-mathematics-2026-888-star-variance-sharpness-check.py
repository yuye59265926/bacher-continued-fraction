"""Cold replay #888/A411. Only same-directory A411 dependency."""
from fractions import Fraction as F
from runpy import run_path
from pathlib import Path
from itertools import combinations, combinations_with_replacement
import random
T=run_path(str(Path(__file__).with_name("t-tool-2026-star-variance-sharpness.py")))
C=T['sharpness_certificate']; S=T['Surd']; Q=T['pair_cap']

def sq(a):
    return [[(x+y)**2 if i!=j else F(0)
            for j,y in enumerate(a)] for i,x in enumerate(a)]

def moments(D,w):
    row=[sum(p*z for p,z in zip(r,w)) for r in D]
    return row,sum(x*y for x,y in zip(w,row))/2

def check_external(a,s,g,nu):
    assert min(nu)>=0 and sum(nu)==1
    D=sq(a); row,V=moments(D,nu)
    target=[(x+s)**2 for x in a]
    assert V-sum(w*y for w,y in zip(nu,target))==g
    assert max(x-V-y for x,y in zip(row,target))==g

def check_cap(a,value,rows):
    for I,w,s,g,nu in rows:
        x=tuple(a[i] for i in I)
        assert T['euclidean'](x)
        assert min(w)>0 and sum(w)==1
        ri,V=moments(sq(x),w)
        assert V==value*sum(wi*ai*ai for wi,ai in zip(w,x))
        assert all(z-V==value*t*t for z,t in zip(ri,x))
        for j in set(range(len(a)))-set(I):
            assert sum(wi*(a[j]+t)**2 for wi,t in zip(w,x))-V<=value*a[j]**2
        if s is not None:
            check_external(x,s,g,nu)

def brute(a):
    # Bypass interval filtering: examine every subset via same algebra kernel.
    t=F(1); SS=set()
    for k in range(3,len(a)+1):
        for I in combinations(range(len(a)),k):
            for z,u in T['_stationary']([a[i] for i in I]):
                if 1+z<t:continue
                if 1+z>t:t=1+z;SS=set()
                SS.add(I)
    return t,SS

def main():
    assert C([1])[0]==0 and C([2,3])[:2]==(1,True)
    # All support intervals compared to exhaustive subsets on these small inputs.
    small=[a for n in range(3,7) for a in combinations_with_replacement((1,2,4,9),n)]
    nx=0; neq=0
    for a in small:
        a=tuple(map(F,a))
        q,yes,rows=C(a); b,bsets=brute(a)
        assert q==b and {tuple(sorted(row[0])) for row in rows}==bsets
        check_cap(a,q,rows)
        nx+=1;neq+=not yes

    # More rational data, including remote separate scales; these exact KKT/power
    # checks do not prove CAT(0) necessity (the written proof does).
    rng=random.Random(888); ne=0
    for _ in range(95):
        a=tuple(F(rng.randint(1,28),rng.randint(1,10)) for _ in range(rng.randint(3,9)))
        q,yes,rows=C(a);check_cap(a,q,rows)
        for I,_,s,_,_ in rows:
            sub=tuple(a[i] for i in I)
            target=F(rng.randint(1,23),rng.randint(1,18))
            g,w=T['external_gap'](sub,target)
            check_external(sub,target,g,w);ne+=1

    # Exact same cap, actual equality transitions; full saturation never Euclidean.
    limit=(F(47,100),F(1,2));rad=(F(2),F(3),F(6));W=S(F(13,5),-F(2,5),11)
    for i in range(31):
        s=limit[0]+F(i,1000);a=(s,)+rad+(F(100),)
        q,yes,rows=C(a)
        assert q==W and not T['euclidean'](a) and len(rows)==1
        I,_,t,g,h=rows[0]
        assert I==(1,2,3) and t==s
        assert g==(36-72*s-8*s*s)/11
        assert yes==(g<=0)
        assert q>(1+s/6)**2  # placing smallest outsider at the center fails.
        check_cap(a,q,rows)
    critical=(F(2,15),F(2,3),F(1),F(1))
    q,yes,rows=C(critical)
    assert yes and rows[0][-2]==0 and T['euclidean'](critical)
    g,w=T['external_gap'](critical,F(2,11))
    assert g==-F(12,121)
    check_external(critical,F(2,11),g,w)
    # Inequivalent fields must compare without a numerical cancellation shortcut.
    assert S(0,1,8)==S(0,2,2) and S(0,1,11)>S(0,1,10)
    assert S(1000,-1,999999)>0 and S(1000,-1,1000001)<0
    print("all-subset comparison",nx,"strict gaps",neq,"random external power checks",ne)
    print("31 exact same-cap profiles across threshold, degenerate active check, quadratic-field comparisons pass")

if __name__=="__main__":main()
