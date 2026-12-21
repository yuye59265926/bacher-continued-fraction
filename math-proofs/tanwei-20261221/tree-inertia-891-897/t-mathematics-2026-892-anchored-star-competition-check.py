"""Cold replay #892. Same-directory A415 + A410, A411, A413 cross-checks."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path
from random import Random

D=Path(__file__)
load=lambda n:run_path(str(D.with_name(n)))
T=load("t-tool-2026-anchored-star-competition.py")
A=load("t-tool-2026-cato-ball-support-cut.py")
B=load("t-tool-2026-star-variance-sharpness.py")
P=load("t-tool-2026-critical-star-crossover.py")

def fold_suite():
    ntest=0
    r=Random(892)
    for _ in range(92):
        a=[F(r.randint(1,200),r.randint(1,10)) for i in range(r.randint(2,15))]
        q=F(r.randint(30,199),100)
        jobs=T['star_jobs'](a,q)
        assert {tuple(sorted(c)) for c,j in jobs}==set(A['strict_components'](a,q))
        cap=A['star_caps'](a)
        for c,j in jobs:
            keep=set(c)|({j} if j is not None else set())
            ret=tuple(i if i in keep else j for i in range(len(a)))
            assert T['fold_check'](cap,keep,ret)
            ntest+=1
    assert not T['fold_check'](A['star_caps']((1,10,10,10,100)),{1,2,3,4},[4,1,2,3,4])
    a=(F(1),F(10),F(10),F(10),F(100));q=F(121,100)
    jobs=T['star_jobs'](a,q)
    true=[]
    for c,j in jobs:
        sel=[a[i] for i in c+(j,)];values=sorted(set(sel))
        true.append(A['two_class_bracket'](sel.count(values[0]),values[0],
                                             sel.count(values[1]),values[1])[1])
    assert max(true)==q
    assert A['two_class_feasible'](3,F(10),1,F(100),F(4,3))
    assert not A['two_class_feasible'](3,F(10),1,F(100),q)
    # Independent exact full caps where big distances make labels noninteracting.
    examples=[(1,1,1,1,8,8,8,55,55,55),(1,1,1,1,8,9,9,55,56),
              (1,1,1,1,1,9,9,70,71),(1,1,1,1,4,4,4,20,20,20)]
    for a in examples:
        q,yes,_=B['sharpness_certificate'](a)
        assert yes
        # Compare to an a-priori q of 3/2 (orthogonality sorting uses rational q).
        J=T['star_jobs'](a,F(3,2))
        assert all(j is not None for c,j in J)
        sub=[]
        for c,j in J:
            x=[a[i] for i in c+(j,)]
            vv=sorted(set(x))
            if len(vv)==2:
                lo,hi=A['two_class_bracket'](x.count(vv[0]),vv[0],x.count(vv[1]),vv[1])
                sub.append((lo,hi))
            else:
                w,ok,_=B['sharpness_certificate'](x)
                if ok:
                    sub.append((w,w))
                else:
                    certificate=A['star_upper_certificate'](x,F(3,2))[0]
                    assert certificate
                    sub.append((F(1),F(3,2)))
        assert max(lo for lo,hi in sub)<=q<=max(hi for lo,hi in sub)
    print("exact cut/clone rows",ntest,"plus wrong-anchor failure and 4 full-profile checks")

def band_suite():
    ntest=0
    for mu in (F(1),F(2),F(5),F(2,3)):
        for p in (F(1,4),F(1,3),F(1,2),F(4,5)):
            for d in (F(0),F(2,3),F(1),F(2),F(3)):
                v,rows=T['band_energy']([0,d],mu,[p,1-p])
                u,ws=T['two_atom_energy'](mu,p,d)
                assert u==v
                for (l,h),c in rows:
                    assert T['band_profile']([0,d],mu,(l+h)/2,[p,1-p])[0]==v
                ntest+=1
    rng=Random(415);grid=48
    for _ in range(95):
        n=rng.randint(2,10)
        xs=[F(rng.randint(-5,12),rng.randint(1,6)) for j in range(n)]
        p=[F(rng.randint(1,20),rng.randint(1,4)) for j in xs]
        mu=F(rng.randint(1,14),rng.randint(1,5))
        e,rows=T['band_energy'](xs,mu,p)
        L=min(xs);R=max(xs);directions=[L+(R-L)*i/grid for i in range(grid+1)]
        G=min(T['band_profile'](xs,mu,x,p)[0] for x in directions)
        assert e<=G<=e+(R-L)**2/(4*grid*grid)
        for (l,h),c in rows:
            v,w=T['band_profile'](xs,mu,(l+h)/2,p)
            assert v==e and sum(x*t for x,t in w)==(l+h)/2
    val,ties=T['band_energy']([0,1,2],5)
    assert val==F(17,20)
    assert [r[0] for r in ties]==[(F(1,2),F(1,2)),(F(3,2),F(3,2))]
    assert ((F(0),F(2)),(F(0),F(2))) in T['band_energy']([0,2],2)[1]
    print(ntest,"closed two-atom controls, 95 exact global/grid bounds, flat and double-minimum examples")

def match():
    E=P['coefficient'](0,1)
    assert 1<E<1.25
    for d in (F(0),F(1),F(3,2)):
        bench=T['band_energy']([0,d],2)[0];arr=[]
        for n in (8,32,128):
            qlo,qhi=A['two_class_bracket'](n*n,1,n*n,1+d/n,36)
            lo,hi=n*n*(2-qhi),n*n*(2-qlo)
            assert lo<=hi and abs(float((lo+hi)/2-bench))<.1
            arr.append(float((lo+hi)/2))
        assert abs(arr[-1]-float(bench))<.012
        print("d",d,"finite short-only deficits",arr,"short limit",bench,"long limit",E)
    # These are asymptotic winner labels; no false finite Q-long equality reported.
    print("short wins for d=0; long wins for d=1; d*=2 sqrt(E_long-1) is a tie")

def main():
    fold_suite();band_suite();match()

if __name__=="__main__":main()
