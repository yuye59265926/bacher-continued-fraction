"""#641: exact author replay of the trace uncrossing and saddle controls."""
from fractions import Fraction as Q
from random import Random
from analytic_seam_contact import add,scale,power
from opposed_trace import trace_uncrossing, two_phase_audit


def rank_tests():
    Rng=Random(641)
    checked=0
    kinds=set()
    for n in range(3,8):
        # Use coordinate supports through an invertible rational shear;
        # expected ranks depend only on abstract sets, not the rank routine.
        d=n-1
        for rep in range(40):
            T=[tuple(int(i==j) if j<=i else Rng.randrange(-3,4)
                     for j in range(d)) for i in range(d)]
            supports=[{j for j in range(d) if Rng.randrange(5)==0}
                      for _ in range(n)]
            trace=[[T[j] for j in S] for S in supports]
            def b(K):
                return len(set().union(*(supports[i] for i in K)))
            bad=[{i for i in range(n) if mask>>i&1} for mask in range(1,1<<n)]
            bad=[K for K in bad if b(K)<len(K)]
            assert bad # each family's full set is trace-deficient
            I,J=Rng.choice(bad),Rng.choice(bad)
            U,R=I|J,I&J
            out=trace_uncrossing(trace,I,J)
            assert out["trace_ranks"]==(b(I),b(J),b(R),b(U))
            kind=out["kind"]
            kinds.add(kind)
            expect=(R,b(R)) if kind=="intersection" else (U,b(U)+1)
            assert (set(out["slots"]),out["bound"])==expect
            assert expect[1]<len(expect[0])
            checked+=1
    # Force both sorts independently of the pseudo-random seed.
    B=[[(1,0,0)],[],[(0,1,0)],[(0,0,1)]]
    assert trace_uncrossing(B,{0,1},{1,2})["kind"]=="intersection"
    B=[[(1,0,0)],[(1,0,0)],[(0,1,0)],[(0,1,0)]]
    assert trace_uncrossing(B,{0,1},{2,3})["kind"]=="union"
    x,y,z,s=(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)
    lo=[[x],[x],[x,y,s],[x,y,s]]
    up=[[x,y,s],[x,y,s],[y],[y]]
    out=two_phase_audit(B,lo,up)
    assert out["kind"]=="union" and out["slots"]==(0,1,2,3) and out["bound"]==3
    up[-1].append(z)
    lo[-1].append(z)
    assert two_phase_audit(B,lo,up)["kind"]=="plus"
    try:
        trace_uncrossing(B,{0},{2,3})
    except ValueError:
        pass
    else:
        raise AssertionError("nondeficit trace group accepted")
    print(f"{checked+2} exact abstract trace pairs; 2 full routes; 1 invalid pair rejected")


def d(p,j):
    return {a[:j]+(a[j]-1,)+a[j+1:]:c*a[j] for a,c in p.items() if a[j]}


def val(p,coord):
    out=0
    for e,c in p.items():
        for z,k in zip(coord,e):
            c*=z**k
        out+=c
    return out


def h(p,coord):
    return [[val(d(d(p,i),j),coord) for j in range(len(coord))]
            for i in range(len(coord))]


def det(A):
    M=[list(map(Q,r)) for r in A]
    out=Q(1)
    for j in range(len(M)):
        p=next((i for i in range(j,len(M)) if M[i][j]),None)
        if p is None:
            return Q(0)
        if p!=j:
            out=-out
            M[j],M[p]=M[p],M[j]
        out*=M[j][j]
        for i in range(j+1,len(M)):
            c=M[i][j]/M[j][j]
            for k in range(j,len(M)):
                M[i][k]-=c*M[j][k]
    return out


def md(F,point):
    M=[h(f,point) for f in F]
    return sum((-1)**(4-mask.bit_count())*det([
        [sum(M[k][i][j] for k in range(4) if mask>>k&1)
         for j in range(4)] for i in range(4)])
        for mask in range(16))/24


def poly_tests():
    x2,y2,z2=({tuple(int(i==j)*2 for i in range(4)):Q(1)} for j in range(3))
    s={(0,0,0,1):Q(1)}
    t=add(s,scale(x2,-1),y2)
    t3=power(t,3,4)
    a,b=scale(x2,2),scale(y2,2)
    aplus,bminus=add(a,t3),add(b,scale(t3,-1))
    z=scale(z2,Q(1,2))
    core=scale(add(x2,y2),Q(1,2))
    left,right=add(core,scale(t3,-1)),add(core,t3)
    independent=[scale(x2,Q(1,2)),scale(y2,Q(1,2)),z]
    for xx in (Q(-1,5),Q(0),Q(1,7)):
        for yy in (Q(-1,6),Q(0),Q(1,7)):
            g=xx*xx-yy*yy
            q=Q(1,100)
            lo,up=(xx,yy,Q(1,4),g-q),(xx,yy,Q(1,4),g+q)
            assert md([a,a,bminus,bminus],lo)==0
            assert md([aplus,aplus,b,b],up)==0
            assert md([a,a,bminus,add(bminus,z)],lo)==0
            assert md([aplus,aplus,b,add(b,z)],up)==8*q-12*q**3
            assert md(independent+[left],lo)==md(independent+[right],up)==q/4
            assert h(left,up)[-1][-1]==h(right,lo)[-1][-1]==-6*q
    print("54 exact saddle polynomial density/extension controls")


if __name__=="__main__":
    rank_tests()
    poly_tests()
