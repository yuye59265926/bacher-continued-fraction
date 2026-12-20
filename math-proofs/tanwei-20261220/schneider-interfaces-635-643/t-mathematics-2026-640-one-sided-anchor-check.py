"""#640 author replay, standard library + A161/A163."""
from fractions import Fraction as Q
from random import Random
from analytic_seam_contact import add,scale,power
from one_sided_anchor import anchored_hall_route


def rows_transform(rows,T):
    return [tuple(sum(v[i]*T[i][j] for i in range(len(v)))
                  for j in range(len(v))) for v in rows]


def algebra():
    rng=Random(640)
    checked=0
    for n in range(3,8):
        E=[tuple(int(i==j) for i in range(n)) for j in range(n)]
        e=E[-1]
        for m in range(2,n+1):
            for rep in range(6):
                T=[list(v) for v in E]
                for i in range(n-1):
                    for j in range(i+1,n):
                        T[i][j]=rng.randrange(-3,4)
                base=E[:m-1]+[tuple(sum(E[j][i] for j in range(m-1))
                                     for i in range(n))]+E[m-1:n-1]
                up=[rows_transform([v],T) for v in base]
                lo=[list(v) for v in up]
                i=rng.randrange(m)
                lo[i].append(e)
                out=anchored_hall_route(lo,up)
                assert out["route"]=="anchor"
                assert out["tight"]==tuple(range(m)) and len(out["face"])==n-m
                up[i].append(e)
                assert anchored_hall_route(lo,up)["route"]=="unanchored"
                checked+=2
    assert checked==240
    bad=anchored_hall_route([[(1,0)],[(1,0)]],[[(1,0)],[(1,0)]])
    assert bad=={"route":"hall_failure","defect":((0,1),1)}
    # Checks must distinguish a genuinely nontransported quotient.
    x,y,e=(1,0,0),(0,1,0),(0,0,1)
    try:
        anchored_hall_route([[x,e],[x],[e]],[[x],[x],[e,y]])
    except ValueError as err:
        assert "quotient" in str(err)
    else:
        raise AssertionError("wrong anchor quotient accepted")
    try:
        anchored_hall_route([[x],[y],[e]],[[y],[y],[e]])
    except ValueError as err:
        assert "completion" in str(err)
    else:
        raise AssertionError("incompatible one-normal completion accepted")
    print("240 moving-frame routes, 1 Hall deficit, 2 rejected hypotheses")


def d(p,j):
    return {a[:j]+(a[j]-1,)+a[j+1:]:c*a[j] for a,c in p.items() if a[j]}


def val(p,point):
    out=0
    for a,c in p.items():
        for x,k in zip(point,a):
            c*=x**k
        out+=c
    return out


def h(p,x):
    return [[val(d(d(p,i),j),x) for j in range(len(x))] for i in range(len(x))]


def det(mat):
    A=[list(map(Q,r)) for r in mat]
    out=Q(1)
    for j in range(len(A)):
        p=next((i for i in range(j,len(A)) if A[i][j]),None)
        if p is None:
            return 0
        if p!=j:
            A[j],A[p]=A[p],A[j]
            out=-out
        out*=A[j][j]
        for i in range(j+1,len(A)):
            z=A[i][j]/A[j][j]
            for k in range(j,len(A)):
                A[i][k]-=z*A[j][k]
    return out


def mix(mats):
    n=len(mats)
    ans=0
    for mask in range(1<<n):
        ans+=(-1)**(n-mask.bit_count())*det(
            [[sum(mats[k][i][j] for k in range(n) if mask>>k&1)
              for j in range(n)] for i in range(n)])
    return Q(ans)/24


def explicit():
    ex,ey,ez,es=[tuple(int(i==j) for i in range(4)) for j in range(4)]
    x2,y2,z2=({tuple(2*k for k in row):Q(1)} for row in (ex,ey,ez))
    s={es:Q(1)}
    t=add(s,scale(x2,-1),y2)
    common=[scale(x2,Q(1,2)),scale(y2,Q(1,2))]
    ax=scale(x2,2)
    b=scale(add(x2,y2),Q(1,2))
    z=scale(z2,Q(1,2))
    for x in (Q(0),Q(1,5),Q(-1,6)):
        for y in (Q(0),Q(1,7),Q(-1,5)):
            g=x*x-y*y
            base=(x,y,Q(1,5),g)
            q=Q(1,100)
            lower=base[:3]+(g-q,)
            upper=base[:3]+(g+q,)
            # A: true route upper, anchor has two common x normals.
            Aa=common+[z,ax]
            Au=common+[z,add(ax,power(t,3,4))]
            a=anchored_hall_route([[ex],[ey],[ez],[ex]],
                                   [[ex],[ey],[ez],[ex,ey,es]])
            assert a["route"]=="unanchored"
            assert mix([h(f,lower) for f in Aa])==0
            assert mix([h(f,upper) for f in Au])==q/4
            assert h(Au[-1],lower)[-1][-1]==-6*q
            # B: one anchored color supplies the normal; upper true rank
            # of slots {0,1,3} stays two, despite one other active cubic.
            Ba=common+[add(ax,z),add(b,power(t,4,4))]
            Bu=common+[add(ax,z,power(t,3,4)),b]
            bb=anchored_hall_route([[ex],[ey],[ex,ez],[ex,ey,es]],
                                    [[ex],[ey],[ex,ey,ez,es],[ex,ey]])
            assert bb["route"]=="anchor" and bb["tight"]==(0,1,3)
            assert mix([h(f,lower) for f in Ba])==q*q/2
            assert mix([h(f,upper) for f in Bu])==0
            assert h(Bu[2],lower)[-1][-1]==-6*q
            assert h(Ba[-1],base)[-1][-1]==0
    print("18 exact saddle two-sided density controls")


if __name__=="__main__":
    algebra()
    explicit()
