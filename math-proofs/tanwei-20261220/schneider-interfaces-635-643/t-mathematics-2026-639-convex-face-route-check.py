"""#639 author replay: exact polynomial and normal-route controls."""
from fractions import Fraction as Q
from random import Random
from analytic_seam_contact import add,scale,power
from convex_face_route import convex_face_route


def lin(v):
    d=len(v)
    return {tuple(int(i==j) for i in range(d)):Q(c)
            for j,c in enumerate(v) if c}


def d(p,j):
    return {a[:j]+(a[j]-1,)+a[j+1:]:c*a[j] for a,c in p.items() if a[j]}


def ev(p,x):
    out=0
    for a,c0 in p.items():
        c=c0
        for y,e in zip(x,a):
            c*=y**e
        out+=c
    return out


def h(p,n,point):
    return [[ev(d(d(p,i),j),point) for j in range(n)] for i in range(n)]


def exact_det(mat):
    m=[list(map(Q,row)) for row in mat]
    val=Q(1)
    for j in range(len(m)):
        idx=next((i for i in range(j,len(m)) if m[i][j]),None)
        if idx is None:
            return Q(0)
        if idx!=j:
            val=-val
            m[idx],m[j]=m[j],m[idx]
        val*=m[j][j]
        for k in range(j+1,len(m)):
            ratio=m[k][j]/m[j][j]
            for l in range(j,len(m)):
                m[k][l]-=ratio*m[j][l]
    return val


def md(mats):
    n=len(mats)
    total=Q(0)
    for mask in range(1<<n):
        summed=[[sum(mats[k][i][j] for k in range(n) if mask>>k&1)
                 for j in range(n)] for i in range(n)]
        total+=(-1)**(n-mask.bit_count())*exact_det(summed)
    fact=1
    for k in range(1,n+1):
        fact*=k
    return total/fact


def mat_transfer(rows,T,n):
    return [tuple(sum(v[i]*T[i][j] for i in range(n)) for j in range(n))
            for v in rows]


def algebra():
    rng=Random(639)
    count=0
    for n in range(3,9):
        E=[tuple(int(i==j) for i in range(n)) for j in range(n)]
        e=E[-1]
        for m in range(2,n+1):
            for rep in range(6):
                T=[list(v) for v in E]
                for i in range(n-1):
                    for j in range(i+1,n):
                        T[i][j]=rng.randrange(-2,3)
                core=E[:m-1]+[tuple(sum(E[j][i] for j in range(m-1)) for i in range(n))]
                base=core+E[m-1:n-1]
                low= [mat_transfer([v],T,n) for v in base]
                up=[list(v) for v in low]
                a=rng.randrange(m)
                b=[[v[:-1] for v in rows] for rows in low]
                ij=[i==a for i in range(n)]
                # Same lower gap; one gets the extra normal by jump or upper contrast.
                u=convex_face_route(low,up,b,ij)
                assert u["route"]=="seam" and u["tight"]==tuple(range(m)) and u["jump"]==a
                up[a].append(e)
                u=convex_face_route(low,up,b,[False]*n)
                assert u["route"]=="upper" and u["tight"]==tuple(range(m))
                low[a].append(e)
                assert convex_face_route(low,up,b,[False]*n)["route"]=="lower"
                count+=3
    assert count==486
    E=[(1,0,0),(0,1,0),(0,0,1)]
    bad=convex_face_route([[E[0]],[E[0]],[E[1]]],
                         [[E[0]],[E[0]],[E[1]]],
                         [[(1,0)],[(1,0)],[(0,1)]],[False]*3)
    assert bad["route"]=="hall_failure" and bad["defect"]==((0,1),1)
    # Outside K falsely thickens after taking the face quotient: reject the input.
    try:
        convex_face_route([[E[0]],[E[0]],[E[1],E[2]]],
                          [[E[0],E[2]],[E[0]],[]],
                          [[(1,0)],[(1,0)],[(0,1)]],
                          [False]*3)
    except ValueError as exc:
        assert "quotient" in str(exc)
    else:
        raise AssertionError("unverified face quotient was accepted")
    print("486 exact rank routes; 1 Hall failure; 1 invalid-face rejection")


def polys():
    n=4
    axes=[tuple(int(i==j) for i in range(n)) for j in range(n)]
    x,y,z,s=map(lin,axes)
    x2,y2,z2=[power(p,2,n) for p in (x,y,z)]
    g=x2
    t=add(s,scale(g,-1))
    a=scale(x2,2)
    baseline=[scale(x2,Q(1,2)),scale(y2,Q(1,2)),scale(z2,Q(1,2))]
    for xi in (Q(-1,5),Q(0),Q(1,5)):
        point=(xi,Q(1,3),Q(-1,4),xi*xi)
        # Frame (x tangent with vertical 2x, y, z, s).
        T=[[1,0,0,2*xi],[0,1,0,0],[0,0,1,0],[0,0,0,1]]
        minus=baseline+[a]
        for jump in (False, True):
            plus=baseline+[add(a,t if jump else power(t,3,n))]
            # Exact affine germs: leading x quadratic forces dx=0 in the
            # last slot; then the upper cubic forces ds=0 (unless jump-only).
            # Do not apply the A161 curved-extension promise to this cubic.
            lo=mat_transfer(axes[:3]+[axes[0]],list(zip(*T)),n)
            lo=[[v] for v in lo]
            up=[list(v) for v in lo]
            if not jump:
                up[-1].extend(mat_transfer([axes[3]],list(zip(*T)),n))
            b=[]
            for f in minus:
                hh=h(f,n,point)
                b.append([[sum(T[i][k]*hh[k][l]*T[j][l]
                                   for k in range(n) for l in range(n))
                              for j in range(n-1)] for i in range(n-1)])
            out=convex_face_route(lo,up,b,[False]*3+[jump])
            assert out["tight"]==(0,3)
            q=Q(1,100)
            if jump:
                assert out["route"]=="seam" and out["jump"]==3
                assert md([h(f,n,point) for f in plus])==0
                assert md([h(f,n,point) for f in minus])==0
                assert md([[[int(i==j==k) for j in range(3)] for i in range(3)]
                           for k in range(3)])/4==Q(1,24)
            else:
                assert out["route"]=="upper"
                assert md([h(f,n,point[:3]+(point[-1]+q,)) for f in plus])==q/4
                assert h(plus[-1],n,point[:3]+(point[-1]-q,))[-1][-1]==-6*q

    # Saddle, everywhere: upper trace tangent kernel but no true affine line
    # in that direction. The curvature sign violates the theorem's premise.
    n=3
    X,Y,S=map(lin,[(1,0,0),(0,1,0),(0,0,1)])
    aa=scale(power(X,2,n),2)
    gg=add(power(X,2,n),scale(power(Y,2,n),-1))
    tt=add(S,scale(gg,-1))
    pp=add(aa,power(tt,3,n))
    for xx in (Q(-1,5),Q(0),Q(1,5)):
        for yy in (Q(-1,5),Q(0),Q(1,5)):
            g0=xx*xx-yy*yy
            z0=(xx,yy,g0)
            dy=(0,1,-2*yy)
            assert all(sum(row[j]*dy[j] for j in range(n))==0 for row in h(pp,n,z0))
            step=Q(1,128)
            z1=tuple(a+step*b for a,b in zip(z0,dy))
            assert ev(pp,z1)-ev(pp,z0)==step**6
    print("6 polynomial two-route controls; 9 generic saddle obstructions")


if __name__=="__main__":
    algebra()
    polys()
