"""Replay #638 / A161, exact rationals and symbolic polynomial operations."""
from fractions import Fraction as Q
from random import Random
from analytic_seam_contact import (add,scale,mul,power,rank,kernel,restrict,
                                    translate,contact_flat,seam_common_flat,
                                    hall_for_flats)


def linear(v):
    d=len(v)
    return {tuple(int(i==j) for i in range(d)):Q(c)
            for j,c in enumerate(v) if c}


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def d(p,j):
    return {a[:j]+(a[j]-1,)+a[j+1:]:c*a[j] for a,c in p.items() if a[j]}


def ev(p,x):
    out=0
    for a,c in p.items():
        for y,e in zip(x,a):
            c*=y**e
        out+=c
    return out


def h(p,n):
    return [[d(d(p,i),j) for j in range(n)] for i in range(n)]


def psd_test_point(polynomial,x):
    # independent cubic determinant inequalities (principal minors)
    hh=[[ev(p,x) for p in row] for row in h(polynomial,3)]
    a,b,c=hh[0]
    _,d,e=hh[1]
    _,_,f=hh[2]
    assert min(a,d,f,a*d-b*b,a*f-c*c,d*f-e*e) >= 0
    assert a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b >= 0


def main():
    rng=Random(638)
    count=0
    for n in range(2,7):
        for rep in range(24):
            rows=[tuple(rng.randrange(-3,4) for _ in range(n))
                  for _ in range(rep%(n+2))]
            point=tuple(rng.randrange(-2,3) for _ in range(n))
            # Include arbitrary affine terms, which must not affect contacts.
            f=linear(tuple(rng.randrange(-2,3) for _ in range(n)))
            for j,u in enumerate(rows):
                shifted=add(linear(u),{(0,)*n:-dot(u,point)})
                f=add(f,scale(power(shifted, (2,4,6)[j%3],n),j+1))
            basis,steps=contact_flat(f,point)
            # Independent exact characterization from a sum of nonnegative powers.
            assert len(basis)==n-rank(rows,n)
            assert all(not dot(row,v) for row in rows for v in basis)
            assert all(k>l for _,k,l in steps)
            for _ in range(6):
                coeff=[rng.randrange(-2,3) for _ in basis]
                vec=tuple(sum(c*v[j] for c,v in zip(coeff,basis)) for j in range(n))
                assert ev(f,tuple(a+b for a,b in zip(point,vec))) == ev(f,point)+sum(
                    ev(d(f,j),point)*vec[j] for j in range(n))
            count+=1
    print("120 translated rotated nonnegative-power controls:",count)

    # Exact halfspace-convex phases with odd growth and affine slope.
    x,y,s=(linear(v) for v in [(1,0,0),(0,1,0),(0,0,1)])
    origin=(0,0,0)
    for k in (3,5,7,9):
        plus=add(scale(s,2),power(s,k,3),power(add(x,s),4,3))
        minus=power(x,4,3)
        basis,steps=contact_flat(plus,origin)
        assert basis==[(0,1,0)] and steps==[(3 if k==3 else 4,3,2),
                                               (4 if k==3 else k,2,1)]
        assert seam_common_flat(minus,plus,origin,(0,0,1),True)==basis

    # Opposite missing singleton bulk Hall, same true seam deficit {0,1}.
    p=power(s,3,3)
    q=scale(p,-1)
    f3=add(power(x,4,3),power(y,4,3),s)
    ff3=add(power(x,4,3),power(y,4,3),scale(s,-1))
    slots=[seam_common_flat(*args,origin,(0,0,1),jump)
           for args,jump in [(({},p),False),((q,{}),False),((ff3,f3),True)]]
    assert hall_for_flats(slots,3)==(False,(0,1),1)
    # A quadratic-free seam with zero trace Hall everywhere and positive bulk.
    axes=[power(x,2,3),power(y,2,3)]
    g=add(axes[0],scale(axes[1],-1))
    t=add(s,scale(g,-1))
    bottom=scale(add(*axes),Q(1,2))
    top=add(bottom,power(t,4,3))
    for a in map(Q,[-1,0,1]):
        for b in map(Q,[-1,0,1]):
            p0=(a,b,a*a-b*b)
            assert rank([[ev(k,p0) for k in row] for row in h(top,3)],3)==2
            assert seam_common_flat(bottom,top,p0,( -2*a,2*b,1),False)==[]
            assert hall_for_flats([contact_flat(f,p0)[0] for f in axes]+[[]],3)[0]
    assert ev(d(d(top,2),2),(0,0,Q(1,4)))==Q(3,4)
    print("4 odd halfspaces, 1 opposite-slot zero, 9 curved high-order controls")

    # Necessary promise: outside a curved phase the formal flats may not be linear.
    r2=add(*axes)
    plus=add(mul(s,r2),mul(axes[0],axes[1]),power(s,2,3))
    minus=add(scale(power(r2,2,3),12),mul(axes[0],axes[1]))
    for a in (Q(-1,2),Q(0),Q(1,3)):
        for b in (Q(-1,3),Q(0),Q(1,2)):
            g0=3*(a*a+b*b)
            assert ev(plus,(a,b,g0))==ev(minus,(a,b,g0))
            assert ev(d(plus,2),(a,b,g0))==7*(a*a+b*b)
            for shift in (Q(0),Q(1,12),Q(2,9)):
                psd_test_point(plus,(a,b,g0+shift))
                psd_test_point(minus,(a,b,g0-shift))
    assert not restrict(plus,[(1,0,0)]) and not restrict(plus,[(0,1,0)])
    assert restrict(plus,[(1,1,0)])=={(4,):Q(1)}
    assert contact_flat(minus,origin)[0]==[(0,0,1)]
    print("27 rational curved-phase PSD checks with nonlinear formal-flat counterexample")


if __name__=="__main__":
    main()
