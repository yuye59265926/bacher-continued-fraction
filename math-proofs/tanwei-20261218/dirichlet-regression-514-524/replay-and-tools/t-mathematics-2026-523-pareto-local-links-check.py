"""Author replay of #523. Place pareto_link_compiler.py on the import path."""
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from pareto_link_compiler import compile_link, face_separator, radial_face_exit


def faces(m):
    for r in range(1,m+1):
        yield from combinations(range(m),r)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def inverse_solve(a,b):
    n=len(b)
    a=[list(map(Q,row))+[Q(x)] for row,x in zip(a,b)]
    for i in range(n):
        j=next((j for j in range(i,n) if a[j][i]),None)
        if j is None: return None
        a[i],a[j]=a[j],a[i]
        p=a[i][i]
        a[i]=[x/p for x in a[i]]
        for j in range(n):
            if j!=i:
                q=a[j][i]
                a[j]=[x-q*y for x,y in zip(a[j],a[i])]
    return tuple(row[-1] for row in a)


def wls_on_cone(rows, w):
    """Independent active-support KKT enumerate, A=I, b=-1, small models."""
    m=len(w)
    ans=set()
    for k in range(min(m,len(rows))+1):
        for rr in combinations(rows,k):
            a=[[Q(w[i])*(i==j) for j in range(m)]+[-r[i] for r in rr] for i in range(m)]
            a += [list(r)+[0]*k for r in rr]
            x=inverse_solve(a,[-z for z in w]+[0]*k)
            if x is None: continue
            if all(t>=0 for t in x[m:]) and all(dot(r,x[:m])>=0 for r in rows):
                ans.add(x[:m])
    assert len(ans)==1
    return ans.pop()


def rank_mod(mat,p):
    if not mat: return 0
    a=[row[:] for row in mat]
    r=0
    for j in range(len(a[0])):
        i=next((i for i in range(r,len(a)) if a[i][j]%p),None)
        if i is None: continue
        a[r],a[i]=a[i],a[r]
        b=pow(a[r][j] % p,-1,p)
        a[r]=[(b*x)%p for x in a[r]]
        for i in range(r+1,len(a)):
            v=a[i][j] % p
            a[i]=[(x-v*y)%p for x,y in zip(a[i],a[r])]
        r+=1
    return r


def betti(kept,p):
    layers=[[F for F in kept if len(F)==k] for k in range(1,max(map(len,kept),default=0)+1)]
    ranks=[0]
    for lower,upper in zip(layers,layers[1:]):
        ind={F:i for i,F in enumerate(lower)}
        d=[[0]*len(upper) for _ in lower]
        for j,F in enumerate(upper):
            for i in range(len(F)):
                d[ind[F[:i]+F[i+1:]]][j]=(-1)**i
        ranks.append(rank_mod(d,p))
    ranks += [0]
    return tuple(len(f)-ranks[i]-ranks[i+1] for i,f in enumerate(layers))


def geometric_case(m, facets):
    y=compile_link(m,facets)
    n=y['dimension']
    rows=y['rows_ge_zero']
    expected={F for F in faces(n) if any(set(F)<=set(G) for G in facets)}
    found=set()
    probes=0
    for F in faces(n):
        d=face_separator(y,F)
        rowF=tuple(int(i in F) for i in range(n))
        if d is None:
            # Compiler put a generator through the actual relative interior,
            # not just at a smaller face touching its boundary.
            assert rowF in map(tuple,rows)
            if F not in expected:
                # A test point outside Q in this relative interior when
                # it has some nonempty good proper subface.
                small=next((G for G in expected if set(G)<set(F)),None)
                if small:
                    g=face_separator(y,small)
                    c=tuple(Q(i in F,len(F)) for i in range(n))
                    q=tuple(Q(i in small,len(small)) for i in range(n))
                    x=tuple((a+7*b)/8 for a,b in zip(c,q))
                    # All such q have value -1, and a shorter step handles
                    # large |small| where 7/8 might otherwise be insufficient.
                    if dot(x,g)>=0:
                        lam=Q(1,2*n+2)
                        x=tuple(lam*a+(1-lam)*b for a,b in zip(c,q))
                    assert dot(x,g)<0
                    assert radial_face_exit(c,x)==q and dot(q,g)<0
                    probes+=1
        else:
            assert F in expected
            assert all(dot(row,d)>=0 for row in rows)
            assert all(d[i]==-1 for i in F)
            found.add(F)
    assert found==expected
    return found,2**n-1,probes


def main():
    rng=Random(523)
    disjoint=((0,),(1,),(2,))
    tri_cycle=((0,1),(1,2),(0,2))
    rp2=tuple(tuple(int(x)-1 for x in s) for s in
              ('123','124','135','146','156','236','245','256','345','346'))
    cases=[(3,disjoint),(3,tri_cycle),(6,rp2),(1,()),(2,((0,1),))]
    for _ in range(80):
        m=rng.randrange(1,8)
        cases.append((m,tuple(F for F in faces(m) if rng.randrange(5)==0)))
    total=radial=0
    types=[]
    for m,facets in cases:
        keep,n,t=geometric_case(m,facets)
        types.append(keep)
        total+=n
        radial+=t
    assert betti(types[0],2)==(3,)
    assert betti(types[1],2)==(1,1)
    assert betti(types[2],2)==(1,1,1) and betti(types[2],3)==(1,0,0)
    assert not types[3] and betti(types[4],3)==(1,0)
    assert len(types[2])==6+15+10
    for i,j in combinations(range(6),2):
        assert sum(i in f and j in f for f in rp2)==2
    for i in range(6):
        edges=[{j for j in F if j!=i} for F in rp2 if i in F]
        seen={min(set.union(*edges))}
        for _ in range(5):
            for e in edges:
                if e&seen: seen |= e
        assert len(seen)==5 and all(sum(j in e for e in edges)==2 for j in seen)

    # Direct rational quadratic solves against independently derived three
    # rays, their apex, and the compact box (the cone optimizer is inside).
    inst=compile_link(3,disjoint)
    tri_rows=inst['rows_ge_zero']
    wtests=[(1,1,1),(2,1,1),(1,2,1),(1,1,2)]
    wtests += [tuple(rng.randrange(1,30) for _ in range(3)) for _ in range(100)]
    wtests += [tuple(n+1 if i==j else Q(n,2) for i in range(3))
               for j in range(3) for n in (8,128,8192)]
    classes=[0]*4
    for w in wtests:
        i=max(range(3),key=w.__getitem__)
        t=max(0, Q(2*w[i]-sum(w),sum(w)))
        expected=tuple((-t if j==i else t) for j in range(3))
        actual=wls_on_cone(tri_rows,w)
        assert actual==expected and all(abs(v)<1 for v in actual)
        classes[i+1 if t else 0]+=1
    assert min(classes)>0

    # Closure-only control: no positive zero-fit weight, but all fitted
    # positions are negative and approach 0. A=(1,1), b=(0,-1), P=R.
    for n in (2,9,101,10**6):
        w=(Q(n-1,n),Q(1,n))
        x=-w[1]
        assert x<0 and dot(w,(x,x+1))==0
    print('complexes',len(cases),'faces',total,'rational radial exits',radial)
    print('Betti: 3 points (3); cycle (1,1); six-vertex example F2 (1,1,1), F3 (1,0,0)')
    print('quadratic KKT profiles',len(wtests),'apex/ray breakdown',classes)
    print('closure-only control: 4 exact profiles')


if __name__=='__main__':
    main()
