"""Exact replay, requires face_path_certificate.py and #532 regularization_variation.py."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from face_path_certificate import face_formula, at, positive_roots, demo
from regularization_variation import oscillatory_prefix


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def solve(M,b):
    a=[list(map(Q,row))+[Q(v)] for row,v in zip(M,b)]
    for i in range(len(a)):
        p=a[i][i]
        a[i]=[x/p for x in a[i]]
        for j in range(len(a)):
            if j!=i:
                q=a[j][i]
                a[j]=[x-q*y for x,y in zip(a[j],a[i])]
    return tuple(row[-1] for row in a)


def face_state(q,H,h,B,g):
    n=len(q)
    U=[[int(i==j) for j in range(n)] for i,z in enumerate(q) if not z]
    lower=[]
    for u in U:
        lower.extend([{'normal':u,'rhs':1},{'normal':[-z for z in u],'rhs':1}])
    upper=[]
    for i,z in enumerate(q):
        if z:
            v=list(q);v[i]=0;upper.append(v)
    return face_formula(H,h,B,g,q,U,lower,upper)


def independent_box(H,h,B,g,t):
    n=len(h)
    A=[[a+t*b for a,b in zip(r,s)] for r,s in zip(H,B)]
    c=[a+t*b for a,b in zip(h,g)]
    ans=set()
    for state in product((-1,0,1),repeat=n):
        fixed=[i for i,v in enumerate(state) if v]
        free=[i for i,v in enumerate(state) if not v]
        b=[-c[i]-sum(A[i][j]*state[j] for j in fixed) for i in free]
        z=solve([[A[i][j] for j in free] for i in free],b)
        x=list(map(Q,state))
        for i,v in zip(free,z): x[i]=v
        if any(abs(x[i])>=1 for i in free): continue
        grad=[dot(r,x)+a for r,a in zip(A,c)]
        if all(grad[i]*state[i]<=0 for i in fixed):
            ans.add(tuple(x))
    assert len(ans)==1
    return ans.pop()


def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c


def main():
    rng=Random(533)
    p=[1]
    for r in [0,0,1,1,2,-1,-1,-1]:
        p=mul(p,[-r,1])
    assert positive_roots(p)==2
    assert positive_roots([0,0,0]) is None and positive_roots([2])==0

    f=face_formula(**demo())
    assert f['tests'][2]['poly']==(Q(1,6),Q(-1,4),Q(1,12))
    assert f['tests'][2]['positive_roots']==2 and f['open_intervals_upper']==3
    assert [at(f,t)['passes'] for t in [Q(1,2),1,Q(3,2),2,3]]==[True,True,False,True,True]

    solves=0
    checked=0
    for n in [1,2,3]:
        for _ in range(9):
            a=[[rng.randrange(-3,4) for j in range(n)] for i in range(n)]
            b=[[rng.randrange(-3,4) for j in range(n)] for i in range(n)]
            H=[[dot(x,y) for y in a] for x in a]
            B=[[dot(x,y)+int(i==j) for j,y in enumerate(b)] for i,x in enumerate(b)]
            h=[rng.randrange(-7,8) for i in range(n)]
            g=[rng.randrange(-7,8) for i in range(n)]
            shapes=list(product((-1,0,1),repeat=n))
            forms=[face_state(q,H,h,B,g) for q in shapes]
            T=sorted(set([Q(j,5) for j in range(1,24)]+[Q(1,100),25,100]))
            ids=[]
            for t in T:
                cand=[(i,at(f,t)) for i,f in enumerate(forms)]
                feasible=[(i,x['point']) for i,x in cand if x['passes']]
                assert len(feasible)==1
                i,x=feasible[0]
                assert x==independent_box(H,h,B,g,t)
                ids.append(i)
                solves+=1
                checked+=len(forms)
            starts=[i for k,i in enumerate(ids) if not k or ids[k-1]!=i]
            # An isolated true activity at a sampled algebraic root may
            # separate two pieces; include one extra possible piece per test root.
            for i,f in enumerate(forms):
                roots=sum(v['positive_roots'] or 0 for v in f['tests'])
                assert starts.count(i)<=f['open_intervals_upper']+roots

    facets=[]
    for m in [3,4,5,7,10]:
        n=m*m
        d=Q(1,2*m)
        a=oscillatory_prefix([d]*n)['prefix']
        jump=0
        for i,x in enumerate(a):
            y=x['point']
            assert 0<y[0]<14 and abs(y[1])<1 and 0<y[2]<128
            assert dot(x['slope'],y[:2])+x['intercept']==y[2]
            assert all(dot(z['slope'],y[:2])+z['intercept']<y[2]
                       for j,z in enumerate(a) if j!=i)
            if i:
                jump+=abs(y[1]-a[i-1]['point'][1])
        assert jump==Q(n-1,m) and jump>=Q(4*m,5)
        facets.append((n+6,jump))
    print('independent exact box optimizers',solves,'face-time certificates',checked)
    print('repeated roots and exact leave/reenter edge checked')
    print('facet counts and certified length lower bounds',facets)


if __name__=='__main__':
    main()
