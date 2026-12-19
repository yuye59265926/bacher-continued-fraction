"""Exact author replay. Use simplex_regression_compiler.py beside this file."""
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from simplex_regression_compiler import compile_instance, target_certificate


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def exact_solve(a,b):
    n=len(b)
    a=[list(map(Q,row))+[Q(z)] for row,z in zip(a,b)]
    for i in range(n):
        j=next((j for j in range(i,n) if a[j][i]),None)
        if j is None: return None
        a[i],a[j]=a[j],a[i]
        p=a[i][i]
        a[i]=[v/p for v in a[i]]
        for j in range(n):
            if j!=i:
                f=a[j][i]
                a[j]=[x-f*y for x,y in zip(a[j],a[i])]
    return tuple(row[-1] for row in a)


def vertex_kkt(ins,cert,box):
    # Independent check in physical coordinates against EVERY simplex vertex.
    R,b,M = ins['radius'],ins['response'],ins['transform']
    w,x,z=cert['weights'],cert['point'],cert['coordinates']
    n=len(w)
    assert all(v>0 for v in w)
    if box: assert all(1<=v<=ins['kappa'] for v in w)
    assert all(v>=0 for v in z) and sum(z)<=R
    assert tuple(dot(row,z) for row in M)==x
    p=tuple(w0*(x0-b0) for w0,x0,b0 in zip(w,x,b))
    f=dot(p,x)
    assert min([0]+[R*dot(col,p) for col in zip(*M)])>=f
    assert all(v-b0>0 for v,b0 in zip(x,b))
    return True


def independent_qp(ins,w):
    # Enumerate every active-coordinate pattern and cap status independently
    # of the compiler's support obstruction; rational KKT on the simplex.
    R,b=ins['radius'],ins['response']
    cols=list(zip(*ins['transform']))
    n=len(cols)
    H=[[sum(wi*ai*aj for wi,ai,aj in zip(w,col,col2)) for col2 in cols] for col in cols]
    d=[-sum(wi*ai*bi for wi,ai,bi in zip(w,col,b)) for col in cols]
    ans=set()
    for size in range(n+1):
        for J in combinations(range(n),size):
            A=[[H[i][j] for j in J] for i in J]
            y=[-d[i] for i in J]
            z0=exact_solve(A,y)
            choices=[(z0,0)]
            if J:
                cap=exact_solve([row+[1] for row in A]+[[1]*size+[0]],y+[R])
                if cap is not None:
                    choices.append((cap[:-1],cap[-1]))
            for vals,lam in choices:
                if vals is None or lam<0 or any(v<0 for v in vals) or sum(vals)>R:
                    continue
                z=[Q(0)]*n
                for j,v in zip(J,vals): z[j]=v
                if all((dot(row,z)+di+lam==0 if zi>0 else dot(row,z)+di+lam>=0)
                        for row,di,zi in zip(H,d,z)):
                    ans.add(tuple(z))
    assert len(ans)==1
    return ans.pop()


def faces(k):
    for r in range(k+1):
        yield from combinations(range(k),r)


def main():
    rng=Random(524)
    cycle=((0,1),(1,2),(0,2))
    rp2=tuple(tuple(int(v)-1 for v in s) for s in
              ('123','124','135','146','156','236','245','256','345','346'))
    cases=[(3,cycle),(6,rp2),(2,tuple()),(0,tuple()),(3,((0,1,2),)),
           (4,((0,),(1,),(2,),(3,)))]
    for _ in range(70):
        k=rng.randrange(0,9)
        cases.append((k,tuple(J for J in faces(k) if rng.randrange(15)==0)))
    profiles=rejects=contrasts=0
    test_ratios=(None,Q(1001,1000),Q(6,5),Q(2),Q(11,2),Q(1000))
    for each,(k,facets) in enumerate(cases):
        for K in (test_ratios if each<6 else (None,test_ratios[1+each%5])):
            ins=compile_instance(k,facets,K)
            M=ins['transform']
            m=len(ins['facets'])
            # Independent triangular/unimodular and strictly positive
            # residual check directly at all physical vertices.
            n=len(M)
            assert all(M[i][i]==1 and not any(M[i][:i]) for i in range(n))
            assert all(-b+min([0]+[ins['radius']*z for z in row])>0
                       for b,row in zip(ins['response'],M))
            for J in faces(k):
                good=not J or any(set(J)<=set(F) for F in facets)
                if not good:
                    t=[ins['radius']/len(J) if j in J else 0 for j in range(k)]
                    c=target_certificate(ins,t)
                    assert not c['attainable']
                    S=c['cover_columns']
                    assert set(S)<=set(J) and 0<len(S)<=m
                    assert all(sum(row[m+int(K is not None)+j] for j in S)>=0 for row in M[:m])
                    rejects+=1
                    if K is not None:
                        d=target_certificate(ins,t,relax_box=True)
                        assert vertex_kkt(ins,d,False)
                        contrasts+=1
                else:
                    alt=(Q(1),Q(3,5)) if J else (Q(1),)
                    for factor in alt:
                        t=[factor*ins['radius']/len(J) if j in J else 0 for j in range(k)]
                        c=target_certificate(ins,t)
                        assert c['attainable'] and vertex_kkt(ins,c,K is not None)
                        profiles+=1

    # Independently optimize objectives not selected by the constructor.
    direct=0
    for k,facets in [(3,((0,),(1,),(2,))),(2,((0,),(1,))),(3,((0,1),(2,))), (1,())]:
        for K in [None,Q(1001,1000),Q(2)]:
            ins=compile_instance(k,facets,K)
            m=len(ins['facets'])+int(K is not None)
            for _ in range(5):
                n=m+k
                w=[Q(rng.randrange(1,30)) if K is None else
                   1+(K-1)*Q(rng.randrange(17),16) for _ in range(n)]
                z=independent_qp(ins,w)
                J={j for j in range(k) if z[m+j]>0}
                assert z[:m]==(0,)*m and (not J or any(J<=set(F) for F in facets))
                direct+=1

    # Literal boundary complex edge incidence: all 3 edge supports pass,
    # but their union fails under a near-uniform box and succeeds unboxed.
    ins=compile_instance(3,cycle,Q(1001,1000))
    rho=ins['radius']
    for J in combinations(range(3),2):
        c=target_certificate(ins,[rho/2 if j in J else 0 for j in range(3)])
        assert c['attainable'] and vertex_kkt(ins,c,True)
    t=[rho/3]*3
    assert not target_certificate(ins,t)['attainable']
    d=target_certificate(ins,t,True)
    assert vertex_kkt(ins,d,False)
    assert not all(1<=w<=ins['kappa'] for w in d['weights'])

    print('complexes',len(cases),'exact positive witnesses',profiles,'forbidden supports',rejects)
    print('same-instance box removal witnesses',contrasts)
    print('independent exact quadratic optimizations',direct,'plus five triangle-boundary checks')


if __name__=='__main__':
    main()
