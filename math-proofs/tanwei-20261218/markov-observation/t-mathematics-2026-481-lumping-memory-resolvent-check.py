#!/usr/bin/env python3
"""Author replay for TV #481. Python 3 standard library. All comparisons exact."""
from fractions import Fraction as F
from itertools import product
from random import Random

def add(x, y):
    return [u+v for u,v in zip(x,y)]

def mv(A,x):
    return [sum(u*v for u,v in zip(row,x)) for row in A]

def solve(M,y):
    R=[list(row)+[b] for row,b in zip(M,y)]
    n=len(y)
    for j in range(n):
        k=next(i for i in range(j,n) if R[i][j])
        R[j],R[k]=R[k],R[j]
        scale=R[j][j]
        R[j]=[v/scale for v in R[j]]
        for i in range(n):
            if i!=j and R[i][j]:
                scale=R[i][j]
                R[i]=[v-scale*w for v,w in zip(R[i],R[j])]
    return [row[-1] for row in R]

def setup(pi, groups, P, V):
    m=len(groups)
    p=[sum(pi[i] for i in H) for H in groups]
    K=[[sum(pi[i]*P[i][j] for i in H for j in J)/p[a]
        for J in groups] for a,H in enumerate(groups)]
    S={}; B={}
    for a,b in product(range(m),repeat=2):
        q=K[a][b]
        H,J=groups[a],groups[b]
        if not q:
            assert all(not P[i][j] and not V[i][j] for i in H for j in J)
            S[a,b]=[[F(0) for j in J] for i in H]
            B[a,b]=[F(0) for i in H]
            continue
        assert all(sum(P[i][j] for j in J)==q for i in H)
        S[a,b]=[[P[i][j]/q-pi[j]/p[b] for j in J] for i in H]
        z=[sum(V[i][j] for j in J) for i in H]
        za=sum(pi[i]*v for i,v in zip(H,z))/p[a]
        B[a,b]=[(v-za)/q for v in z]
        assert sum(pi[i]*v for i,v in zip(H,B[a,b]))==0
    for i,j in product(range(len(pi)),repeat=2):
        assert pi[i]*P[i][j]==pi[j]*P[j][i]
        assert pi[i]*V[i][j]==pi[j]*V[j][i]
    return p,K,S,B

def moments(pi, groups, p,K,S,B, steps=None):
    m=len(p)
    dims=[len(H) for H in groups]
    keys=[(a,i,j) for a in range(m) for i,j in product(range(dims[a]),repeat=2)]
    A=[sum(K[a][b]*B[a,b][i]*B[a,b][j] for b in range(m)) for a,i,j in keys]
    T=[[K[a][b]*S[a,b][i][s]*S[a,b][j][t] for b,s,t in keys]
       for a,i,j in keys]
    if steps is None:
        z=solve([[F(i==j)-x for j,x in enumerate(row)] for i,row in enumerate(T)],A)
    else:
        z=[F(0) for _ in A]
        for _ in range(steps):
            z=add(A,mv(T,z))
    C3=F(0); C=F(0)
    for (a,i,j),va,vz in zip(keys,A,z):
        w=pi[groups[a][i]]*pi[groups[a][j]]/(2*p[a])
        C3+=w*va*va
        C+=w*va*vz
    return C3,C

def word_poly(pi,groups,P,V,w):
    # Exact coefficients of order 0,1,2 of raw word probability.
    g={i:[pi[i],F(0),F(0)] for i in groups[w[0]]}
    for a in w[1:]:
        g={j:[sum(x[k]*P[i][j]+(x[k-1]*V[i][j] if k else 0)
                  for i,x in g.items()) for k in range(3)] for j in groups[a]}
    return [sum(x[k] for x in g.values()) for k in range(3)]

def word_checks(pi,groups,P,V,p,K,S,B,histories):
    m=len(p)
    total=F(0); checks=0
    for w in product(range(m),repeat=histories):
        h=[F(0)]*len(groups[w[0]])
        for b,a in zip(w,w[1:]):
            h=add(B[a,b],mv(S[a,b],h))
        a=w[-1]
        M=word_poly(pi,groups,P,V,w)
        if not M[0]:
            continue
        for c in range(m):
            N=word_poly(pi,groups,P,V,w+(c,))
            q=N[0]/M[0]
            dq=(N[1]-q*M[1])/M[0]
            dd=(N[2]-q*M[2]-dq*M[1])/M[0]
            assert q==K[a][c]
            if not q:
                assert dq==dd==0
                continue
            assert dq==word_poly(pi,groups,P,V,(a,c))[1]/p[a]
            d=sum(pi[i]*x*u for i,x,u in zip(groups[a],h,B[a,c]))/p[a]
            assert dd==q*d
            total+=M[0]*q*d*d/2
            checks+=1
    return total,checks

def rank_family(rho, swap=False):
    states=list(product((-1,1),repeat=3 if swap else 2))
    n=len(states)
    pi=[F(1,n)]*n
    G=[[j for j,x in enumerate(states) if x[0]==a] for a in (-1,1)]
    P=[]; V=[]
    for a,s,*q in states:
        P.append([]); V.append([])
        for b,t,*r in states:
            P[-1].append((1+rho*(s*r[0]+q[0]*t if swap else s*t))/n)
            V[-1].append(F(s*b+t*a,n))
    return pi,G,P,V

def generic(rng,sizes):
    n=sum(sizes)
    weights=[rng.randint(1,7) for _ in range(n)]
    pi=[F(v,sum(weights)) for v in weights]
    G=[]; lab=[]
    for a,l in enumerate(sizes):
        G.append(list(range(len(lab),len(lab)+l)))
        lab.extend([a]*l)
    m=len(G)
    p=[sum(pi[i] for i in H) for H in G]
    t=[F(rng.randrange(-3,4),20) for _ in G]
    t=[x-sum(q*y for q,y in zip(p,t)) for x in t]
    u=[F(rng.randrange(-4,5),10) for _ in lab]
    w=[F(rng.randrange(-4,5),10) for _ in lab]
    for H in G:
        for v in (u,w):
            z=sum(pi[i]*v[i] for i in H)/sum(pi[i] for i in H)
            for i in H: v[i]-=z
    coeff={}
    for a,b in product(range(m),repeat=2):
        if a<=b: coeff[a,b]=coeff[b,a]=F(rng.randrange(-4,5),10)
    P=[[pi[j]*(1+t[a]*t[b]+coeff[a,b]*w[i]*w[j])
        for j,b in enumerate(lab)] for i,a in enumerate(lab)]
    V=[[pi[j]*(u[i]*t[b]+u[j]*t[a]+w[i]*w[j]+t[a]*t[b])
        for j,b in enumerate(lab)] for i,a in enumerate(lab)]
    assert all(x>0 for row in P for x in row)
    assert all(sum(row)==1 for row in P)
    assert all(sum(row)==0 for row in V)
    return pi,G,P,V

def fixed_word(pi,groups,Q,w):
    return word_poly(pi,groups,Q,[[F(0) for _ in pi] for _ in pi],w)[0]

def periodic(rho):
    H=[[2*a,2*a+1] for a in range(4)]
    Q=[]; V=[]
    for a,s in product(range(4),(-1,1)):
        Q.append([]); V.append([])
        for b,t in product(range(4),(-1,1)):
            d=(b-a)%4
            if d not in (1,3):
                Q[-1].append(F(0)); V[-1].append(F(0))
            else:
                sign=1 if d==1 else -1
                Q[-1].append((1+rho*s*t)/4)
                V[-1].append(F(sign*(s-t),4))
    return [F(1,8)]*8,H,Q,V

def global_check(pi,G,P,V,e):
    P=[add(row,[e*v for v in b]) for row,b in zip(P,V)]
    lab=[a for a,H in enumerate(G) for i in H]
    assert [i for H in G for i in H]==list(range(len(pi)))
    q=[[sum(row[j] for j in J) for J in G] for row in P]
    p=[sum(pi[i] for i in H) for H in G]
    K=[[sum(pi[i]*q[i][b] for i in H)/p[a] for b in range(len(G))]
       for a,H in enumerate(G)]
    W=[P[i][j]*p[lab[j]]/(K[lab[i]][lab[j]]*pi[j])
       for i,j in product(range(len(pi)),repeat=2) if P[i][j]]
    M0=max(q[i][b]/p[b] for i in range(len(pi)) for b in range(len(G)))
    L=max(W)/min(W)
    A=1+2*L**3
    fac=[1]+[2*L**2*(1-1/L)**j for j in range(4)]
    R=[[sum(pi[i]*(q[i][b]/K[a][b]-1)**2 for i in H)/p[a] if K[a][b] else F(0)
        for b in range(len(G))] for a,H in enumerate(G)]
    U=[sum(k*r for k,r in zip(K[a],R[a])) for a in range(len(G))]
    D=sum(sum(pi[i]*q[i][b]**2 for i in range(len(pi)))/p[b]
         -sum(K[b][a]*K[a][b] for a in range(len(G))) for b in range(len(G)))
    assert D==sum(p[a]*K[a][b]**2*R[a][b]/p[b] for a,b in product(range(len(G)),repeat=2))
    total=F(0); count=0
    for w in product(range(len(G)),repeat=5):
        post={i:pi[i] for i in G[w[0]]}
        for a in w[1:]:
            post={j:sum(x*P[i][j] for i,x in post.items()) for j in G[a]}
        z=sum(post.values())
        if not z: continue
        a=w[-1]
        v2=sum(pi[i]/p[a]*(post[i]*p[a]/(z*pi[i])-1)**2 for i in post)
        control=A*sum(fac[j]*R[w[-1-j]][w[-2-j]] for j in range(4))
        assert v2<=control
        ch2=sum((sum(post[i]*q[i][b] for i in post)/z-k)**2/k
                for b,k in enumerate(K[a]) if k)
        assert ch2<=v2*U[a]
        total+=z*ch2
        count+=1
    assert total<=A*(1+M0*(A-1))*sum(p[a]*U[a]**2 for a in range(len(G)))
    return count

def run():
    rng=Random(481)
    cov=checks=triples=contra=0
    for i in range(14):
        data=generic(rng,[(2,2),(2,3),(2,2,2),(1,2,3)][i%4])
        pi,G,P,V=data
        p,K,S,B=setup(*data)
        c3,c=moments(pi,G,p,K,S,B)
        assert c>=c3
        L=max(P[i][j]/pi[j] for i,j in product(range(len(pi)),repeat=2))
        l=min(P[i][j]/pi[j] for i,j in product(range(len(pi)),repeat=2))
        assert c<=c3/(1-(1-l/L)**2)
        for k in range(1,6):
            x,n=word_checks(*data,p,K,S,B,k)
            assert x==moments(pi,G,p,K,S,B,k-1)[1]
            checks+=n
        cov+=1
    e=F(1,300)
    rows=0; period_checks=0
    for rho in (F(0),F(2,7),F(6,7)):
        data=periodic(rho)
        pi,G,P,V=data
        p,K,S,B=setup(*data)
        c3,c=moments(pi,G,p,K,S,B)
        assert c3==F(1,2) and c==c3/(1-rho**2)
        x,n=word_checks(*data,p,K,S,B,5)
        assert x==moments(pi,G,p,K,S,B,4)[1]
        period_checks+=n
        rows+=global_check(*data,e)
    for _ in range(6):
        rows+=global_check(*generic(rng,(2,3,2)),e)
    for rho in (F(0),F(1,4),F(-1,3),F(7,16),F(9,10)):
        data=rank_family(rho)
        pi,G,P,V=data
        p,K,S,B=setup(*data)
        c3,c=moments(pi,G,p,K,S,B)
        assert c3==F(1,2)
        assert c==c3/(1-rho*rho)
        Q=[add(row,[e*v for v in b]) for row,b in zip(P,V)]
        for w in product(range(2),repeat=3):
            sign=1 if w[0]==w[2] else -1
            assert fixed_word(pi,G,Q,w)==(1+sign*e*e)/8
            triples+=1
    for rho in (F(1,5),F(-2,5),F(3,8)):
        data=rank_family(rho,swap=True)
        pi,G,P,V=data
        p,K,S,B=setup(*data)
        c3,c=moments(pi,G,p,K,S,B)
        assert c3==F(1,2) and c==c3/(1-rho**4)
        assert moments(pi,G,p,K,S,B,2)[1]==c3
        assert moments(pi,G,p,K,S,B,3)[1]==c3*(1+rho**4)
        x,n=word_checks(*data,p,K,S,B,4)
        assert x==c3*(1+rho**4)
        checks+=n
    # Nonreversible, all pairs/triples iid but a specified fourth word is not.
    states=list(product((-1,1),repeat=2))
    pi=[F(1,4)]*4
    G=[[0,1],[2,3]]
    for rho in (F(1,4),F(1,3),F(-1,5)):
        Q=[[(1+rho*s*t+e*((a==1)*s*b+(b==-1)*t*a))/4
            for b,t in states] for a,s in states]
        assert all(sum(row)==1 for row in Q)
        assert all(sum(Q[i][j] for i in range(4))==1 for j in range(4))
        assert Q!=[list(col) for col in zip(*Q)]
        for n in (2,3):
            for w in product(range(2),repeat=n):
                assert fixed_word(pi,G,Q,w)==F(1,2**n)
                contra+=1
        for b,c in product(range(2),repeat=2):
            sign=1 if b==c else -1
            assert fixed_word(pi,G,Q,(b,0,1,c))==(1+rho*e*e*sign)/16
            contra+=1
    print(f"{cov} generic covariance solves; {checks} direct polynomial prediction checks")
    print(f"{triples} exact same-triple controls; {contra} nonreversible finite-word controls")
    print(f"{period_checks} periodic exact prediction checks; {rows} exact bounded-filter histories")
    print("Four-state coefficient 1/(2*(1-rho**2)); swapped-mode 1/(2*(1-rho**4)).")
if __name__=="__main__":
    run()
