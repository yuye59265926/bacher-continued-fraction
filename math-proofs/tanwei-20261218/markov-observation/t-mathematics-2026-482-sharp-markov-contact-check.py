#!/usr/bin/env python3
"""Author replay for TV #482; keep markov_contact.py in the same directory."""
from fractions import Fraction as F
from itertools import product
from random import Random
from markov_contact import Model, certificate

def macro_sizes(sizes):
    lab=[a for a,n in enumerate(sizes) for _ in range(n)]
    m=len(lab)
    p=[F(1,len(sizes))]*len(sizes)
    pi=[p[a]/sizes[a] for a in lab]
    return lab,pi,p

def build(sizes, order, enter, depart, inter, scales=None):
    lab,pi,p=macro_sizes(sizes)
    N=len(pi)
    hidden={}
    for a,n in enumerate(sizes):
        H=[i for i,b in enumerate(lab) if b==a]
        for j in range(1,n):
            v=[0]*N
            for k,i in enumerate(H):
                v[i]=1 if k<j else -j if k==j else 0
            hidden[a,j]=v
    U=[hidden[h] for h in order]
    q=len(U)
    assert q==N-len(sizes)>0
    B=[sum(F(x*x,sizes[a]) for x in v) for v,(a,j) in zip(U,order)]
    t=[len(sizes)-1]+[-1]*(len(sizes)-1)
    g=F(1,32*(N+1)**3)
    e,h,rho=scales if scales else (g,g,g)
    P=[[[F(0)]*N for i in range(N)] for _ in range(1+max([enter,depart]+inter))]
    for i,j in product(range(N),repeat=2):
        P[0][i][j]+=pi[j]
        P[enter][i][j]+=pi[j]*e*t[lab[i]]*U[0][j]
        P[depart][i][j]+=pi[j]*h*U[-1][i]*t[lab[j]]
        for k,o in enumerate(inter):
            P[o][i][j]+=pi[j]*rho*U[k][i]*U[k+1][j]/B[k]
    D=enter+depart+sum(inter)
    alpha=e*h*B[-1]*rho**(q-1)
    expected=alpha**2*F(1,2)*sum(x*z*z for x,z in zip(p,t))**2
    for a,j in order: expected*=p[a]
    return pi,lab,P,D,expected

def word_arrays(pi,lab,P,word,D):
    s={i:[pi[i]]+[F(0)]*D for i,a in enumerate(lab) if a==word[0]}
    for b in word[1:]:
        s={j:[sum(v[k-d]*P[d][i][j] for d in range(min(k+1,len(P))) for i,v in s.items())
              for k in range(D+1)] for j,a in enumerate(lab) if a==b}
    return s

def word_vector(pi,lab,P,word,D):
    rows=word_arrays(pi,lab,P,word,D)
    return [sum(v[j] for v in rows.values()) for j in range(D+1)]

def enumerate_some(pi,lab,P,D,max_histories):
    alphabet=list(dict.fromkeys(lab))
    p={a:sum(pi[i] for i,x in enumerate(lab) if x==a) for a in alphabet}
    q={(a,b):[z/p[a] for z in word_vector(pi,lab,P,(a,b),D)]
       for a,b in product(alphabet,repeat=2)}
    best=(D+1,0)
    seq=[]; calls=0
    for n in range(1,max_histories+1):
        cur=F(0)
        for w in product(alphabet,repeat=n):
            u=word_vector(pi,lab,P,w,D)
            if not u[0]: continue
            A=w[-1]
            for b in alphabet:
                Q=q[A,b]
                z=word_vector(pi,lab,P,w+(b,),D)
                diff=[z[k]-sum(Q[j]*u[k-j] for j in range(k+1)) for k in range(D+1)]
                h=next((k for k,v in enumerate(diff) if v),D+1)
                best=min(best,(h,n+1))
                if Q[0]:
                    cur+=diff[D]**2/(2*u[0]*Q[0])
                calls+=1
        seq.append(cur)
    return best,seq,calls

def known(rho):
    X=list(product((-1,1),repeat=2))
    P=[[(1+rho*s*t)/4 for b,t in X] for a,s in X]
    V=[[F(s*b+t*a,4) for b,t in X] for a,s in X]
    return [F(1,4)]*4,[a for a,s in X],[P,V]

def explicit_six():
    X=list(product((1,2,3),(-1,1)))
    t={1:1,2:0,3:-1}
    eta=F(1,4)
    P=[[(1+eta*(s*u*((a,b) in ((1,2),(2,3)))+u*t[a]*(b==1)+s*t[b]*(a==3)))/6
        for b,u in X] for a,s in X]
    pi=[F(1,6)]*6
    lab=[a for a,s in X]
    g=certificate(pi,lab,[P])
    assert g["status"]=="base already non-Markov" and len(g["witness"])==5
    place=(1,1,2,3,1)
    assert word_vector(pi,lab,[P],place,0)==[F(257,62208)]
    seen=0
    for l in range(1,5):
        for w in product(t,repeat=l):
            assert word_vector(pi,lab,[P],w,0)==[F(1,3**l)]
            seen+=1
    growth=[]
    acc=[[],[],[]]
    for l in range(1,5):
        for w in product(t,repeat=l):
            row=list(word_arrays(pi,lab,[P],w,0).values())
            acc[w[-1]-1].append([x[0] for x in row])
        growth.append(tuple(2 if any(a*d!=b*c for a,b in A for c,d in A) else 1 for A in acc))
    assert growth==[(1,1,1),(2,1,1),(2,2,1),(2,2,2)]
    print("Explicit six-state counterexample, growth",growth,"and word",place,"probability 257/62208;",seen,"short controls.")

def weak_generic():
    X=list(product(range(3),(-1,1)))
    p=[F(1,4),F(1,3),F(5,12)]
    t=[F(2),F(-1),F(-2,5)]
    q=[F(1,20),F(1,20),F(-7,100)]
    xi=[F(1,23),F(2,27),F(-2,41)]
    W=[[1+t[a]*t[b]/40+F((1 if (b-a)%3==1 else -1) if b!=a else 0,1000)/(p[a]*p[b])
        for b in range(3)] for a in range(3)]
    H=[[F((a+2*b)%5-2,25) for b in range(3)] for a in range(3)]
    P=[[p[b]*(W[a][b]+xi[a]*s*t[b]+H[a][b]*s*u)/2 for b,u in X] for a,s in X]
    V=[[p[b]*(q[a]*u+t[a]*t[b]/100)/2 for b,u in X] for a,s in X]
    # Independent scalar conditional variances at genuinely weak, non-iid base.
    A=[[int(a==b)-p[b]*H[b][a]**2/W[b][a] for b in range(3)] for a in range(3)]
    z=[sum(p[b]*q[b]**2/W[b][a] for b in range(3)) for a in range(3)]
    for a in range(3):
        v=A[a][a]
        A[a]=[x/v for x in A[a]]
        z[a]/=v
        for j in range(3):
            if a!=j:
                v=A[j][a]
                A[j]=[x-v*y for x,y in zip(A[j],A[a])]
                z[j]-=v*z[a]
    c=sum(p[a]*z[a]*xi[a]**2*sum(p[b]*t[b]**2/W[a][b] for b in range(3))
          for a in range(3))/2
    args=([p[a]/2 for a,s in X],[a for a,s in X],[P,V])
    r=certificate(*args)
    assert r["word_defect_order"]==1 and r["KL_rate_leading_coefficient"]==c
    b,seq,k=enumerate_some(*args,1,4)
    assert b==(1,3) and 0<seq[-1]<c
    return k

def run():
    explicit_six()
    cases=[
      ((2,1),[(0,1)],1,0,[]),
      ((2,2),[(0,1),(1,1)],1,0,[0]),
      ((3,2),[(0,1),(1,1),(0,2)],1,1,[0,0]),
      ((2,2,2),[(0,1),(1,1),(2,1)],1,1,[1,1]),
      ((3,2,2),[(1,1),(0,1),(2,1),(0,2)],2,0,[0,1,0]),
      ((4,1),[(0,1),(0,2),(0,3)],1,0,[1,2]),
    ]
    words=0
    for s,order,enter,leave,edges in cases:
        pi,g,P,d,c=build(s,order,enter,leave,edges)
        out=certificate(pi,g,P)
        assert out["word_defect_order"]==d and out["KL_rate_order"]==2*d
        assert out["KL_rate_leading_coefficient"]==c
        assert len(out["witness"])==len(order)+2
        b,seq,k=enumerate_some(pi,g,P,d,len(order)+1)
        assert b==(d,len(order)+2) and seq==[0]*len(order)+[c]
        words+=k
    total=weak_generic()
    for rho in (F(1,2),F(-1,3),F(2,7)):
        args=known(rho)
        r=certificate(*args)
        assert r["word_defect_order"]==2 and r["KL_rate_leading_coefficient"]==F(1,2)/(1-rho*rho)
        b,seq,k=enumerate_some(*args,2,5)
        assert b==(2,3)
        assert seq==[sum(rho**(2*j) for j in range(n-1))/2 for n in range(1,6)]
        total+=k
    # A coarse 4-cycle: periodic base with sparse (full active) blocks.
    X=list(product(range(4),(-1,1)))
    P=[];V=[];rho=F(2,5)
    for a,s in X:
        P.append([]);V.append([])
        for b,u in X:
            d=(b-a)%4
            P[-1].append((1+rho*s*u)/4 if d in (1,3) else F(0))
            V[-1].append(F((1 if d==1 else -1)*(s-u),4) if d in (1,3) else F(0))
    ans=certificate([F(1,8)]*8,[a for a,s in X],[P,V])
    assert ans["KL_rate_leading_coefficient"]==F(1,2)/(1-rho*rho)
    pi,g,P=known(F(1,2))
    assert certificate(pi,g,[P[0]])["status"]=="exactly Markov"
    print(len(cases),"sharp distributed polynomial families;",words,"exact raw word/next comparisons.")
    print(4,"infinite-memory coefficients and",total,"exact finite word/next comparisons; 1 periodic and 1 exact-Markov control.")
if __name__=="__main__":
    run()
