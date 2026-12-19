#!/usr/bin/env python3
"""TV #482: exact rational Markov-contact order and full KL-rate coefficient.

JSON stdin keys pi, labels, coefficients and optional "leading_coefficient": false.
coefficients[j] is the matrix multiplying epsilon**j. Fixed positive stationary
pi. Every active base block must be entrywise positive; preserve zero blocks.
Small models, exact Fraction arithmetic. No fitted probabilities or cryptography.
"""
from collections import deque
from fractions import Fraction as F
from itertools import product
import json
import sys

def dot(x,y):
    return sum((a*b for a,b in zip(x,y) if a and b),F(0))

def forward(v, rows, n):
    ans=[F(0)]*n
    for x,row in zip(v,rows):
        if x:
            for j,t in row:
                ans[j]+=x*t
    return ans

def insert(v,basis,tracking=None):
    v=list(v)
    for j in sorted(basis):
        if v[j]:
            z=v[j]
            row,form=basis[j]
            v=[x-z*y for x,y in zip(v,row)]
            if tracking is not None:
                for i,w in enumerate(form): tracking[i]-=z*w
    for j,z in enumerate(v):
        if z:
            basis[j]=([x/z for x in v],
                      None if tracking is None else [x/z for x in tracking])
            return True
    return False

class Model:
    def __init__(self,pi,labels,coefficients):
        self.pi=pi=[F(x) for x in pi]
        self.labels=list(dict.fromkeys(labels))
        N=len(pi)
        if not N or len(labels)!=N or min(pi)<=0 or sum(pi)!=1:
            raise ValueError("pi must be positive, sum to one, and match labels")
        self.G=G=[[i for i,x in enumerate(labels) if x==a] for a in self.labels]
        self.p=p=[sum(pi[i] for i in A) for A in G]
        self.lens=[len(A) for A in G]
        self.L=L=len(G)
        self.h=N-L+1
        self.P=P=[[[F(x) for x in row] for row in M] for M in coefficients]
        if not P or any(len(M)!=N or any(len(row)!=N for row in M) for M in P):
            raise ValueError("coefficients must include the base and use square matrices")
        if min(x for row in P[0] for x in row)<0:
            raise ValueError("base transition matrix must be nonnegative")
        for d,M in enumerate(P):
            if any(sum(row)!=int(not d) for row in M):
                raise ValueError("coefficient row sums must be one at order zero, else zero")
            if any(dot(pi,col)!=(pi[j] if not d else 0) for j,col in enumerate(zip(*M))):
                raise ValueError("every coefficient must preserve fixed stationarity")
        self.q={};self.K={};self.edges=[]
        for a,b in product(range(L),repeat=2):
            block=[P[0][i][j] for i in G[a] for j in G[b]]
            if min(block)==0:
                if max(block)>0:
                    raise ValueError("active base blocks must be positive throughout")
                if any(M[i][j] for M in P[1:] for i in G[a] for j in G[b]):
                    raise ValueError("zero base blocks must stay zero")
                continue
            self.edges.append((a,b))
            Q=[[sum(M[i][j] for j in G[b]) for i in G[a]] for M in P]
            self.q[a,b]=Q
            self.K[a,b]=[dot([pi[i]/p[a] for i in G[a]],q) for q in Q]

    def state(self,a,R,normalized=False):
        base=[self.pi[i] for i in self.G[a]]
        if normalized: base=[x/self.p[a] for x in base]
        return base+[F(0)]*(R*self.lens[a])

    def step(self,a,b,R):
        I,J=self.G[a],self.G[b]
        return [[((k+d)*len(J)+j,M[i][index])
                  for d,M in enumerate(self.P[:R-k+1])
                  for j,index in enumerate(J) if M[i][index]]
                for k in range(R+1) for i in I]

    def functional(self,a,b,R):
        I=self.G[a]
        Q,K=self.q[a,b],self.K[a,b]
        return [Q[d][i]-K[d] if d<len(K) else F(0)
                for d in reversed(range(R+1)) for i in range(len(I))]

    def contact(self):
        R=self.h*(len(self.P)-1)
        edge={key:self.step(*key,R) for key in self.edges}
        bas=[{} for _ in self.G]
        items=deque(((a,),self.state(a,R)) for a in range(self.L))
        best=None
        while items:
            w,v=items.popleft()
            a=w[-1]
            if not insert(v,bas[a]): continue
            for b in range(self.L):
                if (a,b) not in edge: continue
                top=R if best is None else best[0]
                for d in range(top+1):
                    z=dot(v[:(d+1)*self.lens[a]],self.functional(a,b,d))
                    if z:
                        key=(d,len(w)+1)
                        if best is None or key<best[:2]: best=(*key,w+(b,),z)
                        break
                if len(w)<self.h:
                    v1=forward(v,edge[a,b],(R+1)*self.lens[b])
                    items.append((w+(b,),v1))
        return best

    def second_moments(self,R):
        D=[(R+1)*n for n in self.lens]
        edge={key:self.step(*key,R) for key in self.edges}
        Z=[]
        for a,n in enumerate(D):
            u=self.state(a,R,True)
            Z.extend(self.p[a]*x*y for x in u for y in u)
        offsets=[0]
        for n in D: offsets.append(offsets[-1]+n*n)
        out=[F(0)]*len(Z)
        for (a,b),kk in self.K.items():
            w=self.functional(a,b,R)
            for i,j in product(range(D[a]),repeat=2):
                if w[i] and w[j]:
                    out[offsets[a]+i*D[a]+j]+=w[i]*w[j]/(2*kk[0])
        def advance(v):
            ans=[F(0)]*len(v)
            for (a,b),rr in edge.items():
                x,y=D[a],D[b]
                kk=self.K[a,b][0]
                # (M^T Z M)/k, using sparse rows of M.
                middle=[[F(0)]*y for _ in range(x)]
                for i in range(x):
                    for j,z in enumerate(v[offsets[a]+i*x:offsets[a]+(i+1)*x]):
                        if z:
                            for k,w in rr[j]:
                                middle[i][k]+=z*w
                for i,row in enumerate(middle):
                    if any(row):
                        for j,u in rr[i]:
                            u=u/kk
                            for k,value in enumerate(row):
                                if value:
                                    ans[offsets[b]+j*y+k]+=u*value
            return ans
        return Z,out,advance

    def coefficient(self,R):
        Z,out,T=self.second_moments(R)
        bas={}; seq=[]
        while True:
            r=[F(0)]*len(seq)+[F(1)]
            if not insert(Z,bas,r): break
            seq.append(dot(Z,out))
            Z=T(Z)
        D=len(seq)
        Q=list(reversed(r))
        num=[sum(Q[i]*seq[j-i] for i in range(j+1)) for j in range(D)]
        return abel(num,Q),D

def divide_one_minus_z(p):
    out=[]; carry=F(0)
    for z in p[:-1]:
        carry+=z
        out.append(carry)
    assert carry+p[-1]==0
    return out

def abel(num,den):
    # lim_{z up to 1} (1-z) numerator/denominator.
    if not any(num): return F(0)
    num=[a-b for a,b in zip(num+[F(0)],[F(0)]+num)]
    while not sum(den):
        if sum(num): raise ArithmeticError("diverging Abel limit")
        den=divide_one_minus_z(den)
        num=divide_one_minus_z(num)
    return sum(num)/sum(den)

def certificate(pi,labels,coefficients,leading_coefficient=True):
    model=Model(pi,labels,coefficients)
    w=model.contact()
    if w is None:
        return {"status":"exactly Markov","max_test_word_length":model.h+1}
    d,l,word,c=w
    result={"status":"positive contact" if d else "base already non-Markov",
            "word_defect_order":d,"witness":[model.labels[i] for i in word],
            "witness_joint_leading_coefficient":c,"max_test_word_length":model.h+1}
    if d and leading_coefficient:
        value,k=model.coefficient(d)
        if value<=0: raise ArithmeticError("nonpositive predicted KL coefficient")
        result.update(KL_rate_order=2*d,KL_rate_leading_coefficient=value,second_moment_krylov_dimension=k)
    return result

def main():
    request=json.load(sys.stdin,parse_float=F)
    out=certificate(**request)
    print(json.dumps({k:str(v) if isinstance(v,F) else v for k,v in out.items()},indent=2))

if __name__=="__main__":
    main()
