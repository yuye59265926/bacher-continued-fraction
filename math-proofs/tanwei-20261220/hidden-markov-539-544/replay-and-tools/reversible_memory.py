"""Exact finite-memory audit for reversible hidden Markov chains.

Finite rational input, stationary positive rational pi. Positivity of
transition entries and irreducibility are not required. Emissions,
if provided, are represented by the reversible state-symbol lift.
Decides minimum order 0, 1, 2 or "infinite". For infinite order,
produce a rational entropy-gap certificate for any requested k>=2.

CLI example:
  python reversible_memory.py '{"P":[["9/20","6/20","5/20"],["6/20","4/20","10/20"],["5/20","10/20","5/20"]],"pi":["1/3","1/3","1/3"],"labels":["A","A","B"]}'
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json


def reversible_lift(P,pi,E):
    P=tuple(tuple(map(Q,row)) for row in P)
    pi=tuple(map(Q,pi))
    E=tuple(tuple(map(Q,row)) for row in E)
    if not E or len(E)!=len(P) or not E[0] or any(len(row)!=len(E[0]) or min(row)<0
                                                or sum(row)!=1 for row in E):
        raise ValueError("emissions must be a stochastic table")
    states=[(i,a) for i,row in enumerate(E) for a,e in enumerate(row) if e>0]
    return (tuple(tuple(P[i][j]*E[j][b] for j,b in states) for i,a in states),
            tuple(pi[i]*E[i][a] for i,a in states), tuple(a for i,a in states))


def _add(table,vec):
    v=list(vec)
    for i,row in sorted(table.items()):
        if v[i]:
            b=v[i]
            v=[x-b*y for x,y in zip(v,row)]
    i=next((i for i,x in enumerate(v) if x),None)
    if i is None:
        return False
    table[i]=tuple(x/v[i] for x in v)
    return True


def _rank(vecs):
    piv={}
    for v in vecs:
        _add(piv,v)
    return len(piv)


class ReversibleMemory:
    def __init__(self,P,pi,labels=None,emissions=None):
        if emissions is not None:
            if labels is not None:
                raise ValueError("use deterministic labels or emissions, not both")
            P,pi,labels=reversible_lift(P,pi,emissions)
        P=tuple(tuple(map(Q,row)) for row in P)
        pi=tuple(map(Q,pi))
        labels=tuple(labels)
        n=len(P)
        if (not n or len(pi)!=n or len(labels)!=n or min(pi)<=0 or sum(pi)!=1
                or any(len(row)!=n or min(row)<0 or sum(row)!=1 for row in P)):
            raise ValueError("bad finite stochastic input")
        if any(pi[i]*P[i][j]!=pi[j]*P[j][i] for i in range(n) for j in range(n)):
            raise ValueError("detailed balance fails")
        self.P,self.pi,self.labels=P,pi,labels
        self.symbols=tuple(dict.fromkeys(labels))
        self.ones={a:tuple(Q(x==a) for x in labels) for a in self.symbols}
        self.basis={a:[(self.ones[a],())] for a in self.symbols}
        echelon={a:{} for a in self.symbols}
        for a in self.symbols:
            _add(echelon[a],self.ones[a])
        todo=[(a,self.ones[a],()) for a in self.symbols]
        qid=0
        while qid<len(todo):
            b,v,w=todo[qid]
            qid+=1
            for a in self.symbols:
                f=self.step(a,v)
                if _add(echelon[a],f):
                    word=(b,*w)
                    self.basis[a].append((f,word))
                    todo.append((a,f,word))
        self.L=max(len(w) for table in self.basis.values() for v,w in table)
        self.ranks={(a,b):_rank(self.step(a,v) for v,w in self.basis[b])
                    for a in self.symbols for b in self.symbols}

    def step(self,a,v):
        return tuple(sum(p*x for p,x in zip(row,v)) if label==a else Q(0)
                     for row,label in zip(self.P,self.labels))

    def inner(self,u,v):
        return sum(p*x*y for p,x,y in zip(self.pi,u,v))

    def propagate(self,w,v):
        for a in reversed(w[:-1]):
            v=self.step(a,v)
        return v

    def prob(self,w):
        if not w:
            return Q(1)
        return self.inner(self.ones[w[0]], self.propagate(w,self.ones[w[-1]]))

    def order(self):
        if max(self.ranks.values())>1:
            return "infinite"
        if self.L:
            return 2
        if any(self.prob((a,b))!=self.prob((a,))*self.prob((b,))
               for a in self.symbols for b in self.symbols):
            return 1
        return 0

    def witness(self,k):
        """Give selected past/future indicator events and a rational entropy bound."""
        if int(k)!=k or k<2:
            raise ValueError("require an integer k>=2")
        pair=next((ab for ab,r in self.ranks.items() if r>=2),None)
        if pair is None:
            raise ValueError("the memory audit found finite order")
        mid=tuple(pair[j%2] for j in range(k))
        p=self.prob(mid)
        left=self.basis[mid[0]]
        right=self.basis[mid[-1]]
        mat=[[self.inner(v,self.propagate(mid,u)) for u,_ in right] for v,_ in left]
        for i,j in combinations(range(len(left)),2):
            for x,y in combinations(range(len(right)),2):
                d=(mat[i][x]*mat[j][y]-mat[i][y]*mat[j][x])/(p*p)
                if d:
                    return dict(middle=mid, past=[left[l][1][::-1] for l in (i,j)],
                                future=[right[r][1] for r in (x,y)], probability=p,
                                conditional_minor=d, entropy_lower=p*d*d/(8*self.L))
        raise ArithmeticError("a rank-2 witness should exist")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("input_json")
    p.add_argument("--witness",type=int)
    a=p.parse_args()
    try:
        obj=ReversibleMemory(**json.loads(a.input_json,parse_float=str))
        axes=obj.symbols
        out=dict(order=obj.order(), symbols=axes, depth=obj.L,
                 dimensions=[len(obj.basis[x]) for x in axes],
                 ranks=[[obj.ranks[x,y] for y in axes] for x in axes])
        if a.witness is not None:
            out["witness"]=obj.witness(a.witness)
        print(json.dumps(out,default=str))
    except (ValueError,ZeroDivisionError,TypeError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
