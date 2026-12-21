"""A481: exactly solve a real three-source palette box when ternary edges
are physically disjoint at every internal vertex. Exponential only in rotated
ternary interior edges; ordinary 2-SAT elsewhere. A480, same directory.
"""
from functools import reduce
from itertools import combinations,product
from operator import xor
from pathlib import Path
from runpy import run_path
A=run_path(str(Path(__file__).with_name('t-tool-2026-bf-local-palette-core.py')))

def decompose(B,S):
    S=tuple(tuple(Z) for Z in S)
    if len(S)!=3:raise ValueError('three named actual sources required')
    for Z in S:A['check'](B,Z)
    P=tuple(zip(*S));D=tuple(tuple(sorted(set(Q))) for Q in P)
    high=tuple(i for i,Q in enumerate(D) if len(Q)==3)
    highset=set(high)
    overload=tuple(Q for Q in B['I'] if sum(i in highset for i in Q)>1)
    if overload:return dict(kind='overload',high=high,overload=overload,B=B)
    low={i:max(Q,key=Q.count) for i,Q in enumerate(P) if i not in highset}
    minority={i:next(j for j,z in enumerate(Q) if z!=low[i])
              for i,Q in enumerate(P) if len(D[i])==2}
    pa={i:i for i in minority}
    def root(i):
        while pa[i]!=i:i=pa[i]
        return i
    ends={i:[] for i in high}
    for Q in B['I']:
        if not (highset&set(Q)):
            U=tuple(i for i in Q if i in minority)
            assert len({minority[i] for i in U})<=1
            for a,b in zip(U,U[1:]):pa[root(a)]=root(b)
        else:
            e,=highset&set(Q)
            i,j=(x for x in Q if x!=e)
            assert i in minority and j in minority and minority[i]!=minority[j]
            c=3-minority[i]-minority[j]
            assert not low[i]&low[j] and 63^(low[i]|low[j])==P[e][c]
            s,t=(P[e][a] for a in range(3) if a!=c)
            assert not (s&t&~P[e][c])
            ends[e].append((c,{minority[i]:i,minority[j]:j}))
    roots=tuple(sorted({root(i) for i in minority}));iota={r:j for j,r in enumerate(roots)}
    bit={i:iota[root(i)] for i in minority}
    ends={e:tuple((c,{a:bit[i] for a,i in W.items()}) for c,W in V) for e,V in ends.items()}
    rot=tuple(e for e,V in ends.items() if len(V)==2 and V[0][0]!=V[1][0])
    leg=tuple(low[e] if e in low else P[e][ends[e][0][0]] for e in B['P'])
    charge=reduce(xor,(P[e][ends[e][0][0]]^P[e][ends[e][1][0]] for e in rot),0)
    assert reduce(xor,leg,0)^63==charge
    return dict(kind='matching',B=B,P=P,D=D,high=high,low=low,minority=minority,
                bit=bit,n=len(roots),ends=ends,rot=rot,leg=leg,charge=charge)

def median(M):
    """Rigid literal-majority / common-centre solution, if all centres agree."""
    if M['kind']!='matching' or M['rot']:return None
    Z=tuple(M['low'][i] if i in M['low'] else Q[M['ends'][i][0][0]] for i,Q in enumerate(M['P']))
    A['check'](M['B'],Z)
    return Z

def solve(M,Q):
    """Exact for requested five masks in this physically matching ternary box."""
    if M['kind']!='matching':raise ValueError('the exact solver needs a matching-type ternary set')
    if len(Q)!=5:raise ValueError('five masks required')
    cl=[];turn=[]
    n=M['n'];B=M['B']
    def require(k,b):cl.append((2*k+(1-b),)*2)
    def same(x,y):
        cl.extend(((2*x,2*y+1),(2*x+1,2*y)))
    for e,z in zip(B['P'],Q):
        if z not in M['D'][e]:return None
        if e in M['ends']:
            r=M['P'][e].index(z)
            for _,U in M['ends'][e]:
                for a,k in U.items():require(k,int(a==r))
        elif e in M['minority']:require(M['bit'][e],int(z!=M['low'][e]))
    for e,U in M['ends'].items():
        if len(U)!=2:continue
        (a,V),(b,W)=U;X={}
        for c in range(3):
            if c in V and c in W:same(V[c],W[c])
            if c in V or c in W:X[c]=V.get(c,W.get(c))
        for x,y in combinations(X.values(),2):cl.append((2*x+1,2*y+1))
        if a!=b:turn.append((e,X))
    # The unrotated core has no positive 3-clauses. On each rotated edge
    # the three remaining literals are exactly-one, with labels in X.
    for T in product(range(3),repeat=len(turn)):
        R=list(cl)
        for (_,X),c in zip(turn,T):
            R.extend((2*k+int(a!=c),)*2 for a,k in X.items())
        z=A['twosat'](n,R)
        if z is None:continue
        out=[]
        for e,V in enumerate(M['P']):
            if e in M['ends']:
                c,U=M['ends'][e][0]
                val=tuple(a for a,k in U.items() if z[k])
                assert len(val)<=1
                out.append(V[val[0] if val else c])
            elif e in M['minority'] and z[M['bit'][e]]:out.append(V[M['minority'][e]])
            else:out.append(M['low'][e])
        out=tuple(out);A['check'](B,out)
        assert tuple(out[i] for i in B['P'])==tuple(Q)
        return out
    return None
