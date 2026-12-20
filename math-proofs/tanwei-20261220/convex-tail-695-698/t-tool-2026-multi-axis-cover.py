"""A221: exact finite phase-cover test for m independent geometric axes.
Input ratios are in p-power coordinates, and target is the required
STRICT p-power sum inside (target,1). True certifies the whole phase box.
False gives a rational failing phase, not necessarily on a specified
orbit. Use None for a budget-limited unresolved test.
"""
from fractions import Fraction as Q
from itertools import product,combinations


def dot(a,x):
    return sum((u*v for u,v in zip(a,x)),Q(0))


def full_rank(rows,m):
    A=[list(row) for row in rows]
    i=0
    for j in range(m):
        k=next((k for k in range(i,len(A)) if A[k][j]),None)
        if k is None:
            continue
        A[i],A[k]=A[k],A[i]
        for k in range(i+1,len(A)):
            if A[k][j]:
                f=A[k][j]/A[i][j]
                A[k]=[x-f*y for x,y in zip(A[k],A[i])]
        i+=1
        if i==m:
            return True
    return False


def clip(verts,cons,a,b):
    vals={v:dot(a,v)-b for v in verts}
    if all(z<=0 for z in vals.values()):
        return verts,cons
    keep={v for v,z in vals.items() if z<=0}
    if not keep:
        return frozenset(),cons
    C=cons+((a,b),)
    for v,w in combinations(verts,2):
        if vals[v]*vals[w]>=0:
            continue
        t=vals[v]/(vals[v]-vals[w])
        point=tuple(x+t*(y-x) for x,y in zip(v,w))
        if full_rank([aa for aa,bb in C if dot(aa,point)==bb],len(a)):
            keep.add(point)
    return frozenset(keep),C


def finite_table(ratios,target):
    r=tuple(map(Q,ratios));q=Q(target)
    if not r or min(r)<=0 or max(r)>=1 or not 0<q<1:
        raise ValueError("ratios and target must be in (0,1)")
    K=0
    while q*sum(x**K for x in r)>=1-q:
        K+=1
    powers=[(Q(0),)+tuple(x**k for k in range(K+1)) for x in r]
    coeffs=set(product(*powers))
    forms=tuple(sorted(a for a in coeffs if q*sum(a)>q and dot(a,r)<1))
    return K,forms


def exact_cover(ratios,target,max_nodes=10000):
    """Return (True/False/None, counterphase or None, (cutoff,forms,nodes))."""
    r=tuple(map(Q,ratios));q=Q(target)
    if not r or min(r)<=0 or max(r)>=1 or not 0<q<1:
        raise ValueError("invalid ratios/target")
    if any(x>q for x in r):
        return True,None,(0,0,0)
    K,forms=finite_table(r,q)
    m=len(r); cons=[]
    for i in range(m):
        E=tuple(Q(j==i) for j in range(m))
        cons.extend(((E,q),(tuple(-v for v in E),-r[i])))
    init=frozenset(product(*[(x,q) for x in r]))
    states=[(init,tuple(cons),forms)]; nodes=0
    while states:
        if max_nodes is not None and nodes>=max_nodes:
            return None,None,(K,len(forms),nodes)
        V,C,F=states.pop()
        if not V:
            continue
        nodes+=1
        active=[]
        for a in F:
            values=[dot(a,x) for x in V]
            lo,hi=min(values),max(values)
            if hi<=q or lo>=1:
                continue
            if q<lo and hi<1:
                active=None # the current polytope is fully covered by this slab
                break
            score=sum(z<=q or z>=1 for z in values)
            active.append((score,min(hi-q,1-lo),a))
        if active is None:
            continue
        if not active:
            return False,min(V),(K,len(forms),nodes)
        _,_,a=min(active)
        rem=tuple(entry[2] for entry in active if entry[2]!=a)
        v0,c0=clip(V,C,a,q)
        v1,c1=clip(V,C,tuple(-v for v in a),-1)
        if v0:
            states.append((v0,c0,rem))
        if v1:
            states.append((v1,c1,rem))
    return True,None,(K,len(forms),nodes)


if __name__=="__main__":
    R=(Q(2,5),Q(3,7),Q(5,13))
    print("true triple uniform strict cover:",exact_cover(R,Q(3,4)))
    for i in range(3):
        print("omitting",i,exact_cover(R[:i]+R[i+1:],Q(3,4)))
