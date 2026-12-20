"""Compile finite hidden realizations by a two-color disjoint-bond splitting.

Standard library. Inputs are exact rational numbers; rows are sparse.
glue() returns a one-sided law with an explicit first-symbol distribution.
Cesaro-averaging its initialization preserves the observed law only when
that law is stationary (e.g. when the input is a signed de-refresh from a
stationary source and the exact certificate passes). Certificate failure is
not an infeasibility result. See #575.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict, deque


def _add(row,key,z):
    if z:
        row[key]=row.get(key,F(0))+z


def cesaro(init,rows,burn=0):
    """Exact stationary projection chosen by init, not an arbitrary solution."""
    init={x:F(v) for x,v in init.items() if v}
    for _ in range(burn):
        out={}
        for i,p in init.items():
            for j,q in rows[i].items():
                _add(out,j,p*q)
        init=out
    todo=list(init)
    reach=set(todo)
    for i in todo:
        for j,q in rows[i].items():
            if q and j not in reach:
                todo.append(j)
                reach.add(j)
    states=todo
    n=len(states)
    B=[[F(i==j)-rows[x].get(y,F(0)) for j,y in enumerate(states)]
       for i,x in enumerate(states)]
    def solve(a,b):
        a=[list(row)+[t] for row,t in zip(a,b)]
        inds=[]
        i=0
        for j in range(n):
            q=next((q for q in range(i,n) if a[q][j]),None)
            if q is None:
                continue
            a[i],a[q]=a[q],a[i]
            e=a[i][j]
            a[i]=[t/e for t in a[i]]
            for h in range(n):
                if h!=i and (d:=a[h][j]):
                    a[h]=[x-d*y for x,y in zip(a[h],a[i])]
            inds.append(j)
            i+=1
            if i==n:
                break
        if any(row[-1] for row in a[i:]):
            raise ArithmeticError("inconsistent equations")
        out=[F(0)]*n
        for i,j in enumerate(inds):
            out[j]=a[i][-1]
        return out,len(inds)
    BT=list(zip(*B))
    out,rank=solve(BT[:-1]+[[F(1)]*n],[F(0)]*(n-1)+[F(1)])
    if rank<n:
        q0=[init.get(x,F(0)) for x in states]
        # pi=q0+vB, v B^2=-q0 B. Eigenvalue 1 of P is semisimple.
        A=[[sum(a*b for a,b in zip(B[i],BT[j])) for i in range(n)] for j in range(n)]
        y=[-sum(a*b for a,b in zip(q0,v)) for v in BT]
        v,_=solve(A,y)
        out=[q0[j]+sum(a*b for a,b in zip(v,u)) for j,u in enumerate(BT)]
    if min(out)<0 or sum(out)!=1:
        raise ArithmeticError("invalid stationary probability vector")
    return {x:p for x,p in zip(states,out) if p}


def _validate_base(base,m):
    pi,P,labels=base
    if set(pi)!=set(P) or set(labels)!=set(P) or not pi:
        raise ValueError("base keys must agree")
    pi={i:F(x) for i,x in pi.items()}
    P={i:{j:F(x) for j,x in row.items() if x} for i,row in P.items()}
    if min(pi.values())<0 or sum(pi.values())!=1:
        raise ValueError("bad base initialization")
    if any(set(row)-set(pi) or min(row.values(),default=F(0))<0 or sum(row.values())!=1
           for row in P.values()):
        raise ValueError("bad base transition rows")
    if not set(labels.values())<=set(range(m)):
        raise ValueError("bad base emissions")
    if any(sum(pi[i]*P[i].get(j,0) for i in pi)!=x for j,x in pi.items()):
        raise ValueError("base must be stationary")
    return pi,P,dict(labels)


def _validate_centered(k,mu,errors):
    m=len(mu)
    if type(k)!=int or k<1 or m<2 or min(mu)<=0 or sum(mu)!=1:
        raise ValueError("expected positive mu and k>=1")
    xs={x for n in range(1,k+1) for x in product(range(m),repeat=n)}
    wanted={(x,b) for x in xs for b in range(m)}
    if set(errors)!=wanted:
        raise ValueError("error keys must include every nonempty context through k")
    E={ij:tuple(F(t) for t in row) for ij,row in errors.items()}
    if any(len(v)!=k or any(v[len(x):]) for (x,b),v in E.items()):
        raise ValueError("expected k entries, zero beyond available history")
    if any(sum(mu[b]*E[x,b][d] for b in range(m)) for x in xs for d in range(k)):
        raise ValueError("newest-symbol conditional means must vanish")
    return E


def glue(k,mu,base,errors,keep,r=F(1,2),first=None):
    """Compose a stationary open machine with new-symbol-centered raw errors.

    base=(pi,rows,labels), or None only when keep=0. errors[(x,b)][d-1]
    is the raw length-d activity correction ending on the new letter b.
    Returns (first distribution, reachable sparse rows, deterministic labels).
    A missing or negative box certificate is not a nonexistence proof.
    """
    mu=tuple(F(x) for x in mu)
    E=_validate_centered(k,mu,errors)
    m=len(mu)
    keep,r=F(keep),F(r)
    if not 0<=keep<1 or not 0<r<1:
        raise ValueError("invalid keep or floor")
    drop=1-keep
    v={ij:tuple(z/drop**d for d,z in enumerate(row,1)) for ij,row in E.items()}
    radii=[max(abs(row[d]) for row in v.values()) for d in range(k)]
    if sum(z/r**d for d,z in enumerate(radii))>1-r:
        raise ValueError("small-error box not certified")
    if keep:
        pi,P,base_labels=_validate_base(base,m)
        for b in range(m):
            if sum(w for i,w in pi.items() if base_labels[i]==b)!=mu[b]:
                raise ValueError("open base must have marginal mu")
        starts={}
        for b in range(m):
            row=starts[b]={}
            for i,w in pi.items():
                if w and base_labels[i]==b:
                    for j,z in P[i].items():
                        _add(row,j,w*z/mu[b])
    first=mu if first is None else tuple(F(x) for x in first)
    if len(first)!=m or min(first)<0 or sum(first)!=1:
        raise ValueError("invalid first distribution")
    init={((b,),0,0):p for b,p in enumerate(first) if p}
    rows,labels={},{}
    todo=deque(init)
    seen=set(init)
    while todo:
        state=todo.popleft()
        x,color,j=state
        labels[state]=x[-1]
        row=rows[state]={}
        if keep:
            for h,w in (P[j] if color==1 else starts[x[-1]]).items():
                b=base_labels[h]
                y=(x+(b,))[-k:]
                _add(row,(y,1,h),keep*w)
        phase=j if color==2 else 1
        for b in range(m):
            y=(x+(b,))[-k:]
            c=1+sum(t/r**d for d,t in enumerate(v[x,b][:phase]))
            inc,reset=drop*mu[b]*r,drop*mu[b]*(c-r)
            if reset<0:
                raise ArithmeticError("bad box certificate")
            _add(row,(y,2,min(phase+1,k)),inc)
            _add(row,(y,2,1),reset)
        if sum(row.values())!=1:
            raise ArithmeticError("bad stochastic row")
        for z in row:
            if z not in seen:
                seen.add(z)
                todo.append(z)
    return init,rows,labels


def stationary_machine(machine,k=0):
    """Trim after stationary projection; preserves a stationary observed law."""
    p,P,labels=machine
    pi=cesaro(p,P,burn=k)
    return pi,{i:{j:v for j,v in P[i].items() if j in pi} for i in pi},{i:labels[i] for i in pi}


def word_probability(machine,w,refresh=F(0)):
    """Emit from current state, first visible symbol included."""
    pi,P,labels=machine
    t=F(refresh)
    if not 0<=t<=1:
        raise ValueError("invalid refresh probability")
    if not w:
        return F(1)
    v={x:p for x,p in pi.items() if labels[x]==w[0]}
    for b in w[1:]:
        y=defaultdict(F)
        for x,p in v.items():
            for j,z in P[x].items():
                if labels[j]==b:
                    y[j]+=p*(1-t)*z
        if t:
            weight=t*sum(v.values())
            for j,p in pi.items():
                if labels[j]==b:
                    y[j]+=weight*p
        v=y
    return sum(v.values(),F(0))


def lag2_open():
    """Critical all-word rod base: beta_2(abc)/S^2 = (sign a)(sign c)/4."""
    k=2
    mu=(F(1,2),)*2
    E={(x,b):(F(0), F((2*x[0]-1)*(2*b-1),4) if len(x)==2 else F(0))
       for n in (1,2) for x in product(range(2),repeat=n) for b in range(2)}
    return stationary_machine(glue(k,mu,None,E,0),k)


def renewal_jet(k):
    """Non-HMM critical renewal tangent, for k>=4.

    Returns the positive symbol marginal mu and the scalar coefficients C_d
    (d=1,...,k). beta_d(w) = C_d h(w[0]) h(w[d]) if all interior symbols are
    zero, zero otherwise, with h(0)=1 and h(1)=-mu[0]/mu[1].
    """
    if type(k)!=int or k<4:
        raise ValueError("expected k>=4")
    def mul(a,b):
        c=[F(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                c[i+j]+=x*y
        return c
    D=mul(mul([1,-1],[1,F(6,5),1]),[1,-F(9,10)])
    for _ in range(k-4):
        D=mul(D,[1,-F(1,2)])
    C=[-x for x in D[1:]]
    C[0]-=1
    mu0=F(1,16*2**(k-2))
    return (mu0,1-mu0),tuple(C)


def renewal_beta(mu,C,w):
    a=F(1) if w[0]==0 else -mu[0]/mu[1]
    b=F(1) if w[-1]==0 else -mu[0]/mu[1]
    return C[len(w)-2]*a*b if not any(w[1:-1]) else F(0)


def renewal_source(k,eps):
    """Analytic positive k-order source on its verified positivity window."""
    eps=F(eps)
    if eps<=0:
        raise ValueError("expected positive eps")
    mu,C=renewal_jet(k)
    table={x:tuple(mu[a]*(1+sum(eps**d*renewal_beta(mu,C,x[-d:]+(a,))
                                for d in range(1,k+1))) for a in range(2))
           for x in product(range(2),repeat=k)}
    if any(min(v)<=0 or sum(v)!=1 for v in table.values()):
        raise ValueError("outside the positive table window")
    return table


def cycle_excludes(cosine,sine,distance,N):
    """Exact exclusion certificate from an eigenvalue near a rational phase.

    distance is a certified upper bound on |lambda-(cosine+i*sine)| for
    the normalized stochastic eigenvalue. This routine does not infer the
    distance from an observed HMM series.
    """
    from math import lcm
    x,y,u=F(cosine),F(sine),F(distance)
    if x*x+y*y!=1 or (2*x).denominator==1 or u<0 or type(N)!=int or N<1:
        raise ValueError("expected unit rational non-periodic phase, distance>=0, N>=1")
    b=lcm(x.denominator,y.denominator)
    return u<F(1,144*N*b**(2*N))


def main():
    mu,C=renewal_jet(4)
    print("non-HMM renewal critical jet: mu",mu,"C",C)
    print("finite critical lag-2 control:",len(lag2_open()[0]),"stationary states")


if __name__=="__main__":
    main()
