"""Exact finite-word HMM profile-sector witness; no third-party packages.

Given exact word probabilities and an invertible Hankel minor of size r,
construct a polynomial filter of the composed emission profiles. If the
filter's mass is positive and consecutive filtered mass is zero, compute
a certified TV lower bound c*alpha against all stationary HMMs of at most
r states with P[x,y] >= alpha*pi[y]. Filters are a nonnegative square product
or the dispersion of the emission profile. The hidden state budget is essential.

    python profile_sector_witness.py demo
    python profile_sector_witness.py json input.json

JSON: alphabet [labels], left/right [word lists], probabilities [[word,p]],
weights [nonnegative rational], center [rational], other [rational roots].
With "filter": "diffuse", use 1-sum(emission probability squares) instead;
then weights are optional and center and other are ignored.
Use rational strings or integers. Missing word probabilities are errors.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
import json


def mm(A,B):
    C=tuple(zip(*B))
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in C) for row in A)


def add(A,B):
    return tuple(tuple(a+b for a,b in zip(x,y)) for x,y in zip(A,B))


def scale(t,A):
    return tuple(tuple(t*a for a in row) for row in A)


def identity(n):
    return tuple(tuple(Q(i==j) for j in range(n)) for i in range(n))


def norm(A):
    return max(sum(map(abs,row)) for row in A)


def inv(A):
    n=len(A)
    W=[list(row)+list(eye) for row,eye in zip(A,identity(n))]
    for j in range(n):
        k=next((i for i in range(j,n) if W[i][j]),None)
        if k is None:
            raise ValueError("singular Hankel or transfer minor")
        W[k],W[j]=W[j],W[k]
        W[j]=[a/W[j][j] for a in W[j]]
        for i in range(n):
            if i!=j and W[i][j]:
                r=W[i][j]
                W[i]=[a-r*b for a,b in zip(W[i],W[j])]
    return tuple(tuple(row[n:]) for row in W)


def pivots(A):
    W=[list(map(Q,row)) for row in A]
    js=[]
    for j in range(len(W[0])):
        d=len(js)
        k=next((i for i in range(d,len(W)) if W[i][j]),None)
        if k is None:
            continue
        W[k],W[d]=W[d],W[k]
        js.append(j)
        for i in range(d+1,len(W)):
            if W[i][j]:
                t=W[i][j]/W[d][j]
                W[i]=[x-t*y for x,y in zip(W[i],W[d])]
        if len(js)==len(W):
            break
    return js


def minor_words(oracle,left,right):
    """Maximum-rank corner within the supplied prefix/suffix pools only."""
    left,right=tuple(map(tuple,left)),tuple(map(tuple,right))
    if not left or not right:
        raise ValueError("prefix/suffix pools must be nonempty")
    H=tuple(tuple(Q(oracle(u+v)) for v in right) for u in left)
    js=pivots(H)
    if not js:
        raise ValueError("zero Hankel corner")
    ii=pivots(tuple(tuple(row[j] for row in H) for j in js))
    return tuple(left[i] for i in ii),tuple(right[j] for j in js)


def observable(oracle,alphabet,left,right,weights):
    A,left,right=tuple(alphabet),tuple(map(tuple,left)),tuple(map(tuple,right))
    w=tuple(map(Q,weights))
    n=len(left)
    if not n or len(right)!=n or not A or len(set(A))!=len(A) or len(A)!=len(w):
        raise ValueError("bad alphabet, weights or minor")
    if min(w)<0 or max(w)<=0:
        raise ValueError("need nonnegative, nonzero weights")
    p=lambda u:Q(oracle(u))
    H=tuple(tuple(p(u+v) for v in right) for u in left)
    tensor=tuple(tuple(tuple(p(u+(a,)+v) for a in A) for v in right) for u in left)
    G=tuple(tuple(sum(c) for c in row) for row in tensor)
    Js=tuple(tuple(tuple(c[i] for c in row) for row in tensor) for i in range(len(A)))
    J=tuple(tuple(sum(x*y for x,y in zip(c,w)) for c in row) for row in tensor)
    a=(tuple(p(v) for v in right),)
    b=tuple((p(u),) for u in left)
    HI,GI=inv(H),inv(G)
    return dict(H=H,G=G,J=J,Js=Js,HI=HI,GI=GI,a=a,b=b,left=left,right=right,
                S=mm(J,GI),T=mm(G,HI),l=mm(a,HI),weight_max=max(w),
                horizon=max(map(len,left))+max(map(len,right))+1)


def square_filter(center,other):
    c=Q(center)
    roots=set(map(Q,other))
    if c in roots:
        raise ValueError("center is also a rejected root")
    coefs=(Q(1),)
    for z in sorted(roots):
        for _ in range(2):
            coefs=tuple(((coefs[i-1] if i else 0)-(z*coefs[i] if i<len(coefs) else 0))/(c-z)
                        for i in range(len(coefs)+1))
    return coefs


def poly(A,coefs):
    I=identity(len(A))
    R=scale(coefs[-1],I)
    for c in reversed(coefs[:-1]):
        R=add(mm(R,A),scale(c,I))
    return R


def evaluate(B,f):
    return filter_values(B,poly(B["S"],f))


def filter_values(B,F):
    l,b,T=B["l"],B["b"],B["T"]
    return mm(mm(l,F),b)[0][0],mm(mm(mm(mm(l,F),T),F),b)[0][0]


def _window(B):
    n=len(B["H"])
    h,g=norm(B["HI"]),norm(B["GI"])
    return min(Q(1),1/(2*n*h),1/(2*n*g))


def _certificate(B,F,lf,eps0):
    mass,again=filter_values(B,F)
    ans=dict(mass=mass,repeat_mass=again,budget=len(B["H"]),
             horizon=B["horizon"],tv_per_minorization=None)
    if mass<=0 or again!=0:
        return ans
    n=ans["budget"]
    h=norm(B["HI"])
    lt=2*n*h+2*n*norm(B["G"])*h*h
    ll=2*n*h+2*n*norm(B["a"])*h*h
    bt=norm(B["T"])+lt*eps0
    bl=norm(B["l"])+ll*eps0
    bf=norm(F)+lf*eps0
    lm=ll*bf+bl*lf+bl*bf
    la=ll*bf*bf*bt+bl*(2*lf*bf*bt+bf*bf*lt+bf*bf*bt)
    ans.update(tv_per_minorization=min(eps0,mass/(2*lm),mass*mass/(4*la)),
               inverse_window=eps0,mass_lipschitz=lm,repeat_lipschitz=la)
    return ans


def witness(B,center,other):
    """Exact square-filter values and (when valid) an explicit TV constant."""
    f=square_filter(center,other)
    eps0=_window(B)
    n,g=len(B["H"]),norm(B["GI"])
    ls=2*n*B["weight_max"]*g+2*n*norm(B["J"])*g*g
    bs=norm(B["S"])+ls*eps0
    lf=ls*sum(k*abs(z)*bs**(k-1) for k,z in enumerate(f) if k)
    ans=_certificate(B,poly(B["S"],f),lf,eps0)
    ans["coefs"]=f
    return ans


def diffuse_witness(B):
    """Use the filter f(e)=1-sum(e[a]**2), nonnegative on the simplex."""
    eps0=_window(B)
    n,g=len(B["H"]),norm(B["GI"])
    F=identity(n)
    lf=Q(0)
    for J in B["Js"]:
        S=mm(J,B["GI"])
        ls=2*n*g+2*n*norm(J)*g*g
        F=add(F,scale(-1,mm(S,S)))
        lf+=ls*(2*norm(S)+ls*eps0)
    ans=_certificate(B,F,lf,eps0)
    ans["filter"]="diffuse"
    return ans

def demo():
    def p(w):
        if not w:
            return Q(1)
        return Q(1,2) if all(a!=b for a,b in zip(w,w[1:])) else Q(0)
    U=[(0,),(1,)]
    B=observable(p,(0,1),U,U,(1,2))
    return witness(B,1,[2])


def main():
    c=ArgumentParser(description=__doc__)
    c.add_argument("mode",choices=("demo","json"))
    c.add_argument("input",nargs="?")
    a=c.parse_args()
    try:
        if a.mode=="demo" and a.input is None:
            V=demo()
        elif a.mode=="json" and a.input is not None:
            with open(a.input,encoding="utf-8") as fd:
                inp=json.load(fd,parse_float=str)
            p={tuple(w):Q(v) for w,v in inp["probabilities"]}
            weights=inp.get("weights",[1]*len(inp["alphabet"]))
            B=observable(p.__getitem__,inp["alphabet"],inp["left"],inp["right"],weights)
            V=(diffuse_witness(B) if inp.get("filter")=="diffuse" else
               witness(B,inp["center"],inp["other"]))
        else:
            raise ValueError("use demo with no file or json with one file")
        print(json.dumps(V,default=str))
    except (ValueError,KeyError,OSError) as exc:
        c.error(str(exc))


if __name__=="__main__":
    main()
