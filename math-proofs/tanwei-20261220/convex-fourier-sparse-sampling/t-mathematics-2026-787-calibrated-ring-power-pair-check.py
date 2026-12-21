"""Cold author replay for #787/A310. Put beside A310, run with Python 3.

No third-party dependencies. Second part reintegrates real positive supports
with Decimal, independent of the holomorphic formal Laurent coefficients.
"""
from pathlib import Path
from decimal import Decimal as D, getcontext
from functools import lru_cache
from cmath import exp
import runpy

if "calibrated_leading" not in globals():
    globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-calibrated-ring-power-pair.py"))).items()
        if not k.startswith("__")})

getcontext().prec=48
P=D("3.141592653589793238462643383279502884197169399375105820974944592")
EPS=D("1e-51")


def sc(x):
    x=x%(2*P)
    if x>P:
        x-=2*P
    if x < -P:
        x+=2*P
    s,st=x,x
    c,ct=D(1),D(1)
    w=-x*x
    i=0
    while max(abs(st),abs(ct))>EPS:
        i+=1
        st*=w/(2*i*(2*i+1))
        ct*=w/(2*i*(2*i-1))
        s+=st;c+=ct
    return s,c


@lru_cache(maxsize=20)
def prep(K,Q):
    out=[]
    for j in range(Q):
        alpha=2*P*j/Q
        s,c=sc(alpha)
        bas=[]
        for k in K:
            S,C=sc(k*alpha)
            bas.append((C,-k*S,(1-k*k)*C))
        out.append((s,c,tuple(bas)))
    return tuple(out)


def actual(shape,r,X,Q,deriv=()):
    """Independent Decimal boundary integral and analytic shape Jacobian."""
    K=tuple(sorted(shape))
    assert all(k in K for k in deriv)
    assert sum(abs((1-k*k)*shape[k]) for k in K)<1
    assert sum(abs(shape[k]) for k in K)<1
    di=tuple(K.index(k) for k in deriv)
    G=[]
    for sa,ca,B in prep(K,Q):
        h=1+sum(shape[k]*b[0] for k,b in zip(K,B))
        hp=sum(shape[k]*b[1] for k,b in zip(K,B))
        cur=1+sum(shape[k]*b[2] for k,b in zip(K,B))
        G.append((sa,ca,h,hp,cur,tuple(B[i] for i in di)))
    y=[];J=[]
    for t in X:
        S,C=sc(t)
        yr=yi=D(0)
        jr=[D(0)]*len(di);ji=[D(0)]*len(di)
        for sa,ca,h,hp,cur,B in G:
            c,s=C*ca+S*sa,S*ca-C*sa
            sn,cn=sc(r*(c*h+s*hp))
            yr+=sn*c*cur
            yi+=cn*c*cur
            for i,(b,bp,bc) in enumerate(B):
                dp=r*(c*b+s*bp)
                jr[i]+=c*(sn*bc+cn*dp*cur)
                ji[i]+=c*(cn*bc-sn*dp*cur)
        scale=1/(r*Q)**2
        y.append(scale*(yr*yr+yi*yi))
        J.append(tuple(2*scale*(yr*u+yi*v) for u,v in zip(jr,ji)))
    return y,J


def linear(A,b):
    M=[row[:]+[v] for row,v in zip(A,b)]
    for i in range(len(M)):
        d=M[i][i]
        assert d
        M[i]=[v/d for v in M[i]]
        for j in range(len(M)):
            if i!=j:
                d=M[j][i]
                M[j]=[v-d*w for v,w in zip(M[j],M[i])]
    return [row[-1] for row in M]


def mean_product(A,B):
    return sum(a*b for a,b in zip(A,B))/len(A)


def fit_and_check(m,j,r,t,n=11,Q=144):
    # Opposite signs in low projection are forbidden analytically by mirror
    # symmetry; solve only cosine terms to match the disk. t is cos amplitude.
    X=[P*k/(m*n) for k in range(n)]
    E=tuple(2*m*k for k in range(j+1))
    bas=[tuple(sc(k*x)[1] for x in X) for k in E]
    disk,_=actual({},r,[0],Q)
    disk=disk[0]
    a={m:t,**{k:D(0) for k in E}}
    for turn in range(10):
        y,A=actual(a,r,X,Q,E)
        dy=[w-disk for w in y]
        e=[mean_product(b,dy) for b in bas]
        if max(map(abs,e)) < D("1e-29"):
            break
        M=[[mean_product(b,tuple(row[k] for row in A))
            for k in range(len(E))] for b in bas]
        for k,v in zip(E,linear(M,e)):
            a[k]-=v
    else:
        raise AssertionError("actual calibration did not converge")
    # Use new grid and increased integration order for the actual replay.
    n=19
    X=[P*k/(m*n) for k in range(n)]
    p=j+1
    X2=[x+P/(m*p) for x in X]
    yf,_=actual(a,r,X+X2,192)
    old=yf[:n];rot=yf[n:]
    assert max(abs(mean_product([sc(k*x)[1] for x in X],[v-disk for v in old]))
               for k in E)<D("1e-28")
    leading=calibrated_leading(m,j,float(r))["leading"]
    for k,coeff in zip((p,p+1),leading):
        obs=mean_product([sc(2*m*k*x)[1] for x in X],old)
        target=D(str(coeff))*(t/2)**(2*k)
        assert D(".6")<obs/target<D("1.15"), (m,j,k,obs,target)
    delta=max(abs(a-b) for a,b in zip(old,rot))
    assert delta > D("1e-24")
    return delta


def run():
    ntests=0
    for m in (3,5,7,9):
        for j in range(1,6):
            degrees,vals=dark_limit(m,j)
            assert vals[0]>0 and vals[1]!=0
            for delta in (-.00001,.00001):
                d=calibrated_leading(m,j,dark_root()+delta)
                for deg,b,c in zip(degrees,vals,d["leading"]):
                    assert abs(c*d["a"]**deg/b-1)<.001, (m,j,delta,deg)
                for k in range(1,j+1):
                    n=2*k
                    terms=sum(abs(d["Y"][i]*d["Y"][n-i]) for i in range(n+1))
                    assert abs(d["I"][n])<1e-12*terms
                for s in range(1,len(d["I"]),2):
                    terms=sum(abs(d["Y"][i]*d["Y"][s-i]) for i in range(s+1))
                    assert abs(d["I"][s])<=1e-12*terms
                ntests+=1
    for j in range(1,8):
        degree,angles=degree_and_angles(3,j)
        assert degree==2*j+4 and len(angles)==degree+1
        p=j+1
        vals=calibrated_leading(3,j,3.8)["leading"]
        z=.001*exp(.311j)
        z2=z*exp(1j*float(P)/p)
        A=(vals[0]*z**(2*p),vals[1]*z**(2*p+2))
        B=(vals[0]*z2**(2*p),vals[1]*z2**(2*p+2))
        assert abs(A[0]/B[0]-1)<1e-13
        assert abs(A[1]/B[1]-1)>1/p
        estimate=from_leading_pair(j,vals,A)
        assert min(abs(estimate-z),abs(estimate+z))<1e-15
    ds=[]
    for j,r,s,t in [(1,D("3.57"),D(".009"),D(".006")),
                    (2,D("3.30"),D(".004"),D(".003"))]:
        b=fit_and_check(3,j,r,s)
        c=fit_and_check(3,j,r,t)
        ratio=(b/c)/(s/t)**(2*j+4)
        assert D(".80")<ratio<D("1.14"), (j,ratio,b,c)
        ds.append((2*j+4,float(b),float(c),float(ratio)))
    print(f"PASS #787/A310: {ntests} two-side scaled Laurent tests, "
          "7 multidegree phase controls, 4 actual Decimal body pairs.")
    print("Order, actual differences at two amplitudes, scaled ratio:",ds)

if __name__=="__main__":
    run()
