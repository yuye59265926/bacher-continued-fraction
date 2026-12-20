"""A191. Exact pure/mixed/aux shell density for #668."""
from fractions import Fraction as Q
from itertools import combinations

def _matrix(m):
    """Store a symmetric 2x2 matrix as (m00,m01,m11)."""
    try:
        a,b,c=map(Q,m)
    except Exception as e:
        raise ValueError("need a symmetric triple (diag0,offdiag,diag1)") from e
    if a<0 or c<0 or a*c<b*b:
        raise ValueError("matrix is not PSD")
    return a,b,c

def _sub(a,b):
    return tuple(x-y for x,y in zip(a,b))
def _scale(a,b):
    return tuple(a*x for x in b)

def _md(P,Qm):
    a,b,c=P
    d,e,f=Qm
    return (a*f+c*d-2*b*e)/2

def psd_mixed2(A,B):
    return _md(_matrix(A),_matrix(B))

def _mdpoly(A,B):
    a,x=A
    b,y=B
    return (_md(a,b),_md(a,y)+_md(x,b),_md(x,y))

def _product_integral(a,b):
    return sum(x*y/Q(i+j+1) for i,x in enumerate(a) for j,y in enumerate(b))

def shell_density_parts(K,aux_angles,shell_traces,aux_traces,lo=0,hi=1):
    """True five-color shell density in dy dS coordinates.

    K is the real 2D shell shape operator; aux_angles are the two real
    restricted angle Hessians. shell_traces consists of three pairs of
    trace PSD Hessians at lo,hi. aux_traces is two actual trace Hessians.
    The function does not infer their geometric validity or angular location.
    """
    lo,hi=Q(lo),Q(hi)
    if not 0<=lo<hi:
        raise ValueError("require 0 <= lo < hi")
    K=_matrix(K)
    C=tuple(_matrix(z) for z in aux_angles)
    Z=tuple((_matrix(a),_matrix(b)) for a,b in shell_traces)
    V=tuple(_matrix(z) for z in aux_traces)
    if len(C)!=2 or len(Z)!=3 or len(V)!=2:
        raise ValueError("need three shell and two auxiliary slots")
    L=hi-lo
    nil=(Q(0),)*3
    angle=(_scale(lo,K),_scale(L,K))
    A=(angle,)*3+tuple((z,nil) for z in C)
    B=tuple((a,_sub(b,a)) for a,b in Z)+tuple((z,nil) for z in V)
    out=[Q(0),Q(0),Q(0)]
    for edge in range(3):
        remaining=set(range(5))-{edge}
        for i,j in combinations(sorted(remaining),2):
            l,h=sorted(remaining-{i,j})
            cls=int(i>=3)+int(j>=3)
            out[cls]+=L*_product_integral(_mdpoly(A[i],A[j]),_mdpoly(B[l],B[h]))/30
    return dict(zip(("gaussian","mixed","auxiliary","total"),out+[sum(out)]))

if __name__=="__main__":
    K=(1,0,0)
    C=((0,0,1),(0,0,1))
    T=(((1,0,1),(2,0,0)),)*3
    U=((1,0,1),(1,0,1))
    assert shell_density_parts(K,C,T,U)==dict(gaussian=0,mixed=Q(1,10),auxiliary=0,total=Q(1,10))
    print("A191 genuine mixed-only cylinder control: OK")
