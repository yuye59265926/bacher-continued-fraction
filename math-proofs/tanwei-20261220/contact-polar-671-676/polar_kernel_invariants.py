"""A198 exact polar volume and real L2 surface-area tensor calculators."""
from fractions import Fraction as Q

def rectangle_l2_tensor(a,b):
    """Actual polar rectangle [-a,a] x [-b,b]. Return area,tensor triple."""
    a,b=Q(a),Q(b)
    if min(a,b)<=0:
        raise ValueError("nonempty interior containing the origin required")
    return 4*a*b,(4*b/a,Q(0),4*a/b)

def polygon_l2_tensor(vertices):
    """Rational convex polygon in boundary order; area and true L2 tensor."""
    v=tuple(tuple(map(Q,z)) for z in vertices)
    if len(v)<3 or len(set(v))!=len(v) or any(len(z)!=2 for z in v):
        raise ValueError("provide boundary-ordered distinct vertices")
    nxt=v[1:]+v[:1]
    twice=sum(x*w-z*y for (x,y),(z,w) in zip(v,nxt))
    if not twice:
        raise ValueError("polygon has zero area")
    orientation=1 if twice>0 else -1
    xx=xy=yy=Q(0)
    for (x,y),(z,w) in zip(v,nxt):
        a,b=orientation*(w-y),orientation*(x-z)
        H=a*x+b*y
        if H<=0 or any(a*u+b*t>H for u,t in v):
            raise ValueError("not convex boundary order with origin in interior")
        # n=N/ell, h=(N dot vertex)/ell, face length=ell.
        xx+=a*a/H
        xy+=a*b/H
        yy+=b*b/H
    return abs(twice)/2,(xx,xy,yy)

def kernel_prefactors(n,p):
    """Return (rational multiplier, Beta args, h exponent), pure and null."""
    p=Q(p)
    if not isinstance(n,int) or n<2 or p<=1:
        raise ValueError("require n>=2 and homogeneous degree >1")
    a=n*(p-1)/p
    b=(n-1)-Q(n-2)/p
    return {"pure":(4*p**n*a,(a,Q(3,2)),a+Q(1,2)),
            "null":(4*p**(n-1)*b,(b,Q(3,2)),b+Q(1,2))}

def constant_aux_tensor_contraction(H,tensor):
    a,b,c=map(Q,H)
    x,y,z=map(Q,tensor)
    if min(a,c,x,z)<0 or a*c<b*b or x*z<y*y:
        raise ValueError("both tensors must be PSD")
    return a*x+2*b*y+c*z

if __name__=="__main__":
    assert rectangle_l2_tensor(1,1)==(4,(4,0,4))
    assert kernel_prefactors(2,4)=={"pure":(96,(Q(3,2),Q(3,2)),2),
                                   "null":(16,(1,Q(3,2)),Q(3,2))}
    print("A198 geometric tensor and Beta prefactor controls: OK")
