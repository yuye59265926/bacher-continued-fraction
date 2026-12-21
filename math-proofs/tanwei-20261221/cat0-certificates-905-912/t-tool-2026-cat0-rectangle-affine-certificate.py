"""A430: rational rectangle inversion and CAT(0) perturbation certificate.

All input cross/within matrices use diameter-two squared-distance units.
The matrix certificate requires the supplied rectangle lower tests and
near-uniform population weights; it does not recognize CAT(0) spaces.
"""
from fractions import Fraction as F
from itertools import combinations,product
from math import isqrt


def shift_distinct_pairs(weights):
    """Fractional distinct-endpoint coupling with desired endpoint masses.

    Weights sum to one, each at most 1/2. The output is an unordered pair
    law integrating the half-turn of adjacent intervals on a unit circle.
    Zero weights are permitted.
    """
    a=list(map(F,weights))
    if not a or sum(a)!=1 or min(a)<0 or max(a)>F(1,2):
        raise ValueError("probability weights must be between zero and one half")
    t=[F(0)]
    for x in a:
        t.append(t[-1]+x)
    P={(i,j):F(0) for i,j in combinations(range(len(a)),2)}
    for i,j in product(range(len(a)),repeat=2):
        db=F(0)
        for h in (F(-1,2),F(1,2)):
            db+=max(F(0),min(t[i+1],t[j+1]+h)-max(t[i],t[j]+h))
        if i==j:
            if db:
                raise ArithmeticError("half-turn hit a repeated label")
        else:
            P[min(i,j),max(i,j)]+=db
    assert sum(P.values())==1
    return P


def padded_pairs(weights):
    """Half uniform pair law plus half half-turn law; marginal degree 2*w."""
    w=list(map(F,weights))
    p=len(w)
    if p<3 or sum(w)!=1:
        raise ValueError("at least three labels and total weight one")
    res=shift_distinct_pairs([2*x-F(1,p) for x in w])
    return {e:F(1,p*(p-1))+a/2 for e,a in res.items()}


def rectangle_sums(E):
    """Dictionary of all sums indexed by an unordered row and column pair."""
    p,q=len(E),len(E[0])
    if any(len(row)!=q for row in E):
        raise ValueError("ragged matrix")
    return {(i,k,j,l):sum(F(E[a][b]) for a,b in product((i,k),(j,l)))
            for i,k in combinations(range(p),2) for j,l in combinations(range(q),2)}


def triple_invert(blocks,rows,cols):
    """Recover the first row/column cell in two ordered 3-label lists."""
    i,k,a=rows
    j,l,b=cols
    if len({i,k,a})!=3 or len({j,l,b})!=3:
        raise ValueError("need two triples of distinct labels")
    ans=F(0)
    for I,s in (((i,k),1),((i,a),1),((k,a),-1)):
        for J,t in (((j,l),1),((j,b),1),((l,b),-1)):
            key=(*sorted(I),*sorted(J))
            ans+=s*t*blocks[key]
    return ans/4


def rectangle_audit(cross2,left_weights,right_weights,lower_loss,level=2):
    """Certify weighted L1 central deviations using rectangle lower bounds.

    Inputs: cross squared table, the two probability laws, nonnegative
    lower_loss with each centered rectangle sum >= -lower_loss, chosen
    squared-distance level. Checks all rectangles and returns rational
    audit terms. No existence of ambient geometry inferred.
    """
    w,v=list(map(F,left_weights)),list(map(F,right_weights))
    level,k=F(level),F(lower_loss)
    if k<0 or len(cross2)!=len(w) or any(len(row)!=len(v) for row in cross2):
        raise ValueError("shape or nonnegative lower-loss check")
    P,Q=padded_pairs(w),padded_pairs(v)
    E=[[F(d)-level for d in row] for row in cross2]
    S=rectangle_sums(E)
    if min(S.values()) < -k:
        raise ValueError("claimed rectangle lower bound fails")
    pre=sum(P[i,a]*Q[j,b]*(S[i,a,j,b]+k) for i,a,j,b in S)
    cross_mean=sum(w[i]*v[j]*E[i][j] for i,j in product(range(len(w)),range(len(v))))
    assert pre==4*cross_mean+k
    uniform_block=F(sum(abs(s) for s in S.values()),len(S))
    uniform_cell=sum(abs(x) for row in E for x in row)/(len(w)*len(v))
    density=(len(w)*max(w))*(len(v)*max(v))
    bound=density*F(9,4)*(4*pre+k)
    actual=sum(w[i]*v[j]*abs(E[i][j]) for i,j in product(range(len(w)),range(len(v))))
    assert uniform_block<=4*pre+k and uniform_cell<=F(9,4)*uniform_block
    assert actual<=bound
    return {"bound":bound,"actual":actual,"uniform_block":uniform_block,
            "cross_mean":cross_mean,"padded_nonnegative_mean":pre}


def affine_coefficients(m,g2,g4):
    """Normalized constant and slope in lambda for perturbation lambda*g(d²)."""
    if m<6:
        raise ValueError("affine cone theorem here needs m>=6")
    h=F(m,(m*m)//4)
    return 4/h-4,((2-h)*F(g4)-2*F(g2))/h


def window_radius(m,H):
    """Radius in lambda for supplied max(supnorm, two anchored Lipschitz caps)."""
    H=F(H)
    if m<6 or H<=0:
        raise ValueError("m>=6 and a positive cap required")
    return 1/(250000*m**3*H)


def sqrt_box(x,bits=60):
    x=F(x)
    if x<0 or bits<1:
        raise ValueError("need nonnegative rational squared input, positive bits")
    p=x.numerator<<(2*bits)
    u=isqrt(p//x.denominator)
    a=F(u,1<<bits)
    return (a,a) if u*u*x.denominator==p else (a,F(u+1,1<<bits))


def product_padding_box(p,q,u,v,c,bits=60):
    """True two-star CAT(0) table lower/upper on its needed normalized pad.

    All lengths supplied in units where max(u,v)=1 (p,q both >=2).
    Here the full zero-sum form reduces to the block-constant direction,
    since within-group fluctuation eigenvalues are strictly negative.
    """
    u,v,c=map(F,(u,v,c))
    if min(p,q)<2 or min(u,v)<=0 or max(u,v)!=1 or c<0:
        raise ValueError("two positive star radii normalized to maximum one")
    a,b=sqrt_box(u*u+v*v,bits)
    U=4*u*u+4*c*u
    V=4*v*v+4*c*v
    q0=(1-F(1,p))*U+(1-F(1,q))*V-2*(u*u+v*v)
    h=F(1,p)+F(1,q)
    return max(F(0),(q0-4*c*b)/h), max(F(0),(q0-4*c*a)/h)
