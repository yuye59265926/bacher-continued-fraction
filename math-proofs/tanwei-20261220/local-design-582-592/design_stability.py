"""Robust near-saturated weighted design certificates (#584).

Standard library. The bounds treat relative discrepancies on empty, singleton
and pair inputs; optional triples force tuple coverage. No projective-plane
existence algorithm, sampling promise, or floating-point spectral test.
"""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb,prod,isqrt


def thresholds(m,r,B=None):
    if type(m)!=int or type(r)!=int or not 4<=r<=m-2:
        raise ValueError("need integer 4<=r<=m-2")
    k=m-r
    H1=F(k,m)
    H2=F(k*(k-1),m*(m-1))
    beta=H2
    alpha=H1-H2
    L=3*k*k+k+F(k*k,m)
    beta_old=F(r*(r-1),m*(m-1))
    B=beta_old if B is None else F(B)
    if B<=0:
        raise ValueError("need positive cubic excess")
    H3=1-3*F(r,m)+3*beta_old+B
    if H3<=0:
        raise ValueError("sampled cubic value must be positive")
    snap=alpha/(8*k*L)
    tuple_tol=B/(1+3*H1+3*H2+H3)
    x=m*beta
    resid=x-x.numerator//x.denominator
    nonintegral=(alpha*min(resid,1-resid)/(4*k*L)) if resid else None
    return {"k":k,"H":(F(1),H1,H2,H3),"alpha":alpha,"beta":beta,"L":L,
            "intersection":x,"snap":snap,"tuple_tol":tuple_tol,
            "nonintegral":nonintegral}


def audit(m,r,tables,delta,B=None,triples=True):
    """Check small masks of nonnegative local tables and structural certificate.

    tables maps supports S to dictionaries {local_ones: value}. Unlisted
    small masks are zero; masks >3 are not needed for the audit. The audit
    only concerns the submitted cover, not data without a cover witness.
    """
    theta=thresholds(m,r,B)
    delta=F(delta)
    if delta<0 or delta>theta["snap"] or (triples and delta>=theta["tuple_tol"]):
        raise ValueError("outside certified tolerance")
    a={}
    for S,f in tables.items():
        S=tuple(sorted(S))
        if len(S)>r or len(set(S))!=len(S) or not set(S)<=set(range(m)):
            raise ValueError("invalid support")
        if S in a:
            raise ValueError("duplicate support")
        u={tuple(sorted(J)):F(x) for J,x in f.items()}
        if any(x<0 or not set(J)<=set(S) for J,x in u.items()):
            raise ValueError("invalid or negative mask entry")
        a[S]=u
    H=theta["H"]
    largest=3 if triples else 2
    errs=[]
    for d in range(largest+1):
        e=F(0)
        for J in combinations(range(m),d):
            v=set(J)
            got=sum(f.get(tuple(i for i in S if i in v),F(0)) for S,f in a.items())
            e=max(e,abs(got/H[d]-1))
        if e>delta:
            raise ValueError(f"face size {d} outside target tolerance")
        errs.append(e)
    big=[S for S in a if len(S)==r and a[S].get((),F(0))>0]
    if len(big)>m:
        raise ValueError("the saturated rank certificate requires at most m large supports")
    if len(big)!=m:
        raise ArithmeticError("rank contradiction")
    v=set(range(m))
    comps=tuple(tuple(sorted(v-set(S))) for S in sorted(big))
    if (theta["intersection"].denominator==1 and
        any(len(set(S).intersection(T))!=theta["intersection"] for S,T in combinations(comps,2))):
        raise ArithmeticError("integer snap contradiction")
    if triples and any(not any(set(J)<=set(S) for S in a)
                       for J in combinations(range(m),3)):
        raise ArithmeticError("missing triple")
    weights=tuple(a[S][()] for S in sorted(big))
    target_weight=F(1,m)
    gram=[[sum(w for S,w in zip(comps,weights) if i in S and j in S)
           for j in range(m)] for i in range(m)]
    rows=max(sum(abs(z-theta["H"][1 if i==j else 2]) for j,z in enumerate(row))
             for i,row in enumerate(gram))
    # This row norm is a reproducible bound on the spectral deviation.
    return {"complements":comps,"weights":weights,"face_errors":tuple(errs),
            "gram_row_error":rows,"target_weight":target_weight}


def triple_price(S,p):
    return prod(p[i] for i in S)


def fano_one_state_gap():
    """Exact constants for the #583 prime instance (baseline cost already certified)."""
    m,r=7,4
    ps=(1009,1013,1019,1021,1031,1033,1039)
    lines=((0,1,6),(0,2,5),(0,3,4),(1,2,4),(1,3,5),(2,3,6),(4,5,6))
    blocks=[tuple(i for i in range(7) if i not in J) for J in lines]
    C=sum(triple_price(J,ps) for J in lines+tuple(blocks))
    th=thresholds(m,r)
    e=F(1,3000)
    # at C states: deterministic recurrent-cycle comparison and weight >=1/(2m)
    assert e<=th["snap"] and e<th["tuple_tol"] and 2*th["k"]*e<F(1,4*m)
    cut=min(8*prod(ps[:4]),prod(ps[:5]))
    assert C<cut
    return C,C+1,1-F(1,2*C),e,th


def main():
    C,N,R,e,T=fano_one_state_gap()
    print("exclude relative error <=",e,"at budget",C)
    print("exact law at budget",N,"R",R)
    print("Gram snap radius",T["snap"],"triple radius",T["tuple_tol"])

if __name__=="__main__":
    main()
