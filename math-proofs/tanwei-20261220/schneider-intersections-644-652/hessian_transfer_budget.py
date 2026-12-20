"""A168: mixed Hessian transfer budgets, exact rational arithmetic.

Slope BOX side lengths and uniform errors are promised input bounds.
Routes from the model tuple to the target tuple with the smallest
certifiable telescoping sum under this boxing. Dependency: A167.
"""
from fractions import Fraction as Q
from math import factorial
from cap_gauge_certificate import permanent


def best_box_route(model_width, target_width, affine_errors, inner, outer, slope_radius):
    """Exact box bound and optimal replacement order in O(d 2^d) transitions.

    In each transition its mixed box volume is computed by a permanent;
    dimension d controls that inner cost. Ratings are sufficient bounds,
    not inferred from point samples.
    """
    n=len(affine_errors)
    err=list(map(Q,affine_errors))
    r,R,S=map(Q,(inner,outer,slope_radius))
    if n<1 or not 0<=r<R<S or any(e<0 for e in err):
        raise ValueError("need 0<=inner<outer<slope_radius and nonnegative errors")
    def normalize(rows):
        a=[list(map(Q,t)) for t in rows]
        if len(a)!=n or any(len(row)!=n or any(v<0 for v in row) for row in a):
            raise ValueError("need d d-dimensional slope boxes")
        return a
    g,f=map(normalize,(model_width,target_width))
    dp=[None]*(1<<n)
    dp[0]=Q(0)
    before=[None]*(1<<n)
    moved=[None]*(1<<n)
    for mask in range((1<<n)-1):
        if dp[mask] is None:
            continue
        for i in range(n):
            bit=1<<i
            if mask&bit:
                continue
            bodies=[[2*S]*n]+[f[j] if mask>>j&1 else g[j]
                               for j in range(n) if j!=i]
            cost=err[i]*permanent(bodies)/factorial(n)
            M=mask|bit
            val=dp[mask]+cost
            if dp[M] is None or val<dp[M]:
                dp[M]=val
                before[M]=mask
                moved[M]=i
    order=[]
    mask=(1<<n)-1
    while mask:
        order.append(moved[mask])
        mask=before[mask]
    total=dp[-1]
    return {"order":tuple(reversed(order)),"mixed_budget":total,
            "mass_error_upper":6*total/(R-r)**2}


def binary_margin(lower, lower_exp, upper, upper_exp):
    """Exact test lower*2^(-lower_exp) > upper*2^(-upper_exp).

    Does not allocate enormous integers just to represent exponents.
    """
    l,u=Q(lower),Q(upper)
    if l<0 or u<0 or not isinstance(lower_exp,int) or not isinstance(upper_exp,int):
        raise ValueError("nonnegative rational coefficients and integer exponents")
    if not l or not u:
        return bool(l and not u)
    a=l.numerator*u.denominator
    b=u.numerator*l.denominator
    e=lower_exp-upper_exp
    if e>=0:
        x,y=a.bit_length(),b.bit_length()+e
        return x>y if x!=y else a>(b<<e)
    e=-e
    x,y=a.bit_length()+e,b.bit_length()
    return x>y if x!=y else (a<<e)>b


if __name__=="__main__":
    r=best_box_route([[1,0],[0,1]],[[1,0],[0,1]],[1,0],1,2,3)
    assert r["mass_error_upper"]==18
    assert binary_margin(1,10**12,2,10**12+10)
    print("A168 minimal example OK")

