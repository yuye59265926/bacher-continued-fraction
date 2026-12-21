"""A308: exact rational cutoff certificates for planar two-ring jet data.
Angles are RMS sampled, or data errors are continuous normalized L2.
No floating Bessel evaluations, no inversion algorithm, standard library.
"""
from fractions import Fraction as F
from math import factorial,isqrt


def power2(k):
    return F(1<<k) if k>=0 else F(1,1<<(-k))


def sqrt_up(q,bits=60):
    q=F(q)
    if q<0 or bits<1:
        raise ValueError("nonnegative q and positive bits required")
    if not q:
        return F(0)
    k=q.numerator.bit_length()-q.denominator.bit_length()
    if q<power2(k):
        k-=1
    step=power2(k//2-bits)
    z=q/(step*step)
    r=isqrt(z.numerator//z.denominator)
    return step*(r if r*r==z else r+1)


def j1_bracket(x,terms=25):
    """Enclose J_1 at rational x in [0,4] via decreasing alternating tail."""
    x=F(x)
    if not 0<=x<=4 or terms<3:
        raise ValueError("range")
    t=x/2;u=t
    for i in range(1,terms):
        t*=-(x*x/4)/(i*(i+1))
        u+=t
    nxt=t*(-x*x/4)/(terms*(terms+1))
    return min(u,u+nxt),max(u,u+nxt)


def dark_bracket():
    a,b=F(19,5),F(39,10)
    assert j1_bracket(a)[0]>0>j1_bracket(b)[1]
    return a,b   # first-root claim also uses zero spacing, see the proof


def grid_sizes(H):
    if H<3:
        raise ValueError("orders >=3")
    return 2*(H//2)+1,2*H+1


def certificate(N,H,M,s,delta1,delta2,from_grid=False):
    """Upper rational bound between two admitted H^s velocities, mod reflection.
    N = retained harmonic cutoff, H >= N = cutoff used after smoothing.
    delta1,delta2 are pairwise errors of normalized jets D1 and D2.
    If from_grid, provide on the two grids of exactly grid_sizes(H) directions,
    equally spaced over [0,pi); returned bound includes sampling tails.
    """
    M,s,d1,d2=map(F,(M,s,delta1,delta2))
    if not 3<=N<=H or M<0 or s<=0 or min(d1,d2)<0:
        raise ValueError("need H>=N>=3, M>=0, s>0, nonnegative errors")
    d_tail=F(2**(H+1),factorial(H+1))
    b_tail=F(1,(2**(H+1))*factorial(H+1))
    if from_grid:
        d1+=8*M*b_tail
        d2+=32*M*M*d_tail
    square=d2+F(8,3)*M*4**H*d1+16*M*M*d_tail
    # Conservative rational upper for (N+1)^(-s): one dyadic bin.
    mantissa=(N+1).bit_length()-1
    tail=2*M*power2(-(s*mantissa).__floor__())
    even=F(4,3)*2**N*factorial(N)*d1
    oddN=N if N%2 else N-1
    oddH=H if H%2 else H-1
    dark_inverse=25*factorial(oddN)*F(10,19)**oddN
    odd=dark_inverse*2**oddH*sqrt_up(square)
    return {"upper":min(2*M,tail+even+odd),"raw_upper":tail+even+odd,
            "tail":tail,"even":even,"odd":odd,"square_error":square,
            "old_cutoff":N,"smoothed_cutoff":H,
            "light_grid":grid_sizes(H)[0],"dark_grid":grid_sizes(H)[1]}


def choose_cutoffs(M,s,delta1,delta2,N_max=120,from_grid=False,
                   factors=(3,4,5),grid_budget=None):
    """Minimize the proved bound over the searched pairs, no optimality claim.
    Optional budget (light_max,dark_max); actual grids use returned sizes.
    """
    out=None
    for N in range(3,N_max+1):
        for a in factors:
            H=a*N
            g=grid_sizes(H)
            if grid_budget is not None and any(x>y for x,y in zip(g,grid_budget)):
                continue
            row=certificate(N,H,M,s,delta1,delta2,from_grid)
            if out is None or row["raw_upper"]<out["raw_upper"]:
                out=row
    if out is None:
        raise ValueError("no tested cutoff meets the supplied grid budget")
    return out


def invisible_band(m):
    """Given m dark angles, some nonzero odd probe of degree <= N hides exactly.
    Returns the dimension certificate, not a computed null vector.
    """
    if not isinstance(m,int) or m<0:
        raise ValueError("nonnegative integer angle count")
    N=m+2 if m%2 else m+3
    return {"degree":N,"real_unknowns":N-1,"dark_angles":m}


def uniform_grid_invisible(m):
    """Sine coefficients of an exact nonzero *smoothed* dark-null signal.
    Frequencies are odd >=3, invert nonzero J_k(r*) to obtain the velocity.
    """
    if not isinstance(m,int) or m<1:
        raise ValueError("positive angle count required")
    if m%2:
        return {max(3,m):1}
    if m in (2,4):
        return {3:1,5:1}
    return {m-3:1,m+3:1}
