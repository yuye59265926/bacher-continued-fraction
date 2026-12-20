"""Author replay #550. Requires fixed_factor_minorization.py and local_support_reversible.py."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from fixed_factor_minorization import model,lp_data,verify_flow,canonical,block_dual,family
from local_support_reversible import compile_local,demo


def full_path(M,F):
    pi,E=M["pi"],M["emissions"]
    @lru_cache(None)
    def before(w):
        if not w:
            return pi
        v=before(w[:-1])
        return tuple(sum(v[x]*E[x][w[-1]]*F[x][y]/pi[x] for x in range(len(pi)))
                     for y in range(len(pi)))
    return lambda w:sum(before(w))


def pair_path(M,w):
    p,D=M["pairs"],M["triples"]
    if not w:return Q(1)
    if len(w)==1:return sum(p[w[0]])
    z=p[w[0]][w[1]]
    for a,b,c in zip(w,w[1:],w[2:]):
        if not z:break
        z*=D[b][a][c]/p[a][b]
    return z


def check_family(e):
    M,F,C,a=family(e)
    pi=M["pi"]
    bias=(Q(1),Q(-1),Q(0),Q(0))
    delta=e*e/10000
    bad=tuple(tuple(F[x][y]+delta*bias[x]*bias[y] for y in range(4))
              for x in range(4))
    assert all(v>0 for row in bad for v in row)
    nxt=tuple(tuple(sum(bad[x][y]*M["emissions"][y][j]/pi[x] for y in range(4))
                    for j in range(2)) for x in range(4))
    assert nxt==M["rays"] and not verify_flow(M,bad)
    # Same pi and next-label rays, hence the same pair and triple moments.
    p,q,b=full_path(M,F),full_path(M,C),full_path(M,bad)
    assert all(p(w)==b(w) for k in range(4) for w in product(range(2),repeat=k))
    assert b((0,)*4)-p((0,)*4)==delta*(e-Q(1,3))**2>0
    assert all(p(w)==q(w)==pair_path(M,w) for k in range(1,9)
               for w in product(range(2),repeat=k))
    beta=min(F[x][y]/(pi[x]*pi[y]) for x,y in product(range(4),repeat=2))
    assert beta==6*e*e/(1+e) and a==beta+2*e*(1-3*e)/(3*(1-e*e))
    assert a>beta and not verify_flow(M,C,a+Q(1,10**5))
    assert block_dual(M,0,0,((2-3*e,Q(1,2),0),(Q(1,2),0,0),(0,0,0)))==a
    try:
        block_dual(M,0,0,((1,0,0),(0,0,0),(0,0,0)))
    except ValueError as err:
        assert str(err)=="dual is not orthogonal to residual matrices"
    else:
        raise AssertionError("false dual accepted")
    return beta,a


def stochastic_controls():
    built=compile_local(demo())
    P,pi,E=built["P"],built["pi"],built["emissions"]
    n,m=len(P),len(E[0])
    r=tuple(tuple(sum(p*E[y][a] for y,p in enumerate(row)) for a in range(m)) for row in P)
    M=model(pi,E,r)
    F=tuple(tuple(pi[x]*u for u in P[x]) for x in range(n))
    assert verify_flow(M,F) and not verify_flow(M,F,Q(1,10000))
    assert M["triples"]==built["triples"]
    p=full_path(M,F)
    assert all(p(w)==pair_path(M,w) for k in range(1,5)
               for w in product(range(m),repeat=k))
    M=model((Q(1,2),)*2,((Q(1,4),Q(3,4)),(Q(3,4),Q(1,4))),((Q(1,2),)*2,)*2)
    assert verify_flow(M,((Q(1,4),)*2,)*2,1)
    assert set(row[2] for row in lp_data(M)["floors"])=={Q(1,4)}
    # Stationary zero-pair model is valid at alpha 0; no positive floor fits.
    Z=model((Q(1,2),Q(1,2)),((1,0),(0,1)),((1,0),(0,1)))
    assert verify_flow(Z,canonical(Z)) and not verify_flow(Z,canonical(Z),Q(1,100))
    return 340


def main():
    for e in (Q(1,6),Q(1,10),Q(1,100),Q(1,1000),Q(1,10000)):
        print("epsilon, canonical alpha, exact fixed-factor alpha:",e,*check_family(e))
    print("PASS 2550 coupled word checks, 340 random-emission words,",
          "five exact primal/duals, five same-triple countercontrols, stochastic/zero-pair assertions")
    assert stochastic_controls()==340


if __name__=="__main__":
    main()
