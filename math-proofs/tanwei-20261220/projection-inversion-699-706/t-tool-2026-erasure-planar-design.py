"""Worst 3/4 surviving planar unit projections for at-most-two-atom W2.

Input theta in radians (physical lines) via from_angles, or e^{2i theta}
via worst_survivors. Output squared lower gain, maximizing-loss surviving
indices and a partition attaining that gain. Standard library, O(m log m)
arithmetic/comparisons for keep=3 or 4. Floating-point, not interval-certified.
Use regular_optimum for the closed-form optimum and ambiguity_diameter for
the sharp two-solution diameter under clean l2 budget and replacement errors.
"""
from dataclasses import dataclass
from math import atan2, cos, inf, isfinite, pi, sin, sqrt
from itertools import combinations


@dataclass(frozen=True)
class Survival:
    lower_gain_sq: float
    survivors: tuple
    split: tuple

    @property
    def inverse_constant(self):
        return inf if self.lower_gain_sq == 0 else 1 / sqrt(self.lower_gain_sq)


def _loss(z, idx):
    # (len(idx)-abs(sum(z[i])))/2 without subtracting nearly equal numbers.
    if len(idx) <= 1:
        return 0.0
    return sum(abs(z[i]-z[j])**2 for i,j in combinations(idx,2)) / (
        2*(len(idx)+abs(sum(z[i] for i in idx)))
    )


def worst_survivors(doubled, keep=4):
    """Individual doubled points must have modulus 1; repeats are allowed."""
    z = tuple(complex(v) for v in doubled)
    m = len(z)
    if keep not in (3,4) or m < keep:
        raise ValueError("require keep in {3,4} and at least keep points")
    if any(not isfinite(abs(v)) or abs(abs(v)-1)>1e-12 for v in z):
        raise ValueError("doubled points must have unit modulus")
    order = sorted(range(m), key=lambda i: atan2(z[i].imag,z[i].real))
    if keep == 3:
        edge = min(((order[i],order[(i+1)%m]) for i in range(m)),
                   key=lambda e: _loss(z,e))
        i = next(i for i in order if i not in edge)
        return Survival(_loss(z,edge), edge+(i,), (edge,(i,)))

    triple = min((tuple(order[(i+k)%m] for k in range(3)) for i in range(m)),
                 key=lambda a: _loss(z,a))
    i = next(i for i in order if i not in triple)
    best = Survival(_loss(z,triple), triple+(i,), (triple,(i,)))
    edges = {tuple(sorted((order[i],order[(i+d)%m])))
             for i in range(m) for d in (1,2,3)}
    edges = sorted((_loss(z,e),e) for e in edges)
    partners = edges[:12]
    for cu,(i,j) in edges:
        for cv,(k,l) in partners:
            if i not in (k,l) and j not in (k,l):
                if cu+cv < best.lower_gain_sq:
                    best = Survival(cu+cv,(i,j,k,l),((i,j),(k,l)))
                break
    return best


def from_angles(theta, keep=4):
    return worst_survivors([complex(cos(2*x),sin(2*x)) for x in theta],keep)


def regular_optimum(m,keep):
    """Return optimal inverse C for the proven design ranges, else raise."""
    if not ((keep==3 and m>=3) or (keep==4 and m>=5)):
        raise ValueError("proven for m>=3 with keep=3, m>=5 with keep=4")
    return 1/(sqrt(2*(keep-2))*sin(pi/(2*m)))


def ambiguity_diameter(doubled, erasures, replacements, eps):
    """Worst across all erased sets/data; epsilon is l2 W2, not its square."""
    if (min(erasures,replacements,eps)<0 or int(erasures)!=erasures
        or int(replacements)!=replacements or not isfinite(eps)):
        raise ValueError("nonnegative integer counts and finite nonnegative eps")
    z=tuple(doubled)
    keep=len(z)-erasures-2*replacements
    s=worst_survivors(z,int(keep))
    return inf if s.lower_gain_sq == 0 else 2*s.inverse_constant*eps


if __name__ == "__main__":
    theta=[pi*j/6 for j in range(6)]
    s=from_angles(theta,4)
    print("six lines, any four shared clean:",
          s, "sharp inverse", s.inverse_constant)
