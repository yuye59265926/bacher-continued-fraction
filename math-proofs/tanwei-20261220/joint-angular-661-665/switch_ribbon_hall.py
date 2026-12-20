"""A184: exact joint ribbon integration and separable trace Hall certificates."""
from fractions import Fraction as Q
from itertools import product
from math import factorial

def quadratic_ribbon_volume(width, left_x, right_y, planar_jacobian, vertical_width):
    """Integrate (left_x+z)(right_y+width-z), z in [0,width], times two factors.

    Use only for an actually established true slope ribbon with these
    parameters. Does not reconstruct its joint law from marginal data.
    """
    w,x,y,j,h = map(Q,(width,left_x,right_y,planar_jacobian,vertical_width))
    if any(a<0 for a in (w,x,y,j,h)):
        raise ValueError("width, slope magnitudes and factors must be nonnegative")
    return j*h*(w*x*y+w*w*(x+y)/2+w**3/6)

def mixed_monomial(n, value, normalized=True):
    """Extract the multilinear coefficient from a homogeneous degree n polynomial."""
    if n<=0:
        raise ValueError("positive arity is required")
    c=sum((-1)**(n-sum(e))*Q(value(e)) for e in product((0,1),repeat=n))
    return c/factorial(n) if normalized else c

def robust_face_hall(faces):
    """Worst-case matching in an entire product of nonnegative coefficient faces.

    Supply all vertices of each coefficient polytope (or a list known to
    contain a witness for every achievable zero-set). Returns the first
    failing coordinate subset and an exact row choice, or a positive proof
    by exhaustive subsets. Finite samples of an unknown curved face do
    not certify this result for the full face.
    """
    faces=tuple(tuple(tuple(Q(x) for x in row) for row in F) for F in faces)
    n=len(faces)
    if not n or any(not F for F in faces):
        raise ValueError("supply a nonempty face for every row")
    if any(len(r)!=n or any(x<0 for x in r) for F in faces for r in F):
        raise ValueError("require n slots, n columns, nonnegative entries")
    masks=tuple(tuple(sum((x>0)<<i for i,x in enumerate(row)) for row in F) for F in faces)
    for C in range(1<<n):
        choices=tuple(next((i for i,x in enumerate(F) if not x&~C),None) for F in masks)
        hit=tuple(j for j,i in enumerate(choices) if i is not None)
        if len(hit)>C.bit_count():
            return {"passes":False,
                    "columns":tuple(i for i in range(n) if (C>>i)&1),
                    "slots":hit,
                    "chosen_vertices":tuple(choices[j] for j in hit)}
    return {"passes":True}

if __name__=="__main__":
    diag=((1,0),(0,1))
    assert not robust_face_hall((diag,diag))["passes"]
    assert robust_face_hall((((1,0),),((0,1),)))["passes"]
    assert quadratic_ribbon_volume(1,0,0,1,1)==Q(1,6)
    print("A184 complete-face and ribbon minimal controls: OK")
