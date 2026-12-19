"""Exact author replay for #525; import bounded_face_regression.py beside it."""
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from bounded_face_regression import compile_polyhedron, demo, fit_certificate


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def check_face(data,i,mix):
    # Compute both the linear exposed set and the quadratic first-order
    # comparisons directly at every vertex and recession generator.
    B,h,V,R=data['matrix'],data['rhs'],data['vertices'],data['rays']
    F=data['bounded_faces'][i]
    c=fit_certificate(data,i,mix)
    x,w,cc=c['point'],c['weights'],c['linear_coefficients']
    s=[dot(a,x)-b+1 for a,b in zip(B,h)]
    assert all(ri>=1 for ri in s)
    assert all(v>0 for v in w)
    assert tuple(x*y for x,y in zip(w,s))==cc
    u=tuple(dot(col,cc) for col in zip(*B))
    g=[dot(u,v) for v in V]
    assert tuple(i for i,t in enumerate(g) if t==min(g))==F['vertices']
    assert dot(u,x)==min(g)
    assert all(dot(u,r)>0 for r in R)
    def f(y): return sum(wi*(dot(a,y)-b+1)**2 for wi,a,b in zip(w,B,h))/2
    assert all(f(x)<f(v) for v in V if x!=v)
    return True


def main():
    d=demo()
    V=d['vertices']
    tagged={tuple(i for i,(row,h) in enumerate(zip(d['matrix'],d['rhs'])) if dot(row,v)==h):v
            for v in V}
    expect={(0,1,4):(-1,Q(3,2),0),(0,2,4):(Q(-1,2),Q(1,2),0),
            (0,2,5):(Q(1,2),Q(-1,2),0),(0,3,5):(Q(3,2),-1,0),
            (1,2,4):(Q(-3,2),1,Q(-3,2)),(2,3,5):(1,Q(-3,2),Q(-3,2))}
    assert tagged==expect
    dims=[sum(F['dimension']==k for F in d['bounded_faces']) for k in range(4)]
    assert dims==[6,7,2,0]
    maximal=[F for F in d['bounded_faces'] if not any(set(F['vertices'])<set(G['vertices'])
             for G in d['bounded_faces'])]
    triangles=[F for F in maximal if F['dimension']==2]
    bridge=next(F for F in maximal if F['dimension']==1)
    assert len(maximal)==3 and len(triangles)==2
    assert set(triangles[0]['vertices']).isdisjoint(triangles[1]['vertices'])
    assert {V[j] for j in bridge['vertices']}=={expect[(0,2,4)],expect[(0,2,5)]}
    assert all(len(set(F['vertices'])&set(bridge['vertices']))==1 for F in triangles)

    rng=Random(525)
    cases=[d,
           compile_polyhedron([[1]],[0]),
           compile_polyhedron([[1],[-1]],[0,-1]),
           compile_polyhedron([[1,0],[-1,0],[0,1],[1,1]],[0,0,0,0])]
    # Random feasible pointed H-systems, some with no rays and some with
    # lower-dimensional intersections. x0 and nonnegative slacks build in feasibility.
    for _ in range(64):
        q=rng.randrange(1,4)
        b=[[int(i==j) for j in range(q)] for i in range(q)]
        b += [[rng.randrange(-2,3) for _ in range(q)] for _ in range(rng.randrange(1,5))]
        x0=[rng.randrange(-3,4) for _ in range(q)]
        h=[dot(row,x0)-rng.randrange(0,4) for row in b]
        cases.append(compile_polyhedron(b,h))
    profiles=0
    totalfaces=0
    for data in cases:
        vf,rf=data['vertices'],data['rays']
        assert vf
        totalfaces+=len(data['bounded_faces'])
        for i,F in enumerate(data['bounded_faces']):
            # Cross-check affine common active set and boundedness using
            # all recession vectors independently from face enumeration.
            rows=data['matrix']
            ids=F['vertices']
            E=tuple(j for j,a in enumerate(rows) if all(dot(a,vf[k])==data['rhs'][j] for k in ids))
            assert E==F['active']
            assert not any(all(dot(rows[j],r)==0 for j in E) for r in rf)
            assert check_face(data,i,None)
            w=[Q(rng.randrange(1,9)) for _ in ids]
            assert check_face(data,i,[v/sum(w) for v in w])
            profiles+=2

    # The projection test distinguishes the endpoints of the single bounded
    # U edge from its interior: for t in (0,1), positive weights (1-t,t)
    # give derivative zero; at either endpoint projection leaves just a
    # residual of size 1, dominated after dropping the zero coordinate.
    for t in (Q(1,10),Q(1,4),Q(1,2),Q(3,4),Q(9,10)):
        assert dot((1-t,t),(t,t-1))==0
    endpoints=((0,1),(1,0))
    for t,y in endpoints:
        I=[i for i,r in enumerate((t,t-1)) if r]
        assert len(I)==1 and abs(y-I[0])==0 < abs(t-I[0])
    print('compiled H-polyhedra',len(cases),'bounded faces',totalfaces)
    print('exact positive quadratic witnesses',profiles,'and 7 upper-edge projection probes')
    print('non-shellable example f-vector',dims[:3],'and two triangles joined by one bridge')


if __name__=='__main__':
    main()
