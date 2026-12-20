"""A120: exact rational certificates for finite-projection transport.

All point coordinates, map entries and masses are converted to Fraction.
The software uses the max norm on source and observed vector spaces, and
p is a positive integer or None (bottleneck). The manuscript handles any
real p>=1, arbitrary linear maps and norms. Standard library only.
"""
from collections import defaultdict
from fractions import Fraction as F


def vec(v):
    return tuple(map(F,v))


def points(xx):
    return tuple(map(vec,xx))


def matrix(aa):
    return tuple(points(a) for a in aa)


def sup(x):
    return max(map(abs,x),default=F(0))


def diff(u,v):
    return tuple(a-b for a,b in zip(u,v))


def matvec(rows,v):
    return tuple(sum(a*b for a,b in zip(r,v)) for r in rows)


def rref(rows, n=None):
    out=[list(map(F,r)) for r in rows]
    if n is None:
        n=len(out[0]) if out else 0
    lead=0
    piv=[]
    for j in range(n):
        nz=next((i for i in range(lead,len(out)) if out[i][j]),None)
        if nz is None:
            continue
        out[lead],out[nz]=out[nz],out[lead]
        t=out[lead][j]
        out[lead]=[a/t for a in out[lead]]
        for i,r in enumerate(out):
            if i!=lead and r[j]:
                z=r[j]
                out[i]=[a-z*b for a,b in zip(r,out[lead])]
        piv.append(j)
        lead+=1
        if lead==len(out):
            break
    return out,tuple(piv)


def kernel_step(rows,n):
    rr,piv=rref(rows,n)
    free=next((j for j in range(n) if j not in piv),None)
    if free is None:
        return None
    z=[F(0)]*n
    z[free]=F(1)
    for i,j in enumerate(piv):
        z[j]=-rr[i][free]
    return z


def invert(square):
    r=len(square)
    out,piv=rref([list(row)+[F(i==j) for j in range(r)]
                  for i,row in enumerate(square)],r)
    if len(piv)!=r:
        raise ValueError("matrix not invertible")
    return tuple(tuple(row[r:]) for row in out)


def basis_pivots(rows,d):
    if not rows:
        return (),(),()
    _,ids=rref(list(zip(*rows)),len(rows))
    basis=tuple(rows[i] for i in ids)
    _,piv=rref(basis,d)
    return basis,piv,invert(tuple(tuple(r[j] for j in piv) for r in basis))


def right_norm(inv):
    return max((sum(map(abs,r)) for r in inv),default=F(0))


def _basic(z,B):
    """Walk a point down its original nonnegative face to a basic point."""
    w=list(z)
    while True:
        active=[i for i,a in enumerate(w) if a]
        direction=kernel_step([[r[i] for i in active] for r in B],len(active))
        if direction is None:
            return w
        # Every homogeneous feasible direction has zero total mass in
        # every color, so a nonzero direction has both signs.
        t=min(w[i]/(-a) for i,a in zip(active,direction) if a<0)
        for i,a in zip(active,direction):
            w[i]+=t*a
        assert all(a>=0 for a in w)


def decompose(couplings,a,b):
    """Decompose linked transport plans with shared free marginals."""
    m=len(couplings)
    columns=[(j,i,l) for j,g in enumerate(couplings)
             for i,l in sorted(g) if g[i,l]]
    z=[F(couplings[j][i,l]) for j,i,l in columns]
    B=[[int(j==0) for j,i,l in columns]]
    for h in range(1,m):
        B += [[(int(j==h)-int(j==0))*int(i==x) for j,i,l in columns]
              for x in range(a)]
        B += [[(int(j==h)-int(j==0))*int(l==y) for j,i,l in columns]
              for y in range(b)]
    if matvec(B,z)!=(1,)+(0,)*(len(B)-1) or min(z,default=0)<0:
        raise ValueError("plans do not have shared probability marginals")
    scale=F(1)
    out=[]
    while scale:
        w=_basic(z,B)
        t=min(a/b for a,b in zip(z,w) if b)
        assert 0<t<=1
        out.append((scale*t,tuple((j,i,l,b) for (j,i,l),b in zip(columns,w) if b)))
        if t==1:
            break
        z=[(a-t*b)/(1-t) for a,b in zip(z,w)]
        scale*=1-t
    assert sum(w for w,v in out)==1
    return tuple(out)


def line_flows(x,a,y,b,maps):
    """Monotone labelled couplings for scalar projections (all p>=1)."""
    x,y,a,b=points(x),points(y),vec(a),vec(b)
    out=[]
    for a_map in matrix(maps):
        if len(a_map)!=1:
            raise ValueError("line_flows requires scalar maps")
        proj=a_map[0]
        left=sorted(range(len(x)),key=lambda i:sum(u*v for u,v in zip(proj,x[i])))
        right=sorted(range(len(y)),key=lambda i:sum(u*v for u,v in zip(proj,y[i])))
        f={}
        aa,bb=list(a),list(b)
        i=j=0
        while i<len(left) and j<len(right):
            l,r=left[i],right[j]
            z=min(aa[l],bb[r])
            if z:
                f[l,r]=z
            aa[l]-=z
            bb[r]-=z
            if not aa[l]:
                i+=1
            if not bb[r]:
                j+=1
        assert not any(aa) and not any(bb)
        out.append(f)
    return tuple(out)


def _collapse(x,y,maps,edges):
    d=len(x[0])
    a=len(x)
    n=d*(a+len(y))
    rows=[]
    for h,i,j,w in edges:
        for r in maps[h]:
            rr=[F(0)]*n
            for k,v in enumerate(r):
                rr[i*d+k]=v
                rr[(a+j)*d+k]=-v
            rows.append(tuple(rr))
    r,piv,inv=basis_pivots(rows,n)
    z=tuple(a for u in x+y for a in u)
    rr=matvec(r,z)
    movement=matvec(inv,rr)
    collapse=list(z)
    for c,diff_ in zip(piv,movement):
        collapse[c]-=diff_
    assert not any(matvec(rows,collapse))
    ux=tuple(tuple(collapse[i:i+d]) for i in range(0,a*d,d))
    uy=tuple(tuple(collapse[i:i+d]) for i in range(a*d,n,d))
    return ux,uy,right_norm(inv),sup(matvec(rows,z))


def _piece_marginals(a,b,edges):
    aa,bb=[F(0)]*a,[F(0)]*b
    for h,i,j,w in edges:
        if h==0:
            aa[i]+=w
            bb[j]+=w
    return aa,bb


def _glue(x,y,a,b):
    bins=defaultdict(list)
    for j,w in enumerate(b):
        if w:
            bins[y[j]].append(j)
    need=list(b)
    realized={}
    for i,w in enumerate(a):
        if not w:
            continue
        available=bins[x[i]]
        while w and available:
            j=available[-1]
            t=min(need[j],w)
            w-=t
            need[j]-=t
            if t:
                realized[i,j]=t
            if not need[j]:
                available.pop()
        if w:
            raise ValueError("collapsed measures differ: maps not identifying on this face")
    assert not any(need)
    return realized


def lift_certificate(x,a,y,b,maps,couplings=None,p=1):
    """A posteriori full transport and exact positive-face certificate.

    If supplied, couplings must lift projected plans to original atom labels;
    they need not minimize cost. Otherwise all maps must be scalar.
    'cost' is the realized full p-th power (or bottleneck for p=None).
    """
    x,y,a,b,maps=points(x),points(y),vec(a),vec(b),matrix(maps)
    if (not x or not y or not maps or not len(x[0])
        or len({len(v) for v in x+y+tuple(r for aa in maps for r in aa)})!=1
        or len(a)!=len(x) or len(b)!=len(y)
        or any(w<0 for w in a+b) or sum(a)!=1 or sum(b)!=1):
        raise ValueError("invalid probability arrays, coordinates or maps")
    if p is not None and (not isinstance(p,int) or p<1):
        raise ValueError("p is positive integer or None in the exact tool")
    if couplings is None:
        couplings=line_flows(x,a,y,b,maps)
    couplings=tuple(couplings)
    if len(couplings)!=len(maps):
        raise ValueError("one labelled coupling per map is required")
    for g in couplings:
        if (any(w<0 or not (0<=i<len(x) and 0<=j<len(y)) for (i,j),w in g.items())
            or tuple(sum(w for (i,j),w in g.items() if i==h) for h in range(len(x)))!=a
            or tuple(sum(w for (i,j),w in g.items() if j==h) for h in range(len(y)))!=b):
            raise ValueError("invalid marginals for a labelled coupling")
    full=defaultdict(F)
    bounds=[]
    pieces=[]
    for mass, edges in decompose(couplings,len(x),len(y)):
        xa,yb,inv,obs=_collapse(x,y,maps,edges)
        aa,bb=_piece_marginals(len(x),len(y),edges)
        piece=_glue(xa,yb,aa,bb)
        for edge,t in piece.items():
            full[edge]+=mass*t
        bd=2*inv*obs
        assert all(sup(diff(x[i],y[j]))<=bd for i,j in piece)
        bounds.append(bd if p is None else mass*bd**p)
        pieces.append((mass,edges,xa,yb,inv,obs))
    if p is None:
        cost=max(sup(diff(x[i],y[j])) for i,j in full)
        observed=max(sup(matvec(maps[h],diff(x[i],y[j])))
                     for h,g in enumerate(couplings) for (i,j),t in g.items() if t)
        bound=max(bounds)
    else:
        cost=sum(t*sup(diff(x[i],y[j]))**p for (i,j),t in full.items())
        observed=sum(t*sup(matvec(maps[h],diff(x[i],y[j])))**p
                     for h,g in enumerate(couplings) for (i,j),t in g.items())
        bound=sum(bounds)
    assert cost<=bound
    return dict(coupling=dict(full),cost=cost,bound=bound,
                projected_cost=observed,pieces=tuple(pieces))


def compress_types(law,reference,maps,p=1):
    """Finite type compression towards projected nearest reference atoms.

    For a discrete input law only; theorem's map is Borel for general laws.
    Return at most q**m representative atoms, with exact direct costs.
    """
    mu={vec(v):F(w) for v,w in law.items() if w}
    ref=points(reference)
    maps=matrix(maps)
    if not mu or not ref or not maps or p is not None and (not isinstance(p,int) or p<1):
        raise ValueError("nonempty laws and maps, integer p or None required")
    d=len(ref[0])
    rows=tuple(r for a in maps for r in a)
    if len({len(v) for v in tuple(mu)+ref+rows})!=1:
        raise ValueError("inconsistent dimensions")
    _,ix=rref(list(zip(*rows)),len(rows))
    if len(ix)!=d:
        raise ValueError("stacked map must be injective")
    inv=invert(tuple(rows[i] for i in ix))
    norm=right_norm(inv)
    ref_image=tuple(tuple(matvec(a,y) for y in ref) for a in maps)
    types={}
    out=defaultdict(F)
    costs=[]
    near=[]
    for x,w in mu.items():
        ds=[tuple(sup(diff(matvec(a,x),v)) for v in ref_y)
            for a,ref_y in zip(maps,ref_image)]
        choice=tuple(min(range(len(ref)),key=dv.__getitem__) for dv in ds)
        if choice not in types:
            y=tuple(z for i,ref_y in zip(choice,ref_image) for z in ref_y[i])
            types[choice]=matvec(inv,tuple(y[j] for j in ix))
        z=types[choice]
        out[z]+=w
        rho=[d0[j] for d0,j in zip(ds,choice)]
        costs.append(sup(diff(x,z)) if p is None else w*sup(diff(x,z))**p)
        near.append(max(rho) if p is None else w*sum(z**p for z in rho))
    cost=max(costs) if p is None else sum(costs)
    observed=max(near) if p is None else sum(near)
    assert cost<=(norm if p is None else norm**p)*observed
    return dict(law=dict(out),types=types,cost=cost,nearest_cost=observed,right_norm=norm)


def candidate_grid(observed_supports,maps,max_types=None):
    """Inverse images of all combinations of observed marginal atom locations.

    Used before a finite shared-weight transport fit. Can grow as the
    product of marginal support sizes; max_types is a caller budget.
    """
    from itertools import product
    maps=matrix(maps)
    sets=tuple(tuple(dict.fromkeys(points(s))) for s in observed_supports)
    if (not maps or len(maps)!=len(sets) or any(not s for s in sets)
        or any(len(w)!=len(a) for a,s in zip(maps,sets) for w in s)):
        raise ValueError("one nonempty support of matching dimension per map")
    rows=tuple(r for a in maps for r in a)
    if not rows or len(set(map(len,rows)))!=1:
        raise ValueError("nonempty common input dimension required")
    d=len(rows[0])
    count=1
    for s in sets:
        count*=len(s)
    if max_types is not None and count>max_types:
        raise ValueError("Cartesian candidate budget exceeded")
    _,ix=rref(list(zip(*rows)),len(rows))
    if len(ix)!=d:
        raise ValueError("stacked map must be injective")
    inv=invert(tuple(rows[i] for i in ix))
    out={}
    for T in product(*sets):
        flat=tuple(w for v in T for w in v)
        out[matvec(inv,tuple(flat[j] for j in ix))]=None
    return tuple(out)


def certify_map_family(a,b,maps,scan_limit=500000):
    """Exact tiny-instance test of universal (a,b)-atom identifiability.

    Enumerate the shared-marginal flow vertices. At each zero-observation
    kernel, group labelled atoms whose position maps agree identically.
    Balance there proves equality; imbalance produces a rational ghost.
    This test is exhaustive under its scan limit, not scalable in a,b,m.
    """
    from itertools import combinations
    from math import comb
    maps=matrix(maps)
    m=len(maps)
    all_rows=tuple(r for h in maps for r in h)
    if not (a>=1 and b>=1 and m>=1 and all_rows
            and len(set(map(len,all_rows)))==1 and len(all_rows[0])>=1):
        raise ValueError("positive caps and a common nonzero input dimension required")
    d=len(all_rows[0])
    dim=d*(a+b)
    cols=tuple((h,i,j) for h in range(m) for i in range(a) for j in range(b))
    B=[[int(h==0) for h,i,j in cols]]
    for t in range(1,m):
        B += [[(int(h==t)-int(h==0))*int(i==v) for h,i,j in cols]
              for v in range(a)]
        B += [[(int(h==t)-int(h==0))*int(j==v) for h,i,j in cols]
              for v in range(b)]
    _,rank_cols=rref(B,len(cols))
    rank=len(rank_cols)
    if sum(comb(len(cols),s) for s in range(1,rank+1))>scan_limit:
        raise ValueError("exact face-enumeration scan limit exceeded")
    count=0
    minimum=F(1)
    maximum=F(0)
    for s in range(1,rank+1):
        for support in combinations(range(len(cols)),s):
            if len({cols[u][0] for u in support})!=m:
                continue
            aug=[[row[u] for u in support]+[F(i==0)] for i,row in enumerate(B)]
            rr,piv=rref(aug,s)
            if len(piv)!=s or any(row[-1] for row in rr[s:]):
                continue
            weight=tuple(rr[i][-1] for i in range(s))
            if min(weight)<=0:
                continue
            count+=1
            minimum=min(minimum,min(weight))
            E=tuple(cols[u]+(w,) for u,w in zip(support,weight))
            ax,by=_piece_marginals(a,b,E)
            rows=[]
            for h,i,j,w in E:
                for line in maps[h]:
                    row=[F(0)]*dim
                    for t,x in enumerate(line):
                        row[i*d+t]=x
                        row[(a+j)*d+t]=-x
                    rows.append(row)
            _,_,inv=basis_pivots(rows,dim)
            maximum=max(maximum,right_norm(inv))
            R, piv=rref(rows,dim)
            free=[j for j in range(dim) if j not in piv]
            # For each coordinate, record its coefficients as a linear
            # function of the free kernel variables.
            free_index={u:i for i,u in enumerate(free)}
            pi={u:i for i,u in enumerate(piv)}
            forms=[tuple(F(i==free_index[t]) for i in range(len(free)))
                   if t in free_index else tuple(-R[pi[t]][j] for j in free)
                   for t in range(dim)]
            codes=[tuple(forms[i*d:(i+1)*d]) for i in range(a+b)]
            balance=defaultdict(F)
            for i,u in enumerate(codes[:a]):
                balance[u]+=ax[i]
            for i,u in enumerate(codes[a:]):
                balance[u]-=by[i]
            if any(balance.values()):
                # Avoid the finite roots of every pair of distinct
                # coefficient groups on the rational moment curve.
                unique=tuple(balance)
                from itertools import count as integers
                for t in integers():
                    xx={u:tuple(sum(z*t**i for i,z in enumerate(r)) for r in u)
                        for u in unique}
                    if len(set(xx.values()))==len(unique):
                        break
                def law_at(cs,ws):
                    out=defaultdict(F)
                    for code,w in zip(cs,ws):
                        if w:
                            out[xx[code]]+=w
                    return dict(out)
                return dict(identified=False,vertices_examined=count,
                            left=law_at(codes[:a],ax),right=law_at(codes[a:],by),
                            face=E)
    return dict(identified=True,vertices_examined=count,
                min_positive_edge=minimum,max_right_norm=maximum)
