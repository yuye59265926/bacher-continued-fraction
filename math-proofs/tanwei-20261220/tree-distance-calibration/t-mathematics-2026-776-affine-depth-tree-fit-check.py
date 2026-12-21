"""Author replay: python t-mathematics-2026-776-affine-depth-tree-fit-check.py."""
import random
import runpy
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

if "feasible_intervals" not in globals():
    api = runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-affine-depth-tree-fit.py")))
    feasible_intervals, tree_at = api["feasible_intervals"], api["tree_at"]


def example(domain_end, holes, separate_targets=False):
    t = F(domain_end)
    A, B = 1+t, 10+4*t
    h = [(B,1 if separate_targets else 0), (B,1)]
    box = {}
    def up(i,j,intercept):
        box[tuple(sorted((i,j)))] = (0, 2*(B-intercept))
    def lower(i,j,intercept):
        box[tuple(sorted((i,j)))] = (2*(B-intercept), None)
    if separate_targets:
        up(0,1,A)
    else:
        lower(0,1,A)
    for a,b in holes:
        i,j = len(h),len(h)+1
        h.extend([(B,0), (B,0 if separate_targets else 1)])
        if separate_targets:
            lower(i,1,A+a/2)
            up(i,j,A+(a+b)/2)
            up(j,0,A+1+t)
        else:
            up(0,i,A+b/2)
            up(i,j,A+1+t)
            up(j,1,A-a/2)
    return h,box


def point_by_paths(heights, bounds, t):
    h = [F(x)+F(y)*t for x,y in heights]
    n = len(h)
    if min(h)<0:
        return False
    w = {}
    for (i,j),(l,u) in bounds.items():
        if l > h[i]+h[j] or (u is not None and u < abs(h[i]-h[j])):
            return False
        if u is not None:
            w[i,j] = w[j,i] = (h[i]+h[j]-u)/2
    def exists(cur,targ,remaining,q):
        if cur==targ:
            return True
        return any((cur,j) in w and w[cur,j]>q and
                   exists(j,targ,remaining-{j},q) for j in remaining)
    return not any(l>0 and exists(i,j,set(range(n))-{i},
                                   (h[i]+h[j]-l)/2)
                   for (i,j),(l,u) in bounds.items())


def point_by_completions(heights,bounds,t):
    h = [F(a)+F(b)*t for a,b in heights]
    if min(h)<0:
        return False
    levels = {F(0)} | {(h[i]+h[j]-u)/2 for (i,j),(l,u) in bounds.items()
                       if u is not None and h[i]+h[j]>u}
    pairs = list(combinations(range(len(h)),2))
    possible = []
    for i,j in pairs:
        l,u = bounds.get((i,j),(0,None))
        possible.append([x for x in levels if x<=min(h[i],h[j]) and
                         l<=h[i]+h[j]-2*x and
                         (u is None or h[i]+h[j]-2*x<=u)])
    for choice in product(*possible):
        if len(h)<3 or sorted(choice)[0] == sorted(choice)[1]:
            return True
    return False


def witness_check(heights,bounds,t,yes,strict=False):
    root, cert = tree_at(heights,bounds,t)
    h = [a+b*t for a,b in heights]
    assert (root is not None)==yes
    if not yes:
        kind,*payload = cert
        if kind=="negative_depth":
            i,a = payload
            assert h[i]==a<0
        elif kind=="upper_vs_depth_difference":
            i,j,u = payload
            assert u==bounds[i,j][1] and abs(h[i]-h[j])>u
        elif kind=="lower_vs_depth_sum":
            i,j,l = payload
            assert l==bounds[i,j][0] and h[i]+h[j]<l
        else:
            path,q = payload
            assert kind=="bottleneck_path"
            i,j=path[0],path[-1]
            assert len(path)==len(set(path)) and q==(h[i]+h[j]-bounds[i,j][0])/2
            for a,b in zip(path,path[1:]):
                u=bounds[min(a,b),max(a,b)][1]
                assert (h[a]+h[b]-u)/2>q
        return
    n=len(h)
    assert root==n
    adj=[[] for _ in range(1+len(cert))]
    for a,b,w in cert:
        assert w>=0
        adj[a].append((b,w)); adj[b].append((a,w))
    def distances(s):
        out={s:F(0)}
        def dfs(i,prev):
            for j,w in adj[i]:
                if j!=prev:
                    assert j not in out
                    out[j]=out[i]+w
                    dfs(j,i)
        dfs(s,-1)
        assert len(out)==len(adj)
        return out
    assert all(distances(root)[i]==d for i,d in enumerate(h))
    D=[distances(i) for i in range(n+1)]
    for (i,j),(l,u) in bounds.items():
        assert l <= D[i][j] and (u is None or D[i][j]<=u)
    if strict:
        assert all(D[i][j]>1 for i,j in combinations(range(n+1),2))
    for i,j,k,m in combinations(range(n+1),4):
        v=sorted([D[i][j]+D[k][m],D[i][k]+D[j][m],D[i][m]+D[j][k]])
        assert v[-1]==v[-2]


def atoms(heights,bounds,lo,hi):
    # Independent naive arrangement uses all pairwise line crossings.
    h=[tuple(map(F,v)) for v in heights]
    ls={(F(0),F(0)),*h}
    for (i,j),(l,u) in bounds.items():
        a,b=h[i]; c,d=h[j]
        ls.add(((a+c-l)/2,(b+d)/2))
        if u is not None:
            ls.add(((a+c-u)/2,(b+d)/2))
    point={F(lo),F(hi)}
    for (a,b),(c,d) in combinations(ls,2):
        if b!=d:
            t=(c-a)/(b-d)
            if lo<=t<=hi:
                point.add(t)
    q=sorted(point)
    return q+[(a+b)/2 for a,b in zip(q,q[1:])]


def main():
    for sep in (False,True):
        for holes in ([(F(1),F(2))], [(F(1,4),F(1)),(F(1),F(2))],
                      [(F(j),F(j)+F(1,2)) for j in range(1,9)]):
            T=3 if len(holes)<8 else 9
            h,b=example(T,holes,sep)
            end=[(F(0),holes[0][0])]
            end += [(q,r) for (_,q),(r,_) in zip(holes,holes[1:])]
            end += [(holes[-1][1],F(T))]
            assert feasible_intervals(h,b,(0,T))==end
            for a,c in end:
                for t in (a,c,(a+c)/2):
                    witness_check(h,b,t,True,strict=True)
            for a,c in holes:
                witness_check(h,b,(a+c)/2,False)

    rng=random.Random(776)
    calls=c3=0
    for trial in range(300):
        n=rng.randint(2,6)
        h=[(rng.randint(-2,13),rng.randint(-3,3)) for _ in range(n)]
        if trial%5==0:
            h=[(a,b if i==0 else 0) for i,(a,b) in enumerate(h)]
        box={}
        for i,j in combinations(range(n),2):
            if rng.randrange(4):
                l=rng.choice([0,0,1,3,8,17])
                u=None if rng.randrange(3)==0 else l+rng.randint(0,17)
                box[i,j]=(l,u)
        lo,hi=(-3,4) if trial%7 else (2,2)
        ans=feasible_intervals(h,box,(lo,hi))
        if trial%5==0:
            assert len(ans)<=1
        for t in atoms(h,box,lo,hi):
            yes=point_by_paths(h,box,t)
            assert (any(a<=t<=b for a,b in ans)==yes), (h,box,lo,hi,t,ans)
            calls+=1
            if n<=3:
                assert point_by_completions(h,box,t)==yes
                c3+=1
            witness_check(h,box,t,yes)
    print("PASS: 6 exact hole families, open gaps and isolated feasible point;")
    print(f"300 rational arrangements, {calls} point/cell tests, "
          f"{c3} direct meet enumerations; primal trees/obstructions verified.")


if __name__ == "__main__":
    main()
