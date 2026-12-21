"""#898 author replay, sparse two-moment code plus dense/tree controls."""
from fractions import Fraction as Q
from pathlib import Path
from random import Random
import runpy

here=Path(__file__).parent
A=runpy.run_path(str(here/"t-tool-2026-cailliez-cut-moments.py"))
old=runpy.run_path(str(here/"t-tool-2026-tree-polynomial-inertia.py"))
mom=A["cut_moments"]; val=A["witness_value"]; UB=A["universal_upper"]


def distances(E,marks):
    adj={v:[] for v in marks}
    for u,v,l in E:
        adj.setdefault(u,[]).append((v,l)); adj.setdefault(v,[]).append((u,l))
    D={}
    for u in marks:
        todo=[(u,None,Q(0))]
        while todo:
            v,p,d=todo.pop()
            if v in marks: D[u,v]=d
            todo.extend((w,v,d+l) for w,l in adj[v] if w!=p)
    return D


def validate(E,z):
    M=mom(E,z); D=distances(E,z)
    S,R=M["S"],M["radius"]
    assert 2*R==max(D.values())
    assert sum(z[i]*z[j]*w for (i,j),w in D.items()) == -2*M["E"]
    assert sum(z[i]*z[j]*w*w for (i,j),w in D.items()) == val(M,0)
    assert M["J"]**2<=M["E"]*M["V"]
    y=M["Y"]/(R*S); u=1-y
    En=M["E"]/(R*S*S); Vn=M["V"]/(R**3*S*S); N=M["norm2"]/S**2
    assert 0<=u<=1 and En>=y*y/M["p"]
    assert Vn<=Q(2,3) and Vn<=2*En+8*u
    assert N>=Q(1,M["p"])+Q(1,M["q"])>=Q(4,M["m"])
    assert val(M,UB(len(z),2*R))<=0
    for c in (Q(0),Q(3,8),Q(37)):
        assert val(M,c*R)==sum(z[i]*z[j]*(w+c*R)**2
                                for (i,j),w in D.items() if i!=j)
        if c>=35:
            assert val(M,c*R)/(R*R*S*S)<=2-u-(4*c-140)*En-c*c*N
    return M


def rand_cases():
    rnd=Random(898421)
    count=0
    while count<260:
        n=rnd.randrange(3,23)
        E=[(i,rnd.randrange(i),Q(rnd.randrange(0,10),rnd.randrange(1,9)))
           for i in range(1,n)]
        marks=rnd.sample(range(n),rnd.randrange(2,n+1))
        z={u:Q(rnd.randrange(-3,4),rnd.randrange(1,6)) for u in marks}
        z[marks[0]]=-sum(z[u] for u in marks[1:])
        if not any(z.values()) or not any(distances(E,z).values()): continue
        validate(E,z)
        count+=1
    return count


def stars():
    sizes=(5,8,16,32,128,500,1000)
    for i,n in enumerate(sizes):
        b=Q(1,(2*n)**2)
        E=[("r",j,Q(1) if j<n else b) for j in range(2*n)]
        z={j:Q(1 if j<n else -1,n) for j in range(2*n)}
        M=mom(E,z)
        x,y=A["sqrt_bracket"](n-1,26)
        lo=x*(1-b)-(1+b); hi=y*(1-b)-(1+b)
        assert val(M,lo)>=0>=val(M,hi)
        assert hi<=UB(2*n,2)
        if i<4:
            assert old["additive_inertia"](E,range(2*n),lo)[1]==(val(M,lo)>0)
            s=old["additive_inertia"](E,range(2*n),hi)
            assert s==(2*n-1-(val(M,hi)==0),0,int(val(M,hi)==0))
    # Unequal groups optimized at the zero-short-arm boundary of positive trees.
    for k in (2,3,4,5,16):
        m=2*k*k; p=k*k+k; q=m-p
        c=Q(k-1)
        for b in (Q(0),Q(1,m**3)):
            E=[("r",j,Q(1) if j<p else b) for j in range(m)]
            z={j:(Q(1,p) if j<p else Q(-1,q)) for j in range(m)}
            M=mom(E,z)
            if b==0:
                assert val(M,c)==0
            else:
                assert val(M,c)<0<val(M,c-4*k*b)
    return len(sizes)


def sign_controls():
    e=Q(1,100)
    E=[("r","v",Q(1,2)),("v","a",Q(1,2)),("v","b",Q(1,2)),
       ("r","cap",Q(1)),("v","p",e),("r","n",e)]
    M=validate(E,{"p":2,"a":Q(-1,2),"b":Q(-1,2),"n":-1,"cap":0})
    assert M["J"]==Q(-1,16)+e+5*e*e/2<0
    assert M["Y"]==e and val(M,0)==Q(2091,5000)>0
    for n in (8,32,100):
        e=Q(1,n*n)
        E=[("r","v",Q(1,2)),("r","cap",Q(1)),("v","neg",e)]
        E.extend(("v",i,Q(1,2)) for i in range(n))
        z={j:Q(1,n) for j in range(n)}
        z.update(neg=-1,cap=0)
        M=mom(E,z)
        assert M["E"]==Q(1,2*n)+e and M["V"]>=(Q(1,2)-e)**2/2
    return M["V"]/M["E"]


def main():
    n=rand_cases(); k=stars(); r=sign_controls()
    print("PASS #898:",n,"exact dense/cut comparisons,",k,
          "closed-form star brackets (4 verified with A420),",
          "5 optimized count zero/positive-arm pairs, negative cross and 3 unbounded-ratio controls.")
    print("Largest control V/E:",r,"universal bound m=10000, R=1:",UB(10000,2))


if __name__=="__main__":
    main()
