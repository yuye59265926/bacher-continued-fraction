"""Cold check #893; same-directory A416 only."""
from fractions import Fraction as F
from random import Random
from runpy import run_path
from pathlib import Path
from math import sqrt
T=run_path(str(Path(__file__).with_name("t-tool-2026-electrical-anchor-schur.py")))
Tree,Anchor,psd,lift=[T[k] for k in ("Tree","Anchor","psd","lift")]

def lin(A,b):
    n=len(A);R=[list(row)+[x] for row,x in zip(A,b)]
    for j in range(n):
        i=next(i for i in range(j,n) if R[i][j])
        R[i],R[j]=R[j],R[i]
        p=R[j][j];R[j]=[x/p for x in R[j]]
        for i in range(n):
            if i==j:continue
            p=R[i][j];R[i]=[x-p*y for x,y in zip(R[i],R[j])]
    return tuple(row[-1] for row in R)

def dense_gram(tree,labels):
    x=labels[0];I=labels[1:]
    return tuple(tuple((tree.dist(i,x)**2+tree.dist(j,x)**2-tree.dist(i,j)**2)/2 for j in I) for i in I)

def quad(tree,labels,z):
    assert sum(z)==0
    return sum(a*b*tree.dist(i,j)**2 for a,i in zip(z,labels) for b,j in zip(z,labels))

def cases():
    rng=Random(893);yes=no=0
    for trial in range(115):
        H=F(3);p=[-1];ell=[F(0)];heights=[F(0)]
        for k in range(1,rng.randint(4,8)):
            r=rng.randrange(len(p));e=(H-heights[r])*F(rng.randint(1,4),5)
            p.append(r);ell.append(e);heights.append(heights[r]+e)
        width=len(p);a=[];extra=[]
        for k in range(rng.randint(2,9)):
            r=rng.randrange(width);a.append(len(p));p.append(r);ell.append(H-heights[r])
        for k in range(rng.randint(1,7)):
            r=rng.randrange(width);extra.append(len(p));p.append(r)
            ell.append((H-heights[r])*F(rng.randint(1,13),rng.randint(3,10)))
        U=Tree(p,ell);A=Anchor(U,a)
        K=tuple(tuple(2*(H*H-(H-U.h[U.lca(i,j)])**2) for j in a) for i in a)
        assert A.solve([1]*len(a))==lin(K,[F(1)]*len(a))
        raw=[F(rng.randint(-30,30),9) for _ in a]
        assert A.solve(raw)==lin(K,raw)
        R,w=A.check_tree(extra);ok,what=psd(R);ind=psd(dense_gram(U,a+extra))
        assert ok==ind[0]
        if ok:
            assert len(a)-1+what==ind[1]
            yes+=1
        else:
            z=lift(w,what)
            assert quad(U,a+extra,z)==-2*sum(x*y*R[i][j] for i,x in enumerate(what) for j,y in enumerate(what))>0
            no+=1
        for j,i in enumerate(extra):
            v=[U.dist(U.p[i],k) for k in a];a2,a1,a0=A.pendant(v);s=U.ell[i]
            assert a2*s*s+a1*s+a0==R[j][j]
    assert min(yes,no)>20
    print("115 exact tree checks vs dense elimination and Gram",yes,"PSD",no,"negative")

def examples():
    U=Tree([-1,0,1,0,3,3,3,1,1,1],
           [0,F(9,10),F(1,10),F(1,10),F(9,10),F(9,10),F(9,10),F(1,3),F(1,3),F(1,3)])
    I=[2,4,5,6];A=Anchor(U,I);d=[U.dist(1,j) for j in I]
    aa,bb,cc=A.pendant(d)
    assert (aa,bb,cc)==(-F(8,73),F(163,365),-F(27,7300))
    assert aa+bb+cc>0 and 25*aa+5*bb+cc<0 and cc<0
    for J in ((7,8),(8,9),(7,9)):
        R,w=A.check_tree(J);assert psd(R)==(True,2) and R[0][0]==F(8737,65700)
    R,w=A.check_tree((7,8,9))
    assert not psd(R)[0] and quad(U,I+[7,8,9],lift(w,[F(1)]*3))>0
    assert not psd(A.growth_leading([d,d,d],[1,2,3]))[0]
    assert not psd(A.growth_leading([d,[U.dist(3,j) for j in I]],[1,1]))[0]
    D=Tree([-1,0,0,2,3,3,2],[0,F(5,2),F(1,2),1,1,1,3])
    Z=Anchor(D,[1,4,5]);R,w=Z.check_tree([6])
    assert R==((F(45,2),),)
    assert [D.dist(i,j) for i,j in [(4,5),(1,6),(1,4)]]==[2,6,5]
    q=F(11,5)-8*sqrt(2)/15
    assert abs(sqrt(q)+4*sqrt(q-1)-sqrt(15))<1.e-12
    assert psd([[1,1],[1,1]])==(True,1)
    good,v=psd([[0,1],[1,0]])
    assert not good and 2*v[0]*v[1]<0
    print("one-sided growth, 3-body obstruction, rank conventions, and true two-hub ratio pass")

def main():
    cases();examples()

if __name__=="__main__":main()
