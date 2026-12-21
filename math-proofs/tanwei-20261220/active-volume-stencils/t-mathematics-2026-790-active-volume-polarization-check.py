"""Cold author replay #790/A313. Python standard library, tool same directory."""
from pathlib import Path
from random import Random
import runpy

if "extractor" not in globals():
    globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-active-volume-polarization.py"))).items()
        if not k.startswith("__")})


def evalnum(p,z):
    acc=0.
    for a in reversed(p):
        acc=acc*z+float(a)
    return acc


def revolution(h,operation,N=600):
    """Independent 3D volume by integrating cross-sectional disks."""
    hp=deriv(h);hpp=deriv(hp)
    S=0.
    for i in range(N+1):
        z=-1+2*i/N
        v,p,pp=evalnum(h,z),evalnum(hp,z),evalnum(hpp,z)
        if operation=="radial":
            cross=(1-z*z)*v*v
            dz=v+z*p
        else:
            a=v-z*p
            cross=(1-z*z)*a*a
            dz=a+(1-z*z)*pp
        S+=(1 if i in (0,N) else 4 if i%2 else 2)*cross*dz
    return S/(2*N)


def run():
    nmonomials=0
    for d in range(2,11):
        P=extractor(d)
        for i in range(d+1):
            for j in range(d+1-i):
                Y=tuple(tuple(t**i*l**j for l in P["lambda"]) for t in P["t"])
                assert extract_mixed(d,Y)==int((i,j)==(d-2,1))
                nmonomials+=1
        assert P["supnorm_amplification"]>0
    rng=Random(790)
    tables=0
    geotest=0
    for d in range(2,9):
        for repeat in range(3):
            f=poly((F(rng.randrange(-2,3),1300),F(0),F(rng.randrange(-2,3),1300)))
            g=poly((F(rng.randrange(-2,3),1100),F(rng.randrange(-2,3),1100),
                    F(rng.randrange(-2,3),1100)))
            for op in ("radial","minkowski"):
                V=exact_table(d,f,g,op)
                T=(g if op=="radial" else zonal_L(g,d))
                ans=sphere_mean(times(plus((1,),f),T),d)*(d*(d-1) if op=="radial" else d)
                assert extract_mixed(d,V)==ans
                tables+=1
                if d==3:
                    P=extractor(d)
                    for i,j in ((0,0),(1,1),(2,3)):
                        h=plus(plus((1+P["t"][i],),f),scale(g,P["lambda"][j]))
                        assert abs(revolution(h,op)-float(V[i][j]))<3e-11
                        geotest+=1
    inv=0
    for d in range(2,9):
        for j in range(13):
            w=(F(0),)*j+(F(1),)
            g=zonal_inverse_mask(w,d)
            assert sphere_mean(times((0,1),g),d)==0
            assert zonal_L(g,d)==plus(w,(0,-d*sphere_mean(times((0,1),w),d)))
            inv+=1
    d=4
    f=(F(-1,800),0,F(1,200))
    g=(F(1,800),0,F(-1,400))
    Y=exact_table(d,f,g,"minkowski")
    I=tuple(tuple(v*v for v in row) for row in Y)
    assert extract_mixed(d,I)!=extract_mixed(d,Y)  # must take sqrt of real intensities
    print(f"PASS #790/A313: {nmonomials} exact interpolation monomials, "
          f"{tables} exact true-volume tables, {geotest} independent 3D "
          f"revolution volumes, {inv} exact zonal inverse masks, and one "
          "countercheck against interpolating squared intensities.")

if __name__=="__main__":
    run()
