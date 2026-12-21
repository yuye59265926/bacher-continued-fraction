"""Cold author replay #791/A314, standard library; tool same directory."""
from pathlib import Path
from random import Random
import runpy

if "proxy_certificate" not in globals():
    globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-adaptive-quadratic-transcript.py"))).items()
        if not k.startswith("__")})


def plus(a,b,scale=1):
    return tuple(x+scale*y for x,y in zip(a,b))


def coeff_probes(op,d):
    """Adaptive exact fake transcript, pair hidden behind allowed noise."""
    b_values=(F(2),F(7,3),F(3),F(8,3))
    choices=list(range(d//2))
    z=F(1,960)
    v0=(z,-z)+(F(0),)*(d-2)
    st=quadratic_stats(v0)
    eta=F(1,32)
    queries=[]
    seen=F(0)
    for j in range(min(3,d//2-1)):
        i=choices.pop(seen.numerator%len(choices))
        u=[F(0)]*d
        u[2*i]=F(1,1024);u[2*i+1]=F(-1,1024)
        u=tuple(u)
        b=b_values[j]
        Y=quadratic_volume(b,u,op)
        proxy=proxy_certificate(d,op,b,Y,eta,st["L2_sq"],st["grad_sq"],
                                st["sup"],st["curvature_sup"])
        seen=proxy["intensity_proxy"]
        queries.append((b,u,proxy))
    f=[F(0)]*d
    f[2*choices[0]]=z
    f[2*choices[0]+1]=-z
    f=tuple(f)
    assert quadratic_stats(f)==st
    for b,u,p in queries:
        assert quadratic_linear(b,u,f,op)==0
        assert all(abs(quadratic_volume(b,plus(u,f,s),op)**2-p["intensity_proxy"])
                   <=p["intensity_error"] for s in (1,-1))
    return len(queries)


def run():
    R=Random(791)
    true=0
    for d in range(2,8):
        for rep in range(5):
            f=[F(0)]*d
            for j in range(d//2):
                t=F(R.randrange(1,6),2000)
                f[2*j]=t;f[2*j+1]=-t
            st=quadratic_stats(f)
            assert st["C2_sup"]<=F(1,16)
            for op in ("radial","minkowski"):
                b=F(R.randrange(10,16),5)
                for masked in (False, True):
                    u=[F(R.randrange(-4,5),1000) for j in range(d)] if masked else [F(0)]*d
                    eta=quadratic_stats(u)["C2_sup"]
                    Y=quadratic_volume(b,u,op)
                    linear=quadratic_linear(b,u,f,op)
                    p=proxy_certificate(d,op,b,Y,eta,st["L2_sq"],st["grad_sq"],
                                        st["sup"],st["curvature_sup"],abs(linear))
                    actual=tuple(quadratic_volume(b,plus(u,f,sgn),op) for sgn in (1,-1))
                    assert all(abs(v-p["volume_proxy"])<=p["volume_error"] for v in actual)
                    assert all(abs(v*v-p["intensity_proxy"])<=p["intensity_error"] for v in actual)
                    if not masked:
                        assert linear==0 and actual[0]==actual[1]
                        if d<=3:
                            assert p["even_tail"]==0 and actual[0]==p["volume_proxy"]
                        if d==4:
                            assert p["even_tail"]>0 and actual[0]!=p["volume_proxy"]
                    e=F(1,10000)
                    Z=tuple(quadratic_volume(b,plus(u,f,s*e),op) for s in (1,-1))
                    assert abs((Z[0]-Z[1])/(2*e)-linear)<F(1,10**10)
                    true+=1
    n=sum(coeff_probes(op,d) for d in (4,5,6,7,8)
          for op in ("radial","minkowski"))
    assert n==18
    print(f"PASS #791/A314: {true} exact two-body intensity/volume proxies, "
          f"{n} physical simulated-adaptive queries, zero planar remainder "
          "and genuine fourth-order unmasked controls.")

if __name__=="__main__":
    run()
