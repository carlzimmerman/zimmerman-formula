"""Reproduce the angular-support survey and orbit checks."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import platform
import numpy as np
import scipy
from scipy.integrate import quad
from angular import HERE,DbiClock,ev,plane_drift,run


def kinematic_checks():
    # Unit Kepler mass, apocentre 1, tangential speed 0.6. The exact radial
    # turning point and period follow from the two independent conic invariants.
    tang=.6
    major=1/(2-tang**2);peri=2*major-1; period=2*np.pi*major**1.5
    rows=[]
    for n in (400,800,1600):
        b=np.array([[0.,1.,0.],[0.,0.,0.]])
        p=np.array([[0.,0.,0.],[0.,tang,0.]])
        dt=period/n; closest=1.; jerr=0.
        for i in range(n):
            accel=-b[:,1:2]/np.linalg.norm(b[:,1])**3
            b,ph=plane_drift(b,p,accel,dt/2,dt)
            p=ph
            p[:,1]-=.5*dt*b[:,1]/np.linalg.norm(b[:,1])**3
            closest=min(closest,np.linalg.norm(b[:,1]))
            jerr=max(jerr,abs(b[0,1]*p[1,1]-b[1,1]*p[0,1]-tang))
        rows.append(dict(steps=n,peri_error=closest-peri,closure_error=np.linalg.norm(b[:,1]-[1,0]),j_error=jerr))
    assert abs(rows[-1]["peri_error"])<3e-5 and rows[-1]["closure_error"]<.001
    assert max(t["j_error"] for t in rows)<1e-13
    cos=DbiClock("canonical",2000.,16).cos
    exact=quad(lambda a:1/(a**3*cos.H_of_a(a)),ev.AI,1.,epsabs=1e-12)[0]
    free=[]
    for n in (128,256,512):
        t=np.linspace(ev.AI,1.,n+1)
        a=(t[1:]+t[:-1])/2
        drift=np.sum(np.diff(t)/(a**3*np.vectorize(cos.H_of_a)(a)))
        free.append(drift/exact-1)
    assert abs(free[-1])<2e-5
    return dict(kepler_exact_pericentre=peri,kepler_exact_period=period,kepler_rows=rows,
                free_FLRW_drift_exact=exact,free_drift_relative_errors=free)


def one(task):
    label,settings=task
    r=run(**settings)
    assert r["angular_momentum_error_over_peak"]<2e-12
    assert r["records"][-1]["cold_min_J"]>0
    assert r["maximum_seed_extent_over_R"]<r["buffer"]
    if r["status"]=="today":assert r["records"][-1]["a"]==1.
    if settings.get("amplitude")==0:
        assert r["status"]=="today" and abs(r["records"][-1]["cold_min_J"]-1)<1e-10
    r["series"]=label
    return r


def main():
    tasks=[]
    def add(name,r,e,**kwargs):
        cfg=dict(eta=e,radius=r,n=96,steps=768,fraction=.04)
        cfg.update(kwargs);tasks.append((name,cfg))
    for r in (200.,2000.):
        for e in (.004,.04,.15,.35,.50,.55,.60,.64,.65,.70,.75,.79,.80,.808,.81,.812,.82,.85,.90,1.,1.5,2.):
            add("primary",r,e)
        for e in (.15,.55,.65,.75,.8,.81,.812,.85,1.,1.5):
            add("circular prescription",r,e,angular_profile="peculiar_circular")
        for n in (192,384,768):
            for e in ((.55,.65,.75) if r==200. else (.808,.809,.810,.811,.812,1.)):
                add("fine",r,e,n=n,steps=4*n,fraction=.03)
        for e in ((.55,.65) if r==200. else (.81,.812)):
            for label,more in (("zero softening",dict(soft_cells=0.)),("wider core",dict(soft_cells=.25)),
                               ("shorter step",dict(steps=1536,fraction=.015)),("more baryon knots",dict(bratio=4)),
                               ("larger domain",dict(buffer=4)),("alt",dict(footing="alt")),
                               ("fine circular",dict(angular_profile="peculiar_circular"))):
                opts=dict(n=192,steps=768,fraction=.03);opts.update(more);add(label,r,e,**opts)
        for e in (.004,.15,.81):
            add("20 percent seed",r,e,amplitude=.2)
    add("homogeneous",2000,0.,amplitude=0.)
    with ProcessPoolExecutor(max_workers=4) as pool:rows=list(pool.map(one,tasks))
    repo=HERE.parents[2]
    base=json.loads((HERE.parent/"mixed_dbi_vlasov/result.json").read_text())
    sources=[HERE/"angular.py",HERE/"run.py"]
    sources.extend(repo/s for s in base["sha256"] if not s.endswith("mixed_dbi_vlasov/run.py")
                   and not s.endswith("mixed_evolution/nonlinear.py"))
    out=dict(software=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
             sha256={str(s.relative_to(repo)):sha256(s.read_bytes()).hexdigest() for s in sources},
             checks=kinematic_checks(), runs=rows)
    (HERE/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":main()
