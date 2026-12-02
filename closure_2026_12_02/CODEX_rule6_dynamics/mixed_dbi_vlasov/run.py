"""Regenerate the signed-sheet experiments and independent controls."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import platform
import numpy as np
import scipy
from infall import DbiClock, HERE, enclosed, run
from nonlinear import dust_control


def deposit_check():
    # x=X-2X² on [0,1] folds once and passes through zero at X=1/2.
    # For any t, obtain the exact launch-volume of the region with x>t.
    def above(t):
        if t>=.125:return 0.
        u=np.clip((1-np.sqrt(1-8*t))/4,0,1)
        v=np.clip((1+np.sqrt(1-8*t))/4,0,1)
        return v**3-u**3
    radii=np.array([.001,.023,.086,.124,.126,.25,.33,.6,.95,1.1])
    exact=np.array([above(-t)-above(t) for t in radii])
    err=[]
    for nc in (32,64,128,256):
        X=np.linspace(0.,1.,nc+1)
        found=enclosed(X-2*X**2,X,X**3,radii)
        err.append(max(abs(found-exact)))
        assert found[-1]==1. and np.min(np.diff(found))>=0
    assert err[-1]<1e-4 and err[-1]<err[0]/20
    # Direct unsorted parcel-by-parcel check including reversed and flat segments.
    X=np.linspace(0.,1.,9)
    x=np.array([0.,.05,.2,-.07,-.07,-.2,.43,.21,-.04])
    out=np.zeros_like(radii)
    for j,t in enumerate(radii):
        for i,(a,b) in enumerate(zip(x[:-1],x[1:])):
            if a==b:
                out[j]+=(X[i+1]**3-X[i]**3)*(abs(a)<=t)
                continue
            p,q=sorted(((-t-a)/(b-a),(t-a)/(b-a)))
            lo,hi=np.clip([p,q],0,1)
            out[j]+=(X[i]+hi*(X[i+1]-X[i]))**3-(X[i]+lo*(X[i+1]-X[i]))**3
    poly_error=max(abs(out-enclosed(x,X,X**3,radii)))
    assert poly_error<1e-14
    return dict(manufactured_radii=radii.tolist(),exact_masses=exact.tolist(),max_mass_errors=err,
                direct_parcel_absolute_error=poly_error)


def single(task):
    name,opts=task
    row=run(**opts)
    row["series"]=name
    assert row["first_cold_foci_in_semidiscrete_trap"]==1
    cap=row["endpoint"]
    assert cap["pressure_to_gravity_bound"]<.5 and cap["other_face_motion_over_margin"]<1
    assert row["events"][-1]["minimum_cold_volume_J"]>0
    assert row["last_low_speed"]["central_abs_potential_upper_over_c2"]<.001
    return row


def main():
    tasks=[]
    for radius in (200.,2000.):
        for cells in (48,96,192,384,768):
            tasks.append(("resolution",dict(radius=radius,cells=cells,base_steps=4*cells,step_fraction=.03)))
        for cells in (96,192,384):
            tasks.append(("faster_softening_limit",dict(radius=radius,cells=cells,base_steps=4*cells,
                                                eps_cells=1/np.sqrt(cells),step_fraction=.03)))
        for label,kw in (("wide_core",dict(eps_cells=.25)),("narrow_core",dict(eps_cells=.0625)),
                         ("time_refinement",dict(base_steps=1536,step_fraction=.015)),
                         ("baryon_refinement",dict(bratio=4)),("core_kernel",dict(regularization="mixture")),
                         ("buffer",dict(box_factor=4)),("alt_footing",dict(footing="alt"))):
            opts=dict(radius=radius,cells=192,base_steps=768,step_fraction=.03)
            opts.update(kw)
            tasks.append((label,opts))
    for cells in (48,96,192,384):
        tasks.append(("dust_benchmark",dict(radius=2000.,cells=cells,base_steps=4*cells,
                                             step_fraction=.03,dust_control=True)))
    with ProcessPoolExecutor(max_workers=3) as pool:
        runs=list(pool.map(single,tasks))
    dust=dust_control(DbiClock("canonical",2000,48).cos,4)
    diffs=[abs(r["end_z"]-dust["dust_exact_central_focus_z"]) for r in runs if r["dust_control"]]
    assert max(np.diff(diffs))<0 and diffs[-1]<6e-4
    repo=HERE.parents[2]
    baseline=HERE.parent/"mixed_dbi_evolution"
    old=json.loads((baseline/"result.json").read_text())
    paths=[HERE/"run.py",HERE/"infall.py",HERE.parent/"mixed_evolution/nonlinear.py"]
    paths.extend(repo/name for name in old["sha256"] if not name.endswith("mixed_dbi_evolution/run.py"))
    result=dict(software=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
                sha256={str(p.relative_to(repo)):sha256(p.read_bytes()).hexdigest() for p in paths},
                deposit=deposit_check(),dust_analytic=dust,dust_redshift_errors=diffs,runs=runs)
    (HERE/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
