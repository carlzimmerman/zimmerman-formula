"""Exploratory two-input/two-aperture fit, then freeze and test new grids and radii."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import numpy as np
from scipy.optimize import root
from angular import HERE,run


def single(task):
    name,opts=task
    r=run(**opts)
    r["series"]=name
    assert r["angular_momentum_error_over_peak"]<2.e-12
    return r


def main():
    evaluations=[]
    def residual(v):
        radius,eta=1000*v[0],v[1]
        result=run(eta,radius,192,768,fraction=.03)
        assert result["status"]=="today"
        last=result["records"][-1]
        values=np.array([last["at10"]["peculiar_g_over_law"],last["at30"]["peculiar_g_over_law"]])-1.
        evaluations.append(dict(radius=radius,eta=eta,residuals=values.tolist()))
        return values
    fit=root(residual,[7.3,.821],tol=2e-8,options={"eps":1e-7})
    assert fit.success and max(abs(fit.fun))<1.e-7
    radius=1000*fit.x[0];eta=fit.x[1]
    tasks=[]
    def add(label,r,e,n,**kw):
        opts=dict(radius=r,eta=e,n=n,steps=4*n,fraction=.03,track_turns=True)
        opts.update(kw);tasks.append((label,opts))
    for n in (192,384,768,1536):
        add("frozen two-aperture fit",radius,eta,n)
        add("independent 8 Mpc seed",8000.,.82,n)
    for n in (384,768,1536):
        add("short future continuation",radius,eta,n,end_a=1.03)
    for label,kw in (("zero core",dict(soft_cells=0.)),("wider core",dict(soft_cells=.25)),
                     ("time refinement",dict(steps=3072,fraction=.015)),
                     ("more baryon knots",dict(bratio=4)),("buffer",dict(buffer=4)),
                     ("alt",dict(footing="alt")),("circular window",dict(angular_profile="peculiar_circular"))):
        add(label,radius,eta,384,**kw)
    for r in (4000.,6000.,12000.):
        add("unfitted size scan",r,.82,384)
    with ProcessPoolExecutor(max_workers=4) as pool:runs=list(pool.map(single,tasks))
    repo=HERE.parents[2]
    inputs=[HERE/"group_run.py",HERE/"angular.py",HERE.parent/"mixed_dbi_vlasov/infall.py",
            HERE.parent/"mixed_dbi_evolution/evolution.py",HERE.parent/"mixed_evolution/evolve.py",
            repo/"closure_2026_11_08/KR1_running_k_mass/kr1.json",
            repo/"closure_2026_11_07/F1A_primary_cmb_audit/f1a.json",
            repo/"fable52_push/COL1_clock_collapse/col1_lib.py",
            repo/"closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json",
            repo/"action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json"]
    data=dict(sha256={str(p.relative_to(repo)):sha256(p.read_bytes()).hexdigest() for p in inputs},
              fit=dict(cells_per_seed=192,observables="gpec/glaw at 10 and 30 physical kpc today",
                       R_comoving_kpc=radius,eta=eta,evaluations=evaluations),runs=runs)
    (HERE/"group.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
