"""Recompute every frozen parameter from the published CLA2 and XJ1 sources."""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[4]
CLA=ROOT/"closure_2026_11_21/CLA2_clumpy_assembly_clean"
sys.path.insert(0,str(ROOT/"closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface"))
import xj1_lib2 as xj

def run():
    rows=json.loads((HERE/"params.json").read_text())
    setup=json.loads((CLA/"cla2_setup.json").read_text())
    grade=json.loads((CLA/"cla2_grade.json").read_text())
    draws=json.loads((CLA/"draws.json").read_text())
    expected={(group,int(seed),foot) for group,seeds in grade["passed"].items() for seed in seeds for foot in xj.FOOTS}
    assert {(r["group"],r["seed"],r["foot"]) for r in rows}==expected
    rec=xj.X.rec();xj.install();rec["set_z"](0.)
    F=rec["F"];h=F["h"]
    worst=0.
    for row in rows:
        group,seed,foot=row["group"],row["seed"],row["foot"]
        lam=draws[group][str(seed)].get("lam",0.)
        name=f"cla2_H_M{float(group):g}_s{seed}_N44_e1"+(f"_l{lam:+.3f}" if lam else "")+".npz"
        assert name==row["source"]
        with np.load(CLA/"runs"/name,allow_pickle=True) as source:
            snap=source["snaps"].item()["z0.3"];meta=source["meta"].item()
        radius=np.linalg.norm(np.asarray(snap["x"],float)-snap["c"],axis=1)
        order=radius.argsort()
        mass=meta["mass"][order]
        enclosed=mass.cumsum()+snap["Mbt"]
        last=np.flatnonzero(enclosed >= setup["rho_ta"]["0.3"]*(4*np.pi/3)*radius[order]**3)[-1]
        mta=enclosed[last];assert last+1==row["n_inside"] and mta==row["mta_Msun"]
        def halo(lmass):return F["halo_basics_z"](10**lmass,F["L"]["conc"],F["dta_of"](0),F["Omz"](0))
        lm=np.log10(mta*h);hb=halo(brentq(lambda l:halo(l)["Mta"]/(mta*h)-1,lm-2,lm+1))
        _,_,info=xj.exact_fn(foot,0.,xj.X.vstar(foot,0.),xj.COL_K[3])(hb)
        assert info["regime"]=="galaxy"
        supply=(1-F["FB"])*mta;mb=supply/F["Xsh"](foot);bturn=rec["Bar"](hb,foot,hb["rta"])/h
        cold_weight=supply/mass[:last+1].sum()
        np.testing.assert_allclose(row["cold_weight"],cold_weight,rtol=1e-12)
        G=F["G"]*1000;a0=F["A0MPC"][foot]/1000.;R=info["R_set"]*1000/h
        cj=mb*(np.hypot(.5,R/np.sqrt(G*mb/a0))-.5)
        params=np.array([G,a0,mb,bturn-mb,hb["rs"]*1000/h,hb["rta"]*1000/h,R,cj,
                         supply/(last+1),meta["info"]["eps_comoving"]/1.3])
        worst=max(worst,float(np.max(np.abs(params/row["native_params"]-1))))
    assert worst<1e-11
    return dict(status="passed",rows=len(rows),max_relative_param_difference=worst)

if __name__=="__main__":print(json.dumps(run(),indent=2))
