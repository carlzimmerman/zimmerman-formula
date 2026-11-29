"""Construct conservative all-baryon R3 halos and run matched KiDS-1000 fits.

Run with the project Python 3.13 from the root, passing a fresh output directory.
"""
import json
import math
import os
import runpy
import sys
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent / "rule6"
sys.path.insert(0, str(AUDIT))
import kids1000_replay as replay
from legacy_shear import faster_projection
from legacy_free_amplitude import cached_geometry

NODES = {0.: "z0", .5: "z0.5", 1.: "z1"}
TOL = 2e-11


def halo_cell(ns, hb, foot, z):
    f = ns["F"]
    surface = ns["XL"].rsurf_com(hb, foot, z, ns["CK3"])
    assert 0 < surface < hb["rta"]
    ns["CUR"][0] = surface
    try:
        r, ref, info = ns["layout"](hb, foot, mode="Rb")
    finally:
        ns["CUR"][0] = 0.
    idx = int(np.argmin(abs(r-surface)))
    assert 0 < idx < len(r)-1 and abs(r[idx]/surface-1) < 1e-12
    baryons = ns["Bar"](hb, foot, r)
    cold_ref = ref-baryons
    charge = cold_ref[-1]
    b = baryons[idx]
    a0 = f["a0c"](foot)
    attraction = a0*surface**2/(f["G"]*f["h"])
    uncapped = f["phantom"](b,surface,a0)
    cap = charge**2/(attraction-charge) if attraction > charge else math.inf
    move = max(0., b-cap)
    assert (uncapped>charge) == (move>0)
    new_b = baryons.copy()
    fraction = 0.
    if move:
        assert info["regime"] == "galaxy"
        compact = ns["Z"]["Mb_fold"](hb,foot)
        diffuse = baryons-compact
        assert 0 < move <= diffuse[idx] and diffuse[-1] > diffuse[idx]
        fraction = move/diffuse[idx]
        root = brentq(lambda scale: f["phantom"](b-scale*diffuse[idx],surface,a0)/charge-1,0.,1.,xtol=2e-14)
        assert abs(root-fraction) < 5e-12
        new_b[:idx+1] = compact+(1.-fraction)*diffuse[:idx+1]
        returned = (diffuse[idx+1:]-diffuse[idx])/(diffuse[-1]-diffuse[idx])
        new_b[idx+1:] = baryons[idx+1:]-move*(1-returned)
        new_b[-1] = baryons[-1]
    law = f["phantom"](new_b[:idx+1],r[:idx+1],a0)
    # C(C+B) = B a0 r^2 / (Gh) in the native coordinates.
    grav = a0*r[:idx+1]**2/(f["G"]*f["h"])
    analytic = np.zeros_like(grav)
    positive = new_b[:idx+1] > 0
    analytic[positive] = 2*grav[positive]/(1+np.sqrt(1+4*grav[positive]/new_b[:idx+1][positive]))
    np.testing.assert_allclose(law,analytic,rtol=3e-12,atol=charge*3e-14)
    assert law.max() <= charge*(1+TOL)
    if move:
        assert abs(law[-1]/charge-1) < TOL
        law[-1] = charge     # The minimal transfer saturates the cap analytically.
    remaining = charge-law[-1]
    assert remaining>=0 and charge>cold_ref[idx]
    t = remaining/(charge-cold_ref[idx])
    cold_new = np.r_[law,law[-1]+t*(cold_ref[idx+1:]-cold_ref[idx])]
    total_new = cold_new+new_b
    shell_min = min(float(np.diff(q).min()) for q in (cold_new,new_b,total_new,cold_ref,new_b+cold_ref))/hb["Mta"]
    end_error = max(abs(new_b[-1]-baryons[-1]),abs(cold_new[-1]-charge),abs(total_new[-1]-hb["Mta"]))/hb["Mta"]
    assert shell_min >= -TOL and end_error < TOL
    assert all(q.min()>=-TOL*hb["Mta"] for q in (cold_new,cold_ref,new_b))
    assert np.array_equal(new_b,baryons) if not move else abs((b-new_b[idx])-move)/b < TOL
    return r, total_new, new_b-baryons, ref, dict(
        mass_Msun_h=hb["M"], regime=info["regime"], R3_over_Rta=surface/hb["rta"], initial_cold_to_supply=uncapped/charge,
        diffuse_fraction_inside_moved=fraction, moved_Msun_h=move, moved_fraction_total_baryons=move/baryons[-1],
        t=t, endpoint_error=end_error, min_shell_fraction=shell_min)


def halo_power():
    wlpath = replay.WL/"wlj2_hm.py"
    source, sep, _ = wlpath.read_text().partition('\nRES = dict(lane="WLJ2"')
    assert sep
    ns = dict(__name__="candidate",__file__=str(wlpath))
    exec(compile(source,str(wlpath),"exec"),ns)
    kh = ns["KK"]
    native = replay.read(replay.WL/"wlj2_hm.json")
    previous = replay.read(AUDIT/"kids_redshift_profile.json")
    diffuse = replay.read(AUDIT/"diffuse_budget.json")
    rows = {}
    for foot in ("canonical","alt"):
        rows[foot] = {}
        for z in NODES:
            ns["setz"](z)
            baseline = ns["ratios_case"](foot,z,"Ec3")
            base = ns["base"](foot,{})
            sub = ns["L"]
            pre = native["cases"][f"Ec3|{foot}|{z}"]
            for name in ("R_tot","R_bar","R_cold"):
                np.testing.assert_allclose(baseline[name],pre[name],rtol=0,atol=1e-11)
            transforms = base["UR"].copy()
            matched = transforms.copy()
            refined_reference = transforms.copy()
            cells = []
            for i, hb in enumerate(sub["HB"]):
                if ns["F"]["v_vir"](hb) > ns["C"].vstar_kms(foot,z):
                    continue
                r,total,db,old_ref,check = halo_cell(ns,hb,foot,z)
                cells.append(check)
                transforms[i] = sub["U_of"](r,total,kh)
                # Linear shell transform of baryon movement leaves the original cold transform exact.
                matched[i] += sub["U_of"](r,db,kh)
                refined_reference[i] = sub["U_of"](r,old_ref+db,kh)
                zero_transform = sub["U_of"](r,total,np.zeros(1))[0]
                assert abs(zero_transform/hb["Mta"]-1)<TOL and abs(sub["U_of"](r,db,np.zeros(1))[0])/hb["Mta"]<TOL
            sample = native["membership"][foot][str(z)]
            assert len(cells)==sample["n"]-sample["n_above"]
            moved = [c for c in cells if c["moved_Msun_h"]>0]
            if z==0:
                prior, = [g for g in diffuse["groups"] if g["footing"]==foot and g["z"]==0]
                archived = [v for v in prior["rows"] if v["minimum_move_Msun"]>0]
                assert len(archived)==len(moved)
                np.testing.assert_allclose([c["moved_Msun_h"]/ns["F"]["h"] for c in moved],
                                           [v["minimum_move_Msun"] for v in archived],rtol=1e-10)
            def ratio(u):
                p,_,_ = sub["spectra_ta"](u)
                return 1+(p-base["PLta"])/base["Pstd"]
            new, ref, refined = map(ratio,(transforms,matched,refined_reference))
            original = baseline["R_bar"]
            assert min(new.min(),ref.min())>0
            if not moved:
                np.testing.assert_array_equal(ref,original)
            rows[foot][z] = dict(
                n_total=len(sub["HB"]),n_slow=len(cells),n_fast=sample["n_above"],
                n_diffuse_moved=len(moved),n_slow_galaxy=sum(c["regime"]=="galaxy" for c in cells),
                max_moved_diffuse_inside=max([c["diffuse_fraction_inside_moved"] for c in cells]),
                min_shell_fraction=min(c["min_shell_fraction"] for c in cells),max_endpoint_error=max(c["endpoint_error"] for c in cells),
                ref_quadrature_max_abs=float(np.max(abs(refined-ref))),matched_ref_vs_archived_max_abs=float(np.max(abs(ref-original))),
                sampled_cold_ratios_vs_matched={str(k):float(np.interp(k,kh,new/ref)) for k in (1.,3.,10.)},
                sampled_matched_reference_over_original={str(k):float(np.interp(k,kh,ref/original)) for k in (1.,3.,10.)},
                ratios=dict(total=new.tolist(),matched_reference=ref.tolist(),original_reference=original.tolist(),historical=baseline["R_tot"].tolist()),
                changed_cells=moved)
            print("halo",foot,z,len(cells),len(moved),"R_cold(3)",rows[foot][z]["sampled_cold_ratios_vs_matched"]["3.0"],flush=True)
    return dict(k_h_Mpc=kh.tolist(),footings=rows)


def shear_tests(halos):
    native = replay.native()
    survey = native["SURV"]["KiDS"]
    k,powers,epochs,_=replay.restore()
    alpha,_=replay.response(k,powers,epochs)
    kh=np.array(halos["k_h_Mpc"])
    def project(weights,sigma):
        nodes = {}
        for z,key in NODES.items():
            p=powers[key]*((sigma/.811)**2)**alpha[z]*weights[z]
            nodes[z]=(p,p)
        obj=dict(nodes=nodes,k=k,k_lo=k[0],k_hi=math.pi*1024/400,B=np.ones_like(k))
        return obj,native["Pmat"](obj,"F")
    unity={z:np.ones_like(k) for z in NODES}
    run,p0=project(unity,.811)
    keep=survey["pubkeep"]&(native["support_mask"](survey,run,p0)>=.9)
    data=native["subset"](survey,keep)
    saved=replay.read(AUDIT/"kids_evolving_free.json")
    assert data["N"]==104 and np.array_equal(np.flatnonzero(keep),saved["mask"]["original_indices"])
    original_kernel=native["kernels"];original_cl=native["C_ell"]
    faster_projection(native,survey,p0);cached_geometry(native,survey)
    fast_kernel=native["kernels"];fast_cl=native["C_ell"]
    pins=replay.read(replay.CO2/"co2_rows.json")["P2"]
    previous=replay.read(AUDIT/"kids_redshift_profile.json")["nominal_KiDS_fits"]
    out={}
    for foot,rows in halos["footings"].items():
        result={}
        pin=pins[foot]["sigma8"]
        for case in ("original_reference","historical","matched_reference","total"):
            weights={z:np.interp(np.log(k),np.log(kh),rows[z]["ratios"][case]) for z in NODES}
            def fit(sigma,exact=False):
                _,pm=project(weights,sigma)
                native["kernels"],native["C_ell"]=(original_kernel,original_cl) if exact else (fast_kernel,fast_cl)
                f=native["fit"](survey,data,pm)
                assert np.isfinite(f["t"]).all() and np.isfinite(f["x"]).all()
                return dict(chi2=f["chi2"],chi2_data=f["chi2_data"],A_IA=f["A_IA"],dz=f["dz"])
            fid=fit(.811,True); pinned=fit(pin,True)
            if case in ("original_reference","historical"):
                oldkey="reference" if case=="original_reference" else "historical"
                archived=saved["results"][foot]["profiles"][oldkey]
                assert abs(archived["fiducial_chi2"]-fid["chi2"])<.002
                free=fit(archived["best_sigma8"],True)
                assert abs(free["chi2"]-archived["fit"]["chi2"])<.002
                scan=dict(sigma8=archived["best_sigma8"],minimum=free,source="native reevaluation at previously refined minimum")
            else:
                grid=np.linspace(.70,.90,17)
                vals=[fit(s)["chi2"] for s in grid]
                idx=int(np.argmin(vals))
                assert 0<idx<len(grid)-1
                bounds=[grid[idx-1],grid[idx+1]]
                opt=minimize_scalar(lambda s:fit(s)["chi2"],method="bounded",bounds=bounds,options=dict(xatol=2e-6))
                assert opt.success and bounds[0]<opt.x<bounds[1]
                free=fit(opt.x,True)
                assert abs(free["chi2"]-opt.fun)<.002
                scan=dict(sigma8=float(opt.x),minimum=free,grid=grid.tolist(),objective=vals,refinement_bounds=bounds,fast_minus_native=opt.fun-free["chi2"])
            result[case]=dict(fiducial=fid,pinned=pinned,free=scan)
        comparisons={}
        for numerator,denominator in (("total","matched_reference"),("total","original_reference"),
                                       ("matched_reference","original_reference"),("historical","original_reference")):
            a,b=result[numerator],result[denominator]
            comparisons[numerator+"_minus_"+denominator] = dict(
                fiducial=a["fiducial"]["chi2"]-b["fiducial"]["chi2"],
                pinned=a["pinned"]["chi2"]-b["pinned"]["chi2"],
                free=a["free"]["minimum"]["chi2"]-b["free"]["minimum"]["chi2"])
        assert abs(comparisons["historical_minus_original_reference"]["fiducial"]-previous[foot]["variants"]["baseline"]["cold_delta_chi2"])<.002
        out[foot]=dict(sigma8_pin=pin,profiles=result,comparisons=comparisons)
        print("KiDS",foot,comparisons,flush=True)
    return dict(count=data["N"],selected_zero_based=np.flatnonzero(keep).tolist(),footings=out)


if __name__=="__main__":
    out=Path(sys.argv[1])
    halo=halo_power()
    (out/"halo_power.json").write_text(json.dumps(halo,indent=2,allow_nan=False)+"\n")
    shear=shear_tests(halo)
    (out/"kids_likelihood.json").write_text(json.dumps(shear,indent=2,allow_nan=False)+"\n")
