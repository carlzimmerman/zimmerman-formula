"""Post-adoption kinematic audit. Run from any directory with python3 -B transport_check.py.

Rank-match the source cold charge to XJ1's exact endpoint. Positive displacements
carry an initially interior reference shell out to R3. No velocity is evolved.
The analytic cumulatives below are checked against the native XJ1 profile at
every radial node, including R3. Profiles are reconstructed with XJ1's two
actual speed tests, including cases where the adopted one-switch reading differs.
"""
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
XJ = ROOT / "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface"
CSD = ROOT / "closure_2026_11_14/CSD1_charge_delivery_at_the_caustic"
sys.path.insert(0, str(XJ))
import xj1_lib2 as xj


def cumulatives(F, halo, footing, regime):
    """Return reference and pre-junction law-layout cumulatives in native mass units."""
    rta, mta = halo["rta"], halo["Mta"]
    fb, a0 = F["FB"], F["a0c"](footing)
    def nfw(y):
        return np.log1p(y) - y / (1 + y)

    if regime == "galaxy":
        cold = (1 - fb) * mta
        X = F["Xsh"](footing)
        mb = cold / X
        rM = math.sqrt(F["G"] * mb * F["h"] / a0)

        def ref(r):
            return cold * nfw(r / halo["rs"]) / nfw(rta / halo["rs"])

        def phantom(r):
            x = r / rM
            return np.minimum(2 * mb * x*x / (1 + np.hypot(1, 2*x)), cold)

        rem = max(0., cold - phantom(rta))
        def inside(r):
            return phantom(r) + rem * r / rta

        return ref, inside

    # FRZ1's cluster layout extends the reference mass outside r200c.
    r2, m2 = halo["r200c"], halo["M200c"]
    share = (1-fb) * m2
    v = F["v_vir"](halo)
    fc = min(max(0.5 * (1 - (F["VST"][footing]/v)**2), 0.), 1.)
    W = 1.5*v*v / (1.5*v*v + F["CS_IGM"]**2)
    energy = (1-fc)*share
    def inner_nfw(r):
        return share * nfw(np.minimum(r,r2)/halo["rs"]) / nfw(r2/halo["rs"])

    def outside(r):
        return np.where(r > r2, F["M_L"](halo, r) - m2, 0.)

    def ref(r):
        return inner_nfw(r) + outside(r)

    def phantom(r):
        mb = F["bar_cum"](halo, fb*m2, r, r2, 0.1)
        return np.minimum(W * F["phantom"](mb, r, a0), energy)

    rem = max(0., energy - phantom(rta))
    def inside(r):
        return fc*inner_nfw(r) + phantom(r) + rem*r/rta + outside(r)

    return ref, inside


def derivative_ratio(inside, ref, R, t, step):
    # Inner/outer one-sided, second order; correct even if the first derivative jumps.
    inner = 3*inside(R) - 4*inside(R-step) + inside(R-2*step)
    outer = -3*ref(R) + 4*ref(R+step) - ref(R+2*step)
    return float(inner/(t*outer))


def read_cell(record, F, halo, foot, z, make_profile):
    radii, total, info = make_profile(halo)
    regime = info["regime"]
    R, rta, t = info["R_set"], halo["rta"], info["t"]
    ref, inside = cumulatives(F, halo, foot, regime)
    target_at_R, source_at_R = inside(R), ref(R)
    def target(r):
        return np.where(r<=R, inside(r), target_at_R+t*(ref(r)-source_at_R))

    capacity = ref(rta)
    assert 0 < R < rta and t > 0 and 0 < target_at_R < capacity
    assert abs((capacity-target_at_R)/(capacity-source_at_R) - t) < 2e-10
    assert abs(source_at_R/target_at_R - info["s"]) < 2e-10
    native = total - record["Bar"](halo, foot, radii)
    residual = float(np.max(np.abs(target(radii)-native))/capacity)
    assert residual < 3e-12
    probes = np.unique(np.r_[0.,rta*np.geomspace(1e-5,1.,201),R])
    assert np.all(np.diff(target(probes))>0) and np.all(np.diff(ref(probes))>0)
    assert abs(target(rta)/capacity-1) < 1e-12
    origin = brentq(lambda x: ref(x*rta)/capacity-target_at_R/capacity,0.,1.,xtol=1e-14)*rta
    inverse_error = abs(ref(origin)-target_at_R)/capacity
    assert inverse_error < 1e-13
    step = min(R,rta-R) * 1e-4
    ratio = derivative_ratio(inside,ref,R,t,step/4)
    comparison = derivative_ratio(inside,ref,R,t,step/2)
    assert abs(ratio-comparison)/ratio < 1e-6
    physical = 1000/((1+z)*F["h"])
    return dict(regime=regime, logMb=math.log10(record["Mb_fold"](halo,foot)/F["h"]),
                v_km_s=F["v_vir"](halo), R3_kpc=R*physical, origin_kpc=origin*physical,
                delta_kpc=(R-origin)*physical, delta_over_R3=1-origin/R, t=t,
                source_over_target=source_at_R/target_at_R,
                h=ratio, h_fd_relative_change=abs(ratio-comparison)/ratio,
                profile_error_over_capacity=residual, inverse_error_over_capacity=inverse_error)


def main():
    record=xj.X.rec()
    xj.install()
    F=record["F"]
    csd_file=CSD/"csd1_ref.json"
    csd=json.loads(csd_file.read_text())
    summary, profiles = [], {}
    for z in (0.,2.2,3.,4.4):
        record["set_z"](z)
        for foot in ("canonical","alt"):
            cutoff=xj.X.vstar(foot,z)
            native=xj.exact_fn(foot,z,cutoff,xj.COL_K[3])
            rows=[read_cell(record,F,halo,foot,z,native) for halo in record["L"]["HB"]
                  if F["v_vir"](halo)<=cutoff]
            key=f"{foot}_z{z:g}"
            galaxies=[r for r in rows if r["regime"]=="galaxy"]
            clusters=[r for r in rows if r["regime"]=="cluster"]
            galaxies.sort(key=lambda r:r["logMb"])
            masses=[r["logMb"] for r in galaxies]
            def interpolate(logmass, field):
                return float(np.interp(logmass,masses,[r[field] for r in galaxies]))
            named=[]
            for mass,stored in csd["table"][key]["rows"].items():
                lm=float(mass)
                if stored["status"] != "settled": continue
                if not masses[0] <= lm <= masses[-1]:
                    named.append(dict(logMb=lm, status="outside native galaxy-layout mass grid",
                                      CSD1_D3=stored["D_3"]))
                    continue
                s=10**np.interp(lm,masses,np.log10([r["source_over_target"] for r in galaxies]))
                assert abs(s-stored["D_3"])<1e-9
                named.append(dict(logMb=lm, status="interpolated inside galaxy layout", CSD1_D3=float(s),
                                  **{k:interpolate(lm,k) for k in ("delta_kpc","delta_over_R3","h","t","R3_kpc")}))
            summary.append(dict(footing=foot,z=z,outer_speed_cut_km_s=cutoff,native_layout_cut_km_s=F["VST"][foot],
                                n_galaxy=len(galaxies),n_cluster_inside_outer_cut=len(clusters),
                                max_native_galaxy_logMb=masses[-1],
                                min_native_cluster_logMb=min((r["logMb"] for r in clusters),default=None),
                                h_min=min(r["h"] for r in rows),h_max=max(r["h"] for r in rows),named=named))
            profiles[key]=rows
    files=(XJ/"xj1_lib2.py",CSD/"csd1_ref.py",csd_file,
           ROOT/"closure_2026_11_10/FRZ1_forest_redistribution_at_z/frz1_hm.py",
           ROOT/"closure_2026_11_10/FZS1_forest_settled_radius/fzs1_hm.py")
    hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    result=dict(scope="XJ1 active numerical grid at the four CSD1 redshifts; endpoint radial mass transport only",
                h_definition="B'(R3-)/(t C_ref'(R3+)); source and target densities across the junction use native baryon subtraction",
                delta_definition="R3 minus reference radius enclosing target mass at R3; positive means outward",
                sources_sha256=hashes, summary=summary, native_cells=profiles)
    (HERE/"transport_check.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("Verified",sum(map(len,profiles.values())),"native XJ1 profiles and inverses")


if __name__=="__main__":
    main()
