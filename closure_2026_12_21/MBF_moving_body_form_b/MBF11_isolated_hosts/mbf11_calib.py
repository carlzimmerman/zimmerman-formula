#!/usr/bin/env python3
"""MBF11 B-3 calibration (information): bodies released from rest at g_X = 1.191329e-12 m/s^2 (the Milky Way's actual
external field, hunt item 81 / EFC1), multi-stream, effect (ii), start S-EFE, mu_K = 0, back-reaction "selfb", with
MBF5's core copied here (mbf11_core.py, mbf11_run.py). Criteria: CANDIDATES.md section 3.

  nice -n 10 python3 mbf11_calib.py --list
  OMP_NUM_THREADS=1 nice -n 10 python3 mbf11_calib.py --job MW_canonical_main
  MBF11_MUTATE=2 OMP_NUM_THREADS=1 nice -n 10 python3 mbf11_calib.py --job MW_canonical_MUT2   (push dropped)

Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; the charge is cold dark energy."""
import argparse
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import mbf11_mw as MW  # noqa: E402

A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G_X = 1.191329216231256e-12                       # EFC1 efc1_results.json g_tot (item 81's vector sum)
M_MW = 6.6814e10                                  # census total (MWI1 KA1, EFC1)
M_DW = 4.0e8
RH_DW_KPC = 1.0                                   # stated choice (CANDIDATES section 3)
PLUMMER_RH = 1.0 / math.sqrt(2.0 ** (2.0 / 3.0) - 1.0)   # r_h / a = 1.3048
RHO_BAR_SI = 5.41 * 0.0224 * 1.87847e-26          # cosmic mean charge density, kg/m^3 (MBF5 hc1_params)
GRADED = (0.25, 0.5, 1.0, 2.0, 3.0)


def menc(r, a):
    return r ** 3 / (r * r + a * a) ** 1.5


def r_edge_scaled(xe, a):
    """Plummer radius (scaled) where g_N = menc / r^2 equals xe (outside the peak of g_N)."""
    lo, hi = max(a, 1e-6), 1e7
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if menc(mid, a) / mid ** 2 > xe:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def body_params(body, footing, gx=G_X):
    a0 = A0[footing]
    if body == "MW":
        rh, Mt = MW.half_mass_radius()
        M = M_MW
    else:
        rh, M = RH_DW_KPC, M_DW
    GM = MW.G * M * MW.MSUN
    rM = math.sqrt(GM / a0)                       # m
    vM = (GM * a0) ** 0.25
    tM = rM / vM
    rM_kpc = rM / MW.KPC
    xe = gx / a0
    a = rh / PLUMMER_RH / rM_kpc
    rX = r_edge_scaled(xe, a)
    r4X = r_edge_scaled(4 * xe, a)
    tf_pred = {g: 2.3 * math.sqrt(2 * g * rX / xe) for g in GRADED}
    tend = 2.2 * 2.3 * math.sqrt(2 * 3.0 * rX / xe)
    tend = 2.0 * math.ceil(tend / 2.0)
    rho = RHO_BAR_SI * rM ** 3 / (M * MW.MSUN)
    return dict(body=body, footing=footing, M=M, rh_kpc=rh, rM_kpc=rM_kpc, vM_kms=vM / 1e3, tM_Myr=tM / MW.GYR * 1e3,
                xe=xe, a=a, rin=0.05 * a, rX=rX, r4X=r4X, rgr=[g * rX for g in GRADED], tf_pred=tf_pred, tend=tend,
                rhoG=rho, rX_kpc=rX * rM_kpc, r4X_kpc=r4X * rM_kpc,
                tf_pred_Gyr={g: tf_pred[g] * tM / MW.GYR for g in GRADED})


def jobs():
    J = {}
    for body in ("MW", "DW"):
        for fo in ("canonical", "alt"):
            J[f"{body}_{fo}_main"] = dict(body=body, footing=fo, amode="selfb", res="xlo", rout=2000.0, tagx="main")
        J[f"{body}_canonical_MUT2"] = dict(body=body, footing="canonical", amode="selfb", res="xlo", rout=2000.0,
                                           tagx="mut2", tend=100.0, mut="2")
    J["MW_canonical_fixed"] = dict(body="MW", footing="canonical", amode="fixed", res="xlo", rout=2000.0, tagx="fixed")
    J["MW_canonical_lo"] = dict(body="MW", footing="canonical", amode="selfb", res="lo", rout=2000.0, tagx="lo")
    J["MW_canonical_box"] = dict(body="MW", footing="canonical", amode="selfb", res="xlo", rout=8000.0, tagx="box")
    # added after the main runs kept the charge (DEPARTURES): the main runs repeated with the driver's momentum
    # diagnostic (P_charge), to audit d/dt [M_b V + P_charge] = M_b g_ext (U1 T3); physics unchanged
    for fo in ("canonical", "alt"):
        J[f"MW_{fo}_audit"] = dict(body="MW", footing=fo, amode="selfb", res="xlo", rout=2000.0, tagx="audit")
    # information, added after the main runs (DEPARTURES): the Milky-Way-like body released at reading (i)'s field
    # (item 81 as a Newtonian source: 0.11930 a0 canonical, 0.10804 a0 alt; mbf11_counts.out), where SPARC galaxies are
    # exposed in B-2; and at the median reading (i) field of the 109 Chae galaxies (7.808e-12 canonical, 8.553e-12 alt)
    GI = {"canonical": 0.11930 * A0["canonical"], "alt": 0.10804 * A0["alt"]}
    GM = {"canonical": 7.808e-12, "alt": 8.553e-12}
    for fo in ("canonical", "alt"):
        J[f"MW_{fo}_readingI"] = dict(body="MW", footing=fo, amode="selfb", res="xlo", rout=2000.0, tagx="readingI", gx=GI[fo])
        J[f"MW_{fo}_sparcmed"] = dict(body="MW", footing=fo, amode="selfb", res="xlo", rout=2000.0, tagx="sparcmed", gx=GM[fo])
    # information, added after the runs above: two fields between the kept and the drained cases (canonical only)
    for xe in (0.025, 0.045):
        J[f"MW_canonical_xe{int(round(xe * 1000)):03d}"] = dict(body="MW", footing="canonical", amode="selfb", res="xlo",
                                                                rout=2000.0, tagx="between", gx=xe * A0["canonical"])
    return J


def argv_of(job):
    p = body_params(job["body"], job["footing"], job.get("gx", G_X))
    tend = job.get("tend", p["tend"])
    return p, ["--name", job["body"], "--footing", job["footing"], "--kind", "plummer", "--plummer_a", repr(p["a"]),
               "--xe", repr(p["xe"]), "--W", "0", "--rhoG", repr(p["rhoG"]), "--effect", "ii", "--sign", "1",
               "--reading", "MS", "--start", "efe", "--res", job["res"], "--rin", repr(p["rin"]),
               "--rout", repr(job["rout"]), "--rgr"] + [repr(x) for x in p["rgr"]] + [
               "--tend", repr(tend), "--dtout", "2.0", "--amode", job["amode"], "--wallcap", "5400",
               "--tagx", job["tagx"]]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--job", default="")
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    J = jobs()
    if a.list or not a.job:
        for k, v in J.items():
            p, av = argv_of(v)
            print(k, json.dumps({kk: (round(vv, 5) if isinstance(vv, float) else vv) for kk, vv in p.items()
                                  if kk not in ("tf_pred", "tf_pred_Gyr", "rgr")}))
        sys.exit(0)
    job = J[a.job]
    want = job.get("mut", "0")
    if os.environ.get("MBF11_MUTATE", "0") != want:
        sys.exit(f"job {a.job} needs MBF11_MUTATE={want}")
    import mbf11_run as R  # noqa: E402
    p, av = argv_of(job)
    args = R.parser().parse_args(av)
    o = R.run(args)
    print(a.job, "tag", o.get("tag"), "runtime %.0f s" % o.get("runtime_s", 0), "breakdown", o.get("breakdown"))
