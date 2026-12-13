#!/usr/bin/env python3
"""QW6_CLUSTER_FILAMENT_WHIM escapes (b) and (c), graded through ZN4's own chain via OTA1's driver.
FROZEN_CRITERIA.md committed alone as b87d93ebbd.

  (b) WHIM: the census misses f_miss of the true baryons inside r_ta; the record's own census audit puts them
      at 1.5-2.5 R200c, rho_whim ~ r^-2 there.  The baryon profile is augmented by that shell and the cold
      budget follows the TRUE baryon mass with the cosmic share (M_cold = X M_b,true).
  (c) N1: mu_eff^2(rho_c) = lambda' rho_c; the held state rho = rho_0/(1 + lambda (Phi-Phi_ta)), lambda fixed
      once by mu_eff(rho at 0.9 r_ta) = 0.8/Mpc (QW5_CLUSTER_U_DYN's own held-state anchor), normalised to
      C_rec at r_ta.

The wrapper rewrites zn1_fn exactly as QW5_CLUSTER_U_DYN's u_dyn_chain.py did (read-only on the record).
  python3 -I -B qw6_chain.py [JOB ...]      default: WHIM|0.034 N1|0.034
Writes qw6_chain.json / qw6_chain.out.  No network; one thread per job.
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, math, os, resource, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
T0 = time.time(); LOG = []
RES = dict(lane="QW6_CLUSTER_FILAMENT_WHIM", criteria="b87d93ebbd", jobs={}, checks={}, notes=[])
_p = os.path.join(HERE, "qw6_chain.json")
if os.path.exists(_p):
    try:
        _o = json.load(open(_p)); RES["jobs"] = _o.get("jobs", {}); RES["notes"] = _o.get("notes", [])
        LOG.append(f"resumed: {len(RES['jobs'])} jobs")
    except Exception as e:
        LOG.append(f"resume skipped ({e})")

def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.bool_): return bool(o)
    return str(o)

def save():
    RES["seconds"] = round(time.time() - T0, 1)
    RES["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
    RES["children_rss_gb"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e9
    json.dump(RES, open(os.path.join(HERE, "qw6_chain.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, "qw6_chain.out"), "w").write("\n".join(LOG) + "\n")

def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw)
    P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")

FEET = ("canonical", "alt"); HH = ("h0672", "h0686")
P("QW6_CLUSTER_FILAMENT_WHIM escapes (b) WHIM and (c) N1, through ZN4's own chain.  Adopts nothing.")
OTP = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
ONS = {"__file__": OTP, "__name__": "ota1_lib"}
exec(compile(OT, OTP, "exec"), ONS)

S_CODE = r'''
OTA_STAT = []; OTA_CUR = {"i": -1, "hk": ""}
_S_ORIG = zn1_fn
_NAT_X = NAT_RRAT
_G_SI = 4.302e-9          # Mpc (km/s)^2 / Msun

def _phi_of(r, Mb):
    """spherical baryon potential (km/s)^2 on the grid, relative to the outermost node."""
    r = np.asarray(r, float); Mb = np.asarray(Mb, float)
    dM = np.diff(Mb); integ = dM / r[1:]
    tail = np.concatenate([[0.0], np.cumsum(integ[::-1])[::-1]])
    return -_G_SI * (Mb / r + tail)

def _whim_prof(r, r200, Mwhim, rta):
    """rho ~ r^-2 on [1.5, 2.5] R200c; mass inside r is Mwhim (r-r1)/(r2-r1), truncated at r_ta."""
    r1, r2 = 1.5 * r200, 2.5 * r200
    r = np.asarray(r, float)
    x = np.clip((np.minimum(r, r2) - r1) / max(r2 - r1, 1e-12), 0.0, 1.0)
    return Mwhim * x, (r1, r2)

def _n1_profile(rgrid, Mb, rta, Ct, lam):
    """held state rho = rho0/(1 + lam (Phi - Phi_ta)), normalised to Ct; returns (r, M(<r))."""
    Phi = _phi_of(rgrid, Mb)
    Pta = float(np.interp(math.log(rta), np.log(rgrid), Phi))
    dPhi = Phi - Pta                     # <= 0 inside r_ta
    shape = 1.0 / (1.0 + lam * dPhi)
    rho_r = np.where(rgrid <= rta, shape, 0.0)
    vol = 4 * math.pi * rgrid ** 2 * rho_r
    # cumulative by trapezoid on the (possibly log) grid
    Mc = np.concatenate([[0.0], np.cumsum(4 * math.pi * 0.5 * (rgrid[1:] ** 2 * rho_r[1:] + rgrid[:-1] ** 2 * rho_r[:-1]) * np.diff(rgrid))])
    Mt = float(Mc[-1])
    if Mt <= 0: return rgrid, np.zeros_like(rgrid), Phi
    return rgrid, Mc * (Ct / Mt), Phi

def zn1_fn(foot, tag, pp, z):
    mode = S_CFG["mode"]
    if mode == "whim" and pp.get("Mb") is not None:
        Mb = np.asarray(pp["Mb"], float); r = RM
        Mfs, Rfs, thr = zn1_m200_fs(Mb, float(z)); r200 = Rfs if Rfs is not None else float("nan")
        if r200 == r200 and r200 > 0:
            cens = float(np.interp(math.log(max(float(pp["rta"]), RM[0])), np.log(RM), Mb))
            Mw = S_CFG["fmiss"] / (1.0 - S_CFG["fmiss"]) * cens
            add, (r1, r2) = _whim_prof(RM, r200, Mw, float(pp["rta"]))
            pp["Mb"] = Mb + add                       # in place: the caller's pp["Mb"] + Mh sees it
            pp["Mfair"] = _NAT_X * float(np.interp(math.log(max(float(pp["rta"]), RM[0])), np.log(RM), pp["Mb"]))
            REC.append(dict(i=OTA_CUR["i"], hk=OTA_CUR["hk"], foot=foot, r200_mpc=float(r200), r1=r1, r2=r2,
                            Mwhim=float(Mw), Mb_census=float(cens), Mfair_new=float(pp["Mfair"])))
        return _S_ORIG(foot, tag, pp, z)
    if mode == "n1" and pp.get("Mb") is not None:
        rta = float(pp["rta"]); Ct = float(pp["Mfair"]); Mb = np.asarray(pp["Mb"], float)
        rg, Mc, Phi = _n1_profile(RM, Mb, rta, Ct, S_CFG["lam"])
        REC.append(dict(i=OTA_CUR["i"], hk=OTA_CUR["hk"], foot=foot, lam=S_CFG["lam"], Ct=float(Ct),
                        Mtot=float(Mc[-1]), rho_frac=float(np.interp(math.log(min(0.9 * rta, RM[-1])), np.log(rg), 1.0 / (1.0 + S_CFG["lam"] * (Phi - float(np.interp(math.log(rta), np.log(rg), Phi))))))))
        lr = np.log(rg)
        return lambda rr: np.interp(np.log(np.minimum(np.asarray(rr, float), rta)), lr, Mc)
    return _S_ORIG(foot, tag, pp, z)

REC = []
'''

def xfile(cfg):
    code = f"S_CFG = {cfg!r}\nS_CFG.setdefault('mode','off')\nREC = []\n" + S_CODE
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += "sub('pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]', 'OTA_CUR[\"i\"] = int(i); OTA_CUR[\"hk\"] = hk; pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]')\n"
    x += "sub('_OUT.update(ma1=_st,', '_OUT[\"qw6_rec\"] = globals().get(\"REC\", []); _OUT.update(ma1=_st,')\n"
    return ONS["G5"] + x

def badkeys(c):
    return sorted({k for h in c for k, v in c[h].items() if abs(v["Z"]) > 2})

def run_job(name, fs, cfg):
    t = time.time(); R = ONS["run"](fs, "fs", xfile(cfg), ONS["SH"])
    O = dict(cfg=cfg, fs=fs, cells={ft: ONS["cellsf"](R, ft) for ft in FEET},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET},
             qw6_rec=R.get("qw6_rec", []), zn1=R.get("zn1", {}), groups={ft: R["grader"][ft]["groups"]["Z"] for ft in FEET})
    P(f"  [{name} f* {fs}] done in {time.time() - t:.0f} s; records {len(O['qw6_rec'])}")
    for ft in FEET:
        c = O["cells"][ft]; bad = badkeys(c)
        P(f"    {ft}: " + " | ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} Mall {c[h]['G-OUT-Mall']['Z']:+.3f} "
                                    f"MIDb {c[h]['G-MID-b']['Z']:+.3f} OUTall {c[h]['G-OUT-all']['Z']:+.3f} "
                                    f"MIDT1 {c[h]['G-MID-T1']['Z']:+.3f}" for h in c)
          + f" | {15-len(bad)} of 15, over 2: {bad} | X-COP mean {O['xcop'][ft]['mean']:+.4f} rms {O['xcop'][ft]['rms']:.4f}")
    RES["jobs"][f"{name}|{fs}"] = O
    save()
    return O

CFG = {"BASE": dict(mode="off"),
       "WHIM": dict(mode="whim", fmiss=0.14),
       "WHIM5": dict(mode="whim", fmiss=0.50),
       "WHIM00": dict(mode="whim", fmiss=0.0),
       "N1": dict(mode="n1", lam=None),
       "N1C": dict(mode="n1", lam="constant")}
JOBS = sys.argv[1:] or ["WHIM|0.034", "N1|0.034"]

# lambda for N1: fixed ONCE by qw6_geom.py from the median cluster's outskirt density (criteria section 3)
LAM = None
try:
    LG = json.load(open(os.path.join(HERE, "qw6_geom.json")))
    LAM = float(LG["n1_lambda"]["lam"])
    P(f"lambda from qw6_geom.json: {LAM:.6e} (reference {LG['n1_lambda']['ref']}, mu2 {LG['n1_lambda']['mu2_at_ref']:.6f} 1/Mpc^2)")
except Exception as e:
    P(f"lambda not read from qw6_geom.json ({e}); N1 cannot run")
for J in JOBS:
    name, fs = J.split("|")
    if f"{name}|{fs}" in RES["jobs"]:
        P(f"  [{name}|{fs}] already done"); continue
    cfg = dict(CFG[name])
    if name == "N1":
        if LAM is None: raise SystemExit("N1 needs lambda from qw6_geom.json")
        cfg["lam"] = LAM
    run_job(name, fs, cfg)

nf = sum(1 for c in RES["checks"].values() if not c["pass_"])
P(f"checks: {len(RES['checks']) - nf} pass, {nf} fail.  done [{time.time() - T0:.0f} s]")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
save()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
