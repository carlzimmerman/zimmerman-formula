#!/usr/bin/env python3
"""QW5_CLUSTER_U_DYN chain scan (FROZEN_CRITERIA.md, committed alone as bd27f3caa5).
Runs ZN4's own cluster chain through OTA1's driver (read-only, exactly as FXG13 A3 did), with a wrapper on
zn1_fn:
  BASE    - the record's own layout (no change)
  IDENT   - the same profile cut at r_ta (must reproduce BASE)
  U       - U-shape: min(M_b,t Mph(min(r,r_ta)/r_M), C_rec)
  B:a     - the one-parameter transfer family C_a = (1-a) C_rec(r) + a U(r)  (budget exact at r_ta)
Grading: ZN4's 15 keys in four cells (f* x h), both footings side by side (never pooled) + X-COP.
Per cluster it also records the U-shape requirement numbers: r_s, the record's charge fraction inside r_s,
the baryon fraction inside r_s, f_need = C_rec/(X M_b(<r_s)), and the sign of the record's density gradient
on (r_s, r_ta) (fraction of nodes with d ln rho / d ln r > 0).
  python3 -I -B u_dyn_chain.py [job ...]     default: all jobs below
Writes u_dyn_chain.json / u_dyn_chain.out in this folder only.  Information only; adopts nothing; changes no
gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.  No network.
"""
import json, math, os, resource, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
T0 = time.time(); LOG = []
RES = dict(lane="QW5_CLUSTER_U_DYN", criteria="bd27f3caa5", jobs={}, checks={}, stat={}, notes=[])
_prev = os.path.join(HERE, "u_dyn_chain.json") if "HERE" in globals() else None
if _prev and os.path.exists(_prev):
    try:
        _old = json.load(open(_prev))
        RES["jobs"] = _old.get("jobs", {})
        RES["notes"] = _old.get("notes", [])
        LOG.append(f"resumed from {os.path.basename(_prev)}: {len(RES['jobs'])} jobs already done")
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
    json.dump(RES, open(os.path.join(HERE, "u_dyn_chain.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, "u_dyn_chain.out"), "w").write("\n".join(LOG) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw)
    P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")

FEET = ("canonical", "alt"); HH = ("h0672", "h0686")
X_SHARE = 5.41
P("QW5_CLUSTER_U_DYN chain scan: ZN4's own chain via OTA1's driver, read-only.  Adopts nothing; changes no gate word.")

# ------------------------------------------------------------------ the driver text, exactly A3's route
OTP = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
ONS = {"__file__": OTP, "__name__": "ota1_lib"}
exec(compile(OT, OTP, "exec"), ONS)
import hashlib
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
P(f"OTA1 driver sha256 {sha(OTP)[:16]} (read-only); ZN4 shapes read by the driver itself.")

S_CODE = r"""
OTA_STAT = []; OTA_CUR = {"i": -1, "hk": ""}
_S_ORIG = zn1_fn
_A0S = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def _mph(x):
    x = np.asarray(x, float); return np.sqrt(0.25 + x * x) - 0.5
def _density_sign_frac(prof, rs, rta, n=48):
    r = np.geomspace(min(rs, 0.98 * rta), rta, n)
    C = np.asarray(prof(r), float)
    rho = np.diff(C) / (r[1:] ** 3 - r[:-1] ** 3)
    ok = rho > 0
    slope = np.diff(np.log(np.where(ok, rho, np.nan))) / np.diff(np.log(0.5 * (r[1:] + r[:-1])))
    sl = slope[np.isfinite(slope)]
    return (float(np.mean(sl > 0)) if sl.size else float("nan"), float(np.median(sl)) if sl.size else float("nan"))
def zn1_fn(foot, tag, pp, z):
    f = _S_ORIG(foot, tag, pp, z)
    if ZN1_MODE != "fs" or S_CFG["mode"] == "off": return f
    xc = "R500" not in pp; rta = float(pp["rta"]); Mbt = float(np.asarray(pp["Mb"], float)[-1])
    MT = float(np.asarray(f(np.array([rta])), float)[0])
    rM = math.sqrt(GE * Mbt / _A0S[foot]); xta = rta / rM
    c = MT / Mbt; xs = math.sqrt((c + 0.5) ** 2 - 0.25); reached = xs < xta; rs = min(xs, xta) * rM
    Mb_s = float(np.interp(min(rs, rta), RM, pp["Mb"])) if RM[0] <= min(rs, rta) <= RM[-1] else float("nan")
    rec = dict(i=(-1 if xc else OTA_CUR["i"]), hk=("xcop" if xc else OTA_CUR["hk"]), foot=foot, xcop=xc,
               Mbt_msun=Mbt / 1.98847e30, rta_mpc=rta / MPCE, xta=xta, share=MT / Mbt, xs=xs,
               rs_over_rta=min(xs / xta, 1.0), rs_mpc=rs / MPCE, reached=bool(reached),
               k1=float(np.asarray(f(np.array([rta])), float)[0] / MT - 1),
               c_rs_frac=float(np.asarray(f(np.array([min(rs, rta)])), float)[0] / MT),
               mb_frac=(Mb_s / Mbt if Mb_s == Mb_s else float("nan")),
               f_need=(MT / (5.41 * Mb_s) if (Mb_s == Mb_s and Mb_s > 0) else float("nan")),
               rho_rise_frac=np.nan, rho_logslope=np.nan)
    if reached and S_CFG["mode"] in ("S", "B"):
        rec["rho_rise_frac"], rec["rho_logslope"] = _density_sign_frac(f, rs, rta)
    OTA_STAT.append(rec)
    if S_CFG["mode"] == "ident":
        g = lambda r: np.asarray(f(np.minimum(np.asarray(r, float), rta)), float); return g
    cap = S_CFG.get("capm", 1.0) * MT
    U = lambda r: np.minimum(Mbt * _mph(np.minimum(np.asarray(r, float), rta) / rM), cap)
    if S_CFG["mode"] == "S":
        g = U
    elif S_CFG["mode"] == "B":
        a = S_CFG["alpha"]
        g = lambda r: (1.0 - a) * np.asarray(f(r), float) + a * U(r)
    elif S_CFG["mode"] == "INV":
        # twin T1: the mirrored profile 2 C_rec - U (negative density)
        g = lambda r: 2.0 * MT - U(r)
    else:
        g = lambda r: np.asarray(f(np.minimum(np.asarray(r, float), rta)), float)
    return g
"""
def xfile(cfg):
    code = f"S_CFG = {cfg!r}\n" + S_CODE
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += "sub('pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]', 'OTA_CUR[\"i\"] = int(i); OTA_CUR[\"hk\"] = hk; pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]')\n"
    return ONS["G5"] + x

def badkeys(c):
    return sorted({k for h in c for k, v in c[h].items() if abs(v["Z"]) > 2})

def run_job(name, fs, cfg):
    t = time.time(); R = ONS["run"](fs, "fs", xfile(cfg), ONS["SH"])
    O = dict(cfg=cfg, fs=fs, cells={ft: ONS["cellsf"](R, ft) for ft in FEET},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET},
             stat=R.get("ota1", []))
    P(f"  [{name} f* {fs}] done in {time.time() - t:.0f} s")
    for ft in FEET:
        c = O["cells"][ft]; bad = badkeys(c)
        P(f"    {ft}: " + " | ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} Mall {c[h]['G-OUT-Mall']['Z']:+.3f} MIDb {c[h]['G-MID-b']['Z']:+.3f} OUTall {c[h]['G-OUT-all']['Z']:+.3f} MIDT1 {c[h]['G-MID-T1']['Z']:+.3f}" for h in c)
          + f" | {15 - len(bad)} of 15, over 2: {bad} | X-COP mean {O['xcop'][ft]['mean']:+.4f} rms {O['xcop'][ft]['rms']:.4f}")
    RES["jobs"][f"{name}|{fs}"] = O
    save()
    return O

JOBS = sys.argv[1:] or ["BASE|0.034", "BASE|0.0615", "U|0.034", "U|0.0615", "IDENT|0.034",
                        "B0.15|0.034", "B0.30|0.034", "B0.45|0.034", "B0.60|0.034", "B0.75|0.034", "B0.90|0.034"]
CFG = dict(mode="off")
def cfg_of(name):
    if name == "BASE": return dict(mode="off")
    if name == "IDENT": return dict(mode="ident")
    if name == "U": return dict(mode="S", capm=1.0)
    if name == "INV": return dict(mode="INV")
    if name.startswith("B"):
        return dict(mode="B", alpha=float(name[1:]), capm=1.0)
    raise SystemExit(f"unknown job {name}")
for J in JOBS:
    if "|" not in J: raise SystemExit(f"job must be NAME|f*, got {J}")
    name, fs = J.split("|")
    if f"{name}|{fs}" in RES["jobs"]:
        P(f"  [{name}|{fs}] already in this run"); continue
    run_job(name, fs, cfg_of(name))

# ------------------------------------------------------------------ checks on the reproduction
def get(n, fs="0.034"): return RES["jobs"].get(f"{n}|{fs}")
B = get("BASE"); U = get("U"); ID = get("IDENT")
if B is not None:
    for h, ref in (("h0672", 4.408134), ("h0686", 4.073681)):
        z = B["cells"]["canonical"][h]["G-OUT-M3"]["Z"]
        chk(f"K0_chain_base|canonical|{h}", abs(z - ref) <= 1e-6, Z=z, ref=ref)
    for ft in FEET:
        x = B["xcop"][ft]
        chk(f"K0_chain_xcop|{ft}", abs(x["mean"] - 0.0129) <= 1e-4 and abs(x["rms"] - 0.0750) <= 1e-4, **x)
if B is not None and ID is not None:
    d = max(abs(ID["cells"][ft][h][k]["Z"] - B["cells"][ft][h][k]["Z"]) for ft in FEET for h in ID["cells"][ft] for k in ID["cells"][ft][h])
    chk("K1_ident_reproduces_base", d <= 1e-9, max_abs_dZ=d)
if U is not None:
    ref = {("canonical", "h0672"): 0.551, ("canonical", "h0686"): 0.328, ("alt", "h0672"): -0.299, ("alt", "h0686"): -0.447}
    for (ft, h), r in ref.items():
        z = U["cells"][ft][h]["G-OUT-M3"]["Z"]
        chk(f"K3_u_reproduces_A3|{ft}|{h}", abs(z - r) <= 1e-3, Z=z, ref_A3=r)
    for ft, (rm, rr) in (("canonical", (0.1918, 0.2090)), ("alt", (0.1342, 0.1561))):
        x = U["xcop"][ft]
        chk(f"K3_u_xcop|{ft}", abs(x["mean"] - rm) <= 1e-3 and abs(x["rms"] - rr) <= 1e-3, mean=x["mean"], rms=x["rms"], ref=[rm, rr])
    st = [s for s in U["stat"] if s.get("reached")]
    if st:
        chk("K4_total_counted_once", max(abs(s["k1"]) for s in st) <= 1e-9, max_rel=max(abs(s["k1"]) for s in st), n_reached=len(st), n=len(U["stat"]))

# per-cluster requirement summary (medians over reached entries, per footing and group)
def med(v):
    v = [x for x in v if x == x]; return float(np.median(v)) if v else float("nan")
REQ = {}
src = U if U is not None else B
if src is not None:
    for ft in FEET:
        for grp, sel in (("KiDS", lambda s: not s["xcop"]), ("X-COP", lambda s: s["xcop"])):
            v = [s for s in src["stat"] if sel(s) and s["foot"] == ft and s.get("reached")]
            if not v: continue
            REQ[f"{grp}|{ft}"] = dict(n=len(v), rs_mpc_median=med([s["rs_mpc"] for s in v]), rs_over_rta_median=med([s["rs_over_rta"] for s in v]),
                                      share_median=med([s["share"] for s in v]), c_rs_frac_median=med([s["c_rs_frac"] for s in v]),
                                      mb_frac_median=med([s["mb_frac"] for s in v]), f_need_median=med([s["f_need"] for s in v]),
                                      rho_rise_frac_median=med([s["rho_rise_frac"] for s in v]),
                                      rho_rise_frac_max=float(np.max([s["rho_rise_frac"] for s in v])) if any(s["rho_rise_frac"] == s["rho_rise_frac"] for s in v) else float("nan"),
                                      rho_logslope_median=med([s["rho_logslope"] for s in v]),
                                      dM_142_median=med([s.get("dM_142", float("nan")) for s in v]))
            P(f"  REQ {grp} [{ft}] n {len(v)}: r_s {REQ[f'{grp}|{ft}']['rs_mpc_median']:.3f} Mpc ({REQ[f'{grp}|{ft}']['rs_over_rta_median']:.3f} r_ta); "
              f"record C(<r_s)/C_rec {REQ[f'{grp}|{ft}']['c_rs_frac_median']:.3f}; M_b(<r_s)/M_b,t {REQ[f'{grp}|{ft}']['mb_frac_median']:.3f}; "
              f"f_need {REQ[f'{grp}|{ft}']['f_need_median']:.2f}; rho rising outward at {REQ[f'{grp}|{ft}']['rho_rise_frac_median']:.2f} of nodes (max {REQ[f'{grp}|{ft}']['rho_rise_frac_max']:.2f})")
RES["requirement"] = REQ
save()
P(f"\ndone [{time.time() - T0:.0f} s]; peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e9:.2f} GB, children {resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/1e9:.2f} GB.")
P("Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
save()
