#!/usr/bin/env python3
"""QW7_TWOFLUID_BOGOLIUBOV · R1 (G13a cluster shear), FROZEN_CRITERIA.md sections 1, 2 R1, 3, 4, 5 (T2, C1, C2).
Runs ZN4's own cluster chain through OTA1's driver (read-only, the route of QW5_CLUSTER_U_DYN/u_dyn_chain.py),
with a wrapper on zn1_fn that substitutes the mass model (S):
    M_dark(<r) = (1 - f) M_sf(<r) + f M_d,tot min(r / r_ta, 1),   f = min(1, (v_vir / v_c)^3),
    v_vir = sqrt(G (M_b(<r_ta) + M_d,tot) / r_ta),  M_sf = the record's own zn1_fn profile,  M_d,tot = M_sf(r_ta).
Jobs (NAME|f*):
    BASE      - the record's layout, wrapper off (C1)
    F0        - the wrapper with f = 0 forced in every cluster (C2 identity; twin T2 = v_c -> infinity)
    F1        - the wrapper with f = 1 forced in every cluster (the saturated end; T1-like end for R1)
    VC<v>     - the frozen model at v_c = <v> km/s (per-cluster f from that cluster's own v_vir)
Every call of the wrapper logs the cluster's v_vir, its f at the job's v_c, and the amount band at fixed radii.
    python3 -I -B r1_chain.py JOB [JOB ...]
Outputs: R1/_scratch/jobs/<JOB>.json (cache, not committed), R1/r1_chain.out (log appended).
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, os, sys, time, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "2"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
R1D = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(R1D, "..", "..", "..", ".."))
SCR = os.path.join(R1D, "_scratch"); JD = os.path.join(SCR, "jobs"); os.makedirs(JD, exist_ok=True)
os.environ["TMPDIR"] = SCR
import tempfile; tempfile.tempdir = SCR
import numpy as np
LOGF = os.path.join(R1D, "r1_chain.out")
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True)
    open(LOGF, "a").write(s + "\n")

OTP = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
ONS = {"__file__": OTP, "__name__": "ota1_lib"}
exec(compile(OT, OTP, "exec"), ONS)
import hashlib
P(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] R1 chain; OTA1 driver sha256 {hashlib.sha256(open(OTP, 'rb').read()).hexdigest()[:16]} (read-only)")

S_CODE = r"""
OTA_STAT = []; OTA_CUR = {"i": -1, "hk": ""}
_S_ORIG = zn1_fn
_BAND_R_MPC = (0.2, 0.5, 1.0, 2.0, 3.0)
def zn1_fn(foot, tag, pp, z):
    f = _S_ORIG(foot, tag, pp, z)
    if ZN1_MODE != "fs" or S_CFG["mode"] == "off": return f
    xc = "R500" not in pp; rta = float(pp["rta"]); Mb = np.asarray(pp["Mb"], float)
    MT = float(np.asarray(f(np.array([rta])), float)[0])
    Mb_rta = float(np.interp(rta, RM, Mb)) if RM[0] <= rta <= RM[-1] else float("nan")
    Mb_last = float(Mb[-1])
    Mtot = (Mb_rta if Mb_rta == Mb_rta else Mb_last) + MT
    vvir = math.sqrt(GE * Mtot / rta) / 1e3
    vvir_last = math.sqrt(GE * (Mb_last + MT) / rta) / 1e3
    if S_CFG["mode"] == "f0": fn = 0.0
    elif S_CFG["mode"] == "f1": fn = 1.0
    else: fn = min(1.0, (vvir / S_CFG["vc"]) ** S_CFG.get("expo", 3.0))
    rr = np.array([x * MPCE for x in _BAND_R_MPC]); Fs = np.asarray(f(rr), float); Fq = MT * np.minimum(rr / rta, 1.0)
    OTA_STAT.append(dict(i=(-1 if xc else OTA_CUR["i"]), hk=("xcop" if xc else OTA_CUR["hk"]), foot=foot, xcop=xc, z=float(z),
                         rta_mpc=rta / MPCE, Mb_rta_msun=Mb_rta / MSUNE, Mb_last_msun=Mb_last / MSUNE, MT_msun=MT / MSUNE,
                         vvir_kms=vvir, vvir_last_kms=vvir_last, f=fn,
                         band_sf=(Fs / MT).tolist() if MT > 0 else None, band_qp=(Fq / MT).tolist() if MT > 0 else None))
    a = fn
    def g(r):
        r = np.asarray(r, float)
        return (1.0 - a) * np.asarray(f(r), float) + a * (MT * np.minimum(r / rta, 1.0))
    return g
"""
def xfile(cfg):
    code = f"S_CFG = {cfg!r}\n" + S_CODE
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += "sub('pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]', 'OTA_CUR[\"i\"] = int(i); OTA_CUR[\"hk\"] = hk; pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]')\n"
    return ONS["G5"] + x

FEET = ("canonical", "alt")
def cfg_of(name):
    if name == "BASE": return dict(mode="off")
    if name == "F0": return dict(mode="f0")
    if name == "F1": return dict(mode="f1")
    if name.startswith("VC"): return dict(mode="vc", vc=float(name[2:]), expo=3.0)
    if name.startswith("T3VC"): return dict(mode="vc", vc=float(name[4:]), expo=2.0)
    raise SystemExit(f"unknown job {name}")

def run_job(name, fs="0.034"):
    fp = os.path.join(JD, f"{name}_{fs}.json")
    if os.path.exists(fp):
        P(f"  [{name}|{fs}] cached"); return json.load(open(fp))
    t = time.time(); cfg = cfg_of(name)
    R = ONS["run"](fs, "fs", xfile(cfg), ONS["SH"])
    O = dict(name=name, cfg=cfg, fs=fs, cells={ft: ONS["cellsf"](R, ft) for ft in FEET},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET},
             stat=R.get("ota1", []), seconds=round(time.time() - t, 1))
    json.dump(O, open(fp + ".tmp", "w"), default=float); os.replace(fp + ".tmp", fp)
    for ft in FEET:
        c = O["cells"][ft]; bad = sorted({k for h in c for k, v in c[h].items() if abs(v["Z"]) > 2})
        P(f"  [{name}|{fs}] {ft}: " + " | ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.6f} MIDb {c[h]['G-MID-b']['Z']:+.4f} OUTall {c[h]['G-OUT-all']['Z']:+.4f} MIDT1 {c[h]['G-MID-T1']['Z']:+.4f}" for h in c)
          + f" | {15 - len(bad)}/15 over2 {bad} | X-COP {O['xcop'][ft]['mean']:+.5f} {O['xcop'][ft]['rms']:.5f}")
    fv = [s["f"] for s in O["stat"]]; vv = [s["vvir_kms"] for s in O["stat"]]
    if fv:
        P(f"  [{name}|{fs}] wrapper calls {len(fv)}; v_vir km/s min {min(vv):.2f} median {float(np.median(vv)):.2f} max {max(vv):.2f}; f min {min(fv):.6f} max {max(fv):.6f}")
    P(f"  [{name}|{fs}] done in {O['seconds']:.0f} s; peak children RSS {resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e9:.2f} GB")
    return O

if __name__ == "__main__":
    for J in sys.argv[1:]:
        n, fs = (J.split("|") + ["0.034"])[:2]
        run_job(n, fs)
    P("Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
