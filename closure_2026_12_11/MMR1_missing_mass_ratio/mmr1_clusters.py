#!/usr/bin/env python3
"""MMR1 (FROZEN_CRITERIA.md, committed alone first): R = M_obs / M_B on G13a's cluster stacks.
ZN4's chain through OTA1's driver (read-only, as FXG13 A6 runs it). One substitution in X73's text:
    V[i] = dvecN(int(i), foot, hk, pp["Mb"] + Mh)  ->  V[i] = dvecN(int(i), foot, hk, MMR_SRC(int(i), foot, hk, pp, Mh))
MMR_SRC: mode base -> pp["Mb"] + Mh (the record; K0); law -> pp["Mb"] nu(G pp["Mb"] / (RM^2 a0)) (form B's law on the baryons
alone, no cold charge); newton -> pp["Mb"] (K0-law). Logs per cluster: z, R500, r_ta, the enclosed baryons on a fixed radius
grid, and the reference C* row (DC_), so that stack variables are formed offline with the grader's own band weights.
    nice -n 15 python3 -I -B mmr1_clusters.py   -> mmr1_clusters.json / .out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import json, math, os, sys, time, resource, hashlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
T0W = time.time(); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
RES = dict(lane="MMR1 clusters", criteria="222076ffe0", checks={}, chain={},
           note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
def save():
    RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30; RES["wall_s"] = time.time() - T0W
    json.dump(RES, open(os.path.join(HERE, "mmr1_clusters.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "mmr1_clusters.out"), "w").write("\n".join(OUT) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(ok=bool(ok), **kw); P(f"  CHECK {name}: {'PASS' if ok else 'FAIL'} {kw}")
FEET = ("canonical", "alt"); HH = ("h0672", "h0686")
RLOG = np.geomspace(0.05, 12.0, 60)          # Mpc, the logging grid for M_b(<r)

MMR_CODE = r"""
OTA_STAT = []
def MMR_SRC(i, foot, hk, pp, Mh):
    m = MMR_CFG["mode"]; Mb = np.asarray(pp["Mb"], float)
    if MMR_CFG.get("log") and foot in ("canonical", "alt"):
        _MPC = 3.0856775814913673e22; _MS = 1.98847e30
        rl = np.array(MMR_CFG["rlog"]) * _MPC
        OTA_STAT.append(dict(kind="mmr", i=int(i), hk=hk, foot=foot, z=float(NX["CL"][int(i)]["z"]), R500_mpc=float(pp.get("R500", float("nan"))),
                             rta_mpc=float(pp["rta"]) / _MPC, Mbt=float(Mb[-1]) / _MS, Mb_rlog=[float(x) / _MS for x in np.interp(rl, RM, Mb)],
                             RM_max_mpc=float(RM[-1]) / _MPC, C=[float(x) for x in DC_[(foot, hk)][int(i)]], T3M=int(T3M[int(i)])))
    if m == "base": return Mb + Mh
    if m == "newton": return Mb
    a0 = MMR_CFG["a0"][foot]; gN = 6.6743e-11 * Mb / np.maximum(RM, 1e-30) ** 2
    nu = 0.5 + np.sqrt(0.25 + a0 / np.maximum(gN, 1e-300))
    return Mb * nu
"""
OTP = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
ONS = {"__file__": OTP, "__name__": "ota1_lib"}; exec(compile(OT, OTP, "exec"), ONS)
def xfile(cfg):
    code = f"MMR_CFG = {cfg!r}\n" + MMR_CODE
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += "sub('V[i] = dvecN(int(i), foot, hk, pp[\"Mb\"] + Mh)', 'V[i] = dvecN(int(i), foot, hk, MMR_SRC(int(i), foot, hk, pp, Mh))')\n"
    return ONS["G5"] + x
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def chain(name, fs, mode, log=False):
    t = time.time(); cfg = dict(mode=mode, a0=A0, log=log, rlog=RLOG.tolist())
    R = ONS["run"](fs, "fs", xfile(cfg), ONS["SH"])
    O = dict(mode=mode, fs=fs, cells={ft: ONS["cellsf"](R, ft) for ft in FEET}, xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET})
    stat = [s for s in R.get("ota1", []) if s.get("kind") == "mmr"]
    P(f"  [{name} f* {fs} mode {mode}] {time.time() - t:.0f} s; logged {len(stat)} cluster rows")
    for ft in FEET:
        c = O["cells"][ft]
        P(f"    {ft}: " + " | ".join(f"{h} " + " ".join(f"{k[2:]} meas {c[h][k]['meas']:.3f} pred {c[h][k]['pred']:.3f} R {c[h][k]['meas'] / c[h][k]['pred']:.3f}"
                                                   for k in ("G-OUT-M1", "G-OUT-M2", "G-OUT-M3", "G-IN-Mall")) for h in HH))
    RES["chain"][f"{name}|{fs}"] = O
    if log: RES["log"] = stat; RES["rlog_mpc"] = RLOG.tolist()
    save(); return O
P("MMR1 clusters: G13a stacks with form B's law on the baryons alone. Adopts nothing; changes no gate word.")
B = chain("BASE", "0.034", "base")
for h, ref in (("h0672", 4.408134), ("h0686", 4.073681)):
    z = B["cells"]["canonical"][h]["G-OUT-M3"]["Z"]; chk(f"K0_G13a|{h}", abs(z - ref) <= 1e-6, Z=z, ref=ref)
for ft in FEET: chk(f"K0_xcop_line|{ft}", abs(B["xcop"][ft]["mean"] - 0.0129) <= 1e-4, **B["xcop"][ft])
chain("LAW", "0.034", "law", log=True)
chain("NEWTON", "0.034", "newton")
chain("LAW", "0.0615", "law")
P(f"done ({time.time() - T0W:.0f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB). Information only; adopts nothing.")
save()
