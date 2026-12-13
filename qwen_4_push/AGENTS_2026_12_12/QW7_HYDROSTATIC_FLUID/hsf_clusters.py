#!/usr/bin/env python3
"""QW7_HYDROSTATIC_FLUID H2: G13a's 15 keys with the isothermal fluid, through CCC1's chain (ZN4 via OTA1's driver, read-only; MMR1's
substitution of the cluster source line). Source = M_b nu + M_f (SG primary; TF bracket), boundary at the chain's own pp["rta"].
(c_s, eps) per footing from hsf_main.json. The redshift used for rho_inf is the one the chain's r_ta implies through X76's formula
(1 + z = r_ta,X76(M_b,tot, 0) / pp["rta"]); its spread is printed.
    nice -n 15 python3 -I -B hsf_clusters.py      -> hsf_clusters.json / .out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."""
import json, math, os, sys, time, resource
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
T0W = time.time(); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
RES = dict(lane="QW7_HYDROSTATIC_FLUID clusters", checks={}, chain={},
           note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. NEW ASSUMPTION.")
def save():
    RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30; RES["wall_s"] = time.time() - T0W
    json.dump(RES, open(os.path.join(HERE, "hsf_clusters.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "hsf_clusters.out"), "w").write("\n".join(OUT) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(ok=bool(ok), **kw); P(f"  CHECK {name}: {'PASS' if ok else 'FAIL'} {kw}")
FEET = ("canonical", "alt"); HH = ("h0672", "h0686"); FS = ("0.034", "0.0615")
MJ = json.load(open(os.path.join(HERE, "hsf_main.json")))
FIT = {f: (MJ["fit"][f]["cs_kms"], MJ["fit"][f]["eps"]) for f in FEET}
SOLVER = open(os.path.join(HERE, "hsf_solver.py")).read()
HSF_CODE = SOLVER + r"""
OTA_STAT = []
def HSF_SRC(i, foot, hk, pp, Mh):
    m = HSF_CFG["mode"]; Mb = np.asarray(pp["Mb"], float)
    if m == "base": return Mb + Mh
    a0 = HSF_CFG["a0"][foot]; gN = HSF_G * Mb / np.maximum(RM, 1e-30) ** 2
    nu_ = 0.5 + np.sqrt(0.25 + a0 / np.maximum(gN, 1e-300)); law = Mb * nu_
    if m == "law": return law
    cs, eps = HSF_CFG["cs"][foot], HSF_CFG["eps"][foot]; rta = float(pp["rta"]); Mbt = float(np.interp(rta, RM, Mb)) if rta <= RM[-1] else float(Mb[-1])
    opz = hsf_rta(Mbt, 0.0) / rta; z = max(opz - 1.0, 0.0)
    Mf, st = hsf_fluid(RM, np.maximum(Mb, 1e-30), a0, cs * 1e3, hsf_rhoinf(eps, z), rta, Mbt=Mbt, sg=(m == "sg"))
    if HSF_CFG.get("log"):
        R5 = float(pp.get("R500", float("nan"))) * HSF_MPC
        OTA_STAT.append(dict(kind="hsf", i=int(i), hk=hk, foot=foot, st=st, opz=opz, Mbt=Mbt / HSF_MSUN, rta_mpc=rta / HSF_MPC,
                             Mf_R500_over_Mb=(float(np.interp(R5, RM, Mf) / np.interp(R5, RM, Mb)) if R5 == R5 else None),
                             Mf_rta_over_Mbt=float(np.interp(rta, RM, Mf)) / Mbt))
    return law + Mf
"""
OTP = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
ONS = {"__file__": OTP, "__name__": "ota1_lib"}; exec(compile(OT, OTP, "exec"), ONS)
def xfile(cfg):
    code = f"import math\nHSF_CFG = {cfg!r}\n" + HSF_CODE
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += "sub('V[i] = dvecN(int(i), foot, hk, pp[\"Mb\"] + Mh)', 'V[i] = dvecN(int(i), foot, hk, HSF_SRC(int(i), foot, hk, pp, Mh))')\n"
    return ONS["G5"] + x
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
KEYS15 = None
def chain(name, fs, mode, cs=None, eps=None, log=False, quiet=False):
    global KEYS15
    t = time.time(); cfg = dict(mode=mode, a0=A0, cs=cs or {f: 1000.0 for f in FEET}, eps=eps or {f: 0.0 for f in FEET}, log=log)
    R = ONS["run"](fs, "fs", xfile(cfg), ONS["SH"])
    O = dict(mode=mode, fs=fs, cs=cfg["cs"], eps=cfg["eps"], cells={ft: ONS["cellsf"](R, ft) for ft in FEET})
    if KEYS15 is None: KEYS15 = sorted(O["cells"]["canonical"]["h0672"].keys())
    for ft in FEET:
        for h in HH:
            c = O["cells"][ft][h]; O.setdefault("summary", {})[f"{ft}|{h}"] = dict(n_pass=sum(abs(c[k]["Z"]) <= 2 for k in KEYS15), over=[k for k in KEYS15 if abs(c[k]["Z"]) > 2],
                                                                                   M3=c["G-OUT-M3"]["Z"], INMall=c["G-IN-Mall"]["Z"], MIDb=c["G-MID-b"]["Z"], OUTall=c["G-OUT-all"]["Z"])
    if log: O["log"] = [x for x in R.get("ota1", []) if x.get("kind") == "hsf"]
    if not quiet:
        P(f"  [{name} f* {fs} mode {mode}] {time.time() - t:.0f} s")
        for ft in FEET:
            P(f"    {ft}: " + " | ".join(f"{h} pass {O['summary'][f'{ft}|{h}']['n_pass']}/15 M3 {O['summary'][f'{ft}|{h}']['M3']:+.2f} IN-Mall {O['summary'][f'{ft}|{h}']['INMall']:+.2f} "
                                         f"MID-b {O['summary'][f'{ft}|{h}']['MIDb']:+.2f} OUT-all {O['summary'][f'{ft}|{h}']['OUTall']:+.2f} over {O['summary'][f'{ft}|{h}']['over']}" for h in HH))
    return O
P("QW7_HYDROSTATIC_FLUID clusters (H2). Adopts nothing; changes no gate word.")
P(f"fits: {FIT}")
B = chain("BASE", "0.034", "base")
for h, ref in (("h0672", 4.408134), ("h0686", 4.073681)):
    z = B["cells"]["canonical"][h]["G-OUT-M3"]["Z"]; chk(f"K0_G13a_base|{h}", abs(z - ref) <= 1e-6, Z=z, ref=ref)
RES["chain"]["BASE|0.034"] = B; save()
MJ1 = json.load(open(os.path.join(REPO, "closure_2026_12_11", "MMR1_missing_mass_ratio", "mmr1_clusters.json")))
LAW = {}
for fs in FS:
    L = chain("LAW", fs, "law"); RES["chain"][f"LAW|{fs}"] = L; LAW[fs] = L
    ref = MJ1["chain"][f"LAW|{fs}"]["cells"]
    dz = max(abs(L["cells"][ft][h][k]["Z"] - ref[ft][h][k]["Z"]) for ft in FEET for h in HH for k in KEYS15); chk(f"K0_G13a_law_vs_MMR1|{fs}", dz <= 1e-6, max_dZ=dz)
    Z0 = chain("SG-eps0", fs, "sg", quiet=True)
    dz0 = max(abs(Z0["cells"][ft][h][k]["Z"] - L["cells"][ft][h][k]["Z"]) for ft in FEET for h in HH for k in KEYS15); chk(f"K-zero_G13a|{fs}", dz0 <= 1e-9, max_dZ=dz0)
    save()
CS = {f: FIT[f][0] for f in FEET}; EP = {f: FIT[f][1] for f in FEET}
for mode in ("sg", "tf"):
    for fs in FS:
        C = chain(f"FLUID-{mode}", fs, mode, cs=CS, eps=EP, log=(fs == "0.034")); RES["chain"][f"{mode}|{fs}"] = C
        if "log" in C:
            last = {}
            for x in C["log"]: last[(x["foot"], x["hk"], x["i"])] = x
            for ft in FEET:
                xs = [v for (f_, h_, i_), v in last.items() if f_ == ft]
                fr = [v["Mf_R500_over_Mb"] for v in xs if v["Mf_R500_over_Mb"] is not None]
                C[f"stats|{ft}"] = dict(n=len(xs), status={s: sum(v["st"] == s for v in xs) for s in ("eq", "noeq", "tf")}, opz_min=min(v["opz"] for v in xs), opz_max=max(v["opz"] for v in xs),
                                        Mf_R500_over_Mb_pct=[float(np.percentile(fr, q)) for q in (5, 25, 50, 75, 95)] if fr else None,
                                        Mf_rta_over_Mbt_max=max(v["Mf_rta_over_Mbt"] for v in xs))
                P(f"    {ft} fluid stats: {C[f'stats|{ft}']}")
            del C["log"]
        save()
# P-LYA (information only)
if "plya" in MJ and all(f in MJ["plya"] for f in FEET):
    for fs in FS:
        C = chain("P-LYA-sg", fs, "sg", cs={f: MJ["plya"][f]["cs_kms"] for f in FEET}, eps={f: MJ["plya"][f]["eps"] for f in FEET}); RES["chain"][f"plya|{fs}"] = C; save()
P(f"done ({time.time() - T0W:.0f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB). Information only; adopts nothing.")
save()
