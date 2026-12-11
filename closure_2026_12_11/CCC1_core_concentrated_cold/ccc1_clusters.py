#!/usr/bin/env python3
"""CCC1 (FROZEN_CRITERIA.md, committed alone first): G13a with the gated core, through ZN4's chain via OTA1's driver
(read-only), MMR1's substitution of X73's line:  V[i] = dvecN(int(i), foot, hk, CCC_SRC(...)).
CCC_SRC modes: base -> pp["Mb"] + Mh (record, K0); law -> Mb nu (MMR1, K0); core -> Mb nu + g eta M_b,tot r^2/(r + s r_M)^2
(additive) or (Mb + g M_c) nu(...) (bracket L). M_b,tot = M_b(<R500) on the chain's profile; gate g = 1 iff
v_Phi = sqrt(-Phi_b(0)) > v_th (ccc1_main.json). (eta, s) per footing from the X-COP fit (ccc1_main.json).
P2 (information only): a grid over (eta, s) on the canonical h0672 f* 0.034 cell, minimum of the sum of Z^2 over 15 keys.
    nice -n 15 python3 -I -B ccc1_clusters.py   -> ccc1_clusters.json / .out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import json, math, os, sys, time, resource
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
T0W = time.time(); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
RES = dict(lane="CCC1 clusters", criteria="0a4372ee08", checks={}, chain={}, p2={},
           note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
def save():
    RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30; RES["wall_s"] = time.time() - T0W
    json.dump(RES, open(os.path.join(HERE, "ccc1_clusters.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "ccc1_clusters.out"), "w").write("\n".join(OUT) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(ok=bool(ok), **kw); P(f"  CHECK {name}: {'PASS' if ok else 'FAIL'} {kw}")
FEET = ("canonical", "alt"); HH = ("h0672", "h0686"); FS = ("0.034", "0.0615")
MJ = json.load(open(os.path.join(HERE, "ccc1_main.json"))); VTH = MJ["gate"]["v_th"]
FIT = {m: {f: (MJ["fit"][f"{f}|{m}|primary"]["eta"], MJ["fit"][f"{f}|{m}|primary"]["s"]) for f in FEET} for m in ("add", "law")}

CCC_CODE = r"""
OTA_STAT = []
def CCC_SRC(i, foot, hk, pp, Mh):
    m = CCC_CFG["mode"]; Mb = np.asarray(pp["Mb"], float)
    if m == "base": return Mb + Mh
    G_ = 6.6743e-11; a0 = CCC_CFG["a0"][foot]; gN = G_ * Mb / np.maximum(RM, 1e-30) ** 2
    nu_ = 0.5 + np.sqrt(0.25 + a0 / np.maximum(gN, 1e-300))
    if m == "law": return Mb * nu_
    R5 = float(pp.get("R500", float("nan"))) * 3.0856775814913673e22; Mbt = float(np.interp(R5, RM, Mb)) if R5 == R5 else float(Mb[-1]); rta = float(pp["rta"])
    r1 = float(RM[0]); v2 = G_ * (Mb[0] / (2 * r1) + np.trapz(Mb / RM ** 2, RM) + Mb[-1] / RM[-1]); vphi = math.sqrt(max(v2, 0.0)) / 1e3
    g = (1.0 if Mbt / 1.98847e30 > CCC_CFG["mth"] else 0.0) if CCC_CFG.get("mth") else (1.0 if vphi > CCC_CFG["vth"] else 0.0)
    eta, s = CCC_CFG["eta"][foot], CCC_CFG["s"][foot]; a = s * math.sqrt(G_ * Mbt / a0)
    Mc = g * eta * Mbt * RM ** 2 / (RM + a) ** 2
    if foot in ("canonical", "alt") and CCC_CFG.get("log"):
        OTA_STAT.append(dict(kind="ccc", i=int(i), hk=hk, foot=foot, vphi=vphi, g=g, Mbt=Mbt / 1.98847e30, Mb_rta=float(np.interp(rta, RM, Mb)) / 1.98847e30,
                             rta_mpc=rta / 3.0856775814913673e22, R500_mpc=float(pp.get("R500", float("nan"))), a_mpc=a / 3.0856775814913673e22, RMmax_mpc=float(RM[-1]) / 3.0856775814913673e22,
                             Mc_rta=float(g * eta * Mbt * rta ** 2 / (rta + a) ** 2) / 1.98847e30))
    if m == "core_add": return Mb * nu_ + Mc
    Ms = Mb + Mc; gS = G_ * Ms / np.maximum(RM, 1e-30) ** 2
    return Ms * (0.5 + np.sqrt(0.25 + a0 / np.maximum(gS, 1e-300)))
"""
OTP = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
ONS = {"__file__": OTP, "__name__": "ota1_lib"}; exec(compile(OT, OTP, "exec"), ONS)
def xfile(cfg):
    code = f"import math\nCCC_CFG = {cfg!r}\n" + CCC_CODE
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += "sub('V[i] = dvecN(int(i), foot, hk, pp[\"Mb\"] + Mh)', 'V[i] = dvecN(int(i), foot, hk, CCC_SRC(int(i), foot, hk, pp, Mh))')\n"
    return ONS["G5"] + x
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
KEYS15 = None
def chain(name, fs, mode, eta=None, s=None, log=False, quiet=False):
    global KEYS15
    t = time.time(); cfg = dict(mode=mode, a0=A0, vth=VTH, eta=eta or {f: 0.0 for f in FEET}, s=s or {f: 1.0 for f in FEET}, log=log)
    R = ONS["run"](fs, "fs", xfile(cfg), ONS["SH"])
    O = dict(mode=mode, fs=fs, eta=cfg["eta"], s=cfg["s"], cells={ft: ONS["cellsf"](R, ft) for ft in FEET},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET})
    if KEYS15 is None: KEYS15 = sorted(O["cells"]["canonical"]["h0672"].keys())
    for ft in FEET:
        for h in HH:
            c = O["cells"][ft][h]; O.setdefault("summary", {})[f"{ft}|{h}"] = dict(n_pass=sum(abs(c[k]["Z"]) <= 2 for k in KEYS15), over=[k for k in KEYS15 if abs(c[k]["Z"]) > 2],
                                                                                   M3=c["G-OUT-M3"]["Z"], INMall=c["G-IN-Mall"]["Z"], MIDb=c["G-MID-b"]["Z"], OUTall=c["G-OUT-all"]["Z"])
    stat = [x for x in R.get("ota1", []) if x.get("kind") == "ccc"]
    if log: O["log"] = stat
    if not quiet:
        P(f"  [{name} f* {fs} mode {mode}] {time.time() - t:.0f} s")
        for ft in FEET:
            P(f"    {ft}: " + " | ".join(f"{h} pass {O['summary'][f'{ft}|{h}']['n_pass']}/15 M3 {O['summary'][f'{ft}|{h}']['M3']:+.2f} IN-Mall {O['summary'][f'{ft}|{h}']['INMall']:+.2f} "
                                         f"MID-b {O['summary'][f'{ft}|{h}']['MIDb']:+.2f} OUT-all {O['summary'][f'{ft}|{h}']['OUTall']:+.2f} over {O['summary'][f'{ft}|{h}']['over']}" for h in HH))
    return O, R
P("CCC1 clusters: G13a with the gated core. Adopts nothing; changes no gate word.")
P(f"v_th {VTH:.1f} km/s; X-COP fits: add {FIT['add']}, law {FIT['law']}")
B, RB = chain("BASE", "0.034", "base")
for h, ref in (("h0672", 4.408134), ("h0686", 4.073681)):
    z = B["cells"]["canonical"][h]["G-OUT-M3"]["Z"]; chk(f"K0_G13a_base|{h}", abs(z - ref) <= 1e-6, Z=z, ref=ref)
for ft in FEET: chk(f"K0_xcop_line_base|{ft}", abs(B["xcop"][ft]["mean"] - 0.0129) <= 1e-4, **B["xcop"][ft])
# X-COP rows: the chain's rows equal the rows this lane fits on
rows = RB["footings"]["canonical"].get("rows", [])
mine = sorted((round(r[2], 6), r[3], r[4]) for r in MJ["xcop"]["rows"]); theirs = sorted((round(v["r_kpc"], 6), v["MHSE_Msun"], v["Mb_Msun"]) for v in rows)
dm = max((abs(a[1] / b[1] - 1) + abs(a[2] / b[2] - 1) + abs(a[0] - b[0])) for a, b in zip(mine, theirs)) if len(mine) == len(theirs) else float("inf")
dd = max(abs(v["d"] - math.log10(v["MHSE_Msun"] / (v["Mb_Msun"] + v["Mh_Msun"]))) for v in rows) if rows else float("inf")
chk("K0_xcop_rows_equal_chain", len(mine) == len(theirs) == 35 and dm <= 1e-9 and dd <= 1e-9, n_mine=len(mine), n_chain=len(theirs), max_rel=dm, max_d_formula=dd)
RES["chain"]["BASE|0.034"] = B; save()
MJ1 = json.load(open(os.path.join(REPO, "closure_2026_12_11", "MMR1_missing_mass_ratio", "mmr1_clusters.json")))
for fs in FS:
    L, _ = chain("LAW", fs, "law"); RES["chain"][f"LAW|{fs}"] = L
    ref = MJ1["chain"][f"LAW|{fs}"]["cells"]
    dz = max(abs(L["cells"][ft][h][k]["Z"] - ref[ft][h][k]["Z"]) for ft in FEET for h in HH for k in KEYS15)
    chk(f"K0_G13a_law_vs_MMR1|{fs}", dz <= 1e-6, max_dZ=dz)
    Z0, _ = chain("CORE-eta0", fs, "core_add", eta={f: 0.0 for f in FEET}, s={f: 1.0 for f in FEET}, quiet=True)
    dz0 = max(abs(Z0["cells"][ft][h][k]["Z"] - L["cells"][ft][h][k]["Z"]) for ft in FEET for h in HH for k in KEYS15)
    chk(f"K-zero_G13a|{fs}", dz0 <= 1e-9, max_dZ=dz0)
    save()
for mode, tag in (("core_add", "add"), ("core_law", "law")):
    for fs in FS:
        eta = {f: FIT[tag][f][0] for f in FEET}; s = {f: FIT[tag][f][1] for f in FEET}
        C, _ = chain(f"CORE-{tag}", fs, mode, eta=eta, s=s, log=(fs == "0.034"))
        RES["chain"][f"CORE-{tag}|{fs}"] = C
        if fs == "0.034":
            lg = [x for x in C["log"]]; last = {}
            for x in lg: last[(x["foot"], x["hk"], x["i"])] = x
            for ft in FEET:
                xs = [v for (f_, h_, i_), v in last.items() if f_ == ft]
                gon = sum(v["g"] for v in xs); bud = [v["Mc_rta"] / (5.41 * v["Mb_rta"]) for v in xs if v["g"] > 0]
                vph = [v["vphi"] for v in xs]
                RES["chain"][f"CORE-{tag}|{fs}"][f"gate_budget|{ft}"] = dict(n=len(xs), n_on=gon, vphi_min=min(vph), vphi_median=float(np.median(vph)),
                                                                             budget_ratio_median=float(np.median(bud)) if bud else None, budget_ratio_max=float(max(bud)) if bud else None,
                                                                             n_over_budget=int(sum(b > 1 for b in bud)),
                                                                             Mbrta_over_Mbt_median=float(np.median([v["Mb_rta"] / v["Mbt"] for v in xs])),
                                                                             a_mpc_median=float(np.median([v["a_mpc"] for v in xs])))
                P(f"    {ft} gate/budget: {RES['chain'][f'CORE-{tag}|{fs}'][f'gate_budget|{ft}']}")
        save()
# ---------------- P2 (information only): fit on G13a canonical h0672 f* 0.034
P("P2 (information only): grid on the canonical h0672 f* 0.034 cell")
grid = []
for s_ in (0.1, 0.3, 1.0, 2.0, 4.0):
    for e_ in (0.25, 0.5, 1.0, 2.0, 4.0, 8.0):
        C, _ = chain("P2", "0.034", "core_add", eta={"canonical": e_, "alt": e_}, s={"canonical": s_, "alt": s_}, quiet=True)
        c = C["cells"]["canonical"]["h0672"]; sz = float(sum(c[k]["Z"] ** 2 for k in KEYS15))
        grid.append(dict(eta=e_, s=s_, sumZ2=sz, n_pass=C["summary"]["canonical|h0672"]["n_pass"], M3=c["G-OUT-M3"]["Z"], over=C["summary"]["canonical|h0672"]["over"],
                         alt_n_pass=C["summary"]["alt|h0672"]["n_pass"]))
        P(f"  P2 eta {e_:<5} s {s_:<4} sumZ2 {sz:8.2f} pass {grid[-1]['n_pass']}/15 M3 {grid[-1]['M3']:+.2f} over {grid[-1]['over']}")
        RES["p2"]["grid"] = grid; save()
bst = min(grid, key=lambda g: g["sumZ2"]); RES["p2"]["best"] = bst; P(f"P2 best: {bst}")
P(f"done ({time.time() - T0W:.0f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB). Information only; adopts nothing.")
save()
