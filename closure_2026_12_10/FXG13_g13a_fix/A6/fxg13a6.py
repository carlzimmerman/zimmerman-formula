#!/usr/bin/env python3
"""FXG13 A6 (FROZEN_CRITERIA.md, committed alone first): audit of the G13a grader's data-model assumptions.
ZN4's chain via OTA1's driver, read-only; a wrapper inserted before X73's grade_clusters adds W_i DeltaSigma_2h(R_bin) from
KRR1's own esd_2h (krr1.py text exec'd in a private namespace), switches the model miscentring off (size arm), and logs per
cluster z and the C* band sums so that the Sigma_crit n(z) factor (F1 C5d), the boost convention and m are applied offline.
    nice -n 15 python3 -I -B fxg13a6.py [MUTATE]  -> fxg13a6.json / .out (MUTATE -> fxg13a6_MUTATE.*)
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import json, math, os, sys, time, resource, hashlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = "MUTATE" in sys.argv[1:]; SUF = "_MUTATE" if MUT else ""
T0W = time.time(); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
RES = dict(lane="FXG13 A6", criteria="a14d4ec77d", mutate_run=MUT, checks={}, chain={}, arms={}, words={},
           note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
def save():
    RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30; RES["wall_s"] = time.time() - T0W
    json.dump(RES, open(os.path.join(HERE, f"fxg13a6{SUF}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"fxg13a6{SUF}.out"), "w").write("\n".join(OUT) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(ok=bool(ok), **kw); P(f"  CHECK {name}: {'PASS' if ok else 'FAIL'} {kw}")
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
FEET = ("canonical", "alt"); HH = ("h0672", "h0686")
KRR = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread", "krr1.py")
F1J = json.load(open(os.path.join(REPO, "rebuild_2026_10_22", "F1_cluster_cores", "f1_cluster_cores_results.json")))
FZ = {float(k): v for k, v in F1J["C5d_F"].items()}; BOOST = {hk: np.array(F1J["boost"][hk]) for hk in HH}
BANDS = {"INNER": [0, 1, 2], "MID": [3, 4, 5], "OUTER": [6, 7]}
P(f"FXG13 A6{' MUTATE' if MUT else ''}: G13a grader assumption audit. Adopts nothing; changes no gate word.")
P(f"  krr1.py sha256 {sha(KRR)[:16]}; F1 C5d F(z_l) {FZ}; F1 boost OUTER {[list(np.round(BOOST[h][6:], 3)) for h in HH]}")

# ---------------------------------------------------------------- K1: KRR1's EH P(k) exec'd privately reproduces its sigma_8
KT = open(KRR)
KT = KT.read()
def krr_ns():
    ns = {"np": np, "math": math, "json": json, "os": os, "REPO": REPO, "P": (lambda *a, **k: None)}
    a = KT.index("G = 6.6743e-11; MS = 1.98847e30"); b = KT.index("def Xlaw(x)")
    exec(compile(KT[a:b], KRR, "exec"), ns)
    a = KT.index("Q15 = json.load("); b = KT.index("# ---------------- stacked models with corrections")
    exec(compile(KT[a:b], KRR, "exec"), ns)
    ns["RN"] = np.geomspace(0.01, 6.0, 160)          # krr1.py's own projection grid
    return ns
KN = krr_ns()
s8 = {f: KN["SIG8"][f] for f in FEET}
chk("K1_krr1_sigma8", abs(s8["canonical"] - 0.8450) <= 1e-4 and abs(s8["alt"] - 0.8448) <= 1e-4, sigma8=s8, krr1_printed={"canonical": 0.8450, "alt": 0.8448})

# ---------------------------------------------------------------- the wrapper inserted into X73's text
A6_CODE = r"""
OTA_STAT = []
_A6 = {}
def _a6_ns():
    if "ns" in _A6: return _A6["ns"]
    import json as _j, math as _m
    KT_ = open(A6_CFG["krr"]).read(); ns = {"np": np, "math": _m, "json": _j, "os": os, "REPO": A6_CFG["repo"], "P": (lambda *a, **k: None)}
    a = KT_.index("G = 6.6743e-11; MS = 1.98847e30"); b = KT_.index("def Xlaw(x)"); exec(compile(KT_[a:b], "krr1", "exec"), ns)
    a = KT_.index("Q15 = json.load("); b = KT_.index("# ---------------- stacked models with corrections"); exec(compile(KT_[a:b], "krr1", "exec"), ns)
    ns["RN"] = np.geomspace(0.01, 6.0, 160); _E = np.logspace(np.log10(0.15), np.log10(3.0), 9); ns["RR"] = np.sqrt(_E[1:] * _E[:-1])
    _A6["ns"] = ns; return ns
def A6_TERM(i, foot, hk, pp, Mh):
    _MPC = 3.0856775814913673e22; _MS = 1.98847e30
    cl = NX["CL"][i]; z = float(cl["z"]); W = NX["DAT"][hk]["W"][i]
    if A6_CFG.get("log"):
        OTA_STAT.append(dict(kind="cl", i=int(i), hk=hk, foot=foot, z=z, C=[float(x) for x in bsum(DC_[(foot, hk)][i])]))
    m = A6_CFG["mode"]
    if m in ("off", "nomis"): return 0.0
    rta = float(pp["rta"]); Mbt = float(np.asarray(pp["Mb"], float)[-1]); Crta = float(np.interp(rta, RM, np.asarray(Mh, float)))
    if m in ("rta", "noex"):
        Mhalo = (Mbt + Crta) / _MS; rex = (rta / _MPC) if m == "rta" else 0.0
    elif m == "r200":
        Mfs, R2, thr = zn1_m200_fs(pp["Mb"], z)
        if Mfs is None: return 0.0
        Mhalo = float(Mfs) / _MS; rex = float(R2) / _MPC
    ns = _a6_ns(); b = ns["tinker_b"](foot, Mhalo, z); ds = ns["esd_2h"](foot, z, b, rex)
    OTA_STAT.append(dict(kind="2h", i=int(i), hk=hk, foot=foot, z=z, bias=float(b), Mh=float(Mhalo), rex=float(rex), ds=[float(x) for x in ds]))
    return W * ds
"""
OTP = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
ONS = {"__file__": OTP, "__name__": "ota1_lib"}; exec(compile(OT, OTP, "exec"), ONS)
def xfile(cfg):
    code = f"A6_CFG = {cfg!r}\n" + A6_CODE
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += "sub('V[i] = dvecN(int(i), foot, hk, pp[\"Mb\"] + Mh)', 'V[i] = dvecN(int(i), foot, hk, pp[\"Mb\"] + Mh) + A6_TERM(int(i), foot, hk, pp, Mh)')\n"
    x += "sub('So = O_(P_(rho), pp[\"dmpc\"])', 'So = O_(P_(rho), (0.0 if A6_CFG[\"mode\"] == \"nomis\" else pp[\"dmpc\"]))')\n"
    return ONS["G5"] + x
def badkeys(c): return sorted({k for h in c for k, v in c[h].items() if abs(v["Z"]) > 2})
def chain(name, fs, cfg):
    t = time.time(); R = ONS["run"](fs, "fs", xfile(cfg), ONS["SH"])
    O = dict(cfg=cfg, fs=fs, cells={ft: ONS["cellsf"](R, ft) for ft in FEET}, xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET},
             stat=R.get("ota1", []))
    P(f"  [{name} f* {fs}] {time.time() - t:.0f} s")
    for ft in FEET:
        c = O["cells"][ft]; bad = badkeys(c)
        P(f"    {ft}: " + " | ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} MID-b {c[h]['G-MID-b']['Z']:+.2f} OUT-all {c[h]['G-OUT-all']['Z']:+.2f}" for h in c)
          + f" | {15 - len(bad)} of 15, over 2: {bad} | X-COP {O['xcop'][ft]['mean']:+.4f} / {O['xcop'][ft]['rms']:.4f}")
    two = [s for s in O["stat"] if s.get("kind") == "2h"]
    if two:
        for ft in FEET:
            v = [s for s in two if s["foot"] == ft]
            P(f"    {ft} 2-halo: n {len(v)}, bias median {np.median([s['bias'] for s in v]):.2f}, M_h median {np.median([s['Mh'] for s in v]):.2e}, r_ex median {np.median([s['rex'] for s in v]):.2f} Mpc; "
              f"DeltaSigma_2h at the OUTER bins (Msun/pc^2) median {np.median([s['ds'][6] for s in v]):+.3f} / {np.median([s['ds'][7] for s in v]):+.3f}")
    RES["chain"][f"{name}|{fs}"] = {k: ({a: b for a, b in v.items() if a not in ("krr", "repo")} if k == "cfg" else v) for k, v in O.items() if k != "stat"}   # no absolute paths in outputs
    return O
BASECFG = dict(krr=KRR, repo=REPO)
JOBS = ([("BASE", "0.034", dict(mode="off", log=True)), ("A1", "0.034", dict(mode="rta")), ("NOEX", "0.034", dict(mode="noex"))] if MUT else
        [("BASE", "0.034", dict(mode="off", log=True)), ("BASE", "0.0615", dict(mode="off")), ("A1", "0.034", dict(mode="rta")), ("A1", "0.0615", dict(mode="rta")),
         ("A2", "0.034", dict(mode="r200")), ("A2", "0.0615", dict(mode="r200")), ("NOMIS", "0.034", dict(mode="nomis")), ("NOMIS", "0.0615", dict(mode="nomis"))])
O_ = {}
for name, fs, cfg in JOBS:
    O_[f"{name}|{fs}"] = O = chain(name, fs, {**BASECFG, **cfg})
    if name == "BASE" and fs == "0.034":
        for h, ref in (("h0672", 4.408134), ("h0686", 4.073681)):
            chk(f"K0_chain_base|{h}", abs(O["cells"]["canonical"][h]["G-OUT-M3"]["Z"] - ref) <= 1e-6, Z=O["cells"]["canonical"][h]["G-OUT-M3"]["Z"], ref=ref)
        for ft in FEET: chk(f"K0_xcop|{ft}", abs(O["xcop"][ft]["mean"] - 0.0129) <= 1e-4, **O["xcop"][ft])
        LOGCL = [s for s in O["stat"] if s.get("kind") == "cl"]
    if name in ("A1", "A2", "NOEX"):
        for ft in FEET:
            b = O_[f"BASE|{fs}"]["xcop"][ft]; chk(f"K2_xcop_unchanged|{name}|{fs}|{ft}", abs(O["xcop"][ft]["mean"] - b["mean"]) <= 1e-12 and abs(O["xcop"][ft]["rms"] - b["rms"]) <= 1e-12, **O["xcop"][ft])
    save()

# ---------------------------------------------------------------- offline data-side arms: (c1) Sigma_crit n(z), (c2) boost clip, (c3) m +- 0.02
# key -> (band, cluster set); sets from the record: M terciles over all clusters by Mgas500 (T3M), KT keys on the X-ray-temperature subset
# The C* band sums per cluster are logged; the subset / tercile labels are rebuilt from the log the same way as X73 (see below).
Fz = lambda z: float(np.interp(z, sorted(FZ), [FZ[k] for k in sorted(FZ)]))
def fbar(foot, hk, band, ids=None):
    v = [s for s in LOGCL if s["foot"] == foot and s["hk"] == hk and (ids is None or s["i"] in ids)]
    bi = ("INNER", "MID", "OUTER").index(band); w = np.array([s["C"][bi] for s in v]); f = np.array([Fz(s["z"]) for s in v])
    return float((w * f).sum() / w.sum())
BAND_OF = lambda k: "INNER" if k.startswith("G-IN") else ("MID" if k.startswith("G-MID") else "OUTER")
def scale_cells(c, foot, kind, sgn=+1):
    out = {}
    for h in c:
        out[h] = {}
        for k, v in c[h].items():
            band = BAND_OF(k)
            if kind == "c1": fac = fbar(foot, h, band)
            elif kind == "c1max": fac = max(FZ.values())
            elif kind == "c2": fac = 1.0 / float(BOOST[h][BANDS[band]].mean())
            elif kind == "c3": fac = 1.0 + 0.02 * sgn
            meas, s = v["meas"] * fac, v["s"] * fac
            out[h][k] = dict(meas=meas, s=s, pred=v["pred"], Z=(meas - v["pred"]) / s, fac=fac)
    return out
ARMS = {}
for fs in (("0.034",) if MUT else ("0.034", "0.0615")):
    for ft in FEET:
        ARMS[(ft, fs, "base")] = O_[f"BASE|{fs}"]["cells"][ft]
        ARMS[(ft, fs, "a1")] = O_[f"A1|{fs}"]["cells"][ft]
        if not MUT:
            ARMS[(ft, fs, "a2 (new assumption)")] = O_[f"A2|{fs}"]["cells"][ft]
            ARMS[(ft, fs, "b miscentring off (size)")] = O_[f"NOMIS|{fs}"]["cells"][ft]
            ARMS[(ft, fs, "c1")] = scale_cells(O_[f"BASE|{fs}"]["cells"][ft], ft, "c1")
            ARMS[(ft, fs, "c1 at max F (bound)")] = scale_cells(O_[f"A1|{fs}"]["cells"][ft], ft, "c1max")
            ARMS[(ft, fs, "a1+c1")] = scale_cells(O_[f"A1|{fs}"]["cells"][ft], ft, "c1")
            ARMS[(ft, fs, "c2 boost clip")] = scale_cells(O_[f"BASE|{fs}"]["cells"][ft], ft, "c2")
            ARMS[(ft, fs, "c3 m +0.02")] = scale_cells(O_[f"BASE|{fs}"]["cells"][ft], ft, "c3", +1)
            ARMS[(ft, fs, "c3 m -0.02")] = scale_cells(O_[f"BASE|{fs}"]["cells"][ft], ft, "c3", -1)
        else:
            ARMS[(ft, fs, "MUTATE r_ex 0")] = O_[f"NOEX|{fs}"]["cells"][ft]
P("\n===== arms: G-OUT-M3 Z (h 0.672 / 0.686), G-MID-b, G-OUT-all, keys passing")
for (ft, fs, arm), c in ARMS.items():
    bad = badkeys(c); line = all(abs(c[h]["G-OUT-M3"]["Z"]) <= 2 for h in c)
    RES["arms"][f"{ft}|{fs}|{arm}"] = dict(M3=[c[h]["G-OUT-M3"]["Z"] for h in HH], MIDb=[c[h]["G-MID-b"]["Z"] for h in HH], OUTall=[c[h]["G-OUT-all"]["Z"] for h in HH],
                                           n_pass=15 - len(bad), fails=bad, line_passes=line, per_key={k: [c[h][k]["Z"] for h in HH] for k in c["h0672"]},
                                           fac_M3=[c[h]["G-OUT-M3"].get("fac", 1.0) for h in HH])
    a = RES["arms"][f"{ft}|{fs}|{arm}"]
    P(f"  [{ft} f* {fs}] {arm:26s} M3 {a['M3'][0]:+.3f} / {a['M3'][1]:+.3f}{' (factor ' + '/'.join(f'{x:.3f}' for x in a['fac_M3']) + ')' if a['fac_M3'][0] != 1.0 else ''}"
      f" | MID-b {a['MIDb'][0]:+.2f} / {a['MIDb'][1]:+.2f} | OUT-all {a['OUTall'][0]:+.2f} / {a['OUTall'][1]:+.2f} | {a['n_pass']} of 15 | line {'PASSES' if line else 'FAILS'}")
save()
if MUT:
    for ft in FEET:
        d = max(abs(RES["arms"][f"{ft}|0.034|MUTATE r_ex 0"]["M3"][j] - RES["arms"][f"{ft}|0.034|a1"]["M3"][j]) for j in (0, 1))
        chk(f"MUTATE_noexclusion_bites|{ft}", d > 0.01, max_dZ_M3=d)
else:
    WITHIN = ("a1", "c1", "a1+c1", "c1 at max F (bound)", "c2 boost clip", "c3 m +0.02", "c3 m -0.02")
    for ft in FEET:
        hits = [(arm, fs, RES["arms"][f"{ft}|{fs}|{arm}"]["M3"]) for arm in WITHIN for fs in ("0.034", "0.0615") if RES["arms"][f"{ft}|{fs}|{arm}"]["line_passes"]]
        if hits: w = f"AUDIT FINDS {hits[0][0]} MOVING G13a TO {hits[0][2][0]:+.2f} / {hits[0][2][1]:+.2f}"
        else: w = "NO ASSUMPTION CHANGES THE WORD"
        a2 = [fs for fs in ("0.034", "0.0615") if RES["arms"][f"{ft}|{fs}|a2 (new assumption)"]["line_passes"]]
        RES["words"][ft] = dict(word=w, hits=hits, a2_new_assumption_passes=a2, ia="NOT EVALUABLE (no on-disk IA amplitude for lens-associated sources; nothing fetched)",
                                best_within=min(((arm, fs, max(RES["arms"][f"{ft}|{fs}|{arm}"]["M3"])) for arm in WITHIN for fs in ("0.034", "0.0615")), key=lambda x: x[2]))
        P(f"WORD [{ft}] {w}; best within-record {RES['words'][ft]['best_within']}; (a2, new assumption) line passes at {a2 or 'no f*'}; IA NOT EVALUABLE")
P(f"\nFXG13 A6 done ({time.time() - T0W:.0f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB).")
save()
sys.exit(0 if all(c["ok"] for c in RES["checks"].values()) else 1)
