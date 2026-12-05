"""SKM1 -- mutation search for the sweep key.  Criteria FROZEN_CRITERIA.md.
Run: python3 -I -B skm1.py   (-> skm1.out / skm1.json);   python3 -I -B skm1.py --mutate   (features shuffled; skm1_MUTATE.*).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.  Survivors are candidates, not results.
"""
import os, sys, json, math, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


G, MS, PC, KPC = 6.674e-11, 1.989e30, 3.0857e16, 3.0857e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
VC = {"MW": 200.0, "M31": 230.0}            # RB2's
MH_1052 = 1e11
DFG = {"DF2": dict(Ms=2.0e8, Re=2.0), "DF4": dict(Ms=1.5e8, Re=1.6)}   # RB2's DFG (copied values)
VCOMA = 1400.0
EXP = [-2, -1, -0.5, 0, 0.5, 1, 2]
KEYS = [k for k in itertools.product(EXP, EXP, EXP) if k != (0, 0, 0)]
NPERM, SEED = 2000, 20261205

ON = json.load(open(os.path.join(CL, "MVG1_hosted_rows_under_move", "runs", "mvg1_run_ON.json")))
MV = json.load(open(os.path.join(CL, "MVG1_hosted_rows_under_move", "runs", "mvg1_run_MOVE.json")))
RGD = json.load(open(os.path.join(REPO, "closure_2026_11_29", "RGD1_dwarf_rows_adopted_rule", "runs", "rgd1_run_ON.json")))
FCG = json.load(open(os.path.join(CL, "FCG1_frame_convention_sparc_group_members", "fcg1.json")))


def label(zk, zs, thr):
    if zs > thr and abs(zk) < abs(zs): return "KEEP"
    if abs(zk) > thr and abs(zs) < abs(zk): return "SWEEP"
    return "NONE"


def systems(f, a0, thr=2.0, vcoma=VCOMA, sparc=True):
    S = []
    mv = {p["name"]: p for p in MV["footings"][f]["per_system"]}
    for p in ON["footings"][f]["per_system"]:
        if p.get("ul") or p["host"] not in VC: continue
        q = mv[p["name"]]
        zk = p["Delta"]["prim"] / p["sd"]["prim"]; zs = q["Delta"]["prim"] / q["sd"]["prim"]
        S.append(dict(name=p["name"], kind="dwarf " + p["host"], M=10 ** p["logMstar"], r=p["r12_pc"] * PC, d=p["d_kpc"] * KPC,
                      Vh=VC[p["host"]], zk=zk, zs=zs, lab=label(zk, zs, thr)))
    cm = {c["name"]: c for c in MV["footings"][f]["coma"]["per_galaxy"]}
    for c in ON["footings"][f]["coma"]["per_galaxy"]:
        q = cm[c["name"]]
        zk = c["E"]["prim"] / c["sE"]; zs = q["E"]["prim"] / q["sE"]
        S.append(dict(name=c["name"], kind="Coma UDG", M=c["Ms"], r=4 / 3 * c["Re_kpc"] * KPC, d=c["d_mean"] * KPC, Vh=vcoma,
                      zk=zk, zs=zs, lab=label(zk, zs, thr)))
    vh52 = (G * MH_1052 * MS * a0) ** 0.25 / 1e3
    for nm, g in DFG.items():
        a, b = ON["footings"][f]["df"][nm], MV["footings"][f]["df"][nm]
        zk = a["E_B"] / a["e_B"]; zs = b["E_B"] / b["e_B"]
        S.append(dict(name=nm, kind="NGC 1052", M=g["Ms"], r=4 / 3 * g["Re"] * KPC, d=a["d_proj_kpc"] * KPC, Vh=vh52,
                      zk=zk, zs=zs, lab=label(zk, zs, thr)))
    if sparc:
        for m in FCG["members"][f]:
            M = 10 ** m["logMb"]; r = m["Rlast"] * KPC
            lab = "KEEP" if G * M * MS / (r * r * a0) < 0.3 else "NONE"
            S.append(dict(name=m["name"], kind="SPARC member", M=M, r=r, d=m["d"] * KPC, Vh=m["Vh"], zk=float("nan"), zs=float("nan"), lab=lab))
    for s in S:
        s["A"] = G * s["M"] * MS / (s["r"] ** 2 * a0); s["B"] = (s["Vh"] * 1e3) ** 2 / (s["d"] * a0); s["C"] = s["r"] / s["d"]
    return S


def search(S, rng=None, shuffle=False):
    L = np.array([[math.log10(s["A"]), math.log10(s["B"]), math.log10(s["C"])] for s in S])
    if shuffle: L = L[rng.permutation(len(S))]
    lab = np.array([s["lab"] for s in S])
    sw, kp = lab == "SWEEP", lab == "KEEP"
    E = np.array(KEYS, float)
    LX = E @ L.T                                   # keys x systems
    margin = LX[:, sw].min(1) - LX[:, kp].max(1)
    return LX, margin, sw, kp


def null_counts(LX, sw, kp, rng):
    idx = np.where(sw | kp)[0]; nsw = int(sw.sum()); cnt = []
    for _ in range(NPERM):
        perm = rng.permutation(idx); s_ = perm[:nsw]; k_ = perm[nsw:]
        cnt.append(int(((LX[:, s_].min(1) - LX[:, k_].max(1)) > 0).sum()))
    return np.array(cnt)


def kname(k):
    return " ".join(f"{n}^{e:g}" for n, e in zip("ABC", k) if e != 0)


R = dict(lane="SKM1", mutate=MUT, footings={}); CHK = {}
P("=" * 100); P("SKM1  sweep-key mutation search" + ("   *** MUTATE: features shuffled ***" if MUT else "")); P("=" * 100)
# K2
k2 = max(abs(a["Delta"]["prim"] - b["Delta"]["prim"]) for a, b in zip(ON["footings"]["canonical"]["per_system"], RGD["footings"]["canonical"]["per_system"]))
CHK["K2"] = k2 < 1e-12; P(f"[K2] {'PASS' if CHK['K2'] else 'FAIL'}  MVG1 ON per-system Delta = RGD1 ON to {k2:.1e}")
words = {}
for f, a0 in A0.items():
    P(f"\n--- footing {f}")
    S = systems(f, a0)
    from collections import Counter
    cnt = Counter((s["kind"].split()[0] if s["kind"].startswith("dwarf") else s["kind"], s["lab"]) for s in S)
    P("  labels: " + ", ".join(f"{k[0]} {k[1]} {v}" for k, v in sorted(cnt.items())))
    P("  SWEEP-labelled: " + ", ".join(f"{s['name']} (z_k {s['zk']:+.1f}, z_s {s['zs']:+.1f})" for s in S if s["lab"] == "SWEEP"))
    # K1 planted
    if f == "canonical" and not MUT:
        lp = np.array([math.log10(s["B"] / s["A"]) for s in S]); med = np.median(lp)
        S2 = [dict(s, lab=("SWEEP" if v > med else "KEEP")) for s, v in zip(S, lp)]
        _, mg, _, _ = search(S2); ik = KEYS.index((-1, 1, 0))
        CHK["K1"] = bool(mg[ik] > 0); P(f"[K1] {'PASS' if CHK['K1'] else 'FAIL'}  planted key A^-1 B recovered (margin {mg[ik]:.3f})")
    rng = np.random.default_rng(SEED)
    LX, margin, sw, kp = search(S, rng=np.random.default_rng(1), shuffle=MUT)
    nsw, nkp = int(sw.sum()), int(kp.sum())
    surv = [(KEYS[i], float(margin[i])) for i in np.argsort(-margin) if margin[i] > 0]
    nc = null_counts(LX, sw, kp, rng)
    p_null = float((nc >= len(surv)).mean()); q95 = float(np.percentile(nc, 95))
    P(f"  SWEEP {nsw}, KEEP {nkp}; survivors {len(surv)} of {len(KEYS)}; null survivors median {np.median(nc):.0f}, 95th pct {q95:.0f}, p_null {p_null:.4f}")
    for k, m in surv[:25]:
        P(f"    {kname(k):28s} margin {m:+.3f} dex")
    if nsw < 2 or nkp < 10 or not all(CHK.values()):
        w = "NOT EVALUABLE"
    elif not surv:
        w = "NO KEY IN THE GRAMMAR"
    elif p_null < 0.05:
        w = "KEYS FOUND (CANDIDATES)"
    else:
        w = "CHANCE LEVEL"
    words[f] = w
    P(f"  SKM1 WORD [{f}]{' (MUTATE: not a word)' if MUT else ''}: {w}")
    rec = dict(n_sweep=nsw, n_keep=nkp, survivors=[[kname(k), m] for k, m in surv], p_null=p_null, null_q95=q95, word=w)
    if MUT:
        rec["mutant_bites"] = len(surv) <= q95
        P(f"  MUTATE: survivors {len(surv)} <= null 95th pct {q95:.0f}: {'bites' if len(surv) <= q95 else 'DOES NOT BITE'}")
    if not MUT:
        var = {}
        for lab_, kw in (("V1 Coma Vh x0.8", dict(vcoma=VCOMA * 0.8)), ("V1 Coma Vh x1.2", dict(vcoma=VCOMA * 1.2)),
                         ("V2 no SPARC", dict(sparc=False)), ("V3 z threshold 3", dict(thr=3.0))):
            Sv = systems(f, a0, **kw); LXv, mv_, swv, kpv = search(Sv)
            sv = [kname(KEYS[i]) for i in np.argsort(-mv_) if mv_[i] > 0]
            ncv = null_counts(LXv, swv, kpv, np.random.default_rng(SEED)); pv = float((ncv >= len(sv)).mean())
            var[lab_] = dict(n_sweep=int(swv.sum()), n_keep=int(kpv.sum()), n_surv=len(sv), p_null=pv, top=sv[:5])
            P(f"  {lab_:18s}: SWEEP {int(swv.sum())}, KEEP {int(kpv.sum())}, survivors {len(sv)}, p_null {pv:.4f}; top {sv[:5]}")
        rec["variants"] = var
    rec["systems"] = [{k: (v if not isinstance(v, float) or math.isfinite(v) else None) for k, v in s.items() if k in ("name", "kind", "lab", "zk", "zs", "A", "B", "C")} for s in S]
    R["footings"][f] = rec
ok = all(CHK.values())
P(f"\n  gates: {'ALL PASS' if ok else 'FAIL'}")
P("  Survivors are mutations to audit, never results. kappa = 1/2 and 5.41 FITTED; adopts nothing.")
R.update(checks=CHK, words=words)
open(os.path.join(HERE, f"skm1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
json.dump(R, open(os.path.join(HERE, f"skm1{TAG}.json"), "w"), indent=1)
if MUT:
    sys.exit(0 if all(R["footings"][f].get("mutant_bites") for f in A0) else 1)
sys.exit(0 if ok else 1)
