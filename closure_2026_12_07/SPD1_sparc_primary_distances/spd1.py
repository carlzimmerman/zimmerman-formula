#!/usr/bin/env python3
"""SPD1: G10a / G10b on SPARC with distances that do not lean on H0. Criteria: SPD1_CRITERIA.md (abd5b72d4a),
committed alone before any number. Reuses QX8's loader, fitter, solver pieces and solved parts read-only; new solves
go to this lane's own parts/. kappa = 1/2 FITTED; not theory closed. Footings never pooled.

Run from the repo root:
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/SPD1_sparc_primary_distances/spd1.py solve --workers 2
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/SPD1_sparc_primary_distances/spd1.py grade
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/SPD1_sparc_primary_distances/spd1.py grade --mutate
"""
import os, sys, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
import qx8 as Q8                                                   # noqa: E402  (read-only import)
A = Q8.A

PARTS = os.path.join(HERE, "parts")
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
A0_MEAS = 9.64e-11                                                 # FTG1 RESULT, combined canonical scan (H3, information)
F_HF = 73.0 / 67.4
UPS, NODES = Q8.UPS, Q8.NODES
lU, lN = np.log(UPS), np.log(NODES)
NBOOT, SEED = 4000, 20261106
LINE_T, LINE_S = 0.15, 0.0660
K2_IDX = (0, 60, 120)


def derive(q):
    """QX8's derived arrays (verbatim logic of load_sparc's second loop)."""
    R = q["R"] * Q8.KPC_S
    VB2 = np.sign(q["Vgas"])[:, None] * q["Vgas"][:, None] ** 2 + UPS[None, :] * q["Vdisk"][:, None] ** 2 + 1.4 * UPS[None, :] * q["Vbul"][:, None] ** 2
    GB = VB2 * 1e6 / R[:, None]
    GO = (q["Vobs"] * 1e3) ** 2 / R
    OK = (GB > 0) & (GO > 0)[:, None] & np.isfinite(GB) & (q["Vobs"] > 0)[:, None]
    q.update(Rm=R, GB=GB, GO=GO, OK=OK, W=1.0 / (np.clip(q["eV"], 1, None) / np.clip(q["Vobs"], 1, None)) ** 2)
    return q


def rescale(q, f):
    s = math.sqrt(f)
    r = dict(q, R=q["R"] * f, Vgas=q["Vgas"] * s, Vdisk=q["Vdisk"] * s, Vbul=q["Vbul"] * s,
             meta=dict(q["meta"], Rdisk=q["meta"]["Rdisk"] * f, D=q["meta"]["D"] * f))
    return derive(r)


def galaxies(h2):
    G = Q8.load_sparc()
    return [rescale(q, F_HF) if (h2 and int(q["meta"]["fD"]) == 1) else q for q in G]


def tasks():
    G = Q8.load_sparc(); n = len(G)
    hf = [i for i in range(n) if int(G[i]["meta"]["fD"]) == 1]
    T = []
    for foot in FOOT:
        T += [(f"h2_{foot}", foot, i, True, False) for i in hf]
        T += [(f"k2_{foot}", foot, i, False, False) for i in K2_IDX]
    T += [("h3", "meas", i, int(G[i]["meta"]["fD"]) == 1, False) for i in range(n)]
    for i in (hf[0], hf[len(hf) // 2], hf[-1]):
        T.append(("k4_canonical", "canonical", i, True, True))
    return T


def solve_one(task):
    tag, foot, gi, resc, ladder = task
    out = os.path.join(PARTS, tag, f"{gi:03d}.npz")
    if os.path.exists(out):
        return out
    G = Q8.load_sparc(); q = G[gi]
    if resc:
        q = rescale(q, F_HF)
    a0 = A.a0_kpc(A0_MEAS if foot == "meas" else FOOT[foot]); t0 = time.time()
    g = Q8.grid_for(q, Q8.GRID); comp = Q8.components(q, g, Q8.Dep(g))
    T, res, its, nneg = Q8.exact_T(q, g, comp, a0, NODES)
    rec = dict(name=q["name"], T=T, res=np.array(res), nneg=nneg, dt=time.time() - t0)
    if ladder:
        gL = Q8.grid_for(q, Q8.LADDER); compL = Q8.components(q, gL, Q8.Dep(gL))
        rec["T_ladder"] = Q8.exact_T(q, gL, compL, a0, NODES)[0]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    np.savez(out + ".tmp.npz", **{k: np.asarray(v) for k, v in rec.items()})
    os.replace(out + ".tmp.npz", out)
    return out


def run_solve(workers):
    from multiprocessing import Pool
    T = tasks(); t0 = time.time(); done = 0
    with Pool(workers) as pool:
        for _ in pool.imap_unordered(solve_one, T):
            done += 1
            if done % 10 == 0 or done == len(T):
                print(f"{done}/{len(T)} parts [{time.time() - t0:.0f} s]", flush=True)
    print("ALLDONE", flush=True)


# ------------------------------------------------------------------ grading
def nu(gN, a0):
    return 0.5 + np.sqrt(0.25 + a0 / np.maximum(gN, 1e-300))


def load_T(tag_or_foot, i, own):
    p = os.path.join(PARTS, tag_or_foot, f"{i:03d}.npz") if own else os.path.join(Q8.PARTS, tag_or_foot, f"{i:03d}.npz")
    return np.load(p, allow_pickle=False)["T"]


def grade_set(G, Ts, a0, idx, mutate, rng):
    rows, fl, fe = [], [], []
    for i in idx:
        q, Tn = G[i], Ts[i]; m = q["meta"]
        if mutate and 0 < m["Vflat"] < 100:
            q = dict(q, GO=q["GO"] * 1.5)
        lgl = np.log10(np.maximum(nu(q["GB"], a0) * q["GB"], 1e-300))
        Tf = np.array([np.interp(lU, lN, Tn[:, j]) for j in range(Tn.shape[1])])
        rl = Q8.fit_one(q, lgl); re_ = Q8.fit_one(q, lgl + Tf); fl.append(rl); fe.append(re_)
        rows.append(dict(Vflat=m["Vflat"], good=bool(m["Q"] <= 2 and m["Inc"] >= 30), U_law=float(UPS[rl[2]]), U_ex=float(UPS[re_[2]])))
    out = dict(n=len(idx), S_law=Q8.pooled(fl), S_ex=Q8.pooled(fe))
    for key, uk in (("law", "U_law"), ("ex", "U_ex")):
        lo = np.array([p[uk] for p in rows if p["good"] and 0 < p["Vflat"] < 100])
        hi = np.array([p[uk] for p in rows if p["good"] and p["Vflat"] > 150])
        out[f"n_lo"], out["n_hi"] = int(len(lo)), int(len(hi))
        if len(lo) >= 8 and len(hi) >= 8:
            t = float(np.median(lo) - np.median(hi))
            bs = np.array([np.median(lo[rng.integers(0, len(lo), len(lo))]) - np.median(hi[rng.integers(0, len(hi), len(hi))]) for _ in range(NBOOT)])
            out[f"t_{key}"], out[f"sd_{key}"] = t, float(np.std(bs))
            out[f"medU_lo_{key}"], out[f"medU_hi_{key}"] = float(np.median(lo)), float(np.median(hi))
        else:
            out[f"t_{key}"] = None
    return out


def sline(S):
    return bool(S["rms"] <= LINE_S and 0.50 <= S["U_median"] <= 0.80)


def twords(r):
    if r["t_ex"] is None:
        return "TILT NOT EVALUABLE"
    w = "TILT PASSES" if abs(r["t_ex"]) <= LINE_T else "TILT FAILS"
    return w + (", RESOLVED" if r["sd_ex"] < LINE_T / 2 else ", NOT RESOLVED")


def fmt(lab, r):
    s = f"  {lab:<34} n {r['n']:3d}  S exact {r['S_ex']['rms']:.4f} @ U {r['S_ex']['U_median']:.2f} ({'PASSES' if sline(r['S_ex']) else 'FAILS'})"
    s += f"  | law {r['S_law']['rms']:.4f} @ {r['S_law']['U_median']:.2f}\n"
    if r["t_ex"] is None:
        s += f"  {'':<34} tilt: n_lo {r['n_lo']}, n_hi {r['n_hi']} -> TILT NOT EVALUABLE"
    else:
        s += (f"  {'':<34} tilt exact {r['t_ex']:+.3f} (boot sd {r['sd_ex']:.3f}; U lo {r['medU_lo_ex']:.3f} n {r['n_lo']}, "
              f"hi {r['medU_hi_ex']:.3f} n {r['n_hi']}) -> {twords(r)}  | law {r['t_law']:+.3f}")
    return s


def run_grade(mutate):
    tag = "_MUTATE" if mutate else ""
    OUT = []; P = lambda s="": (print(s, flush=True), OUT.append(str(s)))
    P(f"SPD1 SPARC distances without H0{' -- MUTATE (g_obs x1.5 at 0<Vflat<100)' if mutate else ''}. kappa = 1/2 FITTED; not theory closed; footings never pooled.")
    G0 = galaxies(False); G2 = galaxies(True); n = len(G0)
    fD = np.array([int(q["meta"]["fD"]) for q in G0])
    SUB = dict(P=[i for i in range(n) if fD[i] in (2, 3, 5)], PU=[i for i in range(n) if fD[i] in (2, 3, 4, 5)], HF=[i for i in range(n) if fD[i] == 1])
    P(f"subset sizes: P {len(SUB['P'])}, PU {len(SUB['PU'])}, HF {len(SUB['HF'])}; f = 73/67.4 = {F_HF:.5f} (log {math.log10(F_HF):.4f})")
    RES = dict(lane="SPD1", criteria="abd5b72d4a", mutate=mutate, footings={})
    ok_all = True
    q11 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX11_fg1_tilt_exact", "qx11.json")))
    for foot, a0 in FOOT.items():
        rng = np.random.default_rng(SEED)
        F = {}; P(f"\n=== {foot} (a0 {a0:.4e})")
        T0 = [load_T(foot, i, False) for i in range(n)]
        if not mutate:
            # K1
            full = grade_set(G0, T0, a0, range(n), False, np.random.default_rng(SEED))
            k1 = abs(full["t_ex"] - q11["footings"][foot]["tilt_exact"]) <= 1e-9 and abs(full["S_ex"]["rms"] - q11["footings"][foot]["S_exact"]["rms"]) <= 1e-9
            P(f"K1 subset = all: t {full['t_ex']:+.6f} (QX11 {q11['footings'][foot]['tilt_exact']:+.6f}), S {full['S_ex']['rms']:.6f} -> {'PASS' if k1 else 'FAIL'}")
            # K2
            d2 = max(float(np.max(np.abs(np.load(os.path.join(PARTS, f"k2_{foot}", f"{i:03d}.npz"))["T"] - T0[i]))) for i in K2_IDX)
            k2 = d2 <= 1e-6; P(f"K2 solve determinism (f = 1, galaxies {K2_IDX}): max |dT| {d2:.2e} (line 1e-6) -> {'PASS' if k2 else 'FAIL'}")
            # K3
            d3g, d3o = 0.0, 0.0
            for i in SUB["HF"]:
                a, b = G0[i], G2[i]
                d3g = max(d3g, float(np.max(np.abs(b["GB"][a["OK"]] / a["GB"][a["OK"]] - 1))))
                d3o = max(d3o, float(np.max(np.abs(np.log10(b["GO"] / a["GO"]) + math.log10(F_HF)))))
            k3 = d3g <= 1e-12 and d3o <= 1e-12
            P(f"K3 rescale bookkeeping: max |g_bar ratio - 1| {d3g:.1e}, max |d log g_obs + log f| {d3o:.1e} -> {'PASS' if k3 else 'FAIL'}")
            F["K"] = dict(K1=k1, K2=k2, K2_max=d2, K3=k3)
            h1_ok = k1; h2_ok = k1 and k2 and k3
        else:
            h1_ok = h2_ok = True
        # H1
        P("H1 RAW subsets (QX8 parts, catalogue distances):")
        F["H1"] = {}
        for s in ("P", "PU", "HF"):
            r = grade_set(G0, T0, a0, SUB[s], mutate, rng); r["word"] = twords(r); r["S_word"] = "PASSES" if sline(r["S_ex"]) else "FAILS"
            F["H1"][s] = r; P(fmt(s, r))
        if not h1_ok:
            P("H1: GRADER FAILED (K1)")
        # H2
        T2 = [load_T(f"h2_{foot}", i, True) if fD[i] == 1 else T0[i] for i in range(n)]
        r2 = grade_set(G2, T2, a0, range(n), mutate, rng)
        gt = dict(canonical="FAILS", alt="PASSES")[foot]
        w2 = "PASSES" if r2["t_ex"] is not None and abs(r2["t_ex"]) <= LINE_T else "FAILS"
        r2["G10b"] = w2; r2["G10b_vs_GTL1"] = "HOLDS" if w2 == gt else "FLIPS"; r2["G10a"] = "PASSES" if sline(r2["S_ex"]) else "FAILS"
        P("H2 DECISION ROW (fD = 1 distances x 73/67.4, new exact solves):")
        P(fmt("all 175, footing-consistent D", r2))
        if h2_ok:
            P(f"  G10b ON FOOTING-CONSISTENT DISTANCES {w2} ({r2['G10b_vs_GTL1']}; GTL1 {gt}); G10a ON FOOTING-CONSISTENT DISTANCES {r2['G10a']}")
        else:
            P("  H2: GRADER FAILED")
        F["H2"] = r2
        r2p = grade_set(G2, T2, a0, SUB["HF"], mutate, rng); F["H2_HF_only"] = r2p; P(fmt("HF only, rescaled", r2p))
        if mutate:
            F["mutate_bites_H2"] = w2 == "FAILS"
            F["mutate_bites_P"] = F["H1"]["P"]["t_ex"] is None or abs(F["H1"]["P"]["t_ex"]) > LINE_T
            P(f"  MUTATE H2 {'BITES' if F['mutate_bites_H2'] else 'DOES NOT BITE'}; P {'BITES (or not evaluable)' if F['mutate_bites_P'] else 'DOES NOT BITE'}")
            ok_all &= F["mutate_bites_H2"] and F["mutate_bites_P"]
        RES["footings"][foot] = F
    # K4 and H3 (not under mutation)
    if not mutate:
        d4 = []
        for f_ in sorted(os.listdir(os.path.join(PARTS, "k4_canonical"))):
            z = np.load(os.path.join(PARTS, "k4_canonical", f_)); d4.append(float(np.max(np.abs(z["T_ladder"] - z["T"]))))
        k4 = max(d4) <= 0.005
        P(f"\nK4 ladder 240x72 vs 160x48 on three rescaled galaxies (canonical): max |dT| {max(d4):.4f} (line 0.005) -> {'PASS' if k4 else 'FAIL'}")
        RES["K4"] = dict(max=max(d4), ok=k4)
        T3 = [load_T("h3", i, True) for i in range(n)]
        r3 = grade_set(G2, T3, A0_MEAS, range(n), False, np.random.default_rng(SEED))
        P(f"\nH3 INFORMATION at the measured a0 {A0_MEAS:.3e} (FTG1 combined; partly circular via CFG493 P1), footing-consistent D:")
        P(fmt("all 175", r3)); RES["H3"] = r3
    else:
        RES["mutate_ok"] = ok_all
        P(f"\nMUTATE overall: {'BITES' if ok_all else 'DOES NOT BITE -> the corresponding words are not used'}")
    P("kappa = 1/2 FITTED; not theory closed.")
    json.dump(RES, open(os.path.join(HERE, f"spd1{tag}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"spd1{tag}.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "solve":
        w = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 2
        run_solve(w)
    else:
        run_grade("--mutate" in sys.argv)
