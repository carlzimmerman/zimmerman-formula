#!/usr/bin/env python3
"""RRG1 (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt): can charge a galaxy has already gathered be rearranged so that
the law holds exactly inside caustic k (k = 2, 3)? Budget only. SRH1's srh1_lens.py prefix is executed read-only from its
own path (as XJ1's xj1_lens.py does); XJ1's shell runs are read read-only. Nothing on disk outside this folder changes.
  nice -n 19 python3 -I -B rrg1_budget.py [main|M1|M2]  -> rrg1_budget.json/.out  (twins: rrg1_MUTATE_<M>.json/.out)
Cold dark energy is a gravitating field component, never a particle. Footings never pooled.
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, re, io, contextlib, time, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MODE = sys.argv[1] if len(sys.argv) > 1 else "main"; assert MODE in ("main", "M1", "M2")
DMULT = {"main": 1.0, "M1": 1.5, "M2": 0.5}[MODE]
T0 = time.time(); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
XJ1 = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
SRC = os.path.join(REPO, "closure_2026_11_10", "SRH1_settled_radius_history", "srh1_lens.py"); code = open(SRC).read()
S = {"__file__": SRC, "__name__": "srh1_lens_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(code[:code.index("# ---------------- runs, checkpointed\n")], SRC, "exec"), S)
H, FR, halo, Mph, m_nfw, profile = S["H"], S["FR"], S["halo"], S["Mph"], S["m_nfw"], S["profile"]
G, Msun, Mpc, A0 = S["G"], S["Msun"], S["Mpc"], S["A0"]
KPC = 3.0857e19
FOOTS = ("canonical", "alt"); LMS = [8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5]; KS = (2, 3); COLK = {2: 6, 3: 7}
P(f"RRG1 rearrangement budget, mode {MODE} (demand x {DMULT}). SRH1 prefix executed [{time.time() - T0:.0f} s]")

def Xlaw(x): x = np.asarray(x, float); return (np.sqrt(1 + 4 * x * x) - 1) / 2
def CB(x, Xs): return DMULT * min(float(Mph(x)), Xs)                     # the law's demand (cap = share), twin-scaled
def CR(x, Xs, xs, xta): return Xs * float(m_nfw(min(x, xta) / xs)) / float(m_nfw(xta / xs))

# ---------------- shell runs (XJ1), XJ1's reader at the nodes
SH = {}
for ft in FOOTS:
    for lM in LMS:
        d = json.load(open(os.path.join(XJ1, "shells", f"xj1_shells_{ft}_M{lM:g}.json"))); SH[(ft, lM)] = np.array(d["series"])
def at(ft, lM, z, col):
    Sr = SH[(ft, lM)]; o = np.argsort(Sr[:, 1]); return float(np.interp(z, Sr[o, 1], Sr[o, col]))
def t_form(ft, lM, col):
    Sr = SH[(ft, lM)]; o = np.argsort(Sr[:, 0]); Sr = Sr[o]; i = np.nonzero(Sr[:, col] > 0)[0]; return float(Sr[i[0], 0]) if len(i) else float("nan")

# ---------------- known answers
KA = {}
# KA4: shell columns 0-4 equal SRH1's loaded FLD1 series
dev4 = 0.0
for ft in FOOTS:
    for lM in LMS:
        A, B = SH[(ft, lM)][:, :5], np.asarray(H["FT"][ft][lM]); assert A.shape == B.shape
        dev4 = max(dev4, float(np.max(np.abs(A - B) / np.maximum(np.abs(B), 1e-30))))
KA["KA4"] = dict(max_rel=dev4, pass_=bool(dev4 <= 1e-9))
P(f"KA4 shell runs' first five columns vs SRH1's loaded FLD1 series: max rel {dev4:.1e} -> {'PASS' if KA['KA4']['pass_'] else 'FAIL'}")
# KA1: s at f = 2 against xj1_lens.out's printed digits and SRH1's profile
txt = open(os.path.join(XJ1, "xj1_lens.out")).read(); ok1 = True; rows1 = []
for ft in FOOTS:
    for lM in (8.0, 10.45, 11.5):
        m = re.search(rf"\[{ft}\] z 0\.0 log M_b\s+{lM:.2f}: .*?s at f 1\.25 / 2 / 3 / zv: ([\d.]+) / ([\d.]+) / ", txt); printed = m.group(2)
        Xs, xs, xta, xf, rM = halo(ft, lM, 0.0); xset = min(2 * xf, xta)
        mine = CR(xset, Xs, xs, xta) / min(float(Mph(xset)), Xs); srh = profile(ft, lM, 0.0, 2.0, "S")[2]["s"]
        good = (f"{mine:.3f}" == printed) and abs(mine / srh - 1) <= 1e-12; ok1 &= good
        rows1.append(dict(footing=ft, logMb=lM, mine=mine, printed=printed, srh1=srh, pass_=bool(good)))
        P(f"KA1 [{ft}] log M_b {lM:5.2f}: s(f 2) mine {mine:.6f}, printed {printed}, SRH1 profile {srh:.6f} -> {'PASS' if good else 'FAIL'}")
KA["KA1"] = dict(rows=rows1, pass_=bool(ok1))
# KA2: X(x)
xg = np.geomspace(0.01, 1e3, 401); d2 = float(np.max(np.abs(np.asarray(Mph(xg)) / Xlaw(xg) - 1)))
a, b = float(Xlaw(60.00)), float(Xlaw(5.889)); ok2 = f"{a:.2f}" == "59.50" and f"{b:.2f}" == "5.41" and d2 <= 1e-12
KA["KA2"] = dict(X60=a, X5889=b, mph_vs_X_max_rel=d2, pass_=bool(ok2))
P(f"KA2 X(60.00) = {a:.4f} (AMT1 59.50), X(5.889) = {b:.4f} (AMT1 5.41), Mph vs X max rel {d2:.1e} -> {'PASS' if ok2 else 'FAIL'}")
# KA3: caustic ratios at z 0
r2 = [at(ft, lM, 0.0, 6) / at(ft, lM, 0.0, 2) for ft in FOOTS for lM in LMS]; r3 = [at(ft, lM, 0.0, 7) / at(ft, lM, 0.0, 2) for ft in FOOTS for lM in LMS]
ok3 = max(abs(v - 0.68) for v in r2) <= 0.01 and max(abs(v - 0.535) for v in r3) <= 0.01
KA["KA3"] = dict(R2_over_Rfold=[min(r2), max(r2)], R3_over_Rfold=[min(r3), max(r3)], pass_=bool(ok3))
P(f"KA3 at z 0: R_2/R_fold {min(r2):.4f}-{max(r2):.4f} (0.68), R_3/R_fold {min(r3):.4f}-{max(r3):.4f} (0.535) -> {'PASS' if ok3 else 'FAIL'}")

# ---------------- the budget
h, Om = FR["h"], FR["Om"]; H0 = h * 1e5 / Mpc; rhoDE = (1 - Om) * 3 * H0 ** 2 / (8 * math.pi * G)
ROWS = {}; ok5 = 0.0
for z in (0.0, 0.3):
    for ft in FOOTS:
        for k in KS:
            for lM in LMS:
                Xs, xs, xta, xf, rM = halo(ft, lM, z)
                Rk = at(ft, lM, z, COLK[k]); Rzv = at(ft, lM, z, 3); xk = Rk * KPC / rM; xzv = min(Rzv * KPC / rM, xta)
                cbk, crk = CB(xk, Xs), CR(xk, Xs, xs, xta); crta, crzv = CR(xta, Xs, xs, xta), CR(xzv, Xs, xs, xta)
                D = cbk - crk; Ata = crta - crk; Azv = crzv - crk
                ok5 = max(ok5, abs((Ata + crk) / Xs - 1))
                Mb = 10 ** lM * Msun; Rm = Rk * KPC
                rho_mean = Mb * (1 + min(float(Mph(xk)), Xs)) / (4 / 3 * math.pi * Rm ** 3)
                vk = math.sqrt(G * Mb * (1 + min(float(Mph(xk)), Xs)) / Rm); tdyn_gyr = 2 * math.pi * Rm / vk / 3.15576e16
                Nk = (at(ft, lM, z, 0) - t_form(ft, lM, COLK[k])) / tdyn_gyr
                keys = dict(a=1 / xk, b=1 / xk ** 2, c=rhoDE / rho_mean, d=Nk, e=min(float(Mph(xk)), Xs) / Xs, n=10 ** lM / 1e10)
                ROWS[(z, ft, k, lM)] = dict(z=z, footing=ft, k=k, logMb=lM, R_k_kpc=Rk, R_zv_kpc=Rzv, x_k=xk, x_zv=xzv, x_ta=xta, X_s=Xs,
                                            demand=cbk, C_R_k=crk, s_k=crk / cbk, D_k=D, A_ta=Ata, A_zv=Azv, phi_ta=D / Ata, phi_zv=D / Azv, keys=keys)
KA["KA5"] = dict(max_rel=ok5, pass_=bool(ok5 <= 1e-12))
P(f"KA5 A_ta + C_R(<R_k) = X_s: max rel {ok5:.1e} -> {'PASS' if KA['KA5']['pass_'] else 'FAIL'}")
KA_ALL = all(v["pass_"] for v in KA.values())
P(f"known answers: {'ALL PASS' if KA_ALL else 'FAILURE -> every word NOT EVALUABLE'}  [{time.time() - T0:.0f} s]")

def word(ft, k, z=0.0):
    R = [ROWS[(z, ft, k, lM)] for lM in LMS]
    if not KA_ALL: return "NOT EVALUABLE"
    if any(r["phi_ta"] > 1 for r in R): return "NEEDS NEW CHARGE"
    if all(r["D_k"] <= 0 or 0 <= r["phi_zv"] <= 1 for r in R): return "REARRANGEMENT ALLOWED"
    return "MIXED"
RANK = {"REARRANGEMENT ALLOWED": 0, "MIXED": 1, "NEEDS NEW CHARGE": 2, "NOT EVALUABLE": 3}
def mono(v):
    d = np.diff(v)
    return "MONOTONIC INCREASING" if np.all(d > 0) else "MONOTONIC DECREASING" if np.all(d < 0) else "NOT MONOTONIC"

RES = dict(lane="RRG1", mode=MODE, demand_mult=DMULT, known_answers=KA, rows={}, words={}, mono={}, keys={},
           note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
for (z, ft, k, lM), r in ROWS.items(): RES["rows"][f"{ft}|z{z}|k{k}|{lM}"] = r
for z in (0.0, 0.3):
    P(f"\n=== z {z}{' (reported only, no word)' if z else ''}: per mass (charge in M_b) ===")
    for ft in FOOTS:
        for k in KS:
            P(f"[{ft}] k {k}: log M_b | x_k | demand X(x_k) | C_R(<R_k) | s_k | D_k | A_ta | A_zv | phi_ta | phi_zv")
            for lM in LMS:
                r = ROWS[(z, ft, k, lM)]
                P(f"[{ft}] k {k} {lM:5.2f} | {r['x_k']:7.3f} | {r['demand']:7.3f} | {r['C_R_k']:7.3f} | {r['s_k']:.3f} | {r['D_k']:+7.3f} | {r['A_ta']:7.3f} | {r['A_zv']:7.3f} | {r['phi_ta']:+.4f} | {r['phi_zv']:+.4f}")
            pt = [ROWS[(z, ft, k, l)]["phi_ta"] for l in LMS]; pz = [ROWS[(z, ft, k, l)]["phi_zv"] for l in LMS]
            w = word(ft, k, z); mt, mz = mono(pt), mono(pz)
            RES["words" if z == 0 else "words_z03_reported"] = RES.get("words" if z == 0 else "words_z03_reported", {})
            RES["words" if z == 0 else "words_z03_reported"][f"{ft}|k{k}"] = w
            RES["mono"][f"{ft}|z{z}|k{k}"] = dict(phi_ta=[mt, min(pt), max(pt)], phi_zv=[mz, min(pz), max(pz)])
            P(f"[{ft}] k {k} z {z}: word {w}{' (reported)' if z else ''}; phi_zv {mz} {min(pz):+.4f} to {max(pz):+.4f}; phi_ta {mt} {min(pt):+.4f} to {max(pt):+.4f}")
P("\n=== LANE WORDS (z 0) ===")
for ft in FOOTS:
    w2, w3 = RES["words"][f"{ft}|k2"], RES["words"][f"{ft}|k3"]; wf = max((w2, w3), key=lambda s: RANK[s]); RES["words"][ft] = wf
    P(f"[{ft}] k 2: {w2}; k 3: {w3}; footing word: {wf}")

# ---------------- key screen (z 0)
def screen(phi, key):
    phi, key = np.asarray(phi, float), np.asarray(key, float); lk = np.log10(key)
    if np.all(phi > 0):
        p, c = np.polyfit(lk, np.log10(phi), 1); res = np.log10(phi) - (c + p * lk); st = float(np.max(np.abs(res)))
        return dict(stat="S1", p=float(p), norm=float(10 ** c), value=st, pass_=bool(st <= 0.05))
    b, a = np.polyfit(lk, phi, 1); res = phi - (a + b * lk); st = float(np.max(np.abs(res)) / (phi.max() - phi.min()))
    return dict(stat="S2", a=float(a), b=float(b), value=st, pass_=bool(st <= 0.05))
P("\n=== KEY SCREEN (z 0; S1 max |log resid| dex <= 0.05 if phi > 0 everywhere, else S2 max |resid| / range <= 0.05) ===")
for which in ("phi_zv", "phi_ta"):
    for ft in FOOTS:
        for k in KS:
            phi = [ROWS[(0.0, ft, k, l)][which] for l in LMS]; out = {}
            for kk in "abcden":
                kv = [ROWS[(0.0, ft, k, l)]["keys"][kk] for l in LMS]
                out[kk] = screen(phi, kv) if np.all(np.isfinite(kv)) and np.all(np.asarray(kv) > 0) else dict(stat="NA", value=float("nan"), pass_=False, why="key not finite / positive")
            RES["keys"][f"{which}|{ft}|k{k}"] = out
            P(f"[{which}] [{ft}] k {k}: " + "; ".join(f"({kk}) {o['stat']} {o['value']:.4f}{' P' if o['pass_'] else ''}" + (f" p {o['p']:+.3f}" if o['stat'] == 'S1' else '') for kk, o in out.items())
              + ("  -> NOT DISCRIMINATING (null passes)" if out["n"]["pass_"] else ""))
rowsk = [f"phi_zv|{ft}|k{k}" for ft in FOOTS for k in KS]
nd = [r for r in rowsk if RES["keys"][r]["n"]["pass_"]]
cands = [kk for kk in "abcde" if all(RES["keys"][r][kk]["pass_"] for r in rowsk) and len(nd) < len(rowsk)]
kw = ("CANDIDATE: " + ", ".join(f"({c})" for c in cands)) if cands else ("NOT DISCRIMINATING (null passes on every row)" if len(nd) == len(rowsk) else "NO KEY PASSES")
RES["key_word"] = kw; RES["not_discriminating_rows"] = nd
P(f"key screen word (phi_zv, all four rows): {kw}; rows where the null passes: {nd if nd else 'none'}")
P("(a) and (b) are the same statistic by construction (b = a^2); stated in the criteria before the numbers.")

# ---------------- keys printed per mass (z 0)
P("\n=== keys per mass (z 0) ===")
for ft in FOOTS:
    for k in KS:
        for lM in LMS:
            kv = ROWS[(0.0, ft, k, lM)]["keys"]
            P(f"[{ft}] k {k} {lM:5.2f}: (a) {kv['a']:.4f} (b) {kv['b']:.5f} (c) {kv['c']:.4e} (d) {kv['d']:.3f} (e) {kv['e']:.4f}")
P(f"\ndone [{time.time() - T0:.0f} s]")
base = "rrg1_budget" if MODE == "main" else f"rrg1_MUTATE_{MODE}"
json.dump(RES, open(os.path.join(HERE, base + ".json"), "w"), indent=1, default=float)
open(os.path.join(HERE, base + ".out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
