#!/usr/bin/env python3
"""OGW1: which weight f must gas have in the law's EXTRA pull, so that gas share no longer matters? AFTER THE FACT, one program.
The gas's own Newton pull stays whole: V^2 = q + extra(st + f gs), extra(q) = (sqrt(q^2 + 4 a q) - q) / 2. f = 1 is the law.
  python3 -B ogw1.py          both footings     OGW1_MUTATE=1: gas shares shuffled at like mass, exits 1
Information only; adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
for d in ("GSH1_gas_share_of_equal_discs", "DSC2_line_width_ladder", "DSC1_disc_ladder_fair_halos", "APF1_apertif_fresh_outer_speeds"): sys.path.insert(0, os.path.join(UP, d))
import gsh1 as S, numpy as np
MUT = os.environ.get("OGW1_MUTATE") == "1"; D, P, L10 = S.D, S.P, np.log10; W = [1.0]; KM = 1e6 / 3.0856776e19; old = D.fore; rng = np.random.default_rng(12)
A0 = {k: (v if v > 1 else v / KM) for k, v in P.A0.items()}; GRID = np.arange(0, 1.51, 0.125)
def fore(T, model, a0, s=0.0, g=0.0, D_=0.0, D=0.0, **k):
    d = D or D_; r = T["r"] * 10 ** d; st = T["st"] * 10 ** (s + d); gs = T["gs"] * 10 ** (g + d); a = a0 * r; q = np.maximum(st + W[0] * gs, 1e-6)
    return 0.5 * L10(np.maximum(st + gs, 1.0) + 0.5 * (np.sqrt(q * q + 4 * a * q) - q))
def at(b, target): i = np.argsort(b); return float(np.interp(target, b[i], GRID[i], left=np.nan, right=np.nan)) if b.min() <= target <= b.max() else None
def say(x): return "outside 0 to 1.5" if x is None else f"{x:.2f}"
def report(name, slope, err):
    b = np.array([slope(f) for f in GRID]); z = at(b, 0.0); lo, hi = at(b, err), at(b, -err); hi2 = at(b, -2 * err)
    print(f"{name}: slope at f 0 / 0.5 / 1 = {b[0]:+.3f} / {b[4]:+.3f} / {b[8]:+.3f}; no lean at f = {say(z)}; one error {say(lo)} to {say(hi)}; two errors up to {say(hi2)}", flush=True); return z, hi2
probe = dict(r=np.array([20.0]), st=np.array([8000.0]), gs=np.array([1500.0]), Ms=np.array([4e10]), Mg=np.array([8e9]))
ok = all(abs(float(old(probe, "law", P.A0[k])[0]) - float(fore(probe, "law", A0[k])[0])) < 1e-6 for k in A0); print("control 1, f = 1 is the lane's own law:", "PASS" if ok else "FAIL")
t = S.sample(); D.fore = fore; U = D.rungs(); k = np.isin(U["rung"], ("S", "P")); U = {a: b[k] for a, b in U.items()}
ms, mg, mb = L10(U["Ms"]), L10(U["Mg"]), L10(U["Ms"] + U["Mg"]); x = mg - ms - S.mid(np.clip(mb, 8.5, 11.5)); v = L10(U["V"])
def fashi(f, a0, y, xx): W[0] = f; return S.beta(y - S.fore(t, "law", a0), xx, t["mb"])
W[0] = 0.4; made = S.fore(t, "law", A0["canonical"]) + rng.normal(0, 0.08, len(t["v"])); z = at(np.array([fashi(f, A0["canonical"], made, t["x"]) for f in GRID]), 0.0)
good = z is not None and abs(z - 0.4) < 0.1; print(f"control 2, made-up discs with f = 0.40 give back {say(z)}:", "PASS" if good else "FAIL"); ok &= good
xx = t["x"].copy()
if MUT: o = np.argsort(t["mb"]); xx[o] = np.concatenate([rng.permutation(c) for c in np.array_split(xx[o], len(o) // 60)])
bad = False
for ft in A0:
    print(f"--- {ft}"); z, h = report(f"FASHI, {len(t['v'])} fresh discs, GSH1's error 0.019", lambda f: fashi(f, A0[ft], t["v"], xx), 0.019)
    if MUT: W[0] = 1.0; bad |= abs(fashi(1.0, A0[ft], t["v"], xx)) < 0.019; continue
    for nm, lab in (("S", "SPARC, resolved"), ("P", "Apertif, resolved")):
        q = U["rung"] == nm
        def sl(f, j=None):
            W[0] = f; y = v - fore(U, "law", A0[ft]); i = np.where(q)[0] if j is None else j; return S.beta(y[i], x[i], np.maximum(mb[i], 7.0), None, 0.5, 5)
        i = np.where(q)[0]; e = 1.4826 * np.median(abs((lambda a: a - np.median(a))(np.array([sl(1.0, rng.choice(i, len(i))) for _ in range(300)])))); report(f"{lab}, {q.sum()} discs, error from redraws {e:.3f}", sl, max(e, 0.021))
if MUT: print("sabotage: the lean is gone, as it must be" if bad else "sabotage not noticed"); sys.exit(1 if bad else 0)
sys.exit(0 if ok else 2)
