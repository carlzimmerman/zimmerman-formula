#!/usr/bin/env python3
"""TTG1 G14, beside the gate (DEPARTURES.md D4): the six standard numbers fitted again with light's pull taken from the non-linear boxes, on the record's primary CMB likelihood (F1A / CSA1),
then with the measured tau (0.0532 +- 0.0066) and with the record's direct Planck PR4 lensing bandpowers (CFG917, L 8 to 400) added.
    TTG1_SCRATCH=... python3 -B ttg1_fit.py jac                    slopes, once (scratch)
    TTG1_SCRATCH=... python3 -B ttg1_fit.py fit <variant> <data>   variant std_lin | std | box_<foot> | lin_<foot>_n<8|10>_w<1|0.3333|3>;  data P | PT | PL | PTL   (json in scratch, resumable)
    TTG1_SCRATCH=... python3 -B ttg1_fit.py table                  -> ttg1_fit.out, .json ; exit 1 if a known answer is missed
Theory = CAMB at the trial numbers with standard non-linear lensing, its lensing power times the law's ratio (ttg1_lens.py), CMB lensed again. Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, time
sys.dont_write_bytecode = True
from ttg1_lib import *
import ttg1_cmb as T
from ttg1_cmb import SIX, STP, L6
import camb
sys.path.insert(0, os.path.join(REPO, "campaign_fresh_gravity/CFG917_cmb_lensing_gate")); import cfg917_lib as PL
F = T.f1(); D4 = PL.load_pr4(); TAU, STAU = 0.0532, 0.0066; NUIS0 = {k: np.array(v) for k, v in L6["chi2"]["nuis"].items()}
def ratio(variant):
    if variant.startswith("std"): return lambda L: 1.0 + 0 * L
    q = np.load(os.path.join(SCR, "lens_ratio.npz")); q = q if variant in q.files else np.load(os.path.join(SCR, "lens_ratio_extra.npz")); return lambda L: np.interp(np.log(np.maximum(L, 1)), np.log(q["L"]), q[variant])
def theo(p, variant):
    q = camb.CAMBparams(); q.set_cosmology(H0=100 * p["h"], ombh2=p["ob"], omch2=p["oc"], tau=p["tau"], mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=F.TCMB); q.InitPower.set_params(As=math.exp(p["lnA"]) * 1e-10, ns=p["ns"]); q.set_for_lmax(F.LTH, lens_potential_accuracy=1); q.NonLinear = camb.model.NonLinear_none if variant == "std_lin" else camb.model.NonLinear_lens
    r = camb.get_results(q); x = r.get_lens_potential_cls(r.Params.max_l)[:, 0]; x = x * ratio(variant)(np.arange(len(x))); c = r.get_lensed_cls_with_spectrum(x, lmax=F.LTH, CMB_unit="muK"); return {"tt": c[:, 0], "ee": c[:, 1], "te": c[:, 3], "X": x[:PL.LMAX + 1]}
JF = os.path.join(SCR, "fit_jac.npz")
def jac():
    o = {}
    for k in SIX: q, r = dict(L6["pars"]), dict(L6["pars"]); q[k] += STP[k]; r[k] -= STP[k]; A, B = theo(q, "std"), theo(r, "std"); o.update({f"{k}_{c}": (A[c] - B[c]) / (2 * STP[k]) for c in A})
    np.savez(JF, **o)
def step(D, nuis, p, data, J, ra):
    P, A = F.lik("Pcut"), F.lik("A"); nP, nA = np.array(nuis["Pcut"]), np.array(nuis["A"]); rP, rA = P.resid(D, nP), A.d - A.model(D, *nA); JP, JA = [], []; e = 1e-2
    for k in SIX: D2 = {c: D[c] + e * STP[k] * J[f"{k}_{c}"] for c in ("tt", "ee", "te")}; JP.append((rP - P.resid(D2, nP)) / (e * STP[k])); JA.append((rA - (A.d - A.model(D2, *nA))) / (e * STP[k]))
    for j in range(9): y = nP.copy(); d = 1e-3 * max(1, abs(y[j])); y[j] += d; JP.append((rP - P.resid(D, y)) / d); JA.append(0 * rA)
    for j in range(2): y = nA.copy(); y[j] += 1e-3; JP.append(0 * rP); JA.append((rA - (A.d - A.model(D, *y))) / 1e-3)
    JP, JA = np.array(JP).T, np.array(JA).T; M = JP.T @ P.Ci @ JP + JA.T @ A.Ci @ JA; b = JP.T @ P.Ci @ rP + JA.T @ A.Ci @ rA
    for j, s_ in ((0, .0025), (7, .01), (8, .01)): M[6 + j, 6 + j] += 1 / s_ ** 2; b[6 + j] += (1 - nP[j]) / s_ ** 2
    for j, (lo, hi) in enumerate(P.BOUNDS):
        if min(nP[j] - lo, hi - nP[j]) < 1e-6: M[6 + j, 6 + j] += 1e12
    for j in range(1, 7): M[6 + j, 6 + j] += 1e-4
    if "T" in data: M[5, 5] += 1 / STAU ** 2; b[5] += (TAU - p["tau"]) / STAU ** 2
    if "L" in data: rL = D4["d"] - PL.pr4_binned(D4, D["X"]); JL = np.array([PL.pr4_binned(D4, D["X"] + J[f"{k}_X"] * ra) - PL.pr4_binned(D4, D["X"]) for k in SIX]).T; M[:6, :6] += JL.T @ D4["Cinv"] @ JL; b[:6] += JL.T @ D4["Cinv"] @ rL
    sc = np.sqrt(np.diag(M)); return np.linalg.solve(M / np.outer(sc, sc), b / sc) / sc
def chi(p, variant, data, nuis):
    D = theo(p, variant); g = F.PA(D, {k: np.array(v) for k, v in nuis.items()}); t = ((p["tau"] - TAU) / STAU) ** 2; l = PL.pr4_chi2(D4, D["X"]); return g["PA"] + ("T" in data) * t + ("L" in data) * l, D, g, dict(PA=g["PA"], tau=t, PR4=l)
def fit(variant, data, its=6):
    J = np.load(JF); J = {k: J[k] for k in J.files}; ra = ratio(variant)(np.arange(PL.LMAX + 1.0)); p = dict(L6["pars"]); best, D, g, part = chi(p, variant, data, NUIS0); first = dict(part, total=best)
    if "T" in data or "L" in data: p["tau"], p["lnA"] = 0.06, p["lnA"] - 2 * (p["tau"] - 0.06); b2, D2, g2, part2 = chi(p, variant, data, g["nuis"]); best, D, g, part = b2, D2, g2, part2
    for _ in range(its):
        dx = step(D, g["nuis"], p, data, J, ra); done = True
        for lam in (1, 0.5, 0.2):
            q = {k: p[k] + lam * dx[i] for i, k in enumerate(SIX)}; q["tau"] = max(q["tau"], 0.01); b2, D2, g2, part2 = chi(q, variant, data, g["nuis"])
            if b2 < best - 1e-3: done = best - b2 < 0.01; p, D, g, best, part = q, D2, g2, b2, part2; break
        if done: break
    a, s = PL.pr4_amp(D4, D["X"]); return dict(variant=variant, data=data, total=best, parts=part, pars=p, at_standard=first, pr4_amplitude=(a, s), X={int(l): float(D["X"][l]) for l in (30, 100, 200, 400, 800, 1500)})
if __name__ == "__main__":
    if sys.argv[1] == "jac": jac(); sys.exit(0)
    if sys.argv[1] == "fit":
        v, d = sys.argv[2:4]; f = os.path.join(SCR, f"fit_{v}_{d}.json"); t0 = time.time()
        if not os.path.exists(f): r = fit(v, d); json.dump(r, open(f, "w"), indent=1)
        r = json.load(open(f)); print(v, d, f"{r['total']:.3f}", {k: round(x, 3) for k, x in r["parts"].items()}, {k: round(x, 5) for k, x in r["pars"].items()}, "PR4 data over prediction %.4f +- %.4f" % tuple(r["pr4_amplitude"]), f"{time.time() - t0:.0f} s", flush=True); sys.exit(0)
    OUT, BAD = [], []
    def P(s=""): print(s, flush=True); OUT.append(str(s))
    def check(n, ok, m):
        P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
        if not ok: BAD.append(n)
    g = lambda v, d: json.load(open(os.path.join(SCR, f"fit_{v}_{d}.json"))); R = {}
    P("TTG1 G14 beside the gate: six numbers fitted again with the web of the boxes. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
    a, b = g("std_lin", "P")["total"], g("std_lin", "PT")["total"]; check("known_answers", abs(a - 3732.755) < 0.1 and abs(b - 3737.756) < 0.1, f"standard theory, linear lensing: {a:.3f} (record 3732.755); with the measured tau {b:.3f} (record, CSA1 L6T: 3737.230 + 0.526 for tau = 3737.756)")
    for d, nm in (("P", "primary CMB alone"), ("PT", "with the measured tau"), ("PL", "with direct lensing (PR4)"), ("PTL", "with both")):
        s = g("std", d); P(f"\n{nm}: standard {s['total']:.3f} (parts " + ", ".join(f"{k} {x:.2f}" for k, x in s["parts"].items()) + f"; lnA {s['pars']['lnA']:.3f}, tau {s['pars']['tau']:.3f}, PR4 data over prediction {s['pr4_amplitude'][0]:.4f} +- {s['pr4_amplitude'][1]:.4f})"); R[f"std_{d}"] = s
        for f in FOOT:
            for v, t in ((f"box_{f}", "web of the boxes"), (f"lin_{f}_n8_w1", "linear recipe")):
                q = g(v, d); a_, s_ = q["pr4_amplitude"]; R[f"{v}_{d}"] = q; P(f"   [{f}] {t}: {q['total']:.3f}, change {q['total'] - s['total']:+.3f} (parts " + ", ".join(f"{k} {q['parts'][k] - s['parts'][k]:+.2f}" for k in q["parts"]) + f"); lnA {q['pars']['lnA']:.3f}, tau {q['pars']['tau']:.3f}, h {q['pars']['h']:.4f}; PR4 data over prediction {a_:.4f} +- {s_:.4f} ({(a_ - 1) / s_:+.2f} errors), PR4 chi^2 {q['parts']['PR4']:.2f} for 9 bandpowers")
    P("\nHow well is the web known? Primary CMB alone, change against 3732.755 (line 4) with: each set of random numbers alone, the web's pull 20 per cent weaker and stronger, and (if run) a 125 Mpc box between the sizes"); E_ = {}
    for f in FOOT: E_[f] = {t: g(f"box_{f}_{t}", "P")["total"] - 3732.755 for t in ("s1", "s2", "x0.8", "x1.2", "L125") if os.path.exists(os.path.join(SCR, f"fit_box_{f}_{t}_P.json"))}; R[f"error_{f}"] = E_[f]; P(f"   [{f}] mean web {R[f'box_{f}_P']['total'] - 3732.755:+.2f}; " + ", ".join(f"{t} {v:+.2f}" for t, v in E_[f].items()))
    P("\nWords")
    for f in FOOT:
        q, s = R[f"box_{f}_P"], R["std_P"]; c2 = q["total"] - 3732.755; P(f"   [{f}] line 4 of C2 with the web of the boxes: {c2:+.3f} against the record's 3732.755 -> {'meets' if c2 <= 4 else 'FAILS'}")
        a_, s_ = q["pr4_amplitude"]; P(f"   [{f}] record's direct lensing row at those numbers (primary CMB alone): data over prediction {a_:.4f} +- {s_:.4f}, {abs(a_ - 1) / s_:.2f} errors (line 2) -> {'meets' if abs(a_ - 1) <= 2 * s_ else 'FAILS'}; shape chi^2 at its own amplitude {q['parts']['PR4'] - ((a_ - 1) / s_) ** 2:.2f} (line 18.48)")
        x0, x1 = R["std_P"]["at_standard"], q["at_standard"]; P(f"   [{f}] both together, all data: change {R[f'box_{f}_PTL']['total'] - R['std_PTL']['total']:+.2f}")
    P(f"checks failed: {BAD}"); json.dump(R, open(os.path.join(HERE, "ttg1_fit.json"), "w"), indent=1); open(os.path.join(HERE, "ttg1_fit.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
