#!/usr/bin/env python3
"""NWT6 step A: which beta(a) can bring Q2 under its line, and what do they do to gamma_v?   nwt6_scan.py canonical|alt
For fixed (a1, p, m, sigma) Q2 and the whole boost table are linear in sigma C^2, so C^2 is solved for a chosen Q2 and gamma_v follows
from one estimator call (base seed). Law: form B's. Conditions of CANDIDATES.md applied; every cell counted."""
from nwt6_lib import *
import json, time
FT = sys.argv[1]; T0 = time.time(); g = Grid(nr=600, nth=64, lmax=32); law = FORMB; OUT = []; ROWS = []
def P(s): print(s, flush=True); OUT.append(s)
aa = np.geomspace(1e-6, 1e8, 1500)[:, None]; ss = np.linspace(0, 1, 101)[None, :]
A1S, PS, MS_ = np.geomspace(0.1, 300, 15), (0.75, 1.0, 1.5, 2.0), (1.0, 2.0, 3.0, 4.0)
P(f"NWT6 scan [{FT}] law form B; {len(A1S)*len(PS)*len(MS_)} shapes x 2 signs x Q2 targets x 3 fields; information only")
for fld in FIELDS:
    ye = law.ye(fld * 1e-10 / A0[FT]); s0 = solve(g, law, ye); est = Estimator(FT, fld, SEEDS[:1]); lo, hi = BANDS[(FT, fld)]; q0 = q2_si(g, s0, FT)[0]
    P(f"\n[{FT}] field {fld}: y_e {ye:.4f}; QUMOND Q2 {q0:.3e} ({abs(q0)/PARK:.2f} x line), gamma_v {est.grade(g, s0['Br'])[0]:.4f}; band {lo}-{hi}   ({time.time()-T0:.0f} s)")
    for p in PS:
        for m in MS_:
            for a1 in A1S:
                be = Beta(1.0, a1, p, m, 1); s1 = solve(g, law, ye, be); dq = q2_si(g, s1, FT)[0] - q0; bn2 = (be.f(aa) * be.n(aa)) ** 2 * ss * (1 - ss)
                c2neg = float(np.min(np.where(bn2 > 0, (law.nu(aa) + law.lam(aa) * ss) / np.maximum(bn2, 1e-300), np.inf)))
                for tgt in (-0.9, -0.5, 0.0, 0.5, 0.9):
                    k = (tgt * PARK - q0) / dq                                        # k = sigma C^2
                    row = dict(field=fld, p=p, m=m, a1=float(a1), target=tgt, k=float(k), c2neg=c2neg); ROWS.append(row)
                    if k < -0.95 * c2neg: row["why"] = "T(s) < 0"; continue
                    if max(abs(p - 1), abs(p - 1 - m)) > 4: row["why"] = "slope"; continue
                    B = s0["Br"] + k * (s1["Br"] - s0["Br"]); row["Bmin"] = float(B.min())
                    if B.min() <= 0: row["why"] = "B <= 0"; continue
                    row["gamma"] = float(est.grade(g, B)[0])
    R = [r for r in ROWS if r["field"] == fld]; ok = [r for r in R if "gamma" in r]; inb = [r for r in ok if lo <= r["gamma"] <= hi]
    P(f"  cells {len(R)}: T(s) < 0 {sum(r.get('why') == 'T(s) < 0' for r in R)}, B <= 0 {sum(r.get('why') == 'B <= 0' for r in R)}, graded {len(ok)}, in band {len(inb)}; sign of k > 0 in {sum(r['k'] > 0 for r in ok)} of the graded")
    if ok: P(f"  gamma_v over graded cells {min(r['gamma'] for r in ok):.4f} to {max(r['gamma'] for r in ok):.4f}")
    mid = (lo + hi) / 2
    for r in sorted(ok, key=lambda r: abs(r["gamma"] - mid))[:8] + sorted(ok, key=lambda r: r["gamma"])[:6]: P(f"    a1 {r['a1']:.3g} p {r['p']} m {r['m']} sigma C^2 {r['k']:+.4g} Q2/line {r['target']:+.1f} -> gamma_v {r['gamma']:.4f}, min B {r['Bmin']:.3f}")
json.dump(ROWS, open(os.path.join(HERE, f"nwt6_scan_{FT}.json"), "w"), indent=0); P(f"{time.time()-T0:.0f} s"); open(os.path.join(HERE, f"nwt6_scan_{FT}.out"), "w").write("\n".join(OUT) + "\n")
