"""HSF1 section 7, after the word: what sets the amount, and three paper checks. python3 -B hsf1_after.py [dust]. With dust the 36 comparison runs (mu 1000 per Mpc all the time and no key, so the medium falls as plain dust) are made first. Writes hsf1_after.out. No line is attached to anything here."""
import sys, json; sys.dont_write_bytecode = True
import hsf1_lib as H
from hsf1_lib import *
from hsf1_run import HIST
OUT = []; FN = f"{HERE}/hsf1_dust.json"; T_SOFT = dict(STEP=3.2, POWER=5.9)                       # age at which mu passes 100 per Mpc (1/mu = 10 kpc)
def P(s=""): OUT.append(s); print(s, flush=True)
if "dust" in sys.argv:
    MUCASE["1000"] = (1000, 0, 0); D = []
    for m in (9, 10, 11):
        for a, b, s in HIST:
            R = run(m, "canonical", "1000", a, b, s, key=0); row = dict(lgM=m, tg=a, Tg=b, start=s)
            for f in A0:
                Rs = static(m, f, 6.3e-3)[0]
                for n, t in list(T_SOFT.items()) + [("today", 13.7)]: o = R["out"][np.argmin(abs(R["t"] - t))]; row[f"{f} {n}"] = round(float(np.interp(Rs ** 3, np.append(0, o[:, 0]) ** 3, np.append(0, o[:, 2])) / 10.0 ** m), 4)
            D.append(row); open(FN, "w").write("[\n" + ",\n".join(map(json.dumps, D)) + "\n]\n")
D = {(d["lgM"], d["tg"], d["Tg"], d["start"]): d for d in json.load(open(FN))}; from hsf1_grade import V
P("HSF1 after the word. Charge now inside R_s (in M_b) against what plain dust would have brought inside R_s by the time the medium turns soft, and by today.")
for f in A0:
    for c in ("STEP", "POWER"):
        z = [d for d in V if d["job"]["foot"] == f and d["job"]["mu"] == c and "stopped" not in d]; y = np.log([max(d["A"] * d["Qs"], 1e-3) for d in z]); k = [D[(d["job"]["lgM"], d["job"]["tg"], d["job"]["Tg"], d["job"]["start_kind"])] for d in z]
        P(f"\n{f} {c}: share of the variance of ln(charge) taken by one input alone")
        for n, x in (("mass", [d["job"]["lgM"] for d in z]), ("gathering time", [d["job"]["tg"] for d in z]), ("duration", [d["job"]["Tg"] for d in z]), ("start", [d["job"]["start_kind"] for d in z])):
            fit = np.zeros(len(y))
            for q in set(x): i = np.array([v == q for v in x]); fit[i] = y[i].mean()
            P(f"  {n:16s} {1-((y-fit)**2).sum()/((y-y.mean())**2).sum():.2f}")
        for n, w in (("dust inside R_s when the medium turns soft", c), ("dust inside R_s today", "today")):
            x = np.log([max(q[f"{f} {w}"], 1e-3) for q in k]); A = np.vstack([x, np.ones(len(x))]).T; co, res = np.linalg.lstsq(A, y, rcond=None)[:2]; P(f"  {n}: {1-((y-A@co)**2).sum()/((y-y.mean())**2).sum():.2f}, power {co[0]:.2f}, scatter {np.std(y-A@co):.2f} in ln")
        for q, d in sorted(zip(k, z), key=lambda u: (u[0]["lgM"], u[0][f"{f} {c}"])): P(f"    1e{q['lgM']} {q['tg']}/{q['Tg']}/{q['start']:4s} dust {q[f'{f} {c}']:7.3f} then, {q[f'{f} today']:7.2f} today | charge now {d['A']*d['Qs']:7.3f} of {d['Qs']:.1f} needed, {'forms' if d['forms'] else 'no'}")
P("\nPaper check 1: clock rate of static halos. A held halo at rest has Phi - Xi = one number C, the rate of its clock against far away. If the clock may not slip for ever, C should be 0. C over |Phi| at the edge for halos ending at 0.2, 0.4, 0.7, 1.0 of R_s (mu 6.3):")
def rate(lg, foot, mu, R, theta=0.8):
    rf = np.geomspace(0.3, 20000, 1601); q = qlaw(lg, np.minimum(rf, R), foot); q[0] = 0; s, u, S, X = hold(rf, q, foot, mu, theta); g = G * (H.body(lg, rf) + q) / rf ** 2; phi = -np.append(np.cumsum((0.5 * (g[1:] + g[:-1]) * np.diff(rf))[::-1])[::-1], 0) - G * (10.0 ** lg + q[-1]) / rf[-1]; ph = np.interp(R, rf, phi); return (ph + np.interp(R, rf, S) / mu * A0[foot]) / abs(ph)
for f in A0:
    for lg in (9, 10, 11): Rs = static(lg, f, 6.3e-3)[0]; P(f"  {f} 1e{lg}: " + " ".join(f"{rate(lg, f, 6.3e-3, x * Rs):+.2f}" for x in (0.2, 0.4, 0.7, 1.0)))
P("\nPaper check 3: charge the law needs out to R_s, in M_b, for mu 4, 6.3, 10, against the medium's own share of 5.41:")
for f in A0:
    for lg in (9, 10, 11): P(f"  {f} 1e{lg}: " + " ".join(f"{static(lg, f, q * 1e-3)[1]/10.0**lg:.1f}" for q in (4, 6.3, 10)))
P("\nPaper check 2: a small excess of the medium inside 1/mu pushes itself apart theta/(1 - theta) = 4.0 times as hard as it pulls. Radius of the galaxy's region at redshift 20, 10, 5, 2 (X = 1), kpc, against 1/mu = 250, 159, 100 kpc for mu 4, 6.3, 10:")
for lg in (9, 10, 11): x = (3 * 10.0 ** lg / (4 * np.pi * rb0)) ** (1 / 3); P(f"  1e{lg}: " + " ".join(f"{x/(1+z):.0f}" for z in (20, 10, 5, 2)))
open(f"{HERE}/hsf1_after.out", "w").write("\n".join(OUT) + "\n")
