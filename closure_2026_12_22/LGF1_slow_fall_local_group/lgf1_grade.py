"""LGF1 sections 4 to 6. python3 -B lgf1_grade.py <canonical|alt> ; LGF1_MUTATE=1 turns the sign of the clock's push. Lines 5 and 3; the weakest row counts."""
from lgf1_lib import *; import json
foot = sys.argv[1]; MUT = bool(os.environ.get("LGF1_MUTATE")); L = []
def P(s): L.append(s); print(s, flush=True)
B0, BH = (6.0e10, 1.2e11), (7.6e10, 1.58e11); OBS = dict(d=770., v=-109.3, vt=82.4); ROWS = {"main": {}, "m_g 1": dict(mg=1.0), "heavy": dict(b=BH), "sideways 17": dict(vt=17.0), "radial -93": dict(v=-93.0), "median 0.64": dict(med=0.64), "lag 0.5 Gyr": dict(lag=0.5 * GYR)}
R0, SR = 960., 128.
def model(row, s, mu, tl, fb=1.0):
    b = np.array(row.get("b", B0)); Q = s * b * np.array([m6(x, foot) for x in b]); b = b * fb; M = b + Q; mg = row.get("mg", m6(1e8, foot)); none = mu is None; t = 0.0 if none else max(tl - row.get("lag", 0.0), 0.0); return M.sum(), 0.0 if none else Q.prod() / M.prod(), 0.0 if none else Q.sum() / M.sum() * mg / (1 + mg), mu or 0.0, t
def logA(row, s, mu, tl, d=0., v=0., vt=0., fb=1.): M, K, Kg, m, t = model(row, s, mu, tl, fb); return -math.log10(lam(OBS["d"] + d, row.get("v", OBS["v"]) + v, row.get("vt", OBS["vt"]) + vt, M, K, m, t))
def zpair(row, s, mu, tl):
    a = logA(row, s, mu, tl); dv = [(logA(row, s, mu, tl, **{k: x}) - logA(row, s, mu, tl, **{k: -x})) / 2 for k, x in (("d", 40.), ("v", 4.4), ("vt", min(31.2, 0.9 * row.get("vt", 82.4))))]; dv.append((logA(row, s, mu, tl, fb=10 ** .1) - logA(row, s, mu, tl, fb=10 ** -.1)) / 2)
    dl = a - math.log10(row.get("med", 0.79)); return dl / math.sqrt((0.19 if dl < 0 else 0.10) ** 2 + sum(x * x for x in dv)), 10 ** a
def zedge(row, s, mu, tl): M, K, Kg, m, t = model(row, s, mu, tl); R = edge(M, Kg, m, t); return (R - R0) / SR, R
def smax(row): b = np.array(row.get("b", B0)); q = (b * np.array([m6(x, foot) for x in b])).sum(); return (MCEN - b.sum()) / q
def joint(row, mu, tl):
    S = np.geomspace(1, smax(row), 9); f = lambda s: (lambda p, e: (p[0] ** 2 + e[0] ** 2, p, e))(zpair(row, s, mu, tl), zedge(row, s, mu, tl)); T = [f(s) for s in S]; i = int(np.argmin([t[0] for t in T])); lo, hi = S[max(i - 1, 0)], S[min(i + 1, 8)]
    g = np.geomspace(lo, hi, 9); U = [f(s) for s in g]; j = int(np.argmin([u[0] for u in U])); best = min((T[i][0], S[i], T[i]), (U[j][0], g[j], U[j]), key=lambda x: x[0]); return math.sqrt(best[0]), best[1], best[2][1], best[2][2]
word = lambda s: "RULED OUT" if s >= 5 else "STRAINED" if s >= 3 else "ALLOWED"; out = {}
P(f"LGF1 {foot}{' MUTATE: push of the opposite sign' if MUT else ''}: rule 6's halos give the pair {model({}, 1, None, 0)[0]:.3e} Msun; s from 1 to {smax({}):.2f} (total {MCEN:.3e})")
CASES = [(None, "no push")] + [(m, h) for h in ("always", "late", "z025", "z1", "z2") for m in MU]
only = ("always", "late", "no push") if MUT else ("always", "late", "no push", "z025", "z1", "z2")
for mu, h in CASES:
    if h not in only: continue
    r = {}
    for nm, row in ROWS.items():
        if h in ("z025", "z1", "z2") and nm != "main": continue
        if mu is None and nm in ("m_g 1", "lag 0.5 Gyr"): continue
        r[nm] = joint(row, mu, HIST.get(h, 0.0))
    k = min(r, key=lambda n: r[n][0]); m = r["main"]; w = word(r[k][0]); out[f"{h}|{mu}"] = dict(S=r[k][0], row=k, main=m[0], word=w)
    v1 = speed(770, 82.4, *(lambda q: (q[0], q[1], q[3], q[4]))(model({}, 1, mu, HIST.get(h, 0.0)))); v2 = speed(770, 82.4, *(lambda q: (q[0], q[1], q[3], q[4]))(model({}, smax({}), mu, HIST.get(h, 0.0)))); e1 = zedge({}, 1, mu, HIST.get(h, 0.0))[1]; e2 = zedge({}, smax({}), mu, HIST.get(h, 0.0))[1]
    P(f"{h:8s} mu_K {str(mu):5s}: main {m[0]:5.2f} at s {m[1]:.2f} (pair A {m[2][1]:.3f}, {m[2][0]:+.2f}; edge {m[3][1]:.0f} kpc, {m[3][0]:+.2f}); weakest {k}: {r[k][0]:.2f} -> {w} | today, s 1 / heaviest: {v1:+.0f} / {v2:+.0f} km/s, edge {e1:.0f} / {e2:.0f} kpc | rows " + ", ".join(f"{n} {x[0]:.2f}" for n, x in r.items()))
ok = word(out["no push|None"]["main"]) == "ALLOWED"
for h in ("always", "late"):
    R = [m for m in MU if out[f"{h}|{m}"]["S"] >= 5]; n = 0
    for m in MU:
        if m in R: n += 1
        else: break
    w = "NOT EVALUABLE" if not ok else "CANNOT TELL" if n == 0 else "NO ROOM" if MU[n - 1] >= 3.5 else f"FLOOR {MU[n-1]:g}"; T = [m for m in MU if out[f"{h}|{m}"]["S"] >= 3]; P(f"WORD {foot} {h}: {w}   (STRAINED or worse at mu_K {T})"); out["WORD " + h] = w
c = 0.95 if foot == "canonical" else 0.76; P(f"CTS1's window, {foot}, late, mu_K {c}: {out[f'late|{c}']['word'] if ok else 'NOT EVALUABLE'} ({out[f'late|{c}']['S']:.2f}, main {out[f'late|{c}']['main']:.2f}); no push {out['no push|None']['main']:.2f}")
suf = "_MUTATE" if MUT else ""; json.dump(out, open(f"{HERE}/lgf1_grade{suf}_{foot}.json", "w"), indent=0)
rc = 0
if MUT: o = json.load(open(f"{HERE}/lgf1_grade_{foot}.json"))["WORD always"]; n = out["WORD always"]; rc = int(n != o); P(f"MUTATE: always soft {n}, real {o}: " + ("changed, exit 1" if rc else "NOT CHANGED: the test is blind"))
open(f"{HERE}/lgf1_grade{suf}_{foot}.out", "w").write("\n".join(L) + "\n"); sys.exit(rc)
