"""WFI17, POST HOC, after wfi17_sum.out was seen. (1) each fault planted at the size measured elsewhere and fitted with those priors: does the light come back? (2) is c_near the same thing as c_sim (counted twice)? The ring fit again over an Einasto signal. (3) the cleanest source bins alone, with each fault at its measured size. (4) the word without M3, which KiDS's sources in front speak against.
python3 -W ignore -B wfi17_after.py -> wfi17_after.out, .json"""
from wfi17_near import *; HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []; J = {}; rng = np.random.default_rng(31); fm = lambda x, d=3: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x))
def P_(s=""): print(s, flush=True); OUT.append(s)
S = [Survey("kids"), Survey("new")]; A = [s.amps() for s in S]; F = json.load(open(os.path.join(HERE, "wfi17_faults_real.json"))); PR = {m: {n: tuple(F[f"fault|{n}|{m}"][:2]) for n in ("kids", "new")} for m in (1, 2, 3)}; TR = np.array([.7, .65, .6]); f0 = fit(S, A, 0)
P_("(1) planted at the size measured elsewhere, light 0.650, priors as measured, 40 draws")
bad = 0
for m in (0, 1, 2, 3):
    x = {n: (PR[m][n][0] if m else 0.) for n in ("kids", "new")}; pl = lambda s, ce, Si: TR[ce["c"]] * pull(s, ce, m, x[s.nm]) * Si - (x[s.nm] * ce["wB"].sum(0) / ce["den"].sum(0) * (100 / s.mid) if m == 3 else 0.); P = [s.amps(plant=pl) for s in S]; pri = {k: {n: (x[n] if k == m else 0., PR[k][n][1]) for n in x} for k in (1, 2, 3)}; raw = fit(S, P, 0)["f0"]; g = [fit(S, P, k, pri=pri[k])["f0"] for k in ((m,) if m else (1, 2, 3))]; z = []
    for t in range(40):
        B = [a + np.c_[rng.normal(0, a[:, 1]), np.zeros((len(a), 2))] for a in P]; k = m or 1; pp = {n: (v[0] + rng.normal(0, v[1]), v[1]) for n, v in pri[k].items()}; q = fit(S, B, k, pri=pp); z.append((q["f0"] - .65) / q["e"])
    ok = all(abs(v / .65 - 1) < .02 for v in g) and abs(np.mean(z)) < .5 and .6 < np.std(z) < 1.5; bad += not ok; P_(f"  {'PASS' if ok else 'FAIL'} {NM[m]} ({fm(list(x.values()), 4)}): read without the fault {raw:.3f}, with it {fm(g)}; with noise {np.mean(z):+.2f} +- {np.std(z):.2f} errors off")
P_("  ALL PASS" if not bad else f"  {bad} FAIL")
SI = json.load(open(os.path.join(HERE, "wfi17_sim.json"))); P_("(2) light over the simulated signal by ring, 1 - A (100 kpc / R)")
for lab, key in (("WFI7's signal", None), ("my halos, WFI7's soft edge", "NFW, smooth edge at 2.6 virial radii"), ("no edge", "NFW without an edge"), ("Einasto", "Einasto, slope 0.18")):
    L = []
    for s in S:
        for c, mid, y, e, *_ in rings(s): k = np.array(SI[str(c)][key][1:]) / np.array(SI[str(c)]["wfi7"]) if key else np.ones(NR); L.append((c, mid, y / k, e / k))
    f = nearfit(L); i = nearfit(L, slice(0, IN)); J[f"near|{lab}"] = f; P_(f"  {lab}: A {f['A']:+.3f} +- {f['eA']:.3f}; far out {f['ai']:.3f} +- {f['e']:.3f}, without the term {f['a0']:.3f} (chi-square {f['c1']:.1f} against {f['c0']:.1f}), 60 to 300 kpc {i['a0']:.3f}")
P_("(3) the bins least open to these faults"); 
for lab, cut in (("KiDS 5 and 6, DECADE 4", (4, 3)), ("KiDS 4 to 6, DECADE 3 and 4", (3, 2)), ("all bins", (0, 0))):
    keep = [s.cells for s in S]; r = []
    for m in range(4):
        B = []
        for s, a, c, k0 in zip(S, A, cut, keep): i = [k for k, ce in enumerate(k0) if ce["b"] >= c]; s.cells = [k0[k] for k in i]; b = a[i].copy(); x = PR[m][s.nm][0] if m else 0.; g = np.array([pull(s, ce, m, x) for ce in s.cells]); b[:, 0] = (b[:, 0] + (x * b[:, 2] if m == 3 else 0.)) / g; b[:, 1] /= g; B.append(b)
        q = fit(S, B, 0); r.append((q["f0"], q["e"], q["chi"], q["n"]))
    for s, k in zip(S, keep): s.cells = k
    J[f"far|{lab}"] = r; P_(f"  {lab}: no fault {r[0][0]:.3f} +- {r[0][1]:.3f}; M1, M2, M3 at their joined size {' '.join(f'{v[0]:.3f} +- {v[1]:.3f}' for v in r[1:])} (chi-square {fm([v[2] for v in r], 1)} for {r[0][3]})")
z = F["cz|both, one f per class|main"]; f, e = np.array(z["f"][:2]), np.array(z["ef"][:2]); cz = f.mean() / z["f0"]; ez = math.hypot(np.sqrt(np.maximum(e ** 2 - z["e0"] ** 2, 0)).mean(), abs(f[0] - f[1]) / 2) / z["f0"]; J["cz without M3"] = (cz, ez); P_(f"(4) c_z without M3: {cz:.3f} +- {ez:.3f}"); SU = json.load(open(os.path.join(HERE, "wfi17_sum.json")))
for lab, cn, cs in (("with c_near and c_sim as in the main row", (.900, .053), (.970, .022)), ("no c_near", (1., .05), (.970, .022)), ("no c_near, WFI7's signal as it is", (1., .05), (1., .022))): C = cz * cn[0] * cs[0]; ec = C * math.sqrt((ez / cz) ** 2 + (cn[1] / cn[0]) ** 2 + .03 ** 2 + (cs[1] / cs[0]) ** 2); w = "A PART" if C - 1 >= 2 * ec and C >= 1.07 else "THE LIGHT STANDS" if .655 * (C + 2 * ec) < .81 else "CANNOT TELL"; J[f"noM3|{lab}"] = (C, ec, w); P_(f"  {lab}: C {C:.3f} +- {ec:.3f}, light {.655 * C:.3f} +- {math.hypot(.655 * ec, .03 * C):.3f}: {w}")
json.dump(J, open(os.path.join(HERE, "wfi17_after.json"), "w"), indent=0); open(os.path.join(HERE, "wfi17_after.out"), "w").write("\n".join(OUT) + "\n")
