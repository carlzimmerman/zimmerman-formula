"""LCR1 second route (K4): sky-plane pull of a stretched cloud from a Legendre multipole sum, against lcr1's homoeoid
integral; plus two information readings (A2029 expansion clock; the cold share X-COP asks for)."""
import io, contextlib, os, warnings, json
import numpy as np
warnings.filterwarnings("ignore")
src = open("lcr1.py").read().split("out = {}; lines = []")[0].replace("__file__", repr(os.path.abspath("lcr1.py")))
ns = {}; exec(compile(src, "lcr1_head", "exec"), ns)
D, dens, gR, li, stars, law, A0, NAMES = [ns[k] for k in ("D", "dens", "gR", "li", "stars", "law", "A0", "NAMES")]
G, MSUN, KPC, GYR = ns["G"], ns["MSUN"], ns["KPC"], ns["GYR"]
OUT = []
def P(s): print(s, flush=True); OUT.append(s)
mu, wmu = np.polynomial.legendre.leggauss(400)
def multipole(rho, R, e, lmax=80):
    cut = 1.15 * R; rr = np.geomspace(R * 1e-3, cut * max(e, 1), 6001); i = np.argmin(abs(rr - R)); rr *= R / rr[i]
    m = rr[:, None] * np.sqrt(1 - mu**2 + mu**2 / e**2); q = np.where(m <= cut, rho(m), 0.)
    tot = 0.; tr = lambda y, x: float(np.sum((y[1:] + y[:-1]) / 2 * np.diff(x)))
    for l in range(0, lmax + 1, 2):
        c = np.zeros(l + 1); c[l] = 1; Pl = np.polynomial.legendre.legval(mu, c); P0 = float(np.polynomial.legendre.legval(0., c))
        rl = (2 * l + 1) / 2 * (q * Pl * wmu).sum(1)
        a = tr(rl[:i+1] * (rr[:i+1] / R) ** (l + 2), rr[:i+1]); b = tr(rl[i:] * (rr[i:] / R) ** (1 - l), rr[i:])
        tot += 4 * np.pi / (2 * l + 1) * P0 * ((l + 1) * a - l * b)
    return tot
worst = 0
for n in ("A85", "A1644", "ZW1215"):
    rho, R = dens(n, "gas"), D[n]["r5"]
    for e in (0.5, 1.4, 2.0, 3.0):
        a = gR(rho, R, e) / gR(rho, R, 1.) / np.sqrt(e); b = multipole(rho, R, e) / multipole(rho, R, 1.) / np.sqrt(e); worst = max(worst, abs(b / a - 1))
        P(f"K4 {n:7s} e={e:3.1f}  B homoeoid {a:.4f}  B multipole {b:.4f}")
P(f"K4 largest disagreement {worst:.1e} -> {'PASS' if worst < 5e-3 else 'FAIL'} (line 5e-3)")
P("\nA2029: speed the unbalanced push would give the gas (canonical / alt), if the law on the baryons were the only pull")
d = D["A2029"]
for r in (100., 180., 400.):
    go = G * li(r, d["rm"], d["M"]) * MSUN / (r * KPC) ** 2; gb = G * (li(r, d["rg"], d["Mg"]) + stars("A2029", r)) * MSUN / (r * KPC) ** 2
    a = [go - law(gb, x) for x in A0.values()]
    P(f"  r {r:.0f} kpc: g_obs/g_law {go/law(gb,A0['canonical']):.2f} / {go/law(gb,A0['alt']):.2f}; speed after 0.1 Gyr {a[0]*.1*GYR/1e3:.0f} / {a[1]*.1*GYR/1e3:.0f} km/s; time to 300 km/s {3e5/a[0]/GYR*1e3:.0f} / {3e5/a[1]/GYR*1e3:.0f} Myr")
P("\nCold share asked for at R500 by X-COP: (M_obs - M_b)/M_b")
v = []
for n in NAMES:
    R = D[n]["r5"]; mb = li(R, D[n]["rg"], D[n]["Mg"]) + stars(n, R); v.append((li(R, D[n]["rm"], D[n]["M"]) / mb - 1, li(R, D[n]["rm"], D[n]["eM"]) / mb, D[n]["rs"] is not None))
x = np.array([a[0] for a in v]); ms = np.array([a[2] for a in v]); rng = np.random.default_rng(1)
bs = np.median(rng.choice(x, (20000, 12)), axis=1)
P("  " + ", ".join(f"{n} {a:.2f}" for n, a in zip(NAMES, x)))
P(f"  median {np.median(x):.2f} [{np.percentile(bs,16):.2f}, {np.percentile(bs,84):.2f}], mean {x.mean():.2f} +- {x.std(ddof=1)/np.sqrt(12):.2f}; seven with measured stars: median {np.median(x[ms]):.2f} (fitted share 5.41)")
open("lcr1_check.out", "w").write("\n".join(OUT) + "\n")
