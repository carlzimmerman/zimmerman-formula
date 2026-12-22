"""PGL1: is a0 the pull of one grain of space on the next? Rows T1 to T7 and the class of neighbour pulls (FROZEN_CRITERIA.md).
Run: python3 pgl1.py            MUTATE=1 python3 pgl1.py   (modes counted in a plane instead of in space: T1 must fail, exit 1)
Reads one file on record: A0ZB3's slopes of a0 with redshift. No measured a0 and no kappa enters any row except the line marked "second prediction"."""
import itertools, json, math, os, sys
import numpy as np
MUT = os.environ.get("MUTATE") == "1"; pi = math.pi; bad = []; R = {}
c, G, hbar, Mpc, yr = 2.99792458e8, 6.67430e-11, 1.054571817e-34, 3.0856775815e22, 3.15576e7
H0 = 67.4e3 / Mpc; RHO = {"canonical": 0.6847 * 3 * H0**2 / (8 * pi * G), "alt": 3 * H0**2 / (8 * pi * G)}
MP = math.sqrt(hbar * c / G); AGE = 13.8e9 * yr
def P(*a): print(*a)
def check(name, ok, info=""):
    if not ok: bad.append(name)
    P(f"  {'pass' if ok else 'FAIL'}  {name}{'   ' + info if info else ''}")

P("T1. The number. Zero-point energy of three light-speed branches, per grain, in units of hbar c/d")
C1 = (6 * pi**2)**(4/3) / (16 * pi**2); C = 3 * C1; K = C**-0.5
def modes(N):                                             # lowest N**3 plane waves of a periodic box of N**3 grains, step d = 1; returns sum of (1/2)|k| per grain and branch
    m = np.arange(-N, N + 1) * 2 * pi / N; k = np.sort(np.sqrt((m[:, None, None]**2 + m[None, :, None]**2 + m[None, None, :]**2)).ravel())[:N**3]
    if MUT: k = np.sqrt(np.arange(1, N**3 + 1) / N**3) * k[-1]                      # modes counted in a plane, same cut-off
    return 0.5 * k.sum() / N**3
S1 = {N: modes(N) for N in (20, 40, 60)}; Kd = (3 * S1[60])**-0.5
P(f"  closed form C = 3 (6 pi^2)^(4/3)/(16 pi^2) = {C:.4f}, kappa = {K:.4f}; also 8/(9 (6 pi^2)^(1/3)) = {8/(9*(6*pi**2)**(1/3)):.6f} = kappa^2 = {K*K:.6f}")
P("  direct sums over modes, boxes of 20, 40, 60 grains a side: kappa " + ", ".join(f"{(3*s)**-0.5:.4f}" for s in S1.values()))
check("closed form and direct sum agree within 1 per cent", abs(Kd / K - 1) < 0.01, f"{Kd:.4f} against {K:.4f}")
R["T1"] = "EXACT" if abs(K - 0.5) < 1e-3 else "NOT EXACT"; P(f"  1/2? {R['T1']}: {abs(K-0.5):.4f} away")

P("\nT2. The choices. Pull taken at the step or at the nearest neighbour; Debye sphere or real springs; 1 to 3 branches; pair energy left out, added or taken off")
LAT = {"simple cubic": ([[1, 0, 0]], 6), "body-centred": ([[1, 1, 1]], 8), "face-centred": ([[1, 1, 0]], 12)}
MAD = {"simple cubic": 0.880059, "body-centred": 0.895929, "face-centred": 0.895874}    # pair energy per grain in a smooth background, units G M^2/(3/(4 pi n))^(1/3) (textbook)
menu = {}
for nm, (v, z) in LAT.items():
    nb = np.array(sorted({tuple(np.array(p) * s) for p in itertools.permutations(v[0]) for s in itertools.product((1, -1), repeat=3)}), float); assert len(nb) == z
    prim = {"simple cubic": np.eye(3), "body-centred": np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]], float), "face-centred": np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)}[nm]
    vol = abs(np.linalg.det(prim)); r2 = (nb[0]**2).sum(); q = vol / r2**1.5          # volume per grain over (nearest distance)^3
    B = 2 * pi * np.linalg.inv(prim).T; n = 72; u = (np.arange(n) + 0.5) / n
    k = (np.stack(np.meshgrid(u, u, u, indexing="ij"), -1).reshape(-1, 3)) @ B
    w = np.sqrt(6 / (z * r2) * (1 - np.cos(k @ nb.T)).sum(1)) * vol**(1/3)            # springs to the nearest neighbours, long waves at the speed of light; units c/d
    spr = 0.5 * w.mean(); mad = MAD[nm] * (4 * pi / 3)**(1/3)
    for sp, s in (("Debye", C1), ("springs", spr)):
        for br in (1, 2, 3):
            for pe, e in (("no pair energy", 0), ("pair energy added", mad), ("pair energy taken off", -mad)):
                for st, f in (("step n^(-1/3)", 1.0), ("nearest", q**(4/3))):
                    tot = br * s + e
                    if tot > 0: menu[(nm, sp, br, pe, st)] = math.sqrt(f / tot)
    P(f"  {nm:13s} volume per grain {q:.4f} r^3; springs: zero-point energy per branch {spr:.4f} against Debye {C1:.4f}; three branches, no pair energy: kappa "
      f"{menu[(nm,'Debye',3,'no pair energy','step n^(-1/3)')]:.4f} Debye, {menu[(nm,'springs',3,'no pair energy','step n^(-1/3)')]:.4f} springs; with the nearest distance {menu[(nm,'Debye',3,'no pair energy','nearest')]:.4f}, {menu[(nm,'springs',3,'no pair energy','nearest')]:.4f}")
x = np.array(list(menu.values())); y = np.array([v for k_, v in menu.items() if k_[3] == "no pair energy"]); z3 = np.array([v for k_, v in menu.items() if k_[3] == "no pair energy" and k_[2] == 3])
for t, a in (("all choices", x), ("without pair energy", y), ("three branches, no pair energy", z3)):
    P(f"  {t}: {len(a)} values, {a.min():.3f} to {a.max():.3f}; {100*np.mean((a>0.4)&(a<0.6)):.0f} per cent between 0.40 and 0.60")
R["T2"] = "CHOICE" if x.max() / x.min() > 1.5 else "NO CHOICE"; P(f"  word: {R['T2']}; even three branches without pair energy spread by a factor {z3.max()/z3.min():.2f}")

P("\nT3 to T5, T7 per footing"); tb = 52e-6
from scipy.special import sici
for f, rho in RHO.items():
    A = c * math.sqrt(G * rho); d = (C * hbar * c / (rho * c * c))**0.25; n = d**-3; W = n * MP / rho; rate = math.sqrt(4 * pi * G * n * MP)
    kd = (6 * pi**2 * n)**(1/3); s, _ = sici(kd * tb)
    un = lambda m: C * hbar * c * m**(4/3); h = 1e-5 * n; w = n * (un(n + h) - un(n - h)) / (2 * h) / un(n) - 1
    R[f] = dict(W=W, w=w, t=1 / rate, d=d)
    P(f"  [{f}] step d {d*1e6:.1f} micrometres; check: pull of a Planck mass at d over c sqrt(G rho) = {G*MP/d**2/A:.4f}")
    P(f"     T3 weight: grains {n*MP:.2e} kg/m^3 = {W:.1e} times dark energy -> {'BREAKS' if W > 1 else 'passes'}")
    P(f"     T4 pressure over energy density with the grains carried along: {w:+.4f} -> {'BREAKS' if w > -0.9 else 'passes'}; way out: {3*H0*n:.1e} new grains per m^3 and second (further postulate)")
    P(f"     T5 longest waves grow in {1/rate:.0f} s ({1/rate/60:.1f} minutes), every wave longer than {2*pi*c/rate/1.495978707e11:.1f} times the Earth-Sun distance grows -> {'BREAKS' if 1/rate < AGE else 'passes'}")
    P(f"     T7 gravity checked down to {tb*1e6:.0f} micrometres (Lee et al. 2020, arXiv:2002.11761). If this sound carried gravity, two points that far apart would feel {2/pi*(s-math.sin(kd*tb)):.2f} of Newton's pull (the experiment itself compares patterned foils, see audit/)")
    P(f"     second prediction: a measured kappa means grains of kappa/{K:.4f} Planck masses: " + ", ".join(f"{t} {k0/K:.2f} +- {e/K:.2f}" for t, k0, e in
      ((("five sets", 0.456, 0.053), ("SHO15", 0.533, 0.087)) if f == "canonical" else (("five sets", 0.377, 0.044), ("SHO15", 0.441, 0.072)))))

P("\nT6. The law's shape")
P("  In a perfect lattice the pulls of all neighbours cancel, so nothing marks out G M/d^2 and no law follows.")
g3 = math.gamma; F0 = 2 * pi * (4/15)**(2/3); inv = 2 / pi * g3(5/3); mean = 4 / pi * g3(1/3); a0H = 3 * F0 / inv
rng = np.random.default_rng(5); N = 1200; T = 6000; RR = (3 * N / (4 * pi))**(1/3); acc = []
for _ in range(T):
    r = RR * rng.random(N)**(1/3); m = rng.normal(size=(N, 3)); m /= np.linalg.norm(m, axis=1)[:, None]; acc.append(np.linalg.norm((m / r[:, None]**2).sum(0)))
acc = np.array(acc); mc = 1 / np.mean(1 / acc)
P(f"  Random grains, pull felt = average of |g + noise| - |noise| (NXI1's rule): a0 = 3/<1/noise| = {a0H:.3f} G M n^(2/3) (random draws {3*mc:.2f}), kappa {a0H*K:.2f}; extra pull levels off at {mean*F0/a0H:.3f} a0, not at a0: not form B")
check("random draws agree with the closed form within 3 per cent", abs(3 * mc / a0H - 1) < 0.03); R["T6"] = "NOT DERIVED"

P("\nThe class: grains of any mass M at nearest distance r, volume per grain q r^3, mass share W: kappa^2 = q W G M/(r c^2)")
rng = np.random.default_rng(3); L = rng.uniform(-3, 3, (1000, 4)); rho = RHO["canonical"]; ok = True
for lm, lr, lq, _ in L:
    M, r, q = 10**(20 + 5 * lm), 10**(10 + 3 * lr), 10**(lq / 6); W = M / (rho * q * r**3); ok &= abs((G * M / r**2)**2 / (G * rho * c * c) / (q * W * G * M / (r * c * c)) - 1) < 1e-9
check("the formula holds for 1000 random grains", ok)
for f in RHO: P(f"  [{f}] Planck grains: W = {R[f]['W']:.1e}, G M/(d c^2) = {G*MP/(R[f]['d']*c*c):.1e}: one huge, one tiny; their product is 1/C = {R[f]['W']*G*MP/(R[f]['d']*c*c):.4f}")
P("  W <= 1 and q <= 1: kappa 1/2 needs G M/(r c^2) = 1/4, black holes that touch (K735); kappa 0.354 needs 1/8")
J = json.load(open("../../closure_2026_12_07/A0ZB3_a0z_on_halo_free_baryons/a0zb3.json")); zm = J["zmed"]; ref = 2 / (math.log(10) * (1 + zm)); rows = {"primary": J["primary"], **J["robustness"]}
P(f"  Conserved grains: a0 grows as (1 + z)^2, that is {ref:+.3f} dex per unit z at the sample's middle redshift {zm:.2f}, a factor {1.25**2:.2f} by z 0.25 and 4 by z 1")
out = [k_ for k_, v in rows.items() if not (v["ci"][0] <= ref <= v["ci"][1])]
for k_, v in rows.items(): P(f"     A0ZB3 {k_:8s} {v['b']:+.3f} [{v['ci'][0]:+.3f}, {v['ci'][1]:+.3f}]  {'excludes it' if k_ in out else 'does not exclude it'}")
b, ci = J["primary"]["b"], J["primary"]["ci"]; s = (ci[1] - ci[0]) / 3.92
R["growth"] = "EXCLUDED" if "primary" in out else "NOT EXCLUDED"; P(f"  word: {R['growth']} by the primary row, {len(out)} of {len(rows)} rows; {(ref-b)/s:.1f} errors, {(ref-b)/math.hypot(s,0.255):.1f} once A0ZB5's systematic error of 0.255 is added")

P("\nForm B in its natural unit (A = 2 a0)"); g = np.logspace(-4, 4, 4001); B = g * g / (g + 1); p = g - B
check("b = sqrt((g + p)^2 + A^2) - A", np.abs(np.sqrt((g + p)**2 + 4) - 2 - B).max() < 1e-9 * 1e4)
s = np.logspace(-9, 6, 400001); den = 2 / (1 + s)**3; tr = lambda y_: float(((y_[1:] + y_[:-1]) / 2 * np.diff(s)).sum())
check("b = average of (g - s) over thresholds s below g, spread 2 a0^2/(a0 + s)^3, mean a0", all(abs(tr(np.clip(x_ - s, 0, None) * den) / (x_ * x_ / (x_ + 1)) - 1) < 1e-4 for x_ in (0.03, 0.3, 1, 3, 30)) and abs(tr(s * den) - 1) < 1e-4)

brk = [t for t, v in (("weight", any(R[f]["W"] > 1 for f in RHO)), ("pressure", any(R[f]["w"] > -0.9 for f in RHO)), ("stability", any(R[f]["t"] < AGE for f in RHO))) if v]
word = "BREAKS (" + ", ".join(brk) + ")" if brk else ("DERIVED" if R["T1"] == "EXACT" and R["T2"] == "NO CHOICE" and R["T6"] == "DERIVED" else "CANDIDATE")
P(f"\nWORD: {word}. T1 {R['T1']}, T2 {R['T2']}, T6 {R['T6']}, growth with redshift {R['growth']}\nfailed checks: {bad if bad else 'none'}"); sys.exit(1 if bad else 0)
