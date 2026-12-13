#!/usr/bin/env python3
"""Independent verification of T4 (SPARC RAR + HCR1/AGC 114905 HUD retention).

Uses the committed record machinery read-only: astra_63_push/join/replay.py (join + sigmas + seed-11
bootstrap), closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv + hcr1.json, and
qwen_38_experiment/data/rar_sparc_a0units.json.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import csv, json, math, os, sys
sys.dont_write_bytecode = True
import numpy as np

LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
JOIN = os.path.join(REPO, "astra_63_push", "join")
sys.path.insert(0, JOIN)
import replay  # noqa: E402

MSUN = 1.98892e30; KPC = 3.0856775814913673e19; G = 6.67430e-11
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
MU0 = 198.0 / (1e6 * KPC / 1000)          # 1/m  (198/Mpc)
RHO_C0 = 2.2716978334376505e-27            # kg/m^3
RT = 4.501715166606062 * 0.7145579629533432   # kpc (the criteria's r_t)

print("r_t = %.6f kpc; mu0 = %.6e 1/m; rho_c0 = %.6e kg/m^3" % (RT, MU0, RHO_C0))

tab = os.path.join(REPO, "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv")
data = list(csv.DictReader(open(tab)))
ids = [r["name"] for r in data]
assert len(ids) == 105
cross, sig, rep = replay.join(ids)
print("join ok:", rep)

def boot(values, sig, seed=11):
    x = np.array(values, float)
    rng = np.random.default_rng(seed)
    samples = [np.median(x[ix] + rng.normal(0, 1, 105) * sig[ix]) for ix in (rng.integers(0, 105, 105) for _ in range(4000))]
    ci = np.percentile(samples, [2.5, 97.5])
    return float(np.median(x)), ci.tolist()

for lab, col in (("canonical", "D_B_can_J"), ("alt", "D_B_alt_J")):
    med, ci = boot([float(r[col]) for r in data], sig)
    print("CONTROL %-9s median %+.6f  ci95 [%+.6f, %+.6f]   (record: -0.422061 [-0.501650, -0.284836] / -0.459 [-0.540073, -0.322896])" % (lab, med, ci[0], ci[1]))

def law(g, a0):
    return g / 2 + math.sqrt(g * g / 4 + a0 * g)

def shift_row(row, foot, rho_star):
    Vc = float(row["Vc_central"]); a0 = A0[foot]
    gb = (Vc * 1e3) ** 2 / (RT * KPC)
    gl = law(gb, a0)
    rho_ph = 3 * (gl - gb) / (4 * math.pi * G * RT * KPC)
    mu = MU0 * math.sqrt(rho_ph / rho_star)
    Rcore_m = math.pi / mu
    f = 1 - math.exp(-((RT * KPC / Rcore_m) ** 2))
    gpred = gb + f * (gl - gb)
    return dict(Vc=Vc, gb=gb, gl=gl, rho_ph=rho_ph, mu_over_mu0=mu / MU0, f=f,
                dshift=math.log10(gl / gpred))

print()
print("=" * 100)
print("HUD retention: per-object shift at the frozen primary rho_* = rho_c0 and the scan")
print("=" * 100)
for foot, col in (("canonical", "D_B_can_J"), ("alt", "D_B_alt_J")):
    base = [float(r[col]) for r in data]
    print("[%s] baseline endpoint %+.6f" % (foot, boot(base, sig)[1][1]))
    for ratio in (1.0, 1e2, 1e3, 1e4, 2e4, 3e4, 5e4, 1e5):
        rho_star = RHO_C0 * ratio
        rows = [shift_row(r, foot, rho_star) for r in data]
        new = [b + s["dshift"] for b, s in zip(base, rows)]
        med, ci = boot(new, sig)
        print("  rho_*/rho_c0 %8.0e : mu_eff(Rsun)/mu0 median %10.3e, f median %.4f; median %+.4f (shift %+.4f), endpoint %+.4f (shift %+.4f)"
              % (ratio, float(np.median([r["mu_over_mu0"] for r in rows])), float(np.median([r["f"] for r in rows])),
                 med, med - boot(base, sig)[0], ci[1], ci[1] - boot(base, sig)[1][1]))
    # AGC 114905 (outside the 105: hcr1.json's own block; V = 23 km/s, FRD1)
    row114 = dict(name="AGC 114905", Vc_central="23.0")
    H = json.load(open(os.path.join(REPO, "closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json")))
    d114 = H["agc114905"][foot]["J"]
    for ratio in (1.0, 1e3, 1e4, 2e4, 3e4, 5e4, 1e5):
        s = shift_row(row114, foot, RHO_C0 * ratio)
        print("  AGC 114905 rho_*/rho_c0 %.0e: Vc %.1f gb %.3e gl %.3e rho_ph %.3e mu/mu0 %.2e f %.4f shift %+.4f -> %+.4f"
              % (ratio, s["Vc"], s["gb"], s["gl"], s["rho_ph"], s["mu_over_mu0"], s["f"], s["dshift"], d114 + s["dshift"]))

print()
print("=" * 100)
print("SPARC: binned RAR rms (30 log bins, median) and the same-law shift at a radius proxy")
print("=" * 100)
D = json.load(open(os.path.join(REPO, "qwen_38_experiment/data/rar_sparc_a0units.json")))
P = np.array(D["rows"]); x = P[:, 0]; y = P[:, 1]
lx = np.log10(x); nb = 30
edges = np.linspace(lx.min(), lx.max(), nb + 1)
idx = np.clip(np.digitize(lx, edges) - 1, 0, nb - 1)
xb, yb = [], []
for i in range(nb):
    m = idx == i
    if m.sum() >= 5:
        xb.append(np.median(x[m])); yb.append(np.median(y[m]))
xb = np.array(xb); yb = np.array(yb)
yp = xb / 2 + np.sqrt(xb * xb / 4 + xb)
res = np.log10(yb / yp)
print("N bins %d; baseline rms %.4f dex (line 0.0660; PD1 0.0563/0.0558); mean %+.4f" % (len(xb), float(np.sqrt(np.mean(res ** 2))), float(np.mean(res))))
for Rk in (5.0, 10.0):
    for ratio in (1.0, 1e2, 1e3, 1e4, 2e4, 3e4, 5e4, 1e5):
        rho_star = RHO_C0 * ratio
        gb = xb * A0["canonical"]; gobs = yb * A0["canonical"]
        pos = gobs > gb
        rho_ph = np.where(pos, 3 * (gobs - gb) / (4 * math.pi * G * Rk * KPC), 1.0)
        mu = np.where(pos, MU0 * np.sqrt(rho_ph / rho_star), 1.0)
        f = np.where(pos, 1 - np.exp(-((Rk * KPC / (np.pi / mu)) ** 2)), 1.0)
        dsh = np.log10(1.0 / f)
        rms = float(np.sqrt(np.mean((res + dsh) ** 2)))
        print("  R=%4.0f kpc rho_*/rho_c0 %8.0e: f median %.4f -> rms %.4f dex %s" %
              (Rk, ratio, float(np.median(f)), rms, "PASS" if rms <= 0.0660 else "FAIL"))
print()
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
