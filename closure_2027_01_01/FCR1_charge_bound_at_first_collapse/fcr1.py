"""FCR1: cold charge bound only at the first collapse; matter that joins later brings none.
Rules, words and checks: FROZEN_CRITERIA.md. Run: python3 fcr1.py [--S1] [--S2].
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, math, csv, os, re
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
S1 = "--S1" in sys.argv; S2 = "--S2" in sys.argv
Gk = 4.30091e-6                       # kpc (km/s)^2 / Msun
A0 = {"alt": 3490.5, "canonical": 3490.5 * 9.3603e-11 / 1.1312e-10}
FCOLD = 5.41 / 6.41
# cosmology of the record, for infall (kpc, Msun, Gyr)
Gg = 4.498e-6; H0 = 0.06893; Om = 0.315; OL = 0.685
rho_m0 = Om * 3 * H0**2 / (8 * math.pi * Gg)
Ez = lambda a: math.sqrt(Om / a**3 + OL)
def t_of_a(a): return quad(lambda x: 1 / (x * H0 * Ez(x)), 1e-9, a, limit=200)[0]
T0 = t_of_a(1.0)

def shell(M, ri, ab, tb, tend=T0):
    """returns (turnaround time, turnaround radius) or None"""
    H = H0 * Ez(ab); lam = OL * H0**2
    f = lambda t, y: [y[1], -Gg * M / y[0]**2 + lam * y[0]]
    ev = lambda t, y: y[1]; ev.terminal = True; ev.direction = -1
    s = solve_ivp(f, [tb, tend], [ri, H * ri], events=ev, rtol=1e-9, atol=1e-12)
    if s.t_events[0].size == 0: return None
    return s.t_events[0][0], s.y_events[0][0][0]

def infall(Ms, zb, n=300):
    """charge gathered by a seed Ms born charge-free at z_b: (r sorted, cumulative charge)"""
    ab = 1 / (1 + zb); tb = t_of_a(ab); rho = rho_m0 / ab**3
    mb = np.logspace(-3, math.log10(30), n) * Ms
    rs, dm, prev = [], [], 0.0
    for m in mb:
        ri = (3 * m / (4 * math.pi * rho))**(1 / 3)
        r = shell(Ms + m, ri, ab, tb)
        if r is not None and tb + 2 * (r[0] - tb) <= T0:
            rs.append(r[1] / 2); dm.append((m - prev) * FCOLD)
        prev = m
    if not rs: return np.array([]), np.array([])
    rs = np.array(rs); dm = np.array(dm); o = np.argsort(rs, kind="stable")
    return rs[o], np.cumsum(dm[o])

def q_inside(r, cum, R):
    k = np.searchsorted(r, R, side="right")
    return float(cum[k - 1]) if k > 0 else 0.0

def glaw(gN, a0):
    x = gN / a0; return (x + math.sqrt(x * x + 4 * x)) / 2 * a0

def z_of_age(age_gyr):
    tb = T0 - age_gyr; lo, hi = 1e-4, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if t_of_a(mid) < tb: lo = mid
        else: hi = mid
    return 1 / lo - 1

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

P("FCR1: cold charge bound only at the first collapse; matter that joins later brings none")
P("information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
if S1: P("SABOTAGE S1: every T1 speed and dispersion times 2.5")
if S2: P("SABOTAGE S2: T2 with Q = 5.41 M_b in place of 5.41 M_star")

# ---------------- checks ----------------
checks = []
# K1a: background shell alone never turns round
ab = 1 / 7.0; tb = t_of_a(ab)
ri = (3 * 1e9 / (4 * math.pi * rho_m0 / ab**3))**(1 / 3)
k1a = shell(1e9, ri, ab, tb) is None
# K1b: top hat, early start with small excess, turnaround density / mean density of that time = 5.55
ai = 1e-3; ti = t_of_a(ai); d = 3e-2
Mbg = 1e10; rho_i = rho_m0 / ai**3; r0 = (3 * Mbg / (4 * math.pi * rho_i))**(1 / 3)
# growing-mode start: excess d with velocity perturbation -d/3 H r (pure growing mode in EdS-like early times)
H = H0 * Ez(ai); lam = OL * H0**2; M = Mbg * (1 + d)
f = lambda t, y: [y[1], -Gg * M / y[0]**2 + lam * y[0]]
ev = lambda t, y: y[1]; ev.terminal = True; ev.direction = -1
s = solve_ivp(f, [ti, 60], [r0, H * r0 * (1 - d / 3)], events=ev, rtol=1e-10, atol=1e-12)
tta, rta = s.t_events[0][0], s.y_events[0][0][0]
# mean density at turnaround time
alo, ahi = 1e-3, 3.0
for _ in range(80):
    am = (alo + ahi) / 2
    if t_of_a(am) < tta: alo = am
    else: ahi = am
ratio = (M / (4 / 3 * math.pi * rta**3)) / (rho_m0 / alo**3)
k1b = abs(ratio / 5.5517 - 1) < 0.02
checks.append(("K1 lone background shell never turns round", k1a))
checks.append((f"K1 top hat turns round at {ratio:.3f} x mean density (5.552 +- 2%)", k1b))
# K2: Q = 0 gives Newton; Q unbounded gives the law
a0 = A0["alt"]; Mb, R = 1.5e9, 8.0; gN = Gk * Mb / R**2
Vn = math.sqrt(gN * R); Vl = math.sqrt(glaw(gN, a0) * R)
def v_capped(Mb, R, Q, a0):
    gN = Gk * Mb / R**2; need = (glaw(gN, a0) - gN) * R**2 / Gk
    return math.sqrt(Gk * (Mb + min(Q, need)) / R)
checks.append(("K2 Q = 0 gives Newton, Q unbounded gives the law",
               abs(v_capped(Mb, R, 0, a0) / Vn - 1) < 1e-12 and abs(v_capped(Mb, R, 1e30, a0) / Vl - 1) < 1e-12))
# K3: deep-law sigma formula against the law's speed: sigma^4 = (4/81) G M a0 equals V_flat^4 * 4/81 (isotropic deep limit)
Mt = 1e6; Vf4 = Gk * Mt * a0
Rbig = 1e4; gNb = Gk * Mt / Rbig**2
vdeep4 = (glaw(gNb, a0) * Rbig)**2
checks.append((f"K3 deep-law speed^4 against G M a0: {vdeep4 / Vf4:.4f} (1 +- 1%)", abs(vdeep4 / Vf4 - 1) < 0.01))

# ---------------- T1: debris-born ----------------
# Lelli et al. 2015 (arXiv 1509.05404) Tables 7, 8: Vcirc +- err (km/s), R_out (kpc), M_bar +- err (1e8 Msun)
LELLI = [("NGC 5291N", 45, 9, 4.8, 15.6, 1.7), ("NGC 5291S", 35, 6, 7.2, 15.9, 2.1),
         ("NGC 5291SW", 28, 7, 4.8, 7.1, 1.2), ("NGC 7252E", 18, 5, 4.5, 3.9, 0.5),
         ("NGC 7252NW", 21, 6, 7.7, 8.2, 0.8), ("VCC 2062", 16, 7, 2.6, 1.4, 0.3)]
# Arp 72 (arXiv 2608.18385) Tables 5, 6: v_c (+err, -err), R_out, M_bary +- err
ARP = [("Arp 72b", 16, 16, 3, 0.6, 0.57, 0.13), ("Arp 72c", 21, 10, 6, 4.5, 4.29, 0.35)]
# Flores et al. 2016 (arXiv 1512.02227) for NGC 5291N: V 40 +- 10 (stellar PA/i), M_bar 3.6 (+2.0/-1.7): FRAGILE row
FLORES_N = ("NGC 5291N (Flores)", 40, 10, 4.8, 3.6, 1.85)
# dispersions: DF4 (arXiv 2309.08592) sigma 8.0 +2.3/-1.9, stars-only 7 +- 1; M_star from the paper's own stars-only value
#   through its Wolf relation M_1/2 = 3 sigma^2 R_1/2 / G with R_1/2 = 2.1 kpc: M_star = 2 M_1/2.
#   DF9 (arXiv 2603.15860) sigma 6.5 +3.9/-4.3, stars-only 8.3 +0.9/-1.4, M_star 1.4e8.
DF4_Ms = 2 * 3 * 7.0**2 * 2.1 / Gk
DISP = [("DF4", 8.0, 2.3, 1.9, 7.0, 1.0, 1.0, DF4_Ms, 2.1), ("DF9", 6.5, 3.9, 4.3, 8.3, 0.9, 1.4, 1.4e8, None)]
ZB_TDG = z_of_age(1.0)   # tidal dwarfs: born within the last 1 Gyr (star ages 0.3 to 0.8 Gyr, discs < 1 orbit)
ZB_TRAIL = 1.0           # the trail: collision about 8 Gyr ago

def t1(foot, use_flores=False):
    a0 = A0[foot]; rows = []
    lel = [FLORES_N if (use_flores and r[0] == "NGC 5291N") else r for r in LELLI]
    for name, V, eV, R, Mb8, eMb8 in lel:
        V = V * (2.5 if S1 else 1); Mb = Mb8 * 1e8
        r, cum = infall(Mb, ZB_TDG); Q = q_inside(r, cum, R)
        gN = Gk * Mb / R**2
        preds = {"Newton": math.sqrt(gN * R), "rule": math.sqrt(Gk * (Mb + Q) / R), "law": math.sqrt(glaw(gN, a0) * R)}
        rows.append((name, V, eV, eV, eMb8 / Mb8, preds, Q / Mb))
    for name, V, ep, em, R, Mb8, eMb8 in ARP:
        V = V * (2.5 if S1 else 1); Mb = Mb8 * 1e8
        r, cum = infall(Mb, ZB_TDG); Q = q_inside(r, cum, R)
        gN = Gk * Mb / R**2
        preds = {"Newton": math.sqrt(gN * R), "rule": math.sqrt(Gk * (Mb + Q) / R), "law": math.sqrt(glaw(gN, a0) * R)}
        rows.append((name, V, ep, em, eMb8 / Mb8, preds, Q / Mb))
    for name, s, ep, em, sN, eNp, eNm, Ms, R12 in DISP:
        s = s * (2.5 if S1 else 1)
        r, cum = infall(Ms, ZB_TRAIL); Q = q_inside(r, cum, (R12 or 2.0))
        preds = {"Newton": sN, "rule": sN * math.sqrt(1 + Q / Ms), "law": (4 / 81 * Gk * Ms * a0)**0.25}
        rows.append((name, s, ep, em, 0.0, preds, Q / Ms, (eNp, eNm, sN)))
    res = {"Newton": 0.0, "rule": 0.0, "law": 0.0}; lines = []
    for row in rows:
        name, V, ep, em, fm, preds, qf = row[:7]
        parts = []
        for k, Vp in preds.items():
            e = (ep if Vp > V else em) / V
            emod = 0.5 * fm
            if len(row) > 7 and k != "law":
                eNp, eNm, sN = row[7]; emod = (eNp if Vp < V else eNm) / sN
            sl = math.sqrt(e**2 + emod**2) / math.log(10)
            z = (math.log10(V) - math.log10(Vp)) / sl
            res[k] += z * z; parts.append(f"{k} {Vp:5.1f} ({z:+.2f})")
        lines.append(f"  {name:<20} seen {V:5.1f}  " + "  ".join(parts) + f"  charge gathered inside / ordinary {qf:.3f}")
    return res, lines, len(rows)

def word_t1(res, n):
    lim = CHI2.ppf(0.95, n)
    if res["law"] < res["rule"] - 4: return "THE LAW FITS BETTER"
    if res["rule"] <= lim and res["law"] - res["rule"] >= 4: return "NEWTONIAN AS THE RULE SAYS"
    return "CANNOT TELL"

# ---------------- T2: 15 resolved gas-rich ultra-diffuse galaxies ----------------
HRC = os.path.join(ROOT, "closure_2026_12_07", "HRC1_hud_resolved_curves", "hrc1_inputs.csv")
def t2(foot, drop_below_newton=False):
    a0 = A0[foot]; res = {"Newton": 0.0, "rule": 0.0, "law": 0.0}; pulls = []; lines = []; n = 0
    for r in csv.DictReader(open(HRC)):
        try:
            MHI = 10**float(r["logMHI"]); Ms = 10**float(r["logMstar"]); R = float(r["R_out_kpc"]); V = float(r["V_kms"]); i = float(r["i_deg"])
        except (ValueError, KeyError, TypeError):
            continue
        ei = (float(r["ei_lo"]) + float(r["ei_hi"])) / 2; eV = (float(r["eV_lo"]) + float(r["eV_hi"])) / 2
        Mb = 1.33 * MHI + Ms; gN = Gk * Mb / R**2
        if drop_below_newton and V < math.sqrt(gN * R): continue
        Q = 5.41 * (Mb if S2 else Ms)
        preds = {"Newton": math.sqrt(gN * R), "rule": v_capped(Mb, R, Q, a0), "law": math.sqrt(glaw(gN, a0) * R)}
        sl = math.sqrt((eV / V)**2 + (math.radians(ei) / math.tan(math.radians(i)))**2 + (0.04 * math.log(10))**2) / math.log(10)
        parts = []
        for k, Vp in preds.items():
            z = (math.log10(V) - math.log10(Vp)) / sl; res[k] += z * z; parts.append(f"{k} {Vp:5.1f} ({z:+.2f})")
            if k == "rule": pulls.append(z)
        n += 1
        lines.append(f"  {r['galaxy'][:22]:<23} seen {V:5.1f}  " + "  ".join(parts))
    return res, float(np.median(pulls)), lines, n

def word_t2(res, med):
    if res["rule"] <= res["law"] / 2 and abs(med) <= 1: return "THE RULE CARRIES THEM"
    if res["rule"] <= res["law"] / 2: return "THE RULE HELPS, DOES NOT CARRY"
    return "NO HELP"

words = {}
for foot in ["alt", "canonical"]:
    P(f"\n=== footing {foot} (a0 = {A0[foot]:.1f} (km/s)^2/kpc) ===")
    res, lines, n = t1(foot)
    P(f"T1 debris-born, n = {n}; tidal dwarfs born at z = {ZB_TDG:.3f} (1 Gyr), trail at z = {ZB_TRAIL}")
    for l in lines: P(l)
    w1 = word_t1(res, n)
    P(f"  chi-square: Newton {res['Newton']:.1f}, rule {res['rule']:.1f}, law {res['law']:.1f}; 95% point for {n}: {CHI2.ppf(0.95, n):.1f}")
    P(f"  T1 word ({foot}): {w1}")
    resF, _, nF = t1(foot, use_flores=True); wF = word_t1(resF, nF)
    P(f"  with Flores's NGC 5291N: rule {resF['rule']:.1f}, law {resF['law']:.1f}: {wF}")
    res2, med, lines2, n2 = t2(foot)
    P(f"T2 resolved gas-rich ultra-diffuse, n = {n2}; rule: charge = 5.41 x {'M_b' if S2 else 'M_star'}")
    for l in lines2: P(l)
    w2 = word_t2(res2, med)
    P(f"  chi-square: Newton {res2['Newton']:.1f}, rule {res2['rule']:.1f}, law {res2['law']:.1f}; median pull of the rule {med:+.2f}")
    P(f"  T2 word ({foot}): {w2}")
    res2d, medd, _, n2d = t2(foot, drop_below_newton=True); w2d = word_t2(res2d, medd)
    P(f"  without the rows below Newton (n = {n2d}): rule {res2d['rule']:.1f}, law {res2d['law']:.1f}, median {medd:+.2f}: {w2d}")
    words[foot] = (w1, wF, w2, w2d)

# ---------------- T3: collapse-born bodies through PAM1 ----------------
pam = os.path.join(ROOT, "closure_2027_01_01", "PAM1_the_patch_by_abundance", "pam1.out")
P("\nT3 collapse-born bodies, words of PAM1 as pushed (no rerun):")
if os.path.exists(pam):
    for ln in open(pam):
        if "WORD" in ln and "first" not in ln: P("  " + ln.strip())
P("  PAM1's addenda (shown, not voted): the Milky Way as one galaxy of the 0.2 dex spread lands in VIR1's window for 31 to 39 per cent of such galaxies; EJB1: the gas the census misses can be blown out with 9 per cent of the supernova energy")

# ---------------- words ----------------
P("\nT4 sealed (no data on disk): gas-rich ultra-diffuse galaxies' gas metallicity lies at least 0.2 dex below SPARC dwarfs / the star-forming dwarf relation at the same star mass; on or above refutes reading T2")
ok = all(c[1] for c in checks)
P("\nchecks:")
for c in checks: P(f"  {'PASS' if c[1] else 'FAIL'}  {c[0]}")
P(f"checks: {sum(c[1] for c in checks)} of {len(checks)} pass")
wa, wc = words["alt"], words["canonical"]
frag1 = [x for x, y in [("Flores's NGC 5291N", wa[1] != wa[0]), ("canonical", wc[0] != wa[0])] if y]
frag2 = [x for x, y in [("rows below Newton dropped", wa[3] != wa[2]), ("canonical", wc[2] != wa[2])] if y]
t1w = wa[0] + (", FRAGILE (" + "; ".join(frag1) + ")" if frag1 else "")
t2w = wa[2] + (", FRAGILE (" + "; ".join(frag2) + ")" if frag2 else "")
if not ok: t1w = t2w = "NOT EVALUABLE (a check fails)"
P(f"WORD T1: {t1w}")
P(f"WORD T2: {t2w}")
P("Termination line: FCR1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
name = "fcr1" + ("_S1" if S1 else "") + ("_S2" if S2 else "") + ".out"
open(os.path.join(HERE, name), "w").write("\n".join(out) + "\n")
