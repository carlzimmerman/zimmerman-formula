"""NIS1 -- is there a new ingredient that fixes form B's screening length L*?  Criteria FROZEN_CRITERIA.md.
Run: python3 -I -B nis1.py   (main -> nis1.out / nis1.json);  python3 -I -B nis1.py --mutate  (kappa = 1 in rho_DE).
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 and P9 stay ADOPTED; adopts nothing.
"""
import sys, os, math, json

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


# CODATA 2018
c, G, hbar, kB = 299792458.0, 6.67430e-11, 1.054571817e-34, 1.380649e-23
m_p, m_e, eV = 1.67262192369e-27, 9.1093837015e-31, 1.602176634e-19
Msun, pc, Mpc = 1.98847e30, 3.0856775814913673e16, 3.0856775814913673e22
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FLOOR = {"canonical": 21.68, "alt": 22.85}
UPPER = 90.0
KAPPA = 1.0 if MUT else 0.5
OM_L, OM_M, OM_B, TCMB, MU = 0.685, 0.315, 0.049, 2.7255, 1.22
M_NU = 0.05 * eV / c ** 2

CHK = {}


def check(cid, ok, val, what):
    CHK[cid] = dict(ok=bool(ok), val=val, what=what)
    P(f"  [{cid}] {'PASS' if ok else 'FAIL'}  {val}  {what}")


def rM(M, a0):
    return math.sqrt(G * M / a0)


def qjeans(rho, m):
    return (math.pi ** 3 * hbar ** 2 / (G * rho * m * m)) ** 0.25


def jeans_len(T, rho):
    cs = math.sqrt(5 * kB * T / (3 * MU * m_p))
    return cs * math.sqrt(math.pi / (G * rho))


R = dict(lane="NIS1", mutate=MUT, criteria="1437bfb205 (local)", departures="DEPARTURES.md D1-D7", footings={})
P("=" * 100)
P("NIS1  new-ingredient search for L*" + ("   *** MUTATE: kappa = 1 in rho_DE ***" if MUT else ""))
P("=" * 100)
words = {}
for foot, a0 in A0.items():
    P(f"\n--- footing {foot}: a0 {a0:.4e} m/s^2; window [{FLOOR[foot]}, {UPPER}] pc")
    rho_DE = a0 ** 2 / (0.25 * c ** 2 * G) if not MUT else a0 ** 2 / (KAPPA ** 2 * c ** 2 * G)
    k1 = abs(0.5 * c * math.sqrt(G * rho_DE) / a0 - 1)
    check(f"K1_{foot}", k1 < 1e-12, f"{k1:.1e}", "rho_DE round-trips to a0 = (1/2) c sqrt(G rho_DE)")
    H0 = math.sqrt(8 * math.pi * G * rho_DE / (3 * OM_L)); h = H0 * Mpc / 1e5
    rho_crit = 3 * H0 ** 2 / (8 * math.pi * G)
    lP = math.sqrt(hbar * G / c ** 3); mP = math.sqrt(hbar * c / G)
    M_ch = (hbar * c / G) ** 1.5 / m_p ** 2
    z1 = 1101.0; rho_rec = OM_M * rho_crit * z1 ** 3; lJr = jeans_len(TCMB * z1, rho_rec)
    M_J = (math.pi / 6) * rho_rec * lJr ** 3
    m_DE = (rho_DE * c ** 2 * (hbar * c) ** 3) ** 0.25 / c ** 2
    m_a0 = hbar * a0 / c ** 3
    kfs = 0.82 * (M_NU * c ** 2 / eV) * h / Mpc
    L = {
        "A1 c^2/a0": (c * c / a0, False),
        "A2 c/H0": (c / H0, False),
        "A3 dark-energy length": ((hbar * c / (rho_DE * c ** 2)) ** 0.25, False),
        "A4 Planck length": (lP, False),
        "A5 sqrt(l_P c/H0)": (math.sqrt(lP * c / H0), False),
        "A6 r_M(Planck mass)": (rM(mP, a0), False),
        "A7 r_M(proton)": (rM(m_p, a0), False),
        "A8 r_M(Chandrasekhar)": (rM(M_ch, a0), False),
        "A9 r_M(Jeans mass, recombination)": (rM(M_J, a0), False),
        "A10 neutrino Compton": (hbar / (M_NU * c), True),
        "A11 neutrino free-streaming": (2 * math.pi / kfs, True),
        "A12 IGM Jeans length today": (jeans_len(1e4, OM_B * rho_crit), True),
        "A13 quantum Jeans, m_DE at rho_DE": (qjeans(rho_DE, m_DE), True),
        "A14 quantum Jeans, hbar a0/c^3 at rho_DE": (qjeans(rho_DE, m_a0), True),
        "A15 quantum Jeans, m_nu at rho_DE": (qjeans(rho_DE, M_NU), True),
        "A16 quantum Jeans, m_e at rho_DE": (qjeans(rho_DE, m_e), True),
    }
    P(f"  H0 {H0 * Mpc / 1e3:.2f} km/s/Mpc; M_Ch {M_ch / Msun:.3f} Msun; M_J(rec) {M_J / Msun:.3e} Msun; m_DE c^2 {m_DE * c * c / eV:.3e} eV; "
      f"(hbar a0/c^3) c^2 {m_a0 * c * c / eV:.3e} eV")
    hits, tied_hits, lnv = [], [], []
    for k, (v, tied) in L.items():
        vpc = v / pc; lnv.append(math.log(vpc)); inw = FLOOR[foot] <= vpc <= UPPER
        if inw: (tied_hits if tied else hits).append(k)
        P(f"    {k:42s} {vpc:11.4e} pc  {'tied' if tied else '    '}  {'IN WINDOW' if inw else ''}")
    span = max(lnv) - min(lnv); win = 1.42; pchance = len(L) * win / span
    P(f"  look-elsewhere: N {len(L)}, span {span:.1f} in ln L ({span / math.log(10):.1f} decades), window {win:.2f} -> expected chance hits {pchance:.3f} (P(>= 1) = {1 - math.exp(-pchance):.3f})")
    if True:  # D2: K2 on both footings
        k2 = dict(lP=abs(lP / 1.616255e-35 - 1) < 1e-3, A3=0.05e-3 <= L["A3 dark-energy length"][0] <= 0.2e-3,
                  Mch=1.5 <= M_ch / Msun <= 2.0, fs=10 <= L["A11 neutrino free-streaming"][0] / Mpc <= 1000)
        check(f"K2_{foot}", all(k2.values()), str(k2), "Planck length; dark-energy length 0.05-0.2 mm; M_Ch 1.5-2.0 Msun; free-streaming 10-1000 Mpc")
    # B1
    near = {"m_DE": m_DE, "hbar a0/c^3": m_a0, "m_nu": M_NU, "m_e": m_e, "m_p": m_p, "Planck mass": mP}
    mfor = lambda Lpc: math.pi ** 1.5 * hbar / ((Lpc * pc) ** 2 * math.sqrt(G * rho_DE))
    m_lo, m_hi = mfor(UPPER), mfor(FLOOR[foot])
    k3 = max(abs(qjeans(rho_DE, m_hi) / (FLOOR[foot] * pc) - 1), abs(qjeans(rho_DE, m_lo) / (UPPER * pc) - 1))
    check(f"K3_{foot}", k3 < 1e-10, f"{k3:.1e}", "B1 inverted masses return L* = floor and 90 pc")
    coinc = [n for n, m in near.items() if m_lo / 2 <= m <= m_hi * 2]
    P(f"  B1: L* in the window needs m c^2 in [{m_lo * c * c / eV:.3e}, {m_hi * c * c / eV:.3e}] eV; nearest named masses: "
      + ", ".join(f"{n} {m * c * c / eV:.2e} eV (x{m / math.sqrt(m_lo * m_hi):.1e})" for n, m in near.items())
      + f"; coincidence within x2 (equivalent to a quantum-Jeans length in about 15-127 pc, wider than the strict window): {coinc or 'none'}")
    # B2
    up_mars = hbar / (9.98 * pc * 24.1e3)
    up_gc = min(hbar / (FLOOR[foot] * pc * v) for v in (0.88e3, 0.71e3))
    lo_dw = max(hbar / (UPPER * pc * v) for v in (20e3, 60e3))
    mlo2, mhi2 = lo_dw, min(up_mars, up_gc)
    b2 = "CONSISTENT" if mlo2 <= mhi2 else "EMPTY"
    P(f"  B2 (footing floor applied to both Pal 4 and Pal 14, the strictest reading): m c^2 bounds: Mars <= {up_mars * c * c / eV:.3e} eV, globulars <= {up_gc * c * c / eV:.3e} eV, dwarfs >= {lo_dw * c * c / eV:.3e} eV -> {b2}"
      + (f" [{mlo2 * c * c / eV:.3e}, {mhi2 * c * c / eV:.3e}] eV" if b2 == "CONSISTENT" else ""))
    if b2 == "CONSISTENT":
        wb = [hbar / (m * v) / pc for m in (mlo2, mhi2) for v in (0.3e3, 1e3)]
        gc = [hbar / (m * 0.71e3) / pc for m in (mlo2, mhi2)]
        P(f"      B2 predictions: wide binaries (v 0.3-1 km/s) L* {min(wb):.0f}-{max(wb):.0f} pc; Pal 14 L* {min(gc):.0f}-{max(gc):.0f} pc")
    if tied_hits or coinc:
        w = "DERIVED (CANDIDATE)"
    elif hits:
        w = "DIMENSIONAL HIT ONLY"
    else:
        w = "NONE IN THE CATALOGUE"
    words[foot] = w
    P(f"  NIS1 WORD [{foot}] (provisional until the gates below): {w}; untied hits {hits or 'none'}; tied hits {tied_hits or 'none'}; B2 {b2}")
    R["footings"][foot] = dict(lengths_pc={k: v / pc for k, (v, _) in L.items()}, hits=hits, tied_hits=tied_hits, p_chance=pchance,
                               B1=dict(m_eV=[m_lo * c * c / eV, m_hi * c * c / eV], coincidence=coinc),
                               B2=dict(word=b2, m_eV=[mlo2 * c * c / eV, mhi2 * c * c / eV]), word=w)
ok = all(v["ok"] for v in CHK.values())
P(f"\n  gates: {'ALL PASS' if ok else 'FAIL: ' + ', '.join(k for k, v in CHK.items() if not v['ok'])}")
if MUT:
    det = (not ok) and all(k.startswith("K1") for k, v in CHK.items() if not v["ok"])
    P(f"  MUTATE: {'K1 FAILS as required -> mutation detected' if det else 'mutation NOT detected as required'}")
elif not ok:
    P("  -> words NOT EVALUABLE")
else:
    P("  gates pass -> the words above stand: " + "; ".join(f"{f} {w}" for f, w in words.items()))
P("  kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says the data confirm, support or rule out a theory.")
R.update(checks=CHK, words=words if ok else "NOT EVALUABLE")
open(os.path.join(HERE, f"nis1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
json.dump(R, open(os.path.join(HERE, f"nis1{TAG}.json"), "w"), indent=1)
sys.exit((0 if det else 1) if MUT else (0 if ok else 1))
