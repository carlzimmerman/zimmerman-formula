"""NWT16: what could set the amount 5.41?  Equations and tests of CANDIDATES.md. NWT16_MUTATE=1 sets the drag to zero.
All shares are per baryon rest energy: y = p/(rho_b a^3), x_M = M a^3/(rho_b a^3), e = eps/m_b (negative), dust = y - e."""
import json, math, os, sys
import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp

MUT = os.environ.get("NWT16_MUTATE") == "1"
c, G, hbar, eV = 299792458.0, 6.67430e-11, 1.054571817e-34, 1.602176634e-19
Mpc = 3.0856775814913673e22
h, OB = 0.674, 0.0
H0 = 67.4e3 / Mpc
OR = 4.184e-5 / h**2                    # photons + three light neutrinos, textbook
MB_GEV = 0.9372                          # rest energy per baryon used by R541D (5.0700 / 5.410)
TARGET = {"canonical": (9.360324825e-11, 0.02236, 5.410), "alt": (1.131203541e-10, 0.02234, 5.412)}
MU = {"198": 198.0, "2.512e4": 2.512e4, "8.887e6": 8.887e6}
ZSPH, ZMEV = 131.7e9 / 2.3482e-4 * (106.75 / 3.909) ** (1 / 3), 1e6 / 2.3482e-4 * (11 / 4) ** (1 / 3)
WIN = 0.012
out = []
def P(s=""):
    print(s); out.append(s)

# ---------- exact statements ----------
P("== exact statements (sympy) ==")
n, M, g, C, Ce, D, eps, nb, a, p = sp.symbols("n M gamma C C_e D epsilon n_b a p", real=True)
E = n + n**2 / (2 * M)
P(f"T4  dE/dn = {sp.simplify(sp.diff(E, n))} = Q ; fixed point of dn/dt = -gamma dE/dn: n = {sp.solve(sp.diff(E, n), n)[0]}")
Ns = sp.symbols("N", real=True); f = sp.Function("C")
sol = sp.dsolve(sp.Eq(f(Ns).diff(Ns), -D * (f(Ns) - Ce)), f(Ns), ics={f(0): C}).rhs
P(f"T1  linear drag, memory dC_end/dC_start after one unit of N: {sp.simplify(sp.diff(sol, C).subs(Ns, 1))} ; pure source: 1")
B = sp.symbols("B", positive=True)
ndust = sp.solve(sp.Eq(a**3 * (M * (sp.Symbol('Q') - 1) + eps * B / a**3), p), sp.Symbol('Q'))[0]
P(f"T5  after the ramp n = M (Q - 1) = {sp.simplify(M * (ndust - 1))}")

# ---------- ties ----------
P("\n== ties: how the amount left depends on the switch-off, and the slip allowed by |S| <= 9e-6 ==")
for name, pw in [("baryons (n_eq ~ a^-3)", 3), ("photon number (a^-3)", 3), ("radiation or Hubble (a^-4)", 4), ("dark energy (a^0)", 0)]:
    s = 3 - pw
    P(f"{name:28s} dlnC/dln a_off = {s:+d} ; allowed slip of the switch against the plasma: " + ("any" if s == 0 else f"{9e-6/abs(s):.1e}"))

def run(ft):
    a0, wb, R = TARGET[ft]
    ob = wb / h**2
    rhoc = 3 * H0**2 / (8 * math.pi * G)
    rho_b = ob * rhoc
    rho_de = 4 * a0**2 / (c**2 * G)
    n_gam = 410.73e6
    xM0 = lambda mu: 2 * mu**2 / (3 * (H0 / c * Mpc) ** 2 * ob)      # M a^3 / rho_b0 at a = 1
    frad = lambda z, y: y * ob / (OR * (1 + z))                      # dust share of radiation
    r = {}
    P(f"\n================ {ft}: a0 {a0:.4e}, omega_b {wb} ================")
    P("-- T3: share f of radiation at switch-off needed for the amount on record is computed after the forms --")
    # ---- forms without a new number, printed first ----
    forms = [("Z1 one baryon rest energy per baryon", 1.0)]
    for k, mu in MU.items():
        aoff = math.sqrt(math.sqrt(OR) * H0 / (c * mu / Mpc))
        forms.append((f"Z2 radiation tie, off at H = c mu_K, mu_K {k}", OR / ob / aoff))
    forms.append(("Z3 dark-energy tie, off at z 1e5", rho_de / rho_b / 1e15))
    m4 = (rho_de * c**2 * (hbar * c) ** 3) ** 0.25
    forms.append((f"Z4 mass per photon = dark-energy scale ({m4/eV*1e3:.3f} meV)", m4 * n_gam / (rho_b * c**2)))
    for k, mu in MU.items():
        forms.append((f"Z5 mass per photon = hbar c mu_K, mu_K {k}", hbar * c * mu / Mpc * n_gam / (rho_b * c**2)))
    forms.append(("Z6 mass per photon = hbar a0/c", hbar * a0 / c * n_gam / (rho_b * c**2)))
    P("-- forms without a new number: predicted ratio, BEFORE any comparison --")
    for nme, v in forms:
        P(f"   {nme:62s} R = {v:.4g}")
    P("   Z7 passive drag alone                                          R < 0 (n = -M)")
    hits = [nme for nme, v in forms if abs(v / R - 1) <= WIN]
    ln = [math.log(v) for _, v in forms]
    chance = (len(forms) + 1) * 2 * WIN / (max(ln) - min(ln))
    near = min(forms, key=lambda t: abs(math.log(t[1] / R)))
    P(f"-- comparison with {R}: hits {len(hits)} of {len(forms)+1}; nearest: {near[0]} at {near[1]/R:.3f} of it; chance of a hit somewhere "
      f"{chance*100:.2f} % if spread over the list's own span, {(len(forms)+1)*2*WIN/math.log(100)*100:.1f} % if all lay within two decades")
    for z in (1e5, 1e7, 1e9):
        P(f"   T3: share of radiation needed at z {z:.0e}: {frad(z, R):.2e}")

    # ---- K1 ----
    e_late = -R                                                        # the one input; R = |Delta eps|/m_b
    def solve(yi, e=e_late, g0=5.0, zd=1e12, zr=1e7, w=0.2, mu=MU["8.887e6"], zend=1e3):
        if MUT: g0 = 0.0
        N0, N1, Nd, Nr = -math.log(ZSPH), -math.log(zend), -math.log(zd), -math.log(zr)
        x0 = xM0(mu)
        ramp = lambda N: e * 0.5 * (1 + math.tanh((N - Nr) / w))
        y = yi
        if g0 > 0:                                                     # drag on from the sphaleron freeze to z_d
            s = solve_ivp(lambda N, y: [-g0 * (x0 * math.exp(3 * N) + y[0] - ramp(N))], (N0, Nd), [yi], rtol=1e-11, atol=1e-16, method="LSODA")
            y = s.y[0, -1]
        return y - ramp(N1), y, g0 * (Nd - N0)
    P(f"-- K1: drag (g0 = 5 per e-fold) from the sphaleron freeze z {ZSPH:.2e} to z_d 1e12, ramp at z 1e7, width 0.2; input |Delta eps| = {R*MB_GEV:.3f} GeV per baryon --")
    base, yb, Dg = solve(0.0)
    P1 = 0.0
    for yi in (-1e3, -R, 0.0, R, 1e3):
        v = solve(yi)[0]; P1 = max(P1, abs(v / R - 1))
        P(f"   start {yi:9.3f} x baryons -> amount {v:.6f} x baryons")
    P(f"   drag integral D = {Dg:.1f}; needed for 1 % from a start of 1e3: {math.log(1e3/(0.01*R)):.1f}")
    mu = MU["8.887e6"]; X = lambda z, m=mu: R * (1 + z) ** 3 / xM0(m)
    S = 1e3 / R * math.exp(-Dg) + abs(xM0(mu) / 1e36 / R)
    Dn = Dg if not MUT else 0.0
    if MUT: S = 1e3 / R
    yM = lambda z: xM0(mu) / z**3
    clock_bbn = abs(-yM(1e12)) * ob / (OR * ZMEV)
    take = lambda z, m=mu: frad(z, R) * (1 + X(z, m) / 2)
    z99 = 1e7 * math.exp(-0.2 * math.atanh(0.98))
    w3400 = X(3400) / 2
    # windows
    def window(m):
        zz = np.logspace(5, 11, 60001); ok = np.array([take(z, m) <= 0.01 for z in zz]) & (zz >= 2e6)
        return (zz[ok][0], zz[ok][-1]) if ok.any() else None
    wh, wl = window(mu), window(MU["2.512e4"])
    ms = np.logspace(4, 7, 3001); mmin = next(m for m in ms if window_ok(m, take))
    zdmin = (100 * xM0(mu) / R) ** (1 / 3)
    tests = {"P1": P1 <= 0.01, "P2": S <= 9e-6, "P3": clock_bbn <= 0.067, "P4": take(1e7) <= 0.01 and z99 >= 2e6, "P5": z99 >= 1e5, "P6": w3400 <= 0.01}
    P(f"   P1 worst |dR/R| over starts {P1:.2e} ; P2 left-over separate ripple for an order-one start ripple {S:.1e} (line 9e-6)")
    P(f"   P3 clock energy / radiation at 1 MeV {clock_bbn:.1e} ; P4 energy taken at the ramp {take(1e7):.2e} of the radiation, 99 % done by z {z99:.2e}")
    P(f"   P6 w at z 3400 {w3400:.1e}")
    P(f"   ramp window at mu_K 8.887e6: " + (f"z {wh[0]:.2e} to {wh[1]:.2e}" if wh else "none") + "; at 2.512e4: " + (f"{wl[0]:.2e} to {wl[1]:.2e}" if wl else "none") + f"; smallest mu_K with a window {mmin:.2e} per Mpc")
    P(f"   drag must be off (1 % remainder) above z {zdmin:.2e}")
    # P7: tuned numbers
    var = {"eps": [solve(0, e=e_late * k)[0] for k in (0.9, 1.1)], "z_d": [solve(0, zd=k)[0] for k in (1e11, 1e13)], "drag rate": [solve(0, g0=k)[0] for k in (3, 10)],
           "z_r": [solve(0, zr=k)[0] for k in (6e6, 6e7)], "ramp width": [solve(0, w=k)[0] for k in (0.1, 0.3)], "mu_K": [solve(0, mu=k)[0] for k in (4e6, 2e7)],
           "start": [solve(k)[0] for k in (-R, R)]}
    rng = {"eps": math.log(1.1 / 0.9), "z_d": math.log(100), "drag rate": math.log(10 / 3), "z_r": math.log(10), "ramp width": math.log(3), "mu_K": math.log(5), "start": 1.0}
    tuned = []
    for k, (u, v) in var.items():
        s = abs(v - u) / R / rng[k]
        if s >= 0.01: tuned.append(k)
        P(f"   P7 |dR/R| per e-fold of {k:11s} {s:.2e}" + ("  TUNED" if s >= 0.01 else ""))
    wrong = solve(0.0, zd=1e5, zr=1e7)[0]
    P(f"   order check: drag kept on after the ramp (to z 1e5) leaves {wrong:.3f} x baryons: the drag must stop first")
    # stiff budget (post hoc, see DEPARTURES)
    ymax = lambda z, fr: math.sqrt(2 * xM0(mu) * fr * OR / ob * (1 + z) ) / (1 + z) ** 1 / math.sqrt(1 + z)
    P(f"   post hoc: largest start whose stiff energy is <= 0.067 of radiation at 1 MeV: {ymax(ZMEV, 0.067):.3f} x baryons (energy equal to radiation at z 1e12: {ymax(1e12, 1.0):.2e})")
    fixed = bool(hits) and all(tests.values()) and chance < 0.01
    word = "AMOUNT FIXED" if fixed else ("NEEDS ONE INPUT" if all(tests.values()) and tuned == ["eps"] else "NO SELECTION")
    P(f"   tests {tests}; tuned {tuned}")
    P(f"WORD {ft}: {word}" + (f" (|Delta eps| = {R*MB_GEV:.2f} GeV handed to the clock per baryon = {R} baryon rest energies)" if word == "NEEDS ONE INPUT" else ""))
    return dict(word=word, forms=dict(forms), hits=hits, chance=chance, tests={k: bool(v) for k, v in tests.items()}, tuned=tuned, base=base)

def window_ok(m, take):
    return take(2e6, m) <= 0.01

res = {ft: run(ft) for ft in TARGET}
tag = "_MUTATE" if MUT else ""
json.dump(res, open(f"nwt16{tag}.json", "w"), indent=1)
bad = any(v["word"] != "NEEDS ONE INPUT" for v in res.values())
P(f"\nexit {1 if bad else 0}")
sys.exit(1 if bad else 0)
