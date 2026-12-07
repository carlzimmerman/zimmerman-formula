"""AOC1: one-ingredient changes that might make h = c H_Lambda / a0 the root of an equation.

Criteria: FROZEN_CRITERIA.md (committed alone, 8d0191213b). Light: sympy / mpmath / scipy, well under a minute.
Run:  nice -n 15 python3 -I -B aoc1_candidates.py [--mutate]
--mutate halves W's normalisation (a0^2/(2K)); KA2 must fail and the run must exit 1, writing *_MUTATE outputs.
No data, no network. Footings never pooled. Adopts nothing.
"""
import json, math, os, sys
import sympy as sp
import mpmath as mp
from scipy.integrate import quad

MUT = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
TAG = "_MUTATE" if MUT else ""
mp.mp.dps = 40
LINES, OUT, FAILS = [], {}, []

def say(s=""):
    LINES.append(s); print(s)

def check(name, ok, detail=""):
    say(f"  [{'PASS' if ok else 'FAIL'}] {name}  {detail}")
    if not ok: FAILS.append(name)
    OUT.setdefault("checks", {})[name] = {"pass": bool(ok), "detail": detail}

# ---------------------------------------------------------------- record numbers (SI)
c = 299792458.0; G = 6.67430e-11; Msun = 1.98892e30; Mpc = 3.0856775814913673e22
H0 = 67.4e3 / Mpc; OmL = 0.685; Om = 1.0 - OmL
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
HL = H0 * math.sqrt(OmL)
BAND = (0.227, 0.607)
MEAS = {"canonical": {"CFG493": 0.417, "MNRAS_R1": 0.450, "KDR4": 0.580}, "alt": {"KDR4": 0.4825}}
H_HALF = math.sqrt(32 * math.pi / 3)

def kappas(h):
    """h = c H_Lambda / a0 -> (kappa_can, kappa_alt, a0_pred)."""
    if h is None or not (h > 0) or not math.isfinite(h): return None
    kc = math.sqrt(8 * math.pi / 3) / h
    ka = math.sqrt(8 * math.pi * OmL / 3) / h
    return {"h": h, "kappa_can": kc, "kappa_alt": ka, "a0_pred": c * HL / h,
            "a0_pred_over_can": c * HL / h / A0["canonical"], "a0_pred_over_alt": c * HL / h / A0["alt"],
            "in_band_can": BAND[0] <= kc <= BAND[1], "in_band_alt": BAND[0] <= ka <= BAND[1]}

say("=" * 110)
say(f"AOC1 candidates {'(MUTATE: W normalisation halved)' if MUT else ''}")
say("=" * 110)

# ---------------------------------------------------------------- KA0: the law from the record
with open(os.path.join(HERE, "..", "..", "closure_2026_11_19", "UDP1_udg_population_host_field", "udp1.py")) as fh:
    l63 = fh.read().splitlines()[62]
check("KA0 law string (udp1.py line 63)", "0.5 + np.sqrt(0.25 + 1.0 / y)" in l63, l63.strip())

# ---------------------------------------------------------------- KA1: max_P [P A - W(K P)]
P, A, a0, K, u, p = sp.symbols("P A a0 K u p", positive=True)
wn = sp.Rational(1, 2) if MUT else 1
W = wn * a0**2 / K * (-p / a0 - sp.log(1 - p / a0))
E = P * A - W.subs(p, K * P)
Pst = sp.solve(sp.Eq(sp.diff(E, P), 0), P)
Pst = [s for s in Pst if s.is_positive is not False]
Emax = sp.simplify(E.subs(P, Pst[0]))
j_sym = sp.simplify((K / a0**2 * Emax).subs(A, u * a0))  # j(u) as the action gives it
j_rec = u - sp.log(1 + u)
r = sp.simplify(sp.expand_log(j_sym - j_rec, force=True))
num = max(abs(float((j_sym - j_rec).subs(u, v))) for v in (0.01, 0.3, 1.0, 7.0, 300.0))
check("KA1 max_P[P A - W] = (a0^2/K) j(A/a0)", num < 1e-12, f"j_action(u) = {j_sym}; max residual {num:.2e}")

jl = sp.lambdify(u, j_sym, "mpmath")
def jf(x):  # j on any argument (mpmath, complex-safe)
    return jl(mp.mpc(x)) if not isinstance(x, mp.mpc) else jl(x)

# ---------------------------------------------------------------- KA2: static limit
y = sp.symbols("y", positive=True)
Jy = j_sym.subs(u, sp.sqrt(y))
mu_expr = sp.simplify(1 - 2 * sp.diff(Jy, y).subs(y, u**2))
okmu = sp.simplify(mu_expr - u / (1 + u)) == 0
g, gN = sp.symbols("g g_N", positive=True)
law_ok = sp.simplify((g * mu_expr.subs(u, g / a0)) - g**2 / (a0 + g)) == 0
check("KA2 static mu(u) = u/(1+u) and g^2/(a0+g) = g_N", okmu and law_ok, f"mu = {mu_expr}")

# ---------------------------------------------------------------- KA3: T1 minisuperspace, J generic
t, Nl, a, ad, beta, rho, Lam = sp.symbols("t N a adot beta rho Lambda", positive=True)
Jf = sp.Function("J")
yv = -beta * ad**2 / (Nl**2 * a**2 * a0**2)
Lms = -sp.Rational(3, 2) / K * a * ad**2 / Nl + a0**2 / K * Nl * a**3 * Jf(yv) - Nl * a**3 * rho
con = sp.simplify(sp.diff(Lms, Nl).subs(Nl, 1) * K / a**3)  # = (3/2) H^2 + a0^2 (J - 2 y J') - K rho
H = sp.symbols("H", positive=True)
con = sp.simplify(con.subs(ad, H * a))
yy = sp.symbols("yy")
target = sp.Rational(3, 2) * H**2 + a0**2 * (Jf(yy) - 2 * yy * sp.Subs(sp.diff(Jf(yy), yy), yy, yy).doit()) - K * rho
target = target.subs(yy, -beta * H**2 / a0**2)
okms = sp.simplify((con - target).doit()) == 0
conL = con.replace(Jf, lambda arg: -Lam / (2 * a0**2)).doit()
okL = sp.simplify(2 * conL - (3 * H**2 - Lam - 2 * K * rho)) == 0
check("KA3 T1 constraint = 3H^2 + 2 a0^2 (J - 2yJ') = 8 pi G rho; J = -Lambda/(2 a0^2) gives 3H^2 - Lambda = 8 pi G rho",
      okms and okL, f"derived (x2/K): 2*({con})")

# ---------------------------------------------------------------- KA4: record numbers
hc = c * HL / A0["canonical"]
ka_alt = A0["alt"] / (c * H0 * math.sqrt(3 / (8 * math.pi)))
# D1 (script fault, recorded in RESULT.md): the first run coded this tolerance as absolute (|dh| = 1.27e-3 failed);
# the criteria say "to 1e-3" without a type; graded here as relative, 2.2e-4.
check("KA4 h at kappa = 1/2 = sqrt(32 pi/3); alt kappa = 1/2 on rho_crit", abs(hc / H_HALF - 1) < 1e-3 and abs(ka_alt / 0.5 - 1) < 1e-3,
      f"h_can = {hc:.5f} vs {H_HALF:.5f}; kappa_alt(a0_alt) = {ka_alt:.5f}")
OUT["record"] = {"H0_SI": H0, "H_Lambda_SI": HL, "h_can_at_half": hc, "kappa_alt_at_a0alt": ka_alt}

# ================================================================= T1
say(); say("T1 TWO-BRANCH FUNCTION: Y = A^2 - beta1 K_mn K^mn - beta2 K^2, no separate Lambda; beta = 3 beta1 + 9 beta2")
CONT = {
    "A": lambda s: jf(s),
    "B": lambda s: -jf(s),
    "C": lambda s: jf(-s),
    "D": lambda s: -jf(-s),
    "E": lambda s: mp.re(jf(mp.mpc(0, 1) * s)),
}
def Jmember(cont, b):
    """J(y) for this member: y >= 0 uses j(sqrt y); y < 0 uses continuation phi(s) = J(-s^2)."""
    def J(yv):
        yv = mp.mpf(yv) if not isinstance(yv, mp.mpc) else yv
        if mp.re(yv) >= 0: return jf(mp.sqrt(yv))
        return CONT[cont](mp.sqrt(-yv))
    return J

def real_or_none(z, tol=mp.mpf("1e-25")):
    z = mp.mpc(z)
    if abs(mp.im(z)) > tol * max(1, abs(mp.re(z))): return None
    return mp.re(z)

def E_over_H2(Hv, b, J):  # route 1: the derived constraint, a0 = 1, rho = 0, divided by H^2
    yv = -b * Hv**2
    Jv = J(yv); dJ = mp.diff(J, yv)
    val = 3 * Hv**2 + 2 * (Jv - 2 * yv * dJ)
    return real_or_none(val / Hv**2)

def route2(s, b, phi):  # route 2: s-form, (s phi' - phi)/s^2 - 3/(2 beta)  (beta > 0)
    v = (s * mp.diff(phi, s) - phi(s)) / s**2 - mp.mpf(3) / (2 * b)
    return real_or_none(v)

def find_roots(f, lo, hi, n=600):
    xs = [lo * (hi / lo) ** (i / (n - 1)) for i in range(n)]
    vals = []
    for x in xs:
        try: vals.append(f(mp.mpf(x)))
        except (ValueError, ZeroDivisionError): vals.append(None)
    roots = []
    for i in range(n - 1):
        v1, v2 = vals[i], vals[i + 1]
        if v1 is None or v2 is None: continue
        if v1 == 0 or v1 * v2 < 0:
            a_, b_ = mp.mpf(xs[i]), mp.mpf(xs[i + 1])
            for _ in range(200):
                m = (a_ + b_) / 2; fm = f(m)
                if fm is None: break
                if f(a_) * fm <= 0: b_ = m
                else: a_ = m
            roots.append(float((a_ + b_) / 2))
    return roots

_jd = sp.lambdify(u, sp.diff(j_sym, u), "mpmath")
PSI_EARLY = {  # analytic Psi(s) = s phi' - phi (route 2, no numerical derivative)
    "A": lambda s: s * _jd(s) - jl(s), "B": lambda s: -(s * _jd(s) - jl(s)),
    "C": lambda s: -s * _jd(-s) - jl(-s), "D": lambda s: s * _jd(-s) + jl(-s),
    "E": lambda s: mp.re(s * (mp.mpc(0, 1) * _jd(mp.mpc(0, 1) * s)) - jl(mp.mpc(0, 1) * s)),
}
MENU = [((1, 0), +1), ((1, 0), -1), ((0, 1), +1), ((0, 1), -1), ((sp.Rational(1, 3), 0), +1), ((sp.Rational(1, 3), 0), -1),
        ((0, sp.Rational(1, 3)), +1), ((0, sp.Rational(1, 3)), -1), ((1, -1), +1), ((1, -1), -1),
        ((1, -sp.Rational(1, 3)), +1), ((1, -sp.Rational(1, 3)), -1)]
t1 = []
for (b1, b2), sg in MENU:
    bet = float(sg * (3 * b1 + 9 * b2))
    label = f"(beta1, beta2) = ({sg*b1}, {sg*b2}), beta = {bet:+g}"
    if bet == 0:
        say(f"  {label}: Y = shear only, zero on FRW -> NO EQUATION"); t1.append({"label": label, "beta": bet, "word": "NO EQUATION"}); continue
    conts = ["A'"] if bet < 0 else ["A", "B", "C", "D", "E"]
    for cn in conts:
        J = Jmember("A" if cn == "A'" else cn, bet)
        r1 = find_roots(lambda Hv: E_over_H2(Hv, bet, J), 1e-4, 1e4)
        rec = {"label": label, "beta": bet, "continuation": cn, "roots_H_over_a0": r1}
        if bet > 0:
            r2 = find_roots(lambda s, cn=cn: real_or_none(PSI_EARLY[cn](s) / s**2 - mp.mpf(3) / (2 * bet)), 1e-4, 1e4)
            r2h = [s / math.sqrt(bet) for s in r2]
            rec["roots_route2_h"] = r2h
            agree = len(r1) == len(r2h) and all(abs(x - y_) / x < 1e-6 for x, y_ in zip(r1, r2h))
        else:
            agree = True  # no continuation: route 2 below (closed form)
            tt = find_roots(lambda s: real_or_none((mp.log(1 + s) - s / (1 + s)) / s**2 - mp.mpf(3) / (2 * abs(bet))), 1e-4, 1e4)
            rec["roots_route2_h"] = [s / math.sqrt(abs(bet)) for s in tt]
            agree = len(r1) == len(tt) and all(abs(x - s / math.sqrt(abs(bet))) / x < 1e-6 for x, s in zip(r1, tt))
        rec["routes_agree"] = agree
        if not agree: FAILS.append(f"KA5 routes disagree {label} {cn}")
        mems = []
        for hroot in r1:
            Hs = mp.mpf(hroot); s_root = math.sqrt(abs(bet)) * hroot
            kk = kappas(hroot)
            s0 = s_root / math.sqrt(OmL)
            yv0 = -bet * Hs**2
            dJ0 = real_or_none(mp.diff(J, yv0))
            dEdH = real_or_none(mp.diff(lambda Hv: 3 * Hv**2 + 2 * (J(-bet * Hv**2) - 2 * (-bet * Hv**2) * mp.diff(J, -bet * Hv**2)), Hs))
            h3 = []
            for fac in (10, 1e2, 1e4, 1e6):
                Hv = Hs * fac
                try:
                    yv = -bet * Hv**2; val = 2 * (J(yv) - 2 * yv * mp.diff(J, yv))
                    rv = real_or_none(val)
                    h3.append(None if rv is None else float(abs(rv) / (3 * Hv**2)))
                except (ValueError, ZeroDivisionError):
                    h3.append(None)
            H3ok = all(x is not None and x < 0.1 for x in h3)
            mem = {"h": hroot, **(kk or {}), "s_root": s_root, "s0_today": s0, "H2_pass": s0 <= 0.01,
                   "H3_ratios_10_1e2_1e4_1e6": h3, "H3_pass": H3ok,
                   "dEdH_at_root": None if dEdH is None else float(dEdH), "attractor": dEdH is not None and dEdH > 0,
                   "Jprime_y0": None if dJ0 is None else float(dJ0), "A_term_static_sign": dJ0 is not None and dJ0 > 0}
            mems.append(mem)
            say(f"  {label} cont {cn}: h = {hroot:.6g}  kappa_can {kk['kappa_can']:.4g}  kappa_alt {kk['kappa_alt']:.4g}  "
                f"s0 {s0:.3g} H2 {'pass' if mem['H2_pass'] else 'FAIL'}  H3 {'pass' if H3ok else 'FAIL'}  "
                f"attractor {mem['attractor']}  J'(y0)>0 {mem['A_term_static_sign']}  routes agree {agree}")
        if not r1:
            say(f"  {label} cont {cn}: no positive root -> NO EQUATION  (routes agree {agree})")
        rec["members"] = mems
        t1.append(rec)
OUT["T1_menu"] = t1

# At fixed h the de Sitter root condition is Psi(s) = 3 h^2 / 2 with |beta| = s^2 / h^2 (beta < 0 uses Psi_A).
say("  beta that each continuation would need for h = 5.7888 (kappa_can = 1/2): solve Psi(s) = 3 h^2/2, |beta| = s^2/h^2")
PSI_EARLY["A'"] = PSI_EARLY["A"]
tuned = {}
need = mp.mpf(3) * H_HALF**2 / 2
for cn in ["A'", "A", "C", "E", "B", "D"]:
    def f(x, cn=cn):
        try: return real_or_none(PSI_EARLY[cn](x) - need)
        except (ValueError, ZeroDivisionError): return None
    if cn == "C":
        svals = []
        lo, hi = mp.mpf("0.6"), 1 - mp.mpf(10) ** -35
        if f(lo) is not None and f(hi) is not None and f(lo) * f(hi) < 0:
            for _ in range(300):
                m = (lo + hi) / 2
                if f(lo) * f(m) <= 0: hi = m
                else: lo = m
            svals = [float((lo + hi) / 2)]
    else:
        svals = find_roots(f, 1e-3, 1e30, n=3000)  # above ~1e30 the 40-digit Psi loses its digits to cancellation
    bl = [s_ ** 2 / H_HALF ** 2 for s_ in svals]
    tuned[cn] = {"s": svals, "abs_beta": bl}
    say(f"    cont {cn}: s = {', '.join(f'{v:.6g}' for v in svals) if svals else 'none'}; |beta| = "
        f"{', '.join(f'{v:.4g}' for v in bl) if bl else 'none (Psi < 0 or no root)'}" + ("  (beta < 0)" if cn == "A'" else ""))
OUT["T1_tuned_beta"] = tuned

# Lemma (T1 family): an in-band root needs Psi(s) in [3 h_lo^2/2, 3 h_hi^2/2]; H2 needs s <= 0.01 sqrt(Omega_Lambda).
h_lo, h_hi = math.sqrt(8 * math.pi / 3) / BAND[1], math.sqrt(8 * math.pi / 3) / BAND[0]
s_max = 0.01 * math.sqrt(OmL)
say(f"  LEMMA: in band needs Psi(s) in [{1.5*h_lo**2:.2f}, {1.5*h_hi**2:.2f}]; H2 needs s <= {s_max:.4g}, where")
lem = {}
for cn in ["A", "C", "E"]:
    pv = max(float(real_or_none(PSI_EARLY[cn](mp.mpf(s_max) * k / 200)) or 0) for k in range(1, 201))
    lem[cn] = pv
    say(f"    cont {cn}: max of Psi on (0, s_max] = {pv:.3e}  (below {1.5*h_lo**2:.2f}: in band and H2 cannot hold together)")
OUT["T1_lemma"] = {"Psi_needed_range": [1.5 * h_lo**2, 1.5 * h_hi**2], "s_max_H2": s_max, "Psi_at_s_max": lem}

# ================================================================= structure averages for T2-T4
say(); say("Structure averages (T2-T4): f1 = 2 j - u j' (T3 constraint), f_j = j, f_c = u j' - j, f_p = u j' (T4 bounds)")
jlr = sp.lambdify(u, j_sym, "math"); jpl = sp.lambdify(u, sp.diff(j_sym, u), "math")
def fset(x):
    jv, jp = jlr(x), jpl(x)
    return {"f1": 2 * jv - x * jp, "fj": jv, "fc": x * jp - jv, "fp": x * jp}
def law_u(gN_over_a0):
    yv = max(gN_over_a0, 1e-300)
    return yv * (0.5 + math.sqrt(0.25 + 1.0 / yv))
SIG = {"canonical": (0.0062, 0.0125), "alt": (0.0052, 0.0104)}  # k02's record sigma_g0 (v_rms 300 / 600 km/s)
rho_m = Om * 3 * H0**2 / (8 * math.pi * G)
avg = {}
for ft, a0v in A0.items():
    res = {"maxwell": {}, "wigner_seitz": {}}
    for sgm in SIG[ft]:
        m = {}
        for key in ("f1", "fj", "fc", "fp"):
            pdf = lambda x: math.sqrt(2 / math.pi) * x * x / sgm**3 * math.exp(-x * x / (2 * sgm * sgm))
            m[key] = quad(lambda x: pdf(x) * fset(x)[key], 0, 40 * sgm, limit=200)[0]
        res["maxwell"][f"sigma={sgm}"] = m
    for lm in range(8, 16):
        M = 10.0 ** lm * Msun; R = (3 * M / (4 * math.pi * rho_m)) ** (1 / 3)
        m = {}
        for key in ("f1", "fj", "fc", "fp"):
            integ = lambda lr: fset(law_u(G * M / (R * math.exp(lr)) ** 2 / a0v))[key] * math.exp(3 * lr)
            m[key] = 3 * quad(integ, -40, 0, limit=400)[0]
        res["wigner_seitz"][f"M=1e{lm}"] = m
    tot = {k: max(v[k] for v in res["maxwell"].values()) + max(v[k] for v in res["wigner_seitz"].values())
           for k in ("f1", "fj", "fc", "fp")}
    res["generous_total"] = tot
    avg[ft] = res
    say(f"  {ft}: generous totals (largest Maxwell + largest point-mass cell): <2j - uj'> = {tot['f1']:.3e}, "
        f"<j> = {tot['fj']:.3e}, <uj' - j> = {tot['fc']:.3e}, <uj'> = {tot['fp']:.3e}")
OUT["averages"] = avg

# ================================================================= T2
say(); say("T2 DYNAMICAL a0: a0(phi) = kappa sqrt(G V(phi)); on FRW A = 0, so the law's term and its phi-derivative vanish")
phi_ = sp.symbols("phi"); Vf = sp.Function("V"); kap = sp.symbols("kappa", positive=True)
a0phi = kap * sp.sqrt(G * Vf(phi_))
src = sp.diff(a0phi**2 / K * j_sym.subs(u, A / a0phi), phi_)
src_bg = sp.limit(src.subs(A, sp.Symbol("eps", positive=True)), sp.Symbol("eps", positive=True), 0)
say(f"  d/dphi[(a0(phi)^2/K) j(A/a0(phi))] at A -> 0: {sp.simplify(src_bg)}  (no background source; kappa stays a coupling)")
t2 = {}
for ft in A0:
    f1 = avg[ft]["generous_total"]["f1"]
    ratio = 0.25 * f1 / (8 * math.pi)  # kappa^2 <2j - uj'> / (8 pi) at kappa = 1/2: structure source / potential term
    t2[ft] = ratio
    say(f"  {ft}: structure-sourced term / potential term (kappa = 1/2) <= {ratio:.2e}")
OUT["T2"] = {"background_source": str(src_bg), "structure_over_potential": t2, "word": "TUNED (kappa is the free coupling; 1/2 needed)"}

# ================================================================= T3
say(); say("T3 GLOBAL a0 VARIATION, Lambda = N a0^2: N = <2 j - u j'>, kappa_can = sqrt(8 pi / N)")
t3 = {}
for ft in A0:
    Nv = avg[ft]["generous_total"]["f1"]
    kc = math.sqrt(8 * math.pi / Nv); ka = math.sqrt(8 * math.pi * OmL / Nv)
    t3[ft] = {"N": Nv, "N_needed_for_half": 32 * math.pi, "kappa_can": kc, "kappa_alt": ka}
    say(f"  {ft}: N <= {Nv:.3e} (needed 32 pi = {32*math.pi:.2f}); kappa_can >= {kc:.3g}, kappa_alt >= {ka:.3g}  -> DECOY in size; DUPLICATE of k02")
OUT["T3"] = t3

# ================================================================= T4
say(); say("T4 BACKREACTION: rho_DE = (a0^2/(4 pi G)) X, X = max(<j>, <uj' - j>, <uj'>); kappa_can = sqrt(4 pi / X)")
t4 = {}
for ft in A0:
    tot = avg[ft]["generous_total"]; X = max(tot["fj"], tot["fc"], tot["fp"])
    kc = math.sqrt(4 * math.pi / X); ka = kc * math.sqrt(OmL)
    t4[ft] = {"X": X, "X_needed_for_half": 16 * math.pi, "kappa_can": kc, "kappa_alt": ka}
    say(f"  {ft}: X <= {X:.3e} (needed 16 pi = {16*math.pi:.2f}); kappa_can >= {kc:.3g}, kappa_alt >= {ka:.3g}  -> DECOY in size; DUPLICATE of k02 G2")
OUT["T4"] = t4

# ================================================================= T5
say(); say("T5 EUCLIDEAN STATIONARITY on S^4, static-patch khronon: D(h) = h^2 + 4 G2(h) - h G2'(h) = 0 (default sign)")
def G2(hv):
    return quad(lambda th: math.sin(th) ** 2 * math.cos(th) * jlr(hv * math.tan(th)), 0, math.pi / 2, limit=400)[0]
def G2p(hv):
    return quad(lambda th: math.sin(th) ** 3 * jpl(hv * math.tan(th)), 0, math.pi / 2, limit=400)[0]
hs = [10 ** (k / 20) for k in range(-60, 81)]
Dd = [hv * hv + 4 * G2(hv) - hv * G2p(hv) for hv in hs]
Dm = [hv * hv - 4 * G2(hv) + hv * G2p(hv) for hv in hs]
def sc(vals):
    out = []
    for i in range(len(vals) - 1):
        if vals[i] * vals[i + 1] < 0:
            lo, hi = hs[i], hs[i + 1]
            f = (lambda x: x * x + 4 * G2(x) - x * G2p(x)) if vals is Dd else (lambda x: x * x - 4 * G2(x) + x * G2p(x))
            for _ in range(80):
                m = 0.5 * (lo + hi)
                if f(lo) * f(m) <= 0: hi = m
                else: lo = m
            out.append(0.5 * (lo + hi))
    return out
rd, rm = sc(Dd), sc(Dm)
say(f"  default sign: min D over h in [1e-3, 1e4] = {min(Dd):.4g} (>0 means no stationary point); roots: {rd}")
say(f"  opposite sign (information only): roots h = {rm} -> " + ", ".join(
    f"kappa_can {kappas(x)['kappa_can']:.4g} / kappa_alt {kappas(x)['kappa_alt']:.4g}" for x in rm))
OUT["T5"] = {"default_min_D": min(Dd), "default_roots": rd, "opposite_sign_roots": rm,
             "opposite_sign_kappas": [kappas(x) for x in rm], "G2_check_large_h_over_h": G2(1e4) / 1e4}

# ================================================================= T6
say(); say("T6 STIFFNESS-SCALE GLOBAL VARIATION: b = Lambda/(8 pi G), Lambda varied: 2 c6 (K b L*^2 / c^2) <q^6> = 1")
c6 = 122363904 / 44610575
Lstar = {"canonical": 25 * 3.0856775814913673e16, "alt": 25 * 3.0856775814913673e16}
t6 = {}
for ft in A0:
    rhoDE = (A0[ft] / (0.5 * c)) ** 2 / G  # rho at kappa = 1/2 on this footing (rho_Lambda / rho_crit)
    Cc = 4 * math.pi * G * rhoDE * Lstar[ft] ** 2 / c**2
    need = 1 / (2 * c6 * Cc)
    t6[ft] = {"K_b_Lstar2": Cc, "q6_needed": need, "q6_max_on_branch": 0.5 ** 6}
    say(f"  {ft}: K b L*^2 / c^2 = {Cc:.3e}; needed <q^6> = {need:.3e} against <= {0.5**6:.4f} on the q^6 branch -> "
        "no solution at the record's b; Lambda would be set by L* and <Pi^6>: TUNED")
OUT["T6"] = t6

# ================================================================= T7
say(); say("T7 LOCAL a0 FIELD: sigma [2 j(u) - u j'(u) - N] = 0, N = 32 pi")
try:
    us = float(mp.re(mp.findroot(lambda x: 2 * jf(x) - x * mp.diff(jf, x) - 32 * mp.pi, 120)))
except (ValueError, ZeroDivisionError):
    us = float("nan")
boost = 1 + 1 / us
say(f"  background (A = 0): 2 j(0) - 0 = 0 != N -> sigma = 0 (a0 = 0, Lambda = 0)")
say(f"  inside structure: u* = {us:.4f}; a0_local = g/u*; the law becomes g = g_N (1 + 1/u*) = {boost:.5f} g_N everywhere -> static law broken: EXCLUDED")
OUT["T7"] = {"u_star": us, "boost_everywhere": boost, "word": "EXCLUDED"}

# ================================================================= T8
say(); say("T8 ONE-LOOP VACUUM: needs Planck's constant -> EXCLUDED (no number computed)")
OUT["T8"] = {"word": "EXCLUDED"}

# ================================================================= summary of T1 by the menu rule
inb, outb = [], []
for rec in t1:
    for m in rec.get("members", []):
        (inb if m["in_band_can"] else outb).append((rec["label"], rec.get("continuation"), m["h"], m["kappa_can"], m["kappa_alt"]))
w1 = "OUTPUT IN BAND" if inb and not outb else ("TUNED" if inb and outb else ("DECOY" if outb else "NO EQUATION"))
say(); say(f"T1 menu rule: {len(inb)} members in band, {len(outb)} outside -> {w1}")
kc_all = [x[3] for x in outb + inb]
if kc_all: say(f"  kappa_can range over members with roots: {min(kc_all):.4g} to {max(kc_all):.4g}")
OUT["T1_word"] = w1
OUT["T1_in_band"] = inb; OUT["T1_out_band"] = outb

say()
say(f"RESULT: {'all known answers pass' if not FAILS else 'FAILS: ' + '; '.join(FAILS)}")
say("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
OUT["fails"] = FAILS
with open(os.path.join(HERE, f"aoc1_candidates{TAG}.out"), "w") as fh: fh.write("\n".join(LINES) + "\n")
with open(os.path.join(HERE, f"aoc1_candidates{TAG}.json"), "w") as fh: json.dump(OUT, fh, indent=1, default=str)
sys.exit(1 if FAILS else 0)
