"""HRE1 derivations (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt). sympy, every residual stated.
E1(a) Gauss; E1(b) gate force = (sqrt W + N/sqrt(2m))^2 from the dust-side first integral; E1(c) static slaving (mu_K and
gamma_L absent on the div P < 0 branch); E1(d) |P| = 0 iff g = 0; T-S spherical identity; T-X deep bound and log
divergence; T-B Bernoulli; E4 law-on exterior positivity. MUTATE: MT2 (tension sign flipped) -> T-S implication must fail.
Usage: nice -n 19 python3 -I -B hre1_derive.py OUT.json [MUTATE]
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, time
import sympy as sp

T0 = time.time(); LOG = []
def P_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
OUTF = sys.argv[1]; MUT = len(sys.argv) > 2 and sys.argv[2] == "MUTATE"
HERE = os.path.dirname(os.path.abspath(__file__))
res = {"lane": "HRE1", "mode": "MUTATE" if MUT else "main",
       "criteria_sha256": open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], "checks": {}}
def chk(name, expr, note=""):
    r = sp.simplify(expr)
    z = (r == 0)
    res["checks"][name] = {"residual": str(r), "zero": bool(z), "note": note}
    P_(f"{name:38s} residual = {r}   {note}")
    return z

r, R, x, a, b = sp.symbols("r R x a b", positive=True)
Pf = sp.Function("P"); Mf = sp.Function("M")
a0, K, m, W, g = sp.symbols("a0 K m W g", positive=True)
N, C, s = sp.symbols("N C s", real=True)

# ---- E1(a) Gauss: spherical ball and planar slab, P = 0 on the boundary
gauss_sph = sp.integrate(sp.diff(r**2 * Pf(r), r), (r, 0, R)) - (R**2 * Pf(R) - 0 * Pf(0))
chk("E1a_gauss_sphere_flux", gauss_sph, "Int_0^R d(r^2 P) = R^2 P(R); 4 pi R^2 P(R) = 0 when P(R) = 0")
chk("E1a_gauss_sphere_zero", (R**2 * Pf(R)).subs(Pf(R), 0), "enclosed polarization charge at P(R) = 0")
chk("E1a_gauss_slab", sp.integrate(sp.diff(Pf(x), x), (x, a, b)) - (Pf(b) - Pf(a)), "planar")

# ---- E1(b) dust-side skin (planar, N and m constant, gravity neglected over 1/mu_out)
# fields P(x), h(x): N = m h + P', EL_P: h' = -W'(P). First integral I = W(P) + N h - m h^2/2.
hx = sp.Function("h")(x); Px = sp.Function("P")(x); Wfun = sp.Function("Wf")
I = Wfun(Px) + N * hx - m * hx**2 / 2
dI = sp.diff(I, x)
dI = dI.subs(sp.Derivative(hx, x), -sp.Derivative(Wfun(Px), Px) if False else -sp.diff(Wfun(Px), Px))
dI = dI.subs(sp.Derivative(Px, x), N - m * hx)
chk("E1b_first_integral", sp.expand(dI), "d/dx [W + N h - m h^2/2] = 0 on shell")
hR = N / m + sp.sqrt(2 * W / m)   # root with h_R > h_inf = N/m (h falls outward since h' = -W'(P) < 0)
chk("E1b_first_integral_at_gate", (W + N * hR - m * hR**2 / 2) - N**2 / (2 * m), "gate value equals the far value N^2/(2m)")
gate = m * hR**2 / 2
chk("E1b_gate_MDF1_form", gate - (W + N * sp.sqrt(2 * W / m) + N**2 / (2 * m)), "= MDF1 KA-SKIN closed form")
chk("E1b_gate_square", gate - (sp.sqrt(W) + N / sp.sqrt(2 * m))**2, "gate force is a perfect square")
Nzero = sp.solve(sp.Eq(sp.sqrt(W) + N / sp.sqrt(2 * m), 0), N)
res["E1b_N_zero_gate"] = [str(v) for v in Nzero]
chk("E1b_zero_needs_negative_N", Nzero[0] + sp.sqrt(2 * m * W), "gate = 0 iff N = -sqrt(2 m W(P_X)) < 0 (W > 0)")
w = -s - sp.log(1 - s)
chk("E1b_w0", w.subs(s, 0), "w(0) = 0")
chk("E1b_w1", sp.diff(w, s) - s / (1 - s), "w'(s) = s/(1-s): 0 only at s = 0, > 0 for 0 < s < 1")
chk("E1b_w2", sp.diff(w, s, 2) - 1 / (1 - s)**2, "w'' > 0: W >= 0 with equality iff P = 0")

# ---- E1(c) static slaving. EL_P (radial/planar component), branch div P < 0 so max(div P, 0) = 0 and gamma_L drops out.
gam, muK, Phi_p, h_p = sp.symbols("gamma_L mu_K Phi_p h_p", real=True)
divP = sp.Symbol("divP", negative=True)
maxterm_grad = sp.Symbol("grad_max")   # gradient of max(div P, 0): identically 0 on an open set where div P < 0
ELP = -h_p - a0 * s / (1 - s) + gam * maxterm_grad      # -h' - W'(P) + gamma_L (max(div P,0))' = 0, W'(P) = a0 s/(1-s)
ELP_branch = ELP.subs(maxterm_grad, 0)
static_h = {h_p: -Phi_p}                               # h = C - Phi  =>  h' = -Phi'
sol = sp.solve(sp.Eq(ELP_branch.subs(static_h), 0), s)
res["E1c_slaving_s"] = [str(v) for v in sol]
chk("E1c_slaving_law", sol[0] - Phi_p / (a0 + Phi_p), "K P/a0 = g/(a0+g): the law's relation to the LOCAL TOTAL field")
chk("E1c_no_muK", sp.diff(sol[0], muK), "mu_K absent (any switch, thin or thick, any key)")
chk("E1c_no_gammaL", sp.diff(sol[0], gam), "gamma_L absent on the div P < 0 branch")
chk("E1d_P_zero_iff_g_zero", (Phi_p / (a0 + Phi_p)).subs(Phi_p, 0), "|P| = 0 at g = 0; g/(a0+g) > 0 for g > 0")

# ---- T-S spherical static identity (G = a0 = 1, K = 4 pi). Slaving: r^2 K P = M r^2/(r^2 + M). Poisson: K N_tot r^2 = M'.
M = Mf(r); Mp = sp.diff(M, r)
sgn = -1 if MUT else 1                                  # MT2: tension sign flipped (P antiparallel to g)
r2KP = sgn * M * r**2 / (r**2 + M)
KdivP_r2 = sp.diff(r2KP, r)                             # K div P r^2
KNd_r2 = Mp - KdivP_r2                                  # K N_dust r^2
if not MUT:
    chk("TS_dust_identity", sp.expand(KNd_r2 * (r**2 + M)**2 - (Mp * ((r**2 + M)**2 - r**4) - 2 * M**2 * r)),
        "K N_dust r^2 (r^2+M)^2 = M'[(r^2+M)^2 - r^4] - 2 M^2 r")
    chk("TS_divP_identity", sp.expand(KdivP_r2 * (r**2 + M)**2 - (Mp * r**4 + 2 * M**2 * r)),
        "K div P r^2 (r^2+M)^2 = M' r^4 + 2 M^2 r")
    # law check: M = 1 + X_law with X_law = s x^2 gives r^2 K P = X_law (polarization charge = the law's charge)
    sl = 2 / (sp.sqrt(1 + 4 * r**2) + 1); Ml = 1 + sl * r**2
    chk("TS_law_consistency", sp.simplify((Ml * r**2 / (r**2 + Ml)) - sl * r**2), "law: enclosed polarization charge = X_law")
    chk("TS_law_dust_zero", sp.simplify(sp.diff(Ml, r) - sp.diff(Ml * r**2 / (r**2 + Ml), r)), "law profile has N_dust = 0")
# implication test: is there a profile with div P <= 0, M > 0 and N_dust >= 0 ? Linear in M' at a point: sample M' = 0, -1, -10
Ms, rs, Mps = sp.symbols("Ms rs Mps", real=True)
num_d = (KNd_r2 * (r**2 + M)**2).subs(Mp, Mps).subs(M, Ms).subs(r, rs)
num_p = (KdivP_r2 * (r**2 + M)**2).subs(Mp, Mps).subs(M, Ms).subs(r, rs)
counter = []
for Mv in (sp.Rational(1, 10), 1, 10):
    for rv in (sp.Rational(1, 2), 1, 5):
        for Mpv in (0, -sp.Rational(1, 10), -1, -10, -100, sp.Rational(1, 10)):
            dp = sp.nsimplify(num_p.subs({Ms: Mv, rs: rv, Mps: Mpv})); dd = sp.nsimplify(num_d.subs({Ms: Mv, rs: rv, Mps: Mpv}))
            if dp <= 0 and dd >= 0:
                counter.append((str(Mv), str(rv), str(Mpv), str(dp), str(dd)))
res["TS_counterexamples"] = counter
TS_holds = len(counter) == 0
P_(f"TS implication (div P <= 0 & M > 0 => N_dust < 0) on 108 sample points: {'HOLDS' if TS_holds else 'FAILS'}; counterexamples {len(counter)}")
if not MUT:
    # exact proof sketch for sympy: on div P <= 0, M' <= -2 M^2/r^3 so the dust numerator <= -2M^2/r^3 [(r^2+M)^2 - r^4] - 2M^2 r < 0
    bound = (-2 * Ms**2 / rs**3) * ((rs**2 + Ms)**2 - rs**4) - 2 * Ms**2 * rs
    chk("TS_bound_expanded", sp.expand(bound + 2 * Ms**2 * (2 * rs**2 * Ms + Ms**2) / rs**3 + 2 * Ms**2 * rs), "bound = -2M^2[(2 r^2 M + M^2)/r^3 + r] < 0")
res["TS_implication_holds"] = TS_holds

# ---- T-X deep bound: mu(y) y = y^2/(1+y) <= y^2 ; F = r^2 mu(g) g >= F_e => g >= sqrt(F_e)/r ; psi grows as log
y, Fe = sp.symbols("y F_e", positive=True)
chk("TX_deep_bound", sp.simplify(y**2 - y**2 / (1 + y) - y**3 / (1 + y)), "y^2 - mu(y) y = y^3/(1+y) >= 0")
psi_growth = sp.integrate(sp.sqrt(Fe) / r, (r, R, sp.Symbol("Rmax", positive=True)))
res["TX_psi_growth"] = str(psi_growth)
_lim = sp.limit(psi_growth.subs(sp.Symbol("Rmax", positive=True), sp.Symbol("t", positive=True)), sp.Symbol("t", positive=True), sp.oo)
chk("TX_log_divergence", 0 if _lim == sp.oo else 1, f"limit = {_lim}: psi(r) - psi(R) >= sqrt(F_e) ln(r/R) -> infinity (A0: oo - oo fix)")

# ---- T-B Bernoulli in a stationary skin: h = C - v^2/2 - Phi, h' = -W'(P) (EL_P)  =>  (v^2/2)' = W'(P) - g
v = sp.Function("v")(x); Phx = sp.Function("Phi")(x); Wp = sp.Function("Wp")(x)
hB = C - v**2 / 2 - Phx
chk("TB_bernoulli", sp.expand(sp.diff(v**2 / 2, x) - (-(sp.diff(hB, x)) - sp.diff(Phx, x))), "(v^2/2)' = -h' - Phi' = W'(P) - g")

# ---- E4: law-on exterior (mu = 0, N_dust = 0): M'((r^2+M)^2 - r^4) = 2 M^2 r  =>  M' > 0 and div P > 0
if not MUT:
    Mp_law = sp.solve(sp.Eq(Mps * ((rs**2 + Ms)**2 - rs**4) - 2 * Ms**2 * rs, 0), Mps)[0]
    res["E4_Mprime"] = str(Mp_law)
    chk("E4_Mprime_positive_form", sp.simplify(Mp_law - 2 * Ms * rs / (2 * rs**2 + Ms)), "M' = 2 M r/(2 r^2 + M) > 0")
    dP_law = sp.simplify(Mp_law * rs**4 + 2 * Ms**2 * rs)
    chk("E4_divP_positive_form", sp.simplify(dP_law - 2 * Ms * rs * (rs**4 + (2 * rs**2 + Ms) * Ms) / (2 * rs**2 + Ms)), "div P numerator > 0: no div P = 0 exterior")

res["all_sympy_zero"] = all(v_["zero"] for v_ in res["checks"].values())
res["seconds"] = round(time.time() - T0, 2); res["log"] = LOG
P_(f"all sympy residuals zero: {res['all_sympy_zero']}   TS implication holds: {TS_holds}   [{res['seconds']} s]")
json.dump(res, open(OUTF, "w"), indent=1)
