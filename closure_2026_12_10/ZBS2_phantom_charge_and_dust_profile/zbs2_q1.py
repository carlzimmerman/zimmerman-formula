"""ZBS2 Q1: is the law's phantom the khronon's conserved charge in MUT2's carrier? (criteria ZBS2_CRITERIA.md)
    nice -n 15 python3 -I -B zbs2_q1.py               -> zbs2_q1.out, zbs2_q1.json
    ZBS2_MUTATE=1 nice -n 15 python3 -I -B zbs2_q1.py  -> zbs2_q1_MUTATE.*  (law taken off the clock in C5)
Also runs K0 (ZBS1's numbers re-derived from the stored inputs by ZBS1's own code, outputs not written).
"""
import json, math, os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("ZBS2_MUTATE") == "1"
TAG = "zbs2_q1_MUTATE" if MUT else "zbs2_q1"
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s)

t, x = sp.symbols("t x", real=True)
K, muK, a0, beta = sp.symbols("K mu_K a0 beta", positive=True)
rho_b = sp.Function("rho_b")(t, x)
Sx = sp.Function("S")(t, x)          # the body-keyed screen, carried as a given field of position (MUT2)
Qf = sp.Function("Q"); Wf = sp.Function("W"); Vf = sp.Function("V")


def EL(L, f, vars_):
    """Euler-Lagrange operator dL/df - sum d_i dL/d(f_i) + sum d_ij dL/d(f_ij) (up to 2nd derivatives)."""
    out = sp.diff(L, f)
    for v in vars_:
        out -= sp.diff(sp.diff(L, sp.Derivative(f, v)), v)
    for i, v in enumerate(vars_):
        for w in vars_[i:]:
            d = sp.Derivative(f, v, w)
            if L.has(d):
                out += sp.diff(sp.diff(L, d), v, w)
    return sp.expand(out)


def noether_shift(L, f, vars_):
    """Charge density of f -> f + c: N = dL/df_t - sum_j d_j dL/d(f_tj) (spatial total derivatives only)."""
    tt = vars_[0]
    N = sp.diff(L, sp.Derivative(f, tt))
    for v in vars_[1:]:
        d = sp.Derivative(f, tt, v)
        if L.has(d):
            N -= sp.diff(sp.diff(L, d), v)
    return sp.expand(N)


def poisson_rest(L, Phi, vars_):
    """Write the Phi equation as Lap Phi = K (rho_b + X); return X."""
    E = EL(L, Phi, vars_)
    lap = sum(sp.diff(Phi, v, 2) for v in vars_[1:])
    # E = Lap Phi / K - rho_b + rest  ->  X = -rest
    rest = sp.expand(E - lap / K + rho_b)
    return sp.expand(-rest)


def grade(X, N, label):
    hits = [s for s in (1, -1) if sp.simplify(sp.expand(X - s * N)) == 0]
    say(f"  [{label}] X - sigma N == 0 for sigma in {hits}")
    return hits


res = {"lane": "ZBS2", "part": "Q1", "mutate": MUT}

# ---------------- C5 = MUT2's carrier (khronon-QUMOND + screen on W_Q + chameleon), 1+1 NR reduction ----------------
Phi = sp.Function("Phi")(t, x); xi = sp.Function("xi")(t, x); chi = sp.Function("chi")(t, x); cc = sp.Function("chi_c")(t, x)
psi = Phi - sp.diff(xi, t) - sp.diff(xi, x) ** 2 / 2          # the clock's lapse combination (tilt term from Q)
g2 = sp.diff(chi, x) ** 2
WQ = a0 ** 2 * Qf(g2 / a0 ** 2) - g2
law_arg = (sp.diff(Phi, x) - sp.diff(chi, x)) if MUT else (sp.diff(psi, x) - sp.diff(chi, x))
L5 = (sp.Rational(1, 2) / K) * (-sp.diff(Phi, x) ** 2 + law_arg ** 2 + Sx * WQ + muK ** 2 * psi ** 2) - rho_b * Phi \
     + sp.Rational(1, 2) * (sp.diff(cc, t) ** 2 - sp.diff(cc, x) ** 2) - Vf(cc) + beta * cc * rho_b
V = [t, x]
N5 = noether_shift(L5, xi, V)
X5 = poisson_rest(L5, Phi, V)
Echi = EL(L5, chi, V)
say("C5 (MUT2's carrier)" + (" MUTATE: law off the clock" if MUT else ""))
say("  N  = dL/dxi_t - d_x dL/dxi_tx =", N5)
say("  X  (Lap Phi = K(rho_b + X))   =", X5)
say("  chi equation                  =", Echi)
hits5 = grade(X5, N5, "C5")
# conservation: the xi equation is d_t N + d_x J = 0 with J = N xi_x (+ divergence terms)
Exi = EL(L5, xi, V)
Jx = sp.expand(sp.diff(L5, sp.Derivative(xi, x)) - sp.diff(sp.diff(L5, sp.Derivative(xi, x, x)), x))
cons = sp.simplify(sp.expand(-Exi - (sp.diff(N5, t) + sp.diff(Jx, x))))
say("  xi equation = -(d_t N + d_x J), residual:", cons)
# law part of N: N with mu_K = 0; with the chi equation it is the screened phantom div[S (nu - 1) grad chi]/K
Nlaw = sp.expand(N5.subs(muK, 0))
pX = sp.Symbol("pX")
dW = sp.diff(WQ.subs(sp.diff(chi, x), pX), pX).subs(pX, sp.diff(chi, x))   # = 2 chi_x (Q' - 1) = 2 (nu - 1) chi_x
phantom = sp.diff(Sx * dW, x) / (2 * K)                                       # screened phantom density div[S (nu-1) grad chi]/K
# identity: (law part of N) - phantom == chi equation's Euler-Lagrange expression, so they agree on-shell
law_res = str(sp.simplify(sp.expand(Nlaw - phantom - Echi)))
say("  (law part of N) - (screened phantom) - (chi equation) =", law_res, "  [0 => equal on the chi equation]")
res["C5"] = {"N": str(N5), "X": str(X5), "sigma_hits": hits5, "xi_eq_is_conservation": str(cons) == "0",
             "law_part_minus_phantom_on_shell": law_res, "Nlaw": str(Nlaw)}

# ---------------- 3D check of the one identity used (Lap Phi = K(rho_b + N)), C5, quadratic chameleon dropped -------
y, z = sp.symbols("y z", real=True)
P3 = sp.Function("Phi")(t, x, y, z); x3 = sp.Function("xi")(t, x, y, z); c3 = sp.Function("chi")(t, x, y, z)
r3 = sp.Function("rho_b")(t, x, y, z); S3 = sp.Function("S")(t, x, y, z)
sp_ = [x, y, z]
psi3 = P3 - sp.diff(x3, t) - sum(sp.diff(x3, v) ** 2 for v in sp_) / 2
gg = sum(sp.diff(c3, v) ** 2 for v in sp_)
la3 = [(sp.diff(P3, v) - sp.diff(c3, v)) if MUT else (sp.diff(psi3, v) - sp.diff(c3, v)) for v in sp_]
L3 = (sp.Rational(1, 2) / K) * (-sum(sp.diff(P3, v) ** 2 for v in sp_) + sum(a ** 2 for a in la3)
                               + S3 * (a0 ** 2 * Qf(gg / a0 ** 2) - gg) + muK ** 2 * psi3 ** 2) - r3 * P3
V3 = [t, x, y, z]
N3 = noether_shift(L3, x3, V3)
E3 = EL(L3, P3, V3)
X3 = sp.expand(-(E3 - sum(sp.diff(P3, v, 2) for v in sp_) / K + r3))
hits3 = [s for s in (1, -1) if sp.simplify(X3 - s * N3) == 0]
say("3D C5 check: X - sigma N == 0 for sigma in", hits3)
res["C5_3D_sigma_hits"] = hits3

# ---------------- KJ: FLH1's 1D reduction of form B's v3s carrier (P.a on the clock) ----------------
th = sp.Function("theta")(t, x); Pf = sp.Function("P")(t, x); Ph = sp.Function("Phi")(t, x)
mu = sp.symbols("mu", positive=True)
Y = sp.diff(th, t) + sp.diff(th, x) ** 2 / 2 + Ph
Lv = (mu ** 2 / (2 * K)) * Y ** 2 + Pf * sp.diff(Y, x) - Wf(Pf) - sp.diff(Ph, x) ** 2 / (2 * K) - rho_b * Ph
Nv = noether_shift(Lv, th, V)
Xv = poisson_rest(Lv, Ph, V)
say("KJ v3s (FLH1 L2): N =", Nv, "| X =", Xv)
hitsv = grade(Xv, Nv, "v3s")
kj = hitsv != [] and sp.simplify(sp.expand(Nv - (mu ** 2 / K * Y - sp.diff(Pf, x)))) == 0
say("KJ: phantom (-P_x) sits in the conserved charge N_tot = rho + (-P_x) up to orientation:", "PASS" if kj else "FAIL")
res["KJ"] = {"N": str(Nv), "X": str(Xv), "sigma_hits": hitsv, "pass": bool(kj)}

# ---------------- K0: ZBS1's numbers from the stored inputs, ZBS1's own code (no ZBS1 output written) ----------------
z1dir = os.path.join(ROOT, "closure_2026_12_10", "ZBS1_g0b_swing")
src = open(os.path.join(z1dir, "zbs1.py")).read()
src = src.replace('json.dump(out, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)', "pass")
src = src.replace('open(os.path.join(HERE, TAG + ".out"), "w").write("\\n".join(LOG) + "\\n")', "pass")
assert "json.dump(out" not in src and '.write("\\n".join(LOG)' not in src
os.environ.pop("ZBS1_MUTATE", None)
ns = {"__file__": os.path.join(z1dir, "zbs1.py"), "__name__": "zbs1_k0"}
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, "zbs1.py", "exec"), ns)
o = ns["out"]; ref = json.load(open(os.path.join(z1dir, "zbs1.json")))
k0 = True
for fp in ("canonical", "alt"):
    a = o["footings"][fp]; b = ref["footings"][fp]
    for key in ("rms_a", "rms_b"):
        d = abs(a["R1"]["S-seed"][key] - b["R1"]["S-seed"][key]); k0 &= d <= 1e-4
    k0 &= tuple(a["K0"]["range"]) == tuple(b["K0"]["range"])
    say(f"K0 [{fp}] R1(a) rms {a['R1']['S-seed']['rms_a']:.4f} (ZBS1 {b['R1']['S-seed']['rms_a']:.4f}), "
        f"R1(b) {a['R1']['S-seed']['rms_b']:.4f} ({b['R1']['S-seed']['rms_b']:.4f}), D_3 range {tuple(a['K0']['range'])}, "
        f"word {a['word']}")
say("K0:", "PASS" if k0 else "FAIL")
res["K0"] = {"pass": bool(k0), "footings": {fp: {"rms_a": o["footings"][fp]["R1"]["S-seed"]["rms_a"],
             "rms_b": o["footings"][fp]["R1"]["S-seed"]["rms_b"], "D3_range": o["footings"][fp]["K0"]["range"]}
             for fp in ("canonical", "alt")}}

# ---------------- words ----------------
controls_ok = kj and k0 and hits3 == hits5
res["controls_ok"] = bool(controls_ok)
res["words"] = {}
for fp, A0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    # a0 enters only W_Q: substitute the footing's value and re-grade the identity (footing-blind by construction)
    hit_fp = [s for s in (1, -1) if sp.simplify((X5 - s * N5).subs(a0, A0)) == 0]
    if not controls_ok: w1 = "Q1 NOT EVALUABLE"
    elif hit_fp and (MUT or law_res == "0"): w1 = "Q1 PHANTOM IS THE CHARGE"
    else: w1 = "Q1 PHANTOM IS NOT THE CHARGE"
    w2 = "Q2 NOT EVALUABLE (Q1 = IS THE CHARGE: C-flow does not exist; G0b-R falls back to the 1-7 % wall)" \
        if w1 == "Q1 PHANTOM IS THE CHARGE" else "Q2 to be run (FLD1/CSD1 profile)"
    res["words"][fp] = {"Q1": w1, "Q2": w2, "sigma_hits": hit_fp}
    say(f"[{fp}] {w1} | {w2}")
json.dump(res, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LOG) + "\n")
