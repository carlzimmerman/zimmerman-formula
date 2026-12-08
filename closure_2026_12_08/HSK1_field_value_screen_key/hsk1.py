#!/usr/bin/env python3
"""HSK1: a screen keyed on the VALUE of an auxiliary Yukawa field sigma (C5's khronon-QUMOND with the key replaced).
Criteria HSK1_CRITERIA.md (origin ac5584fb30, committed alone first).

    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B hsk1.py sym     -> hsk1_sym.json   (KW, K2, MUTATE, a1, a2, chi's equation)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B hsk1.py bvp     -> hsk1_bvp.json   (alpha_max, R1 solutions, KS, a3, b, e, h)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B hsk1.py sun     -> hsk1_sun.json   (c, d; K0 / K1 Cassini, KL)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B hsk1.py bins    -> hsk1_bins.json  (f; K0 bins)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B hsk1.py g2      -> hsk1_g2.json    (g; K0 pooled)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B hsk1.py grade   -> hsk1_grade.json / .out (words)

One process at a time, checkpointed (SIGTERM -> checkpoint, exit 143). TSS1's code paths (CW1's solver, ARA6's harness,
TWR1's pipeline) are exec'd from their pinned source. kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no
gate word; adopts nothing.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, re, time, hashlib, resource, signal, contextlib, io, inspect
sys.dont_write_bytecode = True
import numpy as np
from scipy.stats import chi2 as CHI2DIST
from scipy.optimize import brentq
from scipy.special import erf
from scipy.interpolate import CubicSpline, RegularGridInterpolator

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import hsk1_core as HC
MODE = sys.argv[1] if len(sys.argv) > 1 else ""
if MODE not in ("sym", "bvp", "sun", "bins", "g2", "grade"): sys.exit(__doc__)
OUT, FAILS = [], []; RES = dict(lane="HSK1", mode=MODE, checks={})
def P(s=""): print(s, flush=True); OUT.append(str(s))
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}"); RES["checks"][name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)
STOP = {"flag": False}; signal.signal(signal.SIGTERM, lambda *_: STOP.__setitem__("flag", True))
P(f"HSK1 {MODE}; kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no gate word; adopts nothing")
def dump(path, obj): tmp = path + ".tmp"; json.dump(obj, open(tmp, "w"), indent=1, default=float); os.replace(tmp, path)
def finish(code):
    rss = peak_gb(); RES.update(peak_rss_gb=rss, wall_s=time.time() - T0, failed=FAILS)
    P(f"\nfailed checks: {len(FAILS)} {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {rss:.3f} GB")
    dump(os.path.join(HERE, f"hsk1_{MODE}.json"), RES); open(os.path.join(HERE, f"hsk1_{MODE}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
try: NICE = os.nice(0)
except Exception: NICE = None
def kr(line=3.0):
    check("KR", peak_gb() < line and (NICE is None or NICE >= 15) and os.environ["OMP_NUM_THREADS"] == "1",
          f"one thread, niceness {NICE} (>= 15), peak RSS {peak_gb():.3f} GB (line {line} GB)")

# ------------------------------------------------------------------ the frozen grid (criteria section 2)
FOOT = ("canonical", "alt")
A0 = HC.A0; G, MS, AU, PC = HC.G, HC.MS, HC.AU, HC.PC
MINV_KAU = [3.0, 10.0, 20.0, 50.0]
N_GRADED = [1.0, 2.0, 3.0, 4.0, 6.0]
RK = list(range(4, 19)); R_AU = [10 ** (k / 4) for k in RK]          # 10 AU ... 31.6 kAU
M_GRID = [0.25, 0.4, 0.63, 1.0, 1.6, 2.5, 4.0]
ALPHA_GRID = [10 ** (j / 8) for j in range(-64, 1)]
RHO_ENV, RHO_ENV_BESIDE = 0.084, 0.1
PLAN = {"Earth": (1.0, 8.6e-15), "Mars": (1.524, 1.40e-15), "Saturn": (9.58, 6.9e-15)}
PPN_LINE = 2.5e-5; LLR_LINE = 1.8e-13; LLR_DELTA = 4.45e-10; ME = 5.9722e24; RMOON = 3.844e8
PAL4 = dict(M=3.0e4, rh_pc=23.0)
TEN_GYR = 10e9 * 3.15576e7
def mkey(f, mi, n, Rau): return f"{f}|{mi:g}|{n:g}|{Rau:.6g}"
def grid_for(mi): return HC.Grid(1.0 / (mi * 1e3 * AU))

def alpha_lines(alpha, m):
    """Row (b)'s analytic lines: planets' non-absorbable Yukawa part, PPN gamma, LLR."""
    out = {}
    for nm, (rau, line) in PLAN.items():
        x = m * rau * AU
        frac = (x * x / 2 - x ** 3 / 3 + x ** 4 / 8) if x < 1e-3 else (-math.expm1(-x) - x * math.exp(-x))
        out[nm] = alpha * G * MS / (rau * AU) ** 2 * frac / line
    out["PPN"] = 2 * alpha * math.exp(-m * AU) / (1 + alpha) / PPN_LINE
    out["LLR"] = alpha * LLR_DELTA / LLR_LINE
    out["EM_yukawa_mps2"] = alpha * G * ME * m * m / 2
    return out

def alpha_max(mi):
    m = 1.0 / (mi * 1e3 * AU); ok = [a for a in ALPHA_GRID if all(v <= 1.0 for k, v in alpha_lines(a, m).items() if k != "EM_yukawa_mps2")]
    return max(ok)

# ================================================================================================ SYM
if MODE == "sym":
    import sympy as sp
    from scipy.integrate import quad
    P("\n== KW: W_Q closed form against quadrature; W_Q' = 2 g (nu - 1)")
    ekw = 0.0; ekp = 0.0
    for f, a0 in A0.items():
        for y in np.logspace(-3, 6, 28):
            q = quad(lambda t: -t + math.sqrt(t * t + 4 * t), 0, y, limit=4000, epsabs=0, epsrel=1e-13, points=[min(1.0, y / 2)])[0]
            ekw = max(ekw, abs(float(HC.WQ(y * a0, a0)) / (q * a0 * a0) - 1))
            hh = 1e-6 * y * a0; num = (float(HC.WQ(y * a0 + hh, a0)) - float(HC.WQ(y * a0 - hh, a0))) / (2 * hh)
            ekp = max(ekp, abs(num / float(HC.WQp(y * a0, a0)) - 1))
    check("KW", ekw <= 1e-10 and ekp <= 1e-6, f"closed form vs quadrature max rel {ekw:.1e} (line 1e-10); W_Q' vs 2 g (nu-1) by central difference {ekp:.1e} (line 1e-6)")

    P("\n== The NR Euler-Lagrange equations of HSK-A (sympy, 3D)")
    x, y, z = sp.symbols("x y z", real=True); Gs, gs, m_, ss, rho = sp.symbols("G g_s m sigma_s rho", positive=True)
    Phi, chi, sig = (sp.Function(nm_)(x, y, z) for nm_ in ("Phi", "chi", "sigma"))
    Sf, Wf = sp.Function("S"), sp.Function("W")
    grad = lambda F_: [sp.diff(F_, v) for v in (x, y, z)]
    gchi = sp.sqrt(sum(c ** 2 for c in grad(chi)))
    Lag = (-(2 * sum(a * b for a, b in zip(grad(Phi), grad(chi))) - sum(c ** 2 for c in grad(chi)) - Sf(sig / ss) * Wf(gchi)
             + sum(c ** 2 for c in grad(sig)) + m_ ** 2 * sig ** 2) / (8 * sp.pi * Gs) - rho * Phi + gs * rho * sig)
    from sympy.calculus.euler import euler_equations
    eqs = euler_equations(Lag, [Phi, chi, sig], [x, y, z])
    e_chi = sp.expand(eqs[1].lhs); e_sig = sp.expand(eqs[2].lhs)
    isSp = lambda a: isinstance(a, sp.Subs) and a.expr.has(Sf)             # S'(sigma/sigma*) as sympy writes it
    Sprime_in_sig = [a for a in sp.preorder_traversal(e_sig) if isSp(a)]
    # chi's equation may contain S' only through grad S = S' grad sigma / sigma* (first derivatives of sigma, times first
    # derivatives of chi): never S' times d^2 chi (TWA1's double divergence of a chi-built key)
    chi_dd_times_Sp = False; chi_has_Sp = False
    for term in sp.Add.make_args(e_chi):
        if any(isSp(a) for a in sp.preorder_traversal(term)):
            chi_has_Sp = True
            if any(isinstance(a, sp.Derivative) and a.expr == chi and sum(c for _, c in a.variable_count) >= 2 for a in sp.preorder_traversal(term)):
                chi_dd_times_Sp = True
    P(f"   chi's equation has S' terms (via grad S): {chi_has_Sp}")
    P(f"   chi's equation: terms with S' (through grad S = S' grad sigma / sigma*) carry d^2 chi: {chi_dd_times_Sp}")
    P(f"   sigma's equation contains S' W (the back-reaction): {len(Sprime_in_sig) > 0}")
    RES["eom"] = dict(chi_dd_times_Sp=chi_dd_times_Sp, sigma_has_Sp=len(Sprime_in_sig) > 0)

    P("\n== a1: principal symbols (high k) of the static Hessian in (chi, sigma)")
    # value key: S depends on sigma (no derivative). Top order: chi block S A k^2 (A >= 0), sigma block k^2; cross terms are O(k^1)
    k, c2, Sv, Av, Spv, Sppv, Wv, Wpv, sstar, mm = sp.symbols("k c2 S A Sp Spp W Wp sstar m", real=True)
    H = sp.Matrix([[Sv * Av * k ** 2, Spv * Wpv * k * sp.sqrt(c2) / sstar],
                   [Spv * Wpv * k * sp.sqrt(c2) / sstar, -(Sppv * Wv / (2 * sstar ** 2)) + k ** 2 + mm ** 2]])
    top = sp.Matrix([[sp.limit(H[0, 0] / k ** 2, k, sp.oo), sp.limit(H[0, 1] / k ** 2, k, sp.oo)], [sp.limit(H[1, 0] / k ** 2, k, sp.oo), sp.limit(H[1, 1] / k ** 2, k, sp.oo)]])
    P(f"   value key: k^2-normalised top-order symbol {top.tolist()} (S, A >= 0): non-negative in every direction")
    # numeric check of A = W''cos^2 + (W'/g) sin^2 >= 0 for the law
    # radial: W''/2 = d(y nu)/dy - 1 = 1 / (2 y^2 q (q + 1/2)^2), q = sqrt(1/4 + 1/y) (exact, > 0); transverse: W'/(2g) = nu - 1 > 0
    amin = min(min(float(HC.nu(yv) - 1), float(HC.w0(yv))) for yv in np.logspace(-4, 8, 200))
    wchk = max(abs(float(HC.w0(yv)) / (((yv * 1.000001) * HC.nu(yv * 1.000001) - (yv * 0.999999) * HC.nu(yv * 0.999999)) / (2e-6 * yv) - 1) - 1) for yv in np.logspace(-3, 3, 50))
    P(f"   exact w0 against a central difference (y 1e-3 to 1e3): max rel {wchk:.1e}")
    check("a1_value_key", amin > 0 and top[0, 1] == 0 and top[1, 1] == 1, f"value key: top symbol diag(S A, 1), cross term O(k); min over y of the law's A components {amin:.3e} > 0")
    # K2: TWA1's frozen step and the tide key's k^4 symbol on GMA1's cone
    uu = sp.symbols("u", real=True)
    fexp = lambda t: sp.exp(-1 / t)
    s_open = fexp(1 - uu) / (fexp(1 - uu) + fexp(uu))
    s1 = sp.diff(s_open, uu); s2 = sp.diff(s_open, uu, 2)
    s2q = float(s2.subs(uu, sp.Rational(1, 4)))
    eps = 0.1; worst_cone = -1e99; ugrid = np.linspace(0.01, 0.99, 99)
    sym_tide = lambda sv1, sv2, Kxi, uv: sv2 * Kxi ** 2 / eps ** 2 + sv1 * (4 / 9 - Kxi ** 2) / (eps * (1 + eps * uv))
    for uv in ugrid:                                      # 40-digit evaluation (double precision underflows near the ends)
        q_ = sp.Rational(int(round(uv * 100)), 100)
        worst_cone = max(worst_cone, float(sym_tide(s1.subs(uu, q_).evalf(40), s2.subs(uu, q_).evalf(40), 0, q_)))
    check("K2", abs(s2q + 9.217) <= 1e-3 and worst_cone < 0, f"TWA1's step: s''(1/4) = {s2q:.4f} (TWA1 -9.217, line 1e-3); C5 tide key k^4 symbol on the cone sin^2 theta = 2/3, max over u in (0,1): {worst_cone:.4e} (< 0 at every u)")
    # MUTATE: the key made sigma's own tide (D D sigma)^TF on a Yukawa background; k^4 symbol = W [S_K'' dK^2 + S_K' d2K] + sigma's own k^2
    P("\n== MUTATE: the key made a second-derivative one, sigma's own tide K_sigma = sqrt(2/3 X^TF.X^TF), X = D D sigma")
    mi_t, Rt, rt = 10.0, 5623.0, 3000.0; m = 1 / (mi_t * 1e3 * AU); r = rt * AU
    um = lambda rr: (Rt * AU / rr) * math.exp(-m * (rr - Rt * AU))
    hh = 1e-4 * r; u1 = (um(r + hh) - um(r - hh)) / (2 * hh); u2 = (um(r + hh) - 2 * um(r) + um(r - hh)) / hh ** 2
    X = np.diag([u2, u1 / r, u1 / r]); XT = X - np.trace(X) / 3 * np.eye(3); Kk = math.sqrt(2 / 3 * np.sum(XT * XT))
    worst = -1e99; worst_val = -1e99; found = False
    for nn in N_GRADED:
        for th in np.linspace(0, math.pi / 2, 181):
            xi = np.array([math.cos(th), math.sin(th), 0.0]); Y = np.outer(xi, xi); YT = Y - np.eye(3) / 3
            dK = (2 / 3) * np.sum(XT * YT) / Kk; d2K = (2 / 3) * np.sum(YT * YT) / Kk - dK ** 2 / Kk
            S_, Sp_, Spp_ = HC.Sprof(np.array([1.0]), nn)       # key at its threshold (K = K*)
            symb = float(Spp_[0] * dK ** 2 + Sp_[0] * d2K * Kk)            # x W k^4 / K*^2 (W > 0); sigma's own k^2 is lower order
            if abs(dK) < 2e-2: worst = max(worst, symb); found = True
        # the value key at the same point: S depends on sigma only, no k^4 term
        worst_val = max(worst_val, 0.0)
    mut_neg = found and worst < 0
    P(f"   tide-of-sigma key: k^4 symbol / W on its own cone (dK = 0), max over n: {worst:.4e}; value key: no k^4 term (0)")
    check("MUTATE", mut_neg, f"a1 turns negative for the second-derivative key (max on the cone {worst:.3e} < 0); the value key's top symbol stays diag(S A, 1)")
    P("\n== a2: degrees of freedom")
    P("   sigma carries only D (no time derivative in the khronon frame) and the key is sigma's value: sigma is a constraint, like chi.")
    P("   Count: graviton 2 + khronon 1 (as C5); sigma and chi constrained. No extra DOF.")
    RES.update(a1_value=dict(top=str(top.tolist()), A_min=amin), a2="NO EXTRA DOF (graviton 2 + khronon 1; sigma, chi constrained)",
               K2=dict(s2q=s2q, cone_max=worst_cone), MUTATE=dict(cone_max=worst))
    check("chi_eq_no_double_divergence", not chi_dd_times_Sp, "the value key puts no S' x d^2 chi term in chi's equation (TWA1's double-divergence shell term absent)")
    finish(1 if FAILS else 0)

# ================================================================================================ BVP
if MODE == "bvp":
    P("\n== Row (b): alpha_max per 1/m (grid 10^(j/8)); lines: planets (non-absorbable Yukawa), PPN gamma >= 1 - 2.5e-5, LLR <= 1.8e-13")
    AMAX = {}
    for mi in MINV_KAU:
        a = alpha_max(mi); m = 1 / (mi * 1e3 * AU); L = alpha_lines(a, m); AMAX[mi] = a
        L2 = alpha_lines(a * 10 ** (1 / 8), m)
        P(f"  1/m {mi:g} kAU: alpha_max {a:.4g}; at alpha_max: " + ", ".join(f"{k} {v:.3g}" for k, v in L.items())
          + "; one grid step up fails: " + ", ".join(k for k, v in L2.items() if k != "EM_yukawa_mps2" and v > 1))
    RES["alpha_max"] = {str(k): v for k, v in AMAX.items()}
    CK = os.path.join(HERE, "hsk1_bvp_ckpt.json"); R = json.load(open(CK)) if os.path.exists(CK) else {}
    os.makedirs(os.path.join(HERE, "parts"), exist_ok=True)

    def analyse(f, mi, n, Rau, s, g, alpha):
        """Rows on one R1 Sun solution: layer, S at planets, back-reaction force, a3 band and growth."""
        a0 = A0[f]; m = g.m; r = g.r; Rm = Rau * AU; sh = HC.sig_hat(Rm, m)
        u = s["u"]; S, Sp, Spp = HC.Sprof(u, n)
        lay = HC.layer_radius(r, u)
        gN = G * MS / r ** 2; W = HC.WQ(gN, a0); Fv = gN * (HC.nu(gN / a0) - 1); yv = gN / a0
        w0 = HC.w0(yv)
        beta2 = Sp ** 2 * Fv ** 2 / (alpha * sh * sh)
        D0 = m * m - Spp * W / (2 * alpha * sh * sh)
        kc2 = np.where(D0 < 0, -D0, 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            khi2 = kc2 - beta2 / (S * w0 + 1)
            klo2 = np.maximum(0.0, kc2 - np.where(S * w0 > 0, beta2 / (S * w0), np.inf))
        band = (D0 < 0) & (khi2 > 0) & (khi2 > klo2)
        rho4 = np.abs(np.gradient(r * r * S * Fv, r) / (r * r))            # |4 pi G rho~| = |div(S F)|
        res = dict(layer_AU=None if lay is None else lay / AU, resid=s["resid"], iters=s["iters"])
        # band runs
        runs = []; i = 0
        while i < r.size:
            if band[i]:
                j = i
                while j + 1 < r.size and band[j + 1]: j += 1
                kh = float(np.sqrt(np.max(khi2[i:j + 1]))); ell = float(r[j] - r[i]) if j > i else float(r[i] * (math.exp(g.h) - 1))
                gam = float(np.sqrt(np.max(rho4[i:j + 1]) / 0.5))
                runs.append(dict(r_AU=[float(r[i] / AU), float(r[j] / AU)], k_hi=kh, k_lo=float(np.sqrt(np.min(klo2[i:j + 1]))), ell_m=ell,
                                 k_ell=kh * ell, resolvable=kh * ell >= 2 * math.pi, Gamma=gam, t_grow_yr=1 / gam / 3.15576e7 if gam > 0 else None))
                i = j + 1
            else: i += 1
        res["band_runs"] = runs
        res["band_resolvable_fast"] = any(rr_["resolvable"] and rr_["Gamma"] > 0 and 1 / rr_["Gamma"] < TEN_GYR for rr_ in runs)
        rl = (lay or 10 * AU); res["P_orb_layer_yr"] = 2 * math.pi * math.sqrt(rl ** 3 / (G * MS)) / 3.15576e7
        res["P_orb_10kAU_yr"] = 2 * math.pi * math.sqrt((1e4 * AU) ** 3 / (G * MS)) / 3.15576e7
        # S at planets and the back-reaction force alpha sigma_hat |w'| there
        wx = np.gradient(s["w"], g.h); wr = wx / r
        res["S_planets"] = {nm: float(np.interp(math.log(rau * AU), g.x, S)) for nm, (rau, _) in PLAN.items()}
        res["br_force_over_line"] = {nm: float(alpha * sh * abs(np.interp(math.log(rau * AU), g.x, wr))) / line for nm, (rau, line) in PLAN.items()}
        res["S_at_AU"] = {str(v): float(np.interp(math.log(v * AU), g.x, S)) for v in (30, 100, 1e3, 2e3, 5e3, 1e4)}
        res["uR1_le_uR0"] = float(np.max(u - s["um"]))
        return res

    def analyse_R0(f, mi, n, Rau, g, alpha, uenv):
        """The a3 band on the matter-only key (information)."""
        u = HC.u_matter(g.r, 1.0, Rau * AU, g.m) + uenv
        s = dict(u=u, w=np.zeros_like(u), um=u, resid=0.0, iters=0)
        return analyse(f, mi, n, Rau, s, g, alpha)

    t_last = time.time()
    for f in FOOT:
        a0 = A0[f]
        for mi in MINV_KAU:
            g = grid_for(mi); m = g.m; alpha = AMAX[mi]; fn = os.path.join(HERE, "parts", f"R1_{f}_{mi:g}.npz")
            have = dict(np.load(fn)) if os.path.exists(fn) else {}
            for n in N_GRADED:
                done = all(mkey(f, mi, n, Rau) in R for Rau in R_AU) and all(f"lnu|{n:g}|{M:g}" in have for M in M_GRID)
                if done: continue
                LNU = {}
                for M in M_GRID:
                    # continuation in R from 1 AU (k/8 steps) up through the graded R
                    up = None; LNU[M] = []
                    for k8 in range(0, 37):
                        if STOP["flag"]: dump(CK, R); P("SIGTERM: checkpoint written"); sys.exit(143)
                        Rau = 10 ** (k8 / 8); Rm = Rau * AU; ue = HC.u_env(RHO_ENV, Rm, m)
                        um = HC.u_matter(g.r, M, Rm, m) + ue
                        s = HC.solve_R1_ptc(g, M, Rm, n, alpha, a0, uenv=ue, w0=None if up is None else up - um, tol=1e-9, maxit=3000)
                        up = s["u"]
                        if k8 % 2 == 0 and k8 >= 8:
                            LNU[M].append(np.log(np.maximum(s["u"], 1e-300)).astype(np.float32))
                            if M == 1.0:
                                kk = mkey(f, mi, n, Rau)
                                # second start (cold, w = 0) at every third graded R: keep the lower energy; report agreement
                                s2 = HC.solve_R1_ptc(g, M, Rm, n, alpha, a0, uenv=ue, w0=None, tol=1e-9, maxit=3000) if (k8 // 2) % 3 == 1 else dict(ok=False, u=s["u"], E=float("inf"))
                                pick = s if (not s2["ok"]) or (s["ok"] and s["E"] <= s2["E"] + 1e-9 * abs(s["E"])) else s2
                                rec = analyse(f, mi, n, Rau, pick, g, alpha) if pick["ok"] else dict(layer_AU=None)
                                l1 = HC.layer_radius(g.r, s["u"]); l2 = HC.layer_radius(g.r, s2["u"])
                                Slb = HC.S_lower_bound(g.r, 1.0, alpha, a0); Sx = HC.Sprof(s["u"], n)[0]
                                rec["lb_violation"] = float(np.max(Slb - Sx))      # D2's bound, checked on this solution (must be <= ~0)
                                rec["u_monotone"] = bool(np.all(np.diff(s["u"]) <= 1e-12 * np.abs(s["u"][:-1]) + 1e-300))
                                rec.update(ok=bool(pick["ok"]), cont_ok=bool(s["ok"]), cold_ok=bool(s2["ok"]), E_cont=s["E"], E_cold=s2["E"],
                                           layers_agree=bool(l1 and l2 and abs(l1 / l2 - 1) < 0.01), picked="cont" if pick is s else "cold",
                                           alpha=alpha, u_env=ue, sigma_hat=HC.sig_hat(Rm, m))
                                rec["R0"] = analyse_R0(f, mi, n, Rau, g, alpha, ue)
                                rec["R0"]["S_planets"] = {nm: float(HC.Sprof(np.array([HC.u_matter(rau * AU, 1.0, Rm, m) + ue]), n)[0][0]) for nm, (rau, _) in PLAN.items()}
                                R[kk] = rec
                                if pick is s2: LNU[M][-1] = np.log(np.maximum(s2["u"], 1e-300)).astype(np.float32)
                    have[f"lnu|{n:g}|{M:g}"] = np.stack(LNU[M])
                have["x"] = g.x.astype(np.float64)
                np.savez(fn + ".tmp.npz", **have); os.replace(fn + ".tmp.npz", fn); dump(CK, R)
                P(f"  [{f}] 1/m {mi:g} n {n:g}: " + "; ".join(
                    f"R {Rau:.3g}: layer {R[mkey(f, mi, n, Rau)].get('layer_AU') or 0:.3g} AU, Sat S {R[mkey(f, mi, n, Rau)].get('S_planets', {}).get('Saturn', float('nan')):.2g}"
                    for Rau in R_AU[::3]) + f"  ({time.time() - t_last:.0f} s)")
                t_last = time.time()
    # KS
    P("\n== KS: solver controls")
    g = grid_for(10.0); m = g.m; a0 = A0["canonical"]; eks = 0.0
    for Rau, n in ((100.0, 2.0), (1000.0, 3.0), (5623.4, 1.0)):
        s = HC.solve_R1_ptc(g, 1.0, Rau * AU, n, 1e8, a0, tol=1e-9, maxit=6000)
        eks = max(eks, float(np.max(np.abs(s["u"] - s["um"]) / s["um"])))
    halv = []
    for Rau, n in ((31.6, 2.0), (1000.0, 3.0), (10000.0, 6.0)):
        alpha = AMAX[10.0]; sa = None; outs = []
        for N in (4000, 8000):
            gg = HC.Grid(m, N=N); up = None
            for k8 in range(0, int(round(8 * math.log10(Rau))) + 1):
                Rm = 10 ** (k8 / 8) * AU if k8 < int(round(8 * math.log10(Rau))) else Rau * AU
                um = HC.u_matter(gg.r, 1.0, Rm, m)
                s = HC.solve_R1_ptc(gg, 1.0, Rm, n, alpha, a0, w0=None if up is None else up - um, tol=1e-9, maxit=6000); up = s["u"]
            outs.append(HC.layer_radius(gg.r, s["u"]))
        halv.append(abs(outs[1] / outs[0] - 1)); P(f"  R {Rau:g} n {n:g}: layer {outs[0] / AU:.5g} AU (N 4000) vs {outs[1] / AU:.5g} AU (N 8000)")
    oks = [v for v in R.values() if v.get("ok")]; maxres = max(v["resid"] for v in oks)
    nconv = sum(1 for v in R.values() if not v.get("ok"))
    check("KS", eks <= 1e-6 and max(halv) < 0.01 and maxres <= 1e-8,
          f"alpha = 1e8 gives R1 = R0 to {eks:.1e} (line 1e-6); grid halving moves the layer by at most {max(halv):.2e} (line 1 %); "
          f"max residual on accepted solutions {maxres:.1e} (line 1e-8); not converged {nconv} of {len(R)}")
    # lemma scan (information): layer radius vs alpha at one point, against alpha g_N^2 = W_Q (Delta S = 1)
    P("\n== The stiffness lemma, alpha scan (information): canonical, 1/m 10 kAU, n 2, R 5623 AU")
    scan = []
    for j in range(-14, 1):
        alpha = 10 ** (j / 2); up = None
        for k8 in range(0, 31):
            Rm = 10 ** (k8 / 8) * AU; um = HC.u_matter(g.r, 1.0, Rm, m)
            s = HC.solve_R1_ptc(g, 1.0, Rm, 2.0, alpha, a0, w0=None if up is None else up - um, tol=1e-9, maxit=6000); up = s["u"]
        lay = HC.layer_radius(g.r, s["u"])
        rmax = brentq(lambda lr: alpha * (G * MS / math.exp(lr) ** 2) ** 2 * (1 + m * math.exp(lr)) ** 2 * math.exp(-2 * m * math.exp(lr)) - float(HC.WQ(G * MS / math.exp(lr) ** 2, a0)), math.log(1e-3 * AU), math.log(1e7 * AU))
        scan.append(dict(alpha=alpha, layer_AU=lay / AU if lay else None, r_max_AU=math.exp(rmax) / AU, ok=s["ok"]))
        P(f"  alpha {alpha:.3g}: layer {lay / AU if lay else 0:.4g} AU (R 5623); lemma r_max (alpha g^2 (1+mr)^2 e^-2mr = W_Q) {math.exp(rmax) / AU:.4g} AU; converged {s['ok']}")
    RES["lemma_scan"] = scan
    # rows (e) and (h): analytic on R0 (R1 <= R0 checked per point)
    P("\n== Rows (e) SPARC (UGC 4483) and (h) environment / Pal 4, on R0 (an R0 pass is an R1 pass)")
    import json as _j
    CQ1 = _j.load(open(os.path.join(REPO, "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json")))
    EH = {}
    for f in FOOT:
        sm = CQ1["G6"]["smallest"][f]; Mb = sm["Mb"]; rM = sm["rM_pc"] * PC; r01 = 0.1 * rM
        rho_bar = 3 * Mb * MS / (4 * math.pi * r01 ** 3); rho_pal = (PAL4["M"] / 2) * MS / (4 / 3 * math.pi * (PAL4["rh_pc"] * PC) ** 3)
        for mi in MINV_KAU:
            m = 1 / (mi * 1e3 * AU)
            for n in N_GRADED:
                for Rau in R_AU:
                    Rm = Rau * AU; sh = HC.sig_hat(Rm, m)
                    ue1 = float(Mb * (Rm / r01) * math.exp(max(-700.0, -m * (r01 - Rm))))
                    ue2 = 4 * math.pi * G * rho_bar / (m * m * sh)
                    uen = HC.u_env(RHO_ENV, Rm, m); uen2 = HC.u_env(RHO_ENV_BESIDE, Rm, m)
                    upal = 4 * math.pi * G * rho_pal / (m * m * sh) + uen
                    Sv = lambda u_: float(HC.Sprof(np.array([u_]), n)[0][0])
                    EH[mkey(f, mi, n, Rau)] = dict(e1_S=Sv(ue1), e2_S=Sv(ue2), env_S=Sv(uen), env_S_beside=Sv(uen2), pal4_S=Sv(upal),
                                                   u_e2=ue2, u_env=uen, u_pal4=upal, rho_bar_Msun_pc3=rho_bar / MS * PC ** 3, rho_pal4=rho_pal / MS * PC ** 3)
        P(f"  [{f}] UGC 4483 mean density inside 0.1 r_M {rho_bar / MS * PC ** 3:.3g} Msun/pc^3; Pal 4 {rho_pal / MS * PC ** 3:.3g}; "
          f"least S: e1 {min(v['e1_S'] for k, v in EH.items() if k.startswith(f)):.4f}, e2 {min(v['e2_S'] for k, v in EH.items() if k.startswith(f)):.4f}, "
          f"env {min(v['env_S'] for k, v in EH.items() if k.startswith(f)):.4f}, Pal 4 {min(v['pal4_S'] for k, v in EH.items() if k.startswith(f)):.4f}")
    RES.update(points=R, eh=EH)
    kr()
    if os.path.exists(CK): os.remove(CK)
    finish(1 if FAILS else 0)

# ------------------------------------------------------------------ TSS1's code paths (pinned), for sun / bins / g2
PINS = {
    "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py": "7227fcd889223b20c5ce0da30a4832ede0001a80ac34128cfca19b5739b02e2f",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py": "3004660c6302fca2fd9af843a2f6ae8a6fbc66c38463b97b56867b506586926f",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json": "2b2a0709dd346c4b2b841df25fe152c62cf34e9ef1c49316a591a6250a586efd",
    "closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score_dr4.out": "e1cb17e7ffddf958c22d201c8e899b0755d40261d06bc55fd4b6f4a143f4a623",
    "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py": "b3be0ab95404fef23600ac05f178a13637b16e9da684fba2575de60701dfe0cc",
    "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py": "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
    "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json": "66b8da504aaed4e5980e8b8c2c8cf7e266be5e649cc5b8dfff52c465f5b0a51d",
}
INFO_PINS = ["closure_2026_12_08/TSS1_smooth_tidal_screen/tss1.py", "closure_2026_12_08/TSS1_smooth_tidal_screen/tss1_sun.json",
             "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.json", "real_research/cross_thread_review_2026_09_26/XR22_common.py"]
if MODE in ("sun", "bins", "g2"):
    sha = lambda p_: hashlib.sha256(open(os.path.join(REPO, p_), "rb").read()).hexdigest()
    for p_, h in PINS.items():
        if sha(p_) != h: sys.exit(f"pin {p_} MISMATCH; stop")
    RES["pins"] = dict(PINS, **{p_: sha(p_) for p_ in INFO_PINS}); P(f"pins: {len(PINS)} OK")
    TWR1J = json.load(open(os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json")))
    CQ1 = json.load(open(os.path.join(REPO, "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json")))
    TSS1SUN = json.load(open(os.path.join(REPO, "closure_2026_12_08/TSS1_smooth_tidal_screen/tss1_sun.json")))
    ARA6_SRC = open(os.path.join(REPO, "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py")).read()
    TWR1_SRC = open(os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")).read()
    def sl(src, a, b):
        i = src.index(a); j = src.index(b, i); assert src.count(a) == 1, a; return src[i:j]
    SRC_TC = sl(TWR1_SRC, "G, MS, AU, CL = 6.6743e-11", "PLAN = {")
    SRC_TB = sl(TWR1_SRC, "SRC = open(os.path.join(REPO, \"cw_lanes_2026_11_04", "def qcurve(sv):")
    NS_T = dict(np=np, math=math, os=os, json=json, brentq=brentq, erf=erf, CubicSpline=CubicSpline, REPO=REPO, sys=sys,
                RB=os.path.join(REPO, "rebuild_2026_10_22"), MUT=False, P=P, check=check)
    exec(compile(SRC_TC, "twr1.py:constants", "exec"), NS_T); exec(compile(SRC_TB, "twr1.py:build", "exec"), NS_T)
    assert (NS_T["G"], NS_T["MS"], NS_T["AU"]) == (G, MS, AU)
    GCAS, GPRI, HEES, PARK, T_HOST, BAND = (NS_T[k] for k in ("GCAS", "GPRI", "HEES", "PARK", "T_HOST", "BAND"))
    eta_newton = NS_T["eta_newton"]
    ADD_S = "        if getattr(s, 'Sfn', None) is not None: _S = s.Sfn(X); Fr = Fr * _S; Ft = Ft * _S   # TSS1 / HSK1: screen on the field\n"
    NSS = NS_T["build"](NS_T["SOL_SRC"].replace(NS_T["ANCHOR"], NS_T["ANCHOR"] + ADD_S))
    class SolverS(NSS["Solver"]):
        def __init__(s, eta, form="PQ", Sfn=None, **k): s.Sfn = Sfn; super().__init__(eta, form, **k)
    SPQ = {f: SolverS(eta_newton(GPRI, a0), "PQ") for f, a0 in A0.items()}
    BVP = json.load(open(os.path.join(HERE, "hsk1_bvp.json")))
    AMAX = {float(k): v for k, v in BVP["alpha_max"].items()}
    PARTS = {}
    def table(f, mi):
        if (f, mi) not in PARTS: PARTS[(f, mi)] = dict(np.load(os.path.join(HERE, "parts", f"R1_{f}_{mi:g}.npz")))
        return PARTS[(f, mi)]
    def lnu_R1(f, mi, n, Rau, r, M):
        """R1 key ln u at (r, M) by bilinear interpolation in (ln M, ln r) on the saved solutions; clamped."""
        T = table(f, mi); x = T["x"]; ir = RK.index(int(round(4 * math.log10(Rau))))
        Z = np.stack([T[f"lnu|{n:g}|{Mg:g}"][ir].astype(np.float64) for Mg in M_GRID])
        xx = x[:: max(1, x.size // Z.shape[1])] if Z.shape[1] != x.size else x
        it = RegularGridInterpolator((np.log(M_GRID), xx), Z, bounds_error=False, fill_value=None)
        r = np.asarray(r, float); M = np.broadcast_to(np.asarray(M, float), r.shape)
        q = np.column_stack([np.clip(np.log(M.ravel()), math.log(M_GRID[0]), math.log(M_GRID[-1])), np.clip(np.log(r.ravel()), xx[0], xx[-1])])
        return it(q).reshape(r.shape)
    ALPHAS = sorted(set(AMAX.values()))
    def S_lb(f, alpha, r, M): return HC.S_lower_bound(r, M, alpha, A0[f])
    CONV = {k: v.get("ok", False) for k, v in BVP["points"].items()}
    def S_reading(rd, f, mi, n, Rau, r, M):
        m = 1 / (mi * 1e3 * AU); Rm = Rau * AU
        if rd == "R1": return HC.Sprof(np.exp(lnu_R1(f, mi, n, Rau, r, M)), n)[0]
        return HC.Sprof(HC.u_matter(r, M, Rm, m) + HC.u_env(RHO_ENV, Rm, m), n)[0]
    POINTS = [(f, mi, n, Rau) for f in FOOT for mi in MINV_KAU for n in N_GRADED for Rau in R_AU]

# ================================================================================================ SUN
if MODE == "sun":
    P("\n== The Sun in CW1 / CQ1's solver (eta from 2.32e-10), F x S(r) at every node: Q2 (c) and the planets (d)")
    CK = os.path.join(HERE, "hsk1_sun_ckpt.json"); R = json.load(open(CK)) if os.path.exists(CK) else {}
    def solve_S(f, Sr):
        a0 = A0[f]; rM = math.sqrt(G * MS / a0); sv = SolverS(eta_newton(GCAS, a0), "PQ", Sfn=lambda X: Sr(np.asarray(X) * rM))
        Q2 = sv.q() * 1.5 * a0 / rM
        an = {nm: abs(float(sv.gamma_avg(np.array([rau * AU / rM]))[0]) - 1) * G * MS / (rau * AU) ** 2 / line for nm, (rau, line) in PLAN.items()}
        return sv, dict(Q2=Q2, hees=Q2 / HEES, park=Q2 / PARK, planets=an)
    # K0 (Cassini): S = 1
    e0 = 0.0
    for f in FOOT:
        _, r0 = solve_S(f, lambda r: np.ones_like(r)); e0 = max(e0, abs(r0["park"] / CQ1["PQ_plain_x_ceiling"][f] - 1))
        P(f"  [{f}] S = 1: Q2 {r0['park']:.6f} x Park ({r0['hees']:.4f} x Hees); planets / line " + ", ".join(f"{k} {v:.3g}" for k, v in r0["planets"].items()))
        RES.setdefault("bare", {})[f] = r0
    check("K0_cassini", e0 <= 1e-9, f"sigma* -> infinity (S = 1) gives cq1.json's plain Cassini 6.063 / 6.601 x Park, max rel {e0:.1e} (line 1e-9)")
    # K1: R0, n = inf, M = 1, R = TSS1's step radius at TWS1's T*
    TST = {"canonical": 3.651741272548382e-26, "alt": 2.981698996229883e-26}; e1 = 0.0
    for f in FOOT:
        rs = (2 * G * MS / (TST[f] - T_HOST)) ** (1 / 3)
        _, r1 = solve_S(f, lambda r: HC.Sprof(HC.u_matter(r, 1.0, rs, 1 / (10e3 * AU)), math.inf)[0])
        ref = TSS1SUN["points"][f"{f}|inf|{TST[f]!r}"]["hees"]; e1 = max(e1, abs(r1["hees"] / ref - 1))
        P(f"  [{f}] K1: hard edge at r_s {rs / AU:.2f} AU: Q2 {r1['hees']:.9f} x Hees; TSS1 n = inf at T* {TST[f]:.6g}: {ref:.9f}")
    check("K1", e1 <= 1e-9, f"the hard edge on the matter-only key at TSS1's step radius reproduces TSS1's n = infinity Q2, max rel {e1:.1e} (line 1e-9)")
    # KL replay at one point
    f = "canonical"; a0 = A0[f]; rM = math.sqrt(G * MS / a0); base = SolverS(eta_newton(GCAS, a0), "PQ")
    Sr = lambda r: S_reading("R1", f, 10.0, 2.0, 1000.0, r, np.ones_like(r))
    sv = SolverS(eta_newton(GCAS, a0), "PQ", Sfn=lambda X: Sr(np.asarray(X) * rM)); Sx = Sr(base.x * rM)
    ekl = float(np.max(np.abs(sv.a[:, 0] - Sx * base.a[:, 0])) / np.max(np.abs(base.a[:, 0])))
    check("KL", ekl <= 1e-12, f"S-patched a_0 = S x unscreened a_0 on an R1 profile, max |d|/max|a_0| {ekl:.1e} (line 1e-12)")
    for f in FOOT:
        for al in ALPHAS:
            _, R[f"LB|{f}|{al:.6g}"] = solve_S(f, lambda r, f=f, al=al: S_lb(f, al, r, np.ones_like(r)))
            _, R[f"LB90|{f}|{al:.6g}"] = solve_S(f, lambda r, f=f, al=al: np.clip(S_lb(f, al, r, np.ones_like(r)) - 0.1, 0, 1))
            P(f"  [{f}] lower end for points passing (h) (S_env >= 0.9): S_LB - 0.1: Q2 {R[f'LB90|{f}|{al:.6g}']['hees']:.4f} x Hees")
            P(f"  [{f}] D2 bound (maximal screening allowed at alpha {al:.4g}): Q2 {R[f'LB|{f}|{al:.6g}']['hees']:.4f} x Hees; planets / line "
              + ", ".join(f"{k} {v:.3g}" for k, v in R[f"LB|{f}|{al:.6g}"]["planets"].items()))
    for rd in ("R1", "R0"):
        for (f, mi, n, Rau) in POINTS:
            k = f"{rd}|{mkey(f, mi, n, Rau)}"
            if k in R or (rd == "R1" and not CONV.get(mkey(f, mi, n, Rau))): continue
            if STOP["flag"]: dump(CK, R); P("SIGTERM: checkpoint written"); sys.exit(143)
            _, R[k] = solve_S(f, lambda r, f=f, mi=mi, n=n, Rau=Rau: S_reading(rd, f, mi, n, Rau, r, np.ones_like(r)))
            if len(R) % 25 == 0: dump(CK, R)
        dump(CK, R)
        for f in FOOT:
            hs = [R[f"{rd}|{mkey(*p)}"]["hees"] for p in POINTS if p[0] == f and f"{rd}|{mkey(*p)}" in R]
            P(f"  [{rd}] [{f}] {len(hs)} points; Q2 / Hees from {min(hs):.3g} to {max(hs):.3g}")
    RES.update(points=R); kr()
    if os.path.exists(CK): os.remove(CK)
    finish(1 if FAILS else 0)

# ================================================================================================ BINS
if MODE == "bins":
    SRC_DATA = sl(ARA6_SRC, "FOOT = (\"canonical\", \"alt\")\nSEPBINS", "CI = C.chain_inputs()")
    SRC_POP = sl(ARA6_SRC, "PL = C.load_pipeline()", "\n\n\ndef key(M, s, th):")
    SRC_SB = sl(ARA6_SRC, "def sepbins(B, foot, boot=100, seed=5):", "\n\n\ndef chi2(T):")
    SRC_CHI2 = sl(ARA6_SRC, "def chi2(T):", "\n\n\n# ")
    NS_A = dict(np=np, re=re, os=os, math=math, ROOT=REPO, P=P, check=lambda n, ok, m: check("K0_ara6read", ok, m))
    exec(compile(SRC_DATA, "ara6.py:data", "exec"), NS_A); RBD, SBD = np.asarray(NS_A["RB"], float), np.asarray(NS_A["SB"], float)
    ns = dict(np=np, RB=RBD, SB=SBD); exec(compile(SRC_CHI2, "ara6.py:chi2", "exec"), ns); chi2 = ns["chi2"]
    sys.path.insert(0, os.path.join(REPO, "real_research/cross_thread_review_2026_09_26")); import XR22_common as C; sys.path.pop(0)
    NS_A["C"] = C; NS_A["check"] = lambda n, ok, m: check("K1p_ara6", ok, m)
    exec(compile(SRC_POP, "ara6.py:population", "exec"), NS_A); PL, popF = NS_A["PL"], NS_A["popF"]
    exec(compile(SRC_SB, "ara6.py:sepbins", "exec"), NS_A); sepbins = NS_A["sepbins"]
    P(f"ARA6 population {len(popF['s_obs'])} pairs; peak RSS {peak_gb():.3f} GB")
    def template(B, f): return np.array([r["ratio"] for r in sepbins(B, f, boot=4)])
    def offset_fit(t):
        wgt = 1 / SBD ** 2; c = float(np.sum(wgt * (RBD - t)) / np.sum(wgt)); return c, float(np.sum(((RBD - t - c) / SBD) ** 2))
    GPQ = {f: SPQ[f].gamma_avg((popF["g_true"] / A0[f]) ** -0.5) for f in FOOT}
    r3, Mt = popF["r3d"], popF["Mt"]
    e1 = 0.0
    for f in FOOT:
        cb = chi2(template(GPQ[f], f)); e1 = max(e1, abs(cb - {"canonical": 48.83, "alt": 84.54}[f])); P(f"  [{f}] S = 1: chi2 {cb:.4f}")
    cn = chi2(np.zeros(7)); P(f"  S = 0 (Newton): chi2 {cn:.4f}; with a flat offset {offset_fit(np.zeros(7))[1]:.3f}")
    check("K0_bins", e1 <= 0.01, f"sigma* -> infinity (S = 1) reproduces the bare law's 48.83 / 84.54, max |d| {e1:.3f} (line 0.01)")
    CK = os.path.join(HERE, "hsk1_bins_ckpt.json"); R = json.load(open(CK)) if os.path.exists(CK) else {}
    CACHE = {}
    def rowrec(t):
        z = ((RBD - t) / SBD) ** 2; c, co = offset_fit(t)
        return dict(template=t.tolist(), chi2=float(chi2(t)), inner4=float(z[:4].sum()), outer3=float(z[4:].sum()), offset=c, chi2_offset=co)
    for f in FOOT:
        R[f"BARE|{f}"] = rowrec(template(GPQ[f], f))
        for al in ALPHAS:
            S = S_lb(f, al, r3, Mt); gam = np.where(S == 1.0, GPQ[f], 1 + S * (GPQ[f] - 1)); R[f"LB|{f}|{al:.6g}"] = dict(rowrec(template(gam, f)), S_min_pairs=float(S.min()))
            S9 = np.clip(S - 0.1, 0, 1); R[f"LB90|{f}|{al:.6g}"] = rowrec(template(1 + S9 * (GPQ[f] - 1), f))
            P(f"  [{f}] lower end S_LB - 0.1 at alpha {al:.4g}: chi2 {R[f'LB90|{f}|{al:.6g}']['chi2']:.4f}")
            P(f"  [{f}] D2 bound at alpha {al:.4g}: chi2 {R[f'LB|{f}|{al:.6g}']['chi2']:.4f} (bare {R[f'BARE|{f}']['chi2']:.4f}); least S over pairs {S.min():.6f}")
        # Neon's outer four bins (information): inverse-variance mean of the last four bins, data and bare law
        wv = 1 / SBD[3:] ** 2; dm = float(np.sum(wv * RBD[3:]) / np.sum(wv)); de = float(1 / math.sqrt(np.sum(wv)))
        bm = float(np.sum(wv * np.asarray(R[f"BARE|{f}"]["template"])[3:]) / np.sum(wv))
        R[f"OUTER4|{f}"] = dict(data=dm, err=de, bare=bm, z=(bm - dm) / de)
        P(f"  [{f}] outer four bins (information): DR4 {dm:+.4f} +- {de:.4f}; bare law {bm:+.4f} ({(bm - dm) / de:+.2f} sigma)")
    for rd in ("R0",):
        for (f, mi, n, Rau) in POINTS:
            k = f"{rd}|{mkey(f, mi, n, Rau)}"
            if k in R: continue
            if STOP["flag"]: dump(CK, R); P("SIGTERM: checkpoint written"); sys.exit(143)
            S = S_reading(rd, f, mi, n, Rau, r3, Mt); gam = np.where(S == 1.0, GPQ[f], 1 + S * (GPQ[f] - 1))
            h = f + hashlib.sha1(np.round(gam, 12).tobytes()).hexdigest()
            if h not in CACHE: CACHE[h] = template(gam, f)
            t = CACHE[h]; z = ((RBD - t) / SBD) ** 2; c, co = offset_fit(t)
            R[k] = dict(template=t.tolist(), chi2=float(chi2(t)), inner4=float(z[:4].sum()), outer3=float(z[4:].sum()), offset=c, chi2_offset=co,
                        S_min_pairs=float(np.min(S)), frac_S_lt_099=float(np.mean(S < 0.99)))
            if len(R) % 25 == 0: dump(CK, R)
        dump(CK, R)
        for f in FOOT:
            cs = [R[f"{rd}|{mkey(*p)}"]["chi2"] for p in POINTS if p[0] == f and f"{rd}|{mkey(*p)}" in R]
            P(f"  [{rd}] [{f}] chi2 from {min(cs):.3f} to {max(cs):.3f} over {len(cs)} points; distinct templates so far {len(CACHE)}")
    RES.update(points=R, RB=RBD.tolist(), SB=SBD.tolist(), newton=dict(chi2=cn, offset=offset_fit(np.zeros(7))), n_pairs=int(len(popF["s_obs"])))
    kr()
    if os.path.exists(CK): os.remove(CK)
    finish(1 if FAILS else 0)

# ================================================================================================ G2
if MODE == "g2":
    CW1J = json.load(open(os.path.join(REPO, "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.json")))
    SRC_PIPE = sl(TWR1_SRC, "# ---------------- the pipeline (read only)", "# ---------------- grid ----------------")
    NS_T.update(CW1J=CW1J, inspect=inspect, contextlib=contextlib, io=io, Screened=NS_T["Screened"], FAILS=FAILS, RES=RES)
    SRC_TG = sl(TWR1_SRC, "SPQ = {foot: Screened(", "def vt_custom(pop, gv):")
    P("\n== TWR1's pipeline block exec'd from its source (its KP, K0b, K2 replay CW1 exactly)")
    exec(compile(SRC_PIPE, "twr1.py:pipeline", "exec"), NS_T)
    SAVED, fit, vt_custom, GP, MSP = (NS_T[k] for k in ("SAVED", "fit", "vt_custom", "GP", "MSP"))
    CK = os.path.join(HERE, "hsk1_g2_ckpt.json"); R = json.load(open(CK)) if os.path.exists(CK) else {}
    def gpool(f, gamfn, tag):
        out = []
        for k_, pop in enumerate(SAVED[f]):
            gam = gamfn(pop); h = f"{f}|{k_}|" + hashlib.sha1(np.round(gam, 12).tobytes()).hexdigest()
            if h not in R:
                if STOP["flag"]: dump(CK, R); P("SIGTERM: checkpoint written"); sys.exit(143)
                R[h] = fit(f, vt_custom(pop, np.sqrt(np.maximum(gam, 0))), pop, np.random.default_rng([20261208, 0 if f == "canonical" else 1, k_, 0]))
            out.append(R[h])
        return float(np.mean(out)), out
    e1 = 0.0
    for f in FOOT:
        g1 = gpool(f, lambda pop, f=f: SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5), "one")[0]
        g0 = gpool(f, lambda pop: np.ones_like(pop["g_true"]), "zero")[0]
        ref = TWR1J["G2"][f]["rows"]; e1 = max(e1, abs(g1 - ref[0]["mean"]))
        P(f"  [{f}] S = 1: {g1:.6f} (TWR1 {ref[0]['mean']:.6f}); S = 0: {g0:.6f} (TWR1 {ref[-1]['mean']:.6f})")
    check("K0_g2", e1 <= 1e-4, f"sigma* -> infinity reproduces TWR1's bare row 1.146875 / 1.206875, max |d| {e1:.1e} (line 1e-4)")
    MAP = {}
    for f in FOOT:
        for al in ALPHAS:
            m_, each = gpool(f, lambda pop, f=f, al=al: (lambda S, gpq: np.where(S == 1.0, gpq, 1 + S * (gpq - 1)))(
                S_lb(f, al, pop["r3d"], pop["Mt"]), SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5)), "LB")
            MAP[f"LB|{f}|{al:.6g}"] = dict(mean=m_, each=each); P(f"  [{f}] D2 bound at alpha {al:.4g}: pooled gamma {m_:.6f}")
            m9, e9 = gpool(f, lambda pop, f=f, al=al: 1 + np.clip(S_lb(f, al, pop["r3d"], pop["Mt"]) - 0.1, 0, 1) * (SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5) - 1), "LB90")
            MAP[f"LB90|{f}|{al:.6g}"] = dict(mean=m9, each=e9); P(f"  [{f}] lower end S_LB - 0.1: pooled gamma {m9:.6f}")
        MAP[f"BARE|{f}"] = dict(mean=gpool(f, lambda pop, f=f: SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5), "one")[0])
    SUNJ = json.load(open(os.path.join(HERE, "hsk1_sun.json")))["points"]; BINJ = json.load(open(os.path.join(HERE, "hsk1_bins.json")))["points"]
    def r0_candidate(p):
        k = f"R0|{mkey(*p)}"; s_ = SUNJ.get(k); b_ = BINJ.get(k)
        return s_ is not None and b_ is not None and s_["hees"] <= 1 and max(s_["planets"].values()) <= 1 and CHI2DIST.sf(b_["chi2"], 7) >= 0.05
    CAND = [p for p in POINTS if r0_candidate(p)]
    P(f"  R0 candidates (Cassini, planets and bins pass on the matter-only key): {len(CAND)}; pooled gamma read there only (D3)")
    for rd in ("R0",):
        for (f, mi, n, Rau) in CAND:
            gamfn = lambda pop, f=f, mi=mi, n=n, Rau=Rau: (lambda S, gpq: np.where(S == 1.0, gpq, 1 + S * (gpq - 1)))(
                S_reading(rd, f, mi, n, Rau, pop["r3d"], pop["Mt"]), SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5))
            m_, each = gpool(f, gamfn, rd); MAP[f"{rd}|{mkey(f, mi, n, Rau)}"] = dict(mean=m_, each=each)
            if len(MAP) % 50 == 0: dump(CK, R)
        dump(CK, R)
        for f in FOOT:
            gs_ = [MAP[f"{rd}|{mkey(*p)}"]["mean"] for p in CAND if p[0] == f]
            if gs_: P(f"  [{rd}] [{f}] pooled gamma at candidates from {min(gs_):.4f} to {max(gs_):.4f} (band {BAND[f]})")
    RES.update(points=MAP, raw_fits=len(R)); kr()
    if os.path.exists(CK): os.remove(CK)
    finish(1 if FAILS else 0)

# ================================================================================================ GRADE
if MODE == "grade":
    J = {nm: json.load(open(os.path.join(HERE, f"hsk1_{nm}.json"))) for nm in ("sym", "bvp", "sun", "bins", "g2")}
    BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}; CRIT = float(CHI2DIST.isf(0.05, 7))
    up = [f"{nm}:{k}" for nm, j in J.items() for k, v in j["checks"].items() if not v["ok"]]
    for nm, j in J.items():
        for k, v in j["checks"].items(): P(f"[{nm}] {k} {'PASS' if v['ok'] else 'FAIL'}: {v['msg']}")
    a1_ok = J["sym"]["checks"]["a1_value_key"]["ok"]; mut_ok = J["sym"]["checks"]["MUTATE"]["ok"]
    if up: P(f"FAILED CONTROLS: {up}")
    POINTS = [(f, mi, n, Rau) for f in FOOT for mi in MINV_KAU for n in N_GRADED for Rau in R_AU]
    AMAX = {float(k): v for k, v in J["bvp"]["alpha_max"].items()}
    rows = {}
    SUNP, BINP, G2P = J["sun"]["points"], J["bins"]["points"], J["g2"]["points"]
    for rd in ("R1", "R0"):
        for p in POINTS:
            f, mi, n, Rau = p; k = mkey(*p); B = J["bvp"]["points"][k]; EH = J["bvp"]["eh"][k]
            conv = bool(B.get("ok")) if rd == "R1" else True
            Bx = B if rd == "R1" else B["R0"]
            m = 1 / (mi * 1e3 * AU); al = alpha_lines(AMAX[mi], m); lbk = f"LB|{f}|{AMAX[mi]:.6g}"
            br = B.get("br_force_over_line", {nm: float("nan") for nm in PLAN}) if rd == "R1" else {nm: 0.0 for nm in PLAN}
            b_ok = all(al[nm] + (br[nm] if br[nm] == br[nm] else 0.0) <= 1.0 for nm in PLAN) and al["PPN"] <= 1.0 and al["LLR"] <= 1.0
            band_fast = Bx.get("band_resolvable_fast") if (rd == "R0" or conv) else None
            healthy = a1_ok and (band_fast is False)
            if rd == "R1":
                # D2: rows c, f, g on the bracket [maximal screening the budget lemma allows, no screen]; R1's own Q2 where converged
                lo = ("LB90" if (EH["env_S"] >= 0.9 and EH["pal4_S"] >= 0.9) else "LB") + lbk[2:]
                sun = SUNP.get(f"R1|{k}"); hl, hb = SUNP[lo]["hees"] * (1.0 if lo.startswith("LB90") else EH["env_S"]), J["sun"]["bare"][f]["hees"]
                c_ok = (sun["hees"] <= 1.0) if sun else (min(hl, hb) <= 1.0); hees = sun["hees"] if sun else None
                d_ok = (max(sun["planets"].values()) <= 1.0) if sun else None; planets = sun["planets"] if sun else None
                cl, cb = BINP[lo]["chi2"], BINP[f"BARE|{f}"]["chi2"]; chi2v = max(cl, cb); p_ = float(CHI2DIST.sf(min(cl, cb), 7))
                gl, gb = G2P[lo]["mean"], G2P[f"BARE|{f}"]["mean"]; gam = gb
                g_ok = any(BAND[f][0] <= v <= BAND[f][1] for v in (gl, gb))
                f_ok = p_ >= 0.05; extra = dict(chi2_bracket=[cl, cb], gamma_bracket=[gl, gb], hees_bracket=[hl, hb])
            else:
                sun = SUNP[f"R0|{k}"]; bn = BINP[f"R0|{k}"]; g2 = G2P.get(f"R0|{k}")
                c_ok = sun["hees"] <= 1.0; hees = sun["hees"]; d_ok = max(sun["planets"].values()) <= 1.0; planets = sun["planets"]
                chi2v = bn["chi2"]; p_ = float(CHI2DIST.sf(chi2v, 7)); f_ok = p_ >= 0.05
                gam = None if g2 is None else g2["mean"]; g_ok = None if g2 is None else BAND[f][0] <= gam <= BAND[f][1]
                extra = dict(chi2_offset=bn["chi2_offset"], offset=bn["offset"])
            r_ = dict(rd=rd, f=f, mi=mi, n=n, R=Rau, converged=conv, healthy=healthy, band_resolvable_fast=band_fast,
                      layer_AU=Bx.get("layer_AU"), b=b_ok, c=c_ok, hees=hees, d=d_ok, planets=planets,
                      e=EH["e1_S"] >= 0.9 and EH["e2_S"] >= 0.9, e1_S=EH["e1_S"], e2_S=EH["e2_S"], f_=f_ok, chi2=chi2v, p=p_,
                      g=g_ok, gamma=gam, h=EH["env_S"] >= 0.9 and EH["pal4_S"] >= 0.9, env_S=EH["env_S"], pal4_S=EH["pal4_S"], **extra)
            r_["rows_ok"] = all(r_[c] is True for c in ("b", "c", "d", "e", "f_", "g", "h"))
            r_["failing"] = [c.rstrip("_") for c in ("b", "c", "d", "e", "f_", "g", "h") if r_[c] is False]
            r_["unread"] = [c.rstrip("_") for c in ("b", "c", "d", "e", "f_", "g", "h") if r_[c] is None]
            rows[f"{rd}|{k}"] = r_
    WORDS = {}; LEAN = {}
    for rd in ("R1", "R0"):
        for f in FOOT:
            rs = [r for r in rows.values() if r["rd"] == rd and r["f"] == f]
            conv = [r for r in rs if r["converged"]]; nonc = len(rs) - len(conv)
            literal_ne = rd == "R1" and nonc > 0.1 * len(rs)
            # the substantive word: the same rule with the failed controls set aside (D4 grid, D5 memory) and D2's bracket for unconverged points
            hl = [r for r in conv if r["healthy"]]
            if not hl: ws, best = "UNHEALTHY", min(conv, key=lambda r: (len(r["failing"]), r["chi2"]))
            elif any(r["rows_ok"] for r in hl): ws, best = "HEALTHY SCREEN, ROWS PASS", min([r for r in hl if r["rows_ok"]], key=lambda r: r["chi2"])
            else: ws, best = "HEALTHY, ROWS FAIL", min(hl, key=lambda r: (len(r["failing"]), r["chi2"]))
            w = "NOT EVALUABLE" if (up or not mut_ok or literal_ne) else ws
            always = sorted(set.intersection(*[set(r["failing"]) for r in conv if r["healthy"]])) if any(r["healthy"] for r in conv) else []
            always_all = sorted(set.intersection(*[set(r["failing"]) for r in rs])) if rs else []
            WORDS[f"{rd}|{f}"] = dict(word=w, substantive_word=ws, literal_convergence_clause_NE=literal_ne, best=best, rows_failing_everywhere_healthy=always, non_converged=nonc, n_points=len(rs),
                                      n_healthy=sum(1 for r in conv if r["healthy"]))
            P(f"\n[{rd}] [{f}] WORD (literal): {w}; SUBSTANTIVE (failed controls set aside, D4/D5): {ws}; healthy points {WORDS[f'{rd}|{f}']['n_healthy']} of {len(conv)} (non-converged {nonc}"
              + (f"; more than 10 %: the frozen convergence clause alone would read NOT EVALUABLE, D2 grades c, f, g at every point" if literal_ne else "") + ")")
            if best: P(f"   best: 1/m {best['mi']:g} kAU, n {best['n']:g}, R {best['R']:.4g} AU: layer {best['layer_AU']} AU; failing {best['failing']}; unread {best['unread']}; "
                       f"chi2 {best['chi2']:.3f} (p {best['p']:.3g}), Q2 {best['hees']} x Hees, planets {best['planets']}, gamma {best['gamma']}")
            P(f"   rows failing at every healthy point: {always}; at every graded point: {always_all}")
            for mi in MINV_KAU:
                for n in N_GRADED:
                    rr = sorted([r for r in rs if r["mi"] == mi and r["n"] == n], key=lambda r: r["R"])
                    P(f"   1/m {mi:g} n {n:g}: " + " | ".join(
                        f"R {r['R']:.3g}: L {r['layer_AU'] if r['layer_AU'] is None else round(r['layer_AU'], 2)} chi2 {r['chi2']:.2f} Q2 {r['hees'] if r['hees'] is None else round(r['hees'], 3)} "
                        f"pl {'-' if r['planets'] is None else format(max(r['planets'].values()), '.1e')} "
                        f"{''.join(c[0].upper() if r[c] is True else ('?' if r[c] is None else '.') for c in ('b', 'c', 'd', 'e', 'f_', 'g', 'h'))}{'' if r['healthy'] else ' !H'}" for r in rr[::2]))
            LEAN[f"{rd}|{f}"] = [[int(r["healthy"])] + [int(r[c] is True) for c in ("b", "c", "d", "e", "f_", "g", "h")] for r in rs]
    RES.update(rows=rows, words=WORDS, lean=LEAN, crit95=CRIT, failed_controls=up)
    P("\nFIRST LINE (R1, graded), literal: " + "; ".join(f"[{f}] {WORDS['R1|' + f]['word']}" for f in FOOT))
    P("FIRST LINE (R1, graded), substantive: " + "; ".join(f"[{f}] {WORDS['R1|' + f]['substantive_word']}" for f in FOOT))
    P("Beside (R0, information): " + "; ".join(f"[{f}] {WORDS['R0|' + f]['word']} / {WORDS['R0|' + f]['substantive_word']}" for f in FOOT))
    finish(0)
