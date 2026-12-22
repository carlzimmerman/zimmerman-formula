#!/usr/bin/env python3
"""HSX3: the cold dark energy as a field of its own for SHO25's model A (CANDIDATES.md, committed alone first).
    nice -n 10 python3 -B hsx3.py              -> hsx3.out / hsx3.json   (needs hsx3_g13a.py's cache for the cluster profiles)
    MUTATE=1 nice -n 10 python3 -B hsx3.py     -> hsx3_MUTATE.out        (one premise changed: the forest line R13 is dropped, so the
                                                                          web's stiffness is free; C-a's NO-GO must not follow; exit 1)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, io, json, math, contextlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.special import erfc
MUT = os.environ.get("MUTATE", "") == "1"; TAG = "_MUTATE" if MUT else ""
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT, FAILS, RES = [], [], dict(lane="HSX3", mutate=MUT)
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, msg):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {msg}")
    if not ok: FAILS.append(n)
FEET = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G, MSUN, C = 6.6743e-11, 1.98847e30, 2.99792458e8; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC
X = 5.41; H0h = 0.674; OC, OM, OB = 0.2645, 0.315, 0.0493
RHOC0 = 3 * (H0h * 1e5 / MPC) ** 2 / (8 * math.pi * G)                     # kg/m^3, Planck-like h (SHO30's choice)
NBAR = lambda z: OC * RHOC0 * (1 + z) ** 3                                 # mean cold density
S_F = (13e3) ** 2 / NBAR(2.0)                                              # R13 (FLH1): c_s <= 13 km/s at z = 2, mean cold density; gamma = 2: c_s^2 = n s
if MUT: S_F = float("inf")
P(f"HSX3{' MUTATE (forest line R13 dropped: web stiffness free)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41, L* FITTED")

# =========================================================================================== 1. algebra (sympy)
P("\n== 1. The cold field's coupling to the clock, from P(mu, w) = mu^2 / (2 s(w)), w = |A|^2 (gamma = 2, S2's form)")
mu, w, w0, sinf, As, n_ = sp.symbols("mu w w0 s_inf A_s n", positive=True); s = sp.Function("s", positive=True)
Pf = mu ** 2 / (2 * s(w)); nn = sp.diff(Pf, mu)
check("density", sp.simplify(nn - mu / s(w)) == 0, "n = dP/dmu = mu / s; sound speed c_s^2 = dP/dn = n s; dust where s = 0")
Pw = sp.diff(Pf, w); check("key_sign", sp.simplify(Pw + nn ** 2 * sp.diff(s(w), w) / 2) == 0, "dP/dw at fixed mu = -(n^2/2) s'(w): a stiffness that rises with |A| LOWERS P, the wrong sign for the clock's A^2 term")
# Hessian in the 2-vector A = (Ax, Ay) along (Ax, 0), Schur complement over mu
Ax, Ay = sp.symbols("A_x A_y", real=True); Pv = mu ** 2 / (2 * s(Ax ** 2 + Ay ** 2))
Hm = sp.Matrix([[sp.diff(Pv, a_, b_) for b_ in (mu, Ax, Ay)] for a_ in (mu, Ax, Ay)]).subs(Ay, 0)
Sch = sp.simplify(Hm[1:, 1:] - Hm[1:, 0] * Hm[0, 1:] / Hm[0, 0]); sw, sww = sp.diff(s(w), w), sp.diff(s(w), w, 2)
Lng = sp.simplify(Sch[0, 0].subs(Ax, sp.sqrt(w)).doit()); Trn = sp.simplify(Sch[1, 1].subs(Ax, sp.sqrt(w)).doit())
check("schur", sp.simplify(Trn + 2 * (mu / s(w)) ** 2 * sw / 2 * 1) == 0 and sp.simplify(Lng + (mu / s(w)) ** 2 * (sw + 2 * w * sww)) == 0,
      "after eliminating mu: transverse -n^2 s', longitudinal -n^2 (s' + 2 w s''). In the clock's units (A^2 coefficient alpha/(16 pi G)) dalpha_T = -8 pi G n^2 s'")
ident = sp.simplify(nn ** 2 * sw + mu ** 2 * sp.diff(1 / s(w), w)); check("integral_identity", ident == 0, "n^2 s' = -mu^2 d(1/s)/dw, so dalpha_T / (8 pi G mu^2) = -d(1/s)/dw: H1 caps how fast 1/s may fall with |A|^2")
r = sp.symbols("r", positive=True); Phi = sp.Function("Phi")(r); Fq = sp.Function("F"); a0s, Gs, mu0 = sp.symbols("a0 G mu0", positive=True)
Lst = r ** 2 * (-(a0s ** 2 / (8 * sp.pi * Gs)) * Fq(sp.diff(Phi, r) ** 2 / a0s ** 2) + (mu0 - Phi) ** 2 / (2 * s(sp.diff(Phi, r) ** 2)))
flux = sp.simplify(-sp.diff(Lst, sp.diff(Phi, r)) / r ** 2 * 4 * sp.pi * Gs / sp.diff(Phi, r))
gq = sp.symbols("g", positive=True); fl = sp.simplify(flux.subs(sp.diff(Phi, r), gq).doit())
want = sp.Subs(sp.Derivative(Fq(sp.Symbol("q")), sp.Symbol("q")), sp.Symbol("q"), gq ** 2 / a0s ** 2).doit() + 4 * sp.pi * Gs * ((mu0 - Phi) / s(gq ** 2)) ** 2 * sp.Subs(sp.Derivative(s(sp.Symbol("q")), sp.Symbol("q")), sp.Symbol("q"), gq ** 2).doit()
check("static_law", sp.simplify(fl - want) == 0, "static field equation: [mu_law(g) + 4 pi G n^2 s'(g^2)] g = G M(<r)/r^2: the cold field polarises and screens the law where it is dense")
xx = sp.symbols("x", positive=True); mul = xx / (1 + xx); aT = sp.simplify(2 * (1 - mul)); aL = sp.simplify(2 * (1 - mul * (1 + sp.diff(sp.log(mul), xx) * xx)))
check("alpha_law", sp.simplify(aT - 2 / (1 + xx)) == 0 and sp.simplify(aL - 2 / (1 + xx) ** 2) == 0, "the law's own clock coefficients (simple mu, x = |A|/a0): alpha_T = 2(1 - mu) = 2/(1+x) = SHO30's 2W/(1+W); alpha_L = 2/(1+x)^2")
u4 = (w / As ** 2) ** 2; s4 = sinf * u4 / (1 + u4); s2 = sinf * (w / As ** 2) / (1 + w / As ** 2)
q4 = sp.limit(sp.diff(s4, w), w, 0); q2 = sp.limit(sp.diff(s2, w), w, 0)
check("quartic_onset_FRW", q4 == 0, f"quartic onset: s'(0) = {q4}: dalpha = 0 about A = 0, so FRW's linear action is unchanged (FMC2's L1)")
check("quadratic_onset_FRW", sp.simplify(q2 - sinf / As ** 2) == 0, f"quadratic onset (C-a2): s'(0) = {q2} != 0: dalpha_FRW = -8 pi G nbar^2 s_inf/A_s^2")
check("C-c_lemma", sp.diff(sp.Integer(7) * n_, r) == 0 and sp.simplify(sp.diff(sp.Function('n')(r) ** 2 * sinf / 2, r) - sinf * sp.Function('n')(r) * sp.diff(sp.Function('n')(r), r)) == 0,
      "a keep-out potential constant inside a region gives the field there no force (-n grad U = 0: FMC5's hysteresis); a stiffness switched on in place does: grad P = n s grad n != 0 where n varies")
zz, rho, rho0 = sp.symbols("z rho rho0", positive=True); zr = (rho / rho0) ** sp.Rational(1, 3) - 1
check("epoch_map", sp.simplify(rho0 * (1 + zr) ** 3 - rho) == 0, "C-b: the web's mean density rho0 (1+z)^3 equals any density rho >= rho0 at z = (rho/rho0)^(1/3) - 1: a density key cannot tell a galaxy today from the web then")

# =========================================================================================== 2. SPARC grader (DCS1's loading)
P("\n== 2. G10a, SPARC: QX8 / PD1 grader as DCS1 runs it (L-all, pooled weighted rms over Upsilon nodes, line 0.0660)")
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search")); _cwd = os.getcwd()
os.chdir(os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
with contextlib.redirect_stdout(io.StringIO()):
    import law2_core as _LC                                                                    # noqa: F401  (QX8 needs it loaded, as in DCS1)
os.chdir(_cwd); sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field")); _a = sys.argv; sys.argv = [_a[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8
sys.argv = _a; GALS = Q8.load_sparc(); UPS = np.asarray(Q8.UPS, float)
f_law = lambda g, a0: 0.5 * np.maximum(g, 0) + np.sqrt(0.25 * np.maximum(g, 0) ** 2 + a0 * np.maximum(g, 0))
lg = lambda g: np.log10(np.maximum(g, 1e-300))
def pooled(gd_of, a0):
    wr2 = ws = 0.0
    for i, q in enumerate(GALS):
        lgp = lg(f_law(q["GB"] + gd_of(i, q), a0)); OKm, W = q["OK"], q["W"]; rr = np.where(OKm, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OKm, W[:, None], 0.0)
        a2 = (Wm * rr * rr).sum(0); a0_ = Wm.sum(0); k = int(np.argmin(a2 / np.maximum(a0_, 1e-300))); wr2 += a2[k]; ws += a0_[k]
    return float(math.sqrt(wr2 / ws))
Mb_nodes = lambda q: (UPS * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"]) * 1e9
RHOC70 = 3 * (70e3 / MPC) ** 2 / (8 * math.pi * G)                       # DCS1's h 0.7 convention for halos and r_ta
def rta_of(Mb):                                                           # DCS1's U reading: turnaround radius (m) of (1+X) Mb at 9 pi^2/16 (1+X) Omega_b rho_crit
    return (3 * (1 + X) * Mb * MSUN / (4 * math.pi * 9 * math.pi ** 2 / 16 * (1 + X) * OB * RHOC70)) ** (1 / 3)
def m_nfw(y): return np.log1p(y) - y / (1 + y)
def gd_P(q, mult=1.0):                                                    # DCS1's halo P (NFW, M200 = 6.41 Mb, Duffy c, truncated at R200), z = 0
    Mb = Mb_nodes(q)[None, :]; M200 = (1 + X) * Mb; c = 5.71 * (M200 / (2e12 / 0.7)) ** -0.084; R200 = (3 * M200 * MSUN / (4 * math.pi * 200 * RHOC70)) ** (1 / 3)
    Rm = q["Rm"][:, None]; return mult * G * X * Mb * MSUN * m_nfw(np.minimum(Rm, R200) * c / R200) / m_nfw(c) / Rm ** 2
K0 = {f: pooled(lambda i, q: 0.0 * q["GB"], A0[f]) for f in FEET}; S1 = {f: pooled(lambda i, q: gd_P(q), A0[f]) for f in FEET}
check("K0_sparc", abs(K0["canonical"] - 0.0541) < 1e-4 and abs(K0["alt"] - 0.0537) < 1e-4, f"law only {K0['canonical']:.4f} / {K0['alt']:.4f} (RVL1 0.0541 / 0.0537)")
check("S1_control_G10a", abs(S1["canonical"] - 0.1051) < 1e-3 and abs(S1["alt"] - 0.1199) < 1e-3, f"S1 dust (DCS1 halo P) in the law: {S1['canonical']:.4f} / {S1['alt']:.4f} vs DCS1 0.1051 / 0.1199, line 0.0660: FAILS both, the double count reproduced")
RES["G10a"] = dict(K0=K0, S1=S1)

# per-galaxy profiles on a fine grid (law of the baryons; Upsilon node index from the record's best fit is not needed: every node)
RG = np.geomspace(0.01, 1.0, 260)                                          # fraction of r_ta
BFR = 1.0                                                                  # where the clock stops standing, as a fraction of r_ta (premise b); varied below
def gal_profiles(q, a0, ups_idx=None):
    """for every Upsilon node: r grid (m), baryon field (interpolated inside R_last, point mass beyond), law field A, mu = Phi(r_ta) - Phi(r)"""
    Mb = Mb_nodes(q); idx = range(len(UPS)) if ups_idx is None else [ups_idx]; out = []
    for j in idx:
        rt = rta_of(Mb[j]) * BFR; rr = RG * rt; Rm = q["Rm"]; gb = q["GB"][:, j]
        gbar = np.where(rr <= Rm[-1], np.interp(np.log(rr), np.log(Rm), np.maximum(gb, 0)), G * Mb[j] * MSUN / rr ** 2)
        inner = rr < Rm[0]; gbar = np.where(inner, max(gb[0], 0) * rr / Rm[0], gbar)           # uniform-density core inside the first point
        out.append((j, rr, gbar, rt))
    return out
def phi_of(rr, g):
    seg = 0.5 * (g[1:] + g[:-1]) * np.diff(rr); cum = np.concatenate([[0.0], np.cumsum(seg)]); return cum[-1] - cum

# =========================================================================================== 3. C-a: H1 at every potential minimum + R13
P("\n== 3. C-a (stiffness keyed on |A|): health at the potential minima of clusters and galaxies, against the forest line R13")
P(f"   Premise (b): the clock stands inside r_ta and is geodesic on the linear web, so A = 0 there and the web's stiffness is s(0). R13: n(z=2) s(0) <= (13 km/s)^2 -> s(0) <= s_f = {S_F:.3e} m^5 kg^-1 s^-2")
P("   H1 at a point with field A (w = A^2), chemical potential mu: 8 pi G mu^2 |d(1/s)/dw| <= alpha_T(A). So 1/s(w) >= 1/s(0) - Psi(w), Psi(w) = int_0^w phi, phi(w) = inf over points with A^2 = w of alpha_T/(8 pi G mu^2).")
P("   phi is bounded above (Psi too: a weaker bound, so conservative) by any set of real backgrounds: ZN4's clusters (hsx3_g13a.py PROF) and the SPARC galaxies. Baryon-only law fields: the cold field would deepen mu and raise A, lowering phi")
PROF = os.path.join(HERE, "cache_g13a", "PROF_0.034.json")
WB = np.geomspace(1e-28, 1e-14, 1401)                                      # w grid (m^2 s^-4): A from 1e-14 to 1e-7 m/s^2
def phi_bound(segs, a0):
    """segs: list of (w_lo, w_hi, phi_hi). phi(w) <= min over segments covering w of phi_hi."""
    ph = np.full(len(WB), np.inf)
    for wl, wh, pv in segs:
        m = (WB >= wl) & (WB <= wh); ph[m] = np.minimum(ph[m], pv)
    return ph
def segments(rr, Mb_r, a0, rt):
    """monotone-rising part of A from the centre; each grid interval gives phi <= max(alpha_T)/(8 pi G min(mu)^2). Below the first node: alpha <= 2, mu >= mu(r_1)."""
    gN = G * Mb_r / rr ** 2; A = f_law(gN, a0); ins = rr <= rt; rr, A, gN = rr[ins], A[ins], gN[ins]
    mu_ = phi_of(rr, A); aT = 2 / (1 + A / a0); kp = int(np.argmax(A)); out = [(0.0, A[0] ** 2, 2 / (8 * math.pi * G * mu_[0] ** 2))]
    for i in range(kp):
        if A[i + 1] <= A[i]: break
        out.append((A[i] ** 2, A[i + 1] ** 2, max(aT[i], aT[i + 1]) / (8 * math.pi * G * min(mu_[i], mu_[i + 1]) ** 2)))
    return out, mu_[0], A[kp]
CA = {}; CAV = {}
for (BFR, CAP) in ((1.0, False), (1.0, True), (0.5, False), (0.25, False)):
    vtag = f"boundary {BFR} r_ta" + (", share cap 5.41 M_b" if CAP else ""); P(f"   -- variant: {vtag}"); CA = {}
    if not os.path.exists(PROF):
        P("   PROF cache missing (run hsx3_g13a.py first): C-a's H1 bound NOT EVALUABLE"); FAILS.append("PROF_missing")
    else:
        PR = json.load(open(PROF))["clusters"]
        for f in FEET:
            a0 = A0[f]; segs = []; mu0s = []; seen = set()
            for k, q in PR.items():
                ft, hk, i = k.split("|")
                if ft != f or hk != "h0672" or i in seen: continue
                seen.add(i); rr = np.array(q["r_m"]); Mr = np.array(q["Mb_kg"]); ok = rr > 0
                sg, m0, Apk = segments(rr[ok], Mr[ok], a0, q["rta_m"] * BFR); segs += sg; mu0s.append(m0)
            ncl = len(seen)
            for q in GALS:                                                       # SPARC galaxies at Upsilon 0.5 (node nearest)
                j0 = int(np.argmin(abs(UPS - 0.5)))
                for (j, rr, gbar, rt) in gal_profiles(q, a0, j0):
                    Mr = gbar * rr ** 2 / G; sg, m0, Apk = segments(rr, Mr, a0, rt * 1.0001); segs += sg
            ph = phi_bound(segs, a0); fin = np.isfinite(ph); ph_i = ph                    # uncovered w: no background known there, phi unbounded, Psi = inf beyond (conservative)
            cov_lo, cov_hi = WB[fin][0], WB[fin][-1]
            # uncovered bins between covered ones cannot occur below the largest cluster-centre field; above cov_hi Psi stays flat (no backgrounds => no bound used there)
            gaps = np.where(~fin & (WB > cov_lo) & (WB < cov_hi))[0]
            Psi = np.concatenate([[0.0], np.cumsum(0.5 * (ph_i[1:] + ph_i[:-1]) * np.diff(WB))]) + ph_i[0] * WB[0]
            P(f"[{f}] backgrounds: {ncl} ZN4 clusters (h0672) + {len(GALS)} SPARC galaxies; cluster centre chemical potential median {np.median(mu0s):.2e} m^2/s^2; covered A {math.sqrt(cov_lo):.1e} to {math.sqrt(cov_hi):.1e} m/s^2, interior gaps {len(gaps)}")
            for Aq in (0.01, 0.1, 0.3, 1.0, 3.0, 10.0):
                wq = (Aq * a0) ** 2; Pq = float(np.interp(wq, WB, Psi)); P(f"      A = {Aq:5.2f} a0: Psi = {Pq:.3e}; 1/s_f = {1 / S_F:.3e}; so s(A) <= {1 / max(1 / S_F - Pq, 1e-300):.3e} (s_f = {S_F:.3e})" + ("" if 1 / S_F > Pq else "  [bound inactive]"))
            # the least cold field allowed in each SPARC galaxy: n_min = mu * max(1/s_f - Psi(A^2), 0), self-consistent (the cold field's own pull raises A and mu)
            def gd_min(i, q, only=None):
                gd = np.zeros_like(q["GB"]); Mb = Mb_nodes(q)
                for (j, rr, gbar, rt) in gal_profiles(q, a0, only):
                    Mc = np.zeros_like(rr)
                    for _ in range(60):
                        gN = gbar + G * Mc / rr ** 2; A = f_law(gN, a0); mu_ = phi_of(rr, A)
                        inv = np.maximum(1 / S_F - np.interp(A ** 2, WB, Psi, right=np.inf), 0.0); n = mu_ * inv
                        dm = 4 * math.pi * rr ** 2 * n; Mn = np.concatenate([[0.0], np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(rr))]) + 4 * math.pi / 3 * rr[0] ** 3 * n[0]
                        if CAP: Mn = np.minimum(Mn, X * Mb[j] * MSUN)                        # mass conservation: no more than the region's share
                        if np.max(np.abs(Mn - Mc) / np.maximum(Mn + Mb[j] * MSUN * 1e-6, 1e-30)) < 1e-6: Mc = Mn; break
                        Mc = 0.5 * Mc + 0.5 * Mn
                    gd[:, j] = G * np.interp(q["Rm"], rr, Mc) / q["Rm"] ** 2
                return gd
            rms = pooled(gd_min, a0)
            # information: cold over baryons inside R_last at Upsilon 0.5
            fr = []
            for q in GALS:
                j0 = int(np.argmin(abs(UPS - 0.5))); gd = gd_min(0, q, j0)[:, j0]; fr.append(float(gd[-1] / max(q["GB"][-1, j0], 1e-300)))
            CA[f] = dict(rms=rms, cold_over_bar_Rlast_median=float(np.median(fr)), p16=float(np.percentile(fr, 16)), p84=float(np.percentile(fr, 84)),
                         Psi_at={str(Aq): float(np.interp((Aq * a0) ** 2, WB, Psi)) for Aq in (0.1, 1.0, 10.0)}, ncl=ncl)
            P(f"[{f}] least cold field H1 + R13 allow in SPARC: cold pull / baryon pull at R_last median {CA[f]['cold_over_bar_Rlast_median']:.2f} (16-84 %: {CA[f]['p16']:.2f}-{CA[f]['p84']:.2f}); G10a rms {rms:.4f} (line 0.0660)")
            if MUT: check(f"CA_forced_fail_{f}|{vtag}", rms > 0.0660, f"without R13 the bound forces no cold field: rms {rms:.4f}; C-a's NO-GO does not follow")
            else: check(f"CA_forced_fail_{f}|{vtag}", rms > 0.0660, f"every |A| key that is healthy (H1) at cluster and galaxy centres and meets R13 on the web leaves at least this much cold field in SPARC: rms {rms:.4f} > 0.0660 => G10a FAILS")

    CAV[vtag] = CA
    if (BFR, CAP) == (1.0, False): CA0 = CA
CA = CA0
RES["C-a_H1"] = CA; RES["C-a_H1_variants"] = CAV

# FRW numbers for C-a2 (quadratic onset) and the premise-(a) web
P("\n   C-a2 (quadratic onset) on FRW, premise-free (A = 0 there under (b); under (a) A is small on the web): dalpha = -8 pi G nbar^2 s_inf / A_s^2")
for vs in (500, 1400, 4000):
    for Asq in (0.001, 0.01, 0.1):
        sI = (vs * 1e3) ** 2 / (100 * 3 * (70e3 / MPC) ** 2 / (8 * math.pi * G)); P(f"      v_s {vs} km/s, A_s {Asq} a0: dalpha at z = 1100: {8 * math.pi * G * NBAR(1100) ** 2 * sI / (Asq * A0['canonical']) ** 2:.1e}; today {8 * math.pi * G * NBAR(0) ** 2 * sI / (Asq * A0['canonical']) ** 2:.1e} (law's alpha <= 2)")
sI_min = (500e3) ** 2 / (100 * RHOC70); da_min = 8 * math.pi * G * NBAR(1100) ** 2 * sI_min / (0.1 * A0["canonical"]) ** 2
check("C-a2_ghost_FRW", da_min > 2, f"C-a2 is ghost-signed on FRW at recombination for every listed setting (smallest {da_min:.1e} > 2). FMC5 Part 1's R line, again")
P("   Premise (a): the clock stands on the web. To screen the law there by polarisation (mu_eff ~ 1) would need 4 pi G nbar^2 s' ~ 1 - mu_law:")
for f in FEET:
    Aw = float(f_law(3.57e-12, A0[f])); mul = (Aw / A0[f]) / (1 + Aw / A0[f]); sneed = (1 - mul) / (4 * math.pi * G * NBAR(2) ** 2) * Aw ** 2
    P(f"[{f}]   web field at z = 2 with the law on {Aw / A0[f]:.3f} a0 (SHO30's g_N 3.57e-12); s needed ~ {sneed:.1e}; web sound speed then {math.sqrt(NBAR(2) * sneed) / 1e3:.0f} km/s against R13's 13 km/s")
    RES.setdefault("premise_a", {})[f] = dict(A_web=Aw / A0[f], c_s_kms=math.sqrt(NBAR(2) * sneed) / 1e3)
check("premise_a_web", all(v["c_s_kms"] > 13 for v in RES["premise_a"].values()), "under (a) a cold field cannot take the law off the web without breaking R13; SHO30's growth failure (4.4-6.5 times at z = 2) stays")

# C-a statics, information (D2): constant stiffness in SPARC at the G13a scan's best v_s
GJ = os.path.join(HERE, "hsx3_g13a.json")
if os.path.exists(GJ):
    gj = json.load(open(GJ)); P("\n   C-a statics, INFORMATION ONLY (constant stiffness inside r_ta, key and health ignored, D2), G13a scan (hsx3_g13a.out):")
    for v, row in gj["scan"].items():
        zf = lambda z: f"{z:+.2f}" if np.isfinite(z) and abs(z) < 1e3 else "runaway"
        P(f"      v_s {v}: " + "; ".join(f"{f} Z " + "/".join(zf(z) for z in row[f]["Z"].values()) + (" pass" if row[f]["passes"] else " fail") for f in FEET)
          + ("" if all(np.isfinite(z) and abs(z) < 1e3 for f in FEET for z in row[f]["Z"].values()) else "  (some clusters have no static equilibrium: the cold mass runs away)"))
    ok_v = [int(v) for v, row in gj["scan"].items() if all(row[f]["passes"] for f in FEET)]
    RES["C-a_statics"] = dict(G13a_pass_vs=ok_v)
    for v in (ok_v or [int(min(gj["scan"], key=lambda v: max(abs(z) for f in FEET for z in gj["scan"][v][f]["Z"].values() if np.isfinite(z)) if all(np.isfinite(z) for f in FEET for z in gj["scan"][v][f]["Z"].values()) else 1e9))]):
        sI = (v * 1e3) ** 2 / (100 * RHOC70); row = {}
        for f in FEET:
            a0 = A0[f]
            def gd_c(i, q):
                gd = np.zeros_like(q["GB"])
                for (j, rr, gbar, rt) in gal_profiles(q, a0):
                    Mc = np.zeros_like(rr)
                    for _ in range(80):
                        A = f_law(gbar + G * Mc / rr ** 2, a0); n = phi_of(rr, A) / sI; dm = 4 * math.pi * rr ** 2 * n
                        Mn = np.concatenate([[0.0], np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(rr))]) + 4 * math.pi / 3 * rr[0] ** 3 * n[0]
                        if np.max(np.abs(Mn - Mc)) < 1e-8 * (np.max(Mn) + 1e-30): Mc = Mn; break
                        Mc = 0.5 * Mc + 0.5 * Mn
                    gd[:, j] = G * np.interp(q["Rm"], rr, Mc) / q["Rm"] ** 2
                return gd
            row[f] = pooled(gd_c, a0)
        RES["C-a_statics"][str(v)] = row; P(f"      SPARC at v_s {v} km/s (constant stiffness): rms {row['canonical']:.4f} / {row['alt']:.4f} (line 0.0660)")
else:
    P("   hsx3_g13a.json missing: C-a statics information not printed")

# =========================================================================================== 4. C-b
P("\n== 4. C-b: stiffness rising with the field's own density (barotropic)")
def uni(rho_msun_kpc3):
    rho = rho_msun_kpc3 * MSUN / KPC ** 3; return lambda i, q: (4 * math.pi * G / 3) * rho * q["Rm"][:, None] * np.ones((1, len(UPS)))
CB = {}
for f in FEET:
    grid = np.geomspace(1e2, 1e8, 25); rr_ = [pooled(uni(x), A0[f]) for x in grid]
    k = next(i for i, v in enumerate(rr_) if v > 0.066); lo, hi = math.log(grid[k - 1]), math.log(grid[k])
    for _ in range(25):
        mid = 0.5 * (lo + hi); (lo, hi) = (mid, hi) if pooled(uni(math.exp(mid)), A0[f]) <= 0.066 else (lo, mid)
    rhoS = math.exp(lo); CB[f] = dict(rho_S=rhoS)
    P(f"[{f}] largest uniform cold density SPARC tolerates (line 0.0660): rho_S = {rhoS:.3e} Msun/kpc^3 = {rhoS * MSUN / KPC ** 3 / RHOC0:.0f} rho_crit")
nb0 = NBAR(0) * KPC ** 3 / MSUN; P(f"   mean cold density today {nb0:.1f} Msun/kpc^3; R13's density (z = 2) {NBAR(2) * KPC ** 3 / MSUN:.0f}")
for f in FEET:
    a0 = A0[f]; rhoS = CB[f]["rho_S"]; zS = (rhoS / nb0) ** (1 / 3) - 1; dP = []
    for q in GALS:
        j0 = int(np.argmin(abs(UPS - 0.5))); Mb = Mb_nodes(q)[j0]; rt = rta_of(Mb); rr = np.geomspace(q["Rm"][-1], rt, 400)
        dP.append(float(np.sum(0.5 * (f_law(G * Mb * MSUN / rr[1:] ** 2, a0) + f_law(G * Mb * MSUN / rr[:-1] ** 2, a0)) * np.diff(rr))))
    dP = np.array(dP); Lmax = math.log(rhoS / (0.2 * nb0))
    c50, c25 = math.sqrt(np.median(dP) / Lmax), math.sqrt(np.percentile(dP, 25) / Lmax)
    CB[f].update(z_S=zS, c_req50=c50 / 1e3, c_req25=c25 / 1e3, dPhi_median=float(np.median(dP)))
    P(f"[{f}] well depth R_last -> r_ta (law, Upsilon 0.5): median {np.median(dP):.2e} m^2/s^2. Monotone c_s(rho): c_s^2(rho_S) >= dPhi / ln(rho_S / rho_out), rho_out = 0.2 x mean (generous):"
      f" c_s(rho_S) >= {c50 / 1e3:.0f} km/s for half the galaxies, {c25 / 1e3:.0f} km/s for three quarters. The web had density rho_S at z = {zS:.1f}")
H0s = H0h * 1e5 / MPC
def grow(kM, cs_of_z, zi=1000.0, zf=5.4):
    """linear cold + baryon growth on LCDM (Om, OB), cold sound speed cs(z); returns delta_c(zf)"""
    fc = OC / OM; fb = 1 - fc; k = kM / MPC
    def rhs(N, y):
        a = math.exp(N); z = 1 / a - 1; H = H0s * math.sqrt(OM / a ** 3 + 1 - OM); dlnH = -1.5 * OM / a ** 3 / (OM / a ** 3 + 1 - OM)
        dc, vc, db, vb = y; src = 1.5 * OM / a ** 3 / (OM / a ** 3 + 1 - OM) * (fc * dc + fb * db); cs = cs_of_z(z)
        return [vc, -(2 + dlnH) * vc + src - (cs * k / (a * H)) ** 2 * dc, vb, -(2 + dlnH) * vb + src]
    s_ = solve_ivp(rhs, (math.log(1 / (1 + zi)), math.log(1 / (1 + zf))), [1 / (1 + zi), 1 / (1 + zi), 1 / (1 + zi), 1 / (1 + zi)], method="LSODA", rtol=1e-8, atol=1e-14, max_step=0.01)
    return s_.y[0, -1]
for f in FEET:
    zS, cr = CB[f]["z_S"], CB[f]["c_req25"] * 1e3; T = {}
    for kM in (0.2, 1.0, 10.0):
        T[kM] = grow(kM, lambda z: cr if z >= zS else 0.0) / grow(kM, lambda z: 0.0)
    CB[f]["T"] = T; P(f"[{f}] least monotone EOS (c_s = {cr / 1e3:.0f} km/s above rho_S, dust below): cold amplitude over dust's at z = 5.4: " + ", ".join(f"k {k_} /Mpc {v:.3f}" for k_, v in T.items()))
    check(f"C-b_transfer_{f}", T[10.0] < 0.95, f"at 10 / Mpc the least stiffness that empties three quarters of SPARC leaves {T[10.0]:.3f} of dust's amplitude (line >= 0.95): FAILS; the monotone class is closed")
# C-b2: band (non-monotone). Hysteresis: cold field in halos collapsed before the web crossed the band stays dense and soft
P("   C-b2 (stiff only in a band of density at or below rho_S): the web crosses the band at z <= z_S; halos collapsed earlier keep soft dense cold field")
kv = np.geomspace(1e-5, 1e7, 24000); Gam = OM * H0h
def Tb(q_): q = q_ / (Gam * H0h); return np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25
Pk = kv ** 0.965 * Tb(kv) ** 2; itg = lambda F: float(np.sum(0.5 * (F[1:] + F[:-1]) * np.diff(kv)))
def sig(Rmpc): x_ = kv * Rmpc; W_ = 3 * (np.sin(x_) - x_ * np.cos(x_)) / x_ ** 3; W_ = np.where(x_ < 1e-3, 1.0, W_); return math.sqrt(itg(Pk * W_ ** 2 * kv ** 2 / (2 * math.pi ** 2)))
Pk *= 0.81 ** 2 / sig(8 / H0h) ** 2
def Dz(z):
    a = 1 / (1 + z); u = np.linspace(1e-6, a, 4000); F = (u * np.sqrt(OM * u ** -3 + 1 - OM)) ** -3; I = float(np.sum(0.5 * (F[1:] + F[:-1]) * np.diff(u)))
    u1 = np.linspace(1e-6, 1, 4000); F1 = (u1 * np.sqrt(OM * u1 ** -3 + 1 - OM)) ** -3; I1 = float(np.sum(0.5 * (F1[1:] + F1[:-1]) * np.diff(u1)))
    return math.sqrt(OM * a ** -3 + 1 - OM) * I / I1
rhom = OM * RHOC0 * MPC ** 3 / MSUN
for f in FEET:
    zS = CB[f]["z_S"]; D = Dz(zS); fc = {}
    for Mmin in (1e-6, 1.0, 1e6):
        Rm_ = (3 * Mmin / (4 * math.pi * rhom)) ** (1 / 3); sg_ = sig(Rm_); fc[Mmin] = float(erfc(1.686 / (math.sqrt(2) * sg_ * D)))
    CB[f]["f_coll"] = fc; frac = fc[1.0]
    r_h = pooled(lambda i, q: gd_P(q, frac), A0[f]); CB[f]["G10a_hyst"] = r_h
    P(f"[{f}] collapsed fraction at z_S = {zS:.1f} (Press-Schechter, own BBKS spectrum): M_min 1e-6 / 1 / 1e6 Msun: " + " / ".join(f"{v:.3f}" for v in fc.values())
      + f"; SPARC with that fraction ({frac:.3f}, M_min 1 Msun) of the share as DCS1's halo P in the law: rms {r_h:.4f} (line 0.0660)")
P("   C-b2 inside a galaxy: below the wall's enthalpy the share is held at about the wall density rho_w, filling the SPARC radii; add the clumps kept from before the crossing")
CB2 = {}
for f in FEET:
    CB2[f] = {}
    for Mmin in (1e-6, 1.0, 1e6):
        best = (9.9, None)
        for fac in (1.0, 1 / 3, 1 / 10, 1 / 30, 1 / 100):
            rw = CB[f]["rho_S"] * fac; zw = (rw / nb0) ** (1 / 3) - 1; sg_ = sig((3 * Mmin / (4 * math.pi * rhom)) ** (1 / 3)); fcol = float(erfc(1.686 / (math.sqrt(2) * sg_ * Dz(zw))))
            gu = uni(rw); rm_ = pooled(lambda i, q: gu(i, q) + gd_P(q, fcol), A0[f])
            if rm_ < best[0]: best = (rm_, dict(rho_w=rw, z_w=zw, f_coll=fcol))
        CB2[f][str(Mmin)] = dict(rms_min=best[0], at=best[1])
        P(f"[{f}] soft-phase smallest halo {Mmin:g} Msun: least SPARC rms over rho_w = rho_S x (1, 1/3, 1/10, 1/30, 1/100): {best[0]:.4f} at rho_w {best[1]['rho_w']:.2e} Msun/kpc^3 (z_w {best[1]['z_w']:.1f}, kept fraction {best[1]['f_coll']:.3f})")
RES["C-b"] = CB; RES["C-b2"] = CB2
cb2 = all(CB2[f]["1.0"]["rms_min"] > 0.066 for f in FEET); cb2s = all(CB2[f]["1e-06"]["rms_min"] > 0.066 for f in FEET); cb2l = all(CB2[f]["1000000.0"]["rms_min"] > 0.066 for f in FEET)
P(f"   C-b2: fails SPARC for every wall density at a smallest soft halo of 1e-6 Msun: {cb2s}; of 1 Msun: {cb2}; of 1e6 Msun: {cb2l}")

# =========================================================================================== 5. words
P("\n== 5. Words")
W = {}
caf = [f for f in FEET if f in CA and CA[f]["rms"] > 0.066]
if MUT: W["C-a"] = "NOT DECIDED BY THIS BOUND (R13 dropped: the web's stiffness is free)" if not caf else "NO-GO"
else:
    allv = all(v[f]["rms"] > 0.066 for v in CAV.values() for f in FEET if f in v)
    W["C-a"] = ("NO-GO" + ("" if allv else " at the primary boundary (some variant passes)")) if len(caf) == 2 else ("NO-GO (one footing)" if caf else "NOT EVALUABLE")
W["C-a2"] = "NO-GO"; W["C-b"] = "NO-GO" if all(CB[f]["T"][10.0] < 0.95 for f in FEET) else "OPEN"
W["C-b2"] = ("NO-GO (premises: Press-Schechter collapse of the soft phase down to 1e6 Msun before the crossing; kept clumps survive)" if cb2l else
             "NO-GO for a dust-like soft phase (smallest halo <= 1 Msun), open above (premises: Press-Schechter, kept clumps survive)" if cb2 else
             "NOT EVALUABLE (depends on the soft phase's smallest halo and on whether galaxies' tides free the kept clumps)")
W["C-c"] = "NO-GO (record: FMC5 hysteresis; FMC2 / FMC5 R line for the |A| step)"; W["S1"] = "control reproduced (FAILS G10a, G11a, G13a)"
for k_, v in W.items(): P(f"   {k_}: {v}")
RES["words"] = W
if MUT: check("MUTATE_word_changes", W["C-a"] != "NO-GO", f"C-a's word with R13 dropped: {W['C-a']}")
P(f"\n{len(FAILS)} FAIL {FAILS}")
json.dump(RES, open(os.path.join(HERE, f"hsx3{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"hsx3{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if FAILS else 0)
