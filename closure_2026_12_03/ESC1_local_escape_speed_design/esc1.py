#!/usr/bin/env python3
"""ESC1: the Milky Way escape speed, form B against LambdaCDM's own predicted halo (FROZEN_CRITERIA.md, 3bdaeeda5f).

Form B: CFG553's sealed RM-v in-plane curve inside 60 kpc (read through MWB1's Sealed class, hash-checked there), and
beyond 60 kpc the adopted form's enclosed mass M_b (1 + M3), M3 from XJ1's profile_E(..., "k3") (rule 6), executed
read-only as xj1_mw.py executes it. The predicted halo: LFL1's functions (nfw_M, c200, cautun_dm, baryon_profile),
executed read-only from lfl1_score.py (which pins its own inputs). Nothing here is fitted to any measurement; no data
are scored; nothing is fetched.
  caffeinate -i nice -n 17 python3 -I -B esc1.py            -> esc1.json / esc1.out
Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, io, json, math, contextlib, importlib.util, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
T0 = time.time(); OUT = []; RES = {"lane": "ESC1", "criteria_commit": "3bdaeeda5f",
                                  "note": "Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."}


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)


FOOTS = ("canonical", "alt")
# ------------------------------------------------------------------ units, printed and checked in SI
G_SI, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19            # DPR1 / XJ1's SI values (form B's outer mass)
G_B = G_SI * MSUN / KPC / 1e6                                 # kpc (km/s)^2 / Msun
G_L = 4.30091e-6                                              # LFL1's G (the predicted halo)
G_L_SI = G_L * 1e6 * KPC / MSUN
P(f"ESC1 (criteria 3bdaeeda5f). Units: G {G_SI:.4e} m^3 kg^-1 s^-2, 1 kpc {KPC:.4e} m, 1 Msun {MSUN:.4e} kg.")
P(f"  G from those SI values = {G_B:.6e} kpc (km/s)^2 / Msun (form B's outer mass); LFL1's G {G_L:.6e} (the halo); "
  f"LFL1's G back in SI with these kpc and Msun {G_L_SI:.5e}; relative difference {G_L / G_B - 1:+.2e}")
RES["units"] = dict(G_SI=G_SI, Msun_kg=MSUN, kpc_m=KPC, G_formB_kpc=G_B, G_LFL1_kpc=G_L, rel_diff=G_L / G_B - 1)

# ------------------------------------------------------------------ the predicted halo: LFL1's functions (imports MWB1, hash-pinned)
_spec = importlib.util.spec_from_file_location("lfl1_score", os.path.join(REPO, "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py"))
L = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(L)
MW = L.MW
S = MW.Sealed(MW.load_sealed())                               # refuses unless the sealed CFG553 hash matches
P(f"  CFG553 sealed curve accepted by MWB1's hash gate ({MW.SEALED_SHA[:12]}); LFL1's pins accepted.")
D = S.d
VARS5 = MW.VAR                                                # five census s values
MBG = {v: D["baryon_variants"][v]["Mb_grid"] for v in D["baryon_variants"]}
R0SET = [8.122, 8.178, 8.275, 8.34]
RADII = [("R0 8.122", 8.122), ("5", 5.0), ("8.2", 8.2), ("12", 12.0), ("20", 20.0), ("30", 30.0)]
RBIG = 1e7                                                    # kpc, numerical infinity (mass beyond it treated as a point)

# ------------------------------------------------------------------ the XJ1 layout (rule 6), executed read-only
XD = os.path.join(REPO, "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface")
_f = os.path.join(XD, "xj1_lens3.py"); _src = open(_f).read(); _cut = _src.index("# ---------------- JNT2's boundary (main mode), copied")
NS = {"__file__": _f, "__name__": "xj1_lens3_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_src[:_cut], "xj1_lens3_prefix", "exec"), NS)
halo, profile_E, Mph = NS["halo"], NS["profile_E"], NS["Mph"]
P(f"  XJ1 layout prefix executed ({time.time() - T0:.0f} s).")


class Outer:
    """form B's enclosed mass beyond 60 kpc: M_b (1 + M3(r / r_M)); mode 'k3' (rule 6) or 'cap' (pre-rule-6, DPR1's)."""
    def __init__(self, ft, Mb, mode="k3", sign=1.0):
        self.Mb = Mb; lMb = math.log10(Mb)
        X, xs, xta, xf, rM = halo(ft, lMb, 0.0); self.k = rM / KPC; self.X = X
        self.rta = xta * self.k; self.mode = mode; self.sign = sign
        if mode == "k3":
            _, self.M3, inf = profile_E(ft, lMb, 0.0, "k3"); self.R3 = inf["xset"] * self.k
        else:
            self.M3 = lambda x: np.minimum(Mph(x), X); self.R3 = float("nan")
        self.rcap = math.sqrt(X * (X + 1)) * self.k

    def M(self, r):
        x = np.asarray(r, float) / self.k
        return self.Mb * (1.0 + self.sign * np.asarray(self.M3(x), float))

    def edge(self):                                           # beyond this radius the enclosed mass is constant
        return self.rta if self.mode == "k3" else self.rcap


class FormB:
    def __init__(self, ft, var, model="RMv", outer_mode="k3", mutant=False):
        self.ft, self.var = ft, var
        V = np.concatenate([np.array(D["predictions"][ft][model][var]["P2"]["Vc"]), np.array(D["predictions"][ft][model][var]["P5"]["Vc"])])
        self.R = S.Rc.copy(); self.V = V; self.V2 = V ** 2; self.mutant = mutant
        if mutant:                                            # cold contribution flipped: V^2 -> 2 Vb^2 - V^2 (interpolated in V^2)
            Mbp = L.baryon_profile(D, var); Vb2 = G_L * Mbp(self.R) / self.R
            self.V2 = 2 * Vb2 - self.V2
        self.out = Outer(ft, MBG[var], outer_mode, sign=(-1.0 if mutant else 1.0))
        self.edge = self.out.edge()
        self.breaks = list(self.R) + [self.out.R3, self.out.rta, self.out.rcap]

    def g(self, r):                                           # V^2 / r, (km/s)^2 / kpc
        r = float(r)
        if r <= 60.0:
            if self.mutant:
                return float(np.interp(r, self.R, self.V2)) / r
            return float(np.interp(r, self.R, self.V)) ** 2 / r      # V linear in R between grid points (MWB1)
        return G_B * float(self.out.M(r)) / r ** 2

    def Mtail(self, r):
        return float(self.out.M(r))

    def Gt(self):
        return G_B

    def jump60(self):
        return math.sqrt(self.V2[-1]) , math.sqrt(G_B * float(self.out.M(60.0)) / 60.0)


class Halo:
    def __init__(self, M200, cfac, var, contract=True):
        self.M200, self.c = M200, L.c200(M200) * cfac; self.Mb = L.baryon_profile(D, var); self.contract = contract
        self.edge = RBIG; self.breaks = [27.0]
        r200 = (3 * M200 / (4 * math.pi * 200 * L.RHO)) ** (1 / 3); self.rs = r200 / self.c; self.r200 = r200

    def Mtot(self, r):
        r = np.asarray(r, float)
        dm = L.cautun_dm(self.M200, self.c, self.Mb, r) if self.contract else L.nfw_M(self.M200, self.c, r)
        return self.Mb(r) + dm

    def g(self, r):
        return G_L * float(self.Mtot(r)) / float(r) ** 2

    def Mtail(self, r):
        return float(self.Mtot(r))

    def Gt(self):
        return G_L


def integ(m, a, b):
    """integral_a^b g dr by adaptive quad in ln r, split at the model's break radii."""
    pts = sorted({a, b} | {x for x in m.breaks if a < x < b and np.isfinite(x)})
    tot = 0.0
    for lo, hi in zip(pts[:-1], pts[1:]):
        tot += quad(lambda u: m.g(math.exp(u)) * math.exp(u), math.log(lo), math.log(hi), limit=400, epsabs=0, epsrel=1e-10)[0]
    return tot


def integ_trap(m, a, b, n_per_dec=4000):
    n = max(50, int(n_per_dec * math.log10(b / a)))
    r = np.geomspace(a, b, n); y = np.array([m.g(x) for x in r]) * r
    return float(np.trapz(y, np.log(r)))


def vesc(m, R, b, path=integ):
    if math.isinf(b):
        top = max(m.edge, 1e3) if isinstance(m, FormB) else RBIG
        v2 = 2 * (path(m, R, top) + m.Gt() * m.Mtail(top) / top)
    else:
        v2 = 2 * path(m, R, b)
    return math.copysign(math.sqrt(abs(v2)), v2)


# ================================================================== checks C1, C2, C5
P("\n== Checks ==")
ok = True
# C1: MW24 known answer, DPR1's model re-implemented
A0D = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; MBD = 6.6814e10
MW24 = {"canonical": (376, 408, 490), "alt": (394, 427, 507)}
c1 = {}
for ft in FOOTS:
    a0 = A0D[ft]; rM = math.sqrt(G_SI * MBD * MSUN / a0) / KPC
    Ml = lambda r, rM=rM: MBD * (0.5 + math.sqrt(0.25 + (r / rM) ** 2))
    rcap = brentq(lambda r: Ml(r) - (1 + 59.49) * MBD, 10, 5000)
    Mf = lambda r: Ml(min(r, rcap))
    got = []
    for rmax in (300.0, 460.0, math.inf):
        top = rmax if not math.isinf(rmax) else rcap
        dphi = quad(lambda r: G_B * Mf(r) / r ** 2, 30.0, top, points=[rcap] if rcap < top else None, limit=400)[0]
        if math.isinf(rmax):
            dphi += G_B * Mf(rcap) / rcap
        got.append(math.sqrt(2 * dphi))
    dev = max(abs(g / w - 1) for g, w in zip(got, MW24[ft])); good = dev <= 0.01; ok &= good
    c1[ft] = dict(got=got, want=MW24[ft], max_rel=dev, rcap_kpc=rcap, pass_=good)
    P(f"C1 MW24 known answer [{ft}]: from 30 kpc to 300 / 460 / infinity {got[0]:.1f} / {got[1]:.1f} / {got[2]:.1f} km/s "
      f"against {MW24[ft]} (cap {rcap:.0f} kpc); largest deviation {dev:.2%} -> {'PASS' if good else 'FAIL'}")
RES["C1_MW24"] = c1


# C2: point mass and SIS through ESC1's own integrator (tabulated inner path + outer mass path)
class Analytic(FormB):
    def __init__(self, kind):
        self.R = S.Rc.copy(); self.kind = kind; self.edge = 5000.0; self.breaks = list(self.R); self.mutant = False
        if kind == "point":
            self.Mp = 1e12; self.V2 = G_B * self.Mp / self.R
        else:
            self.V2 = np.full_like(self.R, 200.0 ** 2)

    def g(self, r):
        r = float(r)
        if r <= 60.0:
            return float(np.interp(r, self.R, self.V2)) / r if self.kind == "sis" else G_B * self.Mp / r ** 2   # point: exact 1/r^2 (linear V^2 interp would not be)
        return G_B * self.Mtail(r) / r ** 2

    def Mtail(self, r):
        return self.Mp if self.kind == "point" else 200.0 ** 2 * r / G_B


c2 = {}
pm, sis = Analytic("point"), Analytic("sis")
worst = 0.0
for R in (5.0, 8.122, 20.0, 30.0):
    for b in (300.0, 1341.0):
        a = sis_v = vesc(sis, R, b); w = math.sqrt(2 * 200.0 ** 2 * math.log(b / R)); worst = max(worst, abs(a / w - 1))
        a = vesc(pm, R, b); w = math.sqrt(2 * G_B * 1e12 * (1 / R - 1 / b)); worst = max(worst, abs(a / w - 1))
    a = vesc(pm, R, math.inf); w = math.sqrt(2 * G_B * 1e12 / R); worst = max(worst, abs(a / w - 1))
# the point-mass inner path through the tabulated grid too (V^2 linear in R between grid points)
class PointTab(Analytic):
    def g(self, r):
        r = float(r)
        return float(np.interp(r, self.R, self.V2)) / r if r <= 60.0 else G_B * self.Mp / r ** 2
pt = PointTab("point"); tabdev = abs(vesc(pt, 8.122, math.inf) / math.sqrt(2 * G_B * 1e12 / 8.122) - 1)
good = worst <= 1e-3; ok &= good
c2 = dict(max_rel_dev=worst, point_mass_through_tabulated_grid_rel_dev=tabdev, pass_=good)
P(f"C2 point mass 1e12 and SIS 200 km/s, R 5 / 8.122 / 20 / 30, b 300 / 1341 / infinity: largest deviation {worst:.2e} -> {'PASS' if good else 'FAIL'}"
  f"; information: the point mass read through the tabulated 1-kpc grid (V^2 linear in R) deviates {tabdev:.2e}")
RES["C2_analytic"] = c2

# C5: copies. LFL1's K1 through this import; XJ1's R_set and r_ta at PLT1's M_b
ou = json.load(open(os.path.join(REPO, "closure_2026_11_25/SB1_self_built_dr4_curve/ou24_table1.json")))["rows"]
Rr = np.array([r["R"] for r in ou]); Vr = np.array([r["vc"] for r in ou]); SPr = np.array([r["sig_plus"] for r in ou]); SMr = np.array([r["sig_minus"] for r in ou])
dep = [r for r in json.load(open(os.path.join(REPO, "closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_predicted.json")))["rows"] if r["contraction"] == "cautun20"]
k1 = 0.0; n = 0
for row in dep:
    Vt = L.halo_V(D, row["M200"], row["baryons"], Rr); s = np.hypot(np.where(Vt > Vr, SPr, SMr), 0.02 * Vt)
    got = (float(np.sum(((Vt - Vr) / s) ** 2)), float(np.interp(8.178, Rr, Vt)), float(np.interp(20.0, Rr, Vt)))
    for g_, w_ in zip(got, (row["chi2"], row["V_R0"], row["V_20"])):
        k1 = max(k1, abs(g_ - w_) / abs(w_)); n += 1
# ESC1's Halo class at c = c200(M) equals LFL1's halo_V
hv = max(abs(math.sqrt(Halo(M, 1.0, v).g(r) * r) / float(L.halo_V(D, M, v, np.array([r]))[0]) - 1) for M in L.MASSES for v in VARS5 for r in (5.0, 8.122, 20.0, 27.0, 50.0))
c5a = n == 36 and k1 <= 1e-9 and hv <= 1e-12
X0 = {}
for ft in FOOTS:
    o = Outer(ft, 6.681e10); X0[ft] = dict(R3=o.R3, rta=o.rta, rcap=o.rcap, X=o.X)
c5b = all(abs(X0[f]["R3"] - 99.5) <= 1.0 and abs(X0[f]["rta"] - 1341) <= 1.0 for f in FOOTS)
good = c5a and c5b; ok &= good
P(f"C5 copies: LFL1 K1 through ESC1's import {n} numbers, largest {k1:.1e}; ESC1's halo class vs LFL1's halo_V {hv:.1e}; "
  f"XJ1 layout at M_b 6.681e10: R_3 {X0['canonical']['R3']:.1f} / {X0['alt']['R3']:.1f} kpc, r_ta {X0['canonical']['rta']:.1f} / {X0['alt']['rta']:.1f} kpc "
  f"(xj1_mw.out: 99, 1341) -> {'PASS' if good else 'FAIL'}")
RES["C5_copies"] = dict(K1_max=k1, K1_n=n, halo_class_vs_halo_V=hv, xj1=X0, pass_=good)

# ================================================================== Q1: build the models
P("\n== Q1: escape speeds (km/s); b = boundary; v_esc(R; b)^2 = 2 [Phi(b) - Phi(R)] ==")
FB = {ft: {v: FormB(ft, v) for v in VARS5} for ft in FOOTS}
FBV = {ft: {**{v: FormB(ft, v) for v in ("B2_6.0e10", "B2b_7.3e10", "B3_short_disc_2.15")},
            **{"RMphi " + v: FormB(ft, v, model="RMphi") for v in VARS5},
            **{"pre-rule-6 cap " + v: FormB(ft, v, outer_mode="cap") for v in VARS5}} for ft in FOOTS}
CF = [10 ** -0.11, 1.0, 10 ** 0.11]
HL = {(M, cf, v): Halo(M, cf, v) for M in L.MASSES for cf in CF for v in VARS5}
HLU = {(M, v): Halo(M, 1.0, v, contract=False) for M in L.MASSES for v in VARS5}
for ft in FOOTS:
    j = [FB[ft][v].jump60() for v in VARS5]
    P(f"  [{ft}] form B at 60 kpc: sealed V {j[2][0]:.1f}, outer mass V {j[2][1]:.1f} km/s (s = 1); jump over the band "
      + ", ".join(f"{b / a - 1:+.2%}" for a, b in j) + f"; r_ta {FB[ft]['B1_s1'].out.rta:.0f} kpc (band {min(FB[ft][v].out.rta for v in VARS5):.0f}-{max(FB[ft][v].out.rta for v in VARS5):.0f}), R_3 {FB[ft]['B1_s1'].out.R3:.1f} kpc")
RES["jump60"] = {ft: [FB[ft][v].jump60() for v in VARS5] for ft in FOOTS}


RTA_B = {ft: {v: FB[ft][v].out.rta for v in VARS5} for ft in FOOTS}
BNAMES = ["300 kpc", "460 kpc", "800 kpc", "r_ta", "infinity"]


def phi_nodes(m, nodes, top_inf, path=integ):
    """Phi(r) - Phi(inf) at each node (ascending), via segment integrals between nodes plus the tail."""
    nodes = sorted(set(nodes)); seg = [path(m, a, b) for a, b in zip(nodes[:-1], nodes[1:])]
    tail = path(m, nodes[-1], top_inf) + m.Gt() * m.Mtail(top_inf) / top_inf if top_inf > nodes[-1] else m.Gt() * m.Mtail(nodes[-1]) / nodes[-1]
    phi = {}; acc = -tail
    phi[nodes[-1]] = acc
    for i in range(len(nodes) - 2, -1, -1):
        acc -= seg[i]; phi[nodes[i]] = acc
    return phi


RS = sorted(set(R0SET + [r for _, r in RADII] + [60.0]))


def all_v(m, ft, var, path=integ):
    rta = m.out.rta if isinstance(m, FormB) else RTA_B[ft][var]        # the halo is read at form B's r_ta of the same s
    bset = {"300 kpc": 300.0, "460 kpc": 460.0, "800 kpc": 800.0, "r_ta": rta}
    top = max(m.edge, 1e4) if isinstance(m, FormB) else RBIG
    phi = phi_nodes(m, RS + list(bset.values()), top, path)
    out = {}
    for bn in BNAMES:
        ph_b = 0.0 if bn == "infinity" else phi[bset[bn]]
        out[bn] = {r: math.copysign(math.sqrt(abs(2 * (ph_b - phi[r]))), ph_b - phi[r]) for r in RS}
    return out, phi


T1 = time.time()
VB = {ft: {v: all_v(FB[ft][v], ft, v)[0] for v in VARS5} for ft in FOOTS}
VBV = {ft: {k: all_v(m, ft, m.var)[0] for k, m in FBV[ft].items()} for ft in FOOTS}
VL = {}
for ft in FOOTS:                                              # the halo is footing-independent except r_ta (form B's, per footing)
    VL[ft] = {k: all_v(m, ft, k[2])[0] for k, m in HL.items()}
VLU = {ft: {k: all_v(m, ft, k[1])[0] for k, m in HLU.items()} for ft in FOOTS}
P(f"  potentials computed ({time.time() - T1:.0f} s)")


def band(V, bn, R):
    Rs = R0SET if R == "R0" else [R]
    vals = [V[k][bn][r] for k in V for r in Rs]
    return min(vals), max(vals)


Q1 = {}
for ft in FOOTS:
    Q1[ft] = {}
    P(f"\n  [{ft}] radius | boundary | form B central (s = 1, R0 8.122) [census band] {{variant envelope}} | predicted halo central (1.17e12, c(M), s = 1) [band] {{uncontracted}}")
    for rn, R in [("Sun (R0 set)", "R0")] + [(n, r) for n, r in RADII if n != "R0 8.122"]:
        Rc = 8.122 if R == "R0" else R
        for bn in BNAMES:
            fc = VB[ft]["B1_s1"][bn][Rc]; fb = band(VB[ft], bn, R); fvb = band(VBV[ft], bn, R)
            lc = VL[ft][(1.17e12, 1.0, "B1_s1")][bn][Rc]; lb = band(VL[ft], bn, R); lu = band(VLU[ft], bn, R)
            Q1[ft][f"{rn}|{bn}"] = dict(formB_central=fc, formB_band=fb, formB_variant_env=(min(fb[0], fvb[0]), max(fb[1], fvb[1])),
                                         halo_central=lc, halo_band=lb, halo_uncontracted_band=lu)
            P(f"  [{ft}] {rn:13s} | {bn:8s} | {fc:6.1f} [{fb[0]:6.1f}, {fb[1]:6.1f}] {{{min(fb[0], fvb[0]):6.1f}, {max(fb[1], fvb[1]):6.1f}}} | "
              f"{lc:6.1f} [{lb[0]:6.1f}, {lb[1]:6.1f}] {{{lu[0]:6.1f}, {lu[1]:6.1f}}}")
RES["Q1"] = Q1
# form B's adopted outer mass against MW24's model from 30 kpc
for ft in FOOTS:
    m = FB[ft]["B1_s1"]; ph = all_v(m, ft, "B1_s1")[1]
    P(f"  [{ft}] information: the adopted form (rule 6, CFG553 M_b {MBG['B1_s1']:.4e}) from 30 kpc to 300 / 460 / infinity: "
      + " / ".join(f"{math.sqrt(2 * ((0 if b is None else ph[b]) - ph[30.0])):.0f}" for b in (300.0, 460.0, None)) + f" km/s (MW24, pre-rule-6 model: {MW24[ft]})")

# ================================================================== Q2: the boundary-free part
P("\n== Q2: boundary-free differences v_esc(R1)^2 - v_esc(R2)^2 = 2 integral V^2/R dR, (km/s)^2 ==")
Q2 = {}
for ft in FOOTS:
    Q2[ft] = {}
    for (r1, r2) in ((8.122, 30.0), (8.122, 60.0), (30.0, 60.0)):
        fb = [VB[ft][v]["infinity"][r1] ** 2 - VB[ft][v]["infinity"][r2] ** 2 for v in VARS5]
        lb = [VL[ft][k]["infinity"][r1] ** 2 - VL[ft][k]["infinity"][r2] ** 2 for k in VL[ft]]
        Q2[ft][f"{r1}-{r2}"] = dict(formB=(min(fb), max(fb)), halo=(min(lb), max(lb)))
        P(f"  [{ft}] {r1:g}-{r2:g} kpc: form B [{min(fb):.0f}, {max(fb):.0f}]; predicted halo [{min(lb):.0f}, {max(lb):.0f}] (km/s)^2")
    for bn in BNAMES:
        sh_f = [VB[ft][v][bn][60.0] ** 2 / VB[ft][v][bn][8.122] ** 2 for v in VARS5]
        sh_l = [VL[ft][k][bn][60.0] ** 2 / VL[ft][k][bn][8.122] ** 2 for k in VL[ft]]
        Q2[ft][f"share_beyond_60|{bn}"] = dict(formB=(min(sh_f), max(sh_f)), halo=(min(sh_l), max(sh_l)))
        P(f"  [{ft}] share of v_esc(R0; {bn})^2 set beyond 60 kpc (the new information): form B {min(sh_f):.1%}-{max(sh_f):.1%}; halo {min(sh_l):.1%}-{max(sh_l):.1%}")
RES["Q2"] = Q2

# ================================================================== checks C3, C4
P("\n== Checks C3, C4 ==")
mv = {}
for ft in FOOTS:
    mm = all_v(FormB(ft, "B1_s1", mutant=True), ft, "B1_s1")[0]
    mv[ft] = {bn: (VB[ft]["B1_s1"][bn][8.122], mm[bn][8.122]) for bn in BNAMES}
c3 = all(abs(b / a - 1) > 0.01 for ft in FOOTS for a, b in mv[ft].values()); ok &= c3
P("C3 mutant (cold contribution flipped): v_esc(R0) " + "; ".join(f"[{ft}] " + ", ".join(f"{bn} {a:.0f} -> {b:.0f}" for bn, (a, b) in mv[ft].items()) for ft in FOOTS)
  + f" -> {'PASS (moves)' if c3 else 'FAIL'}")
RES["C3_mutant"] = dict(values=mv, pass_=c3)
# C4: second quadrature on the central members, and the analytic NFW
c4w = 0.0
for ft in FOOTS:
    for m, var in ((FB[ft]["B1_s1"], "B1_s1"), (HL[(1.17e12, 1.0, "B1_s1")], "B1_s1"), (HL[(0.85e12, 10 ** -0.11, "B1_s-")], "B1_s-")):
        a = all_v(m, ft, var)[0]; b = all_v(m, ft, var, path=integ_trap)[0]
        c4w = max(c4w, max(abs(b[bn][r] / a[bn][r] - 1) for bn in BNAMES for r in (8.122, 30.0)))
hu = HLU[(1.17e12, "B1_s1")]; mtot = math.log(1 + hu.c) - hu.c / (1 + hu.c); nfw_dev = 0.0
Mb_out = float(hu.Mb(np.array([100.0]))[0])
for r in (60.0, 300.0, 1341.0):
    num = integ(hu, r, RBIG) + G_L * hu.Mtail(RBIG) / RBIG
    ana = G_L * L.MASSES[2] / mtot * math.log(1 + r / hu.rs) / r + G_L * Mb_out / r
    nfw_dev = max(nfw_dev, abs(num / ana - 1))
c4 = c4w <= 2e-3 and nfw_dev <= 1e-3; ok &= c4
P(f"C4 second path: trapezoid on a log grid vs adaptive quad, largest deviation {c4w:.1e} (line 2e-3); uncontracted NFW + point baryons vs analytic potential at 60 / 300 / 1341 kpc {nfw_dev:.1e} (line 1e-3) -> {'PASS' if c4 else 'FAIL'}")
RES["C4_second_path"] = dict(quad_vs_trap=c4w, nfw_analytic=nfw_dev, pass_=c4)

# ================================================================== Q3 part 1: the forecast rule and the words
P("\n== Q3: forecast at the Sun (R0 set in both bands) ==")
Q3 = {}
for ft in FOOTS:
    Q3[ft] = {}
    for bn in BNAMES:
        F = band(VB[ft], bn, "R0"); Lb = band(VL[ft], bn, "R0")
        gap = max(0.0, Lb[0] - F[1], F[0] - Lb[1]); sreq = gap / 3; floor = 0.02 * VB[ft]["B1_s1"][bn][8.122]
        reach = gap > 0 and sreq >= floor
        Q3[ft][bn] = dict(F=F, L=Lb, gap=gap, sigma_req=sreq, floor=floor, separable=reach,
                          side=("form B above" if F[0] > Lb[1] else "form B below" if F[1] < Lb[0] else "overlap"))
        P(f"  [{ft}] {bn:8s}: form B [{F[0]:.1f}, {F[1]:.1f}], halo [{Lb[0]:.1f}, {Lb[1]:.1f}] -> gap {gap:.1f} km/s ({Q3[ft][bn]['side']}), "
          f"sigma_req {sreq:.1f} km/s, floor {floor:.1f} -> {'separates, reachable' if reach else ('separates, below the floor' if gap > 0 else 'bands overlap')}"
          + ("" if bn in ("r_ta", "infinity") else "  (no word)"))
RES["Q3_forecast"] = Q3

# ================================================================== Q3 part 2: tail Monte Carlo
P("\n== Q3: tail Monte Carlo, f(v) ~ (v_esc - v)^k on [v_cut, v_esc], v_cut 300, truth 550 km/s ==")
rng = np.random.default_rng(20261203)
VCUT, VT = 300.0, 550.0
KG = np.arange(0.1, 10.0001, 0.05)
NS_ = [30, 100, 300, 1000, 3000, 10000]; KT = [1.0, 2.5, 4.0]; NREAL = 300
PRI = ["fixed", "gauss 0.5", "gauss 1.0", "flat 0.1-10"]


def vfix(v, k):
    """v_esc maximising the likelihood at fixed k, vectorised over an array of k (log-bisection on u = v_esc - max v)."""
    k = np.atleast_1d(k).astype(float); vmax = v.max(); N = len(v)
    lo = np.full(k.shape, math.log(1e-6)); hi = np.full(k.shape, math.log(1e5))
    def h(lu):
        V = vmax + np.exp(lu)
        s1 = (1.0 / (V[:, None] - v[None, :])).sum(1)
        return k * s1 - N * (k + 1) / (V - VCUT)
    for _ in range(60):
        mid = 0.5 * (lo + hi); hm = h(mid)
        pos = hm > 0; lo = np.where(pos, mid, lo); hi = np.where(pos, hi, mid)
    return vmax + np.exp(0.5 * (lo + hi))


def profile_logL(v, k, V):
    N = len(v)
    return N * np.log(k + 1) + k * np.log(V[:, None] - v[None, :]).sum(1) - N * (k + 1) * np.log(V - VCUT)


MC = {}
c6 = None
for kt in KT:
    for N in NS_:
        est = {p: [] for p in PRI}
        nre = NREAL if N <= 3000 else 150
        for _ in range(nre):
            v = VT - (VT - VCUT) * rng.random(N) ** (1.0 / (kt + 1))
            Vg = vfix(v, KG); ll = profile_logL(v, KG, Vg)
            est["fixed"].append(float(vfix(v, np.array([kt]))[0]))
            for p, lp in (("gauss 0.5", -0.5 * ((KG - kt) / 0.5) ** 2), ("gauss 1.0", -0.5 * ((KG - kt) / 1.0) ** 2), ("flat 0.1-10", 0.0 * KG)):
                est[p].append(float(Vg[np.argmax(ll + lp)]))
        for p in PRI:
            e = np.array(est[p]); q16, q50, q84 = np.percentile(e, [16, 50, 84])
            MC[f"k{kt}|N{N}|{p}"] = dict(sigma=(q84 - q16) / 2, median=q50, n_real=nre)
        P(f"  k_true {kt}, N_tail {N:5d}: sigma(v_esc) " + ", ".join(f"{p} {MC[f'k{kt}|N{N}|{p}']['sigma']:.1f}" for p in PRI)
          + f" km/s (median fixed-k {MC[f'k{kt}|N{N}|fixed']['median']:.1f})")
        if N == 10000:
            dv = abs(MC[f"k{kt}|N{N}|fixed"]["median"] / VT - 1); c6 = dv if c6 is None else max(c6, dv)
good = c6 <= 0.01; ok &= good
P(f"C6 Monte Carlo sanity: k fixed, N 10000, median within {c6:.2%} of the truth -> {'PASS' if good else 'FAIL'}")
RES["MC"] = MC; RES["C6_mc"] = dict(max_rel=c6, pass_=good)


def n_needed(sig, kt, p):
    xs = np.array(NS_, float); ys = np.array([MC[f"k{kt}|N{N}|{p}"]["sigma"] for N in NS_])
    if sig >= ys[0]:
        return float(xs[0]), "at or below 30"
    if sig < ys[-1]:
        sl = np.polyfit(np.log(xs[-2:]), np.log(ys[-2:]), 1)[0]
        return float(xs[-1] * (sig / ys[-1]) ** (1 / sl)), "extrapolated beyond 10,000"
    return float(math.exp(np.interp(-math.log(sig), -np.log(ys), np.log(xs)))), "interpolated"


P("\n  tail stars needed for sigma_req at the Sun (truth scan; priors as above):")
NEED = {}
for ft in FOOTS:
    for bn in BNAMES:
        s = Q3[ft][bn]["sigma_req"]
        if s <= 0:
            NEED[f"{ft}|{bn}"] = "bands overlap"; P(f"  [{ft}] {bn:8s}: bands overlap, no error separates them"); continue
        row = {f"k{kt}|{p}": n_needed(s, kt, p) for kt in KT for p in ("fixed", "gauss 1.0", "flat 0.1-10")}
        NEED[f"{ft}|{bn}"] = row
        P(f"  [{ft}] {bn:8s}: sigma_req {s:.1f} km/s -> " + "; ".join(f"k {kt}: fixed {row[f'k{kt}|fixed'][0]:.0f}, gauss 1.0 {row[f'k{kt}|gauss 1.0'][0]:.0f}, flat {row[f'k{kt}|flat 0.1-10'][0]:.0f}" for kt in KT))
RES["N_needed"] = NEED
P("  counts on disk (MWD1 products/PRODUCTS_SCAN.md): DR4 valid RVs 84,672,577; DR3 33,812,183; MWD1's red-giant |b| < 15 COUNT 24,615,914;"
  " about 100 bytes per row uncompressed. The number of DR4 stars above a Galactocentric 300 km/s: NOT ON DISK.")

# ================================================================== words
P("\n== Words (rule-allowed conventions r_ta and infinity) ==")
WORD = {}
for ft in FOOTS:
    a, b = Q3[ft]["r_ta"]["separable"], Q3[ft]["infinity"]["separable"]
    w = "SEPARABLE" if a and b else ("SEPARABLE ONLY UNDER A CONVENTION (r_ta)" if a else "SEPARABLE ONLY UNDER A CONVENTION (infinity)" if b else "NOT SEPARABLE")
    WORD[ft] = w if ok else "NO WORD"
RES["all_checks_pass"] = bool(ok); RES["word"] = WORD
for ft in FOOTS:
    P(f"  [{ft}] {WORD[ft]}")
P(f"checks: {'ALL PASS' if ok else 'A CHECK FAILED -> NO WORD'}; run time {time.time() - T0:.0f} s")
P("Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")


def _j(o):
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, float) and math.isinf(o): return "inf"
    return str(o)


json.dump(RES, open(os.path.join(HERE, "esc1.json"), "w"), indent=1, default=_j)
open(os.path.join(HERE, "esc1.out"), "w").write("\n".join(OUT) + "\n")
