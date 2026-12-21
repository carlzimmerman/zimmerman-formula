#!/usr/bin/env python3
"""SHO25: can a screen on two variables pass G1, G2, G6 and G10 together?  (CANDIDATES.md, CANDIDATES_R2.md)
    python3 -B sho25.py          -> sho25.out
    python3 -B sho25.py MUTATE   -> sho25_MUTATE.out  (the environment key is switched off: l_hi = l_lo; Pal 4 must fail)
Information only. Footings never pooled. kappa = 1/2 FITTED. No kappa is computed here."""
import os, sys, json, math, csv, glob, io, contextlib, time, resource
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import erf
from scipy.optimize import linprog, brentq
np.seterr(all="ignore")
T0 = time.time()
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"; TAG = "_MUTATE" if MUT else ""
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
rel = lambda p: os.path.join(REPO, p)
OUT, FAILS = [], []
def P(s=""): print(f"{time.time() - T0:6.0f}s " + str(s) if os.environ.get("SHO25_T") else s, flush=True); OUT.append(str(s))
def check(name, ok, msg):
    P(f"{'PASS' if ok else 'FAIL'} {name}: {msg}")
    if not ok: FAILS.append(name)
FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G, MS, AU, PC, KPC, C = 6.6743e-11, 1.98892e30, 1.495978707e11, 3.0856775814913673e16, 3.0856775814913673e19, 2.99792458e8
KAU = 1e3 * AU; PARK = 5.2e-27; HEES = 9.0e-27
GEXT_G1, GPRI, GCAS = 1.778e-10, 1.9e-10, 2.32e-10       # gate text; binaries; the record's own Q2 field
PLAN = {"Earth": (1.0, 8.6e-15), "Mars": (1.524, 1.40e-15), "Saturn": (9.58, 6.9e-15)}
LLO = {"canonical": 6.978, "alt": 7.234}                  # kAU, lengths on the record's own grid (SFA1 A1); alt changed from 6.978, see DEPARTURES D1
LHI_PC = 30.0                                             # pc; the grid below shows the range
XC = 0.12; LC = 1.0 * KPC
LHI = {f: (LLO[f] * KAU / PC if MUT else LHI_PC) for f in FOOT}
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / np.maximum(y, 1e-300))
eta_of = lambda g, a0: (g / a0) ** 2 / (1 + g / a0)        # Newtonian field (in a0) whose law field is g
lam = lambda y: -(1 / y) / (2 * math.sqrt(0.25 + 1 / y))   # y nu'(y)
P(f"SHO25{' MUTATE (l_hi = l_lo: no environment key)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2 FITTED")

# =========================================================================================== 1. geometry
P("\n== 1. Which pairs of variables separate the sets")
Ga, Msa, AUa, PCa, KPCa = 6.674e-11, 1.989e30, 1.495978707e11, 3.0857e16, 3.0857e19       # ALT1's constants
ALT = json.load(open(rel("closure_2026_12_08/ALT1_screen_alternation_g2_g6/alt1.json")))
lg = np.log10
def box(r, M, n=25):
    R, MM = np.meshgrid(np.linspace(lg(r[0]), lg(r[1]), n), np.linspace(lg(M[0]), lg(M[1]), n)); return np.column_stack([R.ravel(), MM.ravel()])
def dwarfs():
    out = []
    for d in csv.DictReader(open(rel("real_research/data/dsph/mcconnachie2012_dsph.csv"))):
        if not d["e_sigma*"] or float(d["VMag"]) > -8 or d["Name"].startswith(("M32", "NGC", "Sagittarius")): continue
        L = 10 ** (-0.4 * (float(d["VMag"]) - 4.83)); H = float(d["M.HI"]) * 1e6 if d["M.HI"] else 0.0
        out.append((d["Name"], lg(float(d["R2"]) * PCa), lg((2 * L + 1.33 * H) * Msa), lg((3 * L + 1.33 * H) * Msa)))
    return out
DW = dwarfs()
def sparc(a0):
    tab = {ln.split()[0] for ln in open(rel("real_research/data/SPARC_Lelli2016c.mrt")) if len(ln.split()) >= 18 and ln.split()[1].isdigit()}
    out = []
    for fn in sorted(glob.glob(rel("real_research/data/sparc_data/*_rotmod.dat"))):
        nm = os.path.basename(fn).replace("_rotmod.dat", ""); d = np.genfromtxt(fn, comments="#")
        if d.ndim != 2 or len(d) < 3 or nm not in tab: continue
        R, Vo, eV, Vg, Vd, Vb = (d[:, j] for j in range(6)); B = Vg * np.abs(Vg) + 0.5 * Vd * np.abs(Vd) + 0.7 * Vb * np.abs(Vb)
        q = (R > 0) & (Vo > 0) & (eV > 0) & (eV / np.maximum(Vo, 1e-9) < 0.1) & (B > 0)
        if q.sum() < 3: continue
        out.append((nm, R[q] * KPCa, B[q] * 1e6 / (R[q] * KPCa), Vo[q]))
    return out
sys.path.insert(0, rel("deepseek_push/AGENTS_2026_12_09_WAVE2/G10C_KEY"))
with contextlib.redirect_stdout(io.StringIO()): import keydata as KD
HUD = [(h["name"], lg(h["Rout"] * KPCa), lg((h["Mstar"] + h["Mgas"]) * Msa)) for h in KD.load_huds()]
INT = {"size": (1, 0, 0), "mass": (0, 1, 0), "density/tide/orbit time": (-3, 1, 0), "internal field": (-2, 1, lg(Ga)), "potential": (-1, 1, lg(Ga))}
GEO = {}
FREE = (-14.0, math.log10(3e-10))                          # an unknown external field may be anything in here (log10 m/s^2)
for f in FOOT:
    a0 = A0[f]; b = ALT["footings"][f]["bands"]
    SS = box(b["SS"]["size"], (Msa * 0.999, Msa * 1.001)); WB = box(b["WB"]["size"], b["WB"]["mass"]); P4 = box(b["P4"]["size"], b["P4"]["mass"])
    dw = np.vstack([box((10 ** r, 10 ** r), (10 ** m1, 10 ** m2), 5) for _, r, m1, m2 in DW]); dwn = np.repeat([d[0] for d in DW], 25)
    sp, spn = [], []
    for nm, R, g, _ in sparc(a0):
        for Ri, gi in zip(R, g):
            if gi < a0: sp.append((lg(Ri), lg(gi * Ri ** 2 / Ga))); spn.append(nm)
    sp = np.array(sp); hud = np.array([(h[1], h[2]) for h in HUD])
    # external field ranges, log10: Sun and binaries at the Galactic field; Pal 4 from ALT1's total-field band and x_e
    gr = b["P4"]["g_ratio"]; gi = b["P4"]["g_int"]; ge4 = (lg(gi[0] / gr[0]), lg(gi[1] / gr[1])); ge4 = (min(ge4), max(ge4)); gs = lg(1.9e-10)
    S = [("Solar System", SS, (gs, gs)), ("Pal 4", P4, ge4)]
    ON = [("binaries", WB, (gs, gs)), ("dwarfs", dw, FREE), ("SPARC", sp, FREE)]
    P(f"\n[{f}] SPARC points with g_bar < a0: {len(sp)}; dwarfs {len(DW)}; ultra-diffuse galaxies {len(hud)}; Pal 4 external field log10 {ge4[0]:.2f} to {ge4[1]:.2f}, Galaxy at the Sun {gs:.2f}")
    # straight boundary in the (size, mass) plane = straight boundary in EVERY pair of internal power-law variables
    def straight(Slist, Olist):
        A = np.vstack(Slist); B = np.vstack(Olist); Aub = np.vstack([np.column_stack([-A, np.ones(len(A))]), np.column_stack([B, -np.ones(len(B))])])
        r = linprog(np.zeros(3), A_ub=Aub, b_ub=-np.ones(len(Aub)), bounds=[(None, None)] * 3, method="highs"); return r.status == 0
    st = straight([SS, P4], [WB, dw, sp]); st_nogal = straight([SS, P4], [WB]); st_nopal = straight([SS], [WB, dw, sp])
    P(f"  straight boundary, any pair of internal variables: {'exists' if st else 'NONE'} (without galaxies {'exists' if st_nogal else 'none'}; without Pal 4 {'exists' if st_nopal else 'none'})")
    def val(X, ge, v, hi):
        if v in INT: p, q, c0 = INT[v]; return p * X[:, 0] + q * X[:, 1] + c0
        gi_ = lg(Ga) + X[:, 1] - 2 * X[:, 0]; e = np.full(len(X), ge[1] if hi else ge[0])
        if v == "external field": return e
        if v == "total field": return 0.5 * lg(10 ** (2 * gi_) + 10 ** (2 * e))
        if v == "field ratio": return gi_ - (np.full(len(X), ge[0] if hi else ge[1]))
    def monotone(pair, Slist, Olist):
        """orientations (s1, s2) with no obstruction: 'screened if s1 u and s2 v are both large enough' is a possible monotone boundary"""
        good, wit = [], {}
        for s1 in (1, -1):
            for s2 in (1, -1):
                w = None
                for an, A, ga in Slist:
                    # an ON point b obstructs if s1 u(b) >= s1 u(a) and s2 v(b) >= s2 v(a): adverse ends of the unknown ranges
                    ua, va = val(A, ga, pair[0], s1 < 0), val(A, ga, pair[1], s2 < 0)
                    for bn, B, gb in Olist:
                        ub, vb = val(B, gb, pair[0], s1 > 0), val(B, gb, pair[1], s2 > 0)
                        M = (s1 * (ub[:, None] - ua[None, :]) >= 0) & (s2 * (vb[:, None] - va[None, :]) >= 0)
                        if M.any() and w is None:
                            i, j = np.unravel_index(np.argmax(np.where(M, np.minimum(s1 * (ub[:, None] - ua[None, :]), s2 * (vb[:, None] - va[None, :])), -1)), M.shape)
                            w = (an, A[j].tolist(), bn, B[i].tolist())
                if w is None: good.append((s1, s2))
                else: wit[(s1, s2)] = w
        return good, wit
    names = list(INT) + ["external field", "total field", "field ratio"]; GEO[f] = {}
    sg = lambda s: "large" if s > 0 else "small"
    def exact(pair, s1, s2):
        """grid-free check of one free orientation. Two internal variables: max over the box of differences (ON minus screened) of min(s1 du, s2 dv), taken at the
        vertices and where the two are equal on an edge. With a field: every (screened set, ON set) block must be kept apart by the range of one variable alone"""
        if pair[0] in INT and pair[1] in INT:
            (p1, q1, _), (p2, q2, _) = INT[pair[0]], INT[pair[1]]; best = -1e9
            Bs = [(X_.min(0), X_.max(0)) for X_ in (WB,)] + [(dw[k:k + 25].min(0), dw[k:k + 25].max(0)) for k in range(0, len(dw), 25)] + [(x_, x_) for x_ in sp]
            for A in (SS, P4):
                a0_, a1_ = A.min(0), A.max(0)
                for b0_, b1_ in Bs:
                    lo, hi = b0_ - a1_, b1_ - a0_; pts = [(x_, y_) for x_ in (lo[0], hi[0]) for y_ in (lo[1], hi[1])]
                    k1, k2 = s1 * p1 - s2 * p2, s1 * q1 - s2 * q2                       # equality line k1 x + k2 y = 0
                    if k2: pts += [(x_, -k1 * x_ / k2) for x_ in (lo[0], hi[0]) if lo[1] <= -k1 * x_ / k2 <= hi[1]]
                    if k1: pts += [(-k2 * y_ / k1, y_) for y_ in (lo[1], hi[1]) if lo[0] <= -k2 * y_ / k1 <= hi[0]]
                    best = max(best, max(min(s1 * (p1 * x_ + q1 * y_), s2 * (p2 * x_ + q2 * y_)) for x_, y_ in pts))
            return best < 0
        for an, A, ga in S:
            for bn, B, gb in ON:
                sepd = False
                for v, s_ in zip(pair, (s1, s2)):
                    mx = lambda X_, g_, up: max(float(np.max(s_ * val(X_, g_, v, h))) for h in (False, True)) if up else min(float(np.min(s_ * val(X_, g_, v, h))) for h in (False, True))
                    sepd |= mx(B, gb, True) < mx(A, ga, False)                            # extremes sit at box corners for every variable used
                if not sepd: return False
        return True
    def line(u, v):
        """straight boundary in a plane that has the external field as one axis, unknown fields at both ends of their range"""
        pt = lambda sets: np.vstack([np.column_stack([val(X_, g_, u, h), val(X_, g_, v, h)]) for _, X_, g_ in sets for h in (False, True)])
        A, B = pt(S), pt(ON); Aub = np.vstack([np.column_stack([-A, np.ones(len(A))]), np.column_stack([B, -np.ones(len(B))])])
        return linprog(np.zeros(3), A_ub=Aub, b_ub=-np.ones(len(Aub)), bounds=[(None, None)] * 3, method="highs").status == 0
    NOG = [ON[0]]; EXV = ("external field", "total field", "field ratio")
    for i, u in enumerate(names):
        for v in names[i + 1:]:
            ex = u in EXV or v in EXV; good, wit = monotone((u, v), S, ON); gh, wh = monotone((u, v), S + [("ultra-diffuse", hud, FREE)], ON)
            firm = not ex or not monotone((u, v), S, NOG)[0]; ok = [exact((u, v), *o) for o in good]; GEO[f][(u, v)] = (good, wit, gh, wh, firm, all(ok))
            if good:
                P(f"  {u:24s} + {v:24s}: SEPARATES, screened where " + " or ".join(f"{u} {sg(a)} and {v} {sg(c)}" for a, c in good) + f" ({'exact' if all(ok) else 'on the grid only'})"
                  + (f"; straight line {'exists' if line(u, v) else 'none'}" if "external field" in (u, v) else "; straight line none" if not ex else "")
                  + f"; with the ultra-diffuse galaxies {'still separates' if gh else 'none' if not ex else 'only if their external fields happen to lie apart from the spirals (not measured here)'}")
            else: P(f"  {u:24s} + {v:24s}: no monotone boundary" + ("" if firm else " unless the unknown external fields of the galaxies help"))
    GEO[f]["straight"] = st; GEO[f]["sets"] = (SS, P4, WB, dw, sp, hud)
sep = {f: sorted(k for k, v in GEO[f].items() if isinstance(k, tuple) and v[0]) for f in FOOT}
sepH = {f: sorted(k for k, v in GEO[f].items() if isinstance(k, tuple) and v[2]) for f in FOOT}
check("geometry_straight", not any(GEO[f]["straight"] for f in FOOT), "no straight line in any pair of internal variables separates the sets, on either footing")
check("geometry_same", sep["canonical"] == sep["alt"], f"the same {len(sep['alt'])} pairs separate on both footings: " + "; ".join(" + ".join(k) for k in sep["alt"]))
check("geometry_exact", all(v[5] for f in FOOT for k, v in GEO[f].items() if isinstance(k, tuple) and v[0]), "every separating pair confirmed without the grid")
P("pairs that still separate when the 105 ultra-diffuse galaxies must be screened: " + "; ".join(f"[{f}] " + (", ".join(' + '.join(k) for k in sepH[f]) or "none") for f in FOOT))

# =========================================================================================== 2. own solver
P("\n== 2. Model A: the filter whose length depends on the smoothed Newtonian field")
def h_env(X): return np.exp(-(np.asarray(X, float) / XC) ** 2)
def ell2(X, f, lhi=None): llo = LLO[f] * KAU; lhi = LHI[f] * PC if lhi is None else lhi; return llo ** 2 + (lhi ** 2 - llo ** 2) * h_env(X)
MU, WMU = np.polynomial.legendre.leggauss(96); ST = np.sqrt(1 - MU ** 2)
def mG(t):
    t = np.asarray(t, float); return np.where(t < 1e-2, math.sqrt(2 / math.pi) * (t ** 3 / 3 - t ** 5 / 10), erf(t / math.sqrt(2)) - math.sqrt(2 / math.pi) * t * np.exp(-t * t / 2))
def flux(x, mass, eta):
    """F = (nu - 1) g minus its value far away; g = -mass/x^2 r + eta z, units a0; returns F_r, F_theta on (x, mu)"""
    gr = -(mass / x ** 2)[:, None] + eta * MU[None, :]; gt = -eta * ST[None, :] * np.ones_like(gr); n = nu(np.hypot(gr, gt)); ne = float(nu(eta)) if eta > 0 else 1.0
    return (n - 1) * gr - (ne - 1) * eta * MU[None, :], (n - 1) * gt + (ne - 1) * eta * ST[None, :]
def shells(r, a, xi):
    r, a = r[:, None], a[None, :]; s = math.sqrt(2) * xi
    return 0.5 * (erf((r - a) / s) + erf((r + a) / s)) - xi / (a * math.sqrt(2 * math.pi)) * (np.exp(-(r - a) ** 2 / (2 * xi * xi)) - np.exp(-(r + a) ** 2 / (2 * xi * xi)))
def smooth_mass(x, m, xi, xo=None):
    """enclosed mass at xo of the Gaussian-smoothed spherical mass whose enclosed mass is m(x)"""
    xo = x if xo is None else xo; am = np.sqrt(x[1:] * x[:-1]); return m[0] * mG(xo / xi) + shells(xo, am, xi) @ np.diff(m)
def center(x, Fr, Ft, xi):
    """trace and zz of the second derivatives at the origin of the smoothed phantom potential, by direct integration against the kernel"""
    t = x / xi; Gk = (2 * math.pi * xi * xi) ** -1.5 * np.exp(-t * t / 2); p = np.where(t < 1e-2, (2 * math.pi * xi * xi) ** -1.5 * (1 / 3 - t * t / 10), mG(t) / (4 * math.pi * x ** 3))
    B = np.where(t < 1e-2, -(2 * math.pi * xi * xi) ** -1.5 * t * t / 5, Gk - 3 * p); dG = -x / xi ** 2 * Gk; dA = B / x; dB = dG - 3 * B / x
    vol = 2 * math.pi * x ** 3; du = math.log(x[1] / x[0])
    tr = np.sum((Fr @ WMU) * dG * vol) * du
    zz = np.sum(((Fr * (dA[:, None] + dB[:, None] * MU[None, :] ** 2) + Ft * (-2 * B / x)[:, None] * MU[None, :] * ST[None, :]) @ WMU) * vol) * du
    return tr, zz
X = np.geomspace(1e-5, 1e5, 2001)
def sun(f, gext, lkau):
    a0 = A0[f]; rM = math.sqrt(G * MS / a0); xi = lkau * KAU / rM; Fr, Ft = flux(X, mG(X / xi), eta_of(gext, a0)); tr, zz = center(X, Fr, Ft, xi)
    Q2 = 1.5 * abs(zz - tr / 3) * a0 / rM; return Q2 / PARK, {k: abs(tr) / 3 * (r * AU / rM) * a0 / line for k, (r, line) in PLAN.items()}
REC = {"canonical": (0.262, 0.681), "alt": (0.307, 0.832)}; G1 = {}
for f in FOOT:
    q, pl = sun(f, GCAS, 6.978); Xs = eta_of(GEXT_G1, A0[f]); l_eff = math.sqrt(float(ell2(Xs, f))) / KAU; q2, pl2 = sun(f, GEXT_G1, l_eff); G1[f] = (q2, pl2, l_eff)
    check(f"solver_{f}", abs(q / REC[f][0] - 1) < 0.01 and abs(pl["Saturn"] / REC[f][1] - 1) < 0.01, f"own integral at 6.978 kAU and 2.32e-10: Q2 {q:.3f} x Park, Saturn {pl['Saturn']:.3f} (record {REC[f][0]}, {REC[f][1]})")
    P(f"[{f}] key at the Sun X = {Xs:.3f}, length there {l_eff:.6f} kAU. At the gate's field 1.778e-10: Q2 / Park = {q2:.3f}; Earth {pl2['Earth']:.3f}, Mars {pl2['Mars']:.3f}, Saturn {pl2['Saturn']:.3f} of their lines")
    row = [(l, *sun(f, GEXT_G1, l)) for l in (6.494, 6.612, 6.732, 6.854, 6.978, 7.105, 7.234, 7.365, 7.499)]
    P(f"   Saturn over its line at the gate's field, by length (kAU): " + ", ".join(f"{l:.3f}: {p_['Saturn']:.3f}" for l, _, p_ in row))
    check(f"G1_{f}", q2 <= 1, f"Q2 {q2 * PARK:.2e} s^-2 (line 5.2e-27)")
    check(f"G3_{f}", max(pl2.values()) <= 1, f"worst planet {max(pl2.values()):.3f} of its line")

# binaries: the boost as a function of separation, compared with the record's table maker (cw1 solver), and the length's own shift
P("\nBinaries (G2). The record's pooled estimator needs about 3 GB, over this lane's limit. The model has the same length near the Sun, so what is checked is that")
P("the boost per pair is the record's: own solver against the record's solver, and the shift of the length from the key.")
SRC = open(rel("cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py")).read()
G2REC = {"canonical": dict(chi2=12.404, S4=1.1631, EXT=1.1670, band=(1.1614, 1.1814)), "alt": dict(chi2=13.279, S4=1.2194, EXT=1.1972, band=(1.1917, 1.2267))}
from scipy.interpolate import CubicSpline
i0 = SRC.index("# ---------------- the solver ----------------"); i1 = SRC.index("\n# ----------------", i0 + 60)
nsc = dict(np=np, math=math, nu=nu, fsm=mG, CubicSpline=CubicSpline); exec(SRC[i0:i1], nsc)
class SWr(nsc["Solver"]):
    def __init__(s, eta, xi): s.x0 = xi; super().__init__(eta, "PQ", per_dec=100)
    def width(s, XX, M): return s.x0 * np.ones_like(XX * M)
def boost(f, M, sep, lkau, gext=GPRI):
    a0 = A0[f]; rM = math.sqrt(G * M * MS / a0); xi = lkau * KAU / rM; Fr, _ = flux(X, mG(X / xi), eta_of(gext, a0)); m = -X ** 2 * (Fr @ WMU) / 2
    return smooth_mass(X, m, xi, np.asarray(sep, float) * KAU / rM)
SEP = np.array([2, 5, 10, 20, 30.0]); G2 = {}
for f in FOOT:
    a0 = A0[f]; dmax = 0; tabl = []
    for M in (0.5, 1.0, 1.5, 2.5):
        own = boost(f, M, SEP, LLO[f]); rM = math.sqrt(G * M * MS / a0); xi = LLO[f] * KAU / rM; sv = SWr(eta_of(GPRI, a0), xi); mr = -sv.x ** 2 * sv.a[:, 0]
        rec = smooth_mass(sv.x, mr, xi, SEP * KAU / rM); dmax = max(dmax, float(np.max(np.abs(own - rec)))); tabl.append((M, own))
    Xb = eta_of(GPRI, a0); le = math.sqrt(float(ell2(Xb, f))) / KAU; dshift = max(float(np.max(np.abs(boost(f, M, SEP, le) - boost(f, M, SEP, LLO[f])))) for M in (0.5, 2.5))
    r = G2REC[f]; G2[f] = dict(own=tabl, dmax=dmax, dshift=dshift)
    P(f"[{f}] gravity ratio minus 1 at 2, 5, 10, 20, 30 kAU: " + "; ".join(f"{M} Msun " + " ".join(f"{v:.3f}" for v in o) for M, o in tabl[1:3]))
    check(f"G2_{f}", dmax < 1e-3 and dshift < 1e-3 and all(r["band"][0] <= r[k] <= r["band"][1] for k in ("S4", "EXT")),
          f"boost equals the record solver's to {dmax:.1e}, key shifts it by {dshift:.1e}; so the record's pooled gamma stands: {r['S4']} (4 populations), {r['EXT']} (16), band {r['band']}, bins chi2 {r['chi2']} (line 14.067)")

# the extra term from varying the key
P("\nExtra term from varying the key X (this is what broke the tide key in RGT1)")
def Qf(s): s = np.maximum(s, 1e-300); q = np.sqrt(s * s + 4 * s); return -s * s / 2 + (s + 2) / 2 * q - 2 * np.log((s + 2 + q) / 2)
def Istar(eta, xi):
    m = mG(X / xi); gr = -(m / X ** 2)[:, None] + eta * MU[None, :]; gt = -eta * ST[None, :] * np.ones_like(gr); s = np.hypot(gr, gt)
    d = Qf(s) - Qf(eta) - 2 * (float(nu(eta)) - 1) * eta * (-(m / X ** 2))[:, None] * MU[None, :]; ok = X < 1e3
    return float(np.sum(((d @ WMU) * 2 * math.pi * X ** 3)[ok]) * math.log(X[1] / X[0]))
for f in FOOT:
    a0 = A0[f]; rM = math.sqrt(G * MS / a0); eta = eta_of(GEXT_G1, a0); xi = LLO[f] * KAU / rM
    dI = (Istar(eta, xi * 1.02) - Istar(eta, xi / 1.02)) / (4 * math.log(1.02)); dE = MS * a0 * rM / (8 * math.pi) * dI      # dE*/d ln l^2, J
    Xg = np.linspace(1e-3, 3, 30000); dl = np.abs(np.gradient(np.log(ell2(Xg, f)), Xg)); at = float(np.interp(eta, Xg, dl)); worst = float(dl.max())
    def terms(slope, Lc): p = abs(dE) * slope / a0; return G * p * 0.266 / Lc ** 3, G * p / Lc ** 4 / PARK
    a1, q1 = terms(at, LC); a2, q2 = terms(max(worst, 1.0), LC); need = (G * abs(dE) * max(worst, 1.0) / a0 / (0.1 * PARK)) ** 0.25
    P(f"[{f}] dE*/d ln l^2 = {dE / MS:.3e} J/kg; slope d ln l^2/dX at the Sun {at:.1e}, largest anywhere {worst:.0f}. Pull {a1:.1e} m/s^2 and Q2 {q1:.1e} x Park at the Sun; "
      f"with the largest slope {a2:.1e} and {q2:.1e} x Park. Smoothing needed to keep it under 0.1 x Park at the largest slope: L_c > {need / PC:.2f} pc")
    check(f"key_term_{f}", q2 < 0.01, "the varied key adds less than 1 per cent of the Cassini line, even at the steepest part of the switch")
P(f"Range of X_c: length at the Sun must move by less than 0.1 per cent and the switch at Pal 4 must be at least 90 per cent open")
for f in FOOT:
    Xs = eta_of(GEXT_G1, A0[f]); hi = Xs / math.sqrt(math.log((LHI[f] * PC / (LLO[f] * KAU)) ** 2 / 2e-3)) if not MUT else float("nan")
    b = ALT["footings"][f]["bands"]["P4"]; ge = [b["g_int"][0] / b["g_ratio"][0], b["g_int"][1] / b["g_ratio"][1]]
    Xp = eta_of(max(ge), A0[f]); lo = Xp / math.sqrt(-math.log(0.9)); P(f"[{f}] X at Pal 4 at most {Xp:.4f}, at the Sun {Xs:.3f}: X_c between {lo:.3f} and {hi:.3f} (used {XC})")

# =========================================================================================== 3. Pal 4
P("\n== 3. Pal 4 and NGC 2419 with P4R1's own likelihood (G6)")
PS = open(rel("closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py")).read(); RS = open(rel("closure_2026_12_08/P4R1_pal4_robustness/p4r1.py")).read()
argv = sys.argv; sys.argv = [argv[0]]
ns = {"__file__": rel("closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py"), "__name__": "slice"}; buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    exec(PS[:PS.index("# ------------------------------------------------------------------ K2 Newton limit")], ns); ns["UPSG"] = np.geomspace(0.1, 8.0, 15)
    exec(PS[PS.index("# ------------------------------------------------------------------ binaries and likelihoods"):PS.index("# ------------------------------------------------------------------ words")], ns)
    rs = {"np": np, "math": math, "json": json, "os": os, "time": time, "HERE": rel("closure_2026_12_08/P4R1_pal4_robustness"), "REPO": REPO, "T0": T0, "MUTATE": False, "ns": ns, "P": lambda *a: None,
          "PAL1DIR": rel("closure_2026_12_07/PAL1_outer_halo_globulars"), "PAL1CHK": {"K0": {"value": "0"}}, "CHK": {}, "check": lambda *a: None}
    a = RS.index("np_ = np; G, Msun"); exec(RS[a:RS.index("# ------------------------------------------------------------------ K0: PAL1 reproduced")], rs)
sys.argv = argv
P4J = json.load(open(rel("closure_2026_12_08/P4R1_pal4_robustness/p4r1.json"))); rf = ns["GR"].re[1:-1]; UPSG = ns["UPSG"]; Gp, Mp, PCp, kpcp = ns["G"], ns["Msun"], ns["PC"], ns["kpc"]
Rg = np.geomspace(1e-3, 1e4, 420); SM = {}
def sm(xi):
    if xi not in SM: am = np.sqrt(Rg[1:] * Rg[:-1]); SM[xi] = (shells(Rg, am, xi), mG(Rg / xi))
    return SM[xi]
def sigma_tab(f, ek, n, s, lpc):
    g = ns["GC"][n]; a0 = A0[f]; am = s * g["rhl"] * PCp; unit = math.sqrt(a0 * am) / 1e3; Rb = g["Rbin_pc"] / (s * g["rhl"]); eta = eta_of(float(ns["g_of"](f, ek, g["RGC"] * kpcp)), a0)
    lp = math.sqrt(float(ell2(eta, f, lhi=lpc * PC))) / PC if lpc > 0 else 0.0
    out = []
    for ups in UPSG:
        y = Gp * ups * g["LV"] * Mp / (am * am * a0); m = y * Rg ** 3 / (1 + Rg ** 2) ** 1.5
        if lp > 0: W, w0 = sm(round(lp * PC / am, 9)); mk = m[0] * w0 + W @ np.diff(m)
        else: mk = m
        Fr, _ = flux(Rg, mk, eta); ph = -Rg ** 2 * (Fr @ WMU) / 2
        if lp > 0: ph = ph[0] * w0 + W @ np.diff(ph)
        gt = np.interp(np.log(rf), np.log(Rg), (m + ph) / Rg ** 2); out.append(ns["jeans_t"](rf, gt, [Rb], 1 / s)[0][0])
    return np.sqrt(np.array(out)) * unit
def ml_fast(vv, e):
    """PAL1's fixed-point iteration, stopped when it has converged (PAL1 runs 200 steps always)"""
    s2 = np.maximum(vv.var(axis=1) - (e ** 2).mean(axis=1), 1e-4)
    for _ in range(200):
        wt = 1.0 / (s2[:, None] + e ** 2); mu = (wt * vv).sum(1) / wt.sum(1); n2 = np.maximum(((wt ** 2) * ((vv - mu[:, None]) ** 2 - e ** 2)).sum(1) / (wt ** 2).sum(1), 1e-4)
        d_ = np.max(np.abs(n2 / s2 - 1)); s2 = n2
        if d_ < 1e-5: break
    return np.sqrt(s2)
ns["ml_sigma"] = ml_fast; G6 = {}
for f in FOOT:
    GRID = [0.0] + ([LHI[f]] if MUT else [10.0, 15.0, 20.0, 30.0, 40.0, 60.0])
    for ek in ("E_lo", "E_mid", "E_hi"):
        for n in ("Pal 4", "NGC 2419"):
            for s in (1.0, 1.3):
                for l in GRID: rs["TABS"][rs["tkey"](f, ek, n, s)][f"{1000 + l:g}"] = sigma_tab(f, ek, n, s, l).tolist()
    cells = {k: v["cfg"] for k, v in P4J["results"][f]["cells"].items() if v["justified"]}
    for l in GRID:
        r = {k: rs["cell"](f, 1000 + l, c, need_p=k in ("central", "corner")) for k, c in cells.items()}; c = r["central"]; k = r["corner"]; bad = [q for q, v in r.items() if v["d100"] >= 384]
        cn = dict(ds="D-B", pk="P1", fb=0.3, ek="E_mid", s=1.0, h=0.0, bp="DM91"); ngc = rs["cell"](f, 1000 + l, cn, n="NGC 2419", need_p=False); ngb = rs["cell"](f, 25.0, cn, n="NGC 2419", need_p=False)
        G6[(f, l)] = dict(central=c, corner=k, bad=bad, ngc=ngc, ngb=ngb)
        P(f"[{f}] l_hi {l:7.3f} pc: central Delta {c['Delta']:+6.2f}, p {c['p_R']:.3f}, sigma {c['sig_R']:.2f} (Newton {c['sig_N']:.2f}, measured {c['obs']:.2f}) {c['word']} | corner Delta {k['Delta']:+6.2f}, p {k['p_R']:.3f}, "
          f"sigma {k['sig_R']:.2f} (N {k['sig_N']:.2f}, obs {k['obs']:.2f}) {k['word']} | cells rejecting {len(bad)}/{len(r)} | NGC 2419 chi2 minus form B's {ngc['chi2_R'] - ngb['chi2_R']:+.2f}")
    t_ = rs["TABS"][rs["tkey"](f, "E_mid", "Pal 4", 1.0)]; g_ = ns["GC"]["Pal 4"]; am = g_["rhl"] * PCp; Rb = g_["Rbin_pc"] / g_["rhl"]
    own = np.array([math.sqrt(ns["jeans_t"](rf, Gp * u_ * g_["LV"] * Mp / am ** 2 * rf / (1 + rf ** 2) ** 1.5, [Rb], 1.0)[0][0] * am) / 1e3 for u_ in UPSG]); dn = float(np.max(np.abs(own / np.array(t_["N"]) - 1)))
    check(f"pal4_newton_control_{f}", dn < 0.01, f"own Newtonian dispersions against P4R1's table: largest difference {dn:.1e}")
    if not MUT: check(f"pal4_control_{f}", G6[(f, 0.0)]["central"]["word"] == "NEWTON PREFERRED", f"unscreened law is rejected as on record: central Delta {G6[(f, 0.0)]['central']['Delta']:+.2f} here (quasi-linear form), {P4J['results'][f]['cells']['central']['Delta']:+.2f} there (AQUAL form)")
    L_ = LHI[f]; c, k = G6[(f, L_)]["central"], G6[(f, L_)]["corner"]
    check(f"G6_central_{f}", c["word"] != "NEWTON PREFERRED" and c["p_R"] >= 0.05, f"l_hi {L_:.3f} pc: {c['word']}, Delta {c['Delta']:+.2f}, p {c['p_R']:.3f}")
    check(f"G6_corner_{f}", k["word"] != "NEWTON PREFERRED", f"l_hi {L_:.3f} pc: {k['word']}, Delta {k['Delta']:+.2f}, p {k['p_R']:.3f}")

# =========================================================================================== 4. SPARC, dwarfs
P("\n== 4. SPARC (G10a) and dwarfs: the long length used everywhere (the worst case)")
G10 = {}
def keep(x, m, a0scale, lp):
    """total field with and without the filter, spherical and isolated; x in m, m = enclosed mass G m in SI"""
    am = np.sqrt(x[1:] * x[:-1]); W = shells(x, am, lp); w0 = mG(x / lp); mk = m[0] * w0 + W @ np.diff(m); y0, yk = m / x ** 2 / a0scale, np.maximum(mk, 1e-300) / x ** 2 / a0scale
    ph0 = (nu(y0) - 1) * m; ph = (nu(yk) - 1) * mk; phk = ph[0] * w0 + W @ np.diff(ph); return (m + phk) / x ** 2, (m + ph0) / x ** 2, phk / ph0
for f in FOOT:
    a0 = A0[f]; gal = sparc(a0); RM0 = {"canonical": 0.05626, "alt": 0.05583}[f]
    for l in ([LHI[f]] if MUT else [20.0, 30.0, 40.0, 60.0, 100.0]):
        dd, meds, big = [], [], []
        for nm, R, g, _ in gal:
            x = np.geomspace(min(R[0] / 30, l * PC / 30), R[-1] * 30, 260); gm = np.where(x < R[0], g[0] * x / R[0], np.where(x > R[-1], g[-1] * (R[-1] / x) ** 2, np.exp(np.interp(np.log(x), np.log(R), np.log(g))))) * x ** 2
            gs_, gl_, _ = keep(x, np.maximum.accumulate(gm), a0, l * PC); d = np.interp(np.log(R), np.log(x), np.log10(gs_ / gl_)); dd += d.tolist(); meds.append(np.median(d)); big.append((float(np.abs(d).max()), nm))
        dd = np.array(dd); r = float(np.sqrt(np.mean(dd ** 2))); G10[(f, l)] = r; big.sort(reverse=True)
        P(f"[{f}] l_hi {l:6.3f} pc: change of SPARC points rms {r:.5f} dex, largest {big[0][0]:.4f} ({big[0][1]}); rms of the record {RM0} -> at most {RM0 + r:.4f} (line 0.0660)")
    check(f"G10a_{f}", RM0 + G10[(f, LHI[f])] <= 0.0660, f"l_hi {LHI[f]:.3f} pc: rms at most {RM0 + G10[(f, LHI[f])]:.4f} dex")
    kp = []
    for nm, r, m1, m2 in DW:
        a = 10 ** r; M = 10 ** (0.5 * (m1 + m2)); x = np.geomspace(a / 100, a * 100, 260); _, _, kk = keep(x, 2 * G * M * x ** 3 / (x * x + a * a / 0.5874) ** 1.5, a0, LHI[f] * PC); kp.append((float(np.interp(a, x, kk)), nm, a / PC))
    kp.sort(); P(f"[{f}] dwarfs: part of the extra pull kept at the half-light radius, smallest: " + ", ".join(f"{n_} ({s_:.0f} pc) {k_:.2f}" for k_, n_, s_ in kp[:4]))

# =========================================================================================== 5. health of the relativistic form
P("\n== 5. Health: the clock's negative charge, and what cures it")
import sympy as sp_
al, la, k, w = sp_.symbols("alpha lambda k omega", positive=True); Psi, Phi, B = sp_.symbols("Psi Phi B")
# quadratic Lagrangian per mode, unitary gauge, c = 1, prefactor 1/16 pi G; Psidot -> omega Psi with DB = -k^2 B real amplitudes (time derivative pairs handled by b = k^2 B / omega)
b = sp_.symbols("b"); Lq = w ** 2 * (-6 * Psi ** 2 - 4 * Psi * b - la * (9 * Psi ** 2 + 6 * Psi * b + b ** 2)) + 2 * k ** 2 * Psi ** 2 - 4 * k ** 2 * Phi * Psi + al * k ** 2 * Phi ** 2
sol = sp_.solve([sp_.diff(Lq, b), sp_.diff(Lq, Phi)], [b, Phi], dict=True)[0]; red = sp_.factor(sp_.simplify(Lq.subs(sol) / Psi ** 2)); w2 = sp_.simplify(sp_.solve(sp_.Eq(red, 0), w)[0] ** 2) if sp_.solve(sp_.Eq(red, 0), w) else None
target = la * k ** 2 * (2 - al) / (al * (2 + 3 * la)); kin = sp_.simplify(sp_.expand(red).coeff(w, 2))
check("dispersion", sp_.simplify(w2 - target) == 0 and sp_.simplify(kin - (4 + 6 * la) / la) == 0, f"adding lambda K^2 gives omega^2 = {w2}, kinetic coefficient {sp_.factor(kin)} > 0: no ghost and no gradient instability for lambda > 0, 0 < alpha < 2")
W_, F_ = sp_.symbols("W F", positive=True); ae = 2 * W_ * F_ ** 2 / (1 + W_ * F_ ** 2); check("alpha_range", sp_.simplify(2 - ae - 2 / (1 + W_ * F_ ** 2)) == 0, "with the filter F and the law's slope W > 0, alpha = 2 W F^2 / (1 + W F^2) lies between 0 and 2 at every wavenumber")
mu2 = sp_.symbols("mu2", positive=True); wd = sp_.simplify(target.subs(al, al + mu2 / k ** 2)); lim = sp_.simplify(sp_.limit(wd, mu2, sp_.oo) / k ** 2)
check("dust_band", sp_.simplify(lim + la / (2 + 3 * la)) == 0, f"if the cold dark energy is the clock's own K(Q) charge, alpha -> alpha + mu^2/k^2 and omega^2 -> {lim} k^2 at long wavelengths: UNSTABLE for every lambda > 0 (C5_health on record)")
# the negative charge: -div F for a point mass in a field, times r^2, in units a0 r_M = sqrt(G M a0)
def neg(eta, xi):
    x = np.geomspace(3e-2, 3e2, 700); m = mG(x / xi) if xi else np.ones_like(x); Fr, Ft = flux(x, m, eta); th = np.arccos(MU)
    div = np.gradient(x[:, None] ** 2 * Fr, x, axis=0) / x[:, None] ** 2 + np.gradient(ST[None, :] * Ft, th, axis=1) / (x[:, None] * ST[None, :]); rho = -div
    return float(np.max(-(rho * x[:, None] ** 2)[5:-5, 3:-3]))
cn = {e: max(neg(e, None), neg(e, 1.0)) for e in (0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 1.3, 3.0)}; cmax = max(cn.values()); P("largest (negative charge) x r^2 in units sqrt(G M a0), by field: " + ", ".join(f"{e:g}: {v:.3f}" for e, v in cn.items()))
V2 = lambda M, a0: math.sqrt(G * M * MS * a0); lbbn = (1 / 0.94 - 1) * 2 / 3; LK = 1e-2
for f in FOOT:
    need = {nm: 8 * cmax * V2(M, A0[f]) / C ** 2 for nm, M in (("star 1 Msun", 1), ("Pal 4 4e4", 4e4), ("galaxy 1e11", 1e11), ("cluster 1e14", 1e14))}
    P(f"[{f}] smallest lambda that makes the static clock energy positive (Hardy inequality, 8 s / c^2): " + ", ".join(f"{k_} {v:.1e}" for k_, v in need.items()) + f". Largest lambda from element formation (G ratio >= 0.94): {lbbn:.3f}")
    Wl = float(nu(eta_of(GPRI, A0[f]))) - 1 + lam(eta_of(GPRI, A0[f])); Wt = float(nu(eta_of(GPRI, A0[f]))) - 1; a_ = 2 * Wt / (1 + Wt)
    mv = {v: 2 * (v * 1e3 / C) ** 2 for v in (370, 1000, 3000)}
    P(f"[{f}] a body moving at v changes its own extra pull by the fraction alpha v^2 / (lambda c^2); alpha here {a_:.2f} (< 2 always). At lambda = {LK:g}: Sun at 370 km/s {a_ * (3.7e5 / C) ** 2 / LK:.1e}; worst alpha = 2, 3000 km/s {mv[3000] / LK:.1e}. "
      f"Needed for under 10 per cent: lambda > {mv[370] * 10:.1e} (Sun, alpha 2), {mv[3000] * 10:.1e} (3000 km/s)")
    check(f"lambda_window_{f}", max(max(need.values()), mv[3000] * 10) < lbbn, f"window for lambda: {max(max(need.values()), mv[3000] * 10):.1e} to {lbbn:.3f}, not empty")
LAMC5 = 1e-9
for f in FOOT: P(f"[{f}] with the cold dark energy on the clock the record allows lambda up to about {LAMC5:.0e} (C5_health, an estimate); the cure needs {8 * cmax * V2(1e11, A0[f]) / C ** 2:.1e} for a galaxy and 3.0e-05 for moving stars: the two do not meet, by a factor {8 * cmax * V2(1e11, A0[f]) / C ** 2 / LAMC5:.0f} and more")
u, s_ = sp_.symbols("u s", real=True); Lx = al * (Phi + u) ** 2 - s_ * u ** 2; us = sp_.solve(sp_.diff(Lx, u), u)[0]
check("moving_source", sp_.simplify(Lx.subs(u, us) - al * Phi ** 2 / (1 - al / s_)) == 0, "minimising over the clock: alpha -> alpha / (1 - alpha v^2 cos^2 / (lambda c^2)); at lambda = 0 a moving body loses the law")

# =========================================================================================== 6. other models, Pal 4 data
P("\n== 6. The other models")
for f in FOOT:
    a0 = A0[f]; x0 = GPRI / a0; Lmars = math.sqrt(G * MS / 1.40e-15) / PC; Lb = 2 * LLO[f] * KAU / PC * math.sqrt(2 * x0)
    P(f"[{f}] C (one-sided stiffness): it leaves a level pull G M / L^2 near the Sun; Mars allows L > {Lmars:.1f} pc, while a cloud of 14 kAU across at the binaries needs L = {Lb:.2f} pc. "
      f"At that L Mars feels {G * MS / (Lb * PC) ** 2 / 1.40e-15:.0f} times its line")
    check(f"model_C_fails_{f}", Lb < Lmars, "the one-sided screen cannot be short at the binaries and long at the planets")
P("B (tide, with T* set by the environment): near the Sun T* is constant, so it is RGT1's model there: Q2 1.428 / 1.602 x Park (FAILS G1), pooled gamma 0.900 (FAILS G2), health UNBOUNDED (TWA1). Carried, not recomputed")
v4 = math.sqrt(147.95 ** 2 + 32.27 ** 2 + 7.63 ** 2); P(f"D (motion): S = 1 / (1 + (v tau / r)^2) keeps the law where r / v is large. Sun and binaries 230 km/s, Pal 4 {v4:.0f} km/s and 100 times larger than a binary: every tau that lets binaries through lets Pal 4 through")
check("model_D_fails", 10 ** 17.608 / v4 > 10 ** 15.652 / 230, "r / v of Pal 4 is above that of every binary")

P("\n== 7. What would settle Pal 4")
for f in FOOT:
    lawT, NT = np.array(rs["TABS"][rs["tkey"](f, "E_mid", "Pal 4", 1.0)]["0"]), np.array(rs["TABS"][rs["tkey"](f, "E_mid", "Pal 4", 1.0)]["N"]); at = lambda T_, up: float(np.exp(np.interp(math.log(up), np.log(UPSG), np.log(T_))))
    for up, wd, txt in ((1.0, 0.0, "mass-to-light unknown between 0.6 and 2.26"), (0.60, 0.2, "mass-to-light 0.60 +- 20 per cent"), (1.60, 0.2, "mass-to-light 1.60 +- 20 per cent")):
        lo_, hi_ = (0.6, 2.26) if wd == 0 else (up * (1 - 2 * wd), up * (1 + 2 * wd)); sl, sn = at(lawT, lo_), at(NT, hi_); gap = sl - sn
        if gap <= 0: P(f"[{f}] {txt}: lowest law {sl:.2f}, highest Newton {sn:.2f} km/s: overlap, a dispersion alone cannot settle it"); continue
        e = gap / 6; mid = 0.5 * (sl + sn); N = (mid ** 2 + 0.3 ** 2) ** 2 / (2 * mid ** 2 * e * e)
        P(f"[{f}] {txt} (2 sigma ends): law at least {sl:.2f}, Newton at most {sn:.2f} km/s: 3 sigma either way needs +-{e:.3f} km/s, about {N:.0f} single stars at 0.3 km/s, binaries removed by repeat velocities")
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3
check("resources", rss < 2, f"{rss:.2f} GB, under 2 GB"); P(f"wall {time.time() - T0:.0f} s")
P(f"\n{len(FAILS)} FAIL {FAILS}")
open(os.path.join(HERE, f"sho25{TAG}.out"), "w").write("\n".join(OUT) + "\n")
if not MUT:
    if os.environ.get("SHO25_TMP"): np.savez(os.path.join(os.environ["SHO25_TMP"], "geo.npz"), sp=sp, spn=spn, dw=dw, dwn=dwn, hud=hud, hudn=[h[0] for h in HUD])
sys.exit(1 if FAILS else 0)
