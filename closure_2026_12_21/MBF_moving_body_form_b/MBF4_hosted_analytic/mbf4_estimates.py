"""MBF4 estimates: hosted bodies under form B, multi-stream (MS) and single-stream (SS) readings, both footings.

Semi-analytic, monopole bookkeeping (approximations A1-A5 of CANDIDATES.md, stated again in RESULT.md):
- static references: isolated law S (V3_FULL_PICTURE line 47, spherical) and the record's angle-averaged EFE law
  (PAL1 g_law, closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py lines 69-75); the L* screen as a Yukawa high-pass of
  length l = L* sqrt(K/2), K = local extra/Newton (D10's kernel m/(1 - m + (k L*)^2 m/2), D10 README line 38), which gives
  the hedgehog G M/L*^2 for r << l;
- MS, effect (ii): the charge inside the held edge R_D is dragged, the rest is left in the host clock (U1 T3); the dragged
  charge Q settles into the co-falling state (isolated law inside, mbf4_equations CF2), so beyond the radius where the
  isolated profile encloses Q the extra pull is G Q/r^2; R_D bracket = record r_t = sqrt(G M_b/g_ext) (point mass) and
  r_t,law (outer root of g_iso = g_ext, momentum-consistent, mbf4_equations CF4-CF6); starts S-EFE and S-ISO;
- SS, effect (i): own charge only inside R_A = 2 G M_b/w^2 (KSD1);
- Milky Way: PAL1's baryon model (Hernquist 6.0e10 Msun, a_H 3 kpc, law with actual-field e_N; pal1.py lines 30, 34,
  85-97); orbits from the record's pericentres in its spherical law potential.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; the charge is cold dark energy, never a particle.
MUTATE=1 plants wrong inputs (A_H 1 kpc; w/2 in Lambda_N; fall rate without the held charge) -> *_MUTATE.* files, exit 1.
"""
import json, math, os, sys
import numpy as np

MUT = os.environ.get("MUTATE") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
TAG = "_MUTATE" if MUT else ""
OUT, CHK, FAILS = [], {}, []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(n, ok, msg):
    ok = bool(ok); CHK[n] = {"pass": ok, "msg": msg}
    P(f"[{'PASS' if ok else 'FAIL'}] {n}: {msg}")
    if not ok: FAILS.append(n)


G, Msun, kpc, pc, AU, KMS = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16, 1.495979e11, 1e3
GYR = 3.15576e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}            # footings (FROZEN_CRITERIA_HOSTED_ADDENDUM line 11)
EN = {"canonical": 0.000160, "alt": 0.000110}                 # actual-field e_N (pal1.py line 30)
LSTAR = {"canonical": 21.68 * pc, "alt": 22.85 * pc}          # D10 README line 9 (floor; card L* 21.7 / 22.9)
MW_MB, A_H = 6.0e10, (1.0 if MUT else 3.0) * kpc              # pal1.py lines 34, 88 (E_mid); MUTATE: A_H 1 kpc
RHO_COS = 2.273e-27                                           # cosmic charge, MBF1 RESULT line 75
GEXT_SUN = {"graded": 1.778e-10, "measured": 2.32e-10}        # HSX5 SOURCES lines 57-58
T10 = 10 * GYR
FOOTS = ("canonical", "alt")


def nu(y):
    y = np.maximum(np.asarray(y, float), 1e-14); return 0.5 + np.sqrt(0.25 + 1.0 / y)   # floor as pal1.py's nu


MU = np.linspace(-1.0, 1.0, 801)
TRAPZ = getattr(np, "trapezoid", None) or np.trapz


def g_law(gN, a0, eN):
    """PAL1's angle-averaged law with an external field eN (units a0): pal1.py lines 69-75"""
    x = float(gN) / a0
    if eN == 0.0: return float(nu(x)) * x * a0
    gm = np.sqrt(x * x + eN * eN + 2 * x * eN * MU)
    return float(TRAPZ(nu(gm) * (x + eN * MU), MU) / 2.0) * a0


# ------------------------------------------------------------------ Milky Way (host) field, potential, charge density
RT = np.geomspace(0.02, 3000.0, 2400) * kpc
def gN_mw(R): return G * MW_MB * Msun / (R + A_H) ** 2
GMW = {f: np.array([g_law(gN_mw(R), A0[f], EN[f]) for R in RT]) for f in FOOTS}
def gmw(f, R): return float(np.exp(np.interp(np.log(R), np.log(RT), np.log(GMW[f]))))
PHI = {}
for f in FOOTS:
    seg = 0.5 * (GMW[f][1:] + GMW[f][:-1]) * np.diff(RT)
    PHI[f] = np.concatenate([[0.0], np.cumsum(seg)])            # Phi(R) - Phi(R_min)
def phimw(f, R): return float(np.interp(R, RT, PHI[f]))
RHOG = {}
for f in FOOTS:
    ex = RT ** 2 * (GMW[f] - gN_mw(RT))
    RHOG[f] = np.gradient(ex, RT) / (4 * np.pi * G * RT ** 2)
def rhoG(f, R): return float(np.interp(np.log(R), np.log(RT), RHOG[f]))


def orbit(f, Rnow, wnow, rp, ra_rec):
    """E, L from (R_now, w_now, peri) in the law potential; fall back to the record's (peri, apo) if inconsistent"""
    E = 0.5 * wnow ** 2 + phimw(f, Rnow)
    vp2 = 2 * (E - phimw(f, rp)); L = rp * math.sqrt(max(vp2, 0.0)); mode = "R,w,peri"
    if vp2 <= 0 or L / Rnow > wnow:
        ra = ra_rec
        vp = math.sqrt(2 * (phimw(f, ra) - phimw(f, rp)) / (1 - (rp / ra) ** 2)); L = rp * vp
        E = 0.5 * vp ** 2 + phimw(f, rp); mode = "peri,apo (record)"
    else:
        rr = np.geomspace(max(Rnow, rp) * 1.0001, 2900 * kpc, 4000)
        F = np.array([E - phimw(f, r) - 0.5 * (L / r) ** 2 for r in rr])
        idx = np.where(F < 0)[0]
        if len(idx):
            lo, hi = (rr[idx[0] - 1] if idx[0] > 0 else max(Rnow, rp)), rr[idx[0]]
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if E - phimw(f, mid) - 0.5 * (L / mid) ** 2 >= 0: lo = mid
                else: hi = mid
            ra = float(lo)
        else: ra = 2900 * kpc
    th = np.linspace(0, np.pi, 4001)[1:-1]
    r = 0.5 * (rp + ra) - 0.5 * (ra - rp) * np.cos(th); drdth = 0.5 * (ra - rp) * np.sin(th)
    vr2 = np.array([2 * (E - phimw(f, ri)) - (L / ri) ** 2 for ri in r])
    # v_r^2 = sin^2(theta) c(theta) near both turning points: use the smooth ratio, floored where rounding bites
    c = vr2 / np.sin(th) ** 2; cmid = np.median(c[len(c) // 3: 2 * len(c) // 3])
    c = np.where(c > 1e-3 * cmid, c, 1e-3 * cmid)
    vr = np.sqrt(c) * np.sin(th)
    dt = drdth / vr; Pr = 2 * TRAPZ(dt, th)
    v = np.sqrt(np.maximum(2 * (E - np.array([phimw(f, ri) for ri in r])), 0))
    rg = np.array([rhoG(f, ri) for ri in r])
    avg_rw = 2 * TRAPZ(rg * v * dt, th) / Pr
    vp = L / rp; va = L / ra
    return dict(E=E, L=L, rp=rp, ra=ra, Pr=Pr, vp=vp, va=va, avg_rhow=avg_rw, mode=mode)


# ------------------------------------------------------------------ body profiles
class Body:
    def __init__(s, name, M, kind, rh=None):
        s.name, s.M, s.kind = name, M * Msun, kind
        s.a = (rh / 1.305) if (kind == "plummer") else 0.0       # Plummer scale from a 3D half-mass radius (stated)
    def Menc(s, r):
        return s.M if s.kind == "point" else s.M * r ** 3 / (r * r + s.a * s.a) ** 1.5
    def gN(s, r): return G * s.Menc(r) / r ** 2


def screen(r, K, Ls):
    if Ls is None: return 1.0
    l = Ls * math.sqrt(max(K, 1e-30) / 2.0); u = r / l
    return 1.0 - (1.0 + u) * math.exp(-u) if u > 1e-4 else u * u / 2.0


def dg_iso(b, r, a0, Ls=None):
    gn = b.gN(r); d = gn * (float(nu(gn / a0)) - 1.0); return d * screen(r, d / gn, Ls)


def dg_efe(b, r, a0, xe, Ls=None):
    gn = b.gN(r); d = g_law(gn, a0, xe) - gn; return d * screen(r, d / gn, Ls)


def Mph(dg, r): return r * r * dg / G


def outer_root(fun, rmin, rmax, n=600):
    """largest r in [rmin, rmax] with fun(r) >= 0 (fun decreasing outward there); 0 if none"""
    rr = np.geomspace(rmin, rmax, n); v = np.array([fun(r) for r in rr])
    pos = np.where(v >= 0)[0]
    if not len(pos): return 0.0
    i = pos[-1]
    if i == len(rr) - 1: return float(rr[-1])
    lo, hi = rr[i], rr[i + 1]
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if fun(mid) >= 0: lo = mid
        else: hi = mid
    return float(lo)


def hosted(b, r, a0, xe_now, gext_strip, Ls, start, edge, rJ=None):
    """MS share at radius r: charge Q inside the held edge (at the stripping field) settles into the co-falling state"""
    if edge == "r_t":
        RD = math.sqrt(G * b.M / gext_strip)
    else:
        RD = outer_root(lambda q: b.gN(q) + dg_iso(b, q, a0, Ls) - gext_strip, 1e-6 * pc, 1e4 * kpc)
    if rJ is not None: RD = min(RD, rJ)
    if RD <= 0: Q = 0.0
    elif start == "S-EFE": Q = max(Mph(dg_efe(b, RD, a0, xe_now, Ls), RD), 0.0)
    else: Q = max(Mph(dg_iso(b, RD, a0, Ls), RD), 0.0)
    # radius where the isolated profile encloses Q (inside it the co-falling state is the isolated law)
    Reff = outer_root(lambda q: Q - Mph(dg_iso(b, q, a0, Ls), q), 1e-6 * pc, max(RD, 1e-6 * pc) * 1.0) if Q > 0 else 0.0
    dgi, dge = dg_iso(b, r, a0, Ls), dg_efe(b, r, a0, xe_now, Ls)
    dh = dgi if r <= Reff else G * Q / r ** 2
    return dict(RD=RD, Q=Q, Reff=Reff, dh=dh, fE=dh / dge if dge > 0 else float("nan"),
                fI=dh / dgi if dgi > 0 else float("nan"), dge=dge, dgi=dgi, gN=b.gN(r))


def r_s(b, a0, xe, gstrip, Ls, start, edge, rmin, rmax, rJ=None):
    rr = np.geomspace(rmin, rmax, 160)
    for q in rr:
        h = hosted(b, q, a0, xe, gstrip, Ls, start, edge, rJ)
        if h["fE"] < 0.5: return float(q)
    return float("inf")


RES = dict(mutate=MUT, checks=CHK, systems={}, wb={}, sun={}, dwarfs={}, words={})

P("=" * 112)
P("MBF4 hosted estimates" + ("   *** MUTATE: A_H 1 kpc, w/2 in Lambda_N, fall rate without the held charge ***" if MUT else ""))
P("=" * 112)

# ------------------------------------------------------------------ record reproductions
P("\n-- record reproductions")
for f in FOOTS:
    P(f"  [{f}] Milky Way law field at 8.2 kpc {gmw(f, 8.2 * kpc):.3e} m/s^2; host charge rho_G(8.2 kpc) {rhoG(f, 8.2 * kpc):.2e} kg/m^3 "
      f"(MBF1 RESULT line 218 quotes 5.2e-22 / 5.8e-22 at the Sun from its own model; information)")
xe_p4 = {f: gmw(f, 104.1 * kpc) / A0[f] for f in FOOTS}; xe_p14 = {f: gmw(f, 68.6 * kpc) / A0[f] for f in FOOTS}
check("R1_PAL1_xe", abs(xe_p4["canonical"] - 0.092) < 0.0015 and abs(xe_p4["alt"] - 0.084) < 0.0015 and
      abs(xe_p14["canonical"] - 0.141) < 0.0015 and abs(xe_p14["alt"] - 0.128) < 0.0015,
      f"x_e Pal 4 {xe_p4['canonical']:.4f} / {xe_p4['alt']:.4f}, Pal 14 {xe_p14['canonical']:.4f} / {xe_p14['alt']:.4f} "
      f"(PAL1 RESULT line 75: 0.092 / 0.084, 0.141 / 0.128)")
wfac = 0.5 if MUT else 1.0
def LamN(Menc, r, w): return 2 * G * Menc / (r * (w * wfac) ** 2)
l2, l20 = LamN(1.5 * Msun, 2e3 * AU, 229.8 * KMS), LamN(1.5 * Msun, 2e4 * AU, 229.8 * KMS)
lp1, lp20 = LamN(3e4 * Msun, 1 * pc, 50 * KMS), LamN(3e4 * Msun, 20 * pc, 150 * KMS)
check("R2_KSD1_LamN", abs(l2 / 2.5e-5 - 1) < 0.03 and abs(l20 / 2.5e-6 - 1) < 0.03 and abs(lp1 / 0.10 - 1) < 0.1
      and abs(lp20 / 5.7e-4 - 1) < 0.1,
      f"Lambda_N wide binary 2 / 20 kAU {l2:.2e} / {l20:.2e}; Pal 4 (3e4) 1 pc at 50 km/s {lp1:.3f}, 20 pc at 150 km/s "
      f"{lp20:.2e} (KSD1 RESULT lines 71-72: 2.5e-5 / 2.5e-6; 0.10 / 5.7e-4)")
rt_sun = {f: math.sqrt(G * Msun / GEXT_SUN["graded"]) / AU for f in FOOTS}
check("R3_MBF1_rt", abs(rt_sun["canonical"] / 5.8e3 - 1) < 0.02,
      f"Sun r_t = sqrt(G M/g_ext) = {rt_sun['canonical']:.0f} AU at 1.778e-10 (MBF1 RESULT line 233: 5.8 kAU)")
sunb = Body("Sun", 1.0, "point")
hh = {f: dg_iso(sunb, 2e4 * AU, A0[f], LSTAR[f]) / sunb.gN(2e4 * AU) for f in FOOTS}
check("R4_hedgehog", abs(hh["canonical"] / 1.985e-5 - 1) < 0.05,
      f"screened extra/Newton at 20 kAU {hh['canonical']:.3e} / {hh['alt']:.3e} (hedgehog (r/L*)^2; CQ2 SEALED_PREDICTION "
      f"line 19 via RHOC2 G2 RESULT line 20: gamma_v - 1 = 1.985e-5 / 1.789e-5)")

# D10 check of the screen: mass-weighted virial ratio for Pal 4 (Plummer) against D10's sigma at Ups 1.67
p4 = Body("Pal 4", 1.53e4, "plummer", 15.9 * pc)
def vir(b, fun):
    rr = np.geomspace(b.a * 1e-3, b.a * 300, 3000)
    rho = (3 * b.M / (4 * np.pi * b.a ** 3)) * (1 + (rr / b.a) ** 2) ** -2.5
    return TRAPZ(rho * rr * np.array([fun(q) for q in rr]) * 4 * np.pi * rr ** 2, rr)
f0 = "canonical"; xe0 = xe_p4[f0]
vN = vir(p4, p4.gN)
vA = vir(p4, lambda q: p4.gN(q) + dg_efe(p4, q, A0[f0], xe0))
vS = vir(p4, lambda q: p4.gN(q) + dg_efe(p4, q, A0[f0], xe0, 24 * pc))
dA, dS = vA / vN, vS / vN
dA_rec, dS_rec = (2.16 / 0.97) ** 2, (1.28 / 0.97) ** 2
P(f"  D10 check (Pal 4, canonical, E_mid): (sigma/sigma_N)^2 unscreened {dA:.3f} vs D10 {dA_rec:.3f}; L* 24 pc {dS:.3f} vs "
  f"D10 {dS_rec:.3f} (D10 README line 29); extra-pull ratio screened/unscreened {(dS - 1) / (dA - 1):.3f} vs D10 "
  f"{(dS_rec - 1) / (dA_rec - 1):.3f}")
RES["D10_check"] = dict(unscreened=dA, unscreened_rec=dA_rec, screened=dS, screened_rec=dS_rec)

# ------------------------------------------------------------------ H-C1: host off recovers MBF1's isolated bound
P("\n-- H-C1: host off (g_ext -> 0, ambient = cosmic charge): MBF1's isolated f_bh (mu_K = 0)")
mbf1 = {(1e10, 10): 0.999, (1e10, 30): 0.997, (1e10, 100): 0.989, (1e11, 10): 0.999, (1e11, 30): 0.999, (1e11, 100): 0.996}
worst = 0.0
for (M, rk), fref in mbf1.items():
    b = Body("iso", M, "point"); r = rk * kpc; a0 = A0["canonical"]
    h = hosted(b, r, a0, 0.0, 1e-40, None, "S-ISO", "r_t,law")
    dgi = h["dgi"]; rho_ph = (Mph(dg_iso(b, r * 1.01, a0), r * 1.01) - Mph(dg_iso(b, r * 0.99, a0), r * 0.99)) / (4 * np.pi * r * r * 0.02 * r)
    eps = RHO_COS / rho_ph + RHO_COS * 230 * KMS * T10 * np.pi * r * r / Mph(dgi, r)
    fb = h["fI"] - eps
    worst = max(worst, abs(fb - fref))
    P(f"  M {M:.0e} r {rk:3d} kpc w 230: MS f (host off) {h['fI']:.4f}, minus MBF1's stream+sweep terms -> {fb:.3f} (MBF1 table {fref})")
check("HC1_host_off", worst <= 0.05, f"max |f - MBF1| = {worst:.3f} at common points (line 0.05)")

# ------------------------------------------------------------------ H-C2 (analytic) statement
P("\n-- H-C2: the static EFE state is an exact held state for a body held at rest (mbf4_equations HC2): f_EFE = 1 "
  "identically -> REPRODUCES-STATIC (analytic; no solver difference to report)")

# ------------------------------------------------------------------ systems
SYS = [  # name, M_b, kind, graded radii (pc), R_GC kpc, peri kpc, apo kpc, w_now km/s, law-orbit peri where on record
    ("Pal 3", 1.85e4, 20.2, [20.2, 40.4], 98.2, 44.6, 112.7, 150, None),
    ("Pal 4", 1.53e4, 15.9, [15.9, 31.8], 104.1, 69.8, 500.0, 152, {"canonical": 65.0, "alt": 61.0}),
    ("Pal 14", 1.91e4, 27.6, [27.6, 55.2], 68.6, 3.75, 500.0, 176, {"canonical": 0.64, "alt": 0.64}),
    ("Crater", 1.21e4, 19.6, [19.6], 147.0, 82.7, 244.7, 122, None),
    ("Pyxis", 3.22e4, 17.1, [17.1], 38.6, 38.7, 432.4, 289, None),
    ("Draco", 6.0e5, 257.0, [257.0], 82.0, 53.4, 120.0, 184, None),
    ("Segue 1", 10 ** 2.75, 23.9, [23.9], 27.8, 22.0, 75.5, 251, None),
    ("Fornax", 3.89e7, 927.0, [927.0], 145.0, 81.8, 150.0, 133, None),
]
TSV = ["system\tfooting\tscreen\treading\tstart\tedge\tr_pc\tf_EFE_now\tf_iso_now\tf_EFE_end\tf_iso_end\tR_D_pc\tQ_over_Mb\ta_over_g\tr_s_pc\tt_f_Myr\tword"]


def word_of(fs, big):
    fs = [f for f, bg in zip(fs, big) if bg]
    if not fs: return "LINES DO NOT APPLY"
    if all(f >= 0.9 for f in fs): return "KEPT"
    if all(f < 0.5 for f in fs): return "STRIPPED"
    return "WEAKENED"


for (name, M, rh, radii, Rk, pk, ak, wk, lawp) in SYS:
    b = Body(name, M, "plummer", rh * pc)
    RES["systems"][name] = {}
    P(f"\n== {name}: M_b {M:.3g} Msun, r_h {rh} pc, R_GC {Rk} kpc, peri/apo {pk}/{ak} kpc, w {wk} km/s")
    for f in FOOTS:
        a0 = A0[f]; R = Rk * kpc; w = wk * KMS
        rp = (lawp[f] if lawp else pk) * kpc
        ob = orbit(f, R, w, rp, ak * kpc)
        g_now, g_p = gmw(f, R), gmw(f, ob["rp"]); xe = g_now / a0
        Om2 = g_p / ob["rp"]; dg = (gmw(f, ob["rp"] * 1.01) - gmw(f, ob["rp"] * 0.99)) / (0.02 * ob["rp"])
        rJ = (G * b.M / max(Om2 - dg, 1e-60)) ** (1 / 3)
        rec = dict(x_e=xe, x_e_peri=g_p / a0, orbit={k: (v if not isinstance(v, float) else v) for k, v in ob.items()},
                   rJ_peri_pc=rJ / pc, rho_G=rhoG(f, R), cells=[])
        P(f"  [{f}] x_e now {xe:.4f}, at peri {g_p / a0:.4f}; orbit ({ob['mode']}): peri {ob['rp'] / kpc:.2f} apo "
          f"{ob['ra'] / kpc:.1f} kpc, v_p {ob['vp'] / KMS:.0f} v_a {ob['va'] / KMS:.0f} km/s, P_r {ob['Pr'] / GYR:.2f} Gyr; "
          f"r_J(peri) {rJ / pc:.1f} pc; rho_G now {rhoG(f, R):.2e} kg/m^3")
        for scr in ("as adopted", "off"):
            Ls = LSTAR[f] if scr == "as adopted" else None
            for r_pc in radii:
                r = r_pc * pc
                dge, dgi, gn = dg_efe(b, r, a0, xe, Ls), dg_iso(b, r, a0, Ls), b.gN(r)
                big = dge / gn > 0.10
                own_rho = (Mph(dg_efe(b, r * 1.02, a0, xe, Ls), r * 1.02) - Mph(dg_efe(b, r * 0.98, a0, xe, Ls), r * 0.98)) / (4 * np.pi * r * r * 0.04 * r)
                swept = ob["avg_rhow"] * T10 * np.pi * r * r / max(Mph(dge, r), 1e-30)
                mue = xe / (1 + xe)
                tcross = r / (w / 2)
                chi = G * rhoG(f, R) * np.pi * r * r * w * tcross * mue / ((1 - mue) * r) / w ** 2
                chi10 = G * ob["avg_rhow"] * np.pi * r * r * T10 * mue / ((1 - mue) * r) / w ** 2
                RA_now, RA_p, RA_a = 2 * G * b.M / w ** 2, 2 * G * b.M / ob["vp"] ** 2, 2 * G * b.M / ob["va"] ** 2
                lam_now, lam_p, lam_a = LamN(b.Menc(r), r, w), LamN(b.Menc(r), r, ob["vp"]), LamN(b.Menc(r), r, ob["va"])
                P(f"    screen {scr:10s} r {r_pc:5.1f} pc: static EFE extra/N {dge / gn:.3f}, isolated extra/N {dgi / gn:.3f}; "
                  f"rho_G/rho_own {rhoG(f, R) / own_rho if own_rho > 0 else float('nan'):.2e}; swept/own (10 Gyr) {swept:.2e}; "
                  f"chi_h/w^2 {chi:.1e} (front crossing) {chi10:.1e} (10 Gyr)")
                P(f"      SS: R_A now/peri/apo {RA_now / pc:.4f}/{RA_p / pc:.4f}/{RA_a / pc:.4f} pc; Lambda_N(r) now/peri/apo "
                  f"{lam_now:.2e}/{lam_p:.2e}/{lam_a:.2e}; front time r/(w/2) {r / (w / 2) / (1e6 * 3.15576e7):.3f} Myr, r/(2w) "
                  f"{r / (2 * w) / (1e6 * 3.15576e7):.3f} Myr")
                cell = dict(screen=scr, r_pc=r_pc, efe_over_N=dge / gn, iso_over_N=dgi / gn, big=bool(big),
                            rhoG_over_own=rhoG(f, R) / own_rho if own_rho > 0 else None, swept=swept, chi_cross=chi,
                            chi_10=chi10, RA_pc=[RA_now / pc, RA_p / pc, RA_a / pc], LamN=[lam_now, lam_p, lam_a])
                # SS shares: charge inside R_A only
                Qss = max(Mph(dg_efe(b, RA_p, a0, xe, Ls), RA_p), 0.0)
                fss = G * Qss / r ** 2 / dge if dge > 0 else float("nan")
                cell["SS"] = dict(fE=fss, fI=G * Qss / r ** 2 / dgi if dgi > 0 else float("nan"), word=word_of([fss], [big]))
                TSV.append(f"{name}\t{f}\t{scr}\tSS\tboth\tR_A\t{r_pc}\t{fss:.3e}\t{cell['SS']['fI']:.3e}\t{fss:.3e}\t"
                           f"{cell['SS']['fI']:.3e}\t{RA_p / pc:.4f}\t-\t1\t~R_A\t{r / (w / 2) / 3.15576e13:.3f}\t{cell['SS']['word']}")
                cell["MS"] = {}
                for start in ("S-EFE", "S-ISO"):
                    for edge in ("r_t", "r_t,law"):
                        hn = hosted(b, r, a0, xe, g_now, Ls, start, edge)
                        he = hosted(b, r, a0, xe, g_p, Ls, start, edge, rJ)
                        afall = 1.0 if MUT else b.M / (b.M + he["Q"])
                        rs = r_s(b, a0, xe, g_p, Ls, start, edge, 0.2 * r, 50 * r, rJ)
                        tf = math.sqrt(2 * max(he["RD"], 1e-9) / g_p) / (1e6 * 3.15576e7)
                        wd = word_of([he["fE"]], [big])
                        cell["MS"][f"{start}|{edge}"] = dict(fE_now=hn["fE"], fI_now=hn["fI"], fE_end=he["fE"], fI_end=he["fI"],
                                                             RD_pc=he["RD"] / pc, RD_now_pc=hn["RD"] / pc, Q_over_Mb=he["Q"] / b.M,
                                                             a_over_g=afall, rs_pc=rs / pc, tf_Myr=tf, word=wd)
                        P(f"      MS {start} {edge:7s}: R_D now {hn['RD'] / pc:7.2f} pc, end {he['RD'] / pc:7.2f} pc; Q/M_b {he['Q'] / b.M:.3f}; "
                          f"a/g {afall:.3f}; f_EFE now {hn['fE']:.3f} end {he['fE']:.3f}; f_iso end {he['fI']:.3f}; r_s {rs / pc:.1f} pc; "
                          f"t_f {tf:.2f} Myr (local; reached at first pericentre, P_r {ob['Pr'] / GYR:.2f} Gyr) -> {wd}")
                        TSV.append(f"{name}\t{f}\t{scr}\tMS\t{start}\t{edge}\t{r_pc}\t{hn['fE']:.4f}\t{hn['fI']:.4f}\t{he['fE']:.4f}\t"
                                   f"{he['fI']:.4f}\t{he['RD'] / pc:.3f}\t{he['Q'] / b.M:.4f}\t{afall:.4f}\t{rs / pc:.2f}\t{tf:.3f}\t{wd}")
                rec["cells"].append(cell)
        RES["systems"][name][f] = rec

# ------------------------------------------------------------------ wide binary and the Sun
P("\n== Wide binary (1.5 Msun) and solar-mass star at the Sun's place (point masses)")
wb = Body("wide binary", 1.5, "point")
SEPS = [2e3, 5e3, 1e4, 2e4, 3e4]
DR4 = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}   # RHOC2 G2 RESULT line 85 (outcome_map_dr4.json)
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}  # Arm A band, the record's static law (G2 RESULT lines 76, 78)
def grade(gp, f):
    m, s = DR4[f]; z = abs(gp - m) / s
    return z, ("CONSISTENT" if z <= 2 else ("TENSION" if z <= 3 else "EXCLUDED"))
for f in FOOTS:
    a0 = A0[f]; RES["wb"][f] = {}
    for gk, gx in GEXT_SUN.items():
        xe = gx / a0; RES["wb"][f][gk] = {}
        for scr in ("as adopted", "below 200 AU (bare law at kAU)"):
            Ls = LSTAR[f] if scr == "as adopted" else None
            rows = []
            for s in SEPS:
                r = s * AU; gn = wb.gN(r); dge = dg_efe(wb, r, a0, xe, Ls)
                row = dict(s_kAU=s / 1e3, gamma_static_EFE=1 + dge / gn, gamma_iso=1 + dg_iso(wb, r, a0, Ls) / gn)
                for start in ("S-EFE", "S-ISO"):
                    for edge in ("r_t", "r_t,law"):
                        h = hosted(wb, r, a0, xe, gx, Ls, start, edge)
                        gp = 1 + h["dh"] / gn; z, wd = grade(gp, f)
                        gb = [1 + h["fE"] * (bb - 1) for bb in BAND[f]] if Ls is None else [gp, gp]
                        zb = [grade(q, f) for q in gb]
                        row[f"MS|{start}|{edge}"] = dict(gamma=gp, fE=h["fE"], fI=h["fI"], RD_kAU=h["RD"] / AU / 1e3,
                                                         Q_over_Mb=h["Q"] / wb.M, a_over_g=wb.M / (wb.M + h["Q"]), z=z,
                                                         grade=wd, gamma_band=gb, grade_band=[q[1] for q in zb],
                                                         z_band=[q[0] for q in zb])
                Q = max(Mph(dg_efe(wb, 2 * G * wb.M / (229.8 * KMS) ** 2, a0, xe, Ls), 2 * G * wb.M / (229.8 * KMS) ** 2), 0)
                gss = 1 + G * Q / r ** 2 / gn; z, wd = grade(gss, f)
                row["SS"] = dict(gamma=gss, fE=(gss - 1) / (dge / gn) if dge > 0 else float("nan"), z=z, grade=wd)
                g30 = 1 + 0  # sensitivity w = 30 km/s: SS R_A
                RA30 = 2 * G * wb.M / (30 * KMS) ** 2
                Q30 = max(Mph(dg_efe(wb, RA30, a0, xe, Ls), RA30), 0)
                row["SS_w30"] = dict(gamma=1 + G * Q30 / r ** 2 / gn, RA_AU=RA30 / AU)
                rows.append(row)
            RES["wb"][f][gk][scr] = rows
            P(f"  [{f}] g_ext {gk} {gx:.3e} (x_e {xe:.3f}), screen {scr}:")
            for row in rows:
                ms = row["MS|S-EFE|r_t"]; ml = row["MS|S-EFE|r_t,law"]; mi = row["MS|S-ISO|r_t,law"]; mt = row["MS|S-ISO|r_t"]
                bnd = " ; band-scaled MS S-EFE r_t " + "-".join(f"{q:.4f}" for q in ms["gamma_band"]) + " (" + "/".join(ms["grade_band"]) + \
                      "), S-ISO r_t,law " + "-".join(f"{q:.4f}" for q in mi["gamma_band"]) + " (" + "/".join(mi["grade_band"]) + ")"
                P(f"    s {row['s_kAU']:4.0f} kAU: gamma static EFE {row['gamma_static_EFE']:.4f}, isolated {row['gamma_iso']:.4f} | MS "
                  f"S-EFE r_t {ms['gamma']:.4f} ({ms['grade']}, f_EFE {ms['fE']:.3f}, R_D {ms['RD_kAU']:.2f} kAU) / r_t,law "
                  f"{ml['gamma']:.4f} ({ml['grade']}, f_EFE {ml['fE']:.3f}, R_D {ml['RD_kAU']:.2f}); S-ISO r_t {mt['gamma']:.4f} "
                  f"({mt['grade']}) / r_t,law {mi['gamma']:.4f} ({mi['grade']}, Q/M {mi['Q_over_Mb']:.3f}) | SS {row['SS']['gamma']:.6f} "
                  f"({row['SS']['grade']}); SS at w 30 km/s {row['SS_w30']['gamma']:.6f} (R_A {row['SS_w30']['RA_AU']:.2f} AU); a/g MS S-EFE r_t "
                  f"{ms['a_over_g']:.3f}, S-ISO r_t,law {mi['a_over_g']:.3f}" + bnd)

P("\n== The Sun at 1-200 AU (H5b): hosted extra field, no stabiliser (bare law), and with the screen as adopted")
LINES = dict(Q2=5.2e-27, gamma=2.3e-5, mars=1.40e-15)            # HSX5 SOURCES line 61; RHOC2 RESULT lines 25, 27
for f in FOOTS:
    a0 = A0[f]; RES["sun"][f] = {}
    for gk, gx in GEXT_SUN.items():
        xe = gx / a0; mue = xe / (1 + xe)
        RD = outer_root(lambda q: sunb.gN(q) + dg_iso(sunb, q, a0) - gx, 1e-3 * AU, 1e7 * AU)
        out = {}
        for rau in (1, 10, 38, 100, 200):
            r = rau * AU; gn = sunb.gN(r)
            d_bare = dg_iso(sunb, r, a0); d_scr = dg_iso(sunb, r, a0, LSTAR[f])
            out[rau] = dict(frac_bare=d_bare / gn, dg_bare=d_bare, frac_scr=d_scr / gn, dg_scr=d_scr)
        q2_edge = (1 - mue) * gx / RD                              # boundary tidal scale of the held region (upper estimate)
        RES["sun"][f][gk] = dict(RD_AU=RD / AU, pts=out, Q2_edge=q2_edge)
        P(f"  [{f}] {gk}: MS held edge r_t,law {RD / AU:.0f} AU (1-200 AU inside: isolated law there); extra/Newton bare: "
          + ", ".join(f"{k} AU {v['frac_bare']:.2e}" for k, v in out.items())
          + f"; extra field bare {out[1]['dg_bare']:.2e} m/s^2 (Mars line 1.40e-15); screened (L*) {out[1]['dg_scr']:.2e} m/s^2; "
          f"boundary tidal scale (1 - mu_e) g/R_D {q2_edge:.1e} s^-2 vs Park Q2 5.2e-27 (upper estimate, not a solved l = 2 term)")
P("  SS: the Sun's own charge only inside R_A = 0.034 AU (KSD1 line 73): at 1-200 AU the field is the host stream's "
  "focusing wake only: MVS1 RESULT lines 11-15 (Q_eff 8.5e-33 / 9.8e-33 s^-2; core <= 5.1e-3 / 5.9e-3 of Park's line)")

# ------------------------------------------------------------------ dwarfs (H5d): KSD1's eight classical, RB2's form-B Delta
P("\n== H5d dwarfs: KSD1's eight MW classical dSphs (ksd1.out lines 5-16 canonical, 42-53 alt; RB2 Delta lines 18-20 / 55-57)")
DW = {  # name: M_b, r12 pc, d kpc, w km/s, peri p16/p84 kpc (ksd1.out canonical block)
    "Carina": (1.02e6, 331, 107, 189, (78, 110)), "Draco": (6.01e5, 257, 82, 184, (44, 47)),
    "Fornax": (3.89e7, 927, 145, 133, (57, 71)), "Leo I": (9.12e6, 305, 262, 187, (44, 51)),
    "Leo II": (1.07e6, 197, 211, 103, (57, 74)), "Sculptor": (3.46e6, 298, 84, 186, (54, 55)),
    "Sextans": (5.25e5, 648, 89, 229, (69, 78)), "Ursa Minor": (6.03e5, 334, 72, 168, (38, 41))}
DB = {"canonical": {"Carina": 0.20, "Draco": 0.63, "Fornax": -0.09, "Leo I": -0.03, "Leo II": 0.28, "Sculptor": 0.20,
                    "Sextans": 0.50, "Ursa Minor": 0.57},
      "alt": {"Carina": 0.15, "Draco": 0.59, "Fornax": -0.13, "Leo I": -0.06, "Leo II": 0.24, "Sculptor": 0.16,
              "Sextans": 0.47, "Ursa Minor": 0.53}}
DN = {"canonical": {"Carina": 1.29, "Draco": 1.72, "Fornax": 0.68, "Leo I": 0.59, "Leo II": 1.15, "Sculptor": 1.00,
                    "Sextans": 2.02, "Ursa Minor": 1.77},
      "alt": {"Carina": 1.28, "Draco": 1.72, "Fornax": 0.68, "Leo I": 0.59, "Leo II": 1.15, "Sculptor": 0.99,
              "Sextans": 2.03, "Ursa Minor": 1.77}}
for f in FOOTS:
    a0 = A0[f]; RES["dwarfs"][f] = {}
    base = np.median([abs(v) / 2 for v in DB[f].values()])
    for start in ("S-EFE", "S-ISO"):
        for edge in ("r_t", "r_t,law"):
            res = {}
            for n, (M, r12, d, w, pp) in DW.items():
                b = Body(n, M, "plummer", r12 * pc); r = r12 * pc
                rp = 0.5 * (pp[0] + pp[1]) * kpc; gp = gmw(f, rp); xe = gmw(f, d * kpc) / a0
                Om2 = gp / rp; dg = (gmw(f, rp * 1.01) - gmw(f, rp * 0.99)) / (0.02 * rp)
                rJ = (G * b.M / max(Om2 - dg, 1e-60)) ** (1 / 3)
                h = hosted(b, r, a0, 0.0, gp, LSTAR[f], start, edge, rJ)   # RB2's static reference: law without host EFE
                boostB = 10 ** (DN[f][n] - DB[f][n])                       # g_B/g_N from RB2's Delta (KSD1)
                S = (h["dh"] / h["gN"]) / (boostB - 1)
                dlt = DN[f][n] - math.log10(1 + S * (boostB - 1))
                res[n] = dict(S=S, Delta_g=dlt, RD_pc=h["RD"] / pc, rJ_pc=rJ / pc, Q_over_Mb=h["Q"] / b.M)
            med = float(np.median([abs(v["Delta_g"]) / 2 for v in res.values()]))
            wd = "BETTER" if med < base - 0.05 else ("WORSE" if med > base + 0.05 else "SAME")
            RES["dwarfs"][f][f"MS|{start}|{edge}"] = dict(per=res, median_sigma_dex=med, record=base, word=wd)
            P(f"  [{f}] MS {start} {edge}: class median |log sigma_pred - log sigma_obs| {med:.3f} dex vs record (RB2 form B) "
              f"{base:.3f} -> {wd} ({med - base:+.3f}); S per dwarf " + ", ".join(f"{k} {v['S']:.2f}" for k, v in res.items()))
    medN = float(np.median([abs(v) / 2 for v in DN[f].values()]))
    wdN = "BETTER" if medN < base - 0.05 else ("WORSE" if medN > base + 0.05 else "SAME")
    RES["dwarfs"][f]["SS"] = dict(median_sigma_dex=medN, record=base, word=wdN)
    P(f"  [{f}] SS (no own charge: Newton, KSD1's tie members): {medN:.3f} dex vs {base:.3f} -> {wdN} ({medN - base:+.3f})")

# ------------------------------------------------------------------ solar-mass star at the Sun's place (H3 row 1)
P("\n== Solar-mass star (1.0 Msun, point mass) at 1, 2, 5, 10, 20, 30 kAU: f_EFE per reading (graded and measured field)")
star = Body("solar-mass star", 1.0, "point"); RES["star"] = {}
for f in FOOTS:
    a0 = A0[f]; RES["star"][f] = {}
    for gk, gx in GEXT_SUN.items():
        xe = gx / a0; RES["star"][f][gk] = {}
        for scr in ("as adopted", "below 200 AU (bare law at kAU)"):
            Ls = LSTAR[f] if scr == "as adopted" else None
            rows = []
            RAs = 2 * G * star.M / (229.8 * KMS) ** 2
            Qs = max(Mph(dg_efe(star, RAs, a0, xe, Ls), RAs), 0)
            for s in (1e3, 2e3, 5e3, 1e4, 2e4, 3e4):
                r = s * AU; gn = star.gN(r); dge = dg_efe(star, r, a0, xe, Ls)
                row = dict(s_kAU=s / 1e3, efe_over_N=dge / gn, big=bool(dge / gn > 0.1))
                for start in ("S-EFE", "S-ISO"):
                    for edge in ("r_t", "r_t,law"):
                        h = hosted(star, r, a0, xe, gx, Ls, start, edge)
                        row[f"MS|{start}|{edge}"] = dict(fE=h["fE"], fI=h["fI"], RD_kAU=h["RD"] / AU / 1e3)
                row["SS"] = dict(fE=(G * Qs / r ** 2) / dge if dge > 0 else float("nan"))
                rows.append(row)
            RES["star"][f][gk][scr] = rows
            P(f"  [{f}] {gk} {gx:.3e}, screen {scr}: " + "; ".join(
                f"{q['s_kAU']:.0f} kAU extra/N {q['efe_over_N']:.2e} f_EFE MS S-EFE r_t {q['MS|S-EFE|r_t']['fE']:.3f} "
                f"r_t,law {q['MS|S-EFE|r_t,law']['fE']:.3f} S-ISO r_t {q['MS|S-ISO|r_t']['fE']:.3f} r_t,law "
                f"{q['MS|S-ISO|r_t,law']['fE']:.3f} SS {q['SS']['fE']:.1e}" for q in rows))

# ------------------------------------------------------------------ word tally (H5 lines, applied to the printed shares)
# KEPT: f_EFE >= 0.9 at every graded radius of every named system whose static extra pull exceeds 10 per cent of Newton;
# STRIPPED: f_EFE < 0.5 there (applied at every graded radius, the stricter use); WEAKENED otherwise. Sun-place systems
# use the graded field 1.778e-10; the measured 2.32e-10 is printed as a sensitivity. Fornax is optional (H3): words are
# given with the eight required systems, and with Fornax added.
P("\n== Word tally per footing and reading (H5 lines; graded field for the Sun-place systems)")
REQ = ["Pal 3", "Pal 4", "Pal 14", "Crater", "Pyxis", "Draco", "Segue 1"]
def cells_of(f, scr):
    return {n: [c for c in RES["systems"][n][f]["cells"] if c["screen"] == scr] for n in RES["systems"]}
def lane_word(per):
    fs = [x for v in per.values() for x in v]
    big = [b for v in per.values() for b in [True] * len(v)]
    return word_of(fs, big) if fs else "LINES DO NOT APPLY"
for f in FOOTS:
    RES["words"][f] = {}
    for scr, scr_wb in (("as adopted", "as adopted"), ("off", "below 200 AU (bare law at kAU)")):
        cs = cells_of(f, scr)
        variants = [("MS", st, ed) for st in ("S-EFE", "S-ISO") for ed in ("r_t", "r_t,law")] + [("SS", None, None)]
        for rd, st, ed in variants:
            key = f"{rd}|{st}|{ed}|screen {scr}" if rd == "MS" else f"SS|screen {scr}"
            per = {}
            for n, cl in cs.items():
                per[n] = [(c["MS"][f"{st}|{ed}"]["fE_end"] if rd == "MS" else c["SS"]["fE"]) for c in cl if c["big"]]
            for nm, rows in (("wide binary", RES["wb"][f]["graded"][scr_wb]), ("solar-mass star", RES["star"][f]["graded"][scr_wb])):
                vals = []
                for q in rows:
                    big = (q["gamma_static_EFE"] - 1 > 0.1) if nm == "wide binary" else q["big"]
                    if not big: continue
                    vals.append(q[f"MS|{st}|{ed}"]["fE"] if rd == "MS" else q["SS"]["fE"])
                per[nm] = vals
            per_word = {n: (word_of(v, [True] * len(v)) if v else "LINES DO NOT APPLY") for n, v in per.items()}
            req = {n: v for n, v in per.items() if n != "Fornax"}
            w8, w9 = lane_word(req), lane_word(per)
            RES["words"][f][key] = dict(per_system=per_word, word_required=w8, word_with_fornax=w9)
            P(f"  [{f}] {key}: {w8} (with Fornax: {w9}); " + ", ".join(f"{n} {w}" for n, w in per_word.items()))

# ------------------------------------------------------------------ mutation bite
if MUT:
    check("M_fall_rate", False, "MUTATE: fall rate printed without the held charge (a/g = 1)")
P(f"\n{len(CHK) - len(FAILS)}/{len(CHK)} checks pass" + (" (MUTATE run: failures are required)" if MUT else ""))
open(os.path.join(HERE, f"F_TABLE_HOSTED{TAG}.tsv"), "w").write("\n".join(TSV) + "\n")
json.dump(RES, open(os.path.join(HERE, f"mbf4_estimates{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"mbf4_estimates{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
