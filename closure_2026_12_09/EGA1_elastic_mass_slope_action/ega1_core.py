#!/usr/bin/env python3
"""EGA1 core (FROZEN_CRITERIA.md sections 2-4, 6): reciprocity test, K0, K2, MUTATE, G10a (PD1 / QX8 SPARC grader),
G10c (LAW2's measured rows, LCU1's grade), and the spherical estimates beside (Pal 4, Milky Way curve).
Members: B (form B), V (P (P + g_N) = a0 X), VA (P = P_B(u) - u phi''(u) - (r/2) d phi'(X)/dr, phi' = k sqrt(a0 X),
k = -2 sqrt 2), EG (g_N + sqrt(a_V X), a_V = c H0 / 6, H0 70; RVL1's constant).
X = G d(M_b r)/dr / r^2 = g_N (1 + s), s = dln M_b / dln r.
    python3 -B ega1_core.py  -> ega1_core.json / .out.  Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, math, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = []; RES = dict(lane="EGA1", part="core", K0={}, K2={}, MUTATE={}, reciprocity={}, G10a={}, G10c={}, beside={})
def P(s=""): print(s, flush=True); OUT.append(str(s))
SQ2 = math.sqrt(2.0); K_VA = -2 * SQ2
CL = 2.99792458e8; MPC = 3.0856775814913673e22; PC = 3.0856775814913673e16

# ------------------------------------------------------------------ the members, on (g_N, X, and for VA dX/dlnr)
def P_B(u, a0): u = np.maximum(np.asarray(u, float), 0.0); return 0.5 * (-u + np.sqrt(u * u + 4 * a0 * u))
def g_B(u, a0): return np.maximum(u, 0.0) + P_B(u, a0)
def g_V(u, X, a0): u = np.maximum(np.asarray(u, float), 0.0); X = np.maximum(np.asarray(X, float), 0.0); return u + 0.5 * (-u + np.sqrt(u * u + 4 * a0 * X))
def g_VA(u, X, dlnX, a0, k=K_VA):
    """spherical field equation of the VA action: P_B(u) - u phi''(u) - (r/2) d phi'(X)/dr, phi'(X) = k sqrt(a0 X);
    (r/2) d phi'/dr = (k/4) sqrt(a0 X) dlnX/dlnr."""
    u = np.maximum(np.asarray(u, float), 0.0); X = np.maximum(np.asarray(X, float), 0.0)
    return u + P_B(u, a0) - 0.5 * k * np.sqrt(a0 * u) - 0.25 * k * np.sqrt(a0 * X) * dlnX
def g_EG(u, X, aV): u = np.maximum(np.asarray(u, float), 0.0); return u + np.sqrt(aV * np.maximum(X, 0.0))

# ------------------------------------------------------------------ 1. reciprocity (section 3), dimensionless G = a0 = 1
r = np.geomspace(1e-3, 1e4, 24000); lr = np.log(r); dr = np.gradient(r)
def cumM(rho): f = 4 * math.pi * r ** 2 * rho; return np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(r))])
rho0 = 1.0 / (2 * math.pi) * 0.5 / (r * (r + 0.5) ** 3) + 0.004 / (1 + (r / 2.0) ** 2) * 0.5 * (1 - np.tanh((r - 25.0) / 3.0))
CEN = np.geomspace(0.3, 12.0, 9)
def shell(s): w = 0.15 * s; b = np.exp(-0.5 * ((r - s) / w) ** 2); return b / float(cumM(b)[-1])
BAS = [shell(s) for s in CEN]
def field(rho, member):
    M = cumM(rho); u = M / r ** 2; X = u + 4 * math.pi * rho * r
    if member == "B": g = g_B(u, 1.0)
    elif member == "V": g = g_V(u, X, 1.0)
    elif member == "EG": g = g_EG(u, X, 1.0)
    elif member == "VA": g = g_VA(u, X, np.gradient(np.log(np.maximum(X, 1e-300)), lr), 1.0)
    else: raise ValueError(member)
    gi = 0.5 * (g[1:] + g[:-1]) * np.diff(r); Phi = -np.concatenate([np.cumsum(gi[::-1])[::-1], [0.0]])   # Phi(r) = -int_r^L g
    return Phi
def response(member, eps=1e-6):
    n = len(BAS); K = np.zeros((n, n)); W = [4 * math.pi * r ** 2 * b * dr for b in BAS]
    for j in range(n):
        Pp = field(rho0 + eps * BAS[j], member); Pm = field(rho0 - eps * BAS[j], member)
        for i in range(n): K[i, j] = float(np.sum(W[i] * (Pp - Pm))) / (2 * eps)
    a = float(np.max(np.abs(K - K.T)) / np.max(np.abs(K))); return a, K
P("1. Reciprocity: K_ij = dPhi_i / dm_j on 9 smooth shells (0.3-12 units, G = a0 = 1), Phi -> 0 at r = 1e4.")
for m in ("B", "V", "EG", "VA"):
    a, K = response(m); w = "SYMMETRIC" if a <= 1e-6 else ("ASYMMETRIC" if a >= 1e-3 else "UNDECIDED")
    i, j = np.unravel_index(np.argmax(np.abs(K - K.T)), K.shape)
    RES["reciprocity"][m] = dict(asym=a, word=w, worst=[CEN[i], CEN[j], K[i, j], K[j, i]])
    P(f"  {m:3s}: max |K - K^T| / max |K| = {a:.2e} -> {w}  (worst pair r {CEN[i]:.2f}, {CEN[j]:.2f}: {K[i, j]:+.5f} vs {K[j, i]:+.5f})")
# the same with a twice-finer grid on V (numerics cannot be the source of the asymmetry)
r_keep = r; r = np.geomspace(1e-3, 1e4, 48000); lr = np.log(r); dr = np.gradient(r)
rho0 = 1.0 / (2 * math.pi) * 0.5 / (r * (r + 0.5) ** 3) + 0.004 / (1 + (r / 2.0) ** 2) * 0.5 * (1 - np.tanh((r - 25.0) / 3.0)); BAS = [shell(s) for s in CEN]
aB2 = response("B")[0]; aV2 = response("V")[0]; RES["reciprocity"]["fine_grid"] = dict(B=aB2, V=aV2)
P(f"  grid x2: B {aB2:.2e}, V {aV2:.2e}")

# ------------------------------------------------------------------ 2. K0 and K2 (algebraic)
y = np.geomspace(1e-8, 1e8, 400); u = y.copy(); dl0 = -2.0 * np.ones_like(u)          # point mass: X = u, dlnX/dlnr = -2
k0V = float(np.max(np.abs(g_V(u, u, 1.0) / g_B(u, 1.0) - 1))); k0VA = float(np.max(np.abs(g_VA(u, u, dl0, 1.0) / g_B(u, 1.0) - 1)))
nub = 0.5 + np.sqrt(0.25 + 1 / y); k0n = float(np.max(np.abs(g_B(u, 1.0) / (u * nub) - 1)))
RES["K0"]["point_mass"] = dict(V=k0V, VA=k0VA, B_vs_nu=k0n, pass_=max(k0V, k0VA, k0n) <= 1e-12)
P(f"2. K0 point mass on y 1e-8..1e8: |V/B - 1| {k0V:.1e}, |VA/B - 1| {k0VA:.1e}, |B / (g_N nu_B) - 1| {k0n:.1e} -> {'PASS' if RES['K0']['point_mass']['pass_'] else 'FAIL'}")
ud = 1e-8; X1 = 2 * ud; dl1 = -1.0                                                        # M ∝ r: X = 2 u, X ∝ r^-1
rV = float((g_V(ud, X1, 1.0) - ud) / P_B(ud, 1.0)); rVA = float((g_VA(ud, X1, dl1, 1.0) - ud) / P_B(ud, 1.0)); rEG = float(math.sqrt(X1) / math.sqrt(ud))
RES["K2"] = dict(V=rV, VA=rVA, EG=rEG, target=SQ2, pass_=abs(rV / SQ2 - 1) <= 1e-3 and abs(rVA / SQ2 - 1) <= 1e-3)
P(f"   K2 planted M ∝ r at y = 1e-8: phantom / form B's: V {rV:.5f}, VA {rVA:.5f}, EG {rEG:.5f}; sqrt 2 = {SQ2:.5f} -> {'PASS' if RES['K2']['pass_'] else 'FAIL'}")
# VA's deep phantom / form B's for power laws M ∝ r^p, against EG / V's sqrt(1 + p)
pp_ = np.array([0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0])
va_p = [float((g_VA(ud, (1 + p) * ud, p - 2, 1.0) - ud) / P_B(ud, 1.0)) for p in pp_]
RES["K2"]["power_law"] = dict(p=pp_.tolist(), VA=va_p, V=np.sqrt(1 + pp_).tolist())
P("   deep phantom ratio by p (M ∝ r^p):  p " + " ".join(f"{p:5.2f}" for p in pp_) + "\n      V = EG sqrt(1+p): " + " ".join(f"{math.sqrt(1 + p):5.3f}" for p in pp_) + "\n      VA:              " + " ".join(f"{v:5.3f}" for v in va_p))

# ------------------------------------------------------------------ 3. G10a (PD1 / QX8 SPARC grader)
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
_cwd = os.getcwd(); os.chdir(os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
import law2_core as C                                                                  # noqa: E402
os.chdir(_cwd)
LC = C.LC; G, MSUN, KPC = C.G, C.MSUN, C.KPC; A0 = C.A0; AV = CL * 70.0 * 1e3 / MPC / 6
CL6 = os.path.join(REPO, "closure_2026_11_06"); sys.path.insert(0, os.path.join(CL6, "QX8_sparc_exact_field")); a_ = sys.argv; sys.argv = [a_[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8                                                                  # noqa: E402
sys.argv = a_
GALS = Q8.load_sparc(); lU, lN = np.log(Q8.UPS), np.log(Q8.NODES)
PRE = {f: [np.array([np.interp(lU, lN, T[:, j]) for j in range(T.shape[1])]) for T in (np.load(os.path.join(Q8.PARTS, f, f"{i:03d}.npz"), allow_pickle=False)["T"] for i in range(len(GALS)))] for f in ("canonical", "alt")}
def pooled(lgp_of):
    wr2 = wr = ws = 0.0
    for i, q in enumerate(GALS):
        lgp = lgp_of(i, q); OK, W = q["OK"], q["W"]; rr = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
        a2 = (Wm * rr * rr).sum(0); a1 = (Wm * rr).sum(0); a0_ = Wm.sum(0); k = int(np.argmin(a2 / np.maximum(a0_, 1e-300))); wr2 += a2[k]; wr += a1[k]; ws += a0_[k]
    return dict(rms=float(math.sqrt(wr2 / ws)), mean=float(wr / ws))
def sparc_X(q, zero_slope=False):
    R = q["Rm"][:, None]; GB = np.maximum(q["GB"], 0.0)
    if zero_slope: return GB, GB, -2.0 * np.ones_like(GB)
    M = GB * R ** 2 / G; X = np.maximum(G * np.gradient(M * R, q["Rm"], axis=0) / R ** 2, 0.0)
    dlnX = np.gradient(np.log(np.maximum(X, 1e-300)), np.log(q["Rm"]), axis=0)
    return GB, X, dlnX
def g_VA_reg(q, a0):
    """beside (DEPARTURES D3): X floored at 0.1 g_N and dlnX/dlnr clipped to [-6, 4] before VA's derivative term."""
    GB, X, _ = sparc_X(q); X = np.maximum(X, 0.1 * GB); dl = np.clip(np.gradient(np.log(np.maximum(X, 1e-300)), np.log(q["Rm"]), axis=0), -6.0, 4.0)
    return g_VA(GB, X, dl, a0)
L10 = lambda g: np.log10(np.maximum(g, 1e-300))
P(""); P("3. G10a: PD1 / QX8's SPARC grader (175 galaxies, Upsilon refit, pooled weighted rms; line 0.0660):")
pd = json.load(open(os.path.join(REPO, "closure_2026_11_09", "PD1_phantom_is_dust", "pd1.json")))
for f in ("canonical", "alt"):
    a0 = A0[f]; row = {}
    ex = pooled(lambda i, q: L10(g_B(np.maximum(q["GB"], 0), a0)) + PRE[f][i]); rec = pd[f]["P2_SPARC"]["L0"]["all"]["rms"]
    RES["K0"][f"G10a_formB_exact_{f}"] = dict(value=ex["rms"], record=rec, pass_=abs(ex["rms"] - rec) <= 1e-4)
    row["B_alg"] = pooled(lambda i, q: L10(g_B(np.maximum(q["GB"], 0), a0)))
    row["V_alg"] = pooled(lambda i, q: L10(g_V(*sparc_X(q)[:2], a0)))
    row["VA_alg"] = pooled(lambda i, q: L10(g_VA(*sparc_X(q), a0)))
    row["VA_reg"] = pooled(lambda i, q: L10(g_VA_reg(q, a0)))                                              # D: X >= 0.1 g_N, |dlnX| clipped
    row["V_exact_tab"] = pooled(lambda i, q: L10(g_V(*sparc_X(q)[:2], a0)) + PRE[f][i])
    row["V_s0"] = pooled(lambda i, q: L10(g_V(*sparc_X(q, True)[:2], a0)))                                  # MUTATE
    row["V_a0x2"] = pooled(lambda i, q: L10(g_V(*sparc_X(q)[:2], 2 * a0)))
    if f == "canonical": row["EG_K1"] = pooled(lambda i, q: L10(g_EG(*sparc_X(q)[:2], AV)))
    for k_, v in row.items(): v["word"] = "PASSES" if v["rms"] <= 0.0660 else "FAILS"
    RES["G10a"][f] = row
    P(f"  [{f}] K0 form B exact-field {ex['rms']:.5f} vs PD1 {rec:.5f} -> {'PASS' if abs(ex['rms'] - rec) <= 1e-4 else 'FAIL'}")
    for k_, v in row.items(): P(f"  [{f}] {k_:12s} rms {v['rms']:.5f} mean {v['mean']:+.4f} -> {v['word']}")
    RES["MUTATE"][f"G10a_s0_equals_B_{f}"] = dict(d=abs(row["V_s0"]["rms"] - row["B_alg"]["rms"]), pass_=abs(row["V_s0"]["rms"] - row["B_alg"]["rms"]) <= 1e-12)
    RES["MUTATE"][f"G10a_a0x2_moves_{f}"] = dict(d=row["V_a0x2"]["rms"] - row["V_alg"]["rms"], pass_=abs(row["V_a0x2"]["rms"] - row["V_alg"]["rms"]) > 1e-3)
RES["K1_G10a_EG"] = dict(value=RES["G10a"]["canonical"]["EG_K1"]["rms"], rvl1=0.0960, pass_=abs(RES["G10a"]["canonical"]["EG_K1"]["rms"] - 0.0960) <= 5e-5)
P(f"  K1 EG G10a {RES['K1_G10a_EG']['value']:.5f} vs RVL1 0.0960 -> {'PASS' if RES['K1_G10a_EG']['pass_'] else 'FAIL'}")
# where does s sit at SPARC's outer points (information)
sv = []
for q in GALS:
    j = Q8.UPS.tolist().index(0.5) if 0.5 in Q8.UPS.tolist() else 20; GB = np.maximum(q["GB"][:, j], 0); R = q["Rm"]; M = GB * R ** 2 / G
    s = np.gradient(np.log(np.maximum(M, 1e-300)), np.log(R)); sv.append(float(np.median(s[-3:])))
RES["beside"]["SPARC_outer_s_median"] = float(np.median(sv)); P(f"  SPARC's last three points: median s = dlnM_b/dlnr {np.median(sv):.3f} (Upsilon 0.5)")

# ------------------------------------------------------------------ 4. G10c (LAW2's rows, LCU1's grade)
def expM(R, Rd): x = R / Rd; return 1 - (1 + x) * np.exp(-x)
def exp_s(R, Rd): x = R / Rd; return x * x * np.exp(-x) / max(expM(R, Rd), 1e-300)
def hi_scale(MHI):
    """Wang+2016 D_HI; exponential Sigma_HI with Sigma(R_HI) = 1 Msun/pc^2; returns R_g in kpc."""
    RHI = 0.5 * 10 ** (0.506 * math.log10(MHI) - 3.293) * 1e3                     # pc
    f = lambda Rg: MHI / (2 * math.pi * Rg * Rg) * math.exp(-RHI / Rg) - 1.0
    lo, hi = 1.0, 1e6
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if f(mid) > 0: hi = mid
        else: lo = mid
    return math.sqrt(lo * hi) / 1e3
def slope_of(o, R_kpc=None):
    R = o["R_kpc"] if R_kpc is None else R_kpc; Ms, Mg = max(o["Ms"], 0.0), max(o["Mgas"], 0.0); Rds = max(o["rh"], 0.05) / 1.678
    parts = []
    if Ms > 0: parts.append((Ms * expM(R, Rds), exp_s(R, Rds)))
    if Mg > 0: Rg = hi_scale(Mg / 1.33); parts.append((Mg * expM(R, Rg), exp_s(R, Rg)))
    Mt = sum(m for m, _ in parts); return sum(m * s for m, s in parts) / Mt if Mt > 0 else 0.0
O = C.build(); HS = {o["name"]: o["s"] for o in LC["HOBJ"]}; SS = {k: v["s"] for k, v in LC["SOBJ"].items()}
def lobj(o):
    s = HS.get(o["name"], SS.get(o["name"], 0.20))
    return dict(name=o["name"], R=np.array([o["R_kpc"]]), gbar=np.array([o["gbar"]]), gobs=np.array([o["gobs"]]), rh=max(o["rh"], 0.05), s=s, src=o)
GRP = ("HUD", "FRIDA", "AGC114905", "SPARC"); GR = {g: [lobj(o) for o in O if o["group"] == g] for g in GRP}
for g in GRP:
    for x in GR[g]:
        o = x["src"]; x["slope"] = slope_of(o); h = 1e-3
        sp, sm = slope_of(o, o["R_kpc"] * (1 + h)), slope_of(o, o["R_kpc"] * (1 - h))
        # dlnX/dlnr with X = G M (1 + s) / r^2 and M(R) from the profile: s - 2 + dln(1 + s)/dlnr
        x["dlnX"] = x["slope"] - 2 + (math.log(1 + sp) - math.log(1 + sm)) / (2 * h)
def pred(x, member, f):
    u = float(x["gbar"][0]); a0 = A0[f]; s = x["slope"]
    if member == "B": return float(g_B(u, a0))
    if member == "V": return float(g_V(u, u * (1 + s), a0))
    if member == "V_s0": return float(g_V(u, u, a0))
    if member == "VA": return float(g_VA(u, u * (1 + s), x["dlnX"], a0))
    if member == "EG_point": return float(g_EG(u, u, AV))
    if member == "EG_slope": return float(g_EG(u, u * (1 + s), AV))
P(""); P("4. G10c on LAW2's measured rows (LCU1's grade; FITS / FAILS LOW / FAILS HIGH / NO VERDICT); slope s at the measured radius from the frozen profile:")
for g in GRP: P(f"   {g}: s median {np.median([x['slope'] for x in GR[g]]):.3f} [{np.min([x['slope'] for x in GR[g]]):.3f}, {np.max([x['slope'] for x in GR[g]]):.3f}] over {len(GR[g])}")
RES["G10c"]["slopes"] = {g: dict(median=float(np.median([x["slope"] for x in GR[g]])), each={x["name"]: x["slope"] for x in GR[g]}) for g in GRP}
for f in ("canonical", "alt"):
    for member in ("B", "V", "VA", "V_s0") + (("EG_point", "EG_slope") if f == "canonical" else ()):
        row = {}
        for g in ("HUD", "FRIDA", "SPARC"):
            objs = GR[g]; ref = np.array([math.log10(pred(x, member, f)) for x in objs]); obs = np.array([float(np.log10(x["gobs"][0])) for x in objs])
            rr_ = LC["grade"](objs, None, ref, obs, 11); row[g] = dict(median=rr_["median"], word=rr_["word"], p_low=rr_["p_low"], n=rr_["n"])
        xa = GR["AGC114905"][0]; Dd = float(np.log10(xa["gobs"][0]) - math.log10(pred(xa, member, f))); row["AGC114905"] = dict(Delta=Dd, s=xa["s"], inside=abs(Dd) <= 2 * xa["s"])
        ok = row["HUD"]["word"] == "FITS" and row["FRIDA"]["word"] == "FITS" and row["AGC114905"]["inside"]
        bad = row["HUD"]["word"].startswith("FAILS") or row["FRIDA"]["word"].startswith("FAILS") or not row["AGC114905"]["inside"]
        row["word"] = "PASSES" if ok else ("FAILS" if bad else "NOT DECIDED"); RES["G10c"][f"{member}|{f}"] = row
        P(f"  [{f}] {member:9s} HUD {row['HUD']['median']:+.3f} {row['HUD']['word']}; FRIDA {row['FRIDA']['median']:+.3f} {row['FRIDA']['word']}; SPARC R5 {row['SPARC']['median']:+.3f} {row['SPARC']['word']}; "
          f"AGC 114905 {row['AGC114905']['Delta']:+.3f} (2s {2 * row['AGC114905']['s']:.2f}) -> G10c {row['word']}")
for f, rec in (("canonical", -0.507), ("alt", -0.545)):
    m = RES["G10c"][f"B|{f}"]["HUD"]["median"]; RES["K0"][f"G10c_B_HUD_{f}"] = dict(value=m, record=rec, pass_=abs(m - rec) <= 0.0005)
    d0 = abs(RES["G10c"][f"V_s0|{f}"]["HUD"]["median"] - m); RES["MUTATE"][f"G10c_s0_equals_B_{f}"] = dict(d=d0, pass_=d0 <= 1e-12)
RES["K1_G10c_EG"] = dict(value=RES["G10c"]["EG_point|canonical"]["HUD"]["median"], rvl1=-0.570, pass_=abs(RES["G10c"]["EG_point|canonical"]["HUD"]["median"] + 0.570) <= 0.0005)
P(f"  K0 form B HUD {RES['K0']['G10c_B_HUD_canonical']['value']:+.4f} / {RES['K0']['G10c_B_HUD_alt']['value']:+.4f} vs -0.507 / -0.545; K1 EG (point, as RVL1) {RES['K1_G10c_EG']['value']:+.4f} vs -0.570 -> "
  f"{'PASS' if RES['K0']['G10c_B_HUD_canonical']['pass_'] and RES['K0']['G10c_B_HUD_alt']['pass_'] and RES['K1_G10c_EG']['pass_'] else 'FAIL'}")

# ------------------------------------------------------------------ 5. spherical estimates beside (no word moves on these)
# Pal 4: Plummer, M 3e4 Msun, measured at 70 pc (RVL1's numbers), r_h 23 pc -> a = r_h / 1.305
Mp, rP, aP = 3e4 * MSUN, 70 * PC, 23 * PC / 1.305; sP = 3 * aP ** 2 / (rP ** 2 + aP ** 2)
uP = G * Mp * (rP ** 3 / (rP ** 2 + aP ** 2) ** 1.5) / rP ** 2
RES["beside"]["Pal4_isolated"] = dict(s=sP, gN=uP, V_over_B={f: float(g_V(uP, uP * (1 + sP), A0[f]) / g_B(uP, A0[f])) for f in A0})
P(""); P(f"5. Pal 4 (isolated spherical, beside; the record's G6 is set by the external field): s {sP:.3f}, g_N {uP:.2e}; V/B total g " + ", ".join(f"{f} {v:.4f}" for f, v in RES['beside']['Pal4_isolated']['V_over_B'].items()))
# Milky Way curve (spherical reading of a simple model; information): bulge Hernquist 1e10 / 0.7 kpc, star disc 5e10 / 2.6 kpc, gas 1e10 / 7 kpc
Rg_ = np.array([6.0, 8.0, 12.0, 16.0, 20.0, 25.0]) * KPC
def Mmw(R):
    Rk = R / KPC; return MSUN * (1e10 * Rk ** 2 / (Rk + 0.7) ** 2 + 5e10 * expM(Rk, 2.6) + 1e10 * expM(Rk, 7.0))
Mv = Mmw(Rg_); sM = (np.log(Mmw(Rg_ * 1.001)) - np.log(Mmw(Rg_ * 0.999))) / (2 * math.log(1.001)); uM = G * Mv / Rg_ ** 2
RES["beside"]["MW_curve"] = {f: dict(R_kpc=(Rg_ / KPC).tolist(), s=sM.tolist(), V_over_B_vc=np.sqrt(g_V(uM, uM * (1 + sM), A0[f]) / g_B(uM, A0[f])).tolist()) for f in A0}
P("   Milky Way (spherical model, beside): R " + " ".join(f"{x:5.1f}" for x in Rg_ / KPC) + " kpc; s " + " ".join(f"{x:5.3f}" for x in sM) + "; v_c V/B canonical " + " ".join(f"{x:5.3f}" for x in RES['beside']['MW_curve']['canonical']['V_over_B_vc']))

ok = all(v["pass_"] for v in RES["K0"].values()) and RES["K2"]["pass_"] and all(v["pass_"] for v in RES["MUTATE"].values()) and RES["K1_G10a_EG"]["pass_"] and RES["K1_G10c_EG"]["pass_"] \
    and RES["reciprocity"]["B"]["word"] == "SYMMETRIC"
RES["controls_pass"] = bool(ok); P(""); P(f"Controls (K0, K1 G10a/G10c, K2, MUTATE, reciprocity on B): {'ALL PASS' if ok else 'A CONTROL FAILED'}")
json.dump(RES, open(os.path.join(HERE, "ega1_core.json"), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else (bool(x) if isinstance(x, np.bool_) else float(x)))
open(os.path.join(HERE, "ega1_core.out"), "w").write("\n".join(OUT) + "\n")
