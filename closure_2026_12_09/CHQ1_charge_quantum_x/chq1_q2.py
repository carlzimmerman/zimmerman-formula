"""CHQ1 Q2: does X stay smooth inside galaxies?  Coherence numbers, then (if CLUMPS) G10a with X halos added on the
record's grader (QX8 loader, KLP2 statistic and line, Upsilon refit over QX8's grid), the HUD offsets with X added,
and the Milky Way / solar-system X numbers for the card.  Spec: FROZEN_CRITERIA.md.
usage: python3 -B chq1_q2.py [MUTATE]   (MUTATE: M_X x 10)  -> chq1_q2[_MUTATE].json/.out
Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.  No network."""
import os, sys, io, csv, math, contextlib
import numpy as np
import chq1_guard as GD

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"; TAG = "_MUTATE" if MUT else ""
REPO = os.path.abspath(os.path.join(GD.HERE, "..", ".."))
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)

# ---------------- SI constants
G, C, HBAR, H_PL = 6.674e-11, 2.998e8, 1.0546e-34, 6.626e-34
EV = 1.602e-19; GEV_KG = 1e9 * EV / C ** 2; MSUN = 1.989e30; KPC = 3.0857e19; PC = KPC / 1e3; AU = 1.496e11
MP = 0.938272
MX_GEV = 5.0332                         # Planck share, c_T = 1 (chq1_q1); 5.0732 for the record's share
MX = MX_GEV * GEV_KG
SHARE = 5.41 * (10.0 if MUT else 1.0)
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt")
h = 0.674; H0 = 100 * h * 1e3 / (KPC * 1e3); RHO_C = 3 * H0 ** 2 / (8 * math.pi * G)
def nuB(y): y = np.asarray(y, float); return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-300))
def law(gN, a0):
    gN = np.asarray(gN, float); return np.where(gN > 0, gN * nuB(np.maximum(gN, 1e-300) / a0), gN)

res = dict(share=SHARE, mX_GeV=MX_GEV)

# ================================================================= 1. coherence numbers
GD.disk_ok("q2 coherence")
P(f"CHQ1 Q2 {'MUTATE (X halo mass x 10)' if MUT else 'main'}: m_X = {MX_GEV} GeV")
rows = []
for rho_msun_pc3 in (0.01, 0.1):
    rho = rho_msun_pc3 * MSUN / PC ** 3
    for v_kms in (30, 100, 200):
        v = v_kms * 1e3
        lam = H_PL / (MX * v); n = rho / MX; occ = n * lam ** 3
        mc = (rho * H_PL ** 3 / v ** 3) ** 0.25 / (EV / C ** 2)          # eV
        kJ = (16 * math.pi * G * rho * MX ** 2 / HBAR ** 2) ** 0.25; lJ = 2 * math.pi / kJ
        rows.append(dict(rho=rho_msun_pc3, v=v_kms, lam_dB_m=lam, occ=occ, m_c_eV=mc, jeans_m=lJ))
        P(f"  rho {rho_msun_pc3:5.2f} Msun/pc^3, v {v_kms:3d} km/s: lambda_dB {lam:.2e} m, n lambda^3 {occ:.1e}, "
          f"largest condensing mass {mc:.2f} eV ({MX_GEV*1e9/mc:.1e} x below m_X), quantum Jeans length {lJ:.1e} m")
res["coherence"] = rows
# primordial fine-grained occupation (Liouville): f = n (h / (m sigma))^3 is constant after kinetic decoupling
rhoX0 = 5.364 * 4.2e-28 * (0.02237 / 0.02236)          # record rho_b0 = 4.2e-28 kg/m^3 (wave 8) x share
T0 = 2.348e-4                                            # eV
prim = []
for Tkd in (1e-3, 1.0):                                  # GeV
    sig0 = math.sqrt(Tkd / MX_GEV) * (T0 / (Tkd * 1e9)) * C
    f = (rhoX0 / MX) * (H_PL / (MX * sig0)) ** 3
    prim.append(dict(T_kd_GeV=Tkd, sigma0_m_s=sig0, occupation=f))
    P(f"  primordial (T_kd = {Tkd:g} GeV): sigma_v today {sig0:.2e} m/s, fine-grained occupation {f:.1e} (coarse-graining only lowers it)")
res["primordial"] = prim
# self-interaction: dark baryon, geometric 4 pi / Lambda_D^2 with Lambda_D = m_X / C_p (chq1_q1 calibration)
CP = 6.5841; LamD = MX_GEV / CP; GEV2_CM2 = 3.894e-28
sig = 4 * math.pi / LamD ** 2 * GEV2_CM2; som = sig / (MX * 1e3)
P(f"  self-interaction (dark baryon, Lambda_D = {LamD:.3f} GeV): sigma {sig:.2e} cm^2, sigma/m {som:.1e} cm^2/g "
  f"(line ~1 cm^2/g): collisionless")
res["self_interaction"] = dict(LamD=LamD, sigma_cm2=sig, sigma_over_m=som)
smooth_rows = sum(r["occ"] > 1 and r["m_c_eV"] * 1e-9 >= MX_GEV for r in rows)
WORD2 = "SMOOTH" if smooth_rows == len(rows) else ("WINDOW TOO NARROW" if smooth_rows else "CLUMPS")
P(f"Q2 WORD: {WORD2} (rows field-like: {smooth_rows} of {len(rows)})")
res["word"] = WORD2

# ================================================================= 2. X halos
def c200(M): return 10 ** (0.905 - 0.101 * np.log10(M / (1e12 / h)))
def r200(M): return (3 * M * MSUN / (4 * math.pi * 200 * RHO_C)) ** (1 / 3)
def mu(x): return np.log1p(x) - x / (1 + x)
def MX_enc(r, M, shape):
    R2 = r200(M)
    if shape == "nfw":
        c = c200(M); return M * mu(np.asarray(r) * c / R2) / mu(c)
    return M * np.minimum(np.asarray(r) / R2, 1.0) ** 3                   # uniform sphere floor
def gX(r, M, shape): return G * MX_enc(r, M, shape) * MSUN / np.asarray(r) ** 2

# ================================================================= 3. G10a with X halos (QX8 loader, KLP2 statistic)
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field")); _a = sys.argv; sys.argv = [_a[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8                                                       # noqa: E402
sys.argv = _a
GALS = Q8.load_sparc(); UPS = Q8.UPS
MASSIVE = [i for i, q in enumerate(GALS) if q["meta"]["Vflat"] >= 250.0]
LINE = {"canonical": dict(rms=0.05604648661757261 + 0.010, massive=0.037514303790206184 + 0.010),   # KLP2 (SOC1 copy)
        "alt": dict(rms=0.055825899993940685 + 0.010, massive=0.032597834214805194 + 0.010)}

_lU, _lN = np.log(Q8.UPS), np.log(Q8.NODES); _PRE = {}
def pre_T(foot):                                                          # KLP2's exact-field correction, copied
    if foot not in _PRE:
        _PRE[foot] = [np.array([np.interp(_lU, _lN, T[:, j]) for j in range(T.shape[1])])
                      for T in (np.load(os.path.join(Q8.PARTS, foot, f"{i:03d}.npz"), allow_pickle=False)["T"] for i in range(len(GALS)))]
    return _PRE[foot]

def stat(a0, shape, reading, share, foot=None):
    rows = []; PRE = pre_T(foot) if foot else None
    for gi, q in enumerate(GALS):
        Mb = UPS * q["meta"]["L36"] * 1e9 + 1.33 * q["meta"]["MHI"] * 1e9          # per Upsilon
        R = q["Rm"]
        gx = np.zeros_like(q["GB"]) if share == 0 else np.stack([gX(R, share * Mb[k], shape) for k in range(len(UPS))], 1)
        gp = law(q["GB"] + gx, a0) if reading == "faithful" else law(q["GB"], a0) + gx
        lgp = np.log10(np.maximum(gp, 1e-300)) + (PRE[gi] if foot else 0.0); OK, W = q["OK"], q["W"]
        r = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
        wr2 = (Wm * r * r).sum(0); wr = (Wm * r).sum(0); ws = Wm.sum(0)
        k = int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
        rows.append((wr2[k], wr[k], ws[k], UPS[k]))
    def pooled(idx):
        a = sum(rows[i][0] for i in idx); b = sum(rows[i][1] for i in idx); c = sum(rows[i][2] for i in idx)
        return dict(rms=math.sqrt(a / c), mean=b / c)
    return dict(all=pooled(range(len(rows))), massive=pooled(MASSIVE), U_median=float(np.median([r[3] for r in rows])),
                U_at_floor=int(sum(r[3] <= UPS[0] + 1e-9 for r in rows)), n=len(rows))

def word(s, foot):
    Ln = LINE[foot]
    c = [s["all"]["rms"] <= Ln["rms"], abs(s["all"]["mean"]) <= 0.05, s["massive"]["rms"] <= Ln["massive"], abs(s["massive"]["mean"]) <= 0.05]
    return "PASSES" if all(c) else "FAILS"

g10 = {}
for foot in FOOTS:
    GD.disk_ok(f"g10a {foot}")
    a0 = A0[foot]; g10[foot] = {}
    for tag, shape, reading, share in (("K0 (no X clustering)", "nfw", "faithful", 0.0), ("NFW faithful", "nfw", "faithful", SHARE),
                                       ("NFW outside the law", "nfw", "outside", SHARE), ("uniform faithful", "uniform", "faithful", SHARE),
                                       ("uniform outside the law", "uniform", "outside", SHARE)):
      for fld in ("algebraic", "exact field"):
        s = stat(a0, shape, reading, share, foot if fld == "exact field" else None); s["word"] = word(s, foot); g10[foot][tag + " | " + fld] = s
        P(f"[{foot}] G10a {fld:11s} {tag:24s}: rms {s['all']['rms']:.4f} (line {LINE[foot]['rms']:.4f}) mean {s['all']['mean']:+.4f}  "
          f"massive {s['massive']['rms']:.4f}/{s['massive']['mean']:+.4f}  U median {s['U_median']:.2f} (at grid floor 0.30: {s['U_at_floor']}/{s['n']})  -> {s['word']}")
res["G10a"] = g10
k0ok = all(abs(g10[f]["K0 (no X clustering) | exact field"]["all"]["rms"] - r) < 1e-4 for f, r in (("canonical", 0.0563), ("alt", 0.0558)))
k0soc = all(abs(g10[f]["K0 (no X clustering) | algebraic"]["all"]["rms"] - r) < 1e-4 for f, r in (("canonical", 0.0541), ("alt", 0.0537)))
P(f"K0 exact field (reproduces the record's G10a rms 0.0563 / 0.0558): {'PASS' if k0ok else 'FAIL'}; "
  f"algebraic (reproduces SOC1's 0.0541 / 0.0537): {'PASS' if k0soc else 'FAIL'}")
res["K0_G10a_algebraic"] = k0soc
res["K0_G10a"] = k0ok

# ================================================================= 4. G10c HUDs with X added (information; X adds mass)
hud = [x for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_table.csv"))) if x["kind"] == "hud"]
g10c = {}
for foot in FOOTS:
    D0, DX = [], []
    for x in hud:
        Mb = float(x["Mb"]); R = float(x["R_kpc"]) * KPC; gN = G * Mb * MSUN / R ** 2
        gobs = gN * float(nuB(gN / A0["canonical"])) * 10 ** float(x["Delta_can"])
        D0.append(math.log10(gobs / float(law(gN, A0[foot]))))
        DX.append(math.log10(gobs / float(law(gN + gX(R, SHARE * Mb, "nfw"), A0[foot]))))
    g10c[foot] = dict(median_noX=float(np.median(D0)), median_X=float(np.median(DX)), n=len(D0))
    P(f"[{foot}] G10c HUDs (n {len(D0)}): median Delta {np.median(D0):+.3f} without X -> {np.median(DX):+.3f} with X NFW halos (faithful)")
res["G10c"] = g10c

# ================================================================= 5. Milky Way and solar system (information for G12, G1/G3)
MB_MW = 6e10                                                   # recalled order of magnitude (DEPARTURE D3)
mw = {}
for r_kpc in (8.0, 20.0):
    r = r_kpc * KPC; vx = math.sqrt(gX(r, SHARE * MB_MW, "nfw") * r) / 1e3
    mw[r_kpc] = vx
P(f"Milky Way X halo (M_X200 = {SHARE} x 6e10 Msun, NFW): Newtonian v_X {mw[8.0]:.0f} km/s at 8 kpc, {mw[20.0]:.0f} km/s at 20 kpc "
  f"(on top of the law's own curve, which the record already fits at ~220-230 km/s)")
M200 = SHARE * MB_MW; R2 = r200(M200); c = c200(M200); rs = R2 / c
rho8 = M200 * MSUN / (4 * math.pi * rs ** 3 * mu(c)) / ((8 * KPC / rs) * (1 + 8 * KPC / rs) ** 2)
mss = rho8 * 4 / 3 * math.pi * (50 * AU) ** 3 / MSUN
P(f"local X density {rho8 / (GEV_KG * 1e6):.2f} GeV/cm^3; X mass inside 50 AU {mss:.1e} Msun ({mss:.1e} of the Sun): G1, G3 untouched")
res["MW"] = dict(vX_8=mw[8.0], vX_20=mw[20.0], rho_local_GeV_cm3=rho8 / (GEV_KG * 1e6), M_50AU=mss)
res["peak_rss_gb"] = GD.peak_rss_gb()
P(f"peak RSS {res['peak_rss_gb']:.2f} GB")
GD.dump(res, f"chq1_q2{TAG}.json")
open(os.path.join(GD.HERE, f"chq1_q2{TAG}.out"), "w").write("\n".join(OUT) + "\n")
