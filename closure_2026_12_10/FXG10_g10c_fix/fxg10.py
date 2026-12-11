"""FXG10: a route for G10c. Spec: FROZEN_CRITERIA.md (committed alone first, 16b59d5bb4 local).
Arms K (row-keyed mechanisms: matched-gap no-go), N (charge conservation, free branch), S (SHELL1 constraint),
H (HCK1 holder: GR on every row), D (data-side stack). Rows: LAW1 rows() (read only); HUD / SPARC masses from keydata
(read only); SPARC points from the SPARC rotmod files. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.
Adopts nothing; changes no gate word. No network. Env FXG10_MUTATE=newton: HUD D -> D + log10(nu) in Arm K."""
import os, sys, io, json, math, contextlib
import numpy as np
from scipy.integrate import quad

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
for p in ("closure_2026_12_09/LAW1_varying_law_search", "deepseek_push/AGENTS_2026_12_09_WAVE2/G10C_KEY"):
    if os.path.join(REPO, p) not in sys.path: sys.path.insert(0, os.path.join(REPO, p))
with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
    import law1_core as L1
    import keydata as KD
MUT = os.environ.get("FXG10_MUTATE", "")
SPEC = os.environ.get("FXG10_SPEC", "frozen")      # "D2": Arm K HUD rows at 3 r_h (keydata / CDT1 chain), DEPARTURES D2
TAG = (f"_MUTATE_{MUT}" if MUT else "") + ("_D2" if SPEC == "D2" else "")
FOOT = ("canonical", "alt"); A0 = L1.A0; G = L1.G; KPC = L1.KPC; MSUN = L1.MSUN; G10C = L1.G10C
LINE = G10C["line105"]; U = 0.10; NH = 105
OUT = dict(lane="FXG10", mutate=MUT, checks={}, foot={})
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

H0 = 67.4e3 / 3.0856775814913673e22; OL = 0.6847; OM = 1 - OL
t0 = quad(lambda a: 1.0 / (a * H0 * math.sqrt(OM / a ** 3 + OL)), 1e-12, 1.0, limit=200)[0]

# ---------------- BFG1's reference cold layout (rgk1 mode 0), copied line for line
RG = np.load(os.path.join(REPO, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz"))
LMG = RG["LMG"]; FOOTL = list(RG["foots"]); VI = list(RG["variants"]).index("c")
def m_nfw(y):
    y = np.asarray(y, float); return np.log1p(y) - y / (1.0 + y)
def C_R(foot, Mb, R):
    fi = FOOTL.index(foot); lg = np.log10(Mb)
    i = np.abs(LMG[None, :] - lg[:, None]).argmin(axis=1)
    X, xs, xta, mt = (RG[k][fi, VI, i, 0] for k in ("X", "xs", "xta", "mt"))
    rM = np.sqrt(G * Mb * MSUN / A0[foot]); x = R / rM
    return X * m_nfw(np.minimum(x, xta) / xs) / mt

def five(Dp, disp, r):
    med = lambda k: float(np.median(Dp[r[k]]))
    o = dict(hud=med("hud"), all=med("sp"), faint=med("faint"), gasrich=med("gasrich"),
             rms=float(np.sqrt(np.mean(disp[r["sp"]] ** 2))))
    ci = G10C["ci"]
    w = dict(line105=o["hud"] >= LINE, all=ci["all"][0] <= o["all"] <= ci["all"][1],
             faint=ci["faint"][0] <= o["faint"] <= ci["faint"][1],
             gasrich=ci["gasrich"][0] <= o["gasrich"] <= ci["gasrich"][1], rms=o["rms"] <= G10C["w3"])
    return o, {k: bool(v) for k, v in w.items()}

# ---------------- masses, gas fractions, Sigma_* (keydata, read only)
HUDK = {x["name"]: x for x in KD.load_huds()}
SPC = KD.load_sparc_cat()
DATA = os.path.join(REPO, "real_research", "data", "sparc_data")

KEYSETS = {"K1": dict(lMb=0.3, lx=0.15), "K2": dict(lMb=0.3, lx=0.15, fg=0.10), "K3": dict(ly=0.10),
           "K4": dict(ly=0.10, fg=0.10), "K5": dict(lMb=0.3, lx=0.15, fg=0.10, lSs=0.30), "K6": dict(lN=0.15, fg=0.10)}

def sparc_points(names, a0, last3=False):
    cols = {k: [] for k in ("gal", "lMb", "lx", "fg", "ly", "lSs", "lN", "D", "DN")}
    for gi, nm in enumerate(names):
        s = SPC[nm]; Ms = 0.5 * s["L36"] * 1e9; Mg = 1.33 * s["MHI"] * 1e9; Mb = Ms + Mg
        a = np.loadtxt(os.path.join(DATA, nm + "_rotmod.dat"), comments="#", ndmin=2)
        if last3: a = a[-3:]
        R = a[:, 0] * KPC; Vo = a[:, 1] * 1e3
        gN = (a[:, 3] * 1e3 * np.abs(a[:, 3] * 1e3) + 0.5 * (a[:, 4] * 1e3) ** 2 + 0.7 * (a[:, 5] * 1e3) ** 2) / R
        ok = (gN > 0) & (Vo > 0) & (R > 0)
        R, Vo, gN = R[ok], Vo[ok], gN[ok]
        y = gN / a0; nu = L1.nu_B(y); gobs = Vo ** 2 / R
        rM = math.sqrt(G * Mb * MSUN / a0); n = len(R)
        cols["gal"] += [gi] * n; cols["lMb"] += [math.log10(Mb)] * n; cols["lx"] += list(np.log10(R / rM))
        cols["fg"] += [Mg / Mb] * n; cols["ly"] += list(np.log10(y))
        cols["lSs"] += [math.log10(Ms / (2 * math.pi * (max(s["Reff"], 0.05) * 1e3) ** 2))] * n
        cols["lN"] += list(np.log10(t0 * Vo / (2 * math.pi * R)))
        cols["D"] += list(np.log10(gobs / (nu * gN))); cols["DN"] += list(np.log10(gobs / gN))
    return {k: np.array(v) for k, v in cols.items()}

def hud_keys(r, foot):
    a0 = A0[foot]; nu = r["nu"][:NH]; D = r["D"][:NH]; R = r["R"][:NH]
    y = 1.0 / ((nu - 0.5) ** 2 - 0.25); gN = y * a0
    nm = r["names"][:NH]
    Ms = np.array([HUDK[n]["Mstar"] for n in nm]); Mg = np.array([HUDK[n]["Mgas"] for n in nm]); Mb = Ms + Mg
    if SPEC == "D2":   # the record's UDP1 R2 / keydata chain: R = 3 r_h, point mass, V = W50 / (2 x 0.866) (flat curve)
        pr = [KD.hud_row_pred(HUDK[n], a0) for n in nm]
        D = np.array([q[0] for q in pr]); nu = np.array([q[2] for q in pr]); y = np.array([q[3] for q in pr]); gN = y * a0
        R = np.array([HUDK[n]["Rout"] for n in nm]) * KPC
    rM = np.sqrt(G * Mb * MSUN / a0); V = np.sqrt(10.0 ** D * nu * gN * R)
    return dict(lMb=np.log10(Mb), lx=np.log10(R / rM), fg=Mg / Mb, ly=np.log10(y),
                lSs=np.log10(np.array([HUDK[n]["Sigma_star"] for n in nm])), lN=np.log10(t0 * V / (2 * math.pi * R)), D=D, nu=nu)

def matched(hk, sp, tol, Dh):
    """per HUD: partner median D, n partners, n galaxies; gap g_h, bound B_h, pinned."""
    res = []
    for i in range(NH):
        m = np.ones(len(sp["D"]), bool)
        for k, t in tol.items(): m &= np.abs(sp[k] - hk[k][i]) <= t
        if m.sum() == 0: res.append(None); continue
        pm = float(np.median(sp["D"][m])); g = float(Dh[i] - pm); B = U + g
        res.append(dict(n=int(m.sum()), ngal=int(len(set(sp["gal"][m].tolist()))), pmed=pm, gap=g, B=B, pinned=bool(B < LINE),
                        slack=float(LINE - B)))
    return res

def summarize(res):
    mt = [x for x in res if x]; pin = [x for x in mt if x["pinned"]]
    return dict(matched=len(mt), pinned=len(pin), word="EXCLUDED" if len(pin) >= 53 else "OPEN",
                gap_med=float(np.median([x["gap"] for x in mt])) if mt else None,
                slack_med_pinned=float(np.median([x["slack"] for x in pin])) if pin else None,
                ngal_med=float(np.median([x["ngal"] for x in mt])) if mt else None)

for foot in FOOT:
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        r = L1.rows(foot)
    a0 = A0[foot]; D = r["D"]; nu = r["nu"]; R = r["R"]
    spn = [n for n, s in zip(r["names"], r["sp"]) if s]
    assert len(spn) == 153 and int(r["hud"].sum()) == NH
    res = {}
    # K0
    o0, w0 = five(D, np.zeros_like(D), r); res["K0"] = dict(o=o0, w=w0)
    P(f"\n=== {foot}  K0 record: HUD {o0['hud']:+.4f} all {o0['all']:+.4f} words {w0}")
    # ---------------- Arm K
    hk = hud_keys(r, foot); sp = sparc_points(spn, a0)
    Dh = hk["D"] + (np.log10(hk["nu"]) if MUT == "newton" else 0.0)
    res["n_sparc_points"] = int(len(sp["D"]))
    res["hud_key_medians"] = {k: float(np.median(hk[k])) for k in ("lMb", "lx", "fg", "ly", "lSs", "lN")}
    res["sparc_key_medians"] = {k: float(np.median(sp[k])) for k in ("lMb", "lx", "fg", "ly", "lSs", "lN")}
    P(f"  SPARC points {len(sp['D'])}; HUD key medians {np.round(list(res['hud_key_medians'].values()), 3).tolist()}"
      f"  SPARC {np.round(list(res['sparc_key_medians'].values()), 3).tolist()}  (lMb lx fg ly lSs lN)")
    res["armK"] = {}
    for ks, tol in KEYSETS.items():
        m = matched(hk, sp, tol, Dh); sm = summarize(m); res["armK"][ks] = dict(tol=tol, **sm)
        P(f"  Arm K {ks} {tol}: matched {sm['matched']}/105 (median {sm['ngal_med']} galaxies), pinned {sm['pinned']} -> {sm['word']};"
          f" median gap {sm['gap_med'] if sm['gap_med'] is None else round(sm['gap_med'], 3)}, slack needed (pinned median) "
          f"{sm['slack_med_pinned'] if sm['slack_med_pinned'] is None else round(sm['slack_med_pinned'], 3)}")
    # K1 control: CDT1 replication on last-three points (canonical only graded)
    sp3 = sparc_points(spn, a0, last3=True); m3 = [x for x in matched(hk, sp3, KEYSETS["K1"], hk["D"]) if x]
    idx = [i for i, x in enumerate(matched(hk, sp3, KEYSETS["K1"], hk["D"])) if x]
    k1 = dict(n=len(m3), diff=float(np.median(hk["D"][idx]) - np.median([x["pmed"] for x in m3])))
    res["K1_cdt1"] = k1
    P(f"  K1 CDT1 replication (last 3 points): matched {k1['n']}, HUD-minus-partner medians {k1['diff']:+.3f}")
    # K2 planted on K1
    mK1 = matched(hk, sp, KEYSETS["K1"], hk["D"]); Dpl = np.array([x["pmed"] if x else hk["D"][i] for i, x in enumerate(mK1)])
    res["K2_planted_pinned"] = summarize(matched(hk, sp, KEYSETS["K1"], Dpl))["pinned"]
    P(f"  K2 planted (HUD D := K1 partner median): pinned {res['K2_planted_pinned']}")
    # ---------------- Arm N: perfect split, OFF-R with retention lambda
    gN_row = (1.0 / ((nu - 0.5) ** 2 - 0.25)) * a0      # BFG1 frozen: M_b = g_N R^2 / G with g_N = y a0 (DEPARTURES D1)
    Mb_row = gN_row * R ** 2 / G / MSUN; CR = C_R(foot, Mb_row, R)
    def armN(lam):
        disp = np.where(r["hud"], np.log10(nu / (1.0 + lam * CR)), 0.0); return five(D + disp, disp, r)
    oN1, wN1 = armN(1.0); oN0, _ = armN(0.0)
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if armN(mid)[0]["hud"] >= LINE: lo = mid
        else: hi = mid
    lreq = lo; oNr, wNr = armN(lreq)
    res["armN"] = dict(lam1=dict(o=oN1, w=wN1, word="PASSES" if all(wN1.values()) else "FAILS"), lam0_hud=oN0["hud"],
                       lambda_req=lreq, CR_hud_med=float(np.median(CR[r["hud"]])),
                       kept_charge_at_req_Mb=float(np.median(lreq * CR[r["hud"]])), at_req=dict(o=oNr, w=wNr))
    P(f"  Arm N lambda=1: HUD {oN1['hud']:+.4f} words {wN1} -> {res['armN']['lam1']['word']}; lambda=0 HUD {oN0['hud']:+.4f};"
      f" C_R HUD median {res['armN']['CR_hud_med']:.2f} M_b; lambda_req {lreq:.4f} (keeps {res['armN']['kept_charge_at_req_Mb']:.3f} M_b); at req {wNr}")
    # ---------------- Arm S: zero shift
    oS, wS = five(D, np.zeros_like(D), r)
    res["armS"] = dict(o=oS, w=wS, word="PASSES" if all(wS.values()) else "FAILS")
    P(f"  Arm S (shift 0): {wS} -> {res['armS']['word']}")
    # ---------------- Arm H: bare Newton on every row
    dispH = np.log10(nu); oH, wH = five(D + dispH, dispH, r)
    g10a = dict(law_med=float(np.median(sp["D"])), law_rms=float(np.sqrt(np.mean(sp["D"] ** 2))),
                newton_med=float(np.median(sp["DN"])), newton_rms=float(np.sqrt(np.mean(sp["DN"] ** 2))))
    g10a["word"] = "BREAKS" if g10a["newton_med"] > 0.10 else "UNCHANGED"
    res["armH"] = dict(o=oH, w=wH, word="PASSES" if all(wH.values()) else "FAILS", G10a=g10a)
    P(f"  Arm H (GR every row): HUD {oH['hud']:+.4f} all {oH['all']:+.4f} words {wH} -> {res['armH']['word']};"
      f" SPARC points law med {g10a['law_med']:+.3f} rms {g10a['law_rms']:.3f}, Newton med {g10a['newton_med']:+.3f} rms {g10a['newton_rms']:.3f} -> G10a {g10a['word']}")
    OUT["foot"][foot] = res

# ---------------- Arm D (frozen numbers from the lanes, section 5)
AD = {"canonical": dict(base=-0.507, gpb1=-0.419, efh1=0.000, gpb1_best=-0.207, fmx1=0.17),
      "alt": dict(base=-0.545, gpb1=-0.457, efh1=0.000, gpb1_best=-0.243, fmx1=0.17)}
OUT["armD"] = {}
for f, v in AD.items():
    st = v["gpb1"] + v["efh1"]; br = v["gpb1_best"] + v["fmx1"]
    OUT["armD"][f] = dict(stacked=st, word="REACHES" if st >= LINE else "DOES NOT REACH", bracket_info=br)
    P(f"Arm D {f}: stacked central {st:+.3f} -> {OUT['armD'][f]['word']}; bracket (information) {br:+.3f}")

# ---------------- checks
c = OUT["foot"]
OUT["checks"]["K0"] = bool(round(c["canonical"]["K0"]["o"]["hud"], 4) == -0.6466 and round(c["alt"]["K0"]["o"]["hud"], 4) == -0.6862)
OUT["checks"]["K1"] = bool(abs(c["canonical"]["K1_cdt1"]["n"] - 101) <= 10 and abs(c["canonical"]["K1_cdt1"]["diff"] + 0.64) <= 0.10)
OUT["checks"]["K2"] = bool(c["canonical"]["K2_planted_pinned"] == 0 and c["alt"]["K2_planted_pinned"] == 0)
# K3 against BFG1's own JSON (DEPARTURES D3: BFG1's RESULT prints the alt OFF-R value -0.65748 as -0.658)
BJ = json.load(open(os.path.join(REPO, "closure_2026_12_10/BFG1_clock_bifurcation/bfg1_g10c.json")))
OUT["checks"]["K3"] = bool(all(c[f]["armN"]["lam1"]["o"]["hud"] == BJ["foot"][f]["perfect_split"]["OFF-R"]["o"]["hud"]
                               and c[f]["armN"]["lam0_hud"] == BJ["foot"][f]["perfect_split"]["OFF-N"]["o"]["hud"]
                               and c[f]["armH"]["o"]["hud"] == BJ["foot"][f]["perfect_split"]["OFF-N"]["o"]["hud"] for f in FOOT))
for k, v in OUT["checks"].items(): P(f"check {k}: {'PASS' if v else 'FAIL'}")
import resource
OUT["peak_rss_MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
P(f"peak RSS {OUT['peak_rss_MB']:.0f} MB")
json.dump(OUT, open(os.path.join(HERE, f"fxg10{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"fxg10{TAG}.out"), "w").write("\n".join(LOG) + "\n")
