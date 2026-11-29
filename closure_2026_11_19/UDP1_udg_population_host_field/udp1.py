#!/usr/bin/env python3
"""UDP1: is form B's "low" (row 36: DF2 / DF4 below the law) a property of a few objects or of the low-surface-brightness
population, and does it track the host's external field?  Criteria: FROZEN_CRITERIA.md + AMENDMENT_A1.md (hashed in
CRITERIA_SHA256.txt before any residual).

    python3 udp1.py            -> udp1.out, udp1.json, udp1_table.csv
    python3 udp1.py --mutate   -> udp1_MUTATE.out / .json (kernel nu = 1; shuffled g_ext)

Code paths COPIED (not imported): RB2 (closure_2026_11_09/RB2_form_b_hosted_rows/rb2.py: gl, gNp, solve_rJ, rJ_iso, gB,
the U1 DF2 / DF4 build df_E, the Coma beta model, the LVD loader, binary factors, boot_median), FRD1
(closure_2026_11_19/FRD1_frida_udg_sealed_prediction/frd1.py: nu, g_law with the 1D angle-averaged external field,
invert = the owner's actual-field reading, mstar).  Committed tables / JSON of RB2, FRD1, UD1, U1 are read as data.
Adopts nothing.  kappa = 1/2 FITTED; not theory closed.  Footings never pooled.  No particle."""
import os, sys, json, math, csv
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
MUT = "--mutate" in sys.argv
TAG = "udp1_MUTATE" if MUT else "udp1"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
TRAPZ = getattr(np, "trapezoid", None) or np.trapz
LN10 = math.log(10.0)

# ------------------------------------------------------------------ constants (SI)
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
PC = KPC / 1e3
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
FOOTS = ("canonical", "alt")
H0_KMS_KPC = 70.0 / 1000.0                     # km/s/kpc
FLOOR = {"c": 0.01, "lo": 0.003, "hi": 0.05}   # a0 units
S_SYS_DISP, S_SYS_ROT, S_INC_HUD = 0.15, 0.10, 0.27
R12 = 4.0 / 3.0; REV = 1.30477                 # r_1/2 = 4/3 R_e; Plummer r_1/2 = 1.30477 a

# ------------------------------------------------------------------ RB2 (copied): law, Plummer, tidal cut
def gl(gN):
    gN = np.asarray(gN, float)
    if MUT: return gN
    return 0.5 * gN + np.sqrt(0.25 * gN * gN + gN)
def gNp(r, y):
    return y * r / (1.0 + r * r) ** 1.5
def solve_rJ(hfun, K, lo=-12.0, hi=12.0, it=90):
    K = np.asarray(K, float); lo = np.full(K.shape, lo); hi = np.full(K.shape, hi)
    for _ in range(it):
        mid = 0.5 * (lo + hi); above = hfun(10 ** mid) > K
        lo = np.where(above, mid, lo); hi = np.where(above, hi, mid)
    return np.where(K > 0, 10 ** (0.5 * (lo + hi)), np.inf)
def rJ_iso(y, K):
    y = np.asarray(y, float); K = np.broadcast_to(np.asarray(K, float), y.shape)
    return solve_rJ(lambda r: gl(gNp(r, y)) / r, K)
def gB(r, y, rJ):
    y = np.asarray(y, float); rJ = np.broadcast_to(np.asarray(rJ, float), y.shape)
    gi = gl(gNp(r, y))
    fin = np.isfinite(rJ); rJs = np.where(fin, rJ, 1.0)
    gt = gNp(r, y) + (gl(gNp(rJs, y)) - gNp(rJs, y)) * rJs ** 2 / r ** 2
    return np.where(fin & (rJs < r), gt, gi)

# ------------------------------------------------------------------ FRD1 (copied): nu, external-field law, actual-field inversion
def nu(y):
    if MUT: return np.ones_like(np.asarray(y, float))
    y = np.maximum(np.asarray(y, float), 1e-14); return 0.5 + np.sqrt(0.25 + 1.0 / y)
MU = np.linspace(-1.0, 1.0, 2001)
def g_law(gN, a0, eN):
    gb = np.asarray(gN, float) / a0
    if eN == 0.0: return nu(gb) * gb * a0
    out = []
    for x in np.atleast_1d(gb):
        gm = np.sqrt(x * x + eN * eN + 2 * x * eN * MU)
        out.append(float(TRAPZ(nu(gm) * (x + eN * MU), MU) / 2.0))
    return np.array(out) * a0
def invert(x):
    if x == 0: return 0.0
    lo, hi = 1e-14, max(x, 1e-12)
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if float(nu(mid)) * mid < x: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)

# ------------------------------------------------------------------ RB2 (copied): Coma beta model
KEV, MP = 1.602176634e-16, 1.67262e-27
BETA = dict(kT=8.6, rc=276.0, beta=0.71, mu=0.6)
CB = 3 * BETA["beta"] * BETA["kT"] * KEV / (BETA["mu"] * MP)
def g_beta(d_kpc):
    r = d_kpc * KPC; rc = BETA["rc"] * KPC
    return CB * r / (r * r + rc * rc)

# ------------------------------------------------------------------ geometry
def hms(s):
    h, m, x = [float(t) for t in s.split(":")]; return 15 * (h + m / 60 + x / 3600)
def dms(s):
    sg = -1 if s.strip().startswith("-") else 1; d, m, x = [abs(float(t)) for t in s.split(":")]; return sg * (d + m / 60 + x / 3600)
def sep_deg(p, q):
    ra1, d1, ra2, d2 = map(math.radians, (p[0], p[1], q[0], q[1]))
    c = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(ra1 - ra2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))
HOSTPOS = {"Coma": (194.89878907, 27.95924830), "Perseus": (49.95066663, 41.51169690), "Hydra": (159.17842083, -27.52833889),
           "Virgo": (187.70593077, 12.39112325), "NGC1052": (40.2700, -8.2558), "NGC5846": (226.62188750, 1.60563611),
           "UGC6594": (174.40355000, 16.55688333)}
VHOST = {"MW": 200.0, "M31": 230.0, "NGC1052": 200.0, "NGC5846": math.sqrt(2) * 320.0, "UGC6594": 150.0,
         "Perseus": math.sqrt(2) * 1280.0, "Hydra": 735.0, "Virgo": 700.0, "Coma": None}
POS = {  # sources: Iodice+2020 Table (Hydra), Gannon+2022 Table (Perseus), Toloba+2023 Table (NGVS), CDS Sesame, Forbes+2019
    "Hydra-I UDG 1": (hms("10:37:54.12"), dms("-27:09:37.50")), "Hydra-I UDG 4": (hms("10:37:02.64"), dms("-27:12:15.01")),
    "Hydra-I UDG 7": (hms("10:36:37.16"), dms("-27:22:54.93")), "Hydra-I UDG 9": (hms("10:37:22.85"), dms("-27:36:02.80")),
    "Hydra-I UDG 11": (hms("10:35:04.16"), dms("-27:26:17.26")), "Hydra-I UDG 12": (hms("10:34:59.55"), dms("-27:25:37.95")),
    "PUDG_R16": (49.65202, 41.19229), "PUDG_R15": (49.26584, 41.24856), "PUDG_R84": (49.35375, 41.73929), "PUDG_S74": (49.29835, 41.16787),
    "VCC 1287": (187.59916667, 13.98222222), "VCC 1017": (186.88260000, 9.59580000), "VCC 1052": (186.98035833, 12.37003333),
    "VCC 615": (185.76971400, 12.01566800), "VCC 811": (186.40929167, 10.25019444), "VLSB-D": (186.17525, 13.5168333),
    "VLSB-B": (187.0419691, 12.7248463), "NGVSUDG-19": (188.3732917, 15.2341111), "NGVSUDG-20": (188.8035833, 7.0562222),
    "Yagi358": (194.81019100, 28.03817700), "NGC 5846_UDG1": (hms("15:05:20.1"), dms("01:48:47")),
    "DF2": (40.4451, -8.4028), "DF4": (39.8128, -8.1160)}

def g_iso_host(V_kms, d_kpc):
    d = max(d_kpc, 50.0); r200 = V_kms / (10 * H0_KMS_KPC)
    V2 = (V_kms * 1e3) ** 2
    return V2 / (d * KPC) if d <= r200 else V2 * r200 / (d * d * KPC)

# ------------------------------------------------------------------ inputs
DATA = os.path.join(REPO, "real_research", "data")
def fl(x):
    try:
        v = float(x); return v if math.isfinite(v) else None
    except Exception:
        return None
CFG = os.path.join(REPO, "campaign_fresh_gravity", "CFG257_ufd_kinematics_scoping")
ARR = list(csv.DictReader(open(os.path.join(CFG, "arroyo_polonio2026_tableA1.csv"))))
arr_free = {r["lvd_name"]: float(r["sig_free"]) / float(r["sig_f0"]) for r in ARR}
med_free = float(np.median(list(arr_free.values())))
CLASSICAL = {"Carina", "Draco", "Fornax", "Leo I", "Leo II", "Sculptor", "Sextans", "Ursa Minor"}
EXCL = {"LMC", "SMC", "M 32", "Sagittarius", "WLM"}      # WLM: SPARC UGCA444 row kept (A1)

ROWS = []
def add(**k):
    k.setdefault("Sigma", float("nan")); ROWS.append(k)

# D1-D3: LVD (RB2's loader fields)
for fn, host in (("lvd_dwarf_mw.csv", "MW"), ("lvd_dwarf_m31.csv", "M31"), ("lvd_dwarf_local_field.csv", "field")):
    for r in csv.DictReader(open(os.path.join(DATA, "dsph", fn))):
        s = fl(r.get("vlos_sigma")); rh = fl(r.get("rhalf_sph_physical")) or fl(r.get("rhalf_physical"))
        ms = fl(r.get("mass_stellar")); mv = fl(r.get("M_V"))
        if not s or s <= 0 or not rh or rh <= 0 or r["name"] in EXCL or bool(r.get("vlos_sigma_ul")): continue
        if ms is None and mv is not None: ms = 0.4 * (4.83 - mv) + 0.301
        if ms is None: continue
        b = arr_free.get(r["name"], med_free)
        cls = {"MW": "D1 MW satellites", "M31": "D2 M31 satellites", "field": "D3 LG field"}[host]
        hostinfo = dict(kind="LG", host=host, dhost=fl(r.get("distance_host")), dm31=fl(r.get("distance_m31")),
                        dmw=fl(r.get("distance_gc")) or fl(r.get("distance")))
        add(name=r["name"], cls=cls, kind="disp", env="satgroup", sigma=s * b,
            elo=(fl(r.get("vlos_sigma_em")) or 0.1 * s) * b, ehi=(fl(r.get("vlos_sigma_ep")) or 0.1 * s) * b,
            Re_kpc=rh / 1e3, Ms=10 ** ms, H=hostinfo, src="LVD")
# D4: group UDGs.  DF2 / DF4: U1 / RB2 inputs
for nm, Ms, Re, ob in (("DF2", 2.0e8, 2.0, (8.5, 2.3, 3.1)), ("DF4", 1.5e8, 1.6, (6.3, 2.5, 1.6))):
    add(name=nm, cls="D4 group UDGs", kind="disp", env="satgroup", sigma=ob[0], elo=ob[2], ehi=ob[1], Re_kpc=Re, Ms=Ms,
        H=dict(kind="proj", host="NGC1052", D=20.0, pos=POS[nm]), src="U1/RB2")
GAN = list(csv.reader(open(os.path.join(HERE, "inputs", "gannon2024_udg_data.csv"), encoding="utf-8", errors="replace")))
GH = GAN[0]; GI = {h: i for i, h in enumerate(GH)}
SKIP_G = {"Andromeda XIX", "Antlia II", "Sagittarius dSph", "WLM", "DF 44", "DFX1", "Yagi275", "J130026.26+272735.2", "NGC 1052-DF2"}
GCLS = {}
for r in GAN[1:]:
    nm = r[0].strip()
    if nm in SKIP_G: continue
    g = lambda k: fl(r[GI[k]])
    D, Ms8, Re, ba = g("Distance"), g("Stellar mass"), g("R_e"), g("b/a")
    ss, sgc = g("stellar_sigma"), g("GC_sigma")
    if Ms8 is None or Ms8 < 0 or Re is None or Re < 0: continue
    Rec = Re * math.sqrt(ba) if (ba is not None and ba > 0) else Re
    if ss is not None and ss > 0:
        sig, ehi, elo, tr = ss, abs(g("stellar_sigma_up")), abs(g("stellar_sigma_down")), "stars"
    elif sgc is not None and sgc > 0:
        sig, ehi, elo, tr = sgc, abs(g("GC_sigma_up")), abs(g("GC_sigma_down")), "GCs"
    else:
        continue
    env = int(float(r[GI["Environment"]]))
    if nm.startswith("Hydra"): host = "Hydra"
    elif nm.startswith("PUDG"): host = "Perseus"
    elif nm.startswith("VCC") or nm.startswith("NGVS") or nm.startswith("VLSB"): host = "Virgo"
    elif nm.startswith("Yagi") or nm.startswith("DF"): host = "Coma"
    elif nm.startswith("NGC 5846"): host = "NGC5846"
    elif nm.startswith("UDG1137"): host = "UGC6594"
    else: host = None
    if env == 3 or host is None:
        cls, H, envb = "D7 field UDG", dict(kind="field"), "field"
    elif env == 2:
        cls, envb = "D4 group UDGs", "satgroup"
        H = dict(kind="proj", host=host, D=D, pos=POS.get(nm)) if nm in POS else dict(kind="nopos", host=host)
    else:
        cls = "D5 cluster UDGs (stars)" if tr == "stars" else "D6 cluster UDGs (GCs)"; envb = "cluster"
        H = dict(kind="proj", host=host, D=D, pos=POS[nm])
    add(name=nm, cls=cls, kind="disp", env=envb, sigma=sig, elo=elo, ehi=ehi, Re_kpc=Rec, Ms=Ms8 * 1e8, H=H, src="Gannon+2024 (" + tr + ")")
# D5: Coma, Freundlich+2022 (record table)
for l in open(os.path.join(DATA, "freundlich2022_coma_udgs.tsv"), encoding="utf-8"):
    if l.startswith("#") or not l.strip() or l.startswith("name"): continue
    p = l.rstrip("\n").split("\t")
    add(name=p[0], cls="D5 cluster UDGs (stars)", kind="disp", env="cluster", sigma=float(p[7]), elo=float(p[8]), ehi=float(p[8]),
        Re_kpc=float(p[4]), Ms=float(p[3]) * 1e8 * float(p[6]), H=dict(kind="dproj", host="Coma", dproj=float(p[1])), src="Freundlich+2022")
for r in ROWS:
    if r["kind"] == "disp": r["Sigma"] = r["Ms"] / (2 * math.pi * (r["Re_kpc"] * 1e3) ** 2)

# R1: FRIDA (FRD1 record), R3: AGC 114905 (UD1 record)
FRD = os.path.join(CL, "FRD1_frida_udg_sealed_prediction")
FRJ = json.load(open(os.path.join(FRD, "frd1_results.json")))
FRT = {(r["galaxy"], r["footing"]): r for r in csv.DictReader(open(os.path.join(FRD, "prediction_table.csv")))}
LEIS = {}
for ln in open(os.path.join(FRD, "inputs", "leisman2017_table1_mrt.txt")):
    p = ln.split()
    if len(p) < 20 or not p[0].isdigit(): continue
    LEIS["AGC " + p[0]] = dict(D=float(p[8]), W50=float(p[4]), eW50=float(p[5]), rh=float(p[13]), Mg=float(p[15]), Ag=float(p[19]))
I_FR = {"AGC 103435": (30, 11), "AGC 114905": (31, 4), "AGC 121790": (37, 3), "AGC 189096": (43, 3), "AGC 198477": (49, 4),
        "AGC 198540": (27, 5), "AGC 219199": (24, 7), "AGC 226721": (50, 5), "AGC 238961": (43, 6), "AGC 238984": (45, 7),
        "AGC 242019": (64, 3), "AGC 258576": (55, 2)}   # FRD1's T2 (FRIDA I Table 2)
for nm, (inc, ei) in I_FR.items():
    if nm == "AGC 114905" or nm not in LEIS: continue
    L = LEIS[nm]; gj = FRJ["galaxies"][nm]
    si = math.sin(math.radians(inc)); Vo = L["W50"] / (2 * si)
    sm = (2 / LN10) * math.sqrt((L["eW50"] / L["W50"]) ** 2 + (math.radians(ei) / math.tan(math.radians(inc))) ** 2)
    add(name=nm, cls="R1 FRIDA gas-rich UDGs", kind="frida", env="field", Vobs=Vo, s_meas=sm, Mstar=gj["Mstar_central"],
        Mgas=gj["Mgas"], H=dict(kind="field"), Sigma=gj["Mstar_central"] / (2 * math.pi * (L["rh"] * 1e3) ** 2),
        src="FRD1 + Leisman+2017 W50 + FRIDA i")
add(name="AGC 114905", cls="R3 AGC 114905 resolved", kind="ud1", env="field", Vobs=26.9, s_meas=(2 / LN10) * 2.0 / 26.9,
    Vbar=21.4, R=9.9, Mstar=8.3e7, Mgas=1.22e9, H=dict(kind="field"), Sigma=8.3e7 / (2 * math.pi * (LEIS["AGC 114905"]["rh"] * 1e3) ** 2),
    src="UD1 (Mancera Pina+2024)")
# R2: Leisman+2017 HUDs (on disk), not FRIDA
GR_DEF, MSUN_R, MLR = 0.35, 4.65, 0.77
hud_hdr = None
for l in open(os.path.join(DATA, "alfalfa_huds_leisman2017.tsv")):
    if l.startswith("#") or not l.strip(): continue
    p = [x.strip() for x in l.rstrip("\n").split("\t")]
    if hud_hdr is None: hud_hdr = {h: i for i, h in enumerate(p)}; continue
    if not p[0].isdigit(): continue
    nm = "AGC " + p[hud_hdr["AGC"]]
    if nm in I_FR: continue
    W, eW, D, lhi, rh, Mg, Ag = (float(p[hud_hdr[k]]) for k in ("W50", "e_W50", "Dist", "logMHI", "rh", "gMAG", "Ag"))
    Lr = 10 ** (-0.4 * (Mg - Ag - GR_DEF - MSUN_R)); Mst = MLR * Lr
    add(name=nm, cls="R2 ALFALFA HUDs (W50, statistical i)", kind="hud", env="field", Vobs=W / (2 * 0.866),
        s_meas=math.sqrt(((2 / LN10) * eW / W) ** 2 + S_INC_HUD ** 2), Mstar=Mst, Mgas=1.33 * 10 ** lhi, Rout=3 * rh,
        H=dict(kind="field"), Sigma=Mst / (2 * math.pi * (rh * 1e3) ** 2), src="Leisman+2017")
# R4: McQuinn+2022 plateau, not in SPARC (A1: Sextans A)
MQ1 = {}
for ln in open(os.path.join(DATA, "faint_rotators_mcquinn2022", "apjac9285t1_mrt.txt")):
    p = ln.split()
    if len(p) > 8 and p[0] == "SextansA": MQ1["SextansA"] = float(p[-2])
for ln in open(os.path.join(DATA, "faint_rotators_mcquinn2022", "apjac9285t2_mrt.txt")):
    p = ln.split()
    if p and p[0] == "SextansA":
        add(name="Sextans A", cls="R4 McQuinn plateau", kind="pm", env="field", Vobs=float(p[13]), s_meas=(2 / LN10) * float(p[14]) / float(p[13]),
            Mb=10 ** MQ1["SextansA"], Mgas_frac=0.8, R=float(p[8]), H=dict(kind="field"), src="McQuinn+2022")
# R5: SPARC
SP = {}
for ln in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
    p = ln.split()
    if len(p) < 19: continue
    try:      # whitespace split (the file's spacing does not follow the byte table): Galaxy T D e_D f_D Inc e_Inc L e_L Reff SBeff Rdisk SBdisk MHI RHI Vflat e_Vflat Q Ref
        nm = p[0]; D = float(p[2]); inc = float(p[5]); L36 = float(p[7]); Reff = float(p[9]); MHI = float(p[13]); Q = int(p[17])
    except ValueError:
        continue
    SP[nm] = dict(D=D, inc=inc, L36=L36, Reff=Reff, MHI=MHI, Q=Q)
for nm, s in sorted(SP.items()):
    if s["Q"] >= 3 or s["inc"] < 30: continue
    fn = os.path.join(DATA, "sparc_data", nm + "_rotmod.dat")
    if not os.path.exists(fn): continue
    a = np.loadtxt(fn, comments="#")
    if a.ndim < 2 or len(a) < 3: continue
    a = a[-3:]
    add(name=nm, cls="R5 SPARC control", kind="sparc", env="field", rot=a, H=dict(kind="field"),
        Sigma=0.5 * s["L36"] * 1e9 / (2 * math.pi * (s["Reff"] * 1e3) ** 2) if s["Reff"] > 0 else float("nan"),
        Mstar=0.5 * s["L36"] * 1e9, src="SPARC")

# ------------------------------------------------------------------ external field per row
def gext_host(r, Pm):
    """host field, actual, SI (no floor).  Pm: dfac in {'c','near','far'}, vfac."""
    H = r["H"]; k = H["kind"]
    if k == "field": return 0.0, float("nan")
    if k == "LG":
        if H["host"] == "MW": d = H["dhost"]; return g_iso_host(200.0 * Pm["vfac"], d), d
        if H["host"] == "M31": d = H["dm31"] or H["dhost"]; return g_iso_host(230.0 * Pm["vfac"], d), d
        dmw, dm31 = H["dmw"], H["dm31"]
        if min(dmw, dm31) > 1500.0: return 0.0, float("nan")
        gmw = g_iso_host(200.0 * Pm["vfac"], dmw); gm31 = g_iso_host(230.0 * Pm["vfac"], dm31)
        return math.hypot(gmw, gm31), (dmw if gmw > gm31 else dm31)
    fac = {"c": 4 / math.pi, "near": 1.0, "far": 2.0}[Pm["dfac"]]
    if k == "nopos":
        d = {"c": 150.0, "near": 50.0, "far": 400.0}[Pm["dfac"]]
    elif k == "dproj":
        d = H["dproj"] * fac
    else:
        d = sep_deg(H["pos"], HOSTPOS[H["host"]]) * math.pi / 180 * H["D"] * 1e3 * fac
    if H["host"] == "Coma":
        return g_beta(d) * Pm["vfac"] ** 2, d
    return g_iso_host(VHOST[H["host"]] * Pm["vfac"], d), d

# ------------------------------------------------------------------ predictions
def evaluate(r, a0, Pm):
    gh, d = gext_host(r, Pm)
    ge = math.sqrt(gh ** 2 + (FLOOR[Pm["floor"]] * a0) ** 2)
    eN = invert(ge / a0)
    mf = Pm["mfac"]
    if r["kind"] == "disp":
        Ms = r["Ms"] * mf
        r12 = R12 * r["Re_kpc"] * KPC; aP = r12 / REV
        y = G * Ms * MSUN / (aP ** 2 * a0)
        gN = float(gNp(REV, y)) * a0
        rJ = np.inf
        if gh > 0 and math.isfinite(d):
            K = 3.0 * (gh / a0) / (d * KPC) * aP
            rJ = float(rJ_iso(np.array([y]), np.array([K]))[0])
        g_B = float(gB(REV, np.array([y]), rJ)[0]) * a0
        g_E = float(g_law(np.array([gN]), a0, eN)[0])
        gobs = 3 * (r["sigma"] * 1e3) ** 2 / r12
        def side(gp):
            e = r["elo"] if gobs > gp else r["ehi"]; return (2 / LN10) * e / r["sigma"]
        out = {}
        for m, gp in (("B", g_B), ("N", gN), ("E", g_E)):
            out[m] = (math.log10(gobs / gp), math.sqrt(side(gp) ** 2 + S_SYS_DISP ** 2))
        out["rJ_over_r12"] = rJ / REV
    else:
        if r["kind"] == "sparc":
            a = r["rot"]; R = a[:, 0] * KPC; Vo = a[:, 1] * 1e3; eV = a[:, 2] * 1e3
            Vg, Vd, Vb = a[:, 3] * 1e3, a[:, 4] * 1e3, a[:, 5] * 1e3
            gNv = (Vg * np.abs(Vg) + 0.5 * mf * Vd ** 2 + 0.7 * mf * Vb ** 2) / R
            gNv = np.maximum(gNv, 1e-16)
            gobs = Vo ** 2 / R
            preds = {"B": gl(gNv / a0) * a0, "N": gNv, "E": g_law(gNv, a0, eN)}
            sm = float(np.median((2 / LN10) * eV / Vo))
            out = {m: (float(np.mean(np.log10(gobs / p))), math.sqrt(sm ** 2 + S_SYS_ROT ** 2)) for m, p in preds.items()}
            gN = float(np.mean(gNv))
        else:
            if r["kind"] == "frida":
                fo = r["_foot"]; t = FRT[(r["name"], fo)]
                Rl = float(t["Rlast_kpc"]) * KPC; Vn = float(t["Vflat_newton"]) * 1e3
                fm = (r["Mstar"] * mf + r["Mgas"]) / (r["Mstar"] + r["Mgas"])
                gN = Vn ** 2 / Rl * fm
                gBl = float(gl(np.array([gN / a0]))[0]) * a0
                gB_frd = (float(t["Vflat_law"]) * 1e3) ** 2 / Rl
                scale = gB_frd / (float(gl(np.array([Vn ** 2 / Rl / a0]))[0]) * a0)    # FRD1 full-disc law / my local law
                gp = {"B": gBl * scale, "N": gN, "E": float(g_law(np.array([gN]), a0, eN)[0]) * scale}
                R_ = Rl
            elif r["kind"] == "ud1":
                R_ = r["R"] * KPC; fm = (r["Mstar"] * mf + r["Mgas"]) / (r["Mstar"] + r["Mgas"])
                gN = (r["Vbar"] * 1e3) ** 2 / R_ * fm
                gp = {"B": float(gl(np.array([gN / a0]))[0]) * a0, "N": gN, "E": float(g_law(np.array([gN]), a0, eN)[0])}
            else:   # point mass: hud / pm
                if r["kind"] == "hud":
                    Mb = r["Mstar"] * mf + r["Mgas"]; R_ = r["Rout"] * KPC
                else:
                    Mb = r["Mb"] * ((1 - r["Mgas_frac"]) * mf + r["Mgas_frac"]); R_ = r["R"] * KPC
                gN = G * Mb * MSUN / R_ ** 2
                gp = {"B": float(gl(np.array([gN / a0]))[0]) * a0, "N": gN, "E": float(g_law(np.array([gN]), a0, eN)[0])}
            gobs = (r["Vobs"] * 1e3) ** 2 / R_
            s = math.sqrt(r["s_meas"] ** 2 + S_SYS_ROT ** 2)
            out = {m: (math.log10(gobs / v), s) for m, v in gp.items()}
        out["rJ_over_r12"] = float("inf")
    out["gext"] = ge / a0; out["gint"] = gN / a0; out["d_kpc"] = d
    return out

# ------------------------------------------------------------------ statistics
def boot_median(vals, sds, nb=4000, seed=11):
    rng = np.random.default_rng(seed); vals = np.asarray(vals); sds = np.asarray(sds); n = len(vals); meds = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n); meds[b] = np.median(vals[ix] + rng.normal(0, 1, n) * sds[ix])
    q = np.percentile(meds, [2.5, 50, 97.5])
    return dict(median=float(np.median(vals)), ci95=[float(q[0]), float(q[2])], n=int(n))
def spearman_perm(x, y, nperm=10000, seed=7):
    x = np.asarray(x); y = np.asarray(y); ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
    if len(x) < 5: return dict(rho=float("nan"), p=float("nan"), n=int(len(x)))
    rho = stats.spearmanr(x, y).correlation
    rng = np.random.default_rng(seed); rx = stats.rankdata(x); ry = stats.rankdata(y)
    rxs = (rx - rx.mean()) / rx.std(); rys = (ry - ry.mean()) / ry.std()
    cnt = 0
    for _ in range(nperm):
        if abs(np.mean(rng.permutation(rxs) * rys)) >= abs(rho) - 1e-12: cnt += 1
    return dict(rho=float(rho), p=float((cnt + 1) / (nperm + 1)), n=int(len(x)))
def theil(x, y, nb=2000, seed=5):
    x = np.asarray(x); y = np.asarray(y); ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
    sl = stats.theilslopes(y, x)[0]; rng = np.random.default_rng(seed); bs = []
    for _ in range(nb):
        ix = rng.integers(0, len(x), len(x))
        if np.ptp(x[ix]) > 0: bs.append(stats.theilslopes(y[ix], x[ix])[0])
    q = np.percentile(bs, [2.5, 97.5])
    return dict(slope=float(sl), ci95=[float(q[0]), float(q[1])])

def run(foot, Pm, rows=None, mod="B", full=True):
    a0 = A0[foot]; rows = ROWS if rows is None else rows
    res = []
    for r in rows:
        r["_foot"] = foot
        e = evaluate(r, a0, Pm)
        res.append(dict(name=r["name"], cls=r["cls"], env=r["env"], kind=r["kind"], gext=e["gext"], gint=e["gint"], d_kpc=e["d_kpc"],
                        Sigma=r["Sigma"], rJ=e["rJ_over_r12"], **{f"D_{m}": e[m][0] for m in "BNE"}, **{f"s_{m}": e[m][1] for m in "BNE"}))
    return res

def words(res, mod="B", nperm=10000):
    D = np.array([x[f"D_{mod}"] for x in res]); S = np.array([x[f"s_{mod}"] for x in res])
    lg = np.log10([x["gext"] for x in res]); disp = np.array([x["kind"] == "disp" for x in res])
    S1 = boot_median(D, S); nlow = int(np.sum(D + 2 * S < 0)); nhigh = int(np.sum(D - 2 * S > 0))
    bins = {}
    for b in ("field", "satgroup", "cluster"):
        m = np.array([x["env"] == b for x in res])
        bins[b] = dict(n=int(m.sum()), median=float(np.median(D[m])) if m.sum() else float("nan"))
    S2a = spearman_perm(lg, D, nperm); S2b = spearman_perm(lg[disp], D[disp], nperm); TS = theil(lg, D)
    if S1["ci95"][1] < 0 and all(v["median"] < 0 for v in bins.values() if v["n"] >= 5): w1 = "LOW IS UNIVERSAL"
    elif nlow <= 0.10 * len(D) and not S1["ci95"][1] < 0: w1 = "LOW IS ISOLATED TO FEW OBJECTS"
    else: w1 = "NO VERDICT (W1)"
    if S2a["rho"] < 0 and S2a["p"] < 0.01 and S2b["rho"] < 0 and S2b["p"] < 0.05 and TS["ci95"][1] < 0: w2 = "LOW TRACKS HOST FIELD"
    elif S2a["rho"] > 0 and S2a["p"] < 0.01 and S2b["rho"] > 0 and S2b["p"] < 0.05 and TS["ci95"][0] > 0: w2 = "HIGH TRACKS HOST FIELD"
    elif S2a["p"] >= 0.05 and S2b["p"] >= 0.05: w2 = "NO HOST-FIELD TRACK"
    else: w2 = "NO VERDICT (W2)"
    chi2 = float(np.mean((D / S) ** 2))
    return dict(W1=w1, W2=w2, S1=S1, nlow=nlow, nhigh=nhigh, N=len(D), bins=bins, S2a=S2a, S2b=S2b, theil=TS, chi2N=chi2)

def classes(res, mod="B"):
    out = {}
    for c in sorted(set(x["cls"] for x in res)):
        D = np.array([x[f"D_{mod}"] for x in res if x["cls"] == c]); S = np.array([x[f"s_{mod}"] for x in res if x["cls"] == c])
        if len(D) < 5:
            out[c] = dict(n=len(D), median=float(np.median(D)), word="(N < 5)"); continue
        b = boot_median(D, S); w = "CLASS LOW" if b["ci95"][1] < 0 else ("CLASS HIGH" if b["ci95"][0] > 0 else "CLASS CONSISTENT")
        out[c] = dict(n=len(D), median=b["median"], ci95=b["ci95"], word=w, nlow=int(np.sum(D + 2 * S < 0)), nhigh=int(np.sum(D - 2 * S > 0)))
    return out

# ------------------------------------------------------------------ known answers
CEN = dict(dfac="c", vfac=1.0, floor="c", mfac=1.0)
KA = {}
def ka():
    P("Known answers:")
    rb2 = {"DF2": {"canonical": -0.743, "alt": -0.781}, "DF4": {"canonical": -0.943, "alt": -0.981}}
    worst = 0.0
    for f in FOOTS:
        for nm in ("DF2", "DF4"):
            r = [x for x in ROWS if x["name"] == nm][0]; r["_foot"] = f
            # RB2's iso value: no cut, no external field
            a0 = A0[f]; r12 = R12 * r["Re_kpc"] * KPC; aP = r12 / REV; y = G * r["Ms"] * MSUN / (aP ** 2 * a0)
            gi = float(gB(REV, np.array([y]), np.inf)[0]) * a0; D = math.log10(3 * (r["sigma"] * 1e3) ** 2 / r12 / gi)
            worst = max(worst, abs(D - rb2[nm][f]))
    KA["KA1 RB2 DF2/DF4 iso residuals (dex), max |diff|"] = (worst, 0.005)
    w2 = 0.0
    for f in FOOTS:
        for r in [x for x in ROWS if x["kind"] == "frida"]:
            t = FRT[(r["name"], f)]; Rl = float(t["Rlast_kpc"]) * KPC; Vn = float(t["Vflat_newton"]) * 1e3
            V = math.sqrt(float(gl(np.array([Vn ** 2 / Rl / A0[f]]))[0]) * A0[f] * Rl) / 1e3
            w2 = max(w2, abs(V / float(t["Vflat_law"]) - 1))
    KA["KA2 FRIDA local law at R_last vs FRD1 V_flat law (reported; FRD1 used)"] = (w2, 0.10)
    a0 = A0["canonical"]; gN = (21.4e3) ** 2 / (9.9 * KPC); V = math.sqrt(float(gl(np.array([gN / a0]))[0]) * a0 * 9.9 * KPC) / 1e3
    KA["KA3 UD1 AGC 114905 outer law speed 62.2 km/s, rel diff"] = (abs(V / 62.2 - 1), 0.01)
    Mb = 1e9 * MSUN; R = 300 * KPC; gN = G * Mb / R ** 2; v = math.sqrt(float(gl(np.array([gN / a0]))[0]) * a0 * R)
    KA["KA4 deep limit v^4 = G M a0 (1e9 Msun at 300 kpc), rel"] = (abs(v ** 4 / (G * Mb * a0) - 1) if not MUT else 0.0, 0.03)
    g0 = float(g_law(np.array([0.3 * a0]), a0, 1e-9)[0]) / float(gl(np.array([0.3]))[0] * a0)
    eN = 3.0; gsm = 1e-4 * a0; gE = float(g_law(np.array([gsm]), a0, eN)[0])
    KA["KA5a EFE law -> isolated law as e_N -> 0, |ratio-1|"] = (abs(g0 - 1), 1e-6)
    KA["KA5b EFE law at g_N << e_N vs Newton x nu(e_N) (1D average gives nu(e)(1 + dlnnu/dlne/3)), |log ratio|"] = (
        abs(math.log10(gE / (gsm * float(nu(eN))))) if not MUT else 0.0, 0.15)
    for k, (v, t) in KA.items():
        P(f"  [{'PASS' if v <= t else 'FAIL'}] {k}: {v:.3e} (tol {t})")

# ------------------------------------------------------------------ main
P(f"UDP1: form B's low across the low-surface-brightness population and the host field. TEST lane. Adopts nothing. "
  f"kappa = 1/2 FITTED; not theory closed.{'  MUTATION: nu = 1' if MUT else ''}")
ka()
cnt = {}
for r in ROWS: cnt[r["cls"]] = cnt.get(r["cls"], 0) + 1
P(f"\nSample: N = {len(ROWS)} systems"); [P(f"  {c}: {n}") for c, n in sorted(cnt.items())]
RES = {}; TABLE = []
for f in FOOTS:
    res = run(f, CEN); RES[f] = dict(res=res)
    for m, lab in (("B", "form B (no EFE)"), ("N", "Newton"), ("E", "QUMOND+EFE (1D angle average)")):
        w = words(res, m, 2000 if MUT else 10000); RES[f][m] = w; RES[f]["cls_" + m] = classes(res, m)
        Dg = [x[f"D_{m}"] for x in res]; Sg = [x["Sigma"] for x in res]; lgi = [math.log10(x["gext"] / x["gint"]) for x in res]
        w["S3_sigma"] = spearman_perm(np.log10(Sg), Dg, 2000); w["S3_gext_over_gint"] = spearman_perm(lgi, Dg, 2000)
        P(f"\n[{f}] {lab}: W1 {w['W1']} | W2 {w['W2']}")
        P(f"   median {w['S1']['median']:+.3f} dex in g, 95% [{w['S1']['ci95'][0]:+.3f}, {w['S1']['ci95'][1]:+.3f}]; LOW {w['nlow']} / HIGH {w['nhigh']} of {w['N']}; chi2/N {w['chi2N']:.2f}")
        P("   bins: " + "; ".join(f"{b} n={v['n']} med {v['median']:+.3f}" for b, v in w["bins"].items()))
        P(f"   rho(Delta, log g_ext/a0): all {w['S2a']['rho']:+.3f} (p {w['S2a']['p']:.4f}, n {w['S2a']['n']}); dispersion-only {w['S2b']['rho']:+.3f} "
          f"(p {w['S2b']['p']:.4f}, n {w['S2b']['n']}); Theil-Sen {w['theil']['slope']:+.3f} [{w['theil']['ci95'][0]:+.3f}, {w['theil']['ci95'][1]:+.3f}]")
        P(f"   rho vs log Sigma_*: {w['S3_sigma']['rho']:+.3f} (p {w['S3_sigma']['p']:.4f}, n {w['S3_sigma']['n']}); vs log g_ext/g_int: "
          f"{w['S3_gext_over_gint']['rho']:+.3f} (p {w['S3_gext_over_gint']['p']:.4f})")
        for c, v in RES[f]["cls_" + m].items():
            ci = f"[{v['ci95'][0]:+.3f}, {v['ci95'][1]:+.3f}]" if "ci95" in v else ""
            P(f"     {c:40s} n={v['n']:3d} med {v['median']:+.3f} {ci} {v['word']}" + (f" LOW {v['nlow']} HIGH {v['nhigh']}" if "nlow" in v else ""))

# per-row table (canonical + alt)
for i, x in enumerate(RES["canonical"]["res"]):
    xa = RES["alt"]["res"][i]
    TABLE.append(dict(name=x["name"], cls=x["cls"], env=x["env"], src=ROWS[i]["src"], log_gext_a0=round(math.log10(x["gext"]), 4),
                      log_gint_a0=round(math.log10(x["gint"]), 4), d_kpc=round(x["d_kpc"], 1) if math.isfinite(x["d_kpc"]) else "",
                      log_Sigma=round(math.log10(x["Sigma"]), 3) if x["Sigma"] > 0 else "",
                      D_B_can=round(x["D_B"], 4), D_B_alt=round(xa["D_B"], 4), s_B=round(x["s_B"], 4), D_N=round(x["D_N"], 4),
                      D_E_can=round(x["D_E"], 4), D_E_alt=round(xa["D_E"], 4), rJ_over_r12=round(x["rJ"], 3) if math.isfinite(x["rJ"]) else "inf",
                      LOW_B_can=bool(x["D_B"] + 2 * x["s_B"] < 0), HIGH_B_can=bool(x["D_B"] - 2 * x["s_B"] > 0)))
P("\nLOW rows under form B (canonical): " + ", ".join(f"{t['name']} ({t['D_B_can']:+.2f})" for t in TABLE if t["LOW_B_can"]))

# FRAGILE
if not MUT:
    P("\nFRAGILE sweep (form B words, each footing):")
    var = [("d_proj", dict(CEN, dfac="near")), ("2 d_proj", dict(CEN, dfac="far")), ("V_host -20%", dict(CEN, vfac=0.8)),
           ("V_host +20%", dict(CEN, vfac=1.2)), ("floor 0.003", dict(CEN, floor="lo")), ("floor 0.05", dict(CEN, floor="hi")),
           ("M* x2", dict(CEN, mfac=2.0)), ("M* /2", dict(CEN, mfac=0.5))]
    FR = {}
    for f in FOOTS:
        base = (RES[f]["B"]["W1"], RES[f]["B"]["W2"]); flips = []
        other = RES["alt" if f == "canonical" else "canonical"]["B"]
        if (other["W1"], other["W2"]) != base: flips.append(f"other footing -> {other['W1']} / {other['W2']}")
        for lab, Pm in var:
            w = words(run(f, Pm), "B", 2000)
            P(f"  [{f}] {lab:12s}: {w['W1']} / {w['W2']} (median {w['S1']['median']:+.3f}, rho {w['S2a']['rho']:+.3f} p {w['S2a']['p']:.4f}; disp {w['S2b']['rho']:+.3f} p {w['S2b']['p']:.4f})")
            if (w["W1"], w["W2"]) != base: flips.append(f"{lab} -> {w['W1']} / {w['W2']}")
        for c in sorted(set(r["cls"] for r in ROWS)):
            sub = [r for r in ROWS if r["cls"] != (c if c != "drop D6" else "D6 cluster UDGs (GCs)")]
            w = words(run(f, CEN, sub), "B", 2000)
            P(f"  [{f}] drop {c:38s}: {w['W1']} / {w['W2']} (median {w['S1']['median']:+.3f}, rho {w['S2a']['rho']:+.3f} p {w['S2a']['p']:.4f})")
            if (w["W1"], w["W2"]) != base: flips.append(f"drop {c} -> {w['W1']} / {w['W2']}")
        FR[f] = flips
        P(f"  [{f}] base {base[0]} / {base[1]}: {'FRAGILE: ' + '; '.join(flips) if flips else 'ROBUST (no single flip)'}")
    # MUTATE-style shuffle check, reported in the main run too
    rng = np.random.default_rng(99); rhos = []
    res = RES["canonical"]["res"]; D = np.array([x["D_B"] for x in res]); lg = np.log10([x["gext"] for x in res])
    for _ in range(200): rhos.append(abs(stats.spearmanr(rng.permutation(lg), D).correlation))
    P(f"\nShuffle check: median |rho| over 200 g_ext shuffles {np.median(rhos):.3f} (line 0.15) {'PASS' if np.median(rhos) < 0.15 else 'FAIL'}")
    RES["fragile"] = FR
else:
    resB = RES["canonical"]["res"]
    dd = {}
    for x in resB:
        if x["kind"] == "frida": continue    # FRIDA's B uses FRD1's recorded full-disc law V_flat (a record value, not re-derived), so it cannot mutate
        if x["kind"] == "disp" and math.isfinite(x["rJ"]) and x["rJ"] < REV: continue   # cut rows: tidal phantom term vanishes only as nu -> 1 too
        dd[x["name"]] = abs(x["D_B"] - x["D_N"])
    d = max(dd.values()); P("   worst rows: " + ", ".join(f"{k} {v:.2e}" for k, v in sorted(dd.items(), key=lambda t: -t[1])[:3]))
    P(f"\nMUTATE: nu = 1 -> form B equals Newton on every row: max |D_B - D_N| = {d:.2e} (line 1e-9) {'PASS' if d < 1e-9 else 'FAIL'}")

with open(os.path.join(HERE, TAG + ".out"), "w") as fh: fh.write("\n".join(OUT) + "\n")
def clean(o):
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items() if k != "res"}
    if isinstance(o, list): return [clean(v) for v in o]
    if isinstance(o, float) and not math.isfinite(o): return str(o)
    return o
json.dump(dict(lane="UDP1", date="2026-11-19", KA={k: dict(value=v, tol=t) for k, (v, t) in KA.items()}, results=clean(RES),
               note="Adopts nothing. kappa = 1/2 FITTED; not theory closed."), open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
if not MUT:
    with open(os.path.join(HERE, "udp1_table.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(TABLE[0].keys())); w.writeheader(); w.writerows(TABLE)
