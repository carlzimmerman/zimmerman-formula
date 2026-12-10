"""KSD1: does a Milky Way satellite carry its own clock?  Criterion (FROZEN_CRITERIA.md + DEPARTURES D1) and the dSph
grade.  RB2's loaders, MC build, law, Jacobi cut and boot_median are executed read-only from rb2.py (everything above
its "RES = dict(lane" line); KMS1's motion screen is re-typed here (S = 1 / (1 + (v tau / r)^2); TK: 1/(1+(v/c_K)^2))
and checked against kms1.json (K0b).
Run:  OMP_NUM_THREADS=1 nice -n 15 python3 -B ksd1.py [--m1 | --m2]
  --m1 : c_K -> 1000 km/s (every moving body subsonic);  --m2 : a0 x 10 (tau, law, Lambda_E, the build's y).
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
M1 = "--m1" in sys.argv; M2 = "--m2" in sys.argv; MUT = M1 or M2
TAG = "_MUTATE_m1" if M1 else ("_MUTATE_m2" if M2 else "")
RB2D = os.path.join(REPO, "closure_2026_11_09/RB2_form_b_hosted_rows")
KMSD = os.path.join(REPO, "closure_2026_12_09/KMS1_motion_screen_two_dr4_outcomes")
argv0 = sys.argv; sys.argv = [argv0[0]]
src = open(os.path.join(RB2D, "rb2.py")).read()
R = {"__file__": os.path.join(RB2D, "rb2.py"), "__name__": "rb2_defs"}
exec(compile(src[:src.index('RES = dict(lane="RB2"')], os.path.join(RB2D, "rb2.py"), "exec"), R)
sys.argv = argv0
LOG = []
def P(s=""):
    print(s, flush=True); LOG.append(str(s))
CHK = {}
def check(n, ok, msg):
    CHK[n] = dict(ok=bool(ok), msg=msg); P(f"{n} {'PASS' if ok else 'FAIL'}  {msg}")

# KMS1 / ASG1 constants for the screen; RB2's for its own pipeline
Gs, MSs, PCs, KPCs, C = 6.6743e-11, 1.98892e30, 3.0856775814913673e16, 3.0856775814913673e19, 299792458.0
KMS = 1e3; YR = 3.15576e7
FOOTS = ("canonical", "alt")
A0 = {f: R["A0"][f] * (10.0 if M2 else 1.0) for f in FOOTS}
if MUT: R["A0"] = dict(A0)                                   # m2: RB2's own readers see a0 x 10 too
CK = {f: (1000.0 if M1 else {"canonical": 0.834, "alt": 0.895}[f]) for f in FOOTS}
CK_P9 = {"canonical": 4.9e-5, "alt": 5.3e-5}
CKTK = {"TK0": {"canonical": 0.834, "alt": 0.895}, "TK9": {"canonical": 4.9e-5, "alt": 5.3e-5}}
R3 = {"canonical": 123.9, "alt": 116.2}; R3_LOW = 99.48          # MW standing region (RGD1; RSC1 low bracket)
TAUS = ["TH", "TC", "TL", "TD", "TK0", "TK9"]
TIE = ["R-TH", "R-TC", "R-TK0", "R-TK9"]

def tau_of(tid, Mb, a0):
    if tid == "TH": return C / (5.79 * a0)
    if tid == "TC": return C / a0
    if tid == "TL": return math.sqrt(Gs * Mb * MSs / a0) / C
    if tid == "TD": return (Gs * Mb * MSs / a0 ** 3) ** 0.25
    raise ValueError(tid)
def S_motion(tid, r_m, Mb, v_kms, foot, a0):
    if v_kms <= 0: return 1.0
    if tid in ("TK0", "TK9"): return 1.0 / (1.0 + (v_kms / CKTK[tid][foot]) ** 2)
    L = v_kms * KMS * tau_of(tid, Mb, a0)
    return 1.0 / (1.0 + (L / r_m) ** 2)

# ---------------------------------------------------------------------------------- K0b: KMS1's satellite S values
KJ = json.load(open(os.path.join(KMSD, "kms1.json")))
SATS_KMS1 = {"Fornax": (4e7, 0.71, 150.), "Sculptor": (3e6, 0.28, 200.), "Draco": (5e5, 0.22, 150.), "Carina": (5e5, 0.25, 180.),
             "Leo I": (6e6, 0.25, 180.), "Crater II": (4e5, 1.07, 110.)}
if not MUT:
    dk = 0.0
    for f in FOOTS:
        for nm, (Mb, rh, v) in SATS_KMS1.items():
            for t in ("TH", "TD", "TK0"):
                s = S_motion(t, rh * KPCs, Mb, v, f, A0[f]); ref = KJ["satellites"][f][nm][t]
                dk = max(dk, abs(s / ref - 1))
    check("K0b", dk <= 1e-9, f"KMS1 satellite S (TH, TD, TK0; 6 satellites x 2 footings) reproduced: max rel {dk:.1e} (line 1e-9)")

# ---------------------------------------------------------------------------------- RB2's build (same seed and order)
RNG = np.random.default_rng(20261031); DS = {}
for f in FOOTS:
    DS[f] = R["build"](R["SMP"], A0[f], RNG, mvrule=True)
    R["build"](R["SMP"], A0[f], RNG, ups=4.0, binmode="f07", sig_src="lower", drop_ul=True, mvrule=True)
PERI = R["mw_pericentres"]()
EDGE = {}
for r in R["SMP"]:
    e = dict(kind=None, d_strong_kpc=None)
    if r["host"] == "MW":
        p = PERI.get(r["name"])
        e = dict(kind="orbit", d_strong_kpc=p["p16"], peri=p) if p is not None else dict(kind="SE2 r_J/3^(2/3)", d_strong_kpc=None)
    EDGE[r["name"]] = e
CLS = {r["name"]: R["klass"](r) for r in R["SMP"]}
GRADED10 = sorted(R["CLASSICAL"]) + ["Crater II", "Antlia II"]

# ---------------------------------------------------------------------------------- Galactocentric speeds (RB2's error model)
def gc_speed(nmc=500, seed=20261209):
    import astropy.units as u
    from astropy.coordinates import SkyCoord, Galactocentric
    rng = np.random.default_rng(seed); out = {}; fl = R["fl"]; sn = R["split_normal"]
    for r in R["SMP"]:
        if r["host"] != "MW": continue
        Rw = r["_raw"]; v = {k: fl(Rw.get(k)) for k in ("ra", "dec", "distance_modulus", "pmra", "pmdec", "vlos_systemic")}
        if any(v[k] is None for k in v): out[r["name"]] = None; continue
        e = lambda k: 0.5 * ((fl(Rw.get(k + "_em")) or 0.0) + (fl(Rw.get(k + "_ep")) or 0.0))
        dm = sn(rng, v["distance_modulus"], fl(Rw.get("distance_modulus_em")) or 0.0, fl(Rw.get("distance_modulus_ep")) or 0.0, nmc)
        D = np.concatenate([[10 ** ((v["distance_modulus"] + 5) / 5) / 1e3], 10 ** ((dm + 5) / 5) / 1e3])
        pa = np.concatenate([[v["pmra"]], v["pmra"] + rng.normal(0, 1, nmc) * e("pmra")])
        pd = np.concatenate([[v["pmdec"]], v["pmdec"] + rng.normal(0, 1, nmc) * e("pmdec")])
        vl = np.concatenate([[v["vlos_systemic"]], v["vlos_systemic"] + rng.normal(0, 1, nmc) * e("vlos_systemic")])
        c = SkyCoord(ra=np.full(D.shape, v["ra"]) * u.deg, dec=np.full(D.shape, v["dec"]) * u.deg, distance=D * u.kpc,
                     pm_ra_cosdec=pa * u.mas / u.yr, pm_dec=pd * u.mas / u.yr, radial_velocity=vl * u.km / u.s, frame="icrs")
        g = c.transform_to(Galactocentric())
        w = np.sqrt(g.v_x.to_value(u.km / u.s) ** 2 + g.v_y.to_value(u.km / u.s) ** 2 + g.v_z.to_value(u.km / u.s) ** 2)
        out[r["name"]] = dict(central=float(w[0]), p16=float(np.percentile(w[1:], 16)), p84=float(np.percentile(w[1:], 84)))
    return out
WGC = gc_speed()

# ---------------------------------------------------------------------------------- the criterion
gl, gNp, rJ_iso, gB, K_dsph, R12 = R["gl"], R["gNp"], R["rJ_iso"], R["gB"], R["K_dsph"], R["R12"]
def plummer_frac(x): return x ** 3 / (1 + x * x) ** 1.5
def lam_N(Mb_enc, r_m, w, ck):
    return 2 * Gs * Mb_enc * MSs / (r_m * ((w * KMS) ** 2 + (ck * KMS) ** 2))
def vesc2_law(y, a_m, rJ_a, a0, x0=R12):
    """2 int_{x0}^{rJ} g_law dr (SI), Plummer baryons, isolated law (a0 units inside)."""
    xt = min(rJ_a, 1e4) if np.isfinite(rJ_a) else 1e4
    if xt <= x0: return 0.0
    xs = np.geomspace(x0, xt, 4000)
    return float(2 * a0 * a_m * np.trapz(gl(gNp(xs, y)), xs))

def criterion(r, f, w, central):
    """own-clock verdict at r_1/2 for one satellite: main (D1: Mach < 1 or Lambda_N >= 1), generous (Mach < 1 or
    Lambda_E >= 1), history tier H; returns a dict."""
    a0 = A0[f]; Mb = central["Mb"]; a_m = central["a_m"]; r12 = R12 * a_m
    Menc = Mb * plummer_frac(R12)
    ck = CK[f]
    lamN = lam_N(Menc, r12, w, ck)
    v2 = vesc2_law(central["y"], a_m, central["rJ_a"], a0)
    lamE = v2 / ((w * KMS) ** 2 + (ck * KMS) ** 2)
    mach = w / ck
    p = PERI.get(r["name"]); H = bool(p is not None and p["p84"] > R3_LOW)
    own_main = bool(mach < 1 or lamN >= 1); own_gen = bool(mach < 1 or lamE >= 1)      # H reported separately
    RA_pc = 2 * Gs * Menc * MSs / ((w * KMS) ** 2 + (ck * KMS) ** 2) / PCs
    gint = Gs * Menc * MSs / r12 ** 2; d = central["d_m"]; gext = (R["VC"]["MW"] * KMS) ** 2 / d
    tdyn = math.sqrt(r12 ** 3 / (Gs * Menc * MSs)); tpass = r12 / max(w * KMS, 1e-30)
    return dict(w=w, mach=mach, lamN=lamN, lamE=lamE, vesc_law_kms=math.sqrt(v2) / KMS, RA_pc=RA_pc, RA_over_r12=RA_pc * PCs / r12,
                lamN_P9=lam_N(Menc, r12, w, CK_P9[f]), gint_over_gext=gint / gext, r12_over_d=r12 / d,
                lamN_EFE_form=2 * gint / gext * r12 / d * (R["VC"]["MW"] / max(w, 1e-30)) ** 2,
                two_tpass_over_tdyn_sq=2 * (tpass / tdyn) ** 2, t_strip_Myr=tpass / (1e6 * YR),
                P_orb_Gyr=2 * math.pi * d / (R["VC"]["MW"] * KMS) / (1e9 * YR),
                peri=p, H=H, own_main=own_main, own_gen=own_gen, nd=(own_main != own_gen))

def central_of(X, i, r, f):
    a0 = A0[f]
    y = 10 ** float(np.median(X["ly"][i])); a_m = 10 ** float(np.median(X["la"][i])) * R["PC"]
    d = R["Rh_X1"](r); rJ = float(rJ_iso(np.array([y]), K_dsph(3.0, d, a_m, R["VC"]["MW"], a0))[0]) if r["host"] == "MW" else np.inf
    Mb = y * a0 * a_m ** 2 / (R["G"] * R["MSUN"])  # the build's own baryons: y = G M / (a^2 a0)
    return dict(y=y, a_m=a_m, d_m=d, rJ_a=rJ, Mb=Mb)

def delta_with_S(X, i, r, f, S, reading="prim"):
    """per-draw Delta = lb - log10(g_pred / (y / 2 R12^2)), g_pred = g_N + S (g_B - g_N), B = RB2's reading."""
    y = 10 ** X["ly"][i]
    _, rJr = R["dsph_reading"](X, i, r, f, reading, EDGE)
    rJ = rJr * R12
    gN = gNp(R12, y); gb = gB(R12, y, rJ)
    pred = np.log10((gN + S * (gb - gN)) / (y / (2 * R12 ** 2)))
    return X["lb"][i] - pred
def k_i_of(cen, S, f):
    y0 = cen["y"]; out = []
    for yy in (y0 * 1.01, y0 / 1.01):
        rJ = float(rJ_iso(np.array([yy]), K_dsph(3.0, cen["d_m"], cen["a_m"], R["VC"]["MW"], A0[f]))[0])
        g = gNp(R12, yy) + S * (gB(R12, np.array([yy]), rJ)[0] - gNp(R12, yy)); out.append(math.log10(g))
    return (out[0] - out[1]) / (2 * math.log10(1.01))

# ---------------------------------------------------------------------------------- K0a: RB2 per-system primary Delta
if not MUT:
    RBJ = json.load(open(os.path.join(RB2D, "rb2.json")))
    dmax = 0.0; n = 0
    for f in FOOTS:
        X = DS[f]; ref = {p["name"]: p for p in RBJ["footings"][f]["per_system"]}
        for i, r in enumerate(X["rows"]):
            if r["name"] not in GRADED10: continue
            v = delta_with_S(X, i, r, f, 1.0)
            dmax = max(dmax, abs(float(np.median(v)) - ref[r["name"]]["Delta"]["prim"]), abs(float(np.std(v)) - ref[r["name"]]["sd"]["prim"])); n += 1
    check("K0a", n == 20 and dmax <= 1e-9, f"RB2 primary Delta and sd for the 10 graded satellites x 2 footings reproduced with S = 1: max |d| {dmax:.1e} (line 1e-9)")

# ---------------------------------------------------------------------------------- grade
def label_cls(st):
    lo, hi = st["ci95"]
    return "MATCHES" if lo <= 0 <= hi else ("FAILS HIGH" if lo > 0 else "FAILS LOW")
MEMBERS = ["formB(own)", "Newton"] + ["R-" + t for t in TAUS]
RES = dict(mutate=MUT, A0=A0, CK=CK, R3=R3, R3_LOW=R3_LOW, wgc=WGC, crit={}, per={}, classes={}, indiv={}, words={}, info={})
for f in FOOTS:
    X = DS[f]; a0 = A0[f]; RES["crit"][f] = {}; RES["per"][f] = {m: {} for m in MEMBERS}
    P(f"\n== [{f}] the criterion at r_1/2 (MW satellites with kinematics; w = |v| Galactocentric, c_K {CK[f]} km/s)")
    for i, r in enumerate(X["rows"]):
        if r["host"] != "MW" or CLS[r["name"]] is None: continue
        wv = WGC.get(r["name"]); cen = central_of(X, i, r, f)
        if wv is None: continue
        c = criterion(r, f, wv["central"], cen); c["w_p16"], c["w_p84"] = wv["p16"], wv["p84"]
        c["cls"] = CLS[r["name"]]; c["Mb"] = cen["Mb"]; c["r12_pc"] = R12 * cen["a_m"] / R["PC"]; c["d_kpc"] = cen["d_m"] / R["KPC"]
        RES["crit"][f][r["name"]] = c
        if r["name"] in GRADED10:
            p = c["peri"]
            P(f"  {r['name']:<11} M_b {c['Mb']:.2e} r12 {c['r12_pc']:.0f} pc d {c['d_kpc']:.0f} kpc w {c['w']:.0f} [{c['w_p16']:.0f},{c['w_p84']:.0f}] km/s "
              f"Mach {c['mach']:.0f}; R_A {c['RA_pc']:.3g} pc (R_A/r12 {c['RA_over_r12']:.2e}); Lambda_N {c['lamN']:.2e} (P9 c_K {c['lamN_P9']:.2e}); "
              f"Lambda_E {c['lamE']:.3f} (v_esc,law {c['vesc_law_kms']:.1f} km/s); g_int/g_ext {c['gint_over_gext']:.3g}, r12/d {c['r12_over_d']:.2e}; "
              f"t_strip {c['t_strip_Myr']:.2f} Myr vs P_orb {c['P_orb_Gyr']:.2f} Gyr; peri p16/p84 {p['p16']:.0f}/{p['p84']:.0f} kpc vs R_3 {R3_LOW}-{R3[f]} -> H {c['H']}; "
              f"OWN main {c['own_main']} generous {c['own_gen']}")
    # per-system Delta per member
    for i, r in enumerate(X["rows"]):
        if r["host"] != "MW" or CLS[r["name"]] is None: continue
        c = RES["crit"][f].get(r["name"]); cen = central_of(X, i, r, f)
        for m in MEMBERS:
            if m == "formB(own)": S = 1.0
            elif m == "Newton": S = 0.0
            else:
                if c is None: continue
                own = c["own_main"]
                S = 1.0 if own else S_motion(m[2:], R12 * cen["a_m"], cen["Mb"], c["w"], f, a0)
            v = delta_with_S(X, i, r, f, S)
            sd = float(np.std(v)); ki = k_i_of(cen, S, f)
            rec = dict(Delta=float(np.median(v)), sd=sd, S=S, k_i=ki, s_i=math.hypot(sd, R["UPS_PRIOR"] * ki))
            if r["name"] in ("Crater II", "Antlia II"):
                vs = delta_with_S(X, i, r, f, S, "strong"); rec["Delta_strong"] = float(np.median(vs))
            RES["per"][f][m][r["name"]] = rec
    # classical class and individual rows
    P(f"\n== [{f}] grade: MW classical class median (95 %), Crater II / Antlia II per row (|Delta| <= 2 s_i)")
    RES["classes"][f] = {}; RES["indiv"][f] = {}
    for m in MEMBERS:
        per = RES["per"][f][m]
        names = [n for n in sorted(R["CLASSICAL"]) if n in per]
        st = R["boot_median"]([per[n]["Delta"] for n in names], [per[n]["sd"] for n in names])
        lab = label_cls(st); RES["classes"][f][m] = dict(stat=st, label=lab, n=len(names),
                                                        per={n: (per[n]["Delta"], per[n]["S"]) for n in names})
        ind = {}
        for n in ("Crater II", "Antlia II"):
            if n not in per: continue
            q = per[n]; ok = abs(q["Delta"]) <= 2 * q["s_i"]
            ind[n] = dict(Delta=q["Delta"], s_i=q["s_i"], S=q["S"], label="MATCHES" if ok else ("HIGH" if q["Delta"] > 0 else "LOW"),
                          Delta_strong=q.get("Delta_strong"))
        RES["indiv"][f][m] = ind
        uf = [n for n, cc in CLS.items() if cc == "MW ultra-faint" and n in per]
        stu = R["boot_median"]([per[n]["Delta"] for n in uf], [per[n]["sd"] for n in uf]) if len(uf) >= 3 else None
        RES["info"].setdefault(f, {})[m] = dict(ultra_faint=stu, n_uf=len(uf))
        P(f"  {m:<11} classical ({len(names)}) median {st['median']:+.3f} [{st['ci95'][0]:+.3f}, {st['ci95'][1]:+.3f}] {lab}; "
          + "; ".join(f"{n} {d['Delta']:+.3f} (2 s_i {2*d['s_i']:.3f}, S {d['S']:.2g}) {d['label']} [strong {d['Delta_strong']:+.3f}]" for n, d in ind.items())
          + (f" | ultra-faints with kinematics ({len(uf)}) {stu['median']:+.3f} [{stu['ci95'][0]:+.3f}, {stu['ci95'][1]:+.3f}]" if stu else ""))
        P("      per system (Delta, S): " + ", ".join(f"{n} {per[n]['Delta']:+.2f} ({per[n]['S']:.2g})" for n in names))
    # words
    W = {}
    crit10 = {n: RES["crit"][f][n] for n in GRADED10 if n in RES["crit"][f]}
    nd_cls = [n for n in sorted(R["CLASSICAL"]) if n in crit10 and crit10[n]["nd"]]
    H_cls = [n for n in sorted(R["CLASSICAL"]) if n in crit10 and crit10[n]["H"]]
    for m in ["R-" + t for t in TAUS]:
        own = [n for n in GRADED10 if n in crit10 and crit10[n]["own_main"]]
        clab = RES["classes"][f][m]["label"]; il = {n: d["label"] for n, d in RES["indiv"][f][m].items()}
        fails = ([f"MW classical ({clab})"] if clab != "MATCHES" else []) + [f"{n} ({l})" for n, l in il.items() if l != "MATCHES"]
        # sensitivity: H / ND classical objects given their own clock (S = 1)
        und = sorted(set(nd_cls) | set(H_cls)); clab_alt = clab
        if und:
            per = RES["per"][f][m]; perB = RES["per"][f]["formB(own)"]
            names = [n for n in sorted(R["CLASSICAL"]) if n in per]
            st2 = R["boot_median"]([(perB if n in und else per)[n]["Delta"] for n in names], [(perB if n in und else per)[n]["sd"] for n in names])
            clab_alt = label_cls(st2)
        if und and clab_alt != clab: w = "NOT DETERMINED BY THE ACTION"
        elif len(own) == len(GRADED10) and not fails: w = "SATELLITES KEEP THEIR CLOCK"
        elif not own and (clab != "MATCHES" or all(l != "MATCHES" for l in il.values())): w = "SATELLITES LOSE IT"
        else: w = "PARTIAL"
        W[m] = dict(word=w, own=own, fails=fails, nd=nd_cls, H=H_cls, class_label_if_undetermined_keep=clab_alt)
        P(f"  WORD [{f}] {m}: {w}; own clock {own}; failing {fails}; ND {nd_cls}; H {H_cls} (class label with those at S = 1: {clab_alt})")
    tw = sorted({W[m]["word"] for m in TIE})
    W["footing"] = tw[0] if len(tw) == 1 else "MIXED: " + "; ".join(f"{m} {W[m]['word']}" for m in TIE)
    RES["words"][f] = W
    P(f"  FOOTING WORD [{f}] (R-TH, R-TC, R-TK0, R-TK9): {W['footing']}; R-TD: {W['R-TD']['word']}")

# ---------------------------------------------------------------------------------- the other objects (criterion)
P("\n== the criterion on the other objects (both footings; Lambda_N at the graded radius)")
OTH = {}
for f in FOOTS:
    ck = CK[f]; o = {}
    for nm, Mb, r_m, w in (("wide binary 2 kAU", 1.5, 2e3 * 1.495978707e11, 229.8), ("wide binary 20 kAU", 1.5, 2e4 * 1.495978707e11, 229.8),
                          ("halo binary 2 kAU at 300 km/s", 1.5, 2e3 * 1.495978707e11, 300.0), ("halo binary 2 kAU at 150 km/s", 1.5, 2e3 * 1.495978707e11, 150.0),
                          ("Pal 4 at 1 pc, 50 km/s", 3e4, PCs, 50.0), ("Pal 4 at 20 pc, 150 km/s", 3e4, 20 * PCs, 150.0),
                          ("Sun at Mercury", 1.0, 0.387 * 1.495978707e11, 229.8), ("Sun at R_SUN", 1.0, 6.957e8, 229.8)):
        lam = lam_N(Mb, r_m, w, ck); own = bool(w < ck or lam >= 1)
        o[nm] = dict(lamN=lam, mach=w / ck, own=own, RA_AU=2 * Gs * Mb * MSs / ((w * KMS) ** 2 + (ck * KMS) ** 2) / 1.495978707e11)
        P(f"  [{f}] {nm}: Mach {w/ck:.0f}; Lambda_N {lam:.3g}; R_A {o[nm]['RA_AU']:.3g} AU; own clock {own}")
    # isolated dwarfs (LG field, w = 0): own clock; speed at which they would lose it at r_1/2
    X = DS[f]; iso = {}
    for i, r in enumerate(X["rows"]):
        if CLS[r["name"]] != "LG field": continue
        cen = central_of(X, i, r, f); r12 = R12 * cen["a_m"]; Menc = cen["Mb"] * plummer_frac(R12)
        wl = math.sqrt(max(2 * Gs * Menc * MSs / r12 - (ck * KMS) ** 2, 0.0)) / KMS
        iso[r["name"]] = dict(lamN_w0=lam_N(Menc, r12, 0.0, ck), w_lose_kms=wl)
    o["LG field"] = iso
    P(f"  [{f}] LG field ({len(iso)}), w = 0: Lambda_N at r_1/2 {min(v['lamN_w0'] for v in iso.values()):.3g} to {max(v['lamN_w0'] for v in iso.values()):.3g} -> own clock; "
      f"they would lose it above w = {min(v['w_lose_kms'] for v in iso.values()):.1f} to {max(v['w_lose_kms'] for v in iso.values()):.1f} km/s relative to their local clock")
    OTH[f] = o
RES["others"] = OTH

# ---------------------------------------------------------------------------------- K1: planted satellites
if not MUT:
    P("\n== K1 planted satellites")
    f = "canonical"; X = DS[f]; a0 = A0[f]
    iF = next(i for i, r in enumerate(X["rows"]) if r["name"] == "Fornax"); rF = X["rows"][iF]; cF = central_of(X, iF, rF, f)
    ca = criterion(rF, f, 0.0, cF); cb = criterion(rF, f, 150.0, cF)
    Sb = 1.0 if cb["own_main"] else S_motion("TH", R12 * cF["a_m"], cF["Mb"], 150.0, f, a0)
    da = float(np.median(delta_with_S(X, iF, rF, f, 1.0 if ca["own_main"] else 0.0))); db = float(np.median(delta_with_S(X, iF, rF, f, Sb)))
    dB = float(np.median(delta_with_S(X, iF, rF, f, 1.0))); dN = float(np.median(delta_with_S(X, iF, rF, f, 0.0)))
    big = dict(y=None); Mbig = 1e11; r12 = 300 * PCs; lam_big = lam_N(Mbig * plummer_frac(R12), r12, 30.0, CK[f])
    check("K1a", ca["own_main"] and abs(da - dB) < 1e-12, f"Fornax-like at w = 0: own clock {ca['own_main']}, Delta {da:+.4f} = form B {dB:+.4f}")
    check("K1b", (not cb["own_main"]) and abs(db - dN) < 1e-3, f"Fornax-like at 150 km/s: own clock {cb['own_main']}, TH Delta {db:+.4f} ~ Newton {dN:+.4f} (S {Sb:.2g})")
    check("K1c", lam_big >= 1, f"planted 1e11 Msun, r_1/2 300 pc, 30 km/s: Lambda_N {lam_big:.3g} >= 1 -> own clock")
    # (d) synthetic classical sets: sigma from form B or from Newton (central values, no scatter), graded both ways
    rng = np.random.default_rng(7)
    idx = [i for i, r in enumerate(X["rows"]) if r["name"] in R["CLASSICAL"]]
    res_d = {}
    for gen in ("B", "N"):
        dl = {1.0: [], 0.0: []}; sds = []
        for i in idx:
            r = X["rows"][i]; y = 10 ** X["ly"][i]
            _, rJr = R["dsph_reading"](X, i, r, f, "prim", EDGE)
            gtrue = gB(R12, y, rJr * R12) if gen == "B" else gNp(R12, y)
            lb_syn = np.log10(gtrue / (y / (2 * R12 ** 2))) + rng.normal(0, 0.05, y.shape)   # 0.05 dex measurement noise
            for S in (1.0, 0.0):
                pred = np.log10((gNp(R12, y) + S * (gB(R12, y, rJr * R12) - gNp(R12, y))) / (y / (2 * R12 ** 2)))
                dl[S].append(lb_syn - pred)
        for S in (1.0, 0.0):
            st = R["boot_median"]([float(np.median(v)) for v in dl[S]], [float(np.std(v)) for v in dl[S]])
            res_d[(gen, S)] = label_cls(st)
    ok_d = res_d[("B", 1.0)] == "MATCHES" and res_d[("B", 0.0)] == "FAILS HIGH" and res_d[("N", 1.0)] == "FAILS LOW" and res_d[("N", 0.0)] == "MATCHES"
    check("K1d", ok_d, "synthetic classical sets: " + ", ".join(f"gen {g} graded S={int(S)}: {l}" for (g, S), l in res_d.items()))

fails = [k for k, v in CHK.items() if not v["ok"]]
RES["checks"] = CHK; RES["wall_s"] = time.time() - T0
P(f"\nfailed checks: {fails}; wall {RES['wall_s']:.0f} s")
json.dump(RES, open(os.path.join(HERE, f"ksd1{TAG}.json"), "w"), indent=1,
          default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else (bool(o) if isinstance(o, np.bool_) else (None if o is None else str(o))))
open(os.path.join(HERE, f"ksd1{TAG}.out"), "w").write("\n".join(LOG) + "\n")
sys.exit(1 if fails else 0)
