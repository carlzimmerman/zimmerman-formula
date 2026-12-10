"""SOC1: the law's boost sourced by a stars-weighted mass, g_eff = g_star + f_g g_gas, Newton counting all baryons.
Spec: FROZEN_CRITERIA.md (local e65c94d597, origin c66cc99e30), committed alone before this file.
Record modules are imported read-only: LAW2 law2_core (rows, LCU1 executed read-only), HLD1 hld1_core (hold-out rows
and its boot_med / h2_allow), QX8 qx8.load_sparc (the G10a loader).  The G10a statistic is KLP2 klp2_g10a.sparc_stat's
logic with the predicted field replaced by the member's.  Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never
pooled.  No network.  usage: python3 soc1.py  (writes soc1.json)"""
import os, sys, io, csv, json, math, contextlib
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
with contextlib.redirect_stdout(io.StringIO()):
    import law2_core as L2                                                     # noqa: E402
HC = L2.HC
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field")); _a = sys.argv; sys.argv = [_a[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8                                                           # noqa: E402
sys.argv = _a

G, MSUN, KPC = L2.G, L2.MSUN, L2.KPC
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTS = ("canonical", "alt")
FGRID = [round(0.05 * i, 2) for i in range(21)]
# KLP2 klp2_g10a.LINE (pd1.json L0 + 0.010), copied verbatim
LINE = {"canonical": dict(rms=0.05604648661757261 + 0.010, massive=0.037514303790206184 + 0.010),
        "alt": dict(rms=0.055825899993940685 + 0.010, massive=0.032597834214805194 + 0.010)}
OUT = {}
def P(*a): print(*a, flush=True)
def nuB(y): y = np.asarray(y, float); return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-300))

def member(gN, geff, a0):
    """g_pred = g_N + g_eff (nu_B(g_eff/a0) - 1); boost 0 where g_eff <= 0"""
    gN = np.asarray(gN, float); geff = np.asarray(geff, float)
    boost = np.where(geff > 0, geff * (nuB(np.maximum(geff, 1e-300) / a0) - 1.0), 0.0)
    return gN + boost

# ================================================================== SPARC G10a (QX8 loader, KLP2 statistic)
GALS = Q8.load_sparc(); UPS = Q8.UPS
MASSIVE = [i for i, q in enumerate(GALS) if q["meta"]["Vflat"] >= 250.0]
for q in GALS:
    q["GS"] = UPS[None, :] * (q["Vdisk"][:, None] ** 2 + 1.4 * q["Vbul"][:, None] ** 2) * 1e6 / q["Rm"][:, None]
    q["GG"] = np.broadcast_to((np.sign(q["Vgas"]) * q["Vgas"] ** 2 * 1e6 / q["Rm"])[:, None], q["GS"].shape)
    assert np.allclose(q["GS"] + q["GG"], q["GB"], rtol=1e-12, atol=0)
GASDOM = [i for i, q in enumerate(GALS) if 1.33 * q["meta"]["MHI"] > 0.5 * q["meta"]["L36"]]

def sparc_stat(f, a0, GO_override=None):
    rows = []; iu = []
    for gi, q in enumerate(GALS):
        gp = member(q["GB"], q["GS"] + f * q["GG"], a0)
        lgp = np.log10(np.maximum(gp, 1e-300))
        GO = q["GO"] if GO_override is None else GO_override[gi]
        OK, W = q["OK"], q["W"]
        r = np.where(OK, np.log10(GO)[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
        wr2 = (Wm * r * r).sum(0); wr = (Wm * r).sum(0); ws = Wm.sum(0)
        k = int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
        rows.append((wr2[k], wr[k], ws[k])); iu.append(k)
    def pooled(idx):
        wr2 = sum(rows[i][0] for i in idx); wr = sum(rows[i][1] for i in idx); ws = sum(rows[i][2] for i in idx)
        return dict(rms=float(math.sqrt(wr2 / ws)), mean=float(wr / ws))
    return dict(all=pooled(range(len(rows))), massive=pooled(MASSIVE), gasdom=pooled(GASDOM),
                U_median=float(np.median(UPS[np.asarray(iu)])), U_gasdom_median=float(np.median(UPS[np.asarray(iu)[GASDOM]])), iu=iu)

def g10a(f, foot, a0=None):
    s = sparc_stat(f, A0[foot] if a0 is None else a0); Ln = LINE[foot]
    c = dict(rms=s["all"]["rms"] <= Ln["rms"], mean=abs(s["all"]["mean"]) <= 0.05,
             massive_rms=s["massive"]["rms"] <= Ln["massive"], massive_mean=abs(s["massive"]["mean"]) <= 0.05)
    s["conditions"] = {k: bool(v) for k, v in c.items()}; s["word"] = "PASSES" if all(c.values()) else "FAILS"
    s["GD"] = bool(abs(s["gasdom"]["mean"]) <= 0.05)
    return s

# ================================================================== point-mass rows
def hud_rows():
    out = []
    for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_table.csv"))):
        if x["kind"] != "hud": continue
        Mb = float(x["Mb"]); R = float(x["R_kpc"]); Mg = 1.33 * 2.356e5 * float(x["D"]) ** 2 * float(x["S"])
        gN = G * Mb * MSUN / (R * KPC) ** 2
        D0 = {"canonical": float(x["Delta_can"]), "alt": float(x["Delta_alt"])}
        gobs = gN * float(nuB(gN / A0["canonical"])) * 10 ** D0["canonical"]
        out.append(dict(name=x["name"], Mb=Mb, Mg=Mg, fgas=Mg / Mb, R=R, gN=gN, gobs=gobs, D0=D0, Dkm=float(x["D"]), S=float(x["S"])))
    return out
HUD = hud_rows()
assert all(0 < h["fgas"] < 1 for h in HUD)

def hud_delta(f, foot, rows=None, a0=None):
    a0 = A0[foot] if a0 is None else a0; rows = HUD if rows is None else rows
    return np.array([math.log10(h["gobs"] / float(member(h["gN"], h["gN"] * (1 - h["fgas"] + f * h["fgas"]), a0))) for h in rows])

def boot(D, nb=4000, seed=20261209):
    rng = np.random.default_rng(seed); n = len(D)
    m = np.array([np.median(D[rng.integers(0, n, n)]) for _ in range(nb)])
    return float(np.median(D)), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))

LAWROWS = L2.build()
AGC = [o for o in LAWROWS if o["group"] == "AGC114905"][0]
def agc_delta(f, foot):
    fg = AGC["Mgas"] / AGC["Mb"]; gN = AGC["gbar"]
    return math.log10(AGC["gobs"] / float(member(gN, gN * (1 - fg + f * fg), A0[foot])))
RAWCUBE = {"canonical": -0.837, "alt": -0.876}                       # RAW_CUBE frozen central reading (record)

# SPARC R5 (LCU1's SOBJ names; component fields from rotmod at the last three points, M/L 0.5 / 0.7 as LCU1)
def r5_rows():
    out = []
    for nm, s in L2.LC["SOBJ"].items():
        a = np.loadtxt(os.path.join(REPO, "real_research", "data", "sparc_data", nm + "_rotmod.dat"), comments="#")[-3:]
        R = a[:, 0] * KPC; Vo, Vg, Vd, Vb = (a[:, k] * 1e3 for k in (1, 3, 4, 5))
        out.append(dict(name=nm, gG=Vg * np.abs(Vg) / R, gS=(0.5 * Vd ** 2 + 0.7 * Vb ** 2) / R, gobs=Vo ** 2 / R))
    return out
R5 = r5_rows()
def r5_delta(f, foot):
    D = []
    for o in R5:
        gN = np.maximum(o["gG"] + o["gS"], 1e-16)
        D.append(float(np.mean(np.log10(o["gobs"] / member(gN, o["gS"] + f * o["gG"], A0[foot])))))
    return np.array(D)

# hold-out sets (HLD1 rows, imported)
HOLD = {f: HC.build(f) for f in FOOTS}
IFG = HC.FEATS.index("fg")
def hold_delta(rows, f, foot):
    out = []
    for r in rows:
        fg = r["x"][IFG]; fg = 0.0 if not np.isfinite(fg) else fg
        y = r["y"]; nu = r["nu"]; ye = y * (1 - fg + f * fg)
        pred_over_gN = 1.0 + (ye * (float(nuB(ye)) - 1.0) / y if ye > 0 else 0.0)
        out.append(r["D"] + math.log10(nu / pred_over_gN))
    return np.array(out)

def hold_grade(rows, D1):
    """HLD1 grade_set's H1-H3 with the member's Delta given directly (shift = D1 - D0)."""
    D = np.array([r["D"] for r in rows]); s = np.array([r["sig"] for r in rows]); n = len(D)
    sh = D1 - D
    m0, lo0, hi0 = HC.boot_med(D, s); need = hi0 < 0.0
    mad0, mad1 = float(np.median(np.abs(D))), float(np.median(np.abs(D1)))
    H1 = mad1 <= mad0 + 0.05
    nwrong = int(((sh >= 0.05) & (D1 > s)).sum()); H2 = nwrong <= HC.h2_allow(n)
    m1 = float(np.median(D1)); _, lo1, hi1 = HC.boot_med(D1, s)
    H3 = (m1 >= 0.5 * m0 or hi1 >= 0.0) if need else True
    return dict(n=n, need=bool(need), med0=m0, ci0=[lo0, hi0], med1=m1, ci1=[lo1, hi1], mad0=mad0, mad1=mad1,
                nwrong=nwrong, allow=HC.h2_allow(n), H1=bool(H1), H2=bool(H2), H3=bool(H3), PASS=bool(H1 and H2 and H3))

# ================================================================== BTF (information)
def btf():
    sel = [q for q in GALS if q["meta"]["Vflat"] > 0 and q["meta"]["Q"] <= 2 and q["meta"]["Inc"] >= 30]
    lv = np.log10([q["meta"]["Vflat"] for q in sel])
    Ms = np.array([0.5 * q["meta"]["L36"] for q in sel]) * 1e9; Mg = np.array([1.33 * q["meta"]["MHI"] for q in sel]) * 1e9
    res = []
    for f in FGRID:
        lm = np.log10(Ms + f * Mg)
        b, a = np.polyfit(lv, lm, 1); s_free = float(np.std(lm - (a + b * lv)))
        a4 = float(np.mean(lm - 4 * lv)); s4 = float(np.std(lm - (a4 + 4 * lv)))
        res.append(dict(f=f, slope=float(b), scatter_free=s_free, scatter_slope4=s4))
    return dict(n=len(sel), rows=res, f_min_free=min(res, key=lambda r: r["scatter_free"])["f"],
                f_min_slope4=min(res, key=lambda r: r["scatter_slope4"])["f"])

# ================================================================== main grid
for foot in FOOTS:
    P(f"\n================ {foot}  (a0 = {A0[foot]:.4e})")
    grid = []
    for f in FGRID:
        s = g10a(f, foot); hd = hud_delta(f, foot); hm, hlo, hhi = boot(hd)
        ag = agc_delta(f, foot); r5 = r5_delta(f, foot)
        grid.append(dict(f=f, g10a_word=s["word"], g10a_rms=s["all"]["rms"], g10a_mean=s["all"]["mean"],
                         massive_rms=s["massive"]["rms"], massive_mean=s["massive"]["mean"], conds=s["conditions"],
                         gasdom_mean=s["gasdom"]["mean"], gasdom_rms=s["gasdom"]["rms"], GD=s["GD"], U_med=s["U_median"],
                         U_gasdom=s["U_gasdom_median"], hud_med=hm, hud_ci=[hlo, hhi], agc=ag, r5_med=float(np.median(r5)),
                         hold={k: float(np.median(hold_delta(HOLD[foot][k], f, foot))) for k in HC.SETS_WORD}))
        g = grid[-1]
        P(f"f_g {f:4.2f}  G10a {g['g10a_word']:6s} rms {g['g10a_rms']:.4f} mean {g['g10a_mean']:+.4f} massive {g['massive_rms']:.4f}/{g['massive_mean']:+.4f}"
          f" | gas-dom mean {g['gasdom_mean']:+.4f} rms {g['gasdom_rms']:.4f} U {g['U_gasdom']:.2f}"
          f" | HUD {hm:+.3f} [{hlo:+.3f},{hhi:+.3f}] AGC {ag:+.3f} R5 {g['r5_med']:+.3f}"
          f" | FR {g['hold']['FRIDA']:+.3f} TDG {g['hold']['TDG']:+.3f} MCQ {g['hold']['MCQ']:+.3f} COMA {g['hold']['COMA']:+.3f}")
    # fit rule
    passing = [g for g in grid if g["g10a_word"] == "PASSES"]
    best = min(passing, key=lambda g: (abs(g["hud_med"]), -g["f"])) if passing else grid[-1]
    fstar = best["f"] if passing else 1.0
    fhud = min(grid, key=lambda g: (abs(g["hud_med"]), -g["f"]))
    formB = grid[-1]
    lift = best["hud_med"] - formB["hud_med"]
    hud_reach = best["hud_ci"][1] >= -0.10 and best["hud_ci"][0] <= 0.10
    agc_reach = best["agc"] >= -0.10
    closes = hud_reach and agc_reach
    hold = {k: hold_grade(HOLD[foot][k], hold_delta(HOLD[foot][k], fstar, foot)) for k in HC.SETS_WORD}
    holdout_ok = all(v["PASS"] for v in hold.values())
    # R1 units red team: masses in a unit 0.5 dex larger, G scaled to keep G M fixed in SI
    u = 10 ** 0.5
    def hud_delta_units(f):
        out = []
        for h in HUD:
            Mb_u = h["Mb"] / u; G_u = G * u
            gN = G_u * Mb_u * MSUN / (h["R"] * KPC) ** 2
            out.append(math.log10(h["gobs"] / float(member(gN, gN * (1 - h["fgas"] + f * h["fgas"]), A0[foot]))))
        return np.array(out)
    r1_dev = max(float(np.max(np.abs(hud_delta_units(f) - hud_delta(f, foot)))) for f in FGRID)
    R1 = r1_dev <= 1e-9
    if fstar < 1 and lift >= 0.10 and best["GD"] and closes and holdout_ok and R1:
        word = "BEATS FORM B"
    elif fstar < 1 and lift >= 0.10:
        word = "MOVES"
    else:
        word = "TIES"
    P(f"\n[{foot}] f_g* = {fstar}  (G10a-passing grid: {[g['f'] for g in passing]})")
    P(f"[{foot}] at f_g*: HUD {best['hud_med']:+.3f} (lift {lift:+.3f}), CI {best['hud_ci']}, AGC {best['agc']:+.3f}; G10c closes: {closes}")
    P(f"[{foot}] f_HUD (HUD nearest 0, no G10a constraint) = {fhud['f']}: HUD {fhud['hud_med']:+.3f}, AGC {fhud['agc']:+.3f}, "
      f"G10a {fhud['g10a_word']} rms {fhud['g10a_rms']:.4f} mean {fhud['g10a_mean']:+.4f}, gas-dom mean {fhud['gasdom_mean']:+.4f}")
    for k, v in hold.items():
        P(f"[{foot}] hold-out {k}: n {v['n']} med {v['med0']:+.3f} -> {v['med1']:+.3f} need {v['need']} H1 {v['H1']} H2 {v['H2']} ({v['nwrong']}/{v['allow']}) H3 {v['H3']} PASS {v['PASS']}")
    P(f"[{foot}] R1 units: max |dDelta| {r1_dev:.2e} -> {R1}")
    P(f"[{foot}] WORD: {word}")
    OUT[foot] = dict(grid=grid, passing=[g["f"] for g in passing], fstar=fstar, best=best, lift=lift, fhud=fhud,
                     hud_reach=hud_reach, agc_reach=agc_reach, closes=closes, hold=hold, holdout_ok=holdout_ok,
                     R1=R1, r1_dev=r1_dev, word=word,
                     agc_rawcube_approx=RAWCUBE[foot] + (best["agc"] - formB["agc"]),
                     agc_rawcube_approx_fhud=RAWCUBE[foot] + (fhud["agc"] - formB["agc"]))

# ================================================================== controls
P("\n================ controls")
CTRL = {}
REC = {"g10a_rms": {"canonical": 0.0563, "alt": 0.0558}, "hud": {"canonical": -0.507, "alt": -0.545},
       "frida": {"canonical": -0.346, "alt": -0.384}, "agc": {"canonical": -0.996, "alt": -1.033}}
for foot in FOOTS:
    g1 = OUT[foot]["grid"][-1]
    hold_eq = max(float(np.max(np.abs(hold_delta(HOLD[foot][k], 1.0, foot) - np.array([r["D"] for r in HOLD[foot][k]])))) for k in HC.SETS_WORD)
    k0 = dict(g10a_rms=g1["g10a_rms"], g10a_word=g1["g10a_word"], hud=g1["hud_med"], agc=g1["agc"],
              frida=float(np.median(hold_delta(HOLD[foot]["FRIDA"], 1.0, foot))), hold_max_dev=hold_eq)
    k0["pass"] = bool(abs(k0["g10a_rms"] - REC["g10a_rms"][foot]) <= 5e-4 and k0["g10a_word"] == "PASSES"
                      and abs(k0["hud"] - REC["hud"][foot]) <= 0.002 and abs(k0["agc"] - REC["agc"][foot]) <= 0.002
                      and abs(k0["frida"] - REC["frida"][foot]) <= 0.002 and hold_eq <= 1e-9)
    # K1 planted f = 0.40
    rng = np.random.default_rng(20261209); a0 = A0[foot]
    iu = sparc_stat(1.0, a0)["iu"]
    GOp = []
    for gi, q in enumerate(GALS):
        k = iu[gi]; gp = member(q["GB"][:, k], q["GS"][:, k] + 0.40 * q["GG"][:, k], a0)
        GOp.append(np.maximum(gp, 1e-300) * 10 ** rng.normal(0, 0.05, len(gp)))
    f_sp = min(FGRID, key=lambda f: sparc_stat(f, a0, GO_override=GOp)["all"]["rms"])
    hp = []
    for h in HUD:
        gp = float(member(h["gN"], h["gN"] * (1 - h["fgas"] + 0.40 * h["fgas"]), a0))
        hp.append(dict(h, gobs=gp * 10 ** rng.normal(0, 0.05)))
    f_hu = min(FGRID, key=lambda f: abs(float(np.median(hud_delta(f, foot, rows=hp)))))
    k1 = dict(f_sparc=f_sp, f_hud=f_hu, pass_=bool(abs(f_sp - 0.40) <= 0.10 + 1e-9 and abs(f_hu - 0.40) <= 0.10 + 1e-9))
    mut = g10a(1.0, foot, a0=10 * A0[foot])
    mu = dict(word=mut["word"], rms=mut["all"]["rms"], mean=mut["all"]["mean"], pass_=mut["word"] == "FAILS")
    CTRL[foot] = dict(K0=k0, K1=k1, MUTATE=mu, R1=OUT[foot]["R1"])
    P(f"[{foot}] K0 {k0}\n[{foot}] K1 {k1}\n[{foot}] MUTATE a0x10: {mu}")

# ================================================================== alternatives (form B, f_g = 1)
P("\n================ alternatives (form B)")
ALT = {}
def hud_formB(rows, foot):
    a0 = A0[foot]
    return np.array([math.log10(h["gobs"] / (h["gN"] * float(nuB(h["gN"] / a0)))) for h in rows])
def scaled(s=None, enclosed=False):
    out = []
    for h in HUD:
        Mg = h["Mg"]
        if s is not None: Mg = Mg * s
        if enclosed:
            MHI = h["Mg"] / 1.33; RHI = 0.5 * 10 ** (0.506 * math.log10(MHI) - 3.293)        # kpc
            fn = lambda hh: MHI / (2 * math.pi * hh * hh) * math.exp(-RHI / hh) - 1e6         # Msun/kpc^2
            hmax = RHI / 2
            if fn(hmax) > 0:
                hh = brentq(fn, hmax, 50 * RHI)            # the extended root (more gas outside R): generous to the alternative
            else:
                hh = hmax
            x = h["R"] / hh; Mg = h["Mg"] * (1 - (1 + x) * math.exp(-x))
        Mb = h["Mb"] - h["Mg"] + Mg
        out.append(dict(h, Mb=Mb, Mg=Mg, gN=G * Mb * MSUN / (h["R"] * KPC) ** 2))
    return out
for foot in FOOTS:
    base = float(np.median(hud_formB(HUD, foot)))
    he = float(np.median(hud_formB(scaled(s=1 / 1.33), foot)))
    enc_rows = scaled(enclosed=True); enc = float(np.median(hud_formB(enc_rows, foot)))
    enc_frac = float(np.median([r["Mg"] / h["Mg"] for r, h in zip(enc_rows, HUD)]))
    kD = 10 ** (base + 0.10)                                             # D -> kD lowers Delta by log k
    fs = lambda s: float(np.median(hud_formB(scaled(s=s), foot))) + 0.10
    s_need = brentq(fs, 1e-4, 1.0) if fs(1e-4) > 0 else float("nan")
    tdg0 = float(np.median([r["D"] for r in HOLD[foot]["TDG"]]))
    tdgs = float(np.median(hold_delta(HOLD[foot]["TDG"], OUT[foot]["fstar"], foot)))
    tdg0f = float(np.median(hold_delta(HOLD[foot]["TDG"], 0.0, foot)))
    ALT[foot] = dict(base=base, no_helium=he, HI_enclosed=enc, HI_enclosed_frac_median=enc_frac, distance_factor_needed=kD,
                     gas_scale_needed=s_need, tdg_formB=tdg0, tdg_fstar=tdgs, tdg_f0=tdg0f)
    P(f"[{foot}] {ALT[foot]}")

BTF = btf()
P("\n================ BTF (SPARC, Vflat>0, Q<=2, i>=30): n", BTF["n"])
for r in BTF["rows"]:
    P(f"f {r['f']:4.2f} slope {r['slope']:.2f} scatter(free) {r['scatter_free']:.4f} scatter(slope 4) {r['scatter_slope4']:.4f}")
P("f minimising scatter: free", BTF["f_min_free"], " slope-4", BTF["f_min_slope4"])

json.dump(dict(OUT=OUT, CTRL=CTRL, ALT=ALT, BTF=BTF, n_gasdom=len(GASDOM), n_sparc=len(GALS), n_hud=len(HUD)),
          open(os.path.join(HERE, "soc1.json"), "w"), indent=1, default=lambda o: o if not isinstance(o, np.generic) else o.item())
P("\nwritten soc1.json")
