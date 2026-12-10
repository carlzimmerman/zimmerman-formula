"""SOC1 post: D1's K0 against the algebraic-mode record values, the exact-field reading (form B's AQUAL T added at every
f_g, an approximation for f_g < 1), and POST HOC diagnostics that set no word: SPARC gas-dominated dwarfs at fixed
U = 0.50, HUD stellar-mass sweep at f_g = 0, f_g = 0 with the HI enclosed within R.  Executes soc1.py up to its main
grid (read-only).  Writes soc1_post.json."""
import os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
_src = open(os.path.join(HERE, "soc1.py")).read(); _cut = _src.index("# ================================================================== main grid")
NS = {"__file__": os.path.join(HERE, "soc1.py"), "__name__": "soc1_exec"}
exec(compile(_src[:_cut], "soc1.py", "exec"), NS)
Q8, GALS, UPS, A0, FOOTS, FGRID, member, HUD = (NS[k] for k in ("Q8", "GALS", "UPS", "A0", "FOOTS", "FGRID", "member", "HUD"))
GASDOM, MASSIVE, LINE = NS["GASDOM"], NS["MASSIVE"], NS["LINE"]
OUT = {}
lU, lN = np.log(Q8.UPS), np.log(Q8.NODES)
def preT(foot):
    return [np.array([np.interp(lU, lN, T[:, j]) for j in range(T.shape[1])])
            for T in (np.load(os.path.join(Q8.PARTS, foot, f"{i:03d}.npz"), allow_pickle=False)["T"] for i in range(len(GALS)))]

def stat(f, a0, PRE=None, fixU=None):
    rows = []
    for gi, q in enumerate(GALS):
        lgp = np.log10(np.maximum(member(q["GB"], q["GS"] + f * q["GG"], a0), 1e-300))
        if PRE is not None: lgp = lgp + PRE[gi]
        OK, W = q["OK"], q["W"]
        r = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
        wr2 = (Wm * r * r).sum(0); wr = (Wm * r).sum(0); ws = Wm.sum(0)
        k = int(np.argmin(wr2 / np.maximum(ws, 1e-300))) if fixU is None else int(np.argmin(np.abs(UPS - fixU)))
        rows.append((wr2[k], wr[k], ws[k]))
    def pooled(idx):
        a = sum(rows[i][0] for i in idx); b = sum(rows[i][1] for i in idx); c = sum(rows[i][2] for i in idx)
        return dict(rms=math.sqrt(a / c), mean=b / c)
    return dict(all=pooled(range(len(rows))), massive=pooled(MASSIVE), gasdom=pooled(GASDOM))

REF_ALG = {"canonical": 0.054087, "alt": 0.053718}       # KLP2 FROZEN_CRITERIA l.98 / RESULT l.69 (QX8 KA1)
REF_EXACT = {"canonical": 0.0563, "alt": 0.0558}          # the record's G10a row (PD1 P2, exact field)
for foot in FOOTS:
    a0 = A0[foot]; PRE = preT(foot); o = {}
    s1 = stat(1.0, a0); o["K0_alg"] = dict(rms=s1["all"]["rms"], ref=REF_ALG[foot], pass_=abs(s1["all"]["rms"] - REF_ALG[foot]) <= 1e-6 + 5e-7)
    ex = []
    for f in FGRID:
        s = stat(f, a0, PRE=PRE); Ln = LINE[foot]
        w = all([s["all"]["rms"] <= Ln["rms"], abs(s["all"]["mean"]) <= 0.05, s["massive"]["rms"] <= Ln["massive"], abs(s["massive"]["mean"]) <= 0.05])
        ex.append(dict(f=f, rms=s["all"]["rms"], mean=s["all"]["mean"], gasdom_mean=s["gasdom"]["mean"], word="PASSES" if w else "FAILS"))
    o["exact_field"] = ex; o["K0_exact"] = dict(rms=ex[-1]["rms"], ref=REF_EXACT[foot], pass_=abs(ex[-1]["rms"] - REF_EXACT[foot]) <= 5e-4)
    o["fixU050_gasdom"] = [dict(f=f, **{k: v for k, v in stat(f, a0, fixU=0.50)["gasdom"].items()}) for f in (0.0, 0.25, 0.5, 0.75, 1.0)]
    o["fixU050_all"] = [dict(f=f, **{k: v for k, v in stat(f, a0, fixU=0.50)["all"].items()}) for f in (0.0, 0.5, 1.0)]
    # HUD M* sweep at f_g = 0 (M_b fixed; M_star x m, gas takes the rest)
    sw = {}
    for m in (0.5, 1.0, 2.0):
        rows = [dict(h, fgas=1 - (1 - h["fgas"]) * m) for h in HUD]
        sw[str(m)] = float(np.median(NS["hud_delta"](0.0, foot, rows=rows)))
    o["hud_f0_Mstar_sweep"] = sw
    # f_g = 0 with HI enclosed within R (same enclosed model as soc1.py's alternative)
    exec_ns = {}
    enc = []
    from scipy.optimize import brentq
    for h in HUD:
        MHI = h["Mg"] / 1.33; RHI = 0.5 * 10 ** (0.506 * math.log10(MHI) - 3.293)
        fn = lambda hh: MHI / (2 * math.pi * hh * hh) * math.exp(-RHI / hh) - 1e6
        hh = brentq(fn, RHI / 2, 50 * RHI) if fn(RHI / 2) > 0 else RHI / 2
        x = h["R"] / hh; Mg = h["Mg"] * (1 - (1 + x) * math.exp(-x)); Mb = h["Mb"] - h["Mg"] + Mg
        enc.append(dict(h, Mb=Mb, Mg=Mg, fgas=Mg / Mb, gN=NS["G"] * Mb * NS["MSUN"] / (h["R"] * NS["KPC"]) ** 2))
    o["hud_enclosed_by_f"] = {str(f): float(np.median(NS["hud_delta"](f, foot, rows=enc))) for f in (0.0, 0.5, 1.0)}
    OUT[foot] = o
    print(foot, json.dumps({k: v for k, v in o.items() if k != "exact_field"}, indent=None))
    print(foot, "exact field:", [(e["f"], round(e["rms"], 4), round(e["mean"], 4), round(e["gasdom_mean"], 4), e["word"]) for e in ex[::4]] + [(ex[-1]["f"], round(ex[-1]["rms"], 4), ex[-1]["word"])])
json.dump(OUT, open(os.path.join(HERE, "soc1_post.json"), "w"), indent=1)
print("written soc1_post.json")
