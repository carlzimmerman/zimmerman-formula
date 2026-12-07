"""EIM1: re-grade QX18's elliptical row with measured IMF (alpha vs Kroupa) and published hot gas.
Criteria EIM1_CRITERIA.md (4b1d6e64e9); departure 1 (1576464f15); inputs eim1_inputs.csv (3772844873).
QX18's definitions (loader, mass models, glaw, Mlaw, radii, line) are executed read-only from qx18.py's source text,
up to its main block, so QX18's outputs are never rewritten. kappa = 1/2 FITTED. Adopts nothing.
    python3 eim1.py            -> eim1.json / eim1.out
    python3 eim1.py --mutate   -> eim1_MUTATE.json / eim1_MUTATE.out (exit 1 if a mutation does not bite)
"""
import os, sys, json, math, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
QXP = os.path.join(REPO, "closure_2026_11_06", "QX18_elliptical_gate", "qx18.py")
src = open(QXP).read(); src = src[:src.index("RES = dict(")]          # definitions only
QX = {"__file__": QXP, "__name__": "qx18_defs"}
_argv = sys.argv; sys.argv = [QXP]; exec(compile(src, QXP, "exec"), QX); sys.argv = _argv
GAL, Mlaw, glaw, A0, LINE, RADII, lab, qx_offsets = (QX[k] for k in ("GAL", "Mlaw", "glaw", "A0", "LINE", "RADII", "lab", "offsets"))

MUT = "--mutate" in sys.argv; TAG = "eim1_MUTATE" if MUT else "eim1"; OUT = []
def P(s): print(s, flush=True); OUT.append(s)

QX18_PRINTED = {"canonical": (0.2099, 0.0711), "alt": (0.1888, 0.0528)}
DH = {"NGC720": 25.7, "NGC1407": 26.8, "NGC4125": 22.2, "NGC4261": 29.3, "NGC4472": 15.1, "NGC4649": 15.6, "NGC6482": 58.8}
RHO_UNIT = 1e-24 * (3.0857e21) ** 3 / 1.989e33          # 1e-24 g/cm^3 in Msun/kpc^3

INP = {r["name"]: r for r in csv.DictReader(l for l in open(os.path.join(HERE, "eim1_inputs.csv")) if not l.startswith("#"))}
assert set(INP) == {g["name"] for g in GAL}

# ---------- stars ----------
def Fh(g, r): a = g["Re"] / 1.8153; return r ** 2 / (r + a) ** 2       # Hernquist enclosed fraction (QX18's profile)

def alpha_profile(g):
    """alpha(r_kpc_H) for row C from the galaxy's own published gradient, or None."""
    d = INP[g["name"]]; k = d["grad_kind"]
    if k == "points":
        f = float(d["grad_kpcH_per_unit"])
        pts = [tuple(map(float, p.split(":"))) for p in d["grad_param"].split(";")]
        x = np.array([p[0] for p in pts]) * f; y = np.array([p[1] for p in pts])
        return lambda r: np.interp(r, x, y)                             # held at the end values outside
    if k == "loglin":
        f = float(d["grad_kpcH_per_unit"]); pr = dict(p.split("=") for p in d["grad_param"].split(";"))
        a, b, rmax = float(pr["a"]), float(pr["b"]), float(pr["rmax"]) * f
        return lambda r: 10 ** (a * np.minimum(r, rmax) / f + b)
    return None

def Mstar_factory(g, mode, scale=1.0, alpha_override=None, invert=False):
    """Stellar mass M*(r) in Msun. mode: K, S, G, C. scale multiplies alpha (error rows)."""
    uk, L = g["uk"], g["LK"]; d = INP[g["name"]]
    aG = float(d["alphaG"]) if alpha_override is None else alpha_override
    tr = (lambda x: 1.0 / x) if invert else (lambda x: x)
    if mode == "K": return lambda r: uk * L * Fh(g, r)
    if mode == "S": return lambda r: g["us"] * L * Fh(g, r)
    if mode == "G": return lambda r: tr(aG * scale) * uk * L * Fh(g, r)
    if mode == "C":
        prof = alpha_profile(g) if alpha_override is None else None
        if prof is None:                                                 # alpha inside 0.4 Re, Kroupa outside
            r4 = 0.4 * g["Re"]
            return lambda r: uk * L * (tr(aG * scale) * Fh(g, min(r, r4)) + (Fh(g, r) - Fh(g, r4) if r > r4 else 0.0))
        def M(r):
            x = np.concatenate([[0.0], np.geomspace(1e-4 * g["Re"], r, 20001)])
            F = Fh(g, x); al = tr(prof(x) * scale); am = 0.5 * (al[1:] + al[:-1])
            return uk * L * float(np.sum(am * np.diff(F)))
        return M
    raise ValueError(mode)

# ---------- gas ----------
def Mgas_raw(beta, rc, rho0, r):
    x = np.linspace(0.0, r, 40001); f = (1 + (x / rc) ** 2) ** (-1.5 * beta) * x ** 2
    return 4 * math.pi * rho0 * RHO_UNIT * float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(x)))
def gas_factory(g):
    d = INP[g["name"]]; fD = DH[g["name"]] / float(d["gas_DA_Mpc"])
    beta, rc, rho0 = float(d["gas_beta"]), float(d["gas_rc_kpc"]) * fD, float(d["gas_rho0_1e-24gcc"]) * fD ** -0.5
    return lambda r: Mgas_raw(beta, rc, rho0, r)

GAS = {g["name"]: gas_factory(g) for g in GAL}

# ---------- statistic (QX18's D) ----------
def grade(a0, mstar, gas_sign=0.0, Mobs=None):
    per, pts = [], []
    for g in GAL:
        ms = mstar[g["name"]]; mo = Mobs[g["name"]] if Mobs else g["Mobs"]; ds = []
        for m in RADII:
            r = m * g["Re"]; Mb = ms(r) + gas_sign * GAS[g["name"]](r)
            ds.append(math.log10(mo(r) / Mlaw(Mb, r, a0, glaw)))
        per.append(float(np.mean(ds))); pts.append(ds)
    D = float(np.mean(per)); byr = [float(np.mean([p[i] for p in pts])) for i in range(3)]
    return dict(D=D, per={g["name"]: v for g, v in zip(GAL, per)}, pts={g["name"]: p for g, p in zip(GAL, pts)},
                D_r=byr, growth=byr[2] - byr[0], err_gg=float(np.std(per, ddof=1) / math.sqrt(7)), median=float(np.median(per)))

def MS(mode, **kw): return {g["name"]: Mstar_factory(g, mode, **kw) for g in GAL}
NONE3 = [n for n, d in INP.items() if d["alphaG_flag"] == "NONE-FOUND"]
OWN = [n for n, d in INP.items() if d["alphaG_flag"] in ("TABLE", "TEXT", "FIGURE-READ")]
MEAN4 = float(np.mean([float(INP[n]["alphaG"]) for n in OWN]))
def MS_bracket(mode, kind):
    out = {}
    for g in GAL:
        if g["name"] in NONE3:
            a = g["us"] / g["uk"] if kind == "B-SALP" else MEAN4
            out[g["name"]] = Mstar_factory(g, "G", alpha_override=a)
        else: out[g["name"]] = Mstar_factory(g, mode)
    return out

P(f"EIM1 {'MUTATE' if MUT else 'MAIN'}: QX18 row re-graded with measured IMF and B18 hot gas; D = mean over 7 galaxies of "
  f"mean log10(M_obs/M_law) at 2,4,8 Re; line {LINE}. Own spectroscopic alpha: {len(OWN)} of 7 ({', '.join(OWN)}); "
  f"NONE-FOUND (alpha = 1, departure 1): {', '.join(NONE3)}.")

# gas check vs B18's own M_g within 5 r_e at B18's distance
gchk = {}
for g in GAL:
    d = INP[g["name"]]; m = Mgas_raw(float(d["gas_beta"]), float(d["gas_rc_kpc"]), float(d["gas_rho0_1e-24gcc"]), float(d["gas_5re_kpc"]))
    gchk[g["name"]] = m / (float(d["gas_Mg5re_1e11"]) * 1e11)
P("Gas check (beta-model integral at B18 distance to B18 5 r_e, over B18 M_g): " +
  ", ".join(f"{n} {v:.2f}" for n, v in gchk.items()))
P("Gas used (Humphrey distance) M_gas / M*_Kroupa at 2/4/8 Re: " + "; ".join(
  f"{g['name']} " + "/".join(f"{GAS[g['name']](m*g['Re'])/(g['uk']*g['LK']*Fh(g,m*g['Re'])):.3f}" for m in RADII) for g in GAL))
P("Gas used M_gas(<8 Re) [1e10 Msun]: " + ", ".join(f"{g['name']} {GAS[g['name']](8*g['Re'])/1e10:.2f}" for g in GAL))

RES = dict(tag=TAG, criteria="4b1d6e64e9", departure="1576464f15", inputs="3772844873", line=LINE, own=OWN, none_found=NONE3,
           gas_check=gchk, foot={}, note="kappa = 1/2 FITTED; adopts nothing")
ALL_OK = True; MUT_OK = True

for f, a0 in A0.items():
    o = {}
    # ---- controls ----
    K = grade(a0, MS("K")); S = grade(a0, MS("S")); Ck1 = grade(a0, {g["name"]: Mstar_factory(g, "C", alpha_override=1.0) for g in GAL})
    qk, _ = qx_offsets(a0, "uk"); qs, _ = qx_offsets(a0, "us")
    k0 = (abs(K["D"] - QX18_PRINTED[f][0]) <= 1e-3 and abs(S["D"] - QX18_PRINTED[f][1]) <= 1e-3
          and abs(K["D"] - np.mean(qk)) <= 1e-12 and abs(S["D"] - np.mean(qs)) <= 1e-12 and abs(Ck1["D"] - K["D"]) <= 1e-9)
    # K1 planted alpha 1.6
    syn = {g["name"]: (lambda g: (lambda r: Mlaw(1.6 * g["uk"] * g["LK"] * Fh(g, r), r, a0, glaw)))(g) for g in GAL}
    k1a = grade(a0, MS("G", alpha_override=1.6), Mobs=syn)["D"]; k1b = grade(a0, MS("K"), Mobs=syn)["D"]
    cplant = {g["name"]: Mstar_factory(g, "C", alpha_override=1.6) for g in GAL}
    synC = {g["name"]: (lambda g, ms: (lambda r: Mlaw(ms(r), r, a0, glaw)))(g, cplant[g["name"]]) for g in GAL}
    k1c = grade(a0, cplant, Mobs=synC)["D"]; k1d = grade(a0, MS("K"), Mobs=synC)["D"]
    k1 = abs(k1a) <= 0.01 and k1b >= 0.05 and abs(k1c) <= 0.01 and k1d > 0
    # K2 gas sign
    k2 = True
    for mode in ("K", "S", "G", "C"):
        a_ = grade(a0, MS(mode)); b_ = grade(a0, MS(mode), gas_sign=+1)
        k2 = k2 and all(pb < pa for n in a_["pts"] for pa, pb in zip(a_["pts"][n], b_["pts"][n]))
    ctrl = k0 and k1 and k2; ALL_OK = ALL_OK and ctrl
    o["controls"] = dict(K0=k0, K0_vals=(K["D"], S["D"], Ck1["D"]), K1=k1, K1_vals=(k1a, k1b, k1c, k1d), K2=k2)
    if not MUT:
        P(f"[{f}] K0 alpha=1 no gas D {K['D']:+.4f} (QX18 {QX18_PRINTED[f][0]:+.4f}), Salpeter {S['D']:+.4f} (QX18 {QX18_PRINTED[f][1]:+.4f}), "
          f"row-C path alpha=1 {Ck1['D']:+.4f} -> {'PASS' if k0 else 'FAIL'}")
        P(f"[{f}] K1 planted alpha 1.6: G-path graded 1.6 {k1a:+.5f}, graded 1.0 {k1b:+.4f}; C-path graded planted {k1c:+.5f}, "
          f"graded 1.0 {k1d:+.4f} -> {'PASS' if k1 else 'FAIL'}")
        P(f"[{f}] K2 adding gas lowers every point (K, S, G, C) -> {'PASS' if k2 else 'FAIL'}")
    # ---- rows ----
    rows = {}
    for mode in ("K", "S", "G", "C"):
        for gs, tag in ((0.0, ""), (1.0, "+gas")):
            rows[mode + tag] = grade(a0, MS(mode), gas_sign=gs)
    for mode in ("G", "C"):
        for kind in ("B-SALP", "B-MEAN"):
            for gs, tag in ((0.0, ""), (1.0, "+gas")):
                rows[f"{mode}{tag} [{kind}]"] = grade(a0, MS_bracket(mode, kind), gas_sign=gs)
    # alpha error shifts (reported)
    def errshift(mode):
        sh = []
        for side in ("errhi", "errlo"):
            m = {}
            for g in GAL:
                d = INP[g["name"]]; aG = float(d["alphaG"]); e = float(d["alphaG_" + side])
                sc = (aG + e) / aG if side == "errhi" else (aG - e) / aG
                m[g["name"]] = Mstar_factory(g, mode, scale=sc)
            sh.append(grade(a0, m, gas_sign=1.0)["D"] - rows[mode + "+gas"]["D"])
        return sh
    for mode in ("G", "C"): rows[mode + "+gas"]["alpha_err_shift"] = errshift(mode)
    for k, v in rows.items(): v["err_cfg32"] = math.hypot(v["err_gg"], abs(v["D"] - rows["K"]["D"]))
    o["rows"] = rows
    # ---- MUTATE twin ----
    mres = {}
    for mode in ("G", "C"):
        base = rows[mode + "+gas"]
        inv = grade(a0, {g["name"]: Mstar_factory(g, mode, invert=True) for g in GAL}, gas_sign=1.0)
        sub = grade(a0, MS(mode), gas_sign=-1.0)
        for nm, r_ in (("inv_alpha", inv), ("gas_subtracted", sub)):
            bite = (lab(r_["D"]) != lab(base["D"])) or abs(r_["D"] - base["D"]) > base["err_gg"]
            mres[f"{mode}+gas {nm}"] = dict(D=r_["D"], dD=r_["D"] - base["D"], err=base["err_gg"], bites=bite)
            MUT_OK = MUT_OK and bite
    o["mutate"] = mres
    # ---- words ----
    DG, DC = rows["G+gas"]["D"], rows["C+gas"]["D"]
    if not (ctrl and all(v["bites"] for v in mres.values())) or len(OWN) < 4: word = "NOT EVALUABLE"
    elif abs(DG) <= LINE and abs(DC) <= LINE: word = "ROW PASSES ON MEASURED INPUTS"
    elif abs(DG) > LINE and abs(DC) > LINE: word = "ROW STILL FAILS"
    else: word = "IMF-GRADIENT-DEPENDENT (" + ("row G passes, row C fails" if abs(DG) <= LINE else "row C passes, row G fails") + ")"
    o["word"] = word
    # ---- print ----
    if not MUT:
        P(f"[{f}] {'row':24s} {'D':>8s} {'D@2Re':>7s} {'D@4Re':>7s} {'D@8Re':>7s} {'growth':>7s} {'err_gg':>6s} {'errCFG':>6s} label")
        for k, v in rows.items():
            P(f"[{f}] {k:24s} {v['D']:+8.4f} {v['D_r'][0]:+7.3f} {v['D_r'][1]:+7.3f} {v['D_r'][2]:+7.3f} {v['growth']:+7.3f} "
              f"{v['err_gg']:6.3f} {v['err_cfg32']:6.3f} {lab(v['D'])}" + ("   <- GRADED" if k in ("G+gas", "C+gas") else ""))
        for mode in ("G", "C"):
            s = rows[mode + "+gas"]["alpha_err_shift"]
            P(f"[{f}] {mode}+gas: D shift with every alpha at +1 sigma {s[0]:+.4f}, at -1 sigma {s[1]:+.4f} (reported)")
        for k in ("K", "K+gas", "S+gas", "G", "G+gas", "C", "C+gas"):
            v = rows[k]
            P(f"[{f}]   per galaxy {k:6s}: " + "  ".join(f"{n} {v['per'][n]:+.3f} ({', '.join(f'{x:+.3f}' for x in v['pts'][n])})" for n in v["per"]))
        P(f"[{f}] MUTATE twin (computed here, written separately by --mutate): " +
          "; ".join(f"{k} D {v['D']:+.4f} dD {v['dD']:+.4f} vs err {v['err']:.3f} {'BITES' if v['bites'] else 'NO BITE'}" for k, v in mres.items()))
        P(f"[{f}] outward growth D(8Re)-D(2Re) remains (> 0): " + ", ".join(f"{k} {rows[k]['growth']:+.3f} {'yes' if rows[k]['growth'] > 0 else 'NO'}"
          for k in ("K", "K+gas", "S", "S+gas", "G", "G+gas", "C", "C+gas")))
        br = {kind: (lab(rows[f'G+gas [{kind}]']['D']), lab(rows[f'C+gas [{kind}]']['D'])) for kind in ("B-SALP", "B-MEAN")}
        P(f"[{f}] brackets (information): G+gas / C+gas labels B-SALP {br['B-SALP']}, B-MEAN {br['B-MEAN']}")
        P(f"[{f}] WORD: {word}  (G+gas {DG:+.4f}, C+gas {DC:+.4f}, line {LINE})")
    else:
        for k, v in mres.items():
            P(f"[{f}] {k}: D {v['D']:+.4f}, dD {v['dD']:+.4f}, row err {v['err']:.3f} -> {'BITES' if v['bites'] else 'DOES NOT BITE'}")
    RES["foot"][f] = o

if MUT: P(f"MUTATE: {'ALL BITE' if MUT_OK else 'A MUTATION DOES NOT BITE'}")
P("kappa = 1/2 FITTED. Footings never pooled. G10d's word is not changed by this lane. Adopts nothing.")
def conv(x):
    if isinstance(x, (np.floating, np.bool_)): return x.item()
    raise TypeError(type(x))
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=conv)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if (MUT_OK if MUT else True) else 1)
