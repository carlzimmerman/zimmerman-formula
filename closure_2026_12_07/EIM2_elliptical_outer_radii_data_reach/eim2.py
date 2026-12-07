# EIM2: are the 2 / 4 / 8 Re grading points of the elliptical row inside each galaxy's X-ray data range?
# Own code (imports neither eim1.py nor qx18.py). Usage: python3 -I eim2.py <repo root> [--mutate]
# Reads: real_research/data/humphrey2006_ellipticals.tsv, EIM1's frozen eim1_inputs.csv, this lane's frozen eim2_inputs.csv.
import sys, math, csv, json
import numpy as np

REPO = sys.argv[1]
MUT = "--mutate" in sys.argv
HERE = REPO + "/closure_2026_12_07/EIM2_elliptical_outer_radii_data_reach/"
G, MS, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
LINE = 0.15
RHO24 = 1e-24 * 1e3 * KPC**3 / MS          # 1e-24 g/cm^3 in Msun / kpc^3
MULT = (2.0, 4.0, 8.0)

def load_csv(path):
    rows = [l for l in open(path) if not l.startswith("#")]
    return {r["name"]: r for r in csv.DictReader(rows)}

hum = [l.rstrip("\n").split("\t") for l in open(REPO + "/real_research/data/humphrey2006_ellipticals.tsv") if not l.startswith("#")]
hum = [dict(zip(hum[0], r)) for r in hum[1:]]
e1 = load_csv(REPO + "/closure_2026_12_07/EIM1_elliptical_imf_and_hot_gas_regrade/eim1_inputs.csv")
e2 = load_csv(HERE + "eim2_inputs.csv")
NAMES = [d["name"] for d in hum]
H = {d["name"]: d for d in hum}

def trap(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))

# ---------- figure reads ----------
def fig(name):
    r = e2[name]
    f = lambda k: float(r[k])
    R3 = lambda x: f("f3_Rref") * 10 ** ((x - f("f3_xref")) / f("f3_D"))
    R2 = lambda x: f("f2_Rref") * 10 ** ((x - f("f2_xref")) / f("f2_D"))
    edges = [R3(float(v)) for v in r["f3_edges"].split(";")]
    rho = [10 ** (-1.0 - (float(v) - f("f3_y01")) / f("f3_ydec")) for v in r["f3_levels"].split(";")]   # 1e-25 g/cm^3
    frame3, frame2 = R3(f("f3_frame")), R2(f("f2_frame"))
    rin, cen = R2(f("f2_tip")), R2(f("f2_apex"))
    eq2 = lambda c: (2 * c ** 1.5 - rin ** 1.5) ** (2.0 / 3.0)
    c_lo, c_hi = R2(f("f2_apex") - 1), R2(f("f2_apex") + 1)
    return dict(edges=edges, rho=rho, frame=min(frame3, frame2), frame3=frame3, frame2=frame2, rin_last=edges[-1],
                centre=cen, eq2=eq2(cen), eq2_lo=eq2(c_lo), eq2_hi=eq2(c_hi))

FIG = {n: fig(n) for n in NAMES}

def mgas_h(name, r):                         # Humphrey Fig. 3 model histogram, shells of constant density
    F = FIG[name]; ed = [0.0] + F["edges"] + [float("inf")]; m = 0.0
    for i, rho in enumerate(F["rho"]):
        lo, hi = ed[i], min(ed[i + 1], r)
        if hi > lo: m += 4.0 / 3.0 * math.pi * (hi ** 3 - lo ** 3) * rho * 0.1 * RHO24
    return m

def mgas_b(name, r):                         # EIM1's Babyk+2018 beta model as read (scaled to Humphrey's distance)
    row = e1[name]; beta, rc, rho0, DA = (float(row[k]) for k in ("gas_beta", "gas_rc_kpc", "gas_rho0_1e-24gcc", "gas_DA_Mpc"))
    s = float(H[name]["D_Mpc"]) / DA; x = np.linspace(0, r / s, 20001)
    return 4 * math.pi * rho0 * RHO24 * trap((1 + (x / rc) ** 2) ** (-1.5 * beta) * x ** 2, x) * s ** 2.5

# ---------- stars, observed mass, law ----------
def alpha(name, kind, r):
    row = e1[name]; aG = float(row["alphaG"]); Re = float(H[name]["Re_kpc"])
    if kind == "K": return np.ones_like(r)
    if kind == "G": return np.full_like(r, aG)
    gk = row["grad_kind"]
    if gk == "none": return np.where(r <= 0.4 * Re, aG, 1.0) if aG != 1.0 else np.ones_like(r)
    conv = float(row["grad_kpcH_per_unit"])
    if gk == "points":
        pts = [tuple(map(float, p.split(":"))) for p in row["grad_param"].split(";")]
        return np.interp(r, [p[0] * conv for p in pts], [p[1] for p in pts])
    kv = dict(p.split("=") for p in row["grad_param"].split(";"))
    return 10 ** (float(kv["a"]) * np.minimum(r / conv, float(kv["rmax"])) + float(kv["b"]))

_ms = {}
def mstar(name, kind, r):
    key = (name, kind, round(r, 6))
    if key not in _ms:
        d = H[name]; a = float(d["Re_kpc"]) / 1.8153
        x = np.linspace(0, r, 60001); F = x ** 2 / (x + a) ** 2
        _ms[key] = float(d["ups_krou"]) * float(d["LK_1e11"]) * 1e11 * float(np.sum(alpha(name, kind, 0.5 * (x[1:] + x[:-1])) * np.diff(F)))
    return _ms[key]

def mobs(name, r):
    d = H[name]; LK = float(d["LK_1e11"]) * 1e11; Mfit = float(d["ups_fit"]) * LK
    c = float(d["c"]); rs = float(d["Rvir_kpc"]) / c; a = float(d["Re_kpc"]) / 1.8153
    mc = math.log(1 + c) - c / (1 + c)
    return (float(d["Mvir_1e12"]) * 1e12 - Mfit) * (math.log(1 + r / rs) - (r / rs) / (1 + r / rs)) / mc + Mfit * r ** 2 / (r + a) ** 2

GAS = {"none": lambda n, r: 0.0, "as read": mgas_b, "/10": lambda n, r: 0.1 * mgas_b(n, r), "H-gas": mgas_h}

def off(name, r, a0, kind, gas):
    Mb = mstar(name, kind, r) + GAS[gas](name, r)
    rm = r * KPC; gN = G * Mb * MS / rm ** 2
    Mlaw = (0.5 * gN + math.sqrt(0.25 * gN ** 2 + a0 * gN)) * rm ** 2 / G / MS
    return math.log10(mobs(name, r) / Mlaw)

# ---------- masks and words ----------
def measured(rpt, rout):
    return (rpt > rout) if MUT else (rpt <= rout)

def masks(rout):                              # rout: dict name -> R_out
    return {n: [measured(m * float(H[n]["Re_kpc"]), rout[n]) for m in MULT] for n in NAMES}

def word(k):
    return "MEASURED" if k >= 6 else ("EXTRAPOLATED" if k <= 2 else "MIXED")

def dmeas(mask, a0, kind, gas):
    per, pts = [], {m: [] for m in MULT}
    for n in NAMES:
        v = [off(n, m * float(H[n]["Re_kpc"]), a0, kind, gas) for m in MULT]
        got = [x for x, ok in zip(v, mask[n]) if ok]
        if got: per.append(float(np.mean(got)))
        for m, x, ok in zip(MULT, v, mask[n]):
            if ok: pts[m].append(x)
    return (float(np.mean(per)) if per else float("nan")), len(per), {m: ((float(np.mean(v)) if v else float("nan")), len(v)) for m, v in pts.items()}

out, res = [], {}
P = lambda s="": out.append(s)
INF = {n: float("inf") for n in NAMES}
ROUT_B = {n: FIG[n]["frame"] for n in NAMES}                 # graded: FRAME (lower bound)
ROUT_A = {n: FIG[n]["eq2_hi"] for n in NAMES}                # reading A: EQ2 + read error

P("EIM2" + (" MUTATE (inequality inverted)" if MUT else "") + ": elliptical row, X-ray data reach vs the 2 / 4 / 8 Re grading points")
P("kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. Radii in kpc at Humphrey+2006's distances.")
P()
P("Figure reads (Humphrey+2006 Figs 2, 3):")
P(f"{'galaxy':8s} {'Re':>5s} {'8Re':>6s} {'lastbin_in':>10s} {'FRAME(>=)':>9s} {'CENTRE':>7s} {'EQ2 (lo-hi)':>20s} {'FRAME/Re':>8s}")
for n in NAMES:
    F = FIG[n]; Re = float(H[n]["Re_kpc"])
    P(f"{n:8s} {Re:5.1f} {8*Re:6.1f} {F['rin_last']:10.1f} {F['frame']:9.1f} {F['centre']:7.1f} {F['eq2']:7.1f} ({F['eq2_lo']:5.1f}-{F['eq2_hi']:5.1f}) {F['frame']/Re:8.1f}")
res["fig"] = {n: {k: v for k, v in FIG[n].items() if k not in ("edges", "rho")} for n in NAMES}

# ---------- controls ----------
P(); P("Controls:")
if not MUT:
    exp = {"canonical": {"K": 0.2099, "G": 0.0836, "C": 0.1422}, "alt": {"K": 0.1888, "G": 0.0650, "C": 0.1224}}
    k0 = max(abs(dmeas(masks(INF), a0, k, "none")[0] - exp[f][k]) for f, a0 in A0.items() for k in "KGC")
    P(f"  K0 EIM1 rows reproduced with R_out = inf: max |dD| = {k0:.5f} (<= 1e-4): {'PASS' if k0 <= 1e-4 else 'FAIL'}")
    r3 = {n: 3 * float(H[n]["Re_kpc"]) for n in NAMES}; m3 = masks(r3)
    cnt = [sum(m3[n][i] for n in NAMES) for i in range(3)]
    d3 = {k: dmeas(m3, A0["canonical"], k, "none")[0] for k in "KGC"}
    e3 = {"K": 0.081, "G": -0.061, "C": -0.001}
    k1 = word(cnt[0]) == "MEASURED" and word(cnt[1]) == "EXTRAPOLATED" and word(cnt[2]) == "EXTRAPOLATED" and all(abs(d3[k] - e3[k]) <= 1e-3 for k in "KGC")
    P(f"  K1 planted reach 3 Re: words {word(cnt[0])} / {word(cnt[1])} / {word(cnt[2])}; D_meas canonical K {d3['K']:+.4f} G {d3['G']:+.4f} C {d3['C']:+.4f} (expect +0.081 / -0.061 / -0.001): {'PASS' if k1 else 'FAIL'}")
    res["controls"] = {"K0_max_dD": k0, "K0": bool(k0 <= 1e-4), "K1": bool(k1)}
    if not (k0 <= 1e-4 and k1):
        P("GRADER FAILED: a control did not pass; no word."); print("\n".join(out)); sys.exit(2)

# ---------- words ----------
P(); P("Per galaxy, grading points against the data reach (A = EQ2 + read error; B = FRAME lower bound, graded):")
mA, mB = masks(ROUT_A), masks(ROUT_B)
res["points"] = {}
for n in NAMES:
    F = FIG[n]; Re = float(H[n]["Re_kpc"]); lab = []
    for i, m in enumerate(MULT):
        r = m * Re
        edge = (not MUT) and (F["frame"] < r <= F["eq2_hi"])
        lab.append(f"{m:.0f}Re={r:5.1f}: A {'MEAS' if mA[n][i] else 'EXTR'} / B {'MEAS' if mB[n][i] else 'EXTR'}{' (EDGE)' if edge else ''}")
    P(f"  {n:8s} " + " | ".join(lab))
    res["points"][n] = {"A": [bool(x) for x in mA[n]], "B": [bool(x) for x in mB[n]]}
cA = [sum(mA[n][i] for n in NAMES) for i in range(3)]; cB = [sum(mB[n][i] for n in NAMES) for i in range(3)]
P()
for i, m in enumerate(MULT):
    P(f"  ROW WORD at {m:.0f} Re: reading A {cA[i]} of 7 -> {word(cA[i])}; reading B (graded) {cB[i]} of 7 -> {word(cB[i])}")
res["counts"] = {"A": cA, "B": cB}; res["words"] = {"A": [word(k) for k in cA], "B": [word(k) for k in cB]}

if MUT:
    import copy
    MUT = False; nA, nB = masks(ROUT_A), masks(ROUT_B); MUT = True
    changed = sum(mB[n][i] != nB[n][i] for n in NAMES for i in range(3))
    bite = changed == 21
    P(); P(f"MUTATE: {changed} of 21 points changed their word under the inverted inequality: {'BITES' if bite else 'DOES NOT BITE'}")
    res["mutate"] = {"changed": changed, "bites": bool(bite)}
    open(HERE + "eim2_MUTATE.out", "w").write("\n".join(out) + "\n"); json.dump(res, open(HERE + "eim2_MUTATE.json", "w"), indent=1)
    print("\n".join(out)); sys.exit(0 if bite else 1)

# ---------- re-grade inside the data (information) ----------
P(); P("Re-grade on MEASURED points only (INFORMATION; line 0.15 dex). D_all = EIM1's row; D_A / D_B = measured points under reading A / B.")
res["regrade"] = {}
for f, a0 in A0.items():
    P(f"[{f}]")
    P(f"  {'row':3s} {'gas':8s} {'D_all':>8s} {'D_A':>8s} {'D_B':>8s} {'n_gal B':>7s}   2Re / 4Re / 8Re means on B-measured points (count)   D_last (at FRAME)")
    res["regrade"][f] = {}
    for kind in "KGC":
        for gas in GAS:
            dall = dmeas(masks(INF), a0, kind, gas)[0]
            dA = dmeas(mA, a0, kind, gas)[0]; dB, nB_, pr = dmeas(mB, a0, kind, gas)
            dl = float(np.mean([off(n, FIG[n]["frame"], a0, kind, gas) for n in NAMES]))
            P(f"  {kind:3s} {gas:8s} {dall:+8.4f} {dA:+8.4f} {dB:+8.4f} {nB_:7d}   " + " / ".join(f"{pr[m][0]:+.3f} ({pr[m][1]})" for m in MULT) + f"   {dl:+.3f}")
            res["regrade"][f][kind + "|" + gas] = {"D_all": dall, "D_A": dA, "D_B": dB, "n_B": nB_, "per_radius_B": {str(int(m)): pr[m] for m in MULT}, "D_last": dl}
    P(f"  per galaxy, row C (no gas / H-gas): offset at 2Re, 4Re, 8Re, FRAME")
    res["regrade"][f]["per_galaxy_C"] = {}
    for n in NAMES:
        Re = float(H[n]["Re_kpc"]); rr = [2 * Re, 4 * Re, 8 * Re, FIG[n]["frame"]]
        v0 = [off(n, r, a0, "C", "none") for r in rr]; v1 = [off(n, r, a0, "C", "H-gas") for r in rr]
        P(f"    {n:8s} " + " ".join(f"{x:+.3f}" for x in v0) + "   |   " + " ".join(f"{x:+.3f}" for x in v1))
        res["regrade"][f]["per_galaxy_C"][n] = {"none": v0, "H-gas": v1}

# ---------- gas: three readings inside 8 Re ----------
P(); P("Hot gas inside 8 Re [1e10 Msun] and as a fraction of M_obs(<8 Re):")
P(f"  {'galaxy':8s} {'as read':>8s} {'/10':>7s} {'H-gas':>7s} {'as read / H-gas':>15s}   fractions of M_obs: as read, /10, H-gas")
res["gas8"] = {}
for n in NAMES:
    r = 8 * float(H[n]["Re_kpc"]); b, h, mo = mgas_b(n, r), mgas_h(n, r), mobs(n, r)
    P(f"  {n:8s} {b/1e10:8.2f} {b/1e11:7.3f} {h/1e10:7.3f} {b/h:15.1f}   {100*b/mo:5.2f} %  {10*b/mo:5.2f} %  {100*h/mo:5.2f} %")
    res["gas8"][n] = {"as_read": b, "H": h, "ratio": b / h, "f_as_read": b / mo, "f_H": h / mo}
r100 = {n: 100 * mgas_h(n, min(100.0, FIG[n]["frame"])) / mobs(n, min(100.0, FIG[n]["frame"])) for n in NAMES}
P("  H-gas / M_obs inside min(100 kpc, FRAME) [%]: " + ", ".join(f"{n[3:]} {v:.2f}" for n, v in r100.items()) + "   (paper: <~1 % within 100 kpc)")
res["gas100_pct"] = r100

open(HERE + "eim2.out", "w").write("\n".join(out) + "\n"); json.dump(res, open(HERE + "eim2.json", "w"), indent=1)
print("\n".join(out))
