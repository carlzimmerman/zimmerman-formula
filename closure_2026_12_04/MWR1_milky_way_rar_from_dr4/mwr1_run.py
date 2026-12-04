#!/usr/bin/env python3
"""MWR1 data run (once): the RAR table, a0 from the Milky Way alone (readings A, B, B'), the kernel band per footing,
sensitivity rows, twins T1 / T2, the second path and the glide row. Criteria FROZEN_CRITERIA.md (b89eca3536); forecast
committed first (6f0bc3bf48).

  nice -n 10 python3 -B mwr1_run.py > mwr1_run.out
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, math, os
import numpy as np
from scipy.optimize import minimize_scalar, brentq
import mwr1_core as C

OUT = {}
CAL = json.load(open(os.path.join(C.HERE, "mwr1_calib.json")))


def P(*a):
    print(*a, flush=True)


def gauss_w(sg):
    return np.exp(-0.5 * ((sg - 1) / C.DS) ** 2)


def a0_rows(D, reading, s_grid=C.S_GRID, s_w=None, parts=None, st=None, nf=None):
    B = C.Bary(D["R"]) if parts is None else C.Bary(D["R"], parts)
    MT = C.model_table(B, reading, s_grid=s_grid)
    p, c2 = C.post_a0(D["V"], D["st"] if st is None else st, D["nf"] if nf is None else nf, MT, s_w=s_w)
    sm = C.summarise(p); sm["chi2_min"] = c2; sm["N"] = len(D["R"])
    return sm


def fmt(sm):
    return (f"a0 {sm['a0_med']:.3e} (68 % {sm['lo68']:.3e}-{sm['hi68']:.3e}; 95 % {sm['lo95']:.3e}-{sm['hi95']:.3e}; "
            f"half-width {sm['rel68'] * 100:.1f} %); z canonical {sm['z_canonical']:+.2f}, alt {sm['z_alt']:+.2f}; "
            f"chi2_min {sm['chi2_min']:.2f} / {sm['N']}" + ("; GRID EDGE" if sm["edge"] else ""))


H = C.load(C.CURVE)
HF = C.load(C.CURVE, rmax_data=None)
B = C.Bary(H["R"])
P("MWR1 data run. POST HOC, information only. Self-built curve, not independent of the theory's author.")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
P(f"forecast (committed before this run): a0 68 % {CAL['forecast']['canonical']['a0_rel68_marg'] * 100:.1f} / "
  f"{CAL['forecast']['alt']['a0_rel68_marg'] * 100:.1f} % -> NOT READABLE; Sun's-bin 95 % half-width "
  f"{CAL['forecast']['canonical']['hw95_marg']:.3f} / {CAL['forecast']['alt']['hw95_marg']:.3f} dex -> READABLE")

# ---------------------------------------------------------------- RAR table
P("\n=== RAR table (full curve; headline = R < 13 kpc marked *). g in 1e-10 m/s^2; y at s = 1")
BF = C.Bary(HF["R"])
gb = BF.gbar(1.0) * C.SI
gobs = HF["V"] ** 2 / HF["R"] * C.SI
eg = 2 * np.sqrt(HF["st"] ** 2 + (C.FLOOR * HF["V"]) ** 2 + (HF["nf"] * HF["V"]) ** 2) / HF["V"] * gobs
tab = []
P(f"  {'R_data':>6} {'R_model':>7} {'y_can':>6} {'y_alt':>6} {'g_bar':>7} {'g_obs':>7} {'err':>6} {'g_obs/g_bar':>11} {'nu_RAR(y_can)':>13} {'nu_RAR(y_alt)':>13}")
for i in range(len(HF["R"])):
    yc, ya = gb[i] / C.A0_SI["canonical"], gb[i] / C.A0_SI["alt"]
    row = dict(R_data=HF["Rd"][i], R_model=HF["R"][i], y_can=yc, y_alt=ya, g_bar=gb[i], g_obs=gobs[i], err=eg[i])
    tab.append(row)
    P(f"  {HF['Rd'][i]:6.2f}{'*' if HF['Rd'][i] < 13 else ' '}{HF['R'][i]:7.2f} {yc:6.3f} {ya:6.3f} {gb[i] * 1e10:7.4f} {gobs[i] * 1e10:7.4f} "
      f"{eg[i] * 1e10:6.4f} {gobs[i] / gb[i]:11.4f} {float(C.nu_rar(yc)):13.4f} {float(C.nu_rar(ya)):13.4f}")
P("  err = diagonal of MWB1's covariance (stat + 2 % floor + normalisation, the last fully correlated); g_bar at s = 1")
OUT["rar_table"] = tab

# ---------------------------------------------------------------- a0
P("\n=== a0 from the Milky Way alone (headline: R < 13 kpc, B1, s uniform on 0.895-1.105)")
a0 = {}
for rd, lab in (("A", "A  galaxy kernel nu_RAR, pointwise"), ("B", "B  form B as the record applies it (CFG553 RM-v)"),
                ("Bp", "B' form B's law read pointwise (simple kernel; information)")):
    a0[rd] = a0_rows(H, rd)
    P(f"  {lab}: {fmt(a0[rd])}")
OUT["a0"] = a0

P("\n  sensitivity rows (reading A unless named; information)")
sens = {}
sens["full range 6-25 kpc"] = a0_rows(HF, "A")
sens["full range, reading B"] = a0_rows(HF, "B")
G = C.load(os.path.join(C.FRAG, "mwd1_dr4_mwb1_gspphot.json")); GF = C.load(os.path.join(C.FRAG, "mwd1_dr4_mwb1_gspphot.json"), rmax_data=None)
sens["GSP-Phot distances, R < 13"] = a0_rows(G, "A")
sens["GSP-Phot distances, full range"] = a0_rows(GF, "A")
for k in ("0.98", "1.02"):
    sens[f"distance x{k}, R < 13"] = a0_rows(C.load(os.path.join(C.FRAG, f"mwd1_dr4_mwb1_dist{k}.json")), "A")
sg_wide = np.linspace(0.6, 1.4, 81)
sens["Gaussian s prior N(1, 0.105)"] = a0_rows(H, "A", s_grid=sg_wide, s_w=gauss_w(sg_wide))
sens["s fixed at 1"] = a0_rows(H, "A", s_grid=np.array([1.0]))
for nm, bb in (("B2 (6.0e10)", C.b_b2), ("B2b (7.3e10)", C.b_b2b), ("B3 (short disc)", C.b_b3)):
    sens[nm] = a0_rows(H, "A", s_grid=np.array([1.0]), parts=(bb,))
HR = C.load(C.CURVE_RAND)
sens["random-only errors (norm kept)"] = a0_rows(HR, "A")
sens["MWB1 floor off"] = None
MT = C.model_table(B, "A")
p, c2 = C.post_a0(H["V"], H["st"], H["nf"], MT, floor=0.0); sm = C.summarise(p); sm["chi2_min"] = c2; sm["N"] = len(H["R"])
sens["MWB1 floor off"] = sm
for k, v in sens.items():
    P(f"    {k:<34} {fmt(v)}")
OUT["a0_sensitivity"] = sens

# ---------------------------------------------------------------- kernel band
P("\n=== kernel band d(y) = log10 nu_MW - log10 nu_RAR, a0 fixed at each footing (headline; s marginalised)")
bands = {}
for f in C.FOOTS:
    bands[f] = {}
    for nm, kw in (("marginalised", {}), ("s fixed at 1", dict(s_grid=np.array([1.0])))):
        bd = C.band(H["V"], H["R"], H["st"], H["nf"], B, C.A0_SI[f], **kw)
        bands[f][nm] = bd
        for k, r in bd.items():
            P(f"  [{f}, {nm}] bin {C.YBINS[k][0]}-{C.YBINS[k][1]} (n {r['n']}, y {r['y_lo']:.2f}-{r['y_hi']:.2f}){' SUN' if k == C.SUN_BIN else ''}: "
              f"d {r['med']:+.4f}; 68 % [{r['lo68']:+.4f}, {r['hi68']:+.4f}]; 95 % [{r['lo95']:+.4f}, {r['hi95']:+.4f}]; "
              f"largest allowed {r['maxdep95']:.4f} dex")
    for nm, D in (("full range", HF), ("GSP-Phot full range", GF)):
        bd = C.band(D["V"], D["R"], D["st"], D["nf"], C.Bary(D["R"]), C.A0_SI[f])
        bands[f][nm] = bd
        r = bd.get(C.SUN_BIN)
        P(f"  [{f}, {nm}, information] Sun's bin: d {r['med']:+.4f}; 95 % [{r['lo95']:+.4f}, {r['hi95']:+.4f}]; other bins: "
          + "; ".join(f"{C.YBINS[k][0]}-{C.YBINS[k][1]} {v['med']:+.3f} [{v['lo95']:+.3f}, {v['hi95']:+.3f}]" for k, v in bd.items() if k != C.SUN_BIN))
    gw = C.band(H["V"], H["R"], H["st"], H["nf"], B, C.A0_SI[f], s_grid=sg_wide, s_w=gauss_w(sg_wide))[C.SUN_BIN]
    bands[f]["Gaussian s prior (Sun's bin)"] = gw
    P(f"  [{f}, Gaussian s prior, information] Sun's bin 95 % [{gw['lo95']:+.4f}, {gw['hi95']:+.4f}]")
OUT["band"] = {f: {nm: {str(k): v for k, v in bd.items()} if isinstance(bd, dict) and all(isinstance(k, int) for k in bd) else bd
                   for nm, bd in d.items()} for f, d in bands.items()}

P("\n  geometry line: log10(g_RMv / g_ALG) at the headline points, s = 1 (the record's disc construction vs the pointwise reading, same kernel)")
geo = {}
for f in C.FOOTS:
    a = C.A0_SI[f]
    r = 2 * np.log10(C.model_V(B, "B", 1.0, a) / C.model_V(B, "A", 1.0, a))
    geo[f] = r.tolist()
    P(f"    [{f}] " + " ".join(f"{x:+.3f}" for x in r) + f"  (range {r.min():+.3f} to {r.max():+.3f} dex)")
OUT["geometry"] = geo

# ---------------------------------------------------------------- twins on the data
P("\n=== T1: curve V x 1.05 (reading A)")
VV = dict(H); VV["V"] = H["V"] * 1.05
t1 = a0_rows(VV, "A")
dl = math.log(t1["a0_med"] / a0["A"]["a0_med"])
gbm = B.gbar(1.0) / (a0["A"]["a0_med"] / C.SI)
h = 1e-4
dlnnu = (np.log(C.nu_rar(gbm * (1 + h))) - np.log(C.nu_rar(gbm * (1 - h)))) / (2 * h)
resp = -dlnnu                                                          # d ln g / d ln a0
w = 1 / ((H["st"] / H["V"]) ** 2 + C.FLOOR ** 2)
exp1 = 2 * math.log(1.05) / float(np.sum(w * resp) / np.sum(w))
ok1 = dl > 0 and 0.5 <= dl / exp1 <= 2
P(f"  Delta ln a0 {dl:+.4f}; linear expectation {exp1:+.4f} (mean d ln g / d ln a0 {np.sum(w * resp) / np.sum(w):.3f}); ratio {dl / exp1:.2f} -> {'PASS' if ok1 else 'FAIL'}")
P("=== T2: s fixed at 0.895 and 1.105 (reading A)")
lo = a0_rows(H, "A", s_grid=np.array([C.S_LO])); hi = a0_rows(H, "A", s_grid=np.array([C.S_HI]))
d2 = math.log(hi["a0_med"] / lo["a0_med"])
cb = np.mean([CAL["budget"][f]["baryons (s band)"]["a0"] for f in C.FOOTS])
exp2 = -cb * (C.S_HI - C.S_LO) / ((C.S_HI - C.S_LO) / math.sqrt(12))
ok2 = d2 < 0 and 0.5 <= d2 / exp2 <= 2
P(f"  a0 at s 0.895 {lo['a0_med']:.3e}, at 1.105 {hi['a0_med']:.3e}; Delta ln a0 {d2:+.4f}; budget's linear expectation {exp2:+.4f} "
  f"(baryon term {cb * 100:.1f} % at the uniform band's sd); ratio {d2 / exp2:.2f} -> {'PASS' if ok2 else 'FAIL'}")
OUT["T1"] = dict(dlna=dl, expected=exp1, ok=ok1); OUT["T2"] = dict(dlna=d2, expected=exp2, ok=ok2)

# ---------------------------------------------------------------- second path
P("\n=== second path: reading A by profile likelihood in g-space (continuous s on the band, linearised g covariance)")
g = H["V"] ** 2 / H["R"]
Cv = np.diag(H["st"] ** 2 + (C.FLOOR * H["V"]) ** 2) + np.outer(H["nf"] * H["V"], H["nf"] * H["V"])
J = 2 * g / H["V"]
Wg = np.linalg.inv(Cv * np.outer(J, J))


def c2g(lna, s):
    m = C.nu_rar(B.gbar(s) / (math.exp(lna) / C.SI)) * B.gbar(s)
    r = g - m
    return float(r @ Wg @ r)


def prof(lna):
    return minimize_scalar(lambda s: c2g(lna, s), bounds=(C.S_LO, C.S_HI), method="bounded", options=dict(xatol=1e-7)).fun


rr = minimize_scalar(prof, bounds=(math.log(4e-11), math.log(3e-10)), method="bounded", options=dict(xatol=1e-8))
lb, cmin = rr.x, rr.fun
try:
    l1 = brentq(lambda l: prof(l) - cmin - 1, math.log(4e-11), lb); h1 = brentq(lambda l: prof(l) - cmin - 1, lb, math.log(3e-10))
except ValueError:
    l1, h1 = float("nan"), float("nan")
sig = (h1 - l1) / 2
agree = abs(lb - math.log(a0["A"]["a0_med"])) / (math.log(a0["A"]["hi68"] / a0["A"]["lo68"]) / 2)
P(f"  profile best a0 {math.exp(lb):.3e} (Delta chi2 = 1: {math.exp(l1):.3e}-{math.exp(h1):.3e}, half-width {sig * 100:.1f} %); chi2_min {cmin:.2f}")
P(f"  primary median {a0['A']['a0_med']:.3e}; difference {agree:.2f} sigma (<= 0.3) -> {'PASS' if agree <= 0.3 else 'FAIL'}")
OUT["second_path"] = dict(a0=math.exp(lb), lo=math.exp(l1), hi=math.exp(h1), diff_sigma=agree, ok=agree <= 0.3)

# ---------------------------------------------------------------- glide row
P("\n=== glide row (information): QAC1's g_R = 2.668 +- 0.120e-10 m/s^2 read as g_obs at R0 = 8.122 kpc")
BG = C.Bary(np.array([8.122]))
rng = np.random.default_rng(7)
gl = {}
gs = 2.668e-10 + 0.120e-10 * rng.standard_normal(20000); ss = rng.uniform(C.S_LO, C.S_HI, 20000)
gbs = np.array([BG.gbar(s)[0] for s in ss]) * C.SI
vcr = H["V"][np.argmin(abs(H["R"] - 8.122))]
for f in C.FOOTS:
    y = gbs / C.A0_SI[f]
    d = np.log10(gs / gbs) - np.log10(C.nu_rar(y))
    q = np.percentile(d, [2.5, 16, 50, 84, 97.5])
    gl[f] = dict(y_s1=float(BG.gbar(1.0)[0] * C.SI / C.A0_SI[f]), nu_implied=float(np.median(gs / gbs)), d=q.tolist())
    P(f"  [{f}] g_bar(R0, s = 1) {BG.gbar(1.0)[0] * C.SI:.4e}; y {gl[f]['y_s1']:.3f}; implied nu {gl[f]['nu_implied']:.3f} vs nu_RAR "
      f"{float(C.nu_rar(gl[f]['y_s1'])):.3f}; d {q[2]:+.4f} (68 % [{q[1]:+.4f}, {q[3]:+.4f}], 95 % [{q[0]:+.4f}, {q[4]:+.4f}]) dex; "
      f"curve's Sun's-bin d {bands[f]['marginalised'][C.SUN_BIN]['med']:+.4f}")
P(f"  (the glide sits {2.668e-10 / (vcr ** 2 / 8.122 * C.SI) * 100 - 100:+.0f} % above V_c^2 / R of the nearest headline bin)")
OUT["glide"] = gl

# ---------------------------------------------------------------- words
P("\n=== WORDS (criteria section 7)")
K1ok = all(v["ok"] for v in CAL["K1"].values()); K2ok = all(v["ok"] for v in CAL["K2"].values())
words = {}
for rd in ("A", "B"):
    words[f"a0_{rd}"] = "NO WORD (calibration)" if not (K1ok and K2ok) else C.a0_word(a0[rd])
    P(f"  a0, reading {rd}: {words[f'a0_{rd}']}  [forecast: NOT READABLE; the forecast said the 6.5 % line could not be reached]")
for f in C.FOOTS:
    r = bands[f]["marginalised"][C.SUN_BIN]
    if not CAL["K3"][f]["ok"]:
        wd = "NO WORD (calibration)"
    elif -C.TSTAR[f] < r["lo95"] and r["hi95"] < C.TSTAR[f]:
        wd = "THE MILKY WAY EXCLUDES A t* DEPARTURE AT THE SUN'S y"
    else:
        wd = "ALLOWS A t* DEPARTURE"
    words[f"kernel_{f}"] = wd
    P(f"  kernel [{f}]: {wd}  (Sun's bin 95 % [{r['lo95']:+.4f}, {r['hi95']:+.4f}] against t* {C.TSTAR[f]})")
P("  error budget beside every word (forecast Asimov, mwr1_calib.out; a0 68 % / d sd in the Sun's bin):")
for f in C.FOOTS:
    b = CAL["budget"][f]
    P(f"    [{f}] curve statistics {b['curve statistics']['a0'] * 100:.1f} % / {b['curve statistics']['d']:.4f}; "
      f"curve systematics {b['curve systematics (brackets + normalisation)']['a0'] * 100:.1f} % / {b['curve systematics (brackets + normalisation)']['d']:.4f}; "
      f"model floor {b['model floor (2 %)']['a0'] * 100:.1f} % / {b['model floor (2 %)']['d']:.4f}; "
      f"distance scale {b['distance scale (x0.98 / x1.02 coherent)']['a0'] * 100:.1f} % / {b['distance scale (x0.98 / x1.02 coherent)']['d']:.4f}; "
      f"baryons {b['baryons (s band)']['a0'] * 100:.1f} % / {b['baryons (s band)']['d']:.4f}")
OUT["words"] = words
json.dump(OUT, open(os.path.join(C.HERE, "mwr1_run.json"), "w"), indent=1, default=float)
P("\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
