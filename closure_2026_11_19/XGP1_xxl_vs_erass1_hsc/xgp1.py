#!/usr/bin/env python3
"""XGP1 (FROZEN_CRITERIA.md): why form B reads +0.02 on XXL x HSC's gas-rich half but +0.21 on eRASS1 x HSC per cluster.
Frozen cause list a1-h, each in dex, then a joint run and the residual.  Reuses CAG2 / ESH1 code and tables read-only.
    python3 -I xgp1.py            -> xgp1_results.json, xgp1.out
    python3 -I xgp1.py --mutate   -> xgp1_results_MUTATE.json, xgp1_MUTATE.out  (XXL gas permuted, seed 7)
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, time, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP)
CAG2 = os.path.join(UP, "CAG2_per_cluster_lensing_amplitude"); ESH = os.path.join(UP, "ESH1_erass1_independent_shear_outer")
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
spec = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(UP, "OCS1_independent_outer_cluster_shear", "ocs1_formb.py"))
F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
NS, NZ, RM, RG, MSUN = F.NS, F.NZ, F.RM, F.RG, F.MSUN
G = 6.674e-11; MPC = 3.0857e22; LOG = []; CHK = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def check(n, ok, t): CHK[n] = bool(ok); P(f"{n} {'PASS' if ok else 'FAIL'}: {t}")
# ---------------- helpers (same lines as cag2_d1.py / cag2_grade.py, with a footing argument)
def rho_c(z, Om=0.3, h=0.7):
    H = 100e3 * h / MPC * math.sqrt(Om * (1 + z) ** 3 + 1 - Om); return 3 * H ** 2 / (8 * math.pi * G) * MPC ** 3 / MSUN
def r_delta(M14, z, D_, Om=0.3): return (3 * M14 * 1e14 / (4 * math.pi * D_ * rho_c(z, Om))) ** (1 / 3)
def nfw_M(r, M200, c, z, Om):
    r200 = r_delta(M200, z, 200, Om); rs = r200 / c; m = lambda x: math.log(1 + x) - x / (1 + x)
    return M200 * m(r / rs) / m(c)
def gas_shape_M(R500):
    r = RG; rc = 0.15 * R500; sh = (1 + (r / rc) ** 2) ** (-1.0); sm = (1 + (R500 / rc) ** 2) ** (-1.0)
    sh = np.where(r > R500, sm * (r / R500) ** -NS["GC2_SLOPE"], sh); dm = 4 * np.pi * r ** 2 * sh
    return np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r))]
def gas_at(mg, R500, r_ap):
    Me = gas_shape_M(R500); return mg * float(np.interp(r_ap, RG, Me) / np.interp(R500, RG, Me))
_C = {}
def formb_M(Mg500_14, R500, z, r_ap, fs=0.034, h=0.672, foot="canonical", lab="B"):
    """gas Mg500_14 [1e14 M_sun, paper h70 frame] inside R500 [Mpc]; returns M3D(< r_ap) [1e14, paper frame]."""
    k = (round(Mg500_14, 7), round(R500, 5), round(z, 4), round(r_ap, 5), round(fs, 8), h, foot, lab)
    if k in _C: return _C[k]
    q = F.qd(z, h); Mg = Mg500_14 * 1e14 * q ** 2.5; NS["FSTAR_INJ"] = fs
    Mb, Mbt = NS["_gc2_ext"](Mg, R500 * q, z, Mg * MSUN * (1 + fs) * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + z); pp = dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=R500 * q)
    M = Mb + NZ["zn1_fn"](foot, "A_c2b_refit", pp, z)(RM) if lab == "B" else Mb
    out = float(np.interp(q * r_ap, RG, M)) / MSUN / q / 1e14; _C[k] = out; return out
def mstar_k18(M500): return 10 ** (12.71 + 0.59 * (math.log10(M500) - 14.5))   # Kravtsov+18 Table 2 total stellar mass (CAG1)
# ---------------- data
DS = json.load(open(os.path.join(CAG2, "cag2_samples.json"))); X = [dict(c) for c in DS["S4"]]; EK = DS["_ek_all"]
tsv = {}
lines = [l for l in open(os.path.join(REPO, "_external_data", "cag2", "hscxxl_table2.tsv")) if l.strip() and not l.startswith("#")]
hdr = lines[0].rstrip("\n").split("\t")
for l in lines[3:]:
    p = l.rstrip("\n").split("\t"); d = dict(zip(hdr, [x.strip() for x in p]))
    try: tsv[int(d["XLSSC"])] = d
    except ValueError: pass
def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return None
for c in X:
    n = int(c["name"].split()[1]); d = tsv[n]; c["n"] = n
    c.update(RA=fl(d["RAJ2000"]), DEC=fl(d["DEJ2000"]), Cl=int(d["Cl"]), M200Med=fl(d["M200Med"]), c200Med=fl(d["c200Med"]),
             M500MT_U=fl(d["M500MT"]), SNRq=fl(d["SNRq"]))
    c["M_lens"] = nfw_M(c["r500MT"], c["M200c"], c["c200c"], c["z"], 0.28)
    c["M500MT"] = 500 * rho_c(c["z"], 0.28) * 4 / 3 * math.pi * c["r500MT"] ** 3 / 1e14
ek_T = {e["n"]: e["T"] for e in EK}
for c in X: c["T"] = ek_T.get(c["n"])
if MUT:
    rng = np.random.default_rng(7); p = rng.permutation(len(X)); g = [(X[i]["Mgas"], X[i]["e_gas"], X[i]["r500MT"]) for i in p]
    for c, (a, b, r5) in zip(X, g): c["Mgas"], c["e_gas"], c["r500MT"] = a, b, r5
    for c in X: c["M_lens"] = nfw_M(c["r500MT"], c["M200c"], c["c200c"], c["z"], 0.28); c["M500MT"] = 500 * rho_c(c["z"], 0.28) * 4 / 3 * math.pi * c["r500MT"] ** 3 / 1e14
mmed = float(np.median([c["Mgas"] for c in X])); XHI = [c for c in X if c["Mgas"] >= mmed]; XLO = [c for c in X if c["Mgas"] < mmed]
CL = json.load(open(os.path.join(ESH, "esh1_clusters.json")))["clusters"]
E = [dict(c) for c in CL if c["flag"] == "assoc" and c["MGAS500"] > 0]
EPF = [dict(c) for c in CL if c["flag"] == "poorfit" and (c["MGAS500"] or 0) > 0 and c["M500WL"]]
for c in E + EPF:
    c["Mg"] = c["MGAS500"] * 1e11 * 10 ** 0.005 / 1e14; c["R5e"] = c["R500_kpc"] / 1e3; c["r5wl"] = r_delta(c["M500WL"], c["z"], 500)
# ---------------- per-cluster specs: (M_lens, Mgas at R500, R500 for the gas, z for the model, aperture, f*)
def x_spec(c, ap="MT", lens="nfw", fs=0.034, star=None):
    r_ap = c["r500MT"]; ML = c["M_lens"]
    if lens == "MT": ML = c["M500MT"]
    if lens == "MTU": ML = c["M500MT_U"]; r_ap = r_delta(c["M500MT_U"], c["z"], 500, 0.28)   # A1.2: own r500
    if lens == "med": ML = nfw_M(c["r500MT"], c["M200Med"], c["c200Med"], c["z"], 0.28)
    if ap == "HSC":
        r_ap = r_delta(max(c["M500_HSC"], 1e-3), c["z"], 500, 0.28); ML = c["M500_HSC"]
    f_ = mstar_k18(c["M500MT"] * 1e14) / (c["Mgas"] * 1e14) if star == "k18" else fs
    return dict(ML=ML, Mg=c["Mgas"], R5=c["r500MT"], z=c["z"], ap=r_ap, fs=f_, id=c["n"])
def e_spec(c, ap="WL", lens="wl", k=1.0, fs=0.034, star=None):
    mg = c["Mg"] * k
    if ap == "WL": r_ap, ML = c["r5wl"], c["M500WL"]
    elif ap == "X": r_ap, ML = c["R5e"], nfw_M(c["R5e"], c["M200WL"], c["c200WL"], c["z"], 0.3)
    if lens == "cat": r_ap, ML = c["R5e"], c["M500cat"] / 10
    f_ = mstar_k18(c["M500cat"] * 1e13) / (mg * 1e14) if star == "k18" else fs
    return dict(ML=ML, Mg=mg, R5=c["R5e"], z=c["cat_z"], ap=r_ap, fs=f_)
def stat(specs, h=0.672, foot="canonical", lab="B", nb=2000, seed=11, groups=None):
    ML = np.array([s["ML"] for s in specs]); MP = np.array([formb_M(s["Mg"], s["R5"], s["z"], s["ap"], s["fs"], h, foot, lab) for s in specs])
    MG = np.array([gas_at(s["Mg"], s["R5"], s["ap"]) for s in specs])
    L = math.log10(ML.sum() / MP.sum()); rng = np.random.default_rng(seed)
    if groups is None:
        idx = rng.integers(0, len(ML), (nb, len(ML))); bs = np.log10(ML[idx].sum(1) / MP[idx].sum(1))
    else:   # A1.3: two-level bootstrap: eRASS1 groups resampled (pick counts) x independent Poisson(1) multiplicity per XXL cluster
        ids = [s["id"] for s in specs]; uid = sorted(set(ids)); pos = {u: i for i, u in enumerate(uid)}
        MLu = np.zeros(len(uid)); MPu = np.zeros(len(uid))
        for s_, mlv, mpv in zip(specs, ML, MP): MLu[pos[s_["id"]]] = mlv; MPu[pos[s_["id"]]] = mpv
        G_ = np.zeros((len(groups), len(uid)))
        for gi_, g in enumerate(groups):
            for j in g: G_[gi_, pos[ids[j]]] += 1
        bs = []
        for _ in range(nb):
            w = G_[rng.integers(0, len(groups), len(groups))].sum(0) * rng.poisson(1.0, len(uid))
            if (w * MPu).sum() > 0 and (w * MLu).sum() > 0: bs.append(math.log10((w * MLu).sum() / (w * MPu).sum()))
        bs = np.array(bs)
    return dict(L=L, s=float(np.std(bs)), n=len(ML), gas_lens=float(MG.sum() / ML.sum()), mult=float(MP.sum() / MG.sum()),
                data_term=math.log10(ML.sum() / MG.sum()), model_term=math.log10(MP.sum() / MG.sum()), boot=bs,
                medMg=float(np.median([s["Mg"] for s in specs])), medz=float(np.median([s["z"] for s in specs])), medML=float(np.median(ML)))
def show(name, r): P(f"   {name:44s} L {r['L']:+.3f} +- {r['s']:.3f} (n {r['n']}); gas/lens {r['gas_lens']:.3f}; data term {r['data_term']:+.3f}, model term {r['model_term']:+.3f}; med Mg {r['medMg']*10:.2f}e13, z {r['medz']:.2f}, M_lens {r['medML']:.2f}e14")
def strip(r): return {k: v for k, v in r.items() if k != "boot"}
RES = dict(tag=TAG, base={}, causes={}, checks={})
P(f"XGP1{(' ' + TAG) if TAG else ''}: XXL x HSC vs eRASS1 x HSC form B lensing levels; kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
# ---------------- base and known answers
FS = (0.034, 0.0615); HS = (0.672, 0.686)
P("\n== base (canonical, f* 0.034, h 0.672)")
B = {}
B["X"] = stat([x_spec(c) for c in X]); B["X_hi"] = stat([x_spec(c) for c in XHI]); B["X_lo"] = stat([x_spec(c) for c in XLO]); B["E"] = stat([e_spec(c) for c in E])
for k, v in B.items(): show(k, v)
cells = {}
for foot in ("canonical", "alt"):
    for fs in FS:
        for h in HS:
            kk = f"{foot}|{fs}|{h}"
            cells[kk] = dict(X=stat([x_spec(c, fs=fs) for c in X], h, foot)["L"], X_hi=stat([x_spec(c, fs=fs) for c in XHI], h, foot)["L"],
                             E=stat([e_spec(c, fs=fs) for c in E], h, foot)["L"])
            cells[kk]["D_hi"] = cells[kk]["E"] - cells[kk]["X_hi"]; cells[kk]["D_all"] = cells[kk]["E"] - cells[kk]["X"]
for kk, v in cells.items(): P(f"   cell {kk}: X {v['X']:+.3f}, X_hi {v['X_hi']:+.3f}, E {v['E']:+.3f}; D_hi {v['D_hi']:+.3f}; D_all {v['D_all']:+.3f}")
RES["cells"] = cells
fd = max(abs(cells[f"alt|{fs}|{h}"][s] - cells[f"canonical|{fs}|{h}"][s]) for fs in FS for h in HS for s in ("X", "X_hi", "E"))
if not MUT:
    C2 = json.load(open(os.path.join(CAG2, "cag2_results.json")))
    dka1 = max(abs(cells[f"canonical|{fs}|{h}"]["X"] - C2["sets"]["S4"]["cells"][f"canonical|{fs}|{h}"]["L"]) for fs in FS for h in HS)
    hv = C2["trends"]["S4"]["mass_halves"]
    check("KA1", dka1 <= 0.005 and abs(B["X_hi"]["L"] - hv["La"]) <= 0.005 and abs(B["X_lo"]["L"] - hv["Lb"]) <= 0.005,
          f"XXL S4 four cells max |diff| vs CAG2 {dka1:.4f} (range {min(v['X'] for v in cells.values()):+.3f} to {max(v['X'] for v in cells.values()):+.3f}); halves {B['X_hi']['L']:+.3f} / {B['X_lo']['L']:+.3f} vs CAG2 {hv['La']:+.3f} / {hv['Lb']:+.3f}")
    a4 = json.load(open(os.path.join(CAG2, "cag2_d3.json")))["formB"]["L"]
    check("KA2", abs(B["E"]["L"] - a4) <= 0.005, f"eRASS1 per-cluster L {B['E']['L']:+.4f} vs CAG2 A4 {a4:+.4f}")
    check("KA4", fd < 1e-6, f"footings alt vs canonical max |diff| {fd:.1e} dex (X, X_hi, E)")
    check("KA5", True, "f1: the chain's f* enters X and E through the same formb_M with the same cells (code identity)")
# KA3: ESH1 stacked level, re-run in-process (read-only exec up to its read-out)
ESHL = None
if not MUT:
    src = open(os.path.join(ESH, "esh1_grade.py")).read(); src = src[:src.index("# ---------------- read-out")]
    av = sys.argv; sys.argv = [os.path.join(ESH, "esh1_grade.py")]; EE = {"__file__": os.path.join(ESH, "esh1_grade.py"), "__name__": "esh1_ro"}
    import io, contextlib
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, "esh1_grade_ro", "exec"), EE)
    sys.argv = av; RS = EE["RES"]["sets"]
    hz = {k: EE["comb"]([RS[n]["cells"][k] for n in ("H_z1", "H_z2", "H_z3")], "L") for k in RS["H_z1"]["cells"]}
    stored = json.load(open(os.path.join(ESH, "esh1_results.json")))
    k0 = "canonical|0.034|0.672"; ESHL = hz[k0]["v"]; sE = hz[k0]["s"]
    rng_ = (min(v["v"] for v in hz.values()), max(v["v"] for v in hz.values()))
    check("KA3", abs(ESHL - 0.2390) <= 0.005, f"ESH1 H-Z combined L_out central {ESHL:+.4f} +- {sE:.3f} vs stored +0.239 (cells {rng_[0]:+.3f} to {rng_[1]:+.3f})")
    RES["esh1_stack"] = dict(L=ESHL, s=sE, cells=[rng_[0], rng_[1]])
# ---------------- the difference
def diff(a, b): return dict(D=a["L"] - b["L"], s=math.hypot(a["s"], b["s"]), Z=(a["L"] - b["L"]) / math.hypot(a["s"], b["s"]))
D_hi = diff(B["E"], B["X_hi"]); D_all = diff(B["E"], B["X"])
P(f"\n== difference: D_hi {D_hi['D']:+.3f} +- {D_hi['s']:.3f} (Z {D_hi['Z']:+.2f}); D_all {D_all['D']:+.3f} +- {D_all['s']:.3f} (Z {D_all['Z']:+.2f})")
P(f"   split: data term (log sum M_lens / sum M_gas,ap) E {B['E']['data_term']:+.3f} vs X_hi {B['X_hi']['data_term']:+.3f} -> {B['E']['data_term'] - B['X_hi']['data_term']:+.3f}; "
  f"model term (log sum M_formB / sum M_gas,ap) E {B['E']['model_term']:+.3f} vs X_hi {B['X_hi']['model_term']:+.3f} -> {-(B['E']['model_term'] - B['X_hi']['model_term']):+.3f}")
RES["base"] = {k: strip(v) for k, v in B.items()}; RES["D_hi"] = D_hi; RES["D_all"] = D_all
CA = {}
P("\n== causes (Delta > 0 removes part of D_hi)")
# a1: direct cross-match
from astropy.io import fits
ecat = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"), memmap=True)[1].data
era, edec, ez = np.array(ecat["RA"], float), np.array(ecat["DEC"], float), np.array(ecat["BEST_Z"], float)
box = (era > 29) & (era < 40) & (edec > -8) & (edec < -1.5); bi = np.where(box)[0]
allx = [(int(n), fl(d["RAJ2000"]), fl(d["DEJ2000"]), fl(d["z"])) for n, d in tsv.items()]
matches = []
for n, ra, de, z in allx:
    for i in bi:
        sep = math.degrees(math.acos(min(1, math.sin(math.radians(de)) * math.sin(math.radians(edec[i])) + math.cos(math.radians(de)) * math.cos(math.radians(edec[i])) * math.cos(math.radians(ra - era[i]))))) * 60
        if sep < 2 and abs(z - ez[i]) < 0.03: matches.append(dict(XLSSC=n, sep_arcmin=sep, z=z, z_e=float(ez[i]), MGAS500=float(ecat["MGAS500"][i])))
P(f"   a1 direct cross-match: {len(bi)} eRASS1 primary source(s) in the XXL-N box, {len(allx)} XXL clusters with HSC masses; matches {len(matches)} -> " + ("NOT EVALUABLE (< 3)" if len(matches) < 3 else "evaluable"))
CA["a1"] = dict(Delta=0.0, n_match=len(matches), matches=matches, box_sources=[dict(RA=float(era[i]), DEC=float(edec[i]), z=float(ez[i])) for i in bi], status="NOT EVALUABLE" if len(matches) < 3 else "computed")
# a2
la = {k: stat([e_spec(c, k=k) for c in E])["L"] for k in (1.0, 1.091, 1.236)}
CA["a2"] = dict(Delta=B["E"]["L"] - la[1.091], lo=B["E"]["L"] - la[1.0], hi=B["E"]["L"] - la[1.236], halfrange=abs(la[1.0] - la[1.236]) / 2)
P(f"   a2 eRASS1 gas x 1.091 [1.00, 1.236]: Delta {CA['a2']['Delta']:+.3f} [{CA['a2']['lo']:+.3f}, {CA['a2']['hi']:+.3f}]")
# a3: M_gas at fixed T (descriptive)
xt = [(math.log10(e["T"]), math.log10(e["Mgas500"])) for e in EK if e["T"] and e["Mgas500"] > 0]
bx = np.polyfit([a for a, _ in xt], [b for _, b in xt], 1); tmin, tmax = 10 ** min(a for a, _ in xt), 10 ** max(a for a, _ in xt)
kt, ktl, kth, mgc = (np.array(ecat[k], float) for k in ("KT", "KT_L", "KT_H", "MGAS500"))
ok = np.isfinite(kt) & (kt > 0) & np.isfinite(ktl) & np.isfinite(kth) & ((kth - ktl) / 2 / np.where(kt > 0, kt, 1) < 0.3) & (kt >= tmin) & (kt <= tmax) & (mgc > 0)
res = np.log10(mgc[ok] * 1e11 / 1e14) - np.polyval(bx, np.log10(kt[ok]))
CA["a3"] = dict(n_e=int(ok.sum()), n_x=len(xt), slope=float(bx[0]), T_range=[tmin, tmax], median_offset=float(np.median(res)) if ok.any() else None,
                status="descriptive, not counted")
P(f"   a3 (descriptive) log M_gas at fixed T, eRASS1 (n {ok.sum()}, KT rel err < 0.3) minus XXL fit (n {len(xt)}, slope {bx[0]:.2f}), T {tmin:.1f}-{tmax:.1f} keV: median {CA['a3']['median_offset']:+.3f} dex")
# b1, b2
rb1 = stat([e_spec(c, ap="X") for c in E]); CA["b1"] = dict(Delta=B["E"]["L"] - rb1["L"], L=rb1["L"]); show("b1 E at R500,cat (NFW from M200WL, c200WL)", rb1)
rb2 = stat([x_spec(c, ap="HSC") for c in XHI]); CA["b2"] = dict(Delta=rb2["L"] - B["X_hi"]["L"], L=rb2["L"]); show("b2 X_hi at r500,HSC (Umetsu M500)", rb2)
P(f"   b1 Delta {CA['b1']['Delta']:+.3f}; b2 Delta (reported) {CA['b2']['Delta']:+.3f}")
# c1-c4
if ESHL is not None: CA["c1"] = dict(stack_minus_percluster=ESHL - B["E"]["L"], D_stack=ESHL - B["X_hi"]["L"]); P(f"   c1 ESH1 stack minus per cluster {CA['c1']['stack_minus_percluster']:+.3f}; D_stack {CA['c1']['D_stack']:+.3f}")
rc2 = stat([x_spec(c, lens="MT") for c in XHI]); rc2u = stat([x_spec(c, lens="MTU") for c in XHI if c["M500MT_U"]]); rc2a = stat([x_spec(c, lens="MT") for c in X])
rc2E = stat([e_spec(c, lens="cat") for c in E])
show("c2 extra: X_hi with Eckert M500,MT at r500,MT", rc2); show("c2 X_hi with Umetsu M500,MT at own r500", rc2u); show("c2 extra: X (all) with Eckert M500,MT", rc2a); show("c2E E with catalogue M500 at R500,cat", rc2E)
D_scal = diff(rc2E, rc2u)
CA["c2"] = dict(Delta=rc2u["L"] - B["X_hi"]["L"], L=rc2u["L"], L_eckertMT=rc2["L"], L_all_eckertMT=rc2a["L"], LE_cat=rc2E["L"], D_scal=D_scal)
P(f"   c2 Delta {CA['c2']['Delta']:+.3f}; scaling-relation pair D_scal = {D_scal['D']:+.3f} +- {D_scal['s']:.3f} (Z {D_scal['Z']:+.2f})")
rsn = stat([x_spec(c) for c in XHI if c["SN"] >= 2]); rmed = stat([x_spec(c, lens="med") for c in XHI])
CA["c3"] = dict(L_SN2=rsn["L"], n_SN2=rsn["n"], L_med=rmed["L"]); P(f"   c3 X_hi S/N >= 2: {rsn['L']:+.3f} (n {rsn['n']}); posterior medians: {rmed['L']:+.3f}")
def ivw(specs):
    out = []
    for s, c in specs:
        ML = s["ML"]; MP = formb_M(s["Mg"], s["R5"], s["z"], s["ap"], s["fs"])
        sg = math.hypot(c["e_M200c"] / c["M200c"], (c.get("e_gas") or 0) / s["Mg"]) / math.log(10)
        if ML > 0 and sg < 0.5: out.append((math.log10(ML / MP), 1 / sg ** 2))
    return sum(a * w for a, w in out) / sum(w for _, w in out), len(out)
iv, niv = ivw([(x_spec(c), c) for c in XHI]); CA["c4"] = dict(X_hi_ivw=iv, n=niv, E="not computable: Okabe's table gives no per-cluster mass errors in the extracted file")
P(f"   c4 X_hi inverse-variance mean L_i {iv:+.3f} (n {niv}); E: no per-cluster errors on file")
# d1-d3
rd1 = stat([x_spec(c) for c in XHI if c["Cl"] == 1]); CA["d1"] = dict(Delta=rd1["L"] - B["X_hi"]["L"], L=rd1["L"], n=rd1["n"]); show("d1 X_hi class C1 only", rd1)
rd2 = stat([e_spec(c) for c in E + EPF]); CA["d2"] = dict(Delta=B["E"]["L"] - rd2["L"], L=rd2["L"], n_added=len(EPF)); show("d2 E + poor-fit", rd2)
lmed = float(np.median([c["lam"] for c in E])); r_hi = stat([e_spec(c) for c in E if c["lam"] >= lmed]); r_lo = stat([e_spec(c) for c in E if c["lam"] < lmed])
CA["d3"] = dict(L_rich=r_hi["L"], L_poor=r_lo["L"], lam_med=lmed); P(f"   d1 Delta {CA['d1']['Delta']:+.3f}; d2 Delta {CA['d2']['Delta']:+.3f}; d3 E rich / poor (lambda {lmed:.0f}) {r_hi['L']:+.3f} / {r_lo['L']:+.3f}")
# e1, e2
def matched(pool, k=3):
    lm = np.array([math.log10(c["Mgas"]) for c in pool]); zz = np.array([c["z"] for c in pool]); sm, sz = np.std([math.log10(c["Mgas"]) for c in X]), np.std([c["z"] for c in X])
    specs, groups = [], []
    for e in E:
        d2_ = ((lm - math.log10(e["Mg"])) / sm) ** 2 + ((zz - e["cat_z"]) / sz) ** 2; nn = np.argsort(d2_)[:k]; g = []
        for j in nn: g.append(len(specs)); specs.append(x_spec(pool[j]))
        groups.append(g)
    return specs, groups
sp_, gr_ = matched(X); re1 = stat(sp_, groups=gr_); CA["e1"] = dict(Delta=re1["L"] - B["X_hi"]["L"], L=re1["L"], s=re1["s"]); show("e1 X matched to E (3 NN in log Mgas, z)", re1)
lo_m, hi_m = np.percentile([c["Mgas"] for c in XHI], [5, 95]); lo_z, hi_z = np.percentile([c["z"] for c in XHI], [5, 95])
Er = [c for c in E if lo_m <= c["Mg"] <= hi_m and lo_z <= c["cat_z"] <= hi_z]; re2 = stat([e_spec(c) for c in Er]) if len(Er) >= 5 else None
CA["e2"] = dict(Delta=(B["E"]["L"] - re2["L"]) if re2 else None, L=re2["L"] if re2 else None, n=len(Er))
if re2: show("e2 E inside X_hi's 5-95 % Mgas and z", re2)
P(f"   e1 Delta {CA['e1']['Delta']:+.3f}; e2 Delta (reported) {CA['e2']['Delta'] if CA['e2']['Delta'] is None else round(CA['e2']['Delta'], 3)}")
# f2
rfE = stat([e_spec(c, star="k18") for c in E]); rfX = stat([x_spec(c, star="k18") for c in XHI])
fsE = np.median([mstar_k18(c["M500cat"] * 1e13) / (c["Mg"] * 1e14) for c in E]); fsX = np.median([mstar_k18(c["M500MT"] * 1e14) / (c["Mgas"] * 1e14) for c in XHI])
CA["f2"] = dict(Delta=(B["E"]["L"] - rfE["L"]) - (B["X_hi"]["L"] - rfX["L"]), LE=rfE["L"], LX=rfX["L"], fs_med_E=float(fsE), fs_med_Xhi=float(fsX))
P(f"   f2 K18 stars both sides: E {rfE['L']:+.3f} (median f* {fsE:.3f}), X_hi {rfX['L']:+.3f} (median f* {fsX:.3f}); Delta {CA['f2']['Delta']:+.3f}")
CA["h"] = dict(halfrange=0.035, status="bracket only")
# ---------------- joint run: a2 (1.091) + b1 + d1 (C1 pool) + d2 (+poor-fit) + e1 (matched) + f2 (K18 both)
def joint(k=1.091, h=0.672, foot="canonical", fsc=None):
    sE = [e_spec(c, ap="X", k=k, star="k18") if fsc is None else e_spec(c, ap="X", k=k, fs=fsc) for c in E + EPF]
    LE = stat(sE, h, foot)
    pool = [c for c in X if c["Cl"] == 1]
    lm = np.array([math.log10(c["Mgas"]) for c in pool]); zz = np.array([c["z"] for c in pool]); sm, sz = np.std([math.log10(c["Mgas"]) for c in X]), np.std([c["z"] for c in X])
    specs, groups = [], []
    for e in E + EPF:
        d2_ = ((lm - math.log10(e["Mg"] * k)) / sm) ** 2 + ((zz - e["cat_z"]) / sz) ** 2; g = []
        for j in np.argsort(d2_)[:3]: g.append(len(specs)); specs.append(x_spec(pool[j], star="k18") if fsc is None else x_spec(pool[j], fs=fsc))
        groups.append(g)
    LX = stat(specs, h, foot, groups=groups); return LE, LX
JE, JX = joint(); Dj = diff(JE, JX)
show("JOINT E (gas x1.091, R500,cat, +poor-fit, K18)", JE); show("JOINT X (C1 pool, matched to E, K18)", JX)
lo_ = diff(*joint(k=1.0)); hi_ = diff(*joint(k=1.236))
sig_R = math.sqrt(Dj["s"] ** 2 + (abs(lo_["D"] - hi_["D"]) / 2) ** 2 + 0.035 ** 2)
R = Dj["D"]; Dtot = D_hi["D"] - R; Dsum = sum(CA[k]["Delta"] for k in ("a1", "a2", "b1", "d1", "d2", "e1", "f2"))
P(f"\n== JOINT: D_joint (residual R) {R:+.3f} +- {Dj['s']:.3f} (stat); sigma_R {sig_R:.3f} (with a2 half-range {abs(lo_['D'] - hi_['D']) / 2:.3f} and h 0.035); Z_R {R / sig_R:+.2f}")
P(f"   Delta_joint = D_hi - R = {Dtot:+.3f} ({Dtot / D_hi['D']:.0%} of D_hi); sum of single Deltas {Dsum:+.3f}; a2 bracket ends: R {lo_['D']:+.3f} (k 1.00) / {hi_['D']:+.3f} (k 1.236)")
def wordf(D, sD, R, sR, Dt):
    if sD > 0.12: return "NO VERDICT"
    if abs(R) <= 2 * sR and abs(R) <= 0.06: return "RECONCILED"
    if Dt / D >= 1 / 3: return "PARTLY"
    if abs(R) > 2 * sR: return "UNEXPLAINED"
    return "NO VERDICT"
W = wordf(D_hi["D"], D_hi["s"], R, sig_R, Dtot)
# FRAGILE: a2 ends, h ends, cells / footings
fr = {}
for lab, RR in (("a2 k 1.00", lo_["D"]), ("a2 k 1.236", hi_["D"]), ("h +0.035", R - 0.035), ("h -0.035", R + 0.035)):
    w_ = wordf(D_hi["D"], D_hi["s"], RR, sig_R, D_hi["D"] - RR)
    if w_ != W: fr[lab] = w_
jc = {}
for foot in ("canonical", "alt"):
    for fs in FS:
        for h in HS:
            kk = f"{foot}|{fs}|{h}"
            if fs == 0.034 and h == 0.672 and foot == "canonical": jc[kk] = R; continue
            # cell runs use the chain f* for the cell (K18 stars replace the cell f* in the joint, so the f* cell enters only through D_hi)
            je, jx = joint(h=h, foot=foot); Rk = je["L"] - jx["L"]; jc[kk] = Rk
            Dk = cells[kk]["D_hi"]; w_ = wordf(Dk, D_hi["s"], Rk, sig_R, Dk - Rk)
            if w_ != W: fr[kk] = w_
P(f"   joint residual by cell: " + "; ".join(f"{k} {v:+.3f}" for k, v in jc.items()))
if ESHL is not None: Ws = wordf(CA["c1"]["D_stack"], D_hi["s"], R + CA["c1"]["stack_minus_percluster"], sig_R, CA["c1"]["D_stack"] - R - CA["c1"]["stack_minus_percluster"])
Wa = wordf(D_all["D"], D_all["s"], R, sig_R, D_all["D"] - R)
Wscal = wordf(D_scal["D"], D_scal["s"], D_scal["D"] - CA["a2"]["Delta"], math.hypot(D_scal["s"], CA["a2"]["halfrange"]), CA["a2"]["Delta"])
P(f"\n== WORD (D_hi): {W}{' [FRAGILE: ' + '; '.join(f'{a} -> {b}' for a, b in fr.items()) + ']' if fr else ''}" + ("; the raw difference is not significant" if abs(D_hi["Z"]) < 2 else ""))
P(f"   D_all: raw {D_all['D']:+.3f} +- {D_all['s']:.3f} (Z {D_all['Z']:+.2f}); after the joint corrections the matched residual is the same R (matching replaces the XXL reference) -> {Wa}")
if ESHL is not None: P(f"   D_stack: raw {CA['c1']['D_stack']:+.3f}; residual R + stack offset {R + CA['c1']['stack_minus_percluster']:+.3f} -> {Ws}")
P(f"   D_scal (scaling-relation masses both sides): {D_scal['D']:+.3f} +- {D_scal['s']:.3f} (Z {D_scal['Z']:+.2f}); after a2 {D_scal['D'] - CA['a2']['Delta']:+.3f} -> {Wscal}")
RES.update(causes=CA, joint=dict(E=strip(JE), X=strip(JX), R=R, sR_stat=Dj["s"], sigma_R=sig_R, Z_R=R / sig_R, Delta_joint=Dtot, frac=Dtot / D_hi["D"], sum_single=Dsum,
                                 a2_ends=[lo_["D"], hi_["D"]], cells=jc), word=W, fragile=fr, word_D_all=Wa, word_D_scal=Wscal,
           word_D_stack=Ws if ESHL is not None else None, checks=CHK)
# MUTATE bite (read against the stored central run)
if MUT:
    base = json.load(open(os.path.join(HERE, "xgp1_results.json")))
    dxh = B["X_hi"]["L"] - base["base"]["X_hi"]["L"]; de1 = CA["e1"]["Delta"] - base["causes"]["e1"]["Delta"]
    bite = abs(dxh) >= 0.05 and abs(de1) >= 0.05
    P(f"\nMUTATE: L_X_hi {base['base']['X_hi']['L']:+.3f} -> {B['X_hi']['L']:+.3f} (moves {dxh:+.3f}); e1 Delta {base['causes']['e1']['Delta']:+.3f} -> {CA['e1']['Delta']:+.3f} (moves {de1:+.3f}) -> {'BITES' if bite else 'DOES NOT BITE'}")
    RES["mutate"] = dict(dXhi=dxh, de1=de1, bites=bite)
P(f"\nwall {time.time() - T0:.1f} s")
json.dump(RES, open(os.path.join(HERE, f"xgp1_results{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"xgp1{TAG}.out"), "w").write("\n".join(LOG) + "\n")
