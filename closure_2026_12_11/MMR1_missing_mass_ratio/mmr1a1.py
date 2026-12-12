#!/usr/bin/env python3
"""MMR1 A1 (A1_FROZEN_CRITERIA.md, committed alone first): three KiDS isolated-lens rows of the law alone, by per-bin shape.
H1 Brouwer Fig 9 RAR (CCC1/DCS1 construct), H2 B21 stack through G11R1 (MMR1's hook), H3 Brouwer Fig 3 ESD through F2
(V3W W3 D1, the card's G11c), H4 beside (KGD1 L1 Nobins). Zone and bin chi2, per-cell amplitudes, Q-card, Q-abs,
nuisance reads, conclusion check, MUTATE.
    nice -n 15 python3 -I -B mmr1a1.py   -> mmr1a1.json / mmr1a1.out / mmr1a1_shapes_{canonical,alt}.png
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import io, json, math, os, sys, time, resource, contextlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings("ignore", message=".*encountered in matmul")   # Accelerate's spurious matmul flags (MMR1 D2)

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
T0 = time.time(); LOG = []
RES = dict(lane="MMR1 A1", criteria="5f14cbff66", checks={}, H={}, mutate={}, words={},
           note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1); RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30
    json.dump(RES, open(os.path.join(HERE, "mmr1a1.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, "mmr1a1.out"), "w").write("\n".join(LOG) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")

G = 6.6743e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt")
def f_law(g, a0): g = np.maximum(np.asarray(g, float), 0.0); return 0.5 * g + np.sqrt(0.25 * g * g + a0 * g)
def line(n): return float(stats.chi2.ppf(0.9973, n))
RCUT = 0.31

# ======================================================================== generic harness tools
def chi(d, m, C, s=None):
    s = np.arange(len(d)) if s is None else np.asarray(s); r = (d - m)[s]; return float(r @ np.linalg.solve(C[np.ix_(s, s)], r))
def gls(d, m, C, s=None):
    s = np.arange(len(d)) if s is None else np.asarray(s); Ci = np.linalg.inv(C[np.ix_(s, s)]); mm, dd = m[s], d[s]
    F = float(mm @ Ci @ mm); A = float(mm @ Ci @ dd) / F; r = dd - A * mm; x2 = float(r @ Ci @ r); n = len(s)
    return dict(A=A, s_stat=1 / math.sqrt(F), chi2_min=x2, n=n, scale=max(1.0, math.sqrt(x2 / max(n - 1, 1))))
def gls_multi(d, m, C, groups):
    """one free amplitude per group (N3): chi2 minimum."""
    Ci = np.linalg.inv(C); X = np.zeros((len(d), len(groups)))
    for k, g in enumerate(groups): X[g, k] = m[g]
    A = np.linalg.solve(X.T @ Ci @ X, X.T @ Ci @ d); r = d - X @ A; return float(r @ Ci @ r), A
def analyse(name, f, d, m, C, zone, mbin, sys_card=0.20, mfun_shift=None):
    """zone: array of 'in'/'out'; mbin: array of mass-bin index (0..3). All on the harness's own point set."""
    n = len(d); idx = np.arange(n); o = dict(n=n)
    o["chi2"] = chi(d, m, C); o["line"] = LINES.get(name, line(n)); o["Qabs_pass"] = o["chi2"] <= o["line"]
    sub = {}
    for zn in ("in", "out"):
        s = idx[zone == zn]
        if len(s): sub[zn] = dict(n=len(s), chi2=chi(d, m, C, s), line=line(len(s)))
    for b in sorted(set(mbin.tolist())):
        s = idx[mbin == b]; sub[f"bin{b + 1}"] = dict(n=len(s), chi2=chi(d, m, C, s), line=line(len(s)))
        for zn in ("in", "out"):
            s2 = idx[(mbin == b) & (zone == zn)]
            if len(s2) >= 1: sub[f"bin{b + 1}|{zn}"] = dict(n=len(s2), chi2=chi(d, m, C, s2), line=line(len(s2)))
    for v in sub.values(): v["pass"] = v["chi2"] <= v["line"]
    o["subsets"] = sub
    # per-cell amplitudes (bin x zone): the per-bin shape
    cells = {}
    for b in sorted(set(mbin.tolist())):
        for zn in ("in", "out"):
            s2 = idx[(mbin == b) & (zone == zn)]
            if len(s2) == 0: continue
            g = gls(d, m, C, s2); A, s_ = g["A"], g["s_stat"]
            cells[f"bin{b + 1}|{zn}"] = dict(A=A, s_stat=s_, n=len(s2), pull_stat=(A - 1) / s_, pull_sys=(A - 1) / math.hypot(s_, 0.20 * abs(A)))
    o["cells"] = cells
    # Q-card
    gi = gls(d, m, C, idx[zone == "in"]); s_tot = math.hypot(gi["s_stat"] * gi["scale"], sys_card)
    o["Qcard"] = dict(A=gi["A"], s_stat=gi["s_stat"], scale=gi["scale"], s_sys=sys_card, s_tot=s_tot, z=(gi["A"] - 1) / s_tot,
                      chi2_min=gi["chi2_min"], n=gi["n"], pass_=abs(gi["A"] - 1) <= 2 * s_tot)
    # nuisances
    g1 = gls(d, m, C); o["N1"] = dict(A=g1["A"], s_stat=g1["s_stat"], chi2=g1["chi2_min"], line_own=o["line"], line_dof=line(n - 1),
                                      under_own=g1["chi2_min"] <= o["line"])
    groups = [idx[mbin == b] for b in sorted(set(mbin.tolist()))]
    c3, A3 = gls_multi(d, m, C, groups); o["N3"] = dict(A=A3, chi2=c3, line_own=o["line"], line_dof=line(n - len(groups)), under_own=c3 <= o["line"])
    if mfun_shift is not None:
        grid = np.linspace(-0.17, 0.17, 69); cs = [chi(d, mfun_shift(dl), C) for dl in grid]; k = int(np.argmin(cs))
        o["N2"] = dict(delta=float(grid[k]), chi2=float(cs[k]), under_own=cs[k] <= o["line"], edge=bool(k in (0, len(grid) - 1)))
    # localisation
    si, so = sub.get("in"), sub.get("out")
    if o["Qabs_pass"]: loc = "passes"
    else:
        fi = si is not None and not si["pass"]; fo = so is not None and not so["pass"]
        loc = "in the outer zone" if (fo and not fi) else "in the inner zone" if (fi and not fo) else "in both" if (fi and fo) else "spread"
    kind = "amplitude" if o["N1"]["under_own"] else ("per-bin amplitude" if o["N3"]["under_own"] else "shape")
    o["localisation"] = dict(where=loc, kind=kind if not o["Qabs_pass"] else "-")
    P(f"  [{name}|{f}] chi2 {o['chi2']:.2f}/{n} (line {o['line']:.2f}) {'PASS' if o['Qabs_pass'] else 'FAIL'}; "
      f"in {si['chi2']:.1f}/{si['n']} (line {si['line']:.1f})" + (f"; out {so['chi2']:.1f}/{so['n']} (line {so['line']:.1f})" if so else "")
      + f" -> {loc}, {o['localisation']['kind']}")
    P(f"     Q-card: A_in {gi['A']:.3f} +- {s_tot:.3f} (stat {gi['s_stat']:.3f} x{gi['scale']:.2f}, sys {sys_card:.3f}) z {o['Qcard']['z']:+.2f} -> "
      f"{'PASS' if o['Qcard']['pass_'] else 'FAIL'}; N1 A {g1['A']:.3f} chi2 {g1['chi2_min']:.1f}; N3 A {np.round(A3, 3).tolist()} chi2 {c3:.1f}"
      + (f"; N2 delta {o['N2']['delta']:+.3f} chi2 {o['N2']['chi2']:.1f}" if "N2" in o else ""))
    P("     cells: " + "; ".join(f"{k} {v['A']:.2f}+-{v['s_stat']:.2f} ({v['pull_sys']:+.1f})" for k, v in cells.items()))
    return o
LINES = {"H1": 94.98, "H2": 73.68}

# ======================================================================== H1: Brouwer Fig 9 RAR (CCC1 code)
DL = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar"); Gpc, PCm = 4.517e-30, 3.0857e16; fac = 4 * Gpc * PCm
LMIN = [8.5, 10.3, 10.6, 10.8]; LM = np.array([9.9, 10.45, 10.7, 10.9]) + math.log10(1.4)
gbk, gok, bik = [], [], []
for b in range(4):
    a_ = np.loadtxt(os.path.join(DL, f"Fig-9_RAR-KiDS-isolated_Massbin-{b + 1}.txt"), comments="#"); gbk.append(a_[:, 0]); gok.append(fac * a_[:, 1] / a_[:, 4]); bik.append(np.full(len(a_), b))
gbk, gok, bik = np.concatenate(gbk), np.concatenate(gok), np.concatenate(bik); nk = len(gbk)
cv = np.loadtxt(os.path.join(DL, "Fig-9_RAR-KiDS-isolated_Massbins_covmatrix.txt"), comments="#"); idx = {(LMIN[bik[k]], round(math.log10(gbk[k]), 3)): k for k in range(nk)}
C1 = np.zeros((nk, nk))
for row in cv: C1[idx[(row[0], round(math.log10(row[2]), 3))], idx[(row[1], round(math.log10(row[3]), 3))]] = fac ** 2 * row[4] / row[6]
r1 = np.sqrt(G * 10 ** LM[bik] * MSUN / gbk) / KPC / 1e3; zone1 = np.where(r1 <= RCUT, "in", "out")
REFK = {"canonical": 268.57564940011076, "alt": 207.78538118292659}
# ======================================================================== H4: Nobins (KGD1 L1)
a4 = np.loadtxt(os.path.join(DL, "Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt"), comments="#"); cv4 = np.loadtxt(os.path.join(DL, "Fig-4-5-C1_RAR-KiDS-isolated_covmatrix.txt"), comments="#")
gb4 = a4[:, 0]; n4 = len(gb4); go4 = fac * a4[:, 1] / a4[:, 4]; lgb4 = np.log10(gb4); near = lambda g: int(np.argmin(abs(lgb4 - math.log10(g))))
C4 = np.zeros((n4, n4))
for row in cv4: C4[near(row[2]), near(row[3])] = fac ** 2 * row[4] / row[6]
r4 = np.sqrt(G * 10 ** (10.6 + math.log10(1.4)) * MSUN / gb4) / KPC / 1e3; zone4 = np.where(r4 <= RCUT, "in", "out")
REF4 = {"canonical": 46.73 + 2.90, "alt": 46.73 + 1.55}

for f in FOOTS:
    m1 = f_law(gbk, A0[f]); k0 = chi(gok, m1, C1); chk(f"K0_H1|{f}", abs(k0 / REFK[f] - 1) <= 1e-9, chi2=k0, ref=REFK[f])
    RES["H"][f"H1|{f}"] = analyse("H1", f, gok, m1, C1, zone1, bik, mfun_shift=lambda dl, f=f: f_law(gbk * 10 ** dl, A0[f]))
    RES["H"][f"H1|{f}"]["points"] = dict(r_Mpc=r1, ratio=gok / m1, err=np.sqrt(np.diag(C1)) / m1, bin=bik)
    m4 = f_law(gb4, A0[f]); c4 = chi(go4, m4, C4); chk(f"K0_H4|{f}", abs(c4 - REF4[f]) <= 0.05, chi2=c4, ref=REF4[f])
    c4b = chi(go4, f_law(gb4, 10 ** -9.7235), C4); chk(f"K0b_H4|{f}", abs(c4b - 46.73) <= 0.05, chi2=c4b, ref=46.73, note="A1 D1: KGD1 chi2_min at its best log a0; the frozen K0_H4 reference misread a Gaussian read as a raw chi2")
    RES["H"][f"H4|{f}"] = analyse("H4", f, go4, m4, C4, zone4, np.zeros(n4, int), mfun_shift=lambda dl, f=f: f_law(gb4 * 10 ** dl, A0[f]))
    RES["H"][f"H4|{f}"]["points"] = dict(r_Mpc=r4, ratio=go4 / m4, err=np.sqrt(np.diag(C4)) / m4, bin=np.zeros(n4, int))
save()

# ======================================================================== H2: G11R1 harness, MMR1's law hook
G11R1 = os.path.join(REPO, "closure_2026_12_09", "G11R1_g11a_grader_reconciliation")
SRC = open(os.path.join(G11R1, "g11r1.py")).read(); CUT = SRC.index("# ---------------- RAW11 data")
GG = {"__file__": os.path.join(G11R1, "g11r1.py"), "__name__": "g11r1_lib"}
_a = sys.argv; sys.argv = [GG["__file__"]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(SRC[:CUT], GG["__file__"], "exec"), GG)
sys.argv = _a
NS, asm, g_krr, lin = GG["NS"], GG["asm"], GG["g_krr"], GG["lin"]
COVB = NS["COV"]; dB21 = np.asarray(NS["dvec"], float); GIDX = NS["GIDX"]; RR0 = GG["RR0"]
Xlaw = NS["Xlaw"]; rM_Mpc = NS["rM_Mpc"]; M3_orig = NS["M3_formB"]
def M3_law(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    rM = rM_Mpc(Mb, NS["A0"][f]); return lambda r, Mb=Mb, rM=rM: Mb * (1.0 + Xlaw(np.asarray(r, float) / rM))
def model_law(f):
    NS["M3_formB"] = M3_law; NS["NCNT"] = GG["NC"]["W1"]; NS["_cache"].clear()
    try: return np.asarray(lin(asm(NS["components"]("B", f, 3, "central", "MMR1A1law"), "a1", 0.013)), float)
    finally: NS["M3_formB"] = M3_orig; NS["_cache"].clear()
S2 = np.array(sorted(set(i for ix in GIDX.values() for i in ix))); win2 = {}
for gname, ix in GIDX.items():
    for i in ix: win2[i] = gname
zone2 = np.array(["in" if win2[i] in ("G100", "G200", "G300") else "out" for i in S2]); bin2 = S2 // 15
r2 = np.array([RR0[i % 15] for i in S2])
C2 = COVB[np.ix_(S2, S2)]; d2 = dB21[S2]
H2M = {}
for f in FOOTS:
    v = model_law(f); H2M[f] = v; gk = g_krr(v)["chi2"]; mine = chi(d2, v[S2], C2)
    chk(f"K0_H2|{f}", abs(gk - {"canonical": 113.74, "alt": 126.79}[f]) <= 0.01 and abs(mine / gk - 1) <= 1e-6, krr=gk, block=mine, n=len(S2))
    RES["H"][f"H2|{f}"] = analyse("H2", f, d2, v[S2], C2, zone2, bin2)
    RES["H"][f"H2|{f}"]["points"] = dict(r_Mpc=r2, ratio=d2 / v[S2], err=np.sqrt(np.diag(C2)) / np.abs(v[S2]), bin=bin2)
    save()

# ======================================================================== H3: F2 / V3W W3 D1 (the card's G11c)
REB = os.path.join(REPO, "rebuild_2026_10_22"); F2SRC = os.path.join(REB, "F2_outer_lensing", "f2_outer_lensing.py"); TF = open(F2SRC).read()
s1 = TF[:TF.index("# ============================================================================ 2. K0")]
s4 = TF[TF.index("# ============================================================================ 4. lens inventory"):
        TF.index("# ============================================================================ 5. Track A")]
NF = {"__file__": F2SRC, "__name__": "f2_ro"}; _a = sys.argv; sys.argv = [F2SRC]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(s1 + "\n" + s4, F2SRC, "exec"), NF)
sys.argv = _a
AQ, C3raw = NF["AQ"], NF["C"]; IDX_ALL, IDX_PRIM = NF["IDX_ALL"], NF["IDX_PRIM"]; data_native, stack_model, sel_of = NF["data_native"], NF["stack_model"], NF["sel_of"]
CENTRAL0 = dict(h=0.679, dMs=0.0, dcold=0.0, fhot=0.5, ye="zero", pz=1.0)
Rn, Yn, FN = data_native(0.679); C3 = C3raw * FN * FN
X53 = json.load(open(os.path.join(REB, "X53_outer_lensing_law_vs_halos", "x53_outer_lensing_results.json")))
V3W = json.load(open(os.path.join(REB, "V3W_v3s_weak_spots", "w3_lensing.json")))
sA = np.asarray(sel_of(IDX_ALL)); sP = set(np.asarray(sel_of(IDX_PRIM)).tolist())
NB3, NR3 = np.asarray(Yn).shape
for f in FOOTS:
    AQ.nu_simple = AQ.nu_simple; mL = np.asarray(stack_model(f, Rn, CENTRAL0), float)
    k1 = float(np.max(np.abs(mL / np.array(X53["footings"][f]["profiles"]["L"]) - 1)))
    d3 = np.asarray(Yn, float).ravel()[sA]; m3 = mL.ravel()[sA]; Cc = C3[np.ix_(sA, sA)]
    zone3 = np.array(["in" if i in sP else "out" for i in sA]); bin3 = sA // NR3
    Rgrid = np.asarray(Rn, float); r3 = (Rgrid.ravel()[sA] if Rgrid.size == NB3 * NR3 else np.tile(Rgrid, NB3)[sA])
    gP = gls(d3, m3, Cc, np.where(zone3 == "in")[0])
    chk(f"K0_H3|{f}", k1 <= 1e-9 and abs(gP["A"] - V3W["D1"][f]["fits"]["primary"]["A"]) <= 1e-4, k1=k1, A=gP["A"], ref=V3W["D1"][f]["fits"]["primary"]["A"])
    LINES["H3"] = line(len(sA))
    o = analyse("H3", f, d3, m3, Cc, zone3, bin3, sys_card=float(V3W["D1"][f]["s_sys"]))
    o["Qabs_primary"] = dict(chi2=chi(d3, m3, Cc, np.where(zone3 == "in")[0]), line=line(int((zone3 == "in").sum())))
    o["Qabs_primary"]["pass"] = o["Qabs_primary"]["chi2"] <= o["Qabs_primary"]["line"]
    P(f"     H3 primary set at A = 1: chi2 {o['Qabs_primary']['chi2']:.1f}/{(zone3 == 'in').sum()} (line {o['Qabs_primary']['line']:.1f})")
    o["points"] = dict(r_Mpc=r3, ratio=d3 / m3, err=np.sqrt(np.diag(Cc)) / np.abs(m3), bin=bin3)
    RES["H"][f"H3|{f}"] = o
    save()

# ======================================================================== words
for f in FOOTS:
    qc = {h: RES["H"][f"{h}|{f}"]["Qcard"]["pass_"] for h in ("H1", "H2", "H3")}
    qa = {h: RES["H"][f"{h}|{f}"]["Qabs_pass"] for h in ("H1", "H2", "H3")}
    k0 = all(RES["checks"][f"K0_{h}|{f}"]["pass_"] for h in ("H1", "H2", "H3"))
    conf = []
    if len(set(qc.values())) > 1: conf.append(f"Q-card differs: {qc}")
    if len(set(qa.values())) > 1: conf.append(f"Q-abs differs: {qa}")
    word = "NOT EVALUABLE" if not k0 else ("CONFLICT" if conf else "RECONCILED")
    short = [f"{h}:{k}" for h in ("H1", "H2", "H3") for k, v in RES["H"][f"{h}|{f}"]["cells"].items() if v["pull_sys"] >= 3]
    short_stat = [f"{h}:{k}" for h in ("H1", "H2", "H3") for k, v in RES["H"][f"{h}|{f}"]["cells"].items() if v["pull_stat"] >= 3]
    RES["words"][f] = dict(word=word, Qcard=qc, Qabs=qa, conflicts=conf, shortfall_cells=short, shortfall_cells_stat_only=short_stat,
                           conclusion="HOLDS" if not short else "RESTATED",
                           localisation={h: RES["H"][f"{h}|{f}"]["localisation"] for h in ("H1", "H2", "H3", "H4")})
    P(f"\n[{f}] WORD {word}; Q-card {qc}; Q-abs {qa}; conflicts {conf}")
    P(f"[{f}] shortfall cells (sys) {short or 'none'}; stat-only {short_stat or 'none'} -> conclusion {RES['words'][f]['conclusion']}")
save()

# ======================================================================== MUTATE (H1, H2)
rng = np.random.default_rng(20261211); ND = 200
def localise(d, m, C, zone, name):
    n = len(d); idx = np.arange(n); tot = chi(d, m, C); ln = LINES[name]
    si, so = idx[zone == "in"], idx[zone == "out"]
    fi = chi(d, m, C, si) > line(len(si)); fo = chi(d, m, C, so) > line(len(so))
    return tot <= ln, ("outer" if fo and not fi else "inner" if fi and not fo else "both" if fi and fo else "spread")
for name, (dd, CC, zz, bb, mf) in {"H1": (gok, C1, zone1, bik, lambda f: f_law(gbk, A0[f])), "H2": (d2, C2, zone2, bin2, lambda f: H2M[f][S2])}.items():
    L = np.linalg.cholesky(CC); out = (zz == "out")
    for f in FOOTS:
        m = mf(f); c0 = c1 = c2 = 0; shuf_loc = {}
        for _ in range(ND):
            e = L @ rng.standard_normal(len(m))
            ok, _l = localise(m + e, m, CC, zz, name); c0 += ok
            d1 = m * np.where(out, 1.5, 1.0) + e; _, l1 = localise(d1, m, CC, zz, name); c1 += (l1 == "outer")
            d2_ = 1.3 * m + e; c2 += gls(d2_, m, CC)["chi2_min"] <= LINES[name]
            w = np.linalg.solve(L, dd - m)
            for b in set(bb.tolist()):
                j = np.where(bb == b)[0]; w[j] = w[j][rng.permutation(len(j))]
            _, ls = localise(m + L @ w, m, CC, zz, name); shuf_loc[ls] = shuf_loc.get(ls, 0) + 1
        mu = dict(M0_null_pass=c0 / ND, M1_outer_found=c1 / ND, M2_amp_absorbed=c2 / ND, M3_shuffle_localisation={k: v / ND for k, v in shuf_loc.items()})
        mu["bites"] = mu["M0_null_pass"] >= 0.95 and mu["M1_outer_found"] >= 0.90 and mu["M2_amp_absorbed"] >= 0.90
        RES["mutate"][f"{name}|{f}"] = mu; P(f"MUTATE {name}|{f}: {json.dumps(mu)}")
RES["mutate"]["BITES"] = all(v["bites"] for k, v in RES["mutate"].items() if isinstance(v, dict))
P(f"MUTATE overall: {'BITES' if RES['mutate']['BITES'] else 'DOES NOT BITE'}")
save()

# ======================================================================== plots
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
for f in FOOTS:
    fig, ax = plt.subplots(1, 3, figsize=(16, 5), sharey=True)
    for k, (h, title) in enumerate((("H1", "H1 Brouwer Fig 9 RAR (CCC1 row)"), ("H2", "H2 B21 stack, G11R1 (G11a / MMR1)"), ("H3", "H3 Brouwer Fig 3 ESD, F2 (card G11c)"))):
        p = RES["H"][f"{h}|{f}"]["points"]; r, q, e, b = (np.asarray(p[x]) for x in ("r_Mpc", "ratio", "err", "bin"))
        for bi in sorted(set(b.tolist())):
            j = b == bi; ax[k].errorbar(r[j] * (1 + 0.03 * bi), q[j], e[j], fmt="o", ms=3, capsize=1, label=f"mass bin {bi + 1}")
        ax[k].axhline(1, color="k", lw=0.8); ax[k].axvline(RCUT, color="grey", ls=":", lw=0.8); ax[k].set_xscale("log"); ax[k].set_ylim(-1, 4)
        o = RES["H"][f"{h}|{f}"]; ax[k].set_title(f"{title}\nchi2 {o['chi2']:.1f}/{o['n']} (line {o['line']:.1f}); Q-card A {o['Qcard']['A']:.2f}", fontsize=9)
        ax[k].set_xlabel("R [Mpc] (H1: sqrt(G M_b / g_bar))")
    ax[0].set_ylabel("data / law alone"); ax[0].legend(fontsize=8)
    fig.suptitle(f"MMR1 A1: KiDS isolated lenses, law alone, per-bin shape ({f} footing; information only)", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, f"mmr1a1_shapes_{f}.png"), dpi=110); plt.close(fig)
P(f"done [{time.time() - T0:.0f} s], peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB. Information only; adopts nothing.")
save()
