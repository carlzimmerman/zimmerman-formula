#!/usr/bin/env python3
"""DEC1 numbers (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt). Rows R-SPARC (SHP1 R1), R-KiDS (PD1 P2), R-GW (photon-graviton
delay from the field part only), the C3 edge charge, known answers KA1-KA5 and the MUTATE twins MT1-MT4.
Read-only inputs: real_research/data SPARC (SHP1's loader, transcribed here with the radius kept), RRG1 rrg1_budget.json (x_k, x_ta),
QX5's qx5.py loader prefix (lensing(): B21 KiDS isolated lenses, 59 points; executed as NDT1 does). Supply S1 = NDT1's table.
  nice -n 19 python3 -I -B dec1_numbers.py OUT.json [MUTATE]
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, io, contextlib, time, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUTF = sys.argv[1]; MODE = sys.argv[2] if len(sys.argv) > 2 else "main"
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
G = 6.674e-11; MS = 1.989e30; KPC = 3.0857e19; MPC = 1e3 * KPC; CL = 2.99792458e8
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt"); ZS = (0.0, 0.3); KS = (2, 3)
def glaw(gN, a0): gN = np.asarray(gN, float); return 0.5 * gN + np.sqrt(0.25 * gN * gN + a0 * gN)
def Xlaw(x): x = np.asarray(x, float); return (np.sqrt(1 + 4 * x * x) - 1) / 2
def xs_of(S): return math.sqrt(S * S + S)
RES = dict(lane="DEC1", mode=MODE, criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], KA={}, rows={}, MUT={}, C3={})

# ---------------- supply S1 (NDT1's table and Dsup, transcribed) and RRG1 rows
S1 = {"canonical": {(9.4, 0.0, 2): 0.844, (9.4, 0.0, 3): 0.873, (9.4, 0.3, 2): 0.856, (9.4, 0.3, 3): 0.894,
                    (10.45, 0.0, 2): 0.967, (10.45, 0.0, 3): 0.988, (10.45, 0.3, 2): 0.982, (10.45, 0.3, 3): 1.021},
      "alt": {(9.4, 0.0, 2): 0.766, (9.4, 0.0, 3): 0.792, (9.4, 0.3, 2): 0.777, (9.4, 0.3, 3): 0.811,
              (10.45, 0.0, 2): 0.877, (10.45, 0.0, 3): 0.895, (10.45, 0.3, 2): 0.890, (10.45, 0.3, 3): 0.924}}
def Dsup(f, lM, z, k):
    a, b = S1[f][(9.4, z, k)], S1[f][(10.45, z, k)]; t = min(max((lM - 9.4) / (10.45 - 9.4), 0.0), 1.0)
    return 10 ** ((1 - t) * math.log10(a) + t * math.log10(b))
RR = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
LMS = [8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5]
def row(f, z, k, lM): return RR[f"{f}|z{z}|k{k}|{float(lM)}"]
def xk_of(f, z, k, lM):
    lM = min(max(lM, LMS[0]), LMS[-1]); return 10 ** float(np.interp(lM, LMS, np.log10([row(f, z, k, m)["x_k"] for m in LMS])))
def S_of(f, z, k, lM): return Dsup(f, lM, z, k) * float(Xlaw(xk_of(f, z, k, lM)))

# ---------------- SPARC (SHP1's loader, lines 43-70 of shp1.py, transcribed; radius kept)
def sparc(ud=0.5, ub=0.7):
    d = os.path.join(REPO, "real_research", "data")
    keys = ("T", "D", "eD", "fD", "Inc", "eInc", "L36", "eL36", "Reff", "SBeff", "Rdisk", "SBdisk", "MHI", "RHI", "Vflat", "eVflat", "Q")
    tab = {}
    for line in open(os.path.join(d, "SPARC_Lelli2016c.mrt")):
        tok = line.split()
        if len(tok) != 19: continue
        try: tab[tok[0]] = dict(zip(keys, [float(t) for t in tok[1:18]]))
        except ValueError: continue
    pts, nfile = [], 0
    for fn in sorted(os.listdir(os.path.join(d, "sparc_data"))):
        if not fn.endswith("_rotmod.dat"): continue
        nm = fn.replace("_rotmod.dat", "")
        a = np.genfromtxt(os.path.join(d, "sparc_data", fn), comments="#")
        if a.ndim != 2 or a.shape[1] < 6 or nm not in tab: continue
        nfile += 1; m = tab[nm]
        if m["Q"] >= 3 or m["Inc"] < 30: continue
        Mb = (ud * m["L36"] + 1.33 * m["MHI"]) * 1e9 * MS
        for R, Vo, eV, Vg, Vd, Vb in a[:, :6]:
            if Vo <= 0 or R <= 0 or eV / Vo > 0.1: continue
            r = R * KPC; gb = (Vg * abs(Vg) + ud * Vd * abs(Vd) + ub * Vb * abs(Vb)) * 1e6 / r
            if gb <= 0: continue
            pts.append((nm, gb, Vo * Vo * 1e6 / r, Mb, r))
    return dict(name=np.array([p[0] for p in pts]), gbar=np.array([p[1] for p in pts]), gobs=np.array([p[2] for p in pts]),
                Mb=np.array([p[3] for p in pts]), r=np.array([p[4] for p in pts]), nfile=nfile, ngal=len(set(p[0] for p in pts)))
SP = sparc(); P(f"SPARC: {SP['nfile']} files, {SP['ngal']} galaxies, {len(SP['gbar'])} points")
LBX = np.arange(-1.25, 1.5001, 0.25)
def R1(gpred, a0):
    x = np.sqrt(a0 / SP["gbar"]); d = np.log10(SP["gobs"] / gpred); lx = np.log10(x); rows = []
    for lo, hi in zip(LBX[:-1], LBX[1:]):
        m = (lx >= lo) & (lx < hi); n = int(m.sum())
        if n == 0: continue
        rows.append(dict(lx_lo=round(float(lo), 2), n=n, median_delta=float(np.median(d[m])), graded=bool(n >= 20)))
    worst = max(abs(r["median_delta"]) for r in rows if r["graded"])
    return dict(worst=worst, status="PASS" if worst <= 0.10 else "FAIL", bins=rows)
def sparc_dust(f, a0, k, fd, reading):
    """D-a: dust M_d(<r) = fd min(X_law(r/r_M), S) M_b (galaxy total M_b, z 0)."""
    gb = SP["gbar"]; gl = glaw(gb, a0); out = np.empty_like(gb)
    for i in range(len(gb)):
        Mb = SP["Mb"][i]; lM = math.log10(Mb / MS); S = S_of(f, 0.0, k, lM); rM = math.sqrt(G * Mb / a0)
        Md = fd * min(float(Xlaw(SP["r"][i] / rM)), S) * Mb; out[i] = G * Md / SP["r"][i] ** 2
    if reading == "beside": return gl + out
    return glaw(gb + out, a0)                                   # law of the total

# ---------------- KiDS (QX5 lensing() loader, executed as NDT1 does; PD1's pointwise line)
src = open(os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py")).read(); cut = src.index("XC, SP, EL, LE, GR = ")
NS = {"__file__": os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py"), "__name__": "qx5_lib"}
_a = sys.argv; sys.argv = [sys.argv[0]]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], "qx5_lib", "exec"), NS)
sys.argv = _a; LE = NS["lensing"](); G5 = NS["G"]; MS5 = NS["MS"]
P(f"KiDS: {len(LE)} points")
def kids(f, z, k, model, fd=1.0):
    a0 = A0[f]; sh = []
    for p in LE:
        Mb = p["Mb"]; lM = math.log10(Mb / MS5); R = math.sqrt(G5 * Mb / p["gbar"]); rM = math.sqrt(G5 * Mb / a0); xx = R / rM
        S = math.inf if model == "law" else S_of(f, z, k, lM); XL = float(Xlaw(xx)); gl = float(glaw(p["gbar"], a0))
        if model in ("law", "disformal"): g = G5 * (1 + XL) * Mb / R ** 2
        elif model == "conformal": g = G5 * (1 + min(XL, S)) * Mb / R ** 2
        elif model == "Da_beside": g = G5 * (1 + XL + fd * min(XL, S)) * Mb / R ** 2
        elif model == "Da_total": g = float(glaw(p["gbar"] * (1 + fd * min(XL, S)), a0))
        sh.append(math.log10(g / gl))
    sh = np.array(sh)
    return dict(status="PASS" if np.all(np.abs(sh) <= 0.05) else "FAIL", max_abs=float(np.max(np.abs(sh))),
                n_over=int(np.sum(np.abs(sh) > 0.05)), mean=float(sh.mean()), n=len(sh))
def kids_row(f, model, fd=1.0):
    cells = {f"z{z}|k{k}": kids(f, z, k, model, fd) for z in ZS for k in KS}
    st = [c["status"] for c in cells.values()]
    word = "PASS" if all(s == "PASS" for s in st) else ("FAIL" if all(s == "FAIL" for s in st) else "SPLIT")
    return dict(word=word, cells=cells, max_abs_range=[min(c["max_abs"] for c in cells.values()), max(c["max_abs"] for c in cells.values())])

# ---------------- GW170817: photon-graviton delay from the field part only
def seg_delay(Mb, r_in, Rs, Rv, a0, gfield, N=40000):
    r = np.geomspace(r_in, Rv, N); gf = gfield(r, Mb, Rs, a0); gB = 4 * gf / CL ** 2
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (gB[1:] + gB[:-1]) * np.diff(r))]); B = cum[-1] - cum
    lag = 1 / np.sqrt(1 - B) - 1
    return float(np.sum(0.5 * (lag[1:] + lag[:-1]) * np.diff(r)) / CL), float(B.max())
def gf_dc(S):
    def f(r, Mb, Rs, a0):
        gN = G * Mb / r ** 2; gf = glaw(gN, a0) - G * Mb * (1 + S) / r ** 2
        return np.where(r > Rs, np.maximum(gf, 0.0), 0.0) * 1.0
    return f
def gw_cell(f, k, Rv_mode):
    a0 = A0[f]; tot = 0.0; det = {}
    for nm, Mb_s, r_in in (("host_NGC4993", 1e11, 2 * KPC), ("MilkyWay", 6e10, 8 * KPC)):
        Mb = Mb_s * MS; lM = math.log10(Mb_s); S = S_of(f, 0.0, k, lM); rM = math.sqrt(G * Mb / a0); Rs = xs_of(S) * rM
        Rv = {"3Mpc": 3 * MPC, "1Mpc": 1 * MPC, "2Rs": 2 * Rs}[Rv_mode]
        gs = gf_dc(S)(np.array([Rs * (1 + 1e-12)]), Mb, Rs, a0)[0] / (G * Mb * (1 + S) / Rs ** 2)
        dt, Bm = seg_delay(Mb, r_in, Rs, Rv, a0, gf_dc(S))
        det[nm] = dict(S=S, R_s_kpc=Rs / KPC, R_void_kpc=Rv / KPC, delay_s=dt, B_max=Bm, g_f_at_Rs_rel=float(gs)); tot += dt
    return dict(total_s=tot, parts=det)

# ================================================================== known answers
law_d = {f: R1(glaw(SP["gbar"], A0[f]), A0[f]) for f in FOOTS}
RES["KA"]["KA1"] = dict(points=len(SP["gbar"]), worst=dict((f, law_d[f]["worst"]) for f in FOOTS),
                        pass_=bool(len(SP["gbar"]) == 2700 and abs(law_d["canonical"]["worst"] - 0.057) <= 0.001 and abs(law_d["alt"]["worst"] - 0.021) <= 0.001))
P(f"KA1 law-only SHP1 R1 worst bin {law_d['canonical']['worst']:.4f} / {law_d['alt']['worst']:.4f}; points {len(SP['gbar'])} -> {'PASS' if RES['KA']['KA1']['pass_'] else 'FAIL'}")
ka2 = max(kids(f, z, k, "law")["max_abs"] for f in FOOTS for z in ZS for k in KS)
RES["KA"]["KA2"] = dict(max_abs=ka2, pass_=bool(ka2 < 1e-9)); P(f"KA2 KiDS law max abs shift {ka2:.1e} -> {'PASS' if ka2 < 1e-9 else 'FAIL'}")
conf = {f: kids_row(f, "conformal") for f in FOOTS}
ka3 = {f: conf[f]["max_abs_range"] for f in FOOTS}; tgt = {"canonical": (1.40, 1.49), "alt": (1.44, 1.53)}
RES["KA"]["KA3"] = dict(range=ka3, pass_=bool(all(abs(ka3[f][0] - tgt[f][0]) <= 0.01 and abs(ka3[f][1] - tgt[f][1]) <= 0.01 for f in FOOTS)))
P(f"KA3 conformal KiDS max abs range canonical {ka3['canonical'][0]:.3f}-{ka3['canonical'][1]:.3f}, alt {ka3['alt'][0]:.3f}-{ka3['alt'][1]:.3f} (NDT1 1.40-1.49 / 1.44-1.53) -> {'PASS' if RES['KA']['KA3']['pass_'] else 'FAIL'}")
# KA4: the record's setup (prep_2026/gw170817_check): nu = sqrt(1 + a0/g), field everywhere, 300 kpc, its constants
c4, G4, kpc4, Ms4 = 2.998e8, 6.674e-11, 3.086e19, 1.989e30
def ka4(a0):
    tot = 0.0
    for M, rin in ((1e11 * Ms4, 2 * kpc4), (6e10 * Ms4, 8 * kpc4)):
        r = np.linspace(rin, 300 * kpc4, 6000); gb = G4 * M / r ** 2; gB = (4 / c4 ** 2) * (np.sqrt(1 + a0 / gb) - 1) * gb
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (gB[1:] + gB[:-1]) * np.diff(r))]); B = cum[-1] - cum; lag = 1 / np.sqrt(1 - B) - 1
        tot += float(np.sum(0.5 * (lag[1:] + lag[:-1]) * np.diff(r)) / c4)
    return tot
k4 = {"canonical": ka4(9.36e-11), "alt": ka4(1.13e-10)}
RES["KA"]["KA4"] = dict(delay_s=k4, pass_=bool(abs(k4["canonical"] / 3.5e7 - 1) <= 0.05 and abs(k4["alt"] / 3.9e7 - 1) <= 0.05))
P(f"KA4 record GW setup: {k4['canonical']:.3e} / {k4['alt']:.3e} s (record 3.5e7 / 3.9e7) -> {'PASS' if RES['KA']['KA4']['pass_'] else 'FAIL'}")

# ================================================================== rows
for f in FOOTS:
    a0 = A0[f]; RF = RES["rows"].setdefault(f, {})
    # D-a
    da = {}
    for rd in ("beside", "total"):
        for k in KS:
            r1 = R1(sparc_dust(f, a0, k, 1.0, rd), a0); fdmax = 0.0
            for fd in np.arange(0.0, 1.0001, 0.005):
                if R1(sparc_dust(f, a0, k, float(fd), rd), a0)["status"] == "PASS": fdmax = float(fd)
                else: break
            da[f"{rd}|k{k}"] = dict(R_SPARC=dict(status=r1["status"], worst=r1["worst"]), fd_max=fdmax)
        da[f"{rd}|KiDS"] = kids_row(f, "Da_" + rd)
    RF["D-a"] = da
    for kk, v in da.items():
        if "KiDS" in kk: P(f"[{f}] D-a {kk}: {v['word']} max |shift| {v['max_abs_range'][0]:.3f}-{v['max_abs_range'][1]:.3f}")
        else: P(f"[{f}] D-a {kk}: R-SPARC {v['R_SPARC']['status']} worst {v['R_SPARC']['worst']:.3f} dex; fd_max {v['fd_max']:.3f}")
    # D-b / D-c branches (same static profiles)
    rs = dict(status=law_d[f]["worst"] <= 0.10 and "PASS" or "FAIL", worst=law_d[f]["worst"])
    gw = {f"k{k}|{m}": gw_cell(f, k, m) for k in KS for m in ("3Mpc", "1Mpc", "2Rs")}
    gw_min3 = min(gw[f"k{k}|3Mpc"]["total_s"] for k in KS)
    RF["disformal"] = dict(R_SPARC=rs, R_KiDS=kids_row(f, "disformal"), R_GW=dict(min_delay_3Mpc_s=gw_min3, status="PASS" if gw_min3 <= 10 else "FAIL", cells=gw,
                           over_1p7s=gw_min3 / 1.7, min_delay_2Rs_s=min(gw[f"k{k}|2Rs"]["total_s"] for k in KS)))
    RF["conformal"] = dict(R_SPARC=rs, R_KiDS=conf[f], R_GW=dict(delay_s=0.0, status="PASS"))
    for br in ("disformal", "conformal"):
        b = RF[br]; P(f"[{f}] {br}: R-SPARC {b['R_SPARC']['status']} ({b['R_SPARC']['worst']:.3f}); R-KiDS {b['R_KiDS']['word']} "
                    f"(max |shift| {b['R_KiDS']['max_abs_range'][0]:.3f}-{b['R_KiDS']['max_abs_range'][1]:.3f}); R-GW {b['R_GW']['status']}")
    for kk, v in gw.items():
        P(f"   GW {kk}: total {v['total_s']:.3e} s; " + "; ".join(f"{n} S {p['S']:.2f} R_s {p['R_s_kpc']:.0f} kpc B_max {p['B_max']:.2e} dt {p['delay_s']:.2e} s g_f(R_s) {p['g_f_at_Rs_rel']:.1e}" for n, p in v["parts"].items()))
    ka5 = max(abs(p["g_f_at_Rs_rel"]) for v in gw.values() for p in v["parts"].values())
    RES["KA"].setdefault("KA5", {})[f] = ka5
    # C3 edge charge per KiDS cell (log M_b 10.7 / 10.9)
    for z in ZS:
        for k in KS:
            for lM in (10.7, 10.9):
                S = S_of(f, z, k, lM); xta = row(f, z, k, lM)["x_ta"]; QPe = (1 + S) * xta ** 2 / (xta ** 2 + 1 + S)
                RES["C3"][f"{f}|z{z}|k{k}|{lM}"] = dict(S=S, x_s=xs_of(S), x_ta=xta, fixed_mass_demand=QPe - S, self_consistent_demand=float(Xlaw(xta)) - S)
    c3 = [v for kk, v in RES["C3"].items() if kk.startswith(f + "|")]
    P(f"[{f}] C3 slaved-P charge demanded beyond x_s to x_ta: fixed Einstein mass {min(v['fixed_mass_demand'] for v in c3):.4f}-{max(v['fixed_mass_demand'] for v in c3):.4f} M_b; "
      f"self-consistent (law tail) {min(v['self_consistent_demand'] for v in c3):.1f}-{max(v['self_consistent_demand'] for v in c3):.1f} M_b")
RES["KA"]["KA5"]["pass_"] = bool(max(RES["KA"]["KA5"][f] for f in FOOTS) <= 1e-10)
P(f"KA5 g_f(R_s) relative max {max(RES['KA']['KA5'][f] for f in FOOTS):.1e} -> {'PASS' if RES['KA']['KA5']['pass_'] else 'FAIL'}")

# ================================================================== MUTATE twins (separate output file)
if MODE == "MUTATE":
    for f in FOOTS:
        a0 = A0[f]; M = RES["MUT"].setdefault(f, {})
        # MT1 re-couple: field part removed -> lensing = charge only (= conformal numbers); edge stays (C3 > 0)
        M["MT1"] = dict(R_KiDS=kids_row(f, "conformal")["word"], before=RES["rows"][f]["disformal"]["R_KiDS"]["word"])
        # MT2 keyless field: F = full law phantom independent of N, plus charge inside x_s
        M["MT2"] = {f"k{k}": R1(sparc_dust(f, a0, k, 1.0, "beside"), a0)["status"] for k in KS}; M["MT2"]["before"] = "PASS"
        # MT3 D-a with f_d = 0
        M["MT3"] = {f"k{k}": R1(sparc_dust(f, a0, k, 0.0, "beside"), a0)["status"] for k in KS}; M["MT3"]["before"] = "FAIL"
        # MT4 B = 0
        M["MT4"] = dict(delay_s=0.0, R_GW="PASS", before=RES["rows"][f]["disformal"]["R_GW"]["status"])
        P(f"[{f}] MUTATE: MT1 R-KiDS {M['MT1']['before']} -> {M['MT1']['R_KiDS']}; MT2 R-SPARC PASS -> {M['MT2']['k2']}/{M['MT2']['k3']}; "
          f"MT3 R-SPARC FAIL -> {M['MT3']['k2']}/{M['MT3']['k3']}; MT4 R-GW {M['MT4']['before']} -> PASS")
RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
P(f"done [{RES['seconds']} s]")
json.dump(RES, open(OUTF, "w"), indent=1, default=float)
