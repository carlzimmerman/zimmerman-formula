#!/usr/bin/env python3
"""G11R1 (FROZEN_CRITERIA.md, committed alone first): reconcile the three G11a graders on one harness, then test one
light-reading shell profile on G11a and G13a together.
  Harness: GLX1's joint-grid build of ISO1's KRR1 harness (glx1_core.py executed up to its K0 block, as glx1_k1.py loads
  it), layout C0 (rule 6, R6cX), CENTRAL, a1, c_F 0.013. Counts swapped in place (NCNT) between SLS1's host-free recount
  (W0, the frozen FBR1 row) and ISO1's W10 recount (W1). RAW11's raw K1000 / LEGACY stacks read memory-mapped as
  glx1_k1.py does. G13a through MASTER_CHARGE mc_g13a as jls1_core.py loads it.
    nice -n 15 python3 -I -B g11r1.py   -> g11r1.json / g11r1.out
Information only: adopts nothing, changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark
energy is a gravitating field component."""
import json, math, os, sys, time, zipfile
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.optimize import nnls, minimize
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
GLX = os.path.join(REPO, "closure_2026_12_09", "GLX1_g11a_cold_layout_neighbours")
RAWD = os.path.join(REPO, "closure_2026_12_09", "RAW11_g11a_raw_kids")
JLS = os.path.join(REPO, "closure_2026_12_09", "JLS1_joint_lensing_phi_plus_psi")
AST = json.load(open(os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_10", "MUT2", "audit_astra_2026_12_09", "kids_pair_regrade", "raw11_w10_pair_regrade.json")))
GLXJ = json.load(open(os.path.join(GLX, "glx1_core.json")))
T0 = time.time(); LOG = []; RES = dict(lane="G11R1", checks={}, walk={}, residuals={}, profile={}, joint={}, mutate={}, info={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "g11r1.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, "g11r1.out"), "w").write("\n".join(LOG) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")

# ---------------- RAW11's grader pieces (as glx1_k1.py takes them)
GSRC = open(os.path.join(RAWD, "raw11_grade.py")).read()
part1 = GSRC[:GSRC.index("# ---------------- K-model2")]
part2 = GSRC[GSRC.index("def load_stage(label):"):GSRC.index("for f in FOOTS:\n    fi = FOOTS.index(f); d = float(")]
GNS = {"__file__": os.path.join(RAWD, "raw11_grade.py"), "__name__": "raw11_grade_lib"}
exec(compile(part1 + "\n" + part2, "raw11_grade.py", "exec"), GNS); GNS["LOG"] = []
grade_S, grade_R, levels, jk_cov, NPATCH = GNS["grade_S"], GNS["grade"], GNS["levels"], GNS["jk_cov"], GNS["NPATCH"]

# ---------------- the harness (glx1_core.py up to its K0 block)
CSRC = open(os.path.join(GLX, "glx1_core.py")).read(); CC = {"__file__": os.path.join(GLX, "glx1_core.py"), "__name__": "glx1_core_lib"}
_a = sys.argv; sys.argv = [CC["__file__"]]
exec(compile(CSRC[:CSRC.index("# ================= K0 and the ladder (step 1)")], CC["__file__"], "exec"), CC); sys.argv = _a
NS, LAY, asm, reduce, RF, WF, NK, REDG, RR0, node = (CC[k] for k in ("NS", "LAY", "asm", "reduce", "RF", "WF", "NK", "REDG", "RR0", "node"))
GROUPS = list(NS["GROUPS"]); FOOTS = ("canonical", "alt"); BINS = NS["BINS"]; COVB = NS["COV"]; dB21 = NS["dvec"]; NALL = CC["NALL"]
assert np.allclose(RR0, GNS["RR"]), "B21 radii"
P(f"G11R1. Harness loaded (GLX1 prefix of ISO1's build), KRR1 KA pass {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.")

# ---------------- the two neighbour-count inputs (KRR1's own lines on each npz)
def ncnt_of(path):
    NB = np.load(path); RHO = NB["RHO"] / 1e3; ME = NB["ME"]; MJ = 10 ** (ME[:-1] + 0.05); ex = NB["ex230"].astype(np.float64); Ng = NB["Ng"]
    assert np.allclose(MJ, NS["MJ"]) and np.allclose(RHO, NS["RHO"]), "count grids"
    gidx = np.arange(len(Ng)); gM = (gidx // 16) % 15; out = []
    for b in BINS:
        n = np.zeros((len(RHO), len(MJ)))
        for j in range(15):
            sel = gM == j; nl = Ng[sel].sum()
            if nl > 0 and b["wgM"][j] > 0: n += b["wgM"][j] * ex[sel].sum(0) / nl
        out.append(n)
    return out
NC = {"W0": ncnt_of(os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")),
      "W1": ncnt_of(os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_nb_iso.npz"))}
assert all(np.array_equal(a, b) for a, b in zip(NC["W1"], NS["NCNT"])), "W1 counts = the harness's own"
for k, v in NC.items(): P(f"counts {k}: excess M_b per lens per bin " + ", ".join(f"{(n * NS['MJ'][None, :]).sum():.3e}" for n in v))

# ---------------- the model: CENTRAL, a1, c_F 0.013, with an optional added light-reading shell mass
EDGES = np.array([0.3, 0.5, 0.75, 1.1, 1.6, 2.3, 3.0]); NSH = 6
def shell_frac(r, r1, r2): return np.clip((np.asarray(r, float) ** 3 - r1 ** 3) / (r2 ** 3 - r1 ** 3), 0.0, 1.0)
def rta_gal(f, Mb): return node(f, "c", math.log10(Mb))["xta"] * NS["rM_Mpc"](Mb, NS["A0"][f])
M3_base = NS["M3_formB"]                                   # GLX1's M3_layout (C0 = rule 6)
ADD = dict(a=None, scale="L")
def M3_patched(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    M0 = M3_base(f, Mb, z, k, sup, mult, t1)
    a = ADD["a"]
    if a is None or not np.any(a) or not str(sup).startswith("R6"): return M0
    e = EDGES * (rta_gal(f, Mb) if ADD["scale"] == "T" else 1.0)
    def M(r, M0=M0, e=e, a=np.array(a, float), Mb=Mb):
        r = np.asarray(r, float); add = sum(a[j] * shell_frac(r, e[j], e[j + 1]) for j in range(NSH) if a[j] != 0.0)
        return M0(r) + Mb * add
    return M
NS["M3_formB"] = M3_patched
def model_full(f, counts="W1", sup="R6cX", a=None, scale="L"):
    LAY.update(name="C0", scale=1.0); ADD.update(a=a, scale=scale); NS["NCNT"] = NC[counts]; NS["_cache"].clear()
    try:
        cl = NS["components"]("B", f, 3, "central", sup)
        return asm(cl, "a1", 0.013)
    finally:
        ADD.update(a=None); NS["NCNT"] = NC["W1"]; NS["_cache"].clear()
def lin(v): return reduce(v, "LIN")

# ---------------- graders
def g_krr(m, d=None): return NS["grade"](m, d)                                     # KRR1 grade, B21 covariance, 48
def g_S_nohart(m, d, C):                                                            # GRADE-S on a given covariance, no Hartlap
    lam = levels(m, d, C); g = grade_R(m, d / lam, C / np.outer(lam, lam), hartlap=False, dof=GNS["NG"] - 4)
    g["lambda"] = [float(lam[b * 15]) for b in range(4)]; return g
def g_S(m, d, C): return grade_S(m, d, C)                                            # RAW11 GRADE-S (Hartlap, dof 44)
def g_A(m, d, C): return grade_R(m, d, C)                                            # RAW11 GRADE-A information (lambda 1)
def gsum(g):
    o = {k: dict(logA=g[k]["logA"], sigma=g[k]["sigma"], A=g[k]["A"], nsig=g[k]["nsig"], inside=bool(g[k]["pass_"])) for k in GROUPS}
    o.update(chi2=g["chi2"], n=g["n"], p=g["p"], row_pass=bool(g["pass_"]))
    if "lambda" in g: o["lambda"] = g["lambda"]
    return o
def gline(g): return " ".join(f"{k} {g[k]['logA']:+.3f}({g[k]['nsig']:+.1f}s){'' if g[k]['pass_'] else '*'}" for k in GROUPS) + f" | chi2 {g['chi2']:.2f}/{g['n']} p {g['p']:.2g}" + (f" | lambda {', '.join(f'{x:.3f}' for x in g['lambda'])}" if "lambda" in g else "")

# ---------------- RAW11 data (glx1_k1.py's reading, verbatim logic)
def member(path, name):
    z = zipfile.ZipFile(path); info = z.getinfo(name + ".npy"); assert info.compress_type == zipfile.ZIP_STORED
    with open(path, "rb") as fh:
        fh.seek(info.header_offset); hdr = fh.read(30); nlen = int.from_bytes(hdr[26:28], "little"); elen = int.from_bytes(hdr[28:30], "little")
        fh.seek(info.header_offset + 30 + nlen + elen)
        ver = np.lib.format.read_magic(fh); shape, fo, dt = (np.lib.format.read_array_header_1_0 if ver == (1, 0) else np.lib.format.read_array_header_2_0)(fh); doff = fh.tell()
    return np.memmap(path, dtype=dt, mode="r", offset=doff, shape=shape, order="F" if fo else "C")
def small(path, name): return np.array(member(path, name))
RAW = {}
def load_raw(lab):
    sp = os.path.join(RAWD, "raw", f"raw11_stage_{lab}.npz")
    V = [str(x) for x in small(sp, "VARS")]; v = V.index("A|0.2|pt|none")
    lb, rb, lp, rp, KG = small(sp, "lbin"), small(sp, "rbin"), small(sp, "patch"), small(sp, "rpatch"), float(small(sp, "KG2SUN"))
    Lm, Rm = member(sp, "L"), member(sp, "Rn"); Lv = np.array(Lm[v]); Rv = np.array(Rm[v]); del Lm, Rm
    def grp(arr, bins, patches):
        ok = bins >= 0; idx = bins[ok] * NPATCH + patches[ok]; out = np.zeros((arr.shape[0], 4 * NPATCH, 15))
        for k in range(arr.shape[0]):
            for j in range(15): out[k, :, j] = np.bincount(idx, weights=arr[k][ok][:, j], minlength=4 * NPATCH)
        return out.reshape(arr.shape[0], 4, NPATCH, 15)
    SL = grp(Lv, lb, lp); SR = grp(Rv, rb, rp); del Lv, Rv
    NLp = np.bincount(lb[lb >= 0] * NPATCH + lp[lb >= 0], minlength=4 * NPATCH).reshape(4, NPATCH).astype(float)
    NRp = np.bincount(rb * NPATCH + rp, minlength=4 * NPATCH).reshape(4, NPATCH).astype(float)
    hl = np.stack([NLp[:, :NPATCH // 2].sum(1), NLp[:, NPATCH // 2:].sum(1)], 1); hr = np.stack([NRp[:, :NPATCH // 2].sum(1), NRp[:, NPATCH // 2:].sum(1)], 1)
    fac = (hl / hl.sum(1, keepdims=True)) / (hr / hr.sum(1, keepdims=True))
    fp = np.concatenate([np.repeat(fac[:, :1], NPATCH // 2, 1), np.repeat(fac[:, 1:], NPATCH // 2, 1)], 1)
    DATA = {}
    for dk, (SRx, NRx) in (("D7_as_published", (SR, NRp)), ("RAW11_D8_reweighted", (SR * fp[None, :, :, None], NRp * fp))):
        ST = dict(SL={"x": SL}, SR={"x": SRx}, NLp=NLp, NRp=NRx, KG=KG); reps = GNS["cell_reps"](ST, "x", True, True); DATA[dk] = (reps[0], jk_cov(reps))
    NN = SL[3].sum(1); lnc = 0.5 * (np.log(REDG[:-1]) + np.log(REDG[1:])); PMs = []
    for b in range(4):
        n = np.maximum(NN[b], 1e-30); ln = np.log(n); M = np.zeros((15, 15 * NK))
        for j in range(15):
            jl, jh = max(j - 1, 0), min(j + 1, 14); s = (ln[jh] - ln[jl]) / (lnc[jh] - lnc[jl])
            x = np.log(RF[j * NK:(j + 1) * NK]); w = WF[j * NK:(j + 1) * NK] * np.exp(s * (x - lnc[j])); M[j, j * NK:(j + 1) * NK] = w / w.sum()
        PMs.append(M)
    del SL, SR
    def pair_reduce(vec, PMs=PMs):
        vv = np.asarray(vec).reshape(4, -1)[:, 15:]; return np.concatenate([PMs[b] @ vv[b] for b in range(4)])
    RAW[lab] = dict(DATA=DATA, pair=pair_reduce)
    P(f"[{lab}] raw stack loaded  [{time.time() - T0:.0f} s]")

# ======================================================================== 1. THE WALK
VEC = {}
for f in FOOTS:
    VEC[("W0", f)] = model_full(f, "W0"); VEC[("W1", f)] = model_full(f, "W1"); VEC[("W1b", f)] = model_full(f, "W1", sup="R6cY")
    P(f"models [{f}] built  [{time.time() - T0:.0f} s]")
REF = dict(W0={"canonical": 319.0076962026908, "alt": 316.8995892535}, W1={"canonical": 199.1117588282, "alt": 195.8266541520},
           W1b={f: GLXJ["ladder"][f"D5 C0 no counted-once|{f}"]["LIN"]["CENTRAL"]["chi2"] for f in FOOTS})
ISOJ = json.load(open(os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.json")))
REF["W1"] = {f: ISOJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"] for f in FOOTS}
P("\n===== 1. THE WALK (CENTRAL; logA = log10 data / model)")
for f in FOOTS:
    W = {}
    for st in ("W0", "W1", "W1b"):
        g = g_krr(lin(VEC[(st, f)])); W[st] = gsum(g); rel = abs(g["chi2"] / REF[st][f] - 1)
        chk(f"K0_{st}|{f}", rel <= 1e-9, chi2=g["chi2"], ref=REF[st][f], rel=rel)
        P(f"  [{f}] {st}: {gline(g)}")
    m1 = lin(VEC[("W1", f)])
    g = g_S_nohart(m1, dB21, COVB); W["W2"] = gsum(g); P(f"  [{f}] W2 (GRADE-S levels on B21 data and covariance): {gline(g)}")
    m0 = lin(VEC[("W0", f)]); g = g_S_nohart(m0, dB21, COVB); W["W0+levels"] = gsum(g); P(f"  [{f}] (info) W0 with levels: {gline(g)}")
    RES["walk"][f] = W
save()
for lab in ("K1000", "LEGACY"):
    load_raw(lab); DATA, pr = RAW[lab]["DATA"], RAW[lab]["pair"]
    for f in FOOTS:
        m1 = lin(VEC[("W1", f)]); m0 = lin(VEC[("W0", f)]); pw1 = pr(VEC[("W1", f)])
        for dk, (d, C) in DATA.items():
            W = {}
            g = g_S_nohart(m1, d, COVB); W["W3"] = gsum(g); P(f"  [{lab}|{dk}|{f}] W3 (raw mean, B21 covariance, levels): {gline(g)}")
            g = g_krr(m1, d); W["W3r"] = gsum(g); P(f"  [{lab}|{dk}|{f}] W3r (order reversed: raw mean, KRR1 grade, no levels): {gline(g)}")
            g = g_S(m1, d, C); W["W4"] = gsum(g); a = AST[lab][dk][f]["midpoint"]
            rel = abs(g["chi2"] / a["chi2"] - 1); dl = max(abs(g[k]["logA"] - a[k]["logA"]) for k in GROUPS)
            chk(f"K0_Astra_mid|{lab}|{dk}|{f}", rel <= 1e-6 and dl <= 1e-6, chi2=g["chi2"], astra=a["chi2"], rel=rel, max_dlogA=dl)
            P(f"  [{lab}|{dk}|{f}] W4 (= RAW11 GRADE-S, Astra midpoint): {gline(g)}")
            g = g_S(pw1, d, C); W["W5"] = gsum(g); a = AST[lab][dk][f]["pairweighted"]
            dl = max(abs(g[k]["logA"] - a[k]["logA"]) for k in GROUPS); dc = abs(g["chi2"] - a["chi2"])
            chk(f"K0_Astra_pair|{lab}|{dk}|{f}", dl <= 0.005 and dc <= 1.0, chi2=g["chi2"], astra=a["chi2"], max_dlogA=dl, dchi2=dc)
            P(f"  [{lab}|{dk}|{f}] W5 (pair-weighted, Astra pairweighted): {gline(g)}  [Astra G1M {a['G1M']['logA']:+.3f} G3M {a['G3M']['logA']:+.3f} chi2 {a['chi2']:.2f}]")
            g = g_A(m1, d, C); W["W-A"] = gsum(g); P(f"  [{lab}|{dk}|{f}] W-A (info: GRADE-A, lambda 1): {gline(g)}")
            g = g_S(m0, d, C); W["W0 on raw (RAW11 gate cell)"] = gsum(g); P(f"  [{lab}|{dk}|{f}] (info) W0 counts on raw GRADE-S: {gline(g)}")
            RES["walk"][f"{lab}|{dk}|{f}"] = W
        save()
    if lab == "LEGACY": RAW.pop("LEGACY")

# ======================================================================== K1 planted signals through each grader
P("\n===== K1 planted (G1M x 10^0.1, G3M x 10^-0.1 on the grader's own model)")
GIDX = NS["GIDX"]
def plant(m):
    d = m.copy(); d[GIDX["G1M"]] *= 10 ** 0.1; d[GIDX["G3M"]] *= 10 ** -0.1; return d
dK, CK = RAW["K1000"]["DATA"]["D7_as_published"]
for f in FOOTS:
    for st in ("W0", "W1"):
        m = lin(VEC[(st, f)]); g = g_krr(m, plant(m))
        dev = max(abs(g["G1M"]["logA"] - 0.1), abs(g["G3M"]["logA"] + 0.1), *[abs(g[k]["logA"]) for k in ("G100", "G200", "G300")])
        chk(f"K1_krr_{st}|{f}", dev <= 1e-6, dev=dev)
    m = lin(VEC[("W1", f)]); g = g_S(m, plant(m), CK)
    dev = max(abs(g["G1M"]["logA"] - 0.1), abs(g["G3M"]["logA"] + 0.1), *[abs(g[k]["logA"]) for k in ("G100", "G200", "G300")])
    chk(f"K1_gradeS_W4|{f}", dev <= 1e-6, dev=dev)
save()

# ======================================================================== 3. RESIDUALS per group and bin (both chains, B21)
def per_bin(v, d=None):
    d = dB21 if d is None else d; o = {}
    for gname, ix in GIDX.items():
        o[gname] = {}
        for b in range(4):
            jb = np.array([i for i in ix if i // 15 == b]); Ci = np.linalg.inv(COVB[np.ix_(jb, jb)]); m = v[jb]; w = m @ Ci @ m; A = float(m @ Ci @ d[jb] / w)
            o[gname][b + 1] = dict(logA=math.log10(A) if A > 0 else None, nsig=(A - 1) * math.sqrt(w))
    o["ratio"] = (d / v).reshape(4, 15).tolist(); return o
P("\n===== 3a. residuals per group and mass bin (B21; logA per bin)")
for f in FOOTS:
    for st in ("W1", "W0"):
        pb = per_bin(lin(VEC[(st, f)])); RES["residuals"][f"{st}|{f}"] = pb
        P(f"  [{st}|{f}] " + "; ".join(f"{gname} " + " ".join("  neg" if pb[gname][b]['logA'] is None else f"{pb[gname][b]['logA']:+.3f}" for b in (1, 2, 3, 4)) for gname in GROUPS))
save()

# ======================================================================== 3b. unit responses (G11a)
P("\n===== 3b. unit shell responses (G11a, full harness per shell)")
U = {}
for ch in ("W1", "W0"):
    for sc in ("L", "T"):
        for f in FOOTS:
            v0 = VEC[(ch, f)]; cols = []
            for j in range(NSH):
                a = np.zeros(NSH); a[j] = 1.0; cols.append(model_full(f, ch, a=a, scale=sc) - v0)
            a = np.zeros(NSH); a[2] = 2.0; vlin = model_full(f, ch, a=a, scale=sc) - v0
            rel = float(np.max(np.abs(vlin - 2 * cols[2])) / np.max(np.abs(cols[2])))
            chk(f"linearity_G11a|{ch}|{sc}|{f}", rel <= 1e-9, rel=rel)
            U[(ch, sc, f)] = np.array(cols).T                          # (4*NALL, 6)
            P(f"  [{ch}|{sc}|{f}] done  [{time.time() - T0:.0f} s]")
    save()

# ======================================================================== 3c. G13a shell responses
P("\n===== 3c. G13a (MASTER_CHARGE mc_g13a via jls1_core.load_g13)")
sys.path.insert(0, JLS)
import jls1_core as JC
m13, info13 = JC.load_g13(); HK_OF = JC.HK_OF
def g13_shells(sc, a=None):
    """per shell (or the combination a): {hk: {band: (base, dU)}} as jls1_core.g13_resp."""
    out = {}
    for hk in m13.HK:
        Gg = m13.GLOB[hk]; Wm, Pz, S1 = Gg["Wm"], Gg["Pz"], Gg["S1"]; res = []
        rng = [None] if a is not None else range(NSH)
        for j in rng:
            Uc = np.empty((len(m13.IDS), 8))
            for ia, i in enumerate(m13.IDS):
                rw = info13[hk][ia]; e = EDGES * (rw["rta"] if sc == "T" else 1.0); amp = rw["Mb"] * m13.MSUN
                if a is None: dM = amp * shell_frac(m13.RG, e[j], e[j + 1])
                else: dM = amp * sum(a[k] * shell_frac(m13.RG, e[k], e[k + 1]) for k in range(NSH))
                Uc[ia] = m13.dsig_M(dM, float(m13.off[i]), float(m13.zc[i]), hk) if np.any(dM) else 0.0
            co = {}
            for band, jj in (("outer", [6, 7]), ("mid", [3, 4, 5])):
                den = (Wm[:, jj] * Pz[:, jj]).sum()
                co[band] = (float((Wm[:, jj] * S1[:, jj]).sum() / den), float((Wm[:, jj] * Uc[:, jj]).sum() / den))
            res.append(co)
        out[hk] = res
    return out
def Zof(hk, o_rel, m_rel):
    c, cm = m13.ZN4[hk]["G-OUT-M3"], m13.ZN4[hk]["G-MID-T3"]
    return (c["meas"] - c["pred"] * (1 + o_rel)) / c["s"], (cm["meas"] - cm["pred"] * (1 + m_rel)) / cm["s"]
Z0 = {f: Zof(HK_OF[f], 0.0, 0.0) for f in FOOTS}
ZREF = {"canonical": 4.408133798721, "alt": 4.073680705868}
for f in FOOTS: chk(f"K0_G13a|{f}", abs(Z0[f][0] - ZREF[f]) <= 1e-9, Z_out=Z0[f][0], ref=ZREF[f])
G13 = {}
for sc in ("L", "T"):
    G13[sc] = g13_shells(sc)
    for f in FOOTS:
        hk = HK_OF[f]; o = [x["outer"][1] / x["outer"][0] for x in G13[sc][hk]]; mi = [x["mid"][1] / x["mid"][0] for x in G13[sc][hk]]
        RES["profile"][f"G13_rel|{sc}|{f}"] = dict(outer=o, mid=mi)
        P(f"  [{sc}|{f}] relative outer / mid shear per unit a_j: " + " ".join(f"{x:.3g}/{y:.3g}" for x, y in zip(o, mi)))
need = {f: (m13.ZN4[HK_OF[f]]["G-OUT-M3"]["meas"] / m13.ZN4[HK_OF[f]]["G-OUT-M3"]["pred"] - 1) for f in FOOTS}
for f in FOOTS: P(f"  G13a outer needs +{100 * need[f]:.1f} % ({f}); Z_out at zero {Z0[f][0]:+.3f}, Z_mid {Z0[f][1]:+.3f}")
RES["profile"]["G13_need"] = need
save()

# ======================================================================== 3d. what closes G11a, and the joint test
P("\n===== 3d. profiles")
ALL = NS["ALLIDX"]; NPT = len(ALL); C2MAX = float(CHI2.isf(0.01, NPT))
CA = COVB[np.ix_(ALL, ALL)]; LCH = np.linalg.cholesky(CA); Linv = np.linalg.inv(LCH)
GINV = {gname: np.linalg.inv(COVB[np.ix_(ix, ix)]) for gname, ix in GIDX.items()}
def lingrade(m):
    r = dB21[ALL] - m[ALL]; c2 = float(r @ np.linalg.solve(CA, r)); out = dict(chi2=c2)
    for gname, ix in GIDX.items():
        mm = m[ix]; w = mm @ GINV[gname] @ mm; out[gname] = (float(mm @ GINV[gname] @ dB21[ix] / w), float(1 / math.sqrt(w)))
    return out
def edges_mass(a): return [float(sum(a[j] * shell_frac(e, EDGES[j], EDGES[j + 1]) for j in range(NSH))) for e in EDGES]
rng = np.random.default_rng(20261209)
STARTS_R = rng.uniform(0.0, 10.0, size=(20, NSH))
def solve(ch, sc, f, joint, sign=+1, zero_g13=False):
    v0 = lin(VEC[(ch, f)]); Ul = np.array([lin(U[(ch, sc, f)][:, j]) for j in range(NSH)]).T * sign
    hk = HK_OF[f]; o = np.array(RES["profile"][f"G13_rel|{sc}|{f}"]["outer"]) * sign * (0.0 if zero_g13 else 1.0)
    c = m13.ZN4[hk]["G-OUT-M3"]
    def zout(a): return (c["meas"] - c["pred"] * (1 + o @ a)) / c["s"]
    def mod(a): return v0 + Ul @ a
    def obj(a): r = dB21[ALL] - mod(a)[ALL]; return float(r @ np.linalg.solve(CA, r))
    # NNLS (chi2 alone)
    an, _ = nnls(Linv @ Ul[ALL], Linv @ (dB21[ALL] - v0[ALL]), maxiter=10000)
    cons = []
    for gname in GROUPS:
        cons.append(dict(type="ineq", fun=lambda a, g=gname: 2 * lingrade(mod(a))[g][1] - (lingrade(mod(a))[g][0] - 1)))
        cons.append(dict(type="ineq", fun=lambda a, g=gname: 2 * lingrade(mod(a))[g][1] + (lingrade(mod(a))[g][0] - 1)))
    cons.append(dict(type="ineq", fun=lambda a: C2MAX - obj(a)))
    if joint:
        cons.append(dict(type="ineq", fun=lambda a: 2.0 - zout(a))); cons.append(dict(type="ineq", fun=lambda a: 2.0 + zout(a)))
    best = None
    for s0 in [np.zeros(NSH), an] + list(STARTS_R):
        try:
            r = minimize(obj, s0, method="SLSQP", bounds=[(0, None)] * NSH, constraints=cons, options=dict(maxiter=500, ftol=1e-10))
        except Exception as ex:
            continue
        a = np.maximum(r.x, 0.0); feas = all(cc["fun"](a) >= -1e-6 for cc in cons)
        key = (0 if feas else 1, obj(a))
        if best is None or key < best[0]: best = (key, a, feas)
    return dict(nnls=an, nnls_chi2=obj(an), nnls_zout=zout(an), best=best[1], best_feasible_proxy=best[2], best_chi2=obj(best[1]), best_zout=zout(best[1]), o=o)
def regrade(ch, sc, f, a, sign=+1):
    v = model_full(f, ch, a=np.array(a) * sign, scale=sc); g = g_krr(lin(v))
    co = g13_shells(sc, a=np.array(a) * sign)[HK_OF[f]][0]; zo, zm = Zof(HK_OF[f], co["outer"][1] / co["outer"][0], co["mid"][1] / co["mid"][0])
    return g, zo, zm, v
for ch in ("W1", "W0"):
    for sc in ("L", "T"):
        for f in FOOTS:
            tag = f"{ch}|{sc}|{f}"; R = {}
            s11 = solve(ch, sc, f, joint=False)
            g, zo, zm, _ = regrade(ch, sc, f, s11["nnls"])
            R["G11a_nnls"] = dict(a=s11["nnls"], dM_edges_over_Mb=edges_mass(s11["nnls"]), grade=gsum(g), Z_out=zo, Z_mid=zm)
            P(f"  [{tag}] G11a-only NNLS a {np.round(s11['nnls'], 3).tolist()} | dM(<r)/M_b at edges {np.round(edges_mass(s11['nnls']), 2).tolist()}")
            P(f"      regrade: {gline(g)} | G13a Z_out {zo:+.2f} Z_mid {zm:+.2f}")
            g, zo, zm, _ = regrade(ch, sc, f, s11["best"])
            R["G11a_constrained"] = dict(a=s11["best"], feasible_proxy=s11["best_feasible_proxy"], dM_edges_over_Mb=edges_mass(s11["best"]), grade=gsum(g), Z_out=zo, Z_mid=zm)
            P(f"  [{tag}] G11a-only SLSQP (groups + p) a {np.round(s11['best'], 3).tolist()} proxy-feasible {s11['best_feasible_proxy']} | dM(<r)/M_b {np.round(edges_mass(s11['best']), 2).tolist()}")
            P(f"      regrade: {gline(g)} -> {'G11a PASSES' if g['pass_'] else 'G11a fails'} | G13a Z_out {zo:+.2f} Z_mid {zm:+.2f}")
            a11 = s11["best"] if g["pass_"] else s11["nnls"]; oa = float(s11["o"] @ a11)
            k = need[f] / oa if oa != 0 else float("inf"); R["k_cluster_factor"] = k
            P(f"      cluster factor k for Z_out = 0 with that profile: {k:.4g} (relative outer shear it gives {oa:+.3f}, needed {need[f]:+.3f})")
            sj = solve(ch, sc, f, joint=True)
            g, zo, zm, _ = regrade(ch, sc, f, sj["best"]); ok = bool(g["pass_"] and abs(zo) <= 2.0)
            R["joint"] = dict(a=sj["best"], feasible_proxy=sj["best_feasible_proxy"], dM_edges_over_Mb=edges_mass(sj["best"]), grade=gsum(g), Z_out=zo, Z_mid=zm, closes_both=ok)
            P(f"  [{tag}] JOINT SLSQP a {np.round(sj['best'], 3).tolist()} proxy-feasible {sj['best_feasible_proxy']}")
            P(f"      regrade: {gline(g)} | Z_out {zo:+.2f} Z_mid {zm:+.2f} -> {'BOTH CLOSE' if ok else 'not both'}")
            # per-bin added mass in Msun for the G11a-closing profile
            R["dM_Msun_at_3Mpc_per_bin"] = []
            for b in BINS:
                lgm = b["lmG_med"] + 0.095 + b["fe"] * NS["FIMF"]["central"]; Mb = 10 ** lgm
                R["dM_Msun_at_3Mpc_per_bin"].append(dict(lgMb=lgm, rta=rta_gal(f, Mb), dM_total=float(Mb * a11.sum())))
            RES["joint"][tag] = R; save()

# ======================================================================== MUTATE
P("\n===== MUTATE")
for f in FOOTS:
    d3 = abs(RES["walk"][f]["W1"]["G3M"]["logA"] - RES["walk"][f]["W0"]["G3M"]["logA"])
    RES["mutate"][f"i_counts|{f}"] = dict(dG3M=d3, bites=bool(d3 >= 0.1)); P(f"  (i) [{f}] counts W1 -> W0 moves G3M by {d3:.3f} dex -> {'BITES' if d3 >= 0.1 else 'DOES NOT BITE'}")
    for sc in ("L", "T"):
        sj = solve("W1", sc, f, joint=True, zero_g13=True); zo = sj["best_zout"]
        RES["mutate"][f"ii_zero_g13|{sc}|{f}"] = dict(Z_out=zo, reads_does_not=bool(abs(zo) > 2)); P(f"  (ii) [{sc}|{f}] G13a responses x 0: Z_out {zo:+.3f} -> {'DOES NOT (bites)' if abs(zo) > 2 else 'FAILS TO BITE'}")
        sn = solve("W1", sc, f, joint=False, sign=-1); g, _, _, _ = regrade("W1", sc, f, sn["best"], sign=-1)
        RES["mutate"][f"iii_negative|{sc}|{f}"] = dict(grade=gsum(g), passes=bool(g["pass_"])); P(f"  (iii) [{sc}|{f}] removed mass only: {gline(g)} -> {'PASSES (mutant not caught)' if g['pass_'] else 'fails (bites)'}")
save()

# K1 for the profile machinery: plant a known a* and recover it by NNLS
P("\n===== K1 profile machinery")
for f in FOOTS:
    astar = np.array([0, 0, 0.5, 0, 1.0, 0]); v0 = lin(VEC[("W1", f)]); Ul = np.array([lin(U[("W1", "L", f)][:, j]) for j in range(NSH)]).T
    dpl = v0 + Ul @ astar; an, _ = nnls(Linv @ Ul[ALL], Linv @ (dpl[ALL] - v0[ALL]), maxiter=10000)
    chk(f"K1_profile_recover|{f}", float(np.max(np.abs(an - astar))) <= 1e-6, got=an, want=astar)
P(f"\ndone [{time.time() - T0:.0f} s]. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED.")
save()
