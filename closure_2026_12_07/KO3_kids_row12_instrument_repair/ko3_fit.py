#!/usr/bin/env python3
"""KO3 fits and words (FROZEN_CRITERIA.md sha256 34f9a58080..., sections 5 KA-R0 / R3 / R4 / R6, 7, 8).
KO2's own columns (copied from RKB1's rkb1_ko2B.py, which copies ko2.py), design, weighted least squares and 50-patch
jackknife, applied to one column set:
  --columns ko2         KO2's own table (KA-R0: data readings reproduce ko2.json; KA-R6: layout A reproduces RKB1; reported)
  --columns graded_r1   the repaired instrument (or graded_r2 on the ladder's second rung): gated on every model-only known
                        answer (KA-R1, R2, R5, R7, plants' KA-N, KA-R0, KA-R6) and on KA-R3 / KA-R4, which are computed before
                        the data WG are fitted; any failure -> NO VERDICT and WG is not fitted with these columns
  --mutate M1 | M2      the data replaced by layout A's plant + WX (M1, must read PASSES) or the law's + WX (M2, must read FAILS)
  KO3_CACHE=<dir> nice -n 15 python3 -I -B ko3_fit.py --columns graded_r1   -> ko3_fit_<columns>[_<mutate>].json / .out
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing."""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import json, math, time, resource
import numpy as np
from scipy import sparse

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
KO2DIR = os.path.join(REPO, "closure_2026_11_09", "KO2_kids_own_field_by_type")
RKB1J = os.path.join(REPO, "closure_2026_11_30", "RKB1_rgk1_brackets_and_kernel", "rkb1_ko2B_A_c.json")
CACHE0 = os.environ.get("KO3_CACHE", ""); assert CACHE0
COLS = sys.argv[sys.argv.index("--columns") + 1]; assert COLS in ("ko2", "graded_r1", "graded_r2")
MUTN = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else ""; assert MUTN in ("", "M1", "M2")
A2 = "--posthoc-a2" in sys.argv                                      # AMENDMENTS.md A2 (post hoc): KA-R2 reported, not blocking
A1 = "--a1" in sys.argv                                              # AMENDMENTS.md A1 (post hoc): LCDM plant at 0.05 dex nodes
TAG = f"{COLS}" + ("_A1" if A1 else "") + ("_A2" if A2 else "") + (f"_{MUTN}_MUTATE" if MUTN else "")
CACHE = os.path.join(CACHE0, COLS)
T0 = time.time(); CPU0 = time.process_time(); OUT = []
def mem(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20 if sys.platform == "darwin" else resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 10
def P(s=""):
    print(s, flush=True); OUT.append(s)
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOT = ("canonical", "alt")
NPAT = 50; NB = 13; NBASE = 41; S_SYS = 0.05; ZSID = 3.745
def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
def glaw(g, a0): return nu(g / a0) * g
def Qf(g, a0): return g / 2 + np.sqrt(g) / 2 * np.sqrt(g + 4 * a0) + 2 * a0 * np.arcsinh(np.sqrt(g / (4 * a0)))
ln = np.load(os.path.join(DATA, "lr_lenses.npz")); PL = np.load(os.path.join(DATA, "cfg110_perlens.npz"))
WW, EDGES = PL["WW"], PL["gbar_edges"]
patch = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"]
NL = len(ln["ra"]); typ = ln["typ"]; logMs = ln["logM"]; Mg = ln["Mgal"] * Msun
e13 = EDGES[13]; XG, WGL = np.polynomial.legendre.leggauss(24); R3 = (3.0 * Mpc) ** 2
K2J = json.load(open(os.path.join(KO2DIR, "ko2.json")))
THR = {0: K2J["thresholds"]["late"], 1: K2J["thresholds"]["early"]}
CLS = 2 * typ + (logMs >= np.where(typ == 1, THR[1], THR[0])).astype(np.int64)      # ko2.py's class_of, giant_ok=False
def own_cells_all(fi):
    """rkb1_ko2B.py's own_cells_all, copied."""
    own = np.zeros((NL, NB, 4)); a0 = A0[FOOT[fi]]
    def bk(g, B):
        if B == 0: return g * Qf(e13, a0) / e13
        g1 = EDGES[{1: 7, 2: 4, 3: 0}[B]]; g2 = EDGES[{1: 13, 2: 7, 3: 4}[B]]
        return np.where(g >= g2, 0.0, np.where(g >= g1, glaw(g, a0) - g * Qf(g2, a0) / g2, g * (Qf(g1, a0) / g1 - Qf(g2, a0) / g2)))
    for c0 in range(0, NL, 20000):
        sl = slice(c0, c0 + 20000); M_ = Mg[sl]
        for b in range(NB):
            t_lo = G * M_ / EDGES[b + 1]; t_hi = np.minimum(G * M_ / EDGES[b], R3); ok = t_hi > t_lo
            t = t_lo[:, None] + (t_hi - t_lo)[:, None] * (XG[None, :] + 1) / 2; g = G * M_[:, None] / t
            for B in range(4): own[sl, b, B] = np.where(ok, (bk(g, B) * WGL[None, :]).sum(1) / 2, 0.0)
    return own
def design(kind):
    cols, names = [], []
    def add(entries, name):
        v = np.zeros(NBASE)
        for e_ in entries: v[e_] += 1.0
        cols.append(v); names.append(name)
    oc = lambda c, B: 4 * c + B; nc = lambda g, B: 16 + 5 * g + B
    if kind == "untied":
        for c in range(4):
            add([oc(c, 0)], (c, "centre")); add([oc(c, 1)], (c, "inner")); add([oc(c, 2), oc(c, 3)], (c, "ext"))
        for g in range(5):
            add([nc(g, 0)], ("nb", g, "centre")); add([nc(g, 1)], ("nb", g, "inner")); add([nc(g, 2), nc(g, 3), nc(g, 4)], ("nb", g, "ext"))
        return np.array(cols).T, names
    for c in range(5):
        o = c < 4
        add(([oc(c, 0)] if o else []) + [nc(c, 0)], (c, "centre")); add(([oc(c, 1)] if o else []) + [nc(c, 1)], (c, "inner"))
        add(([oc(c, 2), oc(c, 3)] if o else []) + [nc(c, 2), nc(c, 3), nc(c, 4)], (c, "ext"))
    return np.array(cols).T, names
def solve(N, v, T):
    Nt, vt = N.sum(0), v.sum(0); M = T.T @ Nt @ T; b = T.T @ vt; sc = 1 / np.sqrt(np.diag(M))
    a = sc * np.linalg.solve(M * sc[:, None] * sc[None, :], b * sc); al = np.zeros((NPAT, T.shape[1]))
    for p in range(NPAT):
        Mp = T.T @ (Nt - N[p]) @ T; bp = T.T @ (vt - v[p]); al[p] = sc * np.linalg.solve(Mp * sc[:, None] * sc[None, :], bp * sc)
    return a, al
def jk(xl): xl = np.asarray(xl); return float(np.sqrt((NPAT - 1) / NPAT * ((xl - xl.mean(0)) ** 2).sum(0)))
def jkv(xl): xl = np.asarray(xl); return np.sqrt((NPAT - 1) / NPAT * ((xl - xl.mean(0)) ** 2).sum(0))
TYPN = {0: "late", 1: "early"}

# ------------------------------------------------------------------ gate on the model-only known answers (repaired columns only)
GATE = {}
if COLS != "ko2":
    def jl(fn): return json.load(open(os.path.join(HERE, fn))) if os.path.exists(os.path.join(HERE, fn)) else None
    cj = jl(f"ko3_columns_{COLS}.json"); GATE["KA-R0 pairs + KA-R1 (repaired build)"] = bool(cj and all(cj["checks"].values()))
    for sd in (7301, 7303):
        kj = jl(f"ko3_kar2_rep_{COLS}_{sd}.json"); GATE[f"KA-R2 rng {sd} (+ KA-R5, K5b, K5c, K6 on 7301)"] = bool(kj and all(kj["checks"].values()))
    for lay in ("A_c", "LCDM_A1" if A1 else "LCDM"):
        pj = jl(f"ko3_plants_{lay}.json"); GATE[f"plants {lay} (KA-N, KA-K2a, KA-K3)"] = bool(pj and all(pj["checks"].values()))
    for lay in ("LCDM",):
        lj = jl(f"ko3_layout_{lay}.json"); GATE["KA-R7 a-c"] = bool(lj and lj["KA_ok"])
    kj = jl("ko3_fit_ko2.json"); GATE["KA-R0 data readings + KA-R6 (unrepaired run)"] = bool(kj and all(v for k, v in kj["checks"].items() if k.startswith(("KA-R0", "KA-R6"))))
    for k, v in GATE.items(): P(f"  gate {'PASS' if v else 'FAIL'}: {k}")

# ------------------------------------------------------------------ inputs: plants (model) and the cross-shear (null)
PLD = {lay: np.load(os.path.join(CACHE0, f"plant_{lay}{'_A1' if (A1 and lay == 'LCDM') else ''}.npz")) for lay in ("A_c", "LCDM", "LCDM_TW3")}
WX = np.load(os.path.join(DATA, "cfg116_perlens.npz"))["WX"]
XF230 = [os.path.join(CACHE, f"ko2_X230_{f}.f32") for f in FOOT]; XF115 = [os.path.join(CACHE, f"ko2_X115_{f}.f64") for f in FOOT]
def read_X(fi, c0, n, w):
    if w == 230: return np.fromfile(XF230[fi], dtype=np.float32, count=n * NB * 25, offset=c0 * NB * 25 * 4).reshape(n, NB, 25).astype(np.float64)
    return np.fromfile(XF115[fi], dtype=np.float64, count=n * NB * 25, offset=c0 * NB * 25 * 8).reshape(n, NB, 25)

def accumulate(fi, own, wg_on):
    """normal matrices and right-hand sides per patch, windows 230 (primary) and 115 (B1)."""
    f = FOOT[fi]
    plants = {lay: PLD[lay][f"own_{f}"] + PLD[lay][f"nb_{f}"] for lay in PLD}
    A = {w: dict(N=np.zeros((NPAT, NBASE, NBASE)), **{k: np.zeros((NPAT, NBASE)) for k in ["X"] + list(plants) + (["D"] if wg_on else [])}) for w in (230, 115)}
    WG = np.load(os.path.join(DATA, "cfg110_perlens.npz"))["WG"] if wg_on else None
    for c0 in range(0, NL, 5000):
        ids = np.arange(c0, min(c0 + 5000, NL)); n = len(ids); ww = WW[ids, :NB]
        oh = sparse.csr_matrix((np.ones(n), (patch[ids], np.arange(n))), shape=(NPAT, n))
        for w in (230, 115):
            x = np.zeros((n, NB, NBASE))
            for c in range(4):
                m = CLS[ids] == c; x[m, :, 4 * c:4 * c + 4] = own[ids][m]
            x[:, :, 16:] = read_X(fi, c0, n, w)
            Aw = A[w]
            Aw["N"] += (oh @ np.einsum("nb,nbk,nbl->nkl", ww, x, x, optimize=True).reshape(n, -1)).reshape(NPAT, NBASE, NBASE)
            Aw["X"] += oh @ np.einsum("nb,nbk->nk", 4 * G * WX[ids, :NB] * (ww > 0), x)
            for lay, mB in plants.items(): Aw[lay] += oh @ np.einsum("nb,nbk->nk", ww * mB[ids], x)
            if wg_on: Aw["D"] += oh @ np.einsum("nb,nbk->nk", 4 * G * WG[ids, :NB] * (ww > 0), x)
    return A

def ratio_of(a, al, names, t, Wt):
    cs = (2 * t, 2 * t + 1); inum = [names.index((c, "ext")) for c in cs]; iden = [names.index((c, "inner")) for c in cs]
    R = float(Wt @ a[inum]) / float(Wt @ a[iden]); Rl = (al[:, inum] @ Wt) / (al[:, iden] @ Wt)
    return R, jk(Rl), Rl
def word(d): return "PASSES" if abs(d) <= 2 else ("FAILS (data above)" if d > 2 else "FAILS (data below)")

RES = dict(post_hoc_A1=A1, lane="KO3", criteria_sha256="34f9a5808012524d60ff2f4f495ec683695a4ffe864487df6cebf9065bfce509", columns=COLS, mutate=MUTN, gate=GATE, foot={})
RIVAL_KEY = "plants LCDM_A1 (KA-N, KA-K2a, KA-K3)" if A1 else "plants LCDM (KA-N, KA-K2a, KA-K3)"
RIVAL_OK = GATE.get(RIVAL_KEY, True)
# A1's stated rule: if the A1 rival plant still fails its KA-N, the rival is NOT EVALUABLE (no rival or like-for-like word)
# and form B is graded; the frozen run (no --a1) keeps every gate blocking.
gate_ok = (all(v for k, v in GATE.items() if not ((A1 and k == RIVAL_KEY) or (A2 and k.startswith("KA-R2")))) if COLS != "ko2" else True)
if A2: P("  A2: POST HOC, NOT A WORD: the KA-R2 gate is reported, not blocking")
RES["rival_evaluable"] = RIVAL_OK; RES["post_hoc_A2_not_a_word"] = A2
if A1: P(f"  A1: rival {'EVALUABLE' if RIVAL_OK else 'NOT EVALUABLE (KA-N of the A1 plant fails): R_L and d_L printed as information only'}")
T_pr, N_pr = design("primary"); T_un, N_un = design("untied")
for fi, f in enumerate(FOOT):
    P(f"\n=== {f} ({COLS}{', ' + MUTN if MUTN else ''})")
    own = own_cells_all(fi)
    W = np.array([float((WW[CLS == c, :NB] * own[CLS == c].sum(2) ** 2).sum()) for c in range(4)]); WCL = {0: W[:2] / W[:2].sum(), 1: W[2:] / W[2:].sum()}
    # stage 1: model and null only (WG not read)
    A = accumulate(fi, own, wg_on=False)
    F = {}
    # KA-R4: the law everywhere, noiseless
    kr4 = 0.0
    for w in (230, 115):
        a, al = solve(A[w]["N"], A[w]["N"].sum(axis=2), T_pr)
        kr4 = max(kr4, max(abs(ratio_of(a, al, N_pr, t, WCL[t])[0] - 1) for t in (0, 1)))
    check(f"KA-R4 the law planted everywhere returns R = 1, primary and B1 ({f})", kr4 < 1e-6, f"max |R - 1| {kr4:.1e}")
    # KA-R3: plants of each sign + PA, with the measured cross-shear as noise (primary)
    Np = A[230]["N"]; uP = np.ones(NBASE); uM = np.ones(NBASE)
    for c in range(4): uM[4 * c + 2] = uM[4 * c + 3] = -0.5
    for g in range(5): uM[16 + 5 * g + 2] = uM[16 + 5 * g + 3] = uM[16 + 5 * g + 4] = -0.5
    plants3 = {"P+": (np.einsum("pkl,l->pk", Np, uP), 1.0), "P-": (np.einsum("pkl,l->pk", Np, uM), -0.5), "PA": (A[230]["A_c"], None)}
    kr3 = {}
    for nm, (v0, Rpl_) in plants3.items():
        a0_, al0 = solve(Np, v0, T_pr); a1, al1 = solve(Np, v0 + A[230]["X"], T_pr); s1 = jkv(al1)
        mp = float(np.max(np.abs(a1 - a0_) / s1)); okb = True; okc = True; det = []
        for t in (0, 1):
            R0 = ratio_of(a0_, al0, N_pr, t, WCL[t])[0]; R1, s_1, _ = ratio_of(a1, al1, N_pr, t, WCL[t])
            okb &= abs(R1 - R0) <= 2 * s_1
            if Rpl_ is not None: okc &= (np.sign(R1) == np.sign(Rpl_)) and abs(R0 - Rpl_) < 1e-6
            det.append(f"{TYPN[t]} R planted {R0:+.4f} -> {R1:+.4f} +- {s_1:.4f}")
        kr3[nm] = dict(max_pull=mp, ok=bool(mp <= ZSID and okb and okc))
        P(f"  KA-R3 {nm}: max |pull| over 15 {mp:.4f} (line {ZSID}); " + "; ".join(det) + f" -> {'PASS' if kr3[nm]['ok'] else 'FAIL'}")
    check(f"KA-R3 plants P+ / P- / PA with WX noise: max pull <= {ZSID}, R within 2 s_jk, sign recovered ({f})", all(v["ok"] for v in kr3.values()),
          "; ".join(f"{k} {v['max_pull']:.3f}" for k, v in kr3.items()))
    F["KA-R3"] = kr3
    # predictions (noiseless) and the twin TW3, primary / B1 / untied
    pred = {}
    for lay in PLD:
        pred[lay] = {}
        for dz, (w, T, nm_) in {"primary": (230, T_pr, N_pr), "B1": (115, T_pr, N_pr), "untied": (230, T_un, N_un)}.items():
            a, al = solve(A[w]["N"], A[w][lay], T); pred[lay][dz] = {TYPN[t]: ratio_of(a, al, nm_, t, WCL[t])[0] for t in (0, 1)}
    P("  predictions (noiseless R_ext): " + "; ".join(f"{lay} " + ", ".join(f"{dz} {pred[lay][dz]['late']:.4f} / {pred[lay][dz]['early']:.4f}" for dz in pred[lay]) for lay in pred))
    F["pred"] = pred
    if COLS == "ko2":
        rk = json.load(open(RKB1J))["foot"][f]
        d6 = max(max(abs(pred["A_c"]["primary"][TYPN[t]] - rk["primary"]["noiseless"][TYPN[t]]["R"]), abs(pred["A_c"]["B1"][TYPN[t]] - rk["B1 window 115"]["noiseless"][TYPN[t]]["R"])) for t in (0, 1))
        check(f"KA-R6 layout A's plant through the unrepaired columns reproduces RKB1's noiseless R (primary, B1; 1e-4) ({f})", d6 <= 1e-4, f"max |difference| {d6:.1e}")
    model_ok = gate_ok and all(v for k, v in CHK.items() if k.endswith(f"({f})") and k.startswith(("KA-R3", "KA-R4")))
    if not model_ok and not MUTN:
        P(f"  a known answer or gate fails: NO VERDICT; the data WG are not fitted with these columns ({f})")
        F["label"] = "NO VERDICT"; RES["foot"][f] = F; continue
    # stage 2: the data (or the mutant data)
    if MUTN:
        for w in (230, 115):
            A[w]["D"] = (A[w]["A_c"] if MUTN == "M1" else A[w]["N"].sum(axis=2)) + A[w]["X"]
    else:
        A2 = accumulate(fi, own, wg_on=True)
        for w in (230, 115): A[w]["D"] = A2[w]["D"]
        del A2
    data = {}
    for dz, (w, T, nm_) in {"primary": (230, T_pr, N_pr), "B1": (115, T_pr, N_pr), "untied": (230, T_un, N_un)}.items():
        a, al = solve(A[w]["N"], A[w]["D"], T); data[dz] = {}
        for t in (0, 1):
            R, s, _ = ratio_of(a, al, nm_, t, WCL[t]); data[dz][TYPN[t]] = dict(R=R, s_jk=s, s_tot=math.sqrt(s * s + S_SYS ** 2))
    F["data"] = data
    if COLS == "ko2" and not MUTN:
        k2 = K2J["foot"][f]["fits"]
        d0 = max(max(abs(data[dz][TYPN[t]]["R"] - k2[kk]["R"][TYPN[t]]["R"]), abs(data[dz][TYPN[t]]["s_jk"] - k2[kk]["R"][TYPN[t]]["s_jk"]))
                 for dz, kk in (("primary", "primary"), ("B1", "B1 window 115"), ("untied", "B3 untied")) for t in (0, 1))
        check(f"KA-R0 the copied build with KO2's table reproduces ko2.json's data readings (primary, B1, untied; R and s_jk; 1e-6) ({f})", d0 <= 1e-6, f"max |difference| {d0:.1e}")
    # words
    WD = {}
    for t in (0, 1):
        tn = TYPN[t]; row = {}
        for dz in ("primary", "B1", "untied"):
            st = data[dz][tn]["s_tot"]; dB = (data[dz][tn]["R"] - pred["A_c"][dz][tn]) / st; dL = (data[dz][tn]["R"] - pred["LCDM"][dz][tn]) / st
            row[dz] = dict(R_data=data[dz][tn]["R"], s_jk=data[dz][tn]["s_jk"], s_tot=st, R_B=pred["A_c"][dz][tn], R_L=pred["LCDM"][dz][tn],
                           d_B=dB, d_L=dL, word_B=word(dB), word_L=word(dL), Delta=dB * dB - dL * dL,
                           not_separated=bool(abs(pred["A_c"][dz][tn] - pred["LCDM"][dz][tn]) < 2 * st))
        wB = row["primary"]["word_B"] + (" FRAGILE (B1)" if row["B1"]["word_B"] != row["primary"]["word_B"] else "")
        wL = row["primary"]["word_L"] + (" FRAGILE (B1)" if row["B1"]["word_L"] != row["primary"]["word_L"] else "")
        Dl = row["primary"]["Delta"]; lfl = "FORM B CLOSER" if Dl <= -4 else ("LCDM CLOSER" if Dl >= 4 else "LEVEL")
        if not RIVAL_OK: wL = f"NOT EVALUABLE (information: {wL})"; lfl = f"NOT EVALUABLE (information: {lfl})"
        tw3 = abs(pred["LCDM_TW3"]["primary"][tn] - pred["LCDM"]["primary"][tn]) / row["primary"]["s_tot"]
        WD[tn] = dict(word_B=wB, word_L=wL, like_for_like=lfl + (" (NOT SEPARATED)" if row["primary"]["not_separated"] else ""), rows=row, TW3_shift_in_s_tot=tw3)
        for dz in ("primary", "B1", "untied"):
            r = row[dz]
            P(f"  {tn:5s} {dz:7s}: R_data {r['R_data']:.4f} +- {r['s_tot']:.4f} (s_jk {r['s_jk']:.4f}); form B {r['R_B']:.4f} d_B {r['d_B']:+.2f} {r['word_B']}; "
              f"LCDM {r['R_L']:.4f} d_L {r['d_L']:+.2f} {r['word_L']}; Delta {r['Delta']:+.2f}{'; NOT SEPARATED' if r['not_separated'] else ''}")
        P(f"  ==> {f} {tn}: form B {wB}; LCDM {wL}; like for like {WD[tn]['like_for_like']}; TW3 moves R_L by {tw3:.2f} s_tot")
    F["words"] = WD; F["label"] = "REPAIRED" if COLS != "ko2" else "UNREPAIRED (reported)"
    if COLS != "ko2" and not MUTN:
        check(f"TW3 the LCDM halo with c x 0.5, M200 x 0.3 moves R_L(early) by more than 1 s_tot ({f})", WD["early"]["TW3_shift_in_s_tot"] > 1, f"{WD['early']['TW3_shift_in_s_tot']:.2f} s_tot")
    if MUTN:
        need = "PASSES" if MUTN == "M1" else "FAILS (data above)"
        bit = all(WD[tn]["rows"]["primary"]["word_B"] == need for tn in ("late", "early"))
        check(f"MUTATE {MUTN} form B's primary word must read {need} for both types ({f})", bit, ", ".join(f"{tn} {WD[tn]['rows']['primary']['word_B']}" for tn in ("late", "early")))
    RES["foot"][f] = F
    del own, A
RES["checks"] = CHK; RES["cpu_s"] = time.process_time() - CPU0; RES["runtime_s"] = time.time() - T0; RES["peak_MB"] = mem()
P(f"\nchecks {sum(CHK.values())} of {len(CHK)} pass.  Compute: wall {RES['runtime_s']:.0f} s, CPU {RES['cpu_s']:.0f} s, peak {RES['peak_MB']:.0f} MB.")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, np.ndarray): return clean(o.tolist())
    if isinstance(o, (np.floating, float)): return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o
json.dump(clean(RES), open(os.path.join(HERE, f"ko3_fit_{TAG}.json"), "w"), indent=1)
open(os.path.join(HERE, f"ko3_fit_{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(CHK.values()) else 1)
