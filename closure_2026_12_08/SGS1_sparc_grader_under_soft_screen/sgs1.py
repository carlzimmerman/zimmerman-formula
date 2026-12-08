#!/usr/bin/env python3
"""SGS1 (criteria: SGS1_CRITERIA.md, committed alone before this script): does SPARC's own grader (gate G10a: PD1 P2,
rms line 0.0660 dex) hold with the law's extra field multiplied by the soft tidal screen S = 1 / (1 + (T / T*)^n) at the
window points of TSS1's map?

Run from anywhere (paths are found from this file's location), one process at a time:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15 python3 -I -B sgs1.py stage1          -> sgs1_stage1.out / .json
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15 python3 -I -B sgs1.py stage1 --mutate -> sgs1_stage1_MUTATE.out / .json
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15 python3 -I -B sgs1.py stage2          -> sgs1_stage2.out / .json
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15 python3 -I -B sgs1.py dry             -> sgs1_dry.out / .json
      (dry: stage 2's code on the planted point n = 0.5, T* = 1e-31 only; no graded point is touched)
stage2 refuses to run unless sgs1_stage1.json says READY and sgs1_stage1_MUTATE.json says the mutation bites.

PD1's P2 is exec'd from its pinned source text: the prefix of pd1.py up to its '# ---------------- gates' marker
(data, QX8's exact-field table, the share table code), then the text of its `sparc` function with exactly four textual
substitutions, each asserted to occur once, that change only the predicted acceleration (and expose the per-galaxy rows):
    PD1:  g_pred = [glaw(g_N) (inside R_trunc; outside, PD1's truncated phantom) + g_leftover] * 10^T_exact
    SGS1: g_pred = g_N + S * (glaw(g_N) * 10^T_exact - g_N) + g_leftover * 10^T_exact
At S = 1 the two are identical (control K0). kappa = 1/2 and 5.41 FITTED. Changes no gate word. Adopts nothing."""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import json, math, re, time, hashlib, resource, io, contextlib, warnings
warnings.filterwarnings("ignore")
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ARGS = sys.argv[1:]
MODE = ARGS[0] if ARGS else ""
MUTATE = "--mutate" in ARGS
if MODE not in ("stage1", "stage2", "dry") or (MUTATE and MODE != "stage1"): sys.exit(__doc__)
TAG = {"stage1": "sgs1_stage1_MUTATE" if MUTATE else "sgs1_stage1", "stage2": "sgs1_stage2", "dry": "sgs1_dry"}[MODE]
L = []
def P(s=""): print(s, flush=True); L.append(str(s))
def rel(p_): return os.path.join(REPO, p_)
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)

# ------------------------------------------------------------------ KR: niceness (raised to 15 if lower), one thread
try:
    _nc = os.nice(0)
    if _nc < 15: _nc = os.nice(15 - _nc)
except OSError:
    _nc = None
P(f"SGS1 {MODE}{' --mutate' if MUTATE else ''}; kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no gate word; adopts nothing")
P(f"KR: niceness {_nc}; threads OMP/OPENBLAS/MKL = {os.environ['OMP_NUM_THREADS']}/{os.environ['OPENBLAS_NUM_THREADS']}/{os.environ['MKL_NUM_THREADS']}")

# ------------------------------------------------------------------ pins (SHA-256, frozen in this script)
PD1D = "closure_2026_11_09/PD1_phantom_is_dust"
PINS = {
    f"{PD1D}/pd1.py": "4d652156908148d35b858dce57f323469133785e756166f3e2bc16ce1cda5134",
    f"{PD1D}/pd1.json": "2299b53680d2422cba1a806bde2d613dcee1989811fc6eb381392518ef4b98e9",
    f"{PD1D}/pd1.out": "8b195c9fb6d0018192796b24047cdf6a6377c4c12286cf9451d4308ea3728cfe",
    f"{PD1D}/RESULT.md": "f08c4fb18dc92fb1ccca1383b63bfe5063ca3a52f97dfcdd2f61498edd69d88c",
    f"{PD1D}/FROZEN_CRITERIA.md": "8c5e90ffa2649fc5e519cd99c4cfe1b3261af4cdac98c820b2d2a0339c8ade4e",
    "closure_2026_11_06/QX8_sparc_exact_field/qx8.py": "3b7d2712ead576c47f73c40bd26435637223d479d4ff88441309e31fb632486c",
    "closure_2026_11_06/QX4_udg/aqual.py": "e5e2c7cdca8964efaa58efe77b00ff0b5cf64ccf54a6297a6a1a6100f7c87845",
    "closure_2026_11_09/SS1_self_shielded_conversion/ss1_core.py": "2ef2092c016121a2d6aa323d72c9888fb04eba95cb3e3c55f46a90c52bf1b3e0",
    "closure_2026_11_06/GB1_all_gates_battery/gb1.py": "39cc5cf4cd6e09f9c36ddf1fe23c6bea56273b4885236c9f2ec883a5d1bbea61",
    "closure_program_2026_10_27/population/inputs.json": "142a7e0aa463d3ee3b7f893a372bcd5fd279bd2ee17c4eb9a64973fc49dc3142",
    "closure_2026_11_06/QX15_cmb_primary_likelihood/qx15.json": "587c6b00716a6116e59bb23fc4b0006c679f5f615fdf4a796b7bcf64102b144b",
    "real_research/data/SPARC_Lelli2016c.mrt": "5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243",
    "closure_2026_12_08/TSS1_smooth_tidal_screen/tss1_grade.json": "0001a850e7cd24bdd82b6f9e44772aac9acafb5dfefef8fdf50f2be9d2cf2e0b",
    "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json": "66b8da504aaed4e5980e8b8c2c8cf7e266be5e649cc5b8dfff52c465f5b0a51d",
}
DIR_PINS = {   # sha256 over the sorted lines "<file>:<sha256>\n" of every file with the suffix
    ("real_research/data/sparc_data", "_rotmod.dat"): "201e1917295db079975dbcb46224853a2cbb063456fa3162307411a00a0cd6f2",
    ("closure_2026_11_06/QX8_sparc_exact_field/parts/canonical", ".npz"): "5fd82ecdf1bf558d8e7d0a81bcb6f318260b2b853c13d7539e7a9f39ad0a570e",
    ("closure_2026_11_06/QX8_sparc_exact_field/parts/alt", ".npz"): "1bb88b4497dddebd94ffdea84297d7a457cb180c52c5473ef3dec88505edff48",
}
def sha(p_): return hashlib.sha256(open(rel(p_), "rb").read()).hexdigest()
def dsha(d, suf):
    h = hashlib.sha256()
    for f_ in sorted(os.listdir(rel(d))):
        if f_.endswith(suf): h.update((f_ + ":" + sha(os.path.join(d, f_)) + "\n").encode())
    return h.hexdigest()
PIN_OK = True; PIN_SEEN = {}
for p_, h in PINS.items():
    got = sha(p_); PIN_SEEN[p_] = got; ok = got == h; PIN_OK &= ok
    P(f"pin {p_}: {got[:16]} {'OK' if ok else 'MISMATCH (expected ' + h[:16] + ')'}")
for (d, suf), h in DIR_PINS.items():
    got = dsha(d, suf); PIN_SEEN[f"{d}/*{suf}"] = got; ok = got == h; PIN_OK &= ok
    P(f"pin {d}/*{suf}: {got[:16]} {'OK' if ok else 'MISMATCH (expected ' + h[:16] + ')'}")
if not PIN_OK: P("A PIN DOES NOT MATCH: stop (NOT READY)")

# ------------------------------------------------------------------ constants of the lane
FOOT = ("canonical", "alt")
LINE = 0.0660                                   # gate G10a / criteria section 1; K0 checks it against PD1's own text
HARD = {"canonical": 2.2443e-26, "alt": 2.9817e-26}          # criteria section 2 (the hard lines, = CQ1's T_line)
READINGS = ("T_A", "T_P", "T_x3", "T_x10")
G_SI, MSUN = 6.6743e-11, 1.98892e30                           # PD1's own G and M_sun (checked against its namespace)

# ------------------------------------------------------------------ K4: TSS1's map, read by key, printed before any SPARC number
TJ = json.load(open(rel("closure_2026_12_08/TSS1_smooth_tidal_screen/tss1_grade.json")))
CQ1J = json.load(open(rel("cq_lanes_2026_11_04/CQ1_screening_window/cq1.json")))
def parse_key(k):
    f_, n_, t_ = k.split("|"); return f_, float(n_), float(t_)
MAP = {}
for k, r in TJ["rows"].items():
    f_, n_, t_ = parse_key(k); MAP[k] = dict(r, f=f_, n=n_, Tstar=t_, key=k)
def rows_of(f, n): return sorted([r for r in MAP.values() if r["f"] == f and r["n"] == n], key=lambda r: (r["Tstar"], r["tag"]))
def edge_of(f, n): return TJ["words"][f]["per_n"][(f"{n:g}")]["cassini_edge"]
K4 = dict(ok=True, footings={})
P("\n== K4: TSS1's map (tss1_grade.json pinned above), read by key 'footing|n|Tstar'")
POINTS = {}; WINDOW = {}; INBAND = {}
for f in FOOT:
    edge = edge_of(f, 0.5); rs = rows_of(f, 0.5)
    pts = [r for r in rs if HARD[f] * (1 - 1e-4) <= r["Tstar"] <= edge * (1 + 1e-12)]
    has_hard = any(abs(r["Tstar"] / HARD[f] - 1) < 1e-4 for r in pts); has_edge = any(r["tag"] == "cassini_edge" and abs(r["Tstar"] / edge - 1) < 1e-12 for r in pts)
    t_line = CQ1J["G6"]["smallest"][f]["T_line"]
    win = [r for r in pts if r["bins_ok"] and r["cas_ok"] and r["pl_ok"]]; inb = [r for r in win if r["in_band"]]
    POINTS[f], WINDOW[f], INBAND[f] = pts, win, inb
    ok = has_hard and has_edge and len(win) > 0 and abs(t_line / HARD[f] - 1) < 1e-4
    K4["ok"] &= ok
    K4["footings"][f] = dict(cassini_edge=edge, hard_line=HARD[f], cq1_T_line=t_line, n_graded=len(pts), window=[r["key"] for r in win], in_band=[r["key"] for r in inb],
                             has_hard=has_hard, has_edge=has_edge, ok=ok)
    P(f"[{f}] n 0.5: hard line {HARD[f]:.4e} (CQ1 T_line {t_line:.5e}); Cassini (Hees) edge {edge:.5e}; graded points {len(pts)}; window {len(win)}; in band {len(inb)}")
    for r in pts:
        fl = ("WINDOW" if r in win else "not window") + (" IN BAND" if r in inb else "")
        P(f"   T* {r['Tstar']:.5e} [{r['tag']}]: chi2 {r['chi2']:.3f} p {r['p']:.3g} | bins_ok {r['bins_ok']} cas_ok {r['cas_ok']} pl_ok {r['pl_ok']} in_band {r['in_band']} | "
          f"hees {r['hees']:.3g} park {r['park']:.3g} (park_ok {r['park_ok']}) | gamma {r['gamma'] if r['gamma'] is None else round(r['gamma'], 4)} -> {fl}")
    P(f"[{f}] WINDOW POINTS: " + ", ".join(f"{r['Tstar']:.4e}" for r in win))
    P(f"[{f}] IN-BAND POINTS: " + (", ".join(f"{r['Tstar']:.4e}" for r in inb) or "none"))
P(f"K4 -> {'PASS' if K4['ok'] else 'FAIL'}")
def info_rows(f):
    out = []
    e1 = edge_of(f, 1.0)
    out += [dict(r, info="n 1 grid 1e-26 to the Cassini edge") for r in rows_of(f, 1.0) if 1e-26 * (1 - 1e-9) <= r["Tstar"] <= e1 * (1 + 1e-12)]
    for n_ in (0.25, 0.35):
        rs = rows_of(f, n_); b = min(rs, key=lambda r: r["chi2"]); out.append(dict(b, info=f"n {n_:g} least chi2 row of the map"))
    return out

# ------------------------------------------------------------------ PD1's P2, exec'd from its pinned source text
NS = None
def load_pd1():
    global NS
    path = rel(f"{PD1D}/pd1.py"); src = open(path).read()
    pre = src[:src.index("# ---------------- gates")]
    body = src[src.index("def sparc("):src.index("def cl_points(")]
    NS = {"__file__": path, "__name__": "pd1_lib"}
    a_ = sys.argv; sys.argv = [path]
    try:
        with contextlib.redirect_stdout(io.StringIO()): exec(compile(pre, "pd1_prefix", "exec"), NS)
    finally:
        sys.argv = a_
    subs = [("def sparc(", "def sparc_S("),
            ("ge = np.where(inside, glaw(g, a0), gout) + (", "ge_law = np.where(inside, glaw(g, a0), gout); g_left = ("),
            ("lgp = np.log10(np.maximum(ge, 1e-300)) + Tf;", "lgp = HOOK_LGP(q, g, ge_law, g_left, Tf, Mbs);"),
            ("k = int(np.argmin(wr2 / np.maximum(ws, 1e-300)));", "k = HOOK_K(q, wr2, ws);"),
            ("rows.append((wr2[k], wr[k], ws[k], rt / KPC, float(Rm[-1] / KPC)))", "rows.append((wr2[k], wr[k], ws[k], rt / KPC, float(Rm[-1] / KPC))); HOOK_ROW(q, k, wr2[k], wr[k], ws[k], Mbs)")]
    mod = body
    for a, b in subs:
        c = mod.count(a)
        if c != 1: raise SystemExit(f"substitution '{a[:40]}' occurs {c} times in PD1's sparc text: stop")
        mod = mod.replace(a, b)
    NS.update(HOOK_LGP=hook_lgp, HOOK_K=hook_k, HOOK_ROW=hook_row)
    exec(compile(body, "pd1_sparc_original", "exec"), NS)
    exec(compile(mod, "pd1_sparc_screened", "exec"), NS)
    assert NS["G"] == G_SI and NS["MS"] == MSUN
    return dict(sparc_text_sha=hashlib.sha256(body.encode()).hexdigest(), prefix_sha=hashlib.sha256(pre.encode()).hexdigest(), substitutions=[a for a, _ in subs])

# ------------------------------------------------------------------ the screen and the hooks
CFG = dict(S=None, fixk=None, rows=None, Slast=None)
def tide(q, g, Mbs, reading):
    Rm = q["Rm"][:, None]
    if reading == "T_P": return np.broadcast_to(2.0 * G_SI * Mbs * MSUN / Rm ** 3, g.shape)
    TA = 2.0 * np.abs(g) / Rm                                   # 2 |V_bar^2| / R^2 = 2 g_N / R (SI, s^-2)
    return {"T_A": 1.0, "T_x3": 3.0, "T_x10": 10.0}[reading] * TA
def Sfun(T, n, Ts): return 1.0 / (1.0 + np.power(np.maximum(T, 0.0) / Ts, n))
def hook_lgp(q, g, ge_law, g_left, Tf, Mbs):
    spec = CFG["S"]
    if spec is None: S = np.ones_like(g)
    elif spec == 0: S = np.zeros_like(g)
    else:
        n, Ts, reading = spec; S = Sfun(tide(q, g, Mbs, reading), n, Ts)
    CFG["Slast"] = S
    gp = g + S * (ge_law * 10.0 ** Tf - g) + g_left * 10.0 ** Tf
    return np.log10(np.maximum(gp, 1e-300))
def hook_k(q, wr2, ws):
    if CFG["fixk"] is not None: return CFG["fixk"][q["name"]]
    return int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
def hook_row(q, k, wr2, wr, ws, Mbs):
    S = CFG["Slast"]; ok = q["OK"][:, k]
    CFG["rows"].append(dict(name=q["name"], k=int(k), U=float(NS["Q8"].UPS[k]), wr2=float(wr2), wr=float(wr), ws=float(ws), Mbs=float(Mbs),
                            S_sum=float(np.sum(S[ok, k])), S_n=int(ok.sum()), S_min=float(np.min(S[ok, k])) if ok.any() else 1.0))
TABS = {}
def run(f, spec, fixk):
    """One PD1 P2 SPARC evaluation (trunc=True, PD1's z 0 share table): spec None (S = 1), 0 (S = 0), or (n, T*, reading)."""
    CFG.update(S=spec, fixk=fixk, rows=[])
    out = NS["sparc_S"](f, NS["A0"][f], TABS[f])
    out["rows"] = CFG["rows"]; CFG.update(S=None, fixk=None, rows=None, Slast=None)
    return out
def per_gal(rows): return {r["name"]: math.sqrt(r["wr2"] / r["ws"]) for r in rows}

def setup():
    info = load_pd1()
    P(f"\nPD1 prefix exec'd (sha {info['prefix_sha'][:16]}), sparc text exec'd as original and as screened (sha {info['sparc_text_sha'][:16]}); "
      f"{len(info['substitutions'])} substitutions, each found once")
    P(f"PD1 data: {len(NS['GALS'])} SPARC galaxies (QX8's loader), Upsilon grid {NS['Q8'].UPS[0]:.2f}-{NS['Q8'].UPS[-1]:.2f} ({len(NS['Q8'].UPS)} values), a0 "
      + ", ".join(f"{f} {NS['A0'][f]:.6e}" for f in FOOT))
    PJ = json.load(open(rel(f"{PD1D}/pd1.json")))
    tdev = {}
    for f in FOOT:
        t0 = time.time(); TABS[f] = NS["share_table"](NS["footing_bg"](f), NS["A0"][f], 0.0)
        st = PJ[f]["share_tables"]["z0.0"]; d = 0.0
        for a, b in zip(TABS[f], st):
            for kk in ("R_ms_Mpc", "R_trunc_kpc", "leftover_over_Mb", "share_over_Mb"):
                if b[kk]: d = max(d, abs(a[kk] / b[kk] - 1))
        tdev[f] = d
        P(f"[{f}] PD1 share table z 0 recomputed with PD1's code ({time.time() - t0:.0f} s); max rel dev from pd1.json's stored table {d:.1e}")
    return info, PJ, tdev

# ------------------------------------------------------------------ stage 1
def stage1():
    RES = dict(lane="SGS1", mode="stage1", pins=PIN_SEEN, pins_ok=PIN_OK, K4=K4)
    if not PIN_OK:
        RES.update(ready=False, status="NOT READY (pin)"); return RES
    info, PJ, tdev = setup(); RES["pd1_exec"] = info; RES["share_table_dev"] = tdev
    # K3a: the law's nu
    P("\n== K3a: the law's nu at five y = g_N / a0 (record: nu = 1/2 + sqrt(1/4 + 1/y))")
    k3a = 0.0; rowsk3 = []
    for y in (0.01, 0.1, 1.0, 10.0, 100.0):
        rec = 0.5 + math.sqrt(0.25 + 1.0 / y); a0 = NS["A0"]["canonical"]
        pd1 = float(NS["glaw"](y * a0, a0)) / (y * a0); qx8 = float(NS["Q8"].nu(np.array(y)))
        d = max(abs(pd1 / rec - 1), abs(qx8 / rec - 1)); k3a = max(k3a, d); rowsk3.append(dict(y=y, record=rec, pd1_glaw_over_gN=pd1, qx8_nu=qx8))
        P(f"   y {y:g}: record {rec:.12f}  PD1 glaw/g_N {pd1:.12f}  QX8 nu {qx8:.12f}")
    k3a_ok = k3a <= 1e-12
    P(f"K3a max rel diff {k3a:.1e} (line 1e-12) -> {'PASS' if k3a_ok else 'FAIL'}. PD1's P2 evaluates the law algebraically (glaw = g_N nu) times QX8's exact-field factor 10^T; S multiplies glaw*10^T - g_N")
    # K0
    P("\n== K0: S = 1 reproduces PD1 P2's stored rms; the line read from PD1's own text")
    txt = open(rel(f"{PD1D}/pd1.out")).read(); rtxt = open(rel(f"{PD1D}/RESULT.md")).read()
    m = re.search(r"\[canonical\] P2 SPARC PASS: rms (0\.\d+) \(line (0\.\d+)\)", txt); ma = re.search(r"\[alt\] P2 SPARC PASS: rms (0\.\d+) \(line (0\.\d+)\)", txt)
    mr = re.search(r"P2 SPARC \| PASS: rms (0\.\d+) \(line (0\.\d+)\)", rtxt)
    line_txt = float(m.group(2)); line_res = float(mr.group(2)); line_alt_pd1 = float(ma.group(2))
    STORED = {"canonical": float(m.group(1)), "alt": float(ma.group(1))}
    k0 = dict(line_pd1_out_canonical=line_txt, line_RESULT_md=line_res, line_pd1_out_alt=line_alt_pd1, footings={})
    k0_ok = abs(line_txt - LINE) < 1e-12 and abs(line_res - LINE) < 1e-12
    P(f"   line in pd1.out [canonical] {line_txt:.4f}, in RESULT.md {line_res:.4f} -> lane line {LINE:.4f}; PD1's own alt line was {line_alt_pd1:.4f} (L0 + 0.010; information)")
    BASE = {}; FIXK = {}
    for f in FOOT:
        t0 = time.time(); u = run(f, None, None); t1 = time.time() - t0
        CFG.update(S=None, fixk=None, rows=[]); orig = NS["sparc"](f, NS["A0"][f], TABS[f]); CFG.update(rows=None)
        js = PJ[f]["P2_SPARC"]["all"]["rms"]
        d_stored = abs(u["all"]["rms"] - STORED[f]); d_json = abs(u["all"]["rms"] - js); d_orig = abs(u["all"]["rms"] - orig["all"]["rms"])
        ok = d_stored <= 1e-4 and d_json <= 1e-9 and d_orig <= 1e-12
        k0_ok &= ok; BASE[f] = u; FIXK[f] = {r["name"]: r["k"] for r in u["rows"]}
        k0["footings"][f] = dict(rms=u["all"]["rms"], mean=u["all"]["mean"], massive=u["massive"], stored_text=STORED[f], stored_json=js, original_exec=orig["all"]["rms"],
                                 d_text=d_stored, d_json=d_json, d_original=d_orig, frac_trunc=u["frac_truncated_inside_Rlast"], seconds_per_eval=t1, ok=ok)
        P(f"[{f}] S = 1: rms {u['all']['rms']:.8f} (mean {u['all']['mean']:+.4f}; massive {u['massive']['rms']:.4f}); PD1 text {STORED[f]:.4f} (|d| {d_stored:.1e}, line 1e-4); "
          f"pd1.json {js:.8f} (|d| {d_json:.1e}); PD1's own sparc exec'd unmodified {orig['all']['rms']:.8f} (|d| {d_orig:.1e}); truncated inside R_last {100 * u['frac_truncated_inside_Rlast']:.0f} %; "
          f"{t1:.1f} s per evaluation -> {'PASS' if ok else 'FAIL'}")
    P(f"K0 -> {'PASS' if k0_ok else 'FAIL'}")
    # K1, K2
    P("\n== K1: S = 0 (Newton plus PD1's leftover dust) must fail the line;  K2: planted strong screen n 0.5, T* 1e-31 (T_A) must fail the line")
    k1 = {}; k2 = {}; k1_ok = k2_ok = True
    for f in FOOT:
        a = run(f, 0, FIXK[f]); b = run(f, 0, None)
        k1[f] = dict(primary=a["all"]["rms"], refit=b["all"]["rms"], fails=bool(a["all"]["rms"] > LINE)); k1_ok &= k1[f]["fails"]
        P(f"[{f}] K1 S = 0: rms {a['all']['rms']:.4f} (no refit) / {b['all']['rms']:.4f} (Upsilon refit); line {LINE:.4f} -> {'FAILS THE LINE (PASS)' if k1[f]['fails'] else 'HOLDS (K1 FAIL)'}")
        a = run(f, (0.5, 1e-31, "T_A"), FIXK[f]); b = run(f, (0.5, 1e-31, "T_A"), None)
        ms = sum(r["S_sum"] for r in a["rows"]) / sum(r["S_n"] for r in a["rows"])
        k2[f] = dict(primary=a["all"]["rms"], refit=b["all"]["rms"], mean_S=ms, fails=bool(a["all"]["rms"] > LINE)); k2_ok &= k2[f]["fails"]
        P(f"[{f}] K2 n 0.5, T* 1e-31: rms {a['all']['rms']:.4f} (no refit) / {b['all']['rms']:.4f} (refit); mean S {ms:.3f} -> {'FAILS THE LINE (PASS)' if k2[f]['fails'] else 'HOLDS (K2 FAIL)'}")
    P(f"K1 -> {'PASS' if k1_ok else 'FAIL'};  K2 -> {'PASS' if k2_ok else 'FAIL'}")
    # K3b: UGC 4483's tides
    P("\n== K3b: UGC 4483's tide readings (at its unscreened fitted Upsilon) beside TSS1's point-mass T_line (CQ1: 2 G M_b / (0.1 r_M)^3)")
    k3b = {}
    qi = [i for i, q in enumerate(NS["GALS"]) if q["name"] == "UGC04483"][0]; q = NS["GALS"][qi]
    VB2 = np.sign(q["Vgas"]) * q["Vgas"] ** 2 + 0.5 * q["Vdisk"] ** 2 + 0.7 * q["Vbul"] ** 2
    Mbs = max(float(np.max(np.clip(VB2 * q["R"] / NS["G_KPC"], 0, None))), 1e3)
    for f in FOOT:
        k = FIXK[f]["UGC04483"]; g = q["GB"]; rM = CQ1J["G6"]["smallest"][f]["rM_pc"] / 1e3
        TA = tide(q, g, Mbs, "T_A")[:, k]; TP = tide(q, g, Mbs, "T_P")[:, k]
        k3b[f] = dict(U=float(NS["Q8"].UPS[k]), Mb_grader_Msun=Mbs, Mb_CQ1=CQ1J["G6"]["smallest"][f]["Mb"], T_line=CQ1J["G6"]["smallest"][f]["T_line"],
                      R_kpc=q["R"].tolist(), R_over_rM=(q["R"] / rM).tolist(), T_A=TA.tolist(), T_P=TP.tolist())
        P(f"[{f}] UGC04483: fitted Upsilon {NS['Q8'].UPS[k]:.2f}; grader M_b (PD1, Upsilon 0.5) {Mbs:.4e} Msun (CQ1 {k3b[f]['Mb_CQ1']:.4e}); T_line {k3b[f]['T_line']:.4e} s^-2 at 0.1 r_M = {0.1 * rM * 1e3:.1f} pc")
        for R_, x_, a_, p_ in zip(q["R"], q["R"] / rM, TA, TP):
            P(f"     R {R_:.3f} kpc ({x_:.2f} r_M): T_A {a_:.4e}  T_P {p_:.4e}  (T_A / T_line {a_ / k3b[f]['T_line']:.2e})")
    k3_ok = k3a_ok
    P(f"K3 -> {'PASS' if k3_ok else 'FAIL'} (the nu check is the line; the tide rows are printed)")
    # KR
    pk = peak_gb(); kr_ok = (_nc is not None and _nc >= 15) and pk < 3.5 and os.environ["OMP_NUM_THREADS"] == "1"
    P(f"\nKR: niceness {_nc}, one thread, peak RSS {pk:.2f} GB (line 3.5) -> {'PASS' if kr_ok else 'FAIL'}")
    ready = bool(PIN_OK and K4["ok"] and k0_ok and k1_ok and k2_ok and k3_ok and kr_ok)
    RES.update(K0=dict(k0, ok=k0_ok), K1=dict(k1, ok=k1_ok), K2=dict(k2, ok=k2_ok), K3=dict(nu=rowsk3, max_rel=k3a, ugc4483=k3b, ok=k3_ok), KR=dict(nice=_nc, peak_gb=pk, ok=kr_ok),
               ready=ready, status="READY" if ready else "NOT READY")
    P(f"\nSTAGE 1 (K0-K4, KR): {'READY' if ready else 'NOT READY'}  (MUTATE is a separate run: sgs1_stage1_MUTATE.*)")
    return RES

def stage1_mutate():
    RES = dict(lane="SGS1", mode="stage1 --mutate", pins=PIN_SEEN, pins_ok=PIN_OK, K4=K4)
    if not PIN_OK:
        RES.update(bites=False); return RES
    setup(); out = {}; allb = True
    P("\n== MUTATE: T* / 1e4 at each footing's least-chi2 window point (T_A, no refit); only the difference is printed")
    for f in FOOT:
        w = min(WINDOW[f], key=lambda r: r["chi2"]); u = run(f, None, None); fixk = {r["name"]: r["k"] for r in u["rows"]}
        a = run(f, (0.5, w["Tstar"], "T_A"), fixk)["all"]["rms"]; b = run(f, (0.5, w["Tstar"] / 1e4, "T_A"), fixk)["all"]["rms"]
        d = abs(b - a); bites = d >= 0.005; allb &= bites
        out[f] = dict(point=w["key"], chi2=w["chi2"], abs_delta_rms=d, bites=bites)
        P(f"[{f}] least-chi2 window point T* {w['Tstar']:.4e} (chi2 {w['chi2']:.2f}): |rms(T*/1e4) - rms(T*)| = {d:.4f} dex (line >= 0.005) -> {'BITES' if bites else 'DOES NOT BITE'}")
        del a, b
    pk = peak_gb()
    RES.update(MUTATE=out, bites=bool(allb), peak_gb=pk)
    P(f"MUTATE -> {'BITES on both footings' if allb else 'DOES NOT BITE'}; peak RSS {pk:.2f} GB")
    return RES

# ------------------------------------------------------------------ stage 2 (graded run; also the dry run on the planted point)
CAT = {"all": "SPARC'S GRADER HOLDS AT EVERY WINDOW POINT", "part": "SPARC'S GRADER HOLDS ON PART OF THE WINDOW", "none": "SPARC'S GRADER FAILS AT EVERY WINDOW POINT"}
def word_of(holds):
    """holds: list of (T*, bool) over the window points."""
    if not holds: return "none", CAT["none"] + " (no window point)", None
    h = [t for t, b in holds if b]
    if len(h) == len(holds): return "all", CAT["all"], (min(h), max(h))
    if not h: return "none", CAT["none"], None
    return "part", CAT["part"] + f" (holds at T* {', '.join(f'{t:.4e}' for t in sorted(h))}; range {min(h):.4e} - {max(h):.4e})", (min(h), max(h))
def grade_point(f, r, fixk, base_pg, mass_order):
    n, Ts = r["n"], r["Tstar"]; o = dict(key=r["key"], n=n, Tstar=Ts, tag=r["tag"], tss1={k: r.get(k) for k in ("chi2", "p", "hees", "park", "gamma", "in_band", "bins_ok", "cas_ok", "pl_ok", "park_ok")}, readings={})
    for rd in READINGS:
        a = run(f, (n, Ts, rd), fixk); b = run(f, (n, Ts, rd), None)
        e = dict(rms=a["all"]["rms"], mean=a["all"]["mean"], massive_rms=a["massive"]["rms"], refit_rms=b["all"]["rms"], refit_mean=b["all"]["mean"], holds=bool(a["all"]["rms"] <= LINE))
        if rd == "T_A":
            pg = per_gal(a["rows"]); dd = {k: pg[k] - base_pg[k] for k in pg}; kmax = max(dd, key=lambda k: abs(dd[k]))
            sm = {x["name"]: x for x in a["rows"]}
            e.update(max_gal_change=dict(name=kmax, d_rms=dd[kmax]), mean_S_all=sum(x["S_sum"] for x in a["rows"]) / sum(x["S_n"] for x in a["rows"]),
                     mean_S_10_smallest=sum(sm[k]["S_sum"] for k in mass_order[:10]) / sum(sm[k]["S_n"] for k in mass_order[:10]),
                     min_S=min(x["S_min"] for x in a["rows"]), ten_smallest=mass_order[:10])
        o["readings"][rd] = e
    return o
def fmt_point(f, o, base):
    A = o["readings"]["T_A"]; t = o["tss1"]
    s = (f"   T* {o['Tstar']:.4e} [{o['tag']}] T_A: rms {A['rms']:.5f} (unscreened {base:.5f}; refit {A['refit_rms']:.5f}) {'HOLDS' if A['holds'] else 'FAILS'}; "
         f"largest per-galaxy change {A['max_gal_change']['d_rms']:+.4f} ({A['max_gal_change']['name']}); mean S all {A['mean_S_all']:.4f}, ten smallest {A['mean_S_10_smallest']:.4f}, min S {A['min_S']:.3f}\n"
         f"      T_P {o['readings']['T_P']['rms']:.5f} ({o['readings']['T_P']['refit_rms']:.5f}) | T_x3 {o['readings']['T_x3']['rms']:.5f} ({o['readings']['T_x3']['refit_rms']:.5f}) | "
         f"T_x10 {o['readings']['T_x10']['rms']:.5f} ({o['readings']['T_x10']['refit_rms']:.5f})\n"
         f"      TSS1: chi2 {t['chi2']:.3f} p {t['p']:.3g} hees {t['hees']:.3g} park {t['park']:.3g} (park_ok {t['park_ok']}) gamma {t['gamma'] if t['gamma'] is None else round(t['gamma'], 4)} in_band {t['in_band']}")
    return s
def stage2(dry=False):
    RES = dict(lane="SGS1", mode="dry" if dry else "stage2", pins=PIN_SEEN, pins_ok=PIN_OK, line=LINE)
    if not dry:
        try:
            s1 = json.load(open(os.path.join(HERE, "sgs1_stage1.json"))); s1m = json.load(open(os.path.join(HERE, "sgs1_stage1_MUTATE.json")))
        except (OSError, ValueError):
            sys.exit("stage2 refused: sgs1_stage1.json / sgs1_stage1_MUTATE.json missing or unreadable")
        if not (s1.get("ready") is True and s1.get("status") == "READY" and s1m.get("bites") is True):
            sys.exit(f"stage2 refused: stage 1 says {s1.get('status')}, MUTATE bites {s1m.get('bites')}")
    if not PIN_OK: sys.exit("stage2 refused: a pin does not match")
    setup()
    if dry:
        P("\n== DRY RUN: stage 2's code on the planted point n 0.5, T* 1e-31 only (no graded point is computed)")
        plant = lambda f, ib: dict(key=f"{f}|0.5|1e-31 (planted{', flagged in band' if ib else ''})", f=f, n=0.5, Tstar=1e-31, tag="planted", chi2=0.0, p=1.0, hees=0.0, park=0.0, gamma=None,
                                   in_band=ib, bins_ok=True, cas_ok=True, pl_ok=True, park_ok=True)
        pts = {f: [plant(f, True)] for f in FOOT}; win = pts; infos = {f: [plant(f, False)] for f in FOOT}
    else:
        pts = POINTS; win = WINDOW; infos = {f: info_rows(f) for f in FOOT}
    RES["footings"] = {}; lean = dict(line=66000, footings={})
    for f in FOOT:
        u = run(f, None, None); fixk = {r["name"]: r["k"] for r in u["rows"]}; base_pg = per_gal(u["rows"]); base = u["all"]["rms"]
        mass_order = [r["name"] for r in sorted(u["rows"], key=lambda r: r["Mbs"])]
        P(f"\n[{f}] unscreened (S = 1) rms {base:.5f}; Upsilon held at its unscreened per-galaxy fit in the primary reading; ten smallest by M_b: {', '.join(mass_order[:10])}")
        graded = []
        for r in pts[f]:
            o = grade_point(f, r, fixk, base_pg, mass_order); o["window"] = r in win[f]; o["in_band"] = bool(r["in_band"]) and o["window"]; graded.append(o)
            P(fmt_point(f, o, base) + f" | {'WINDOW' if o['window'] else 'not window'}{' IN BAND' if o['in_band'] else ''}")
        W_ = [o for o in graded if o["window"]]
        words = {rd: word_of([(o["Tstar"], o["readings"][rd]["holds"]) for o in W_]) for rd in READINGS}
        catA = words["T_A"][0]; breaks = [rd for rd in ("T_P", "T_x3") if words[rd][0] != catA]
        rob = "ROBUST" if not breaks else "FRAGILE (" + ", ".join(f"{rd}: {words[rd][1]}" for rd in breaks) + ")"
        inb_hold = [o for o in W_ if o["in_band"] and o["readings"]["T_A"]["holds"]]; out_hold = [o for o in W_ if not o["in_band"] and o["readings"]["T_A"]["holds"]]
        joined = "ALL LINES AND THE BAND MEET" if inb_hold else ("ALL LINES MEET, NOT THE BAND" if out_hold else "NO POINT MEETS ALL LINES")
        P(f"[{f}] WORD (T_A, no refit): {words['T_A'][1]}; {rob}")
        for rd in ("T_P", "T_x3", "T_x10"): P(f"[{f}]    on {rd}: {words[rd][1]}")
        P(f"[{f}] JOINED WORD: {joined}")
        P(f"[{f}] Park column at the window points: " + ", ".join(f"{o['Tstar']:.3e}: {o['tss1']['park']:.3g} ({'ok' if o['tss1']['park_ok'] else 'over'})" for o in W_))
        info = []
        P(f"[{f}] information rows (own lines, not in the word):")
        for r in infos[f]:
            o = grade_point(f, r, fixk, base_pg, mass_order); o["info"] = r.get("info", "planted"); info.append(o)
            P(f"   [{o['info']}] n {o['n']:g}" + fmt_point(f, o, base)[2:])
        lean["footings"][f] = {o["key"]: {rd: dict(primary=[int(math.floor(o["readings"][rd]["rms"] * 1e6)), int(math.ceil(o["readings"][rd]["rms"] * 1e6))],
                                                   refit=[int(math.floor(o["readings"][rd]["refit_rms"] * 1e6)), int(math.ceil(o["readings"][rd]["refit_rms"] * 1e6))]) for rd in READINGS}
                               | dict(window=o["window"], in_band=o["in_band"]) for o in graded}
        RES["footings"][f] = dict(unscreened_rms=base, points=graded, words={rd: dict(cat=w[0], word=w[1], range=w[2]) for rd, w in words.items()}, robust=rob, joined=joined, information=info,
                                  t_range=[min(o["Tstar"] for o in graded), max(o["Tstar"] for o in graded)] if graded else None)
    RES["lean_ints"] = lean
    RES["ext"] = "SKIPPED: TSS1's ext reading re-runs TWR1/CW1's wide-binary pipeline (not a small, safe call); not run"
    first = "SGS1 " + ("DRY (planted point only, no verdict): " if dry else "") + "; ".join(f"{f}: {RES['footings'][f]['joined']} ({RES['footings'][f]['words']['T_A']['cat']}, {RES['footings'][f]['robust'].split(' ')[0]})" for f in FOOT)
    RES["first_line"] = first
    P("\nFIRST LINE: " + first)
    P("ext (16 populations): skipped (TSS1's ext mode re-runs the wide-binary pipeline; not a small, safe call)")
    return RES

# ------------------------------------------------------------------ main
if MODE == "stage1": RES = stage1_mutate() if MUTATE else stage1()
else: RES = stage2(dry=(MODE == "dry"))
RES["wall_s"] = time.time() - T0; RES["peak_rss_gb"] = peak_gb()
P(f"wall {RES['wall_s']:.0f} s; peak RSS {RES['peak_rss_gb']:.2f} GB")
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=lambda x: bool(x) if isinstance(x, np.bool_) else (float(x) if isinstance(x, (np.floating, np.integer)) else str(x)))
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(L) + "\n")
