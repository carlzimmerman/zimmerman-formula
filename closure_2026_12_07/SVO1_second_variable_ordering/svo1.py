#!/usr/bin/env python3
"""SVO1: does ONE listed second variable order form B's class-level misses (one line across classes, T1) with the
same slope inside the classes (T2)?  Criteria: FROZEN_CRITERIA.md (committed alone before this script).

    python3 -I -B svo1.py   -> svo1.out, svo1.json (in this folder only)

CDT1's code (which executes UDP1's) and QX18's code are executed read-only up to their output stages; nothing they would
write is written.  Diagnostic only.  Footings never pooled."""
import os, sys, json, math, csv, hashlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
CDT1 = os.path.join(REPO, "closure_2026_11_19", "CDT1_charge_delivery_diffuse_systems", "cdt1.py")
QX18 = os.path.join(REPO, "closure_2026_11_06", "QX18_elliptical_gate", "qx18.py")
UDPT = os.path.join(REPO, "closure_2026_11_19", "UDP1_udg_population_host_field", "udp1_table.csv")
FOOTS = ("canonical", "alt"); SEED = 20261207; FLOOR = 0.05; LINE_T1 = 0.10; NBOOT = 500
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)

def run_prefix(path, marker):
    src = open(path).read(); cut = src.index(marker)
    ns = {"__file__": path, "__name__": "svo1_exec"}
    saved = sys.argv; sys.argv = [path]
    try: exec(compile(src[:cut], path, "exec"), ns)
    finally: sys.argv = saved
    return ns

# ---------------------------------------------------------------- D and U from CDT1 / UDP1
C = run_prefix(CDT1, "# ---------------------------------------------------------------- U320")
assert not C["MUT"]
ROWS, rowgeom, RESC, G, MSUN, KPC, A0 = C["ROWS"], C["rowgeom"], C["RES"], C["G"], C["MSUN"], C["KPC"], C["A0"]
SB = {t["name"]: float(t["s_B"]) for t in csv.DictReader(open(UDPT))}
HUDCLS, AGC, SPCLS = "R2 ALFALFA HUDs (W50, statistical i)", "AGC 114905", "R5 SPARC control"

def build_DU(f):
    a0 = A0[f]; D, U = [], []
    for r in ROWS:
        if not (r["cls"] in (HUDCLS, SPCLS) or r["name"] == AGC): continue
        x = RESC[f][r["name"]]; pts, (Mb, Ms) = rowgeom(r, f)
        R = np.array([p[0] for p in pts]); gN = np.array([p[1] for p in pts]); go = np.array([p[3] for p in pts])
        V = np.sqrt(go * R) / 1e3
        X1 = float(np.mean(np.log10(V))) + (0.5 * x["shift"] if r["kind"] == "hud" else 0.0)
        row = dict(name=r["name"], r=x["R0"], r_law=x["LAW"], s=max(SB[r["name"]], FLOOR),
                   X1=X1, X2=math.log10(float(np.mean(gN)) / a0), X3=math.log10(float(np.mean(R)) / KPC),
                   X4=math.log10(Mb), X5=1 - Ms / Mb, X6=0.0)
        (D if r["cls"] == SPCLS else U).append(row)
    return D, U

# ---------------------------------------------------------------- E from QX18
Q = run_prefix(QX18, "RES = dict(")
GAL, offsets, QA0, QG, QMS, QKPC, RADII = Q["GAL"], Q["offsets"], Q["A0"], Q["G"], Q["MS"], Q["KPC"], Q["RADII"]
def build_E(f):
    a0 = QA0[f]; per, _ = offsets(a0, "uk"); sd = float(np.std(per, ddof=1)); E = []
    for g, d in zip(GAL, per):
        rs = [m * g["Re"] for m in RADII]
        X1 = float(np.mean([math.log10(math.sqrt(QG * g["Mobs"](rk) * QMS / (rk * QKPC)) / 1e3) for rk in rs]))
        X2 = float(np.mean([math.log10(QG * g["Mstar"](rk, g["uk"]) * QMS / (rk * QKPC) ** 2 / a0) for rk in rs]))
        E.append(dict(name=g["name"], r=d, r_law=d, s=max(sd, FLOOR), X1=X1, X2=X2,
                      X3=math.log10(4 * g["Re"]), X4=math.log10(g["uk"] * g["LK"]), X5=0.0, X6=1.0))
    return E, per

# ---------------------------------------------------------------- statistics
def wls(x, y, w):
    W = np.sum(w); xm = np.sum(w * x) / W; ym = np.sum(w * y) / W; Sxx = np.sum(w * (x - xm) ** 2)
    b = np.sum(w * (x - xm) * (y - ym)) / Sxx if Sxx > 0 else float("nan")
    return ym - b * xm, b, Sxx

def t1_fit(cls, var, key):
    x = np.concatenate([[p[var] for p in cls[k]] for k in cls]); y = np.concatenate([[p[key] for p in cls[k]] for k in cls])
    w = np.concatenate([np.array([1 / p["s"] ** 2 for p in cls[k]]) / sum(1 / p["s"] ** 2 for p in cls[k]) for k in cls])
    a, b, _ = wls(x, y, w)
    means = {}
    for k in cls:
        xs = np.array([p[var] for p in cls[k]]); ys = np.array([p[key] for p in cls[k]]); ws = np.array([1 / p["s"] ** 2 for p in cls[k]])
        means[k] = float(np.sum(ws * (ys - a - b * xs)) / np.sum(ws))
    return a, b, means

def boot_beta(cls, var, key):
    rng = np.random.default_rng(SEED); bs = []
    for _ in range(NBOOT):
        cb = {k: [cls[k][i] for i in rng.integers(0, len(cls[k]), len(cls[k]))] for k in cls}
        b = t1_fit(cb, var, key)[1]
        if math.isfinite(b): bs.append(b)
    return float(np.std(bs, ddof=1))

def within(pts, var, key):
    x = np.array([p[var] for p in pts]); y = np.array([p[key] for p in pts]); s = np.array([p["s"] for p in pts]); w = 1 / s ** 2
    n = len(pts); rng_ = float(x.max() - x.min()) if n else 0.0
    if n < 3 or rng_ == 0: return dict(n=n, range=rng_, b=float("nan"), s=float("nan"))
    a, b, Sxx = wls(x, y, w); chi2 = float(np.sum(w * (y - a - b * x) ** 2)); dof = n - 2
    sk = math.sqrt(1 / Sxx) * max(1.0, math.sqrt(chi2 / dof))
    return dict(n=n, range=rng_, b=float(b), s=float(sk))

def score(cls, var, key="r", t2=True):
    a, b, means = t1_fit(cls, var, key); sb = boot_beta(cls, var, key)
    T1 = all(abs(m) <= LINE_T1 for m in means.values())
    rmin = 0.3 if var == "X5" else 0.5
    wc = {}; powered = {}; powered_d1 = {}
    for k in cls:
        w = within(cls[k], var, key); wc[k] = w
        pw = t2 and w["n"] >= 8 and w["range"] >= rmin and math.isfinite(w["s"]) and w["s"] <= abs(b) / 2
        w["power"] = bool(pw)
        if pw:
            w["agree"] = bool(abs(w["b"] - b) <= 2 * w["s"]); powered[k] = w["agree"]
            w["agree_d1"] = bool(abs(w["b"] - b) <= 2 * math.hypot(w["s"], sb)); powered_d1[k] = w["agree_d1"]   # DEPARTURES D1
    def wordof(pwd):
        if not t2: return "T1 PASSES (no T2)" if T1 else "FAILS (T1)"
        if not T1: return "FAILS (T1)"
        if not wc["D"]["power"]: return "NOT EVALUABLE (D lacks T2 power)"
        if all(pwd.values()): return "PASSES"
        return "FAILS (T2: " + ", ".join(k for k, v in pwd.items() if not v) + ")"
    return dict(alpha=float(a), beta=float(b), sigma_beta=sb, T1=T1, class_means=means, within=wc, word=wordof(powered), word_d1=wordof(powered_d1))

def matched(cls, key="r"):
    out = {}; ks = list(cls)
    for i in range(len(ks)):
        for j in range(i + 1, len(ks)):
            A, B = cls[ks[i]], cls[ks[j]]
            xa = np.array([p["X2"] for p in A]); xb = np.array([p["X2"] for p in B])
            mA = [p for p in A if np.any(np.abs(xb - p["X2"]) <= 0.2)]; mB = [p for p in B if np.any(np.abs(xa - p["X2"]) <= 0.2)]
            if not mA or not mB: out[f"{ks[i]}-{ks[j]}"] = dict(word="NO OVERLAP", nA=len(mA), nB=len(mB)); continue
            def ms(pp):
                y = np.array([p[key] for p in pp]); w = 1 / np.array([p["s"] for p in pp]) ** 2
                m = float(np.sum(w * y) / np.sum(w)); e = math.sqrt(1 / np.sum(w))
                if len(pp) > 1: e = max(e, float(np.std(y, ddof=1)) / math.sqrt(len(pp)))
                return m, e
            (ma, ea), (mb, eb) = ms(mA), ms(mB); d = ma - mb; sg = math.hypot(ea, eb)
            out[f"{ks[i]}-{ks[j]}"] = dict(nA=len(mA), nB=len(mB), mean_A=ma, mean_B=mb, diff=d, sigma=sg,
                                           different=bool(abs(d) > 0.10 and abs(d) >= 2 * sg))
    return out

# ---------------------------------------------------------------- run
VARS = ("X1", "X2", "X3", "X4", "X5", "X6")
VNAME = dict(X1="log V", X2="log g_N/a0", X3="log size", X4="log M_b", X5="gas fraction", X6="hot/cold", DECOY="decoy hash")
def decoy(n): return int(hashlib.sha256(n.encode()).hexdigest()[:8], 16) / 16 ** 8
RES = dict(criteria="FROZEN_CRITERIA.md (52b0c9c827)", departures="DEPARTURES.md D1 (d1c651dfbd)", foot={})
P("SVO1: one second variable across D (SPARC control), U (HUDs + AGC 114905), E (7 X-ray ellipticals); C (clusters) "
  "NOT EVALUABLE as frozen (G13a grades a stacked Z). Diagnostic. Footings never pooled.")
for f in FOOTS:
    D, U = build_DU(f); E, eper = build_E(f)
    cls = {"D": D, "U": U, "E": E}
    P(f"\n================ [{f}] a0 = {A0[f]:.4e} (QX18 {QA0[f]:.4e}) ================")
    # reproduction gate
    hud = [p["r"] for p in U if p["name"] != AGC]; agc = [p["r"] for p in U if p["name"] == AGC][0]
    tgt = {"canonical": dict(D=-0.003, HUD=-0.65, AGC=-0.73, E=0.210), "alt": dict(D=-0.040, HUD=-0.686, AGC=-0.765, E=0.189)}[f]
    got = dict(D=float(np.median([p["r"] for p in D])), HUD=float(np.median(hud)), AGC=agc, E=float(np.mean(eper)))
    rep = {k: dict(target=tgt[k], got=got[k], ok=bool(abs(got[k] - tgt[k]) <= 0.02)) for k in tgt}
    for k, v in rep.items(): P(f"  reproduction {k:4s}: {v['got']:+.4f} vs {v['target']:+.3f} -> {'OK' if v['ok'] else 'NOT EVALUABLE'}")
    ev = dict(D=rep["D"]["ok"], U=rep["HUD"]["ok"] and rep["AGC"]["ok"], E=rep["E"]["ok"])
    r0law = {k: float(max(abs(p["r"] - p["r_law"]) for p in cls[k])) for k in cls}
    P(f"  max |R0 - LAW| per class: " + ", ".join(f"{k} {v:.2e}" for k, v in r0law.items()))
    cls = {k: v for k, v in cls.items() if ev[k]}
    P(f"  n per class: " + ", ".join(f"{k} {len(v)}" for k, v in cls.items()) + "; evaluable: " + ", ".join(k for k in cls))
    FR = dict(reproduction=rep, evaluable=list(cls), r0_minus_law=r0law, vars={}, law_only={})
    enough = "D" in cls and len(cls) >= 3
    for key, store in (("r", FR["vars"]), ("r_law", FR["law_only"])):
        P(f"  --- {'form B r' if key == 'r' else 'law-only r (second table)'} ---")
        P(f"  {'var':16s} {'beta':>7s} {'sd':>6s} | T1 class means " + " ".join(f"{k:>7s}" for k in cls) + " | within-class b +- s (n, range, power)")
        for v in VARS:
            if not enough: store[v] = dict(word="NOT EVALUABLE (classes)"); continue
            s = score(cls, v, key, t2=(v != "X6")); store[v] = s
            wtxt = "; ".join(f"{k} {w['b']:+.3f}+-{w['s']:.3f} ({w['n']}, {w['range']:.2f}, {'P' if w['power'] else '-'}{('/ok' if w.get('agree') else '/NO') if w['power'] else ''})"
                             for k, w in s["within"].items())
            P(f"  {v} {VNAME[v]:12s} {s['beta']:+7.3f} {s['sigma_beta']:6.3f} | {'PASS' if s['T1'] else 'FAIL'} " +
              " ".join(f"{s['class_means'][k]:+7.3f}" for k in cls) + f" | {wtxt} => {s['word']}")
    # matched-input row
    M = matched(cls); FR["matched"] = M
    mw = "SAME INPUT, DIFFERENT MISS" if any(m.get("different") for m in M.values()) else "NOT SHOWN"
    for k, m in M.items():
        if "diff" in m: P(f"  matched X2 +-0.2 {k}: n {m['nA']}/{m['nB']}, {m['mean_A']:+.3f} vs {m['mean_B']:+.3f}, diff {m['diff']:+.3f} +- {m['sigma']:.3f}"
                          f"{'  DIFFERENT' if m['different'] else ''}")
        else: P(f"  matched X2 +-0.2 {k}: NO OVERLAP (n {m['nA']}/{m['nB']})")
    P(f"  matched-input word: {mw}"); FR["matched_word"] = mw
    # controls
    ctrl = {}
    if enough:
        cd = {k: [dict(p, DECOY=decoy(p["name"])) for p in v] for k, v in cls.items()}
        sd_ = score(cd, "DECOY"); ctrl["decoy"] = dict(word=sd_["word"], ok=sd_["word"] != "PASSES", word_d1=sd_["word_d1"], ok_d1=sd_["word_d1"] != "PASSES", class_means=sd_["class_means"])
        rng = np.random.default_rng(SEED); sh = {}
        for v in VARS[:5]:
            cs = {}
            for k, pts in cls.items():
                xs = [p[v] for p in pts]; rng.shuffle(xs); cs[k] = [dict(p, **{v: x}) for p, x in zip(pts, xs)]
            ss = score(cs, v); sh[v] = dict(word=ss["word"], ok=ss["word"] != "PASSES", word_d1=ss["word_d1"], ok_d1=ss["word_d1"] != "PASSES")
        ctrl["shuffle"] = sh
        rng = np.random.default_rng(SEED)
        cm = {k: [dict(p, MOCK=0.30 * p["X4"] + rng.normal(0, p["s"])) for p in v] for k, v in cls.items()}
        sm = score(cm, "X4", "MOCK")
        ctrl["mock"] = dict(word=sm["word"], beta=sm["beta"], sigma=sm["sigma_beta"],
                            ok=bool(sm["word"] == "PASSES" and abs(sm["beta"] - 0.30) <= 2 * sm["sigma_beta"]), word_d1=sm["word_d1"],
                            ok_d1=bool(sm["word_d1"] == "PASSES" and abs(sm["beta"] - 0.30) <= 2 * sm["sigma_beta"]),
                            within={k: (w["b"], w["s"], w["power"]) for k, w in sm["within"].items()}, class_means=sm["class_means"])
        P(f"  CONTROL decoy: {ctrl['decoy']['word']} -> {'behaves' if ctrl['decoy']['ok'] else 'MISBEHAVES'}")
        P(f"  CONTROL shuffle: " + ", ".join(f"{v} {x['word']}" for v, x in sh.items()) + f" -> {'behaves' if all(x['ok'] for x in sh.values()) else 'MISBEHAVES'}")
        P(f"  CONTROL mock (beta0 0.30 on X4): {sm['word']}, beta {sm['beta']:+.3f} +- {sm['sigma_beta']:.3f}; within "
          + "; ".join(f"{k} {w[0]:+.3f}+-{w[1]:.3f}{' P' if w[2] else ''}" for k, w in ctrl["mock"]["within"].items())
          + f" -> {'behaves' if ctrl['mock']['ok'] else 'MISBEHAVES'}; under D1: {sm['word_d1']} -> {'behaves' if ctrl['mock']['ok_d1'] else 'MISBEHAVES'}")
    FR["controls"] = ctrl
    def final(sfx):
        ok = enough and ctrl["decoy"]["ok" + sfx] and all(x["ok" + sfx] for x in ctrl["shuffle"].values()) and ctrl["mock"]["ok" + sfx]
        if not enough: return "NOT EVALUABLE (fewer than 3 classes including D pass the reproduction gate)"
        if not ok: return "NOT EVALUABLE (a control misbehaves: the planted mock fails T2 in D)" if not ctrl["mock"]["ok" + sfx] else "NOT EVALUABLE (a control misbehaves)"
        wk = "word" + sfx
        passing = [v for v in VARS[:5] if FR["vars"][v][wk] == "PASSES"]
        ne = [v for v in VARS[:5] if FR["vars"][v][wk].startswith("NOT EVALUABLE")]
        if passing: return "ONE LISTED VARIABLE ORDERS THE MISSES: " + ", ".join(f"{v} ({VNAME[v]})" for v in passing) + (" NOT UNIQUE" if len(passing) > 1 else "")
        return "NO LISTED VARIABLE ORDERS THE MISSES" + (" (NOT EVALUABLE: " + ", ".join(ne) + ")" if ne else "")
    FR["word"] = final(""); FR["word_d1"] = final("_d1")
    P(f"  WORD [{f}] (as frozen): {FR['word']}")
    P(f"  word under D1 [{f}] (post result, beside): {FR['word_d1']}")
    P(f"  variable words under D1: " + ", ".join(f"{v} {FR['vars'][v]['word_d1']}" for v in VARS))
    # POST HOC information
    ph = {}
    for k, pts in cls.items():
        y = np.array([p["r"] for p in pts]); w = 1 / np.array([p["s"] for p in pts]) ** 2; m = float(np.sum(w * y) / np.sum(w))
        ph[k] = dict(mean=m, rms_about_mean=float(np.sqrt(np.mean((y - m) ** 2))))
    P("  POST HOC class-offsets-only: " + "; ".join(f"{k} mean {v['mean']:+.3f}, rms {v['rms_about_mean']:.3f}" for k, v in ph.items()))
    best = None
    if enough:
        wts = np.concatenate([np.array([1 / p["s"] ** 2 for p in cls[k]]) / sum(1 / p["s"] ** 2 for p in cls[k]) for k in cls])
        y = np.concatenate([[p["r"] for p in cls[k]] for k in cls]); lab = np.concatenate([[k] * len(cls[k]) for k in cls])
        for i in range(5):
            for j in range(i + 1, 5):
                vi, vj = VARS[i], VARS[j]
                Xm = np.column_stack([np.ones(len(y))] + [np.concatenate([[p[v] for p in cls[k]] for k in cls]) for v in (vi, vj)])
                sw = np.sqrt(wts); coef, *_ = np.linalg.lstsq(Xm * sw[:, None], y * sw, rcond=None)
                res = y - Xm @ coef
                cmn = {k: float(np.sum((wts * res)[lab == k]) / np.sum(wts[lab == k])) for k in cls}
                worst = max(abs(v) for v in cmn.values())
                if best is None or worst < best["worst"]: best = dict(pair=f"{vi}+{vj}", coef=[float(c) for c in coef], class_means=cmn, worst=worst)
        P(f"  POST HOC best pair: {best['pair']} coef {', '.join(f'{c:+.3f}' for c in best['coef'])}; class means "
          + ", ".join(f"{k} {v:+.3f}" for k, v in best["class_means"].items()) + f" (worst {best['worst']:.3f})")
    FR["post_hoc"] = dict(class_offsets=ph, best_pair=best)
    RES["foot"][f] = FR

P("\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
RES["footer"] = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."
json.dump(RES, open(os.path.join(HERE, "svo1.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "svo1.out"), "w").write("\n".join(OUT) + "\n")

# kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
