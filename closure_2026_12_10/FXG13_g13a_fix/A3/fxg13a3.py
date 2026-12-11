#!/usr/bin/env python3
"""FXG13 A3 (A3/FROZEN_CRITERIA.md, committed alone first): U-shape C_S(r) = min(M_b Mph(min(r, r_ta)/r_M), C_rec), the
law's own unscaled profile until it has used the record's counted-once charge, then flat (budget unchanged, no new
number).  Clusters + X-COP on ZN4's own chain (OTA1's driver, 15 keys, four cells, both footings); G11a on FXG11's
harness (fxg11.py prefix + fxg11_a2.py's U patch with capX = True, read-only, FXG11's file writes disabled).
  nice -n 15 python3 -I -B fxg13a3.py            -> fxg13a3.json / .out
  nice -n 15 python3 -I -B fxg13a3.py MUTATE     -> cap at 0.5 C_rec (M1), fxg13a3_MUTATE.*
Information only: adopts nothing, changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled."""
import hashlib, importlib.util, json, math, os, sys, time, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"; TAG = "_MUTATE" if MUT else ""
T0 = time.time(); LOG = []
RES = dict(lane="FXG13 A3", mutate_run=MUT, checks={}, chain={}, clusters={}, g11={}, words={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1); RES["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
    json.dump(RES, open(os.path.join(HERE, f"fxg13a3{TAG}.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, f"fxg13a3{TAG}.out"), "w").write("\n".join(LOG) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
FEET = ("canonical", "alt"); HOF = {"canonical": "h0672", "alt": "h0686"}
P("FXG13 A3: U-shape (the law's own profile up to the record's counted-once charge, then flat).  Adopts nothing; changes no gate word.")


CAPM = 0.5 if MUT else 1.0
# ---------------------------------------------------------------- G11a on FXG11's harness (read-only)
P("\n===== G11a: FXG11's harness (fxg11.py prefix + fxg11_a2.py's U patch), capX = True")
A2P = os.path.join(REPO, "closure_2026_12_10", "FXG11_g11a_fix", "fxg11_a2.py"); F11P = os.path.join(REPO, "closure_2026_12_10", "FXG11_g11a_fix", "fxg11.py")
P(f"  fxg11_a2.py sha256 {sha(A2P)[:16]}, fxg11.py sha256 {sha(F11P)[:16]} (read-only; FXG11's save() disabled)")
A2T = open(A2P).read(); A2T = A2T[:A2T.index("# ======================================================================== K0")]
old = 'SRC = open(os.path.join(HERE, "fxg11.py")).read()'; assert A2T.count(old) == 1
A2T = A2T.replace(old, old + '.replace("def save():\\n", "def save():\\n    return\\n", 1)')
GN = {"__file__": A2P, "__name__": "fxg11_a2_lib"}; _argv = sys.argv
exec(compile(A2T, A2P, "exec"), GN); sys.argv = _argv
bld, g_krr, gline, gsum, g_S, dK, CK = (GN[k] for k in ("bld", "g_krr", "gline", "gsum", "g_S", "dK", "CK"))
REFK = {"canonical": 199.1117588282, "alt": 195.8266541520}; REFU = {"canonical": 128.90, "alt": 96.25}
for f in FEET:
    g0 = g_krr(bld(f, "W1")); chk(f"K0_g11a_base_W1|{f}", abs(g0["chi2"] / REFK[f] - 1) <= 1e-9, chi2=g0["chi2"], ref=REFK[f])
    RES["g11"][f"base|W1|{f}"] = gsum(g0)
    if not MUT:
        gu = g_krr(bld(f, "W1", mode="U")); chk(f"K0_fxg11_plainU_W1|{f}", abs(gu["chi2"] - REFU[f]) <= 1e-2, chi2=gu["chi2"], ref_run_a2=REFU[f])
    for cell in (("W1", "W0") if not MUT else ()):   # M1 (cap 0.5 C_rec) is a chain mutation; FXG11's capX is a switch, so G11a is base-only in MUTATE
        v = bld(f, cell, mode="U", capX=True)
        g = g_krr(v); RES["g11"][f"S|KRR {cell}|{f}"] = gsum(g); P(f"  [{f}] U-shape | KRR {cell}{' (registered)' if cell == 'W1' else ''}: {gline(g)} -> {'PASSES' if g['pass_'] else 'FAILS'}")
        gr = g_S(v, dK, CK); RES["g11"][f"S|raw {cell}|{f}"] = gsum(gr); P(f"  [{f}] U-shape | raw K1000 D7 {cell}: {gline(gr)} -> {'PASSES' if gr['pass_'] else 'FAILS'}")
    save()

# ---------------------------------------------------------------- ZN4's own chain through OTA1's driver
OTP = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
ONS = {"__file__": OTP, "__name__": "ota1_lib"}; exec(compile(OT, OTP, "exec"), ONS)
P(f"\n===== ZN4's own chain (OTA1's driver sha256 {sha(OTP)[:16]}; wrapper modes off / ident / S)")
S_CODE = r"""
OTA_STAT = []; OTA_CUR = {"i": -1, "hk": ""}
_S_ORIG = zn1_fn
_A0S = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def _mph(x):
    x = np.asarray(x, float); return np.sqrt(0.25 + x * x) - 0.5
def zn1_fn(foot, tag, pp, z):
    f = _S_ORIG(foot, tag, pp, z)
    if ZN1_MODE != "fs" or S_CFG["mode"] == "off": return f
    xc = "R500" not in pp; rta = float(pp["rta"]); Mbt = float(np.asarray(pp["Mb"], float)[-1])
    MT = float(np.asarray(f(np.array([rta])), float)[0]); rM = math.sqrt(GE * Mbt / _A0S[foot]); xta = rta / rM
    if S_CFG["mode"] == "ident":
        g = lambda r: np.asarray(f(np.minimum(np.asarray(r, float), rta)), float); OTA_STAT.append(dict(xcop=xc, foot=foot, ident=True)); return g
    cap = S_CFG["capm"] * MT
    g = lambda r: np.minimum(Mbt * _mph(np.minimum(np.asarray(r, float), rta) / rM), cap)
    c = cap / Mbt; xs = math.sqrt((c + 0.5) ** 2 - 0.25); reached = xs < xta
    rb = np.array([1.42, 3.0]) * MPCE
    dm = (np.asarray(g(rb), float) - np.asarray(f(rb), float)) / MT
    OTA_STAT.append(dict(i=(-1 if xc else OTA_CUR["i"]), hk=("xcop" if xc else OTA_CUR["hk"]), foot=foot, xcop=xc, Mbt_msun=Mbt / 1.98847e30, rta_mpc=rta / MPCE,
                         xta=xta, share=MT / Mbt, xs=xs, rs_over_rta=min(xs / xta, 1.0), rs_mpc=min(xs, xta) * rM / MPCE, reached=bool(reached),
                         k1=float(np.asarray(g(np.array([rta])), float)[0] / cap - 1) if reached else float("nan"),
                         dM_142=float(dm[0]), dM_300=float(dm[1]), dM_042=float((np.asarray(g(np.array([0.42 * MPCE])), float)[0] - float(np.asarray(f(np.array([0.42 * MPCE])), float)[0])) / MT)))
    return g
"""
def xfile(cfg):
    code = f"S_CFG = {cfg!r}\n" + S_CODE
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += "sub('pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]', 'OTA_CUR[\"i\"] = int(i); OTA_CUR[\"hk\"] = hk; pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]')\n"
    return ONS["G5"] + x
def badkeys(c): return sorted({k for h in c for k, v in c[h].items() if abs(v["Z"]) > 2})
def chain(name, fs, cfg):
    t = time.time(); R = ONS["run"](fs, "fs", xfile(cfg), ONS["SH"])
    O = dict(cfg=cfg, fs=fs, cells={ft: ONS["cellsf"](R, ft) for ft in FEET},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET}, stat=R.get("ota1", []))
    P(f"  [{name} f* {fs}] done in {time.time() - t:.0f} s")
    for ft in FEET:
        c = O["cells"][ft]; bad = badkeys(c)
        P(f"    {ft}: " + " | ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} Mall {c[h]['G-OUT-Mall']['Z']:+.3f} IN-Mall {c[h]['G-IN-Mall']['Z']:+.2f} MID-T3 {c[h]['G-MID-T3']['Z']:+.2f}" for h in c)
          + f" | {15 - len(bad)} of 15, over 2: {bad} | X-COP mean {O['xcop'][ft]['mean']:+.4f} rms {O['xcop'][ft]['rms']:.4f}")
        P("      all keys h0672: " + "; ".join(f"{k} {v['Z']:+.2f}" for k, v in c["h0672"].items()))
        P("      all keys h0686: " + "; ".join(f"{k} {v['Z']:+.2f}" for k, v in c["h0686"].items()))
    RES["chain"][f"{name}|{fs}"] = {k: v for k, v in O.items() if k != "stat"}
    return O
C_S = dict(mode="S", capm=CAPM)
JOBS = ([("BASE", "0.034", dict(mode="off")), ("S", "0.034", C_S)] if MUT else
        [("BASE", "0.034", dict(mode="off")), ("BASE", "0.0615", dict(mode="off")), ("S", "0.034", C_S), ("S", "0.0615", C_S), ("IDENT", "0.034", dict(mode="ident"))])
OUT = {}
for name, fs, cfg in JOBS:
    OUT[f"{name}|{fs}"] = O = chain(name, fs, cfg)
    if name == "BASE" and fs == "0.034":
        for h, ref in (("h0672", 4.408134), ("h0686", 4.073681)):
            chk(f"K0_chain_base|canonical|{h}", abs(O["cells"]["canonical"][h]["G-OUT-M3"]["Z"] - ref) <= 1e-6, Z=O["cells"]["canonical"][h]["G-OUT-M3"]["Z"], ref=ref)
        for ft in FEET:
            chk(f"K0_chain_xcop|{ft}", abs(O["xcop"][ft]["mean"] - 0.0129) <= 1e-4 and abs(O["xcop"][ft]["rms"] - 0.0750) <= 1e-4, **O["xcop"][ft])
    if name == "IDENT":
        d = max(abs(O["cells"][ft][h][k]["Z"] - OUT["BASE|0.034"]["cells"][ft][h][k]["Z"]) for ft in FEET for h in O["cells"][ft] for k in O["cells"][ft][h])
        chk("K1_ident_reproduces_base", d <= 1e-9, max_abs_dZ=d)
    if name == "S":
        st = O["stat"]; rr = [s for s in st if s["reached"]]
        if not MUT: chk(f"K1_total_counted_once|{fs}", max(abs(s["k1"]) for s in rr) <= 1e-9, max_rel=max(abs(s["k1"]) for s in rr), n_reached=len(rr), n=len(st))
        for grp, sel in (("KiDS", lambda s: not s["xcop"]), ("X-COP", lambda s: s["xcop"])):
            for ft in FEET:
                v = [s for s in st if sel(s) and s["foot"] == ft]
                if not v: continue
                a = lambda k: np.array([s[k] for s in v], float)
                RES["clusters"][f"{grp}|{ft}|{fs}"] = c = dict(n=len(v), n_reached=int(sum(s["reached"] for s in v)),
                    **{f"{k}_median": float(np.median(a(k))) for k in ("share", "xta", "xs", "rs_over_rta", "rs_mpc", "rta_mpc", "dM_042", "dM_142", "dM_300")},
                    dM_142_16_84=np.quantile(a("dM_142"), [0.16, 0.84]).tolist(), dM_300_16_84=np.quantile(a("dM_300"), [0.16, 0.84]).tolist())
                P(f"    {grp} [{ft}] n {len(v)} (switch inside r_ta: {c['n_reached']}): record share {c['share_median']:.3f}/baryon; switch x_s {c['xs_median']:.2f} "
                  f"(r_s {c['rs_mpc_median']:.2f} Mpc = {c['rs_over_rta_median']:.3f} r_ta; x_ta {c['xta_median']:.1f}); delta M / C_rec at 0.42 / 1.42 / 3.0 Mpc: "
                  f"{c['dM_042_median']:+.3f} / {c['dM_142_median']:+.3f} / {c['dM_300_median']:+.3f}")
    save()

# ---------------------------------------------------------------- words
P("\n===== words")
for ft in FEET:
    W = {}; hk = HOF[ft]
    for fs in ("0.034", "0.0615"):
        if f"S|{fs}" not in OUT: continue
        c = OUT[f"S|{fs}"]["cells"][ft]; b = OUT[f"BASE|{fs}"]["cells"][ft]
        z = [c[h]["G-OUT-M3"]["Z"] for h in c]; bb, sb = set(badkeys(b)), set(badkeys(c))
        xb = OUT[f"BASE|{fs}"]["xcop"][ft]; xs_ = OUT[f"S|{fs}"]["xcop"][ft]
        xok = lambda x: abs(x["mean"]) <= 0.05 and x["rms"] <= 0.10
        broken = sorted(sb - bb) + (["X-COP"] if xok(xb) and not xok(xs_) else []); moved_in = sorted(bb - sb)
        W[fs] = dict(Z_M3=z, line_passes=all(abs(x) <= 2 for x in z), n_pass=15 - len(sb), broken=broken, moved_in=moved_in, xcop=xs_, xcop_pass=xok(xs_),
                     per_key={k: ("PASSES" if all(abs(c[h][k]["Z"]) <= 2 for h in c) else "FAILS") for k in c["h0672"]})
    line = any(w["line_passes"] for w in W.values()); zall = [x for w in W.values() for x in w["Z_M3"]]
    g11 = RES["g11"].get(f"S|KRR W1|{ft}", {}).get("chi2", float("nan")); g11_ok = g11 is not None and g11 <= RES["g11"][f"base|W1|{ft}"]["chi2"]
    brk = sorted({k for w in W.values() for k in w["broken"]})
    if line and g11_ok: word = "U-SHAPE PASSES G13a" + (f" (KEYS BROKEN: {', '.join(brk)})" if brk else "")
    elif not line: word = "U-SHAPE FAILS (keys): G13a line " + ("SHORT" if min(zall) > 2 else ("OVERSHOOT" if max(zall) < -2 else "MIXED"))
    else: word = "U-SHAPE FAILS (G11a WORSE)"
    RES["words"][ft] = dict(word=word, G13a_line=line, G11a_W1=g11, G11a_not_worse=g11_ok, G11a_row_pass=RES["g11"].get(f"S|KRR W1|{ft}", {}).get("row_pass"), by_fs=W)
    P(f"  [{ft}] {word}; G11a W1 chi2 {g11:.2f} vs {RES['g11'][f'base|W1|{ft}']['chi2']:.2f} ({'NOT WORSE' if g11_ok else 'WORSE'}); "
      + "; ".join(f"f* {fs}: M3 {', '.join(f'{x:+.2f}' for x in w['Z_M3'])}, {w['n_pass']} of 15, broken {w['broken']}, moved in {w['moved_in']}, X-COP {'PASS' if w['xcop_pass'] else 'FAIL'} ({w['xcop']['mean']:+.4f}, {w['xcop']['rms']:.4f})" for fs, w in W.items()))
nf = sum(1 for c in RES["checks"].values() if not c["pass_"])
P(f"\nchecks: {len(RES['checks']) - nf} pass, {nf} fail.  done [{time.time() - T0:.0f} s], peak RSS (this process) {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9:.2f} GB, "
  f"children {resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e9:.2f} GB.")
P("Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.")
save()
