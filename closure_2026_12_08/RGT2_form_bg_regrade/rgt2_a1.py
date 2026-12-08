#!/usr/bin/env python3
"""RGT2 addendum A1 (criteria RGT2_A1_CRITERIA.md): each footing at its own interior length, canonical 10^(106/128), alt 10^(109/128) kAU.
Built from rgt2_sfa1.py's preamble. RGT2: SFA1's Gaussian filter action at ell = 10^(108/128) kAU (form B-G), both footings, by SFA1's own pinned code
(sfa1.py's preamble exec'd as SFA1 A1 does); planted Newton (ell 1e3 kAU) and MUTATE (ell 10^(120/128) kAU).
    nice -n 15 python3 -I -B rgt2_sfa1.py   -> rgt2_sfa1.out / .json
kappa = 1/2, 5.41 and ell FITTED. Information only. Adopts nothing."""
import os, sys, json, hashlib, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
D1 = "--d1" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__)); SD = os.path.join(os.path.dirname(HERE), "SFA1_symmetric_filter_action"); SRCP = os.path.join(SD, "sfa1.py")
src = open(SRCP).read(); assert hashlib.sha256(src.encode()).hexdigest().startswith("ceac6b728fc924dc"), "sfa1.py pin"
pre = src[:src.index("# ================================================================================================ STAGE 1 (controls only)")]
sys.argv = [SRCP, "stage1"]; ns = {"__file__": SRCP, "__name__": "sfa1_pre"}; exec(compile(pre, "sfa1.py:preamble", "exec"), ns)
ns["CK"] = os.path.join(HERE, "rgt2_a1_ckpt.json"); ns["R"] = json.load(open(ns["CK"])) if os.path.exists(ns["CK"]) else {}
np = ns["np"]; FOOT, BAND, popF, PL, GP, MSP, RBD, SBD = (ns[k] for k in ("FOOT", "BAND", "popF", "PL", "GP", "MSP", "RBD", "SBD"))
sun_rows, gam, template, chi2, pooled, CHI2DIST, KAU, PC = (ns[k] for k in ("sun_rows", "gam", "template", "chi2", "pooled", "CHI2DIST", "KAU", "PC"))
A1 = json.load(open(os.path.join(SD, "sfa1_a1.json")))["rows"]; CRIT = float(CHI2DIST.isf(0.05, 7)); kern = "GA"
ELL = 10 ** (108 / 128); OUT = []; RES = dict(ell=ELL, rows={}, checks={})
def P(s): print(s, flush=True); OUT.append(s)
def chk(k, ok, m): RES["checks"][k] = dict(ok=bool(ok), msg=m); P(f"{k} {'PASS' if ok else 'FAIL'}: {m}")
def row(f, ell, ext=True, sun=True):
    g, _ = gam(f, kern, ell, popF["g_true"], popF["Mt"], PL["G"], PL["MSUN"]); t = template(g, f); c = float(chi2(t)); tag = f"{kern}|{ell!r}"
    gf = lambda pop, ell=ell: gam(f, kern, ell, pop["g_true"], pop["Mt"], GP, MSP)[0]; m4, e4 = pooled(f, tag, gf); r = dict(chi2=c, S4=m4, S4_each=e4)
    if sun: s = sun_rows(f, kern, ell); r.update(hees=s["hees"], park=s["park"], planets=s["planets"], worst=s["worst"])
    if ext: me, ee = pooled(f, tag, gf, "EXT"); r.update(EXT=me, EXT_each=ee, EXT_se=float(np.std(ee, ddof=1) / 4))
    return r

EA = {"canonical": 10 ** (106 / 128), "alt": 10 ** (109 / 128)}; RES = dict(ell=EA, rows={}, checks={}); OUT.clear(); d = 0.0; same = True
for f in FOOT:
    r = row(f, EA[f]); o = A1[f"{f}|{EA[f]!r}"]; RES["rows"][f] = r
    d = max(d, abs(r["chi2"] / o["chi2"] - 1), abs(r["park"] / o["park"] - 1), abs(r["hees"] / o["hees"] - 1), max(abs(r["planets"][k] / o["planets"][k] - 1) for k in o["planets"]))
    same &= (r["S4_each"] == o["S4_each"]) and (r["EXT_each"] == o["EXT_each"])
    P(f"[{f}] ell {EA[f]:.4f} kAU: chi2 {r['chi2']:.4f} | Q2 {r['park']:.4f} x Park ({r['hees']:.4f} x Hees) | planets " + ", ".join(f"{k} {v:.4f}" for k, v in r["planets"].items())
      + f" | S4 {r['S4']:.4f} | EXT {r['EXT']:.4f} +- {r['EXT_se']:.4f} | band {BAND[f]}")
chk("C_SFA1_A1", d <= 1e-9 and same, f"re-run reproduces sfa1_a1.json at each footing's length: max rel {d:.1e} (line 1e-9); S4_each and EXT_each identical: {same}")
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3
chk("KR", rss < 3.5 and os.nice(0) >= 15, f"one thread, niceness {os.nice(0)}, peak RSS {rss:.3f} GB (line 3.5)")
json.dump(RES, open(os.path.join(HERE, "rgt2_a1.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "rgt2_a1.out"), "w").write("\n".join(OUT) + "\n")
if os.path.exists(ns["CK"]): os.remove(ns["CK"])
