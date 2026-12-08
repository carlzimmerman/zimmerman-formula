#!/usr/bin/env python3
"""RGT2: SFA1's Gaussian filter action at ell = 10^(108/128) kAU (form B-G), both footings, by SFA1's own pinned code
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
ns["CK"] = os.path.join(HERE, "rgt2_ckpt.json"); ns["R"] = json.load(open(ns["CK"])) if os.path.exists(ns["CK"]) else {}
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
# D1 (departure, after the frozen planted-Newton control read FAIL): ell 1e6 kAU against TWR1's S = 0 rows (0.9925 / 1.013125)
# and the zero template's 27.67; beside the frozen FAIL only.
if D1:
    RES = dict(d1={}, checks={}); OUT.clear()
    for f in FOOT:
        rn = row(f, 1e6, ext=False, sun=False); RES["d1"][f] = rn; P(f"[{f}] D1 planted Newton (ell 1e6 kAU): chi2 {rn['chi2']:.4f}, S4 {rn['S4']:.6f}")
    TW = {"canonical": 0.9925, "alt": 1.013125}
    chk("D1_planted_Newton", all(abs(RES["d1"][f]["chi2"] - 27.67) <= 0.05 and abs(RES["d1"][f]["S4"] - TW[f]) <= 0.01 for f in FOOT), "ell 1e6 kAU vs 27.67 and TWR1's S = 0 rows")
    json.dump(RES, open(os.path.join(HERE, "rgt2_sfa1_d1.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "rgt2_sfa1_d1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0)
d = 0.0; same = True
for f in FOOT:
    r = row(f, ELL); o = A1[f"{f}|{ELL!r}"]; RES["rows"][f] = r
    d = max(d, abs(r["chi2"] / o["chi2"] - 1), abs(r["park"] / o["park"] - 1), abs(r["hees"] / o["hees"] - 1), max(abs(r["planets"][k] / o["planets"][k] - 1) for k in o["planets"]))
    same &= (r["S4_each"] == o["S4_each"]) and (r["EXT_each"] == o["EXT_each"])
    P(f"[{f}] ell {ELL:.4f} kAU: chi2 {r['chi2']:.4f} | Q2 {r['park']:.4f} x Park ({r['hees']:.4f} x Hees) | planets " + ", ".join(f"{k} {v:.4f}" for k, v in r["planets"].items())
      + f" | S4 {r['S4']:.4f} | EXT {r['EXT']:.4f} +- {r['EXT_se']:.4f} | band {BAND[f]}")
chk("C_SFA1", d <= 1e-9 and same, f"re-run reproduces sfa1_a1.json at k = 108 on both footings: max rel {d:.1e} (line 1e-9); S4_each and EXT_each identical: {same}")
RES["newton"] = {}; RES["mutate"] = {}
for f in FOOT:
    rn = row(f, 1e3, ext=False, sun=False); RES["newton"][f] = rn
    rm = row(f, 10 ** (120 / 128), ext=False, sun=False); RES["mutate"][f] = rm
    P(f"[{f}] planted Newton (ell 1e3 kAU): chi2 {rn['chi2']:.4f}, S4 {rn['S4']:.4f}; MUTATE (ell {10 ** (120 / 128):.3f} kAU): chi2 {rm['chi2']:.3f}, S4 {rm['S4']:.4f}")
NREF = {"canonical": 1.0019, "alt": 1.0100}
chk("C_planted_Newton", all(abs(RES["newton"][f]["chi2"] - 27.67) <= 0.05 and abs(RES["newton"][f]["S4"] - NREF[f]) <= 0.01 for f in FOOT),
    "ell 1e3 kAU: chi2 " + " / ".join(f"{RES['newton'][f]['chi2']:.3f}" for f in FOOT) + " (27.67 +- 0.05); S4 " + " / ".join(f"{RES['newton'][f]['S4']:.4f}" for f in FOOT) + " (1.0019 / 1.0100 +- 0.01)")
lo, hi = BAND["canonical"]; m = RES["mutate"]["canonical"]["S4"]
chk("MUTATE_bites", not (lo <= m <= hi), f"canonical S4 at ell 8.66 kAU {m:.4f} outside band {BAND['canonical']}: G2's word flips")
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3
chk("KR", rss < 3.5 and os.nice(0) >= 15, f"one thread, niceness {os.nice(0)}, peak RSS {rss:.3f} GB (line 3.5)")
json.dump(RES, open(os.path.join(HERE, "rgt2_sfa1.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "rgt2_sfa1.out"), "w").write("\n".join(OUT) + "\n")
if os.path.exists(ns["CK"]): os.remove(ns["CK"])
