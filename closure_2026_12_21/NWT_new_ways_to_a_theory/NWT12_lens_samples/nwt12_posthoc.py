#!/usr/bin/env python3
"""NWT12 step 3, POST HOC red team (DEPARTURES D3): attacks on the graded answer. Sets no word.
  nice -n 10 python3 -I -B nwt12_posthoc.py -> nwt12_posthoc.out / .json
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing."""
import contextlib, io, itertools, json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); GF = os.path.join(HERE, "nwt12_grade.py"); s = open(GF).read()
N = {"__file__": GF, "__name__": "g"}; sys.argv = [GF]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index("# ---------------- controls\n")], GF, "exec"), N)
import numpy as np
from scipy.stats import chi2 as CHI2
OUT = []; R = {}
def P(x=""): OUT.append(str(x)); print(x, flush=True)
compare, FOOTS, GN, REPO = N["compare"], N["FOOTS"], N["GN"], N["REPO"]
def sh(tag, q): P(f"  {tag:42s} D " + " ".join(f"{d:+.3f}({d / e:+.1f}s)" for d, e in zip(q["D"], q["sD"])) + f" p {q['p']:.1e} {'CARRIES' if q['carries'] else '-'} | K G1M {math.log10(q['AK'][3]):+.3f} G3M {math.log10(q['AK'][4]):+.3f} chi2 {q['chiK']:.1f} groups {'pass' if q['K_groups_pass'] else 'fail'} | S chi2 {q['chiS']:.1f} p {CHI2.sf(q['chiS'], 15):.1e} A " + " ".join(f"{a:.2f}+-{e:.2f}" for a, e in zip(q["AS"], q["sS"])))
P("NWT12 POST HOC red team. Information only; sets no word.")
P("\n(1) Is the DESI - KiDS mass offset a selection effect? Whole KiDS bright parent (no isolation, no upper mass cut) matched to DESI, by DESI mass")
from astropy.io import fits
from scipy.spatial import cKDTree
D = os.path.join(REPO, "real_research", "data", "lensing_rar"); b = fits.open(os.path.join(D, "KiDS_DR4_brightsample.fits"), memmap=True)[1].data; lp = fits.open(os.path.join(D, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True)[1].data
lk = np.array(lp["MASS_MED"], "f8") + 0.15; ra, de = np.array(lp["RAJ2000"], "f8"), np.array(lp["DECJ2000"], "f8"); zp = np.array(b["zphot_ANNz2"], "f8"); ok = np.isfinite(lk) & (lk > 7) & (np.array(b["masked"]).astype(int) == 0)
g = fits.open(os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data
gr, gd, gm, gz, zf = (np.array(g[k], "f8") for k in ("RA", "DEC", "LOGMSTAR", "Z", "Z_ASSIGNED_FLAG"))
uv = lambda a, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))]
near = (np.abs(gd) < 40) & np.isfinite(gm) & (gm > 7) & (zf == 0); dd, j = cKDTree(uv(ra[ok], de[ok])).query(uv(gr[near], gd[near]), distance_upper_bound=math.radians(1 / 3600)); h = np.isfinite(dd)
md, mk, zs, zk = gm[near][h], lk[ok][j[h]], gz[near][h], zp[ok][j[h]]; gz_ok = np.abs(zs - zk) < 0.02 * (1 + zs); off = mk - md; E = [9.5, 10, 10.3, 10.6, 10.8, 11.0, 11.2, 11.4, 12.0]; T = []
for a, c in zip(E[:-1], E[1:]):
    m = (md >= a) & (md < c) & gz_ok & (zs > 0.05) & (zs < 0.5); T.append(dict(lo=a, hi=c, n=int(m.sum()), med=float(np.median(off[m])))); P(f"  DESI log M* {a:.1f}-{c:.1f}: n {m.sum():6d}, KiDS - DESI median {np.median(off[m]):+.3f}")
R["offset_by_mass"] = T; xc = np.array([0.5 * (t["lo"] + t["hi"]) for t in T]); yc = np.array([t["med"] for t in T])
pm = {k: N["POP"][k].copy() for k in ("r1_lm", "r2_lm")}
def with_mass(fn):
    N["_m"].clear(); keep = N["DM"]; N["DM"] = 0.0
    for k in pm: N["POP"][k] = pm[k] + np.interp(pm[k], xc, yc).astype("f4")
    try: return fn()
    finally:
        N["DM"] = keep; N["_m"].clear()
        for k in pm: N["POP"][k] = pm[k]
X = {}
for f in FOOTS:
    P(f"\n===== form B, {f}"); r = X[f] = {}
    r["mass_by_mass"] = with_mass(lambda: compare(f, ())); sh("MASS, offset by mass", r["mass_by_mass"]); r["MASS"] = compare(f, ("MASS",)); sh("MASS, constant (graded)", r["MASS"]); r["CUT"] = compare(f, ("CUT",)); sh("CUT", r["CUT"]); r["CUT+MASS"] = compare(f, ("CUT", "MASS")); sh("CUT+MASS", r["CUT+MASS"])
    P(" (2) LEAK: how much is the shift, how much its error bar"); q = compare(f, ("LEAK",)); sh("LEAK (graded, with its error)", q); keep = N["CLEAK"]; N["CLEAK"] = keep * 0; q0 = compare(f, ("LEAK",)); sh("LEAK, shift only", q0); q2 = compare(f, ("LEAK", "CUT")); sh("LEAK+CUT, shift only", q2); N["CLEAK"] = keep
    dk = N["DLEAK"].copy(); N["DLEAK"] = dk * 0; q3 = compare(f, ("LEAK",)); sh("LEAK, error only", q3); N["DLEAK"] = dk; r.update(leak=q, leak_shift=q0, leak_cut_shift=q2, leak_error=q3)
    m = N["modelS"](f, frozenset()); an, cn = N["amps"](N["Dn"], m, N["Cn"], N["GS"]); a_s, c_s = N["amps"](N["Dsp"], m, N["Csp"], N["GS"]); lr = np.log10(an / a_s); e = np.sqrt(np.diag(cn)) / an / math.log(10); e = np.hypot(e, np.sqrt(np.diag(c_s)) / a_s / math.log(10))
    P("  published noisy / spectroscopic, dex per group (errors as if independent): " + " ".join(f"{g_} {x:+.3f}+-{y:.3f}" for g_, x, y in zip(GN, lr, e))); r["noisy_over_spec"] = dict(dex=lr, err=e)
    P(" (3) sets without LEAK (two stored tests speak against it) and without COV (not the gate's covariance)"); us = [c for c in N["CAUSES"] if c not in ("LEAK", "COV")]; good = []; n = 0
    for k in range(1, len(us) + 1):
        for cc in itertools.combinations(us, k):
            n += 1; q = compare(f, cc)
            if q["carries"]: good.append(q)
    mn = min((len(q["on"]) for q in good), default=0); P(f"  tried {n}, carrying {len(good)}, smallest {mn}")
    for q in sorted((q for q in good if len(q["on"]) == mn), key=lambda q: -q["p"])[:4]: sh("+".join(q["on"]), q)
    r["no_leak_no_cov"] = dict(tried=n, carrying=len(good), smallest=mn, examples=[q for q in good if len(q["on"]) == mn][:6])
    P(" (4) every measured central correction at once (no closing-direction brackets, no hot gas, registered covariance)")
    for cc in (("MASS", "MIX", "WEIGHT", "CUT", "ZRANGE"), ("MASS", "MIX", "WEIGHT", "CUT", "ZRANGE", "LEAK")): q = compare(f, cc); sh("+".join(cc), q); r["+".join(cc)] = q
    P(" (5) smallest sets after which K meets its own line"); ex = json.load(open(os.path.join(HERE, "nwt12_grade.json")))["sets"][f]["K_pass_examples"]
    for q in ex[:3]: P(f"  {'+'.join(q['on'])}: K chi2 {q['chiK']:.1f}")
P("\n===== LCDM with the two veto mocks on S (LIP3, LIP4) and L3 on K: G1M and G3M, log10")
aK, cK = N["amps"](N["DK"], N["modelK"]("L", frozenset()), N["COVK"], N["GK"])
dl, Cl = N["dataK"]("L", {"LEAK"}); aL, cL = N["amps"](dl, N["modelK"]("L", frozenset()), Cl, N["GK"])
for nm, p in (("LIP3 mock", ("closure_2026_12_20", "LIP3_li_isolated_profile_lcdm_mock", "lip3.json")), ("LIP4 mock", ("closure_2026_12_20", "LIP4_li_isolated_profile_lcdm_second_mock", "lip4.json"))):
    a = np.array([N["jl"](*p)["lines"]["LM"]["grade"]["ABS"][g_]["A"] for g_ in GN]); sg = np.array([N["jl"](*p)["lines"]["LM"]["grade"]["ABS"][g_]["sigma"] for g_ in GN])
    o = []
    for t, A, C in (("base", aK, cK), ("LEAK", aL, cL)): d = np.log10(A / a); e = np.hypot(np.sqrt(np.diag(C)) / A, sg / a) / math.log(10); o.append(f"{t} G1M {d[3]:+.3f}({d[3] / e[3]:+.1f}s) G3M {d[4]:+.3f}({d[4] / e[4]:+.1f}s)"); R[f"{nm}|{t}"] = dict(D=d, err=e)
    P(f"  {nm}: " + "; ".join(o))
R["formB"] = X; json.dump(R, open(os.path.join(HERE, "nwt12_posthoc.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)); open(os.path.join(HERE, "nwt12_posthoc.out"), "w").write("\n".join(OUT) + "\n")
