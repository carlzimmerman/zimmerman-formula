"""LBH1 (FROZEN_CRITERIA.md): does late birth, read from gas over stars against ALFALFA-SDSS galaxies of the same stellar mass,
sort the 143 unlit ultra-diffuse galaxies from the lit SPARC dwarfs of the same depth?
    python3 -B lbh1.py       -> lbh1.out, lbh1.json
    python3 -B lbh1.py sab   -> lbh1_SAB_gas_swapped.out
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import io, os, sys, json, math, re, contextlib, warnings
import numpy as np
from scipy.stats import norm
from scipy.interpolate import interp1d
warnings.filterwarnings("ignore")
SAB = len(sys.argv) > 1 and sys.argv[1] == "sab"                                     # read before pam1.py resets sys.argv
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); ROOT = os.path.dirname(UP)
sys.path.insert(0, os.path.join(UP, "UNL1_bodies_below_the_threshold")); import unl1 as U
p = os.path.join(UP, "PAM1_the_patch_by_abundance", "pam1.py"); G = {"__file__": p, "__name__": "pam1_lib_run"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(p).read().split("ctx = {}")[0], p, "exec"), G)
FN, COLD = G["FN"], G["L"].COLD
HK = os.path.join(ROOT, "closure_2026_12_31", "HKR1_history_rule_at_rest", "hkr1.py"); H_ = {"__file__": HK, "__name__": "hkr1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(HK).read().split("# ---------- known answers")[0], HK, "exec"), H_)
OS, LS, GH = H_["OS"], H_["LS"], H_["G"]
from colossus.halo import concentration as CC                                         # cosmology: the one pam1's library set
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
KPC, RHOC = U.KPC, U.RHOC; HH = 0.674
SIGC, RHO, CFLOOR, RARE_SHARE = 0.11, -0.99, 2.9, 0.06                                # set on the page
_lm = np.arange(8., 13.01, .02); _cd = {}
def cdm(M, model="dutton14"):
    if model not in _cd: _cd[model] = interp1d(_lm, np.log10([float(CC.concentration(10 ** x * HH, "200c", 0., model=model)) for x in _lm]))
    return 10 ** _cd[model](np.log10(M))
# ---- reference: ALFALFA-SDSS (Durbala et al. 2020, table 2)
REF = {}
for l in open(os.path.join(LS.ROOT, "real_research", "data", "alfalfa_sdss_durbala2020_t2.tsv")):
    f = l.rstrip("\n").split("\t")
    if len(f) >= 8 and f[0].strip().isdigit():
        v = [float(x) if x.strip() else np.nan for x in (f[2], f[3], f[7])]; REF[int(f[0])] = v
RA = np.array(list(REF.values())); RGI, RMS, RHI = RA[:, 0], RA[:, 1], RA[:, 2]; okg = np.isfinite(RMS) & np.isfinite(RHI); okc = np.isfinite(RMS) & np.isfinite(RGI)
def zscore(lms, val, refval, ok, shift=0.):
    """normal score of val among reference galaxies within 0.25 dex of stellar mass lms (reference masses shifted by the same star factor)"""
    z = np.empty(len(lms))
    for i, (m, v) in enumerate(zip(lms, val)):
        sel = ok & (np.abs(RMS + shift - m) < .25); N = int(sel.sum()); q = float((refval[sel] < v).mean()) if N else .5
        z[i] = norm.ppf(min(max(q, .5 / max(N, 1)), 1 - .5 / max(N, 1)))
    return z
# ---- the two samples (as BSS1)
S = U.hbm4.load(); UMs = np.concatenate([S[s]["Ms"] for s in "AC"]); UMb = np.concatenate([S[s]["Mb"] for s in "AC"]); UMHI = np.concatenate([S[s]["MHI"] for s in "AC"])
UID = np.concatenate([[int(i.replace("AGC", "")) for i in S[s]["id"]] for s in "AC"]); UGI = np.array([REF.get(i, [np.nan])[0] for i in UID])
Uo, Ru, _ = OS["udgs"](); VN = np.sqrt(OS["G"] * Uo / Ru); lo, hi = np.percentile(VN, [10, 90]); Dd = os.path.join(LS.ROOT, "real_research", "data", "sparc_data"); sp = []
T = {}
for l in open(os.path.join(LS.ROOT, "real_research", "data", "SPARC_Lelli2016c.mrt")).read().splitlines():
    f = l.split()
    if len(f) >= 18 and f[1].lstrip("-").isdigit():
        try: T[f[0]] = dict(MHI=float(f[13]) * 1e9)
        except ValueError: pass
for nm, Rl, Vo, Vb in OS["sparc"]():
    if not (lo <= Vb <= hi): continue
    a = np.atleast_2d(np.loadtxt(os.path.join(Dd, nm + "_rotmod.dat"), comments="#")); rr = a[:, 0]
    vb2 = np.maximum(a[:, 3] * np.abs(a[:, 3]) + .5 * a[:, 4] * np.abs(a[:, 4]) + .7 * a[:, 5] * np.abs(a[:, 5]), 0); vs2 = np.maximum(.5 * a[:, 4] * np.abs(a[:, 4]) + .7 * a[:, 5] * np.abs(a[:, 5]), 0)
    gi = REF.get(int(nm[3:]), [np.nan])[0] if re.fullmatch(r"UGC\d+", nm) else np.nan
    sp.append((nm, float(np.maximum.accumulate(rr * vs2 / GH)[-1]), float(np.maximum.accumulate(rr * vb2 / GH)[-1]), T[nm]["MHI"], gi))
SMs = np.array([x[1] for x in sp]); SMb = np.array([x[2] for x in sp]); SMHI = np.array([x[3] for x in sp]); SGI = np.array([x[4] for x in sp])
UGF, SGF = np.log10(UMHI / UMs), np.log10(SMHI / SMs)                                  # the handle: log gas over stars
if SAB:                                                   # sabotage: each takes the gas over stars of the body nearest in ordinary mass in the other sample
    iu = np.array([int(np.argmin(np.abs(np.log10(SMb) - np.log10(m)))) for m in UMb]); isp = np.array([int(np.argmin(np.abs(np.log10(UMb) - np.log10(m)))) for m in SMb])
    UGF, SGF = SGF[iu], UGF[isp]
P("LBH1: late birth from gas over stars, 143 unlit ultra-diffuse galaxies against %d SPARC dwarfs of the same depth; reference %d ALFALFA-SDSS galaxies with stars and HI%s" % (len(sp), int(okg.sum()), "   SABOTAGE: gas over stars swapped" if SAB else ""))
def halo(ms, mb, rel="main", star=1.):
    ms2 = star * np.asarray(ms, float); mb2 = np.asarray(mb, float) + (star - 1) * np.asarray(ms, float)
    Mc = COLD * 10 ** FN[rel](np.log10(ms2)); r200 = U.edge(Mc + mb2, RHOC); return Mc, mb2, r200
def shape(gf, ms, mb, a0, rel="main", star=1., rho=RHO, sig=SIGC, model="dutton14", floor=None, color=None):
    Mc, mb2, r200 = halo(ms, mb, rel, star); ct = U.c_top(Mc, r200, a0); c0 = cdm(Mc + mb2, model); lms = np.log10(star * np.asarray(ms, float)); sh = math.log10(star)
    if color is None: z = zscore(lms, np.log10(10 ** gf / star), RHI - RMS, okg, sh); lc = np.log10(c0) + rho * sig * z
    else: z = zscore(lms, color, RGI, okc, sh); lc = np.log10(c0) - rho * sig * z   # redder -> earlier -> more concentrated
    sc = sig * math.sqrt(1 - rho ** 2)
    if floor: lc = np.maximum(lc, math.log10(floor))
    pun = norm.cdf((np.log10(ct) - lc) / sc); rare = norm.cdf((np.log10(ct) - np.log10(c0)) / sig)
    return dict(ct=ct, z=z, c=10 ** lc, c0=c0, pun=pun, rare=rare, Mc=Mc, mb=mb2, r200=r200)
def word(fu, fs):
    if fu >= .9 and fs >= .9: return "SORTS"
    if fu >= .5 and fs >= .5: return "HALF SORTS"
    return "DOES NOT SORT"
# ---- known answers
P(); P("known answers")
ok = sum(G["OK"]) == len(G["OK"]); P("  PAM1's checks before stage 2: %d of %d pass" % (sum(G["OK"]), len(G["OK"])))
c12 = float(CC.concentration(1e12, "200c", 0., model="dutton14")); good = abs(math.log10(c12) - 0.905) < .01; ok &= good
P("  Dutton & Maccio 2014 through colossus at 1e12/h Msun: c200 = %.2f, their fit 10^0.905 = %.2f: %s" % (c12, 10 ** .905, "holds" if good else "DOES NOT HOLD"))
sel = okg & (np.abs(RMS - 8.5) < .25); med = float(np.median((RHI - RMS)[sel])); q = norm.cdf(zscore(np.array([8.5]), np.array([med]), RHI - RMS, okg)[0]); good = abs(q - .5) < .01; ok &= good
P("  a made-up galaxy of 10^8.5 stars at the reference's median gas over stars (%d reference galaxies): q = %.3f: %s" % (int(sel.sum()), q, "holds" if good else "DOES NOT HOLD"))
for ft in ("alt", "canonical"):
    Mc, mb2, r200 = halo(UMs, UMb); ct = U.c_top(Mc, r200, U.A0[ft])
    Bp = {s: U.body(S[s], U.A0[ft], amount=COLD * 10 ** FN["main"](np.log10(S[s]["Ms"])) / (U.RATIO * S[s]["Mb"])) for s in "AC"}; ctp = np.concatenate([Bp[s]["ct"] for s in "AC"])
    g2 = bool(np.allclose(ct, ctp, rtol=1e-6)); ok &= g2; P("  %-9s c_top equals PUL1's body's for all 143 (middle %.2f): %s" % (ft, np.median(ct), "holds" if g2 else "DOES NOT HOLD"))
if not ok: P("WORD: NOT EVALUABLE, a known answer does not hold")
out = {}
hc_u, hc_s = np.isfinite(UGI), np.isfinite(SGI)
for ft in ("alt", "canonical"):
    a0 = U.A0[ft]; u = shape(UGF, UMs, UMb, a0); s_ = shape(SGF, SMs, SMb, a0); fu, fs = float(u["pun"].mean()), float(1 - s_["pun"].mean()); w = word(fu, fs); frag = []
    P(); P("%s (threshold D0 a0 = %.3e m/s^2)" % (ft, U.D0 * a0))
    P("  the 143: gas over stars middle %.1f, normal score middle %+.2f (%+.2f to %+.2f); c200 from birth middle %.2f (ordinary %.2f); c_top middle %.2f" % (np.median(10 ** UGF), np.median(u["z"]), *np.percentile(u["z"], [16, 84]), np.median(u["c"]), np.median(u["c0"]), np.median(u["ct"])))
    P("  SPARC dwarfs: gas over stars middle %.1f, normal score middle %+.2f (%+.2f to %+.2f); c200 from birth middle %.2f (ordinary %.2f); c_top middle %.2f" % (np.median(10 ** SGF), np.median(s_["z"]), *np.percentile(s_["z"], [16, 84]), np.median(s_["c"]), np.median(s_["c0"]), np.median(s_["ct"])))
    P("  share of the 143 unlit %.4f; share of SPARC dwarfs lit %.4f -> %s" % (fu, fs, w))
    P("  rows for FRAGILE:")
    rws = [("PAM1 row: despali16", dict(rel="despali16")), ("PAM1 row: baldry08", dict(rel="baldry08")), ("PAM1 row: scatter 0.2, middle", dict(rel="scatter 0.2, middle")),
           ("link rho = -0.5", dict(rho=-.5)), ("link rho = 0", dict(rho=0.)), ("scatter of log c 0.16 dex", dict(sig=.16)), ("star masses halved", dict(star=.5)), ("star masses doubled", dict(star=2.)),
           ("c-M relation of Diemer & Joyce 2019", dict(model="diemer19")), ("floor: c200 >= 2.9", dict(floor=CFLOOR))]
    for tag, kw in rws:
        u2, s2 = shape(UGF, UMs, UMb, a0, **kw), shape(SGF, SMs, SMb, a0, **kw); f1, f2 = float(u2["pun"].mean()), float(1 - s2["pun"].mean()); w2 = word(f1, f2)
        P("    %-48s 143 unlit %.4f, SPARC lit %.4f -> %s" % (tag, f1, f2, w2))
        if w2 != w: frag.append(tag)
    u2 = shape(None, UMs[hc_u], UMb[hc_u], a0, color=UGI[hc_u]); s2 = shape(None, SMs[hc_s], SMb[hc_s], a0, color=SGI[hc_s]) if hc_s.any() else None
    f1 = float(u2["pun"].mean()); f2 = float(1 - s2["pun"].mean()) if s2 is not None else float("nan"); w2 = word(f1, f2) if s2 is not None else "NO SPARC DWARF WITH A COLOUR"
    P("    %-48s 143 unlit %.4f (%d with g-i), SPARC lit %.4f (%d with g-i) -> %s" % ("colour in place of gas", f1, int(hc_u.sum()), f2, int(hc_s.sum()), w2))
    if w2 != w: frag.append("colour in place of gas")
    if frag: w += ", FRAGILE (" + "; ".join(frag) + ")"
    P("  THE WORD IN FULL: %s" % w)
    rm = float(np.median(u["rare"]))
    P("  rarity (shown, the page's line 1 in 300; gas-rich ultra-diffuse galaxies are at most 0.06 of HI dwarfs of their mass):")
    P("    an ordinary halo of the same mass at c200 <= c_top: middle chance %.2e, mean %.2e, largest %.2e, over the 143" % (rm, float(u["rare"].mean()), float(u["rare"].max())))
    P("    with scatter 0.16 dex: middle %.2e" % float(np.median(shape(UGF, UMs, UMb, a0, sig=.16)["rare"])))
    P("    -> %s; middle chance over 0.06 = %.1e" % ("RARER THAN 1 IN 300" if rm < 1 / 300. else "NOT RARER THAN 1 IN 300", rm / RARE_SHARE))
    P("    c_top below the floor of a halo born today (2.9): %d of 143; below 4: %d" % (int((u["ct"] < CFLOOR).sum()), int((u["ct"] < 4).sum())))
    need = float(np.median((np.log10(u["c"]) - np.log10(u["ct"])) / SIGC))
    P("  reach (shown): log c would have to fall a further %.2f sigma_c (middle body) beyond what gas gives, for half the 143 to be unlit" % need)
    gap = float(np.median(np.log10(u["c"])) - np.median(np.log10(s_["c"])))
    P("  shown: middle log c from birth, the 143 minus SPARC dwarfs: %+.3f dex" % gap)
    out[ft] = dict(word=w, fu=fu, fs=fs, rare_mid=rm, gap=gap, reach_sigma=need, below_floor=int((u["ct"] < CFLOOR).sum()))
    if w.startswith("SORTS"):                              # step 5 of the page
        cc = np.minimum(u["c"], u["ct"]); i0 = 0; Pp = []
        for s in "AC":
            g = S[s]; n = len(g["Mb"]); b = U.body(g, a0, amount=COLD * 10 ** FN["main"](np.log10(g["Ms"])) / (U.RATIO * g["Mb"])); r2 = b["r200"] * KPC
            Min = U.cold_in(b["Mc"], r2, cc[i0:i0 + n], b["R"]); gu = b["gN"] + U.G * Min * U.MSUN / (b["R"] * KPC) ** 2; Pp.append(np.log10(gu / b["glaw"])); i0 += n
        Pm = float(np.concatenate(Pp).mean()); mid, l_, h_ = U.MEAS[ft]["AC"]
        P("  PUL1 with each body's own c200: mean P %+.3f = %.2f of the law's pull; measured %+.3f (%+.3f to %+.3f): %s" % (Pm, 10 ** Pm, mid, l_, h_, "LANDS" if l_ <= Pm <= h_ else "DOES NOT LAND"))
        out[ft]["pul1"] = Pm
if SAB:
    base = json.load(open(os.path.join(HERE, "lbh1.json")))
    for ft in out: P("sabotage %s: gap %+.3f (main %+.3f) -> %s" % (ft, out[ft]["gap"], base[ft]["gap"], "BITES" if out[ft]["gap"] * base[ft]["gap"] < 0 else "DOES NOT BITE"))
else: json.dump(out, open(os.path.join(HERE, "lbh1.json"), "w"), indent=1)
P(); P("LBH1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(HERE, "lbh1_SAB_gas_swapped.out" if SAB else "lbh1.out"), "w").write("\n".join(LOG) + "\n")
