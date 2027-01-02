"""HSH1 (FROZEN_CRITERIA.md): does the halo's shape, read from spin (measured star sizes), sort the 143 unlit
ultra-diffuse galaxies from the lit SPARC dwarfs of the same depth?
    python3 -B hsh1.py       -> hsh1.out, hsh1.json
    python3 -B hsh1.py sab   -> hsh1_SAB_sizes_swapped.out
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import io, os, sys, json, math, contextlib, warnings
import numpy as np
from scipy.stats import norm
warnings.filterwarnings("ignore")
SAB = len(sys.argv) > 1 and sys.argv[1] == "sab"                                     # read before pam1.py resets sys.argv
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); ROOT = os.path.dirname(UP)
sys.path.insert(0, os.path.join(UP, "UNL1_bodies_below_the_threshold")); import unl1 as U
p = os.path.join(UP, "PAM1_the_patch_by_abundance", "pam1.py"); G = {"__file__": p, "__name__": "pam1_lib_run"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(p).read().split("ctx = {}")[0], p, "exec"), G)
FN, COLD, PL = G["FN"], G["L"].COLD, G["L"]
HK = os.path.join(ROOT, "closure_2026_12_31", "HKR1_history_rule_at_rest", "hkr1.py"); H_ = {"__file__": HK, "__name__": "hkr1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(HK).read().split("# ---------- known answers")[0], HK, "exec"), H_)
OS, LS, GH = H_["OS"], H_["LS"], H_["G"]
from colossus.halo import concentration as CC                                         # cosmology: the one pam1's library set
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
GS, MSUN, KPC, RHOC = U.G, U.MSUN, U.KPC, U.RHOC; HH = 0.674
# ---- frozen numbers (FROZEN_CRITERIA.md)
LAM0, SLAM = 0.035, 0.5 / math.log(10)            # spin: median, scatter of log10 lambda (Bullock 2001)
SIGC = 0.11                                        # scatter of log10 c200 at fixed mass (Dutton & Maccio 2014)
RHO = -0.32                                        # Jeeson-Daniel 2011, set on the page
FRE = 1.678                                        # half-light radius over scale length of an exponential disc
CFLOOR = 2.9                                       # c200 of a halo born today (Ludlow 2014)
def cdm(M, model="dutton14"):
    return np.array([float(CC.concentration(m * HH, "200c", 0., model=model)) for m in np.atleast_1d(M)])
# ---- the two samples (as BSS1)
S = U.hbm4.load(); UMs = np.concatenate([S[s]["Ms"] for s in "AC"]); UMb = np.concatenate([S[s]["Mb"] for s in "AC"])
URe = np.concatenate([S[s]["R"] for s in "AC"]) / 3.      # the loader's R is three times the measured half-light radius
UMHI = np.concatenate([S[s]["MHI"] for s in "AC"]); URHI = np.concatenate([S[s]["r50"] for s in "AC"]) / (0.664563806777217 * 0.5)   # from the size-mass relation only
Uo, Ru, _ = OS["udgs"](); VN = np.sqrt(OS["G"] * Uo / Ru); lo, hi = np.percentile(VN, [10, 90]); Dd = os.path.join(LS.ROOT, "real_research", "data", "sparc_data"); sp = []
T = {}
for l in open(os.path.join(LS.ROOT, "real_research", "data", "SPARC_Lelli2016c.mrt")).read().splitlines():
    f = l.split()
    if len(f) >= 18 and f[1].lstrip("-").isdigit():
        try: T[f[0]] = dict(Reff=float(f[9]), Rdisk=float(f[11]), MHI=float(f[13]) * 1e9, RHI=float(f[14]))
        except ValueError: pass
for nm, Rl, Vo, Vb in OS["sparc"]():
    if not (lo <= Vb <= hi): continue
    a = np.atleast_2d(np.loadtxt(os.path.join(Dd, nm + "_rotmod.dat"), comments="#")); rr = a[:, 0]
    vb2 = np.maximum(a[:, 3] * np.abs(a[:, 3]) + .5 * a[:, 4] * np.abs(a[:, 4]) + .7 * a[:, 5] * np.abs(a[:, 5]), 0); vs2 = np.maximum(.5 * a[:, 4] * np.abs(a[:, 4]) + .7 * a[:, 5] * np.abs(a[:, 5]), 0)
    sp.append((nm, float(np.maximum.accumulate(rr * vs2 / GH)[-1]), float(np.maximum.accumulate(rr * vb2 / GH)[-1]), T[nm]))
SMs = np.array([x[1] for x in sp]); SMb = np.array([x[2] for x in sp]); SRe = np.array([x[3]["Reff"] for x in sp])
SRd = np.array([x[3]["Rdisk"] for x in sp]); SRHI = np.array([x[3]["RHI"] for x in sp]); SMHI = np.array([x[3]["MHI"] for x in sp])
if SAB:                                                   # sabotage: each ultra-diffuse galaxy takes the size of the SPARC dwarf nearest in ordinary mass, and back
    iu = np.array([int(np.argmin(np.abs(np.log10(SMb) - np.log10(m)))) for m in UMb]); isp = np.array([int(np.argmin(np.abs(np.log10(UMb) - np.log10(m)))) for m in SMb])
    URe, SRe = SRe[iu], URe[isp]
P("HSH1: the halo's spin, 143 unlit ultra-diffuse galaxies against %d SPARC dwarfs of the same depth%s" % (len(sp), "   SABOTAGE: sizes swapped" if SAB else ""))
# ---- per body
def halo(ms, mb, rel="main", star=1.):
    ms2 = star * np.asarray(ms, float); mb2 = np.asarray(mb, float) + (star - 1) * np.asarray(ms, float)
    Mc = COLD * 10 ** FN[rel](np.log10(ms2)); r200 = U.edge(Mc + mb2, RHOC); return Mc, mb2, r200
def spin(Re, r200): return math.sqrt(2) * Re * KPC / (FRE * r200)          # Mo, Mao & White with f_c = f_R = 1
def shape(Re, ms, mb, a0, rel="main", star=1., rho=RHO, sig=SIGC, model="dutton14"):
    Mc, mb2, r200 = halo(ms, mb, rel, star); ct = U.c_top(Mc, r200, a0); lam = spin(Re, r200)
    c0 = cdm(Mc + mb2, model); s = rho * sig / SLAM; lc = np.log10(c0) + s * (np.log10(lam) - math.log10(LAM0)); sc = sig * math.sqrt(1 - rho ** 2)
    pun = norm.cdf((np.log10(ct) - lc) / sc)              # chance the halo's c200 lies below c_top: unlit
    rare = norm.cdf((np.log10(ct) - np.log10(c0)) / sig)   # the same for an ordinary halo of that mass, spin not known
    return dict(ct=ct, lam=lam, c=10 ** lc, c0=c0, pun=pun, rare=rare, Mc=Mc, mb=mb2, r200=r200)
def word(fu, fs):
    if fu >= .9 and fs >= .9: return "SORTS"
    if fu >= .5 and fs >= .5: return "HALF SORTS"
    return "DOES NOT SORT"
# ---- known answers
P(); P("known answers")
ok = sum(G["OK"]) == len(G["OK"]); P("  PAM1's checks before stage 2: %d of %d pass" % (sum(G["OK"]), len(G["OK"])))
c12 = float(cdm(np.array([1e12 / HH]))[0]); good = abs(math.log10(c12) - 0.905) < .01; ok &= good
P("  Dutton & Maccio 2014 through colossus at 1e12/h Msun: c200 = %.2f, their fit 10^0.905 = %.2f: %s" % (c12, 10 ** .905, "holds" if good else "DOES NOT HOLD"))
r = 100 * KPC; lam = spin(LAM0 * 100 * FRE / math.sqrt(2), r); good = abs(lam - LAM0) < 1e-9; ok &= good
P("  spin round trip, Re = lambda r200 x 1.678/sqrt2 gives back lambda = %.4f: %s" % (lam, "holds" if good else "DOES NOT HOLD"))
for ft in ("alt", "canonical"):
    Mc, mb2, r200 = halo(UMs, UMb); ct = U.c_top(Mc, r200, U.A0[ft]); mp = U.mid_pull(Mc, r200, ct) / (U.D0 * U.A0[ft]); good = bool(np.all(np.abs(mp - 1) < 1e-3)); ok &= good
    Bp = {s: U.body(S[s], U.A0[ft], amount=COLD * 10 ** FN["main"](np.log10(S[s]["Ms"])) / (U.RATIO * S[s]["Mb"])) for s in "AC"}; ctp = np.concatenate([Bp[s]["ct"] for s in "AC"])
    g2 = bool(np.allclose(ct, ctp, rtol=1e-6)); ok &= g2
    P("  %-9s middle pull at c_top over D0 a0 = 1 for all 143: %s; c_top equals PUL1's body's (middle %.2f): %s" % (ft, "holds" if good else "DOES NOT HOLD", np.median(ct), "holds" if g2 else "DOES NOT HOLD"))
if not ok: P("WORD: NOT EVALUABLE, a known answer does not hold")
out = {}
for ft in ("alt", "canonical"):
    a0 = U.A0[ft]; u = shape(URe, UMs, UMb, a0); s_ = shape(SRe, SMs, SMb, a0); fu, fs = float(u["pun"].mean()), float(1 - s_["pun"].mean()); w = word(fu, fs); frag = []
    P(); P("%s (threshold D0 a0 = %.3e m/s^2)" % (ft, U.D0 * a0))
    P("  the 143: spin middle %.3f (%.3f to %.3f); c200 from spin middle %.2f (ordinary at their mass %.2f); c_top middle %.2f" % (np.median(u["lam"]), *np.percentile(u["lam"], [16, 84]), np.median(u["c"]), np.median(u["c0"]), np.median(u["ct"])))
    P("  SPARC dwarfs: spin middle %.3f (%.3f to %.3f); c200 from spin middle %.2f (ordinary %.2f); c_top middle %.2f" % (np.median(s_["lam"]), *np.percentile(s_["lam"], [16, 84]), np.median(s_["c"]), np.median(s_["c0"]), np.median(s_["ct"])))
    P("  share of the 143 unlit %.4f; share of SPARC dwarfs lit %.4f -> %s" % (fu, fs, w))
    P("  rows for FRAGILE:")
    rws = [("PAM1 row: despali16", dict(rel="despali16")), ("PAM1 row: baldry08", dict(rel="baldry08")), ("PAM1 row: scatter 0.2, middle", dict(rel="scatter 0.2, middle")),
           ("spin slope 0 (no link)", dict(rho=0.)), ("spin slope doubled", dict(rho=2 * RHO)), ("spin link as strong as can be (rho = -1 + 1e-6)", dict(rho=-1 + 1e-6)),
           ("scatter of log c 0.16 dex", dict(sig=.16)), ("star masses halved", dict(star=.5)), ("star masses doubled", dict(star=2.)), ("c-M relation of Diemer & Joyce 2019", dict(model="diemer19"))]
    for tag, kw in rws:
        u2, s2 = shape(URe, UMs, UMb, a0, **kw), shape(SRe, SMs, SMb, a0, **kw); f1, f2 = float(u2["pun"].mean()), float(1 - s2["pun"].mean()); w2 = word(f1, f2)
        P("    %-48s 143 unlit %.4f, SPARC lit %.4f -> %s" % (tag, f1, f2, w2))
        if w2 != w: frag.append(tag)
    if frag: w += ", FRAGILE (" + "; ".join(frag) + ")"
    P("  THE WORD IN FULL: %s" % w)
    rm = float(np.median(u["rare"]))
    P("  rarity (shown, the page's line 1 in 300; gas-rich ultra-diffuse galaxies are at most 0.06 of HI dwarfs of their mass):")
    P("    an ordinary halo of the same mass at c200 <= c_top: middle chance %.2e, mean %.2e, largest %.2e, over the 143" % (rm, float(u["rare"].mean()), float(u["rare"].max())))
    P("    with scatter 0.16 dex: middle %.2e" % float(np.median(shape(URe, UMs, UMb, a0, sig=.16)["rare"])))
    P("    -> %s; middle chance over 0.06 = %.1e" % ("RARER THAN 1 IN 300" if rm < 1 / 300. else "NOT RARER THAN 1 IN 300", rm / .06))
    need = None
    for rr_ in np.linspace(0, -.999, 1000):
        if shape(URe, UMs, UMb, a0, rho=rr_)["pun"].mean() >= .5: need = rr_; break
    P("  reach (shown): the correlation that would make half the 143 unlit: %s" % ("none down to -0.999" if need is None else "%.3f" % need))
    lamS_d = spin(SRd * FRE, s_["r200"]); lamU_g = spin(URHI / 2, u["r200"]); lamS_g = spin(SRHI / 2, s_["r200"])
    P("  shown: SPARC spin from the disc scale length (x 1.678): middle %.3f; from HI radii (half RHI as a half-size): SPARC measured %.3f, the 143 from the size-mass relation only %.3f" % (np.median(lamS_d), np.median(lamS_g), np.median(lamU_g)))
    P("  shown: middle log c from spin, the 143 minus SPARC dwarfs: %+.3f dex" % (np.median(np.log10(u["c"])) - np.median(np.log10(s_["c"]))))
    out[ft] = dict(word=w, fu=fu, fs=fs, rare_mid=rm, gap=float(np.median(np.log10(u["c"])) - np.median(np.log10(s_["c"]))), need=need)
    if w.startswith("SORTS"):                              # step 5 of the page: PUL1's pull with each body's own c200
        Bd = {}; P("  PUL1 with each body's own c200 (min of spin's c and c_top):")
        cc = np.minimum(u["c"], u["ct"]); i0 = 0; Pp = []
        for s in "AC":
            g = S[s]; n = len(g["Mb"]); b = U.body(g, a0, amount=COLD * 10 ** FN["main"](np.log10(g["Ms"])) / (U.RATIO * g["Mb"])); r2 = b["r200"] * KPC
            Min = U.cold_in(b["Mc"], r2, cc[i0:i0 + n], b["R"]); gu = b["gN"] + GS * Min * MSUN / (b["R"] * KPC) ** 2; Pp.append(np.log10(gu / b["glaw"])); i0 += n
        Pm = float(np.concatenate(Pp).mean()); mid, l_, h_ = U.MEAS[ft]["AC"]
        P("    mean P %+.3f = %.2f of the law's pull; measured %+.3f (%+.3f to %+.3f): %s" % (Pm, 10 ** Pm, mid, l_, h_, "LANDS" if l_ <= Pm <= h_ else "DOES NOT LAND"))
        out[ft]["pul1"] = Pm
if SAB:
    base = json.load(open(os.path.join(HERE, "hsh1.json")))
    for ft in out: P("sabotage %s: gap %+.3f (main %+.3f) -> %s" % (ft, out[ft]["gap"], base[ft]["gap"], "BITES" if out[ft]["gap"] * base[ft]["gap"] < 0 else "DOES NOT BITE"))
else: json.dump(out, open(os.path.join(HERE, "hsh1.json"), "w"), indent=1)
P(); P("HSH1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(HERE, "hsh1_SAB_sizes_swapped.out" if SAB else "hsh1.out"), "w").write("\n".join(LOG) + "\n")
