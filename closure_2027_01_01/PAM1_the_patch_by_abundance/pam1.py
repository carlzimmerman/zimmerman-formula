#!/usr/bin/env python3
"""PAM1 (FROZEN_CRITERIA.md, aa0e7de354; DEPARTURES.md 1, 2): the patch by abundance. cold = (5.41/6.41) x patch, patches counted by colossus (Tinker 2008),
galaxies by GAMA (Baldry 2012), matched by rank. Stage 1: the 26 satellites at rest with SSP1's grader through MTL1's program (as CPT1 does).
Stage 2: Milky Way window, lone light and ultra-diffuse galaxies by EVP1's graders (layout B, CAN1's e1.py), SPARC by HKR1's sparc() with a cap in place of its edge.
python3 -B pam1.py
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import io, contextlib, math, os, sys
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import erfc
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, HERE)
import pam1_lib as L
from colossus.lss import peaks
LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))
P("PAM1: cold = %.4f x patch; patches Tinker 2008 (colossus, Omega_m %.3f, h %.3f, flat; sigma_8 0.811, n_s 0.965 borrowed from the same Planck fit), galaxies Baldry 2012, matched by rank" % (L.COLD, L.OM, L.H))

# ================= known answers on the count and the match
P("\nknown answers, the count and the match")
for lo in (-6., 0., 6., 10.):
    lg = np.arange(lo, 18., .002); sh = (10 ** lg * L.dn_dlgM("press74", lg)).sum() * .002 / L.RHO_M; th = erfc(1.686 / math.sqrt(2) / L.CO.sigma(peaks.lagrangianR(10 ** lo * L.H), 0.))
    check("K1 (departure 1) Press and Schechter from 1e%g Msun up: share %.5f, erfc(1.686/(sqrt 2 sigma)) %.5f" % (lo, sh, th), abs(sh / th - 1) < .01)
lg6 = np.arange(6., 18., .002); P("  shown: share of all matter in patches from 1e6 Msun up: Press-Schechter %.3f, Tinker 2008 %.3f, Despali 2016 %.3f" % tuple((10 ** lg6 * L.dn_dlgM(m, lg6)).sum() * .002 / L.RHO_M for m in ("press74", "tinker08", "despali16")))
DN = {m: L.dn_dlgM(m) for m in ("tinker08", "despali16")}; SM = {s: L.smf(s, L.LGS) for s in ("baldry12", "baldry08")}
toy = np.where(L.LGH < 12, math.log10(2e10) + 1.9 * (L.LGH - 12), math.log10(2e10) + .5 * (L.LGH - 12)); slope = np.where(L.LGH < 12, 1.9, .5)
toy_smf = np.interp(L.LGS, toy, DN["tinker08"] / slope, left=0., right=0.); win = (L.LGS >= 7) & (L.LGS <= 11.5); lgw = L.patch_of(L.LGS[win], toy)
got = L.match(DN["tinker08"], toy_smf); d = np.abs(L.patch_of(L.LGS[win], got) - lgw); check("K2 rank match of a made-up count (slope 1.9 below 1e12, 0.5 above) returns its relation: worst %.4f dex over stars 1e7 to 10^11.5" % d.max(), d.max() < .01)
toy_s = L.convolve(DN["tinker08"], toy, .2); rs, miss = L.deconvolve(DN["tinker08"], toy_s, .2); k = (toy > 7) & (toy < 11.5); d3 = np.nanmax(np.abs(rs[k] - toy[k]))
check("K3 the same with 0.2 dex scatter put in: deconvolution returns the middle relation to %.4f dex, count back to %.4f" % (d3, miss), d3 < .03 and miss < .02)

# ================= the relations: log stars -> log patch
REL = {"main": L.match(DN["tinker08"], SM["baldry12"]), "despali16": L.match(DN["despali16"], SM["baldry12"]), "baldry08": L.match(DN["tinker08"], SM["baldry08"])}
rsc, _ = L.deconvolve(DN["tinker08"], SM["baldry12"], .2); rr_ = L.convolve(DN["tinker08"], rsc, .2) / SM["baldry12"] - 1; wv = lambda a, b: float(np.max(np.abs(rr_[(L.LGS >= a) & (L.LGS <= b)])))
check("the rank match with 0.2 dex scatter gives GAMA's count back to %.4f over stars 1e7 to 10^11.2 (departure 3; under 0.02)" % wv(7, 11.2), wv(7, 11.2) < .02)
P("  shown (departure 3): miss at 10^11.3 %.3f, at 10^11.5 %.3f" % tuple(float(abs(rr_[np.argmin(abs(L.LGS - x))])) for x in (11.3, 11.5)))
TAB = np.arange(0., 12.6, .01)
def table(rel, sig, q): return L.patch_at_stars(TAB, DN["tinker08"], rel, sig, q)[:, 0]
sg = .2 + .2 * np.maximum(0., 11.5 - L.LGH)
FN = {k: (lambda x, r=r: L.patch_of(x, r)) for k, r in REL.items()}
for k, t in (("scatter 0.2, middle", table(rsc, .2, (.5,))), ("scatter 0.2, lower 16 per cent", table(rsc, .2, (.16,))),
             ("Garrison-Kimmel 2017 eq. 5, scatter 0.2, slope 1.85", table(L.gk17(L.LGH, .14 * .04 + .14 * .2 + 1.79), .2, (.5,))),
             ("Garrison-Kimmel 2017 eq. 7, scatter growing (nu -0.2), slope 1.97", table(L.gk17(L.LGH, .25 * .04 + 1.37 * .2 + 1.69), sg, (.5,)))):
    FN[k] = lambda x, t=t: np.interp(x, TAB, t)
FN["Garrison-Kimmel 2014 eq. 4"] = lambda x: L.patch_of(x, L.gk14(L.LGH))
k = (L.LGS > 3) & (L.LGS < 7.5); sl = np.polyfit(L.LGS[k], FN["main"](L.LGS[k]), 1)[0]; P("  slope of stars on patch, stars 1e3 to 10^7.5, main: %.3f (Garrison-Kimmel 2014: 1.92)" % (1 / sl))
for x in (3., 6., 8., 10., 10.73, 11.): P("  stars 1e%-5g patch: main 10^%.2f, Despali 10^%.2f, Baldry 2008 10^%.2f, scatter middle 10^%.2f, GK14 10^%.2f" % (x, FN["main"](x), FN["despali16"](x), FN["baldry08"](x), FN["scatter 0.2, middle"](x), FN["Garrison-Kimmel 2014 eq. 4"](x)))

# ================= stage 1: the 26 satellites at rest
P("\nSTAGE 1: the 26 small satellites at rest (alt votes), SSP1's grader through MTL1's program")
p = os.path.join(ROOT, "closure_2027_01_01", "MTL1_what_the_metals_say_was_lost", "mtl1.py"); sys.argv = ["mtl1.py"]; M = {"__file__": p, "__name__": "mtl1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(p).read().split('P("MTL1: cold field')[0], p, "exec"), M)
row, name, Zs, NEED, amount = M["row"], M["name"], M["Zs"], M["NEED"], M["amount"]; MS = np.array([z["Ms"] for z in Zs]); LMS = np.log10(MS); MET = np.array([amount(n) for n in name])
e = row("", [1e12] * 26, show=False); check("K4 X = 1e12 for all gives back SSP1's row: G %+.3f, %d far off (+0.078, 3)" % e[:2], abs(e[0] - .078) < .0015 and e[1] == 3)
e = row("", list(MET), show=False); check("K4 MTL1's metal amounts give back MTL1's main row: G %+.3f, %d far off (+0.086, 3)" % e[:2], abs(e[0] - .086) < .0015 and e[1] == 3)
def sat(lab, X, foot="alt"):
    g, n, w, s, off = row("", list(X), foot, show=False); below = int((np.asarray(X) < MET).sum())
    word = "THE PATCH DOES NOT PAY" if not (w == "THE WEIGHT COMES OUT" and abs(g - .078) <= .02) else "PATCH SMALLER THAN WHAT GOT IN" if below else "THE PATCH PAYS FOR THEM"
    P("  %-66s G %+.3f (%.2f), %2d far off, %s; under its metals %d of 26 -> %s" % (lab, g, 10 ** g, n, w, below, word)); return word, s
Xs = {k: L.X_of(LMS, f(LMS), MS) for k, f in FN.items()}
W1, s1 = sat("main: Tinker 2008, Baldry 2012, no scatter", Xs["main"])
fr1 = []
for k in ("despali16", "baldry08", "scatter 0.2, middle"):
    w, _ = sat("row: " + k, Xs[k]); fr1 += [k] * (w != W1)
P("  shown:")
for k in ("scatter 0.2, lower 16 per cent", "Garrison-Kimmel 2014 eq. 4", "Garrison-Kimmel 2017 eq. 5, scatter 0.2, slope 1.85", "Garrison-Kimmel 2017 eq. 7, scatter growing (nu -0.2), slope 1.97"): sat(k, Xs[k])
sat("canonical, main", Xs["main"], "canonical")
P("\n  satellite          stars, Msun  patch main   X main    X scatter 16%%  X metals (MTL1)  patch/metals   X needed 2 %%, 10 %%   speed by the rule, measured")
for i in sorted(range(26), key=lambda i: -MS[i]):
    n = name[i]; a, b = NEED[n]; P("  %-17s %10.3g   10^%5.2f  %8.0f   %8.0f         %7.0f        %7.1f      %5d %5d      %5.2f   %4.1f +- %.1f" % (n, MS[i], FN["main"](LMS[i]), Xs["main"][i], Xs["scatter 0.2, lower 16 per cent"][i], MET[i], Xs["main"][i] / MET[i], a, b, s1[i], Zs[i]["sig"], Zs[i]["esig"]))
for k in ("main", "scatter 0.2, lower 16 per cent"): P("  %s: enough for 2 per cent %d of 26, for 10 per cent %d; patch over metals, least %.1f" % (k, sum(x >= NEED[n][0] for n, x in zip(name, Xs[k])), sum(x >= NEED[n][1] for n, x in zip(name, Xs[k])), min(Xs[k] / MET)))
P("\n  sabotage")
order = np.argsort(LMS); pr = np.sort(FN["main"](LMS)); lrev = np.empty(26); lrev[order] = pr[::-1]
w, _ = sat("S1 ranks reversed among the 26 (must not pay)", L.X_of(LMS, lrev, MS)); check("S1 bites: %s" % w, w != "THE PATCH PAYS FOR THEM")
rng = np.random.default_rng(20270101); bite = 0
for j in range(10):
    lsh = np.empty(26); lsh[order] = pr[rng.permutation(26)]; w, _ = sat("S2 shuffle %d" % (j + 1), L.X_of(LMS, lsh, MS)); bite += w != "THE PATCH PAYS FOR THEM"
P("  S2: %d of 10 shuffles do not pay (at least 8 must)%s" % (bite, "" if bite >= 8 else ": THE TEST CANNOT TELL RANKS APART WELL")); OK.append(bite >= 8)
P("STAGE 1 WORD (alt): %s%s" % (W1, ", FRAGILE (%s)" % "; ".join(fr1) if fr1 else ""))

# ================= stage 2: the field
P("\nSTAGE 2: the field, each part its own word (alt votes; canonical shown)")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_28", "EVP1_every_part_at_once"))
with contextlib.redirect_stdout(io.StringIO()): import evp1_lib as E       # EVP1's graders, read only
D0, EPS, MB = .0740741, .003, 6.6814e10
def Dc(g):                                 # CAN1 e1.py: cold pull over a0 from the ordinary pull over a0
    a, b = 1 - EPS, EPS + g; e = (b + np.sqrt(b * b + 4 * a * g)) / (2 * a)
    return np.where(e / (1 + e) >= D0, e / (1 + e) + EPS * e, D0 + EPS * (g + D0) / (1 - EPS))
cold = lambda Mo, r, a0: Dc(E.GK * Mo / r ** 2 / a0) * a0 * r * r / E.GK
def floor(gs, gg, Mo, s, r, Pp, a0, z=0.): g = gs + gg; return g + np.minimum(Dc(g / a0) * a0, E.GK * E.supply(Mo, s, Pp) * Mo / r ** 2)      # layout B, CAN1 e1.py
ORIG = E.supply; E.pull = floor
def light(f, Pp):                          # CAN1 e1.py's light(): near, far over near in errors (forecast less measured)
    o = E.OBS[f]; c = o["cov"]; n, a, b = E.lone(Pp, f); q = b / a
    return (n - o["h"]) / math.hypot(o["eh"], .12), (q * o["near"] - o["far"]) / math.hypot(math.sqrt(c[1, 1] - 2 * q * c[0, 1] + q * q * c[0, 0]), E.LI["SYS"]), n, q
A0 = E.AK; P18 = dict(E.base, X0=18.)
for f, want in (("alt", (-.6, -.4)), ("canonical", (-.7, 0.))):
    zn, zq, _, _ = light(f, P18); mw = min(MB * 19, MB + float(cold(MB, 221.6, A0[f]))); zm = (mw / 1e12 - 1.24) / .19
    check("K5 %s, X = 18, way B: near %+.2f, far over near %+.2f, Milky Way %+.2f errors (CAN1: %+.1f, %+.1f, +0.2)" % (f, zn, zq, zm, want[0], want[1]), abs(zn - want[0]) <= .1 and abs(zq - want[1]) <= .1 and abs(zm - .2) <= .1)
ctx = {}
def xfield(Mo, s):
    Mo = np.asarray(Mo, float); st = np.maximum(np.asarray(s, float), 1e-3) * Mo; return L.X_of(None, ctx["fn"](np.log10(st)), Mo)
E.supply = lambda Mo, s, Pp: xfield(Mo, s); PX = dict(E.base, X0=1.)
HK = os.path.join(ROOT, "closure_2026_12_31", "HKR1_history_rule_at_rest", "hkr1.py"); H_ = {"__file__": HK, "__name__": "hkr1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(HK).read().split("# ---------- known answers")[0], HK, "exec"), H_)
OS, LS = H_["OS"], H_["LS"]; GH = H_["G"]
def sparc(capped=True):
    """HKR1's sparc(), the charge on the law capped at X times the disc's ordinary mass in place of HKR1's edge"""
    U_, Ru, _ = OS["udgs"](); VN = np.sqrt(OS["G"] * U_ / Ru); lo, hi = np.percentile(VN, [10, 90]); Dd = os.path.join(LS.ROOT, "real_research", "data", "sparc_data"); ra, rb, ch = [], [], []
    for nm, Rl, Vo, Vb in OS["sparc"]():
        a = np.atleast_2d(np.loadtxt(os.path.join(Dd, nm + "_rotmod.dat"), comments="#")); rr = a[:, 0]
        vb2 = np.maximum(a[:, 3] * np.abs(a[:, 3]) + .5 * a[:, 4] * np.abs(a[:, 4]) + .7 * a[:, 5] * np.abs(a[:, 5]), 0); vs2 = np.maximum(.5 * a[:, 4] * np.abs(a[:, 4]) + .7 * a[:, 5] * np.abs(a[:, 5]), 0)
        mbp = np.maximum.accumulate(rr * vb2 / GH); mbR = mbp[-1]; ms = float(np.maximum.accumulate(rr * vs2 / GH)[-1])
        r = np.geomspace(1e-3, 1e4, 20000); mb = np.interp(r, np.r_[0, rr], np.r_[0, mbp]); mc = H_["law_cold"](mb, r)
        cap = float(xfield(mbR, min(max(ms / mbR, 1e-3), 1.))) * mbR if capped else np.inf; mcc = np.minimum(mc, cap)
        gm, gF = GH * (mbR + np.interp(Rl, r, mcc)) / Rl ** 2, GH * (mbR + np.interp(Rl, r, mc)) / Rl ** 2; x = math.log10(Vo ** 2 / Rl / gm); ra.append(x); ch.append(math.log10(gm / gF))
        if lo <= Vb <= hi: rb.append(x)
    ma, mb_ = float(np.median(ra)), float(np.median(rb)); return ma, mb_, len(ra), len(rb), float(np.min(ch)), "KEPT" if abs(ma) <= .10 and abs(mb_) <= .10 else "BROKEN"
ctx["fn"] = FN["main"]; q = sparc(False); check("K5 HKR1's sparc() with no cap gives back all %+.3f, dwarfs %+.3f (-0.052, -0.038)" % (q[0], q[1]), abs(q[0] + .052) < .0015 and abs(q[1] + .038) < .0015)
def mstar_of(lgs):                          # ordinary mass whose stars (EVP1's share) are 10^lgs
    g = np.linspace(6, 13, 7001); return float(np.interp(lgs, np.log10(E.share(10 ** g) * 10 ** g), 10 ** g))
UAC = E.U["AC"]; MSTAR_MW = 5.4e10
def field(lab, fn, feet=("alt", "canonical"), show_all=False):
    ctx["fn"] = fn; out = {}
    Xmw = float(L.X_of(None, fn(math.log10(MSTAR_MW)), MB)); wmw = "PASSES" if 11.9 <= Xmw <= 23.2 else "FAILS"
    for f in feet:
        g, v = E.grade(PX, f, raw=True); zn, zq, n, qq = light(f, PX); wl = "PASSES" if g["p5"] <= 1 and g["p6"] <= 1 else "FAILS"; wu = "BROKEN" if g["p3"] > 1 else "NOT BROKEN"
        P("  %-9s %-40s Milky Way X %5.1f (11.9 to 23.2) %s | light: near %+.2f, KiDS in 0.3 Mpc %+.2f, far over near %+.2f errors; parts 5, 6 over their lines %.2f, %.2f -> %s | ultra-diffuse part 3 %.2f (offset %+.3f) -> %s" % (f, lab, Xmw, wmw, zn, v["zk"], zq, g["p5"], g["p6"], wl, g["p3"], v["p3"], wu))
        if show_all: P("            SPARC by EVP1: scatter over its line %.2f, gas-rich dwarfs with curves %.2f; Milky Way part 8 %.2f; share of all charge (part 19) %.2f" % (g["p1"], g["p1b"], g["p8"], g["p19"]))
        out[f] = (wmw, wl, wu)
    sp = sparc(); P("  %-9s %-40s SPARC by HKR1's grader, capped: all %d %+.3f, dwarfs %d %+.3f, largest cut %+.3f dex -> %s" % ("alt", lab, sp[2], sp[0], sp[3], sp[1], sp[4], sp[5]))
    return out, sp[5], Xmw
o2, wsp, Xmw = field("main: Tinker 2008, Baldry 2012", FN["main"], show_all=True)
Wm, Wl, Wu = o2["alt"]; frag = {"Milky Way": [], "light": [], "SPARC": [], "ultra-diffuse": []}
for k in ("despali16", "baldry08", "scatter 0.2, middle"):
    o, s_, _ = field("row: " + k, FN[k], feet=("alt",)); a = o["alt"]
    for part, x, y in (("Milky Way", a[0], Wm), ("light", a[1], Wl), ("ultra-diffuse", a[2], Wu), ("SPARC", s_, wsp)): frag[part] += [k] * (x != y)
P("  shown:"); field("scatter 0.2, lower 16 per cent", FN["scatter 0.2, lower 16 per cent"], feet=("alt",))
ctx["fn"] = FN["main"]
for x in (10., math.log10(3e10), 11.): mo = mstar_of(x); P("  GWP16's window (alt 14 to 42, canonical 14 to 34): stars 1e%.2f, ordinary %.2e: X main %.1f, scatter middle %.1f" % (x, mo, float(L.X_of(None, FN["main"](x), mo)), float(L.X_of(None, FN["scatter 0.2, middle"](x), mo))))
lu = float(np.median(np.log10(UAC["Ms"]))); mu = float(np.median(UAC["Mb"])); P("  ultra-diffuse, 143: middle stars 1e%.2f, middle ordinary %.2e: X main %.1f (measured 2.1, 1.1 to 3.6)" % (lu, mu, float(L.X_of(None, FN["main"](lu), mu))))
P("  Milky Way with stars 6.08e10 in place of 5.4e10: X main %.1f" % float(L.X_of(None, FN["main"](math.log10(6.08e10)), MB)))
P("\n  sabotage S1, stage 2: each body given the patch of the stars mirrored in 1e7 to 1e12 (10^(19 - log stars))")
o, s_, xm = field("S1 mirrored", lambda x: FN["main"](19. - np.asarray(x)), feet=("alt",)); check("S1 bites on the Milky Way: X %.2f out of its window" % xm, not (11.9 <= xm <= 23.2))
E.supply = ORIG
fw_ = lambda part, w: "%s%s" % (w, ", FRAGILE (%s)" % "; ".join(frag[part]) if frag[part] else "")
P("\nSTAGE 2 WORDS (alt): Milky Way %s; light of lone galaxies %s; SPARC %s; gas-rich ultra-diffuse galaxies %s" % (fw_("Milky Way", Wm), fw_("light", Wl), fw_("SPARC", wsp), fw_("ultra-diffuse", Wu)))
P("  canonical, shown: Milky Way %s; light %s; ultra-diffuse %s" % o2["canonical"])
P("\nchecks: %d of %d pass%s" % (sum(OK), len(OK), "" if all(OK) else "   -> WORDS NOT EVALUABLE"))
P("PAM1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(HERE, "pam1.out"), "w").write("\n".join(LOG) + "\n")
