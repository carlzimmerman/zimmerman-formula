"""HKR1: a history rule for how much cold charge a body holds, at rest. usage: hkr1.py [mutate]
Edge r_e: where the mean density of all a body holds falls to Delta rho_m (1+z_f)^3. Reads LSS1's and OSS1's programs; fits nothing.
HKR1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, importlib.util; sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D31 = os.path.dirname(HERE)

def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
LS = load("lss1_weight", os.path.join(D31, "LSS1_small_satellites_rules_unchanged", "lss1_weight.py"))
src = open(os.path.join(D31, "OSS1_one_sound_speed", "oss1.py")).read().split("# known answers")[0]
OS = {"__file__": os.path.join(D31, "OSS1_one_sound_speed", "oss1.py"), "__name__": "oss1_lib"}; exec(compile(src, "oss1.py", "exec"), OS)
G, A0, fw = LS.G, LS.A0, LS.fw
RHO_M = 0.315 * 2.7754e11 * 0.674 ** 2 / 1e9            # Msun/kpc^3
MUT = len(sys.argv) > 1 and sys.argv[1] == "mutate"
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)

def law_cold(mb, r):
    """cold mass inside r on the rules' law, for ordinary mass mb(<r) on the grid r"""
    g = G * mb / (r * r * A0); D = LS.whole(g) - g; return np.maximum.accumulate(D * A0 * r * r / G)

def edge(mb, mc, r, delta, zf):
    thr = delta * RHO_M * (1 + zf) ** 3; rho = (mb + mc) / (4 / 3 * math.pi * r ** 3)
    i = np.flatnonzero(rho <= thr); return (int(i[0]) if len(i) else len(r) - 1), thr

def cut(mb, r, delta, zf):
    mc = law_cold(mb, r); j, _ = edge(mb, mc, r, delta, zf); out = mc.copy(); out[j:] = mc[j]; return out, float(r[j])

def sat_sig(z, delta, zf, kind="hern"):
    Ms, Rh = z["Ms"], z["Rh"]; r = np.geomspace(1e-5 * Rh, 3e4 * Rh, 30000); nu, mst = LS.stars(kind, Ms, Rh); mb = mst(r)
    mc, re = cut(mb, r, delta, zf); s = LS.spread(nu, lambda q: G * (mst(q) + np.interp(q, r, mc)) / (q * q), Rh); return s, re

def sats(delta, zfu, zfc, kind="hern"):
    Z = fw.o.satellites(); S, RE = [], []
    for z in Z:
        s, re = sat_sig(z, delta, zfc if z["classical"] else zfu, kind); S.append(s); RE.append(re / z["Rh"])
    g, n, off, _ = fw.grade(Z, S); w = "THE RULE GIVES THE WEIGHT" if abs(g) <= .10 and n <= 3 else ("TOO LIGHT" if g > 0 else "TOO HEAVY")
    return g, n, w, Z, S, RE, off

def pull_at(mbR, R, mbfun, delta, zf):
    r = np.geomspace(1e-3, 1e4, 20000); mb = mbfun(r); mc, re = cut(mb, r, delta, zf); mcF = law_cold(mb, r)
    return G * (mbR + np.interp(R, r, mc)) / R ** 2, G * (mbR + np.interp(R, r, mcF)) / R ** 2, re

def udg(delta, zf):
    M, R, _ = OS["udgs"](); d, res = [], []
    for m, rr in zip(M, R):
        gm, gF, re = pull_at(m, rr, lambda x, m=m, rr=rr: m * np.minimum(1, x / rr), delta, zf); d.append(math.log10(gm / gF)); res.append(re / rr)
    med = float(np.median(d)); w = "SLOWER AS MEASURED" if -.53 <= med <= -.22 else ("NOT SLOWER" if med > -.22 else "TOO SLOW")
    return med, w, float(np.median(res))

def sparc(delta, zf):
    U, Ru, _ = OS["udgs"](); VN = np.sqrt(OS["G"] * U / Ru); lo, hi = np.percentile(VN, [10, 90]); D = os.path.join(LS.ROOT, "real_research", "data", "sparc_data")
    res_all, res_bin, ch = [], [], []
    for nm, Rl, Vo, Vb in OS["sparc"]():
        a = np.atleast_2d(np.loadtxt(os.path.join(D, nm + "_rotmod.dat"), comments="#")); rr = a[:, 0]
        vb2 = np.maximum(a[:, 3] * np.abs(a[:, 3]) + .5 * a[:, 4] * np.abs(a[:, 4]) + .7 * a[:, 5] * np.abs(a[:, 5]), 0)
        mbp = np.maximum.accumulate(rr * vb2 / G); mbR = mbp[-1]
        f = lambda x, rr=rr, mbp=mbp: np.interp(x, np.r_[0, rr], np.r_[0, mbp])
        gm, gF, re = pull_at(mbR, Rl, f, delta, zf); x = math.log10(Vo ** 2 / Rl / gm); res_all.append(x); ch.append(math.log10(gm / gF))
        if lo <= Vb <= hi: res_bin.append(x)
    ma, mb_ = float(np.median(res_all)), float(np.median(res_bin)); w = "KEPT" if abs(ma) <= .10 and abs(mb_) <= .10 else "BROKEN"
    return ma, mb_, len(res_all), len(res_bin), float(np.min(ch)), w

def ltf1_gal(name, Ms, Re, delta, zf):
    r = np.geomspace(1e-5 * Re, 3e3 * Re, 20000); mst = LS.stars("hern", Ms, Re)[1]; mL, endL = LS.cold("L", "hern", Ms, Re, r)
    mc, re = cut(mst(r), r, delta, zf); return mL[-1], mc[-1], endL, re

# ---------- known answers
P("HKR1, history rule at rest: alt, a0 %.2f, rho_m %.3f Msun/kpc^3" % (A0, RHO_M)); ka = []
g, n, *_ = sats(1e-12, 6, 3); ka.append(abs(g - .108) <= .005 and n == 4); P("  known 1: no edge -> satellites G %+.4f, %d off (body F +0.108, 4)" % (g, n))
ka.append(abs(RHO_M - 39.71) <= .01); P("  known 2: rho_m %.3f (39.71)" % RHO_M)
r = np.geomspace(1e-5 * 3, 3e3 * 3, 20000); mL, _ = LS.cold("L", "hern", 3e10, 3., r); ka.append(abs(mL[-1] / 3.89016e11 - 1) < 1e-4); P("  known 3: 3e10 by RULES.md %.5e (3.89016e11)" % mL[-1])
if not all(ka): P("WORD: NOT EVALUABLE"); sys.exit()

DELTA = 200 * (1e4 if MUT else 1)
def part_words(delta, zfu, zfc, zfield, label, kind="hern", full=False):
    P("\n== %s: Delta %g, z_f ultra-faint %g, classical %g, field %g, stars %s" % (label, delta, zfu, zfc, zfield, kind))
    g, n, ws, Z, S, RE, off = sats(delta, zfu, zfc, kind); P("  satellites: G %+.3f (measured over predicted %.2f), %d of 26 off -> %s" % (g, 10 ** g, n, ws))
    if full:
        for i in np.argsort([z["Rh"] for z in Z]): P("     %-17s %5.0f pc  measured %5.1f  rule %5.2f  off %+5.1f  edge/Rh %7.1f" % (Z[i]["name"], 1e3 * Z[i]["Rh"], Z[i]["sig"], S[i], off[i], RE[i]))
    if MUT: return ws
    mu, wu, reu = udg(delta, zfield); P("  ultra-diffuse: median offset %+.3f, median edge / gas radius %.1f -> %s" % (mu, reu, wu))
    ma, mbn, na, nb, mn, wsp = sparc(delta, zfield); P("  SPARC: all %d %+.3f, dwarf bin %d %+.3f, largest cut of any disc %+.3f dex -> %s" % (na, ma, nb, mbn, mn, wsp))
    if full:
        for nm, Ms, Re in (("3e10", 3e10, 3.), ("1e11", 1e11, 5.)):
            mL, mc, eL, re = ltf1_gal(nm, Ms, Re, delta, zfield); P("  LTF1 galaxy %s: cold mass RULES.md %.3e (edge %.0f kpc), rule %.3e (edge %.0f kpc), ratio %.2f" % (nm, mL, eL, mc, re, mc / mL))
    return ws, wu, wsp

if MUT:
    w = part_words(DELTA, 6, 3, 1, "MUTATION Delta x 1e4"); P("\nMUTATION satellites word: %s (must be TOO LIGHT)" % w)
    open(os.path.join(HERE, "hkr1_mutate.out"), "w").write("\n".join(OUT) + "\n"); sys.exit()
W = part_words(DELTA, 6, 3, 1, "canonical row (the vote)", full=True)
P("\nWORDS: satellites %s; ultra-diffuse %s; SPARC %s" % W)
P("\n-- rows, no vote --")
part_words(100, 6, 3, 1, "Delta 100"); part_words(500, 6, 3, 1, "Delta 500"); part_words(200, 3, 3, 1, "all satellites z_f 3")
part_words(200, 6, 3, .5, "field z_f 0.5"); part_words(200, 6, 3, 2, "field z_f 2"); part_words(200, 6, 3, 1, "Plummer stars", kind="plum")
open(os.path.join(HERE, "hkr1.out"), "w").write("\n".join(OUT) + "\n")
