"""SSP1 (FROZEN_CRITERIA.md): the 26 satellites at rest with their stars laid out as measured: Sersic index of Munoz and others 2018, round-equivalent
half-light radius. Reads HKR1's, LSS1's and FWT1's programs and SDR1's table; fits nothing.   usage: python3 -B ssp1.py [double|halve]
SSP1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, csv, math; sys.dont_write_bytecode = True
import numpy as np
from scipy.special import gammaincinv, k0
HERE = os.path.dirname(os.path.abspath(__file__)); D31 = os.path.dirname(HERE)
src = open(os.path.join(D31, "HKR1_history_rule_at_rest", "hkr1.py")).read().split("# ---------- known answers")[0]
H = {"__file__": os.path.join(D31, "HKR1_history_rule_at_rest", "hkr1.py"), "__name__": "hkr1_lib"}; av, sys.argv = sys.argv, ["hkr1.py"]; exec(compile(src, "hkr1.py", "exec"), H); sys.argv = av
LS, fw, G, A0 = H["LS"], H["fw"], H["G"], H["A0"]; SAB = sys.argv[1] if len(sys.argv) > 1 else ""
T = {x["key"]: x for x in csv.DictReader(open(os.path.join(LS.ROOT, "_external_data", "sdr1", "lvdb_dwarf_mw.csv")))}
LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))
num = lambda s: float(s) if s not in ("", None) else float("nan")


def sersic(n, Rh):
    """round body whose projection is exp(-b (R/Rh)^(1/n)): density on a grid (Abel, R = r cosh u) and share of the stars inside r"""
    b = gammaincinv(2 * n, .5); r = np.geomspace(1e-5, .999 * (600 / b) ** n, 6000); nu = np.zeros_like(r)
    for i, x in enumerate(r):
        u = np.linspace(0, math.acosh((700 / b) ** n / x), 4001); c = x * np.cosh(u); f = b / (n * c) * c ** (1 / n) * np.exp(-b * c ** (1 / n)); nu[i] = np.sum(.5 * (f[1:] + f[:-1]) * np.diff(u)) / math.pi
    m = np.r_[0, np.cumsum(.5 * (nu[1:] * r[1:] ** 3 + nu[:-1] * r[:-1] ** 3) * np.diff(np.log(r)))] + nu[0] * r[0] ** 3 / 3; m /= m[-1]
    ln = np.log(nu); return (lambda q: np.where(q / Rh <= r[-1], np.exp(np.interp(np.log(q / Rh), np.log(r), ln)), 0.)), (lambda q: np.interp(np.log(q / Rh), np.log(r), m, left=0., right=1.))
MEM = {}
def layout(z, kind):
    """density and mass of the stars: 'hern', 'plum' (LSS1's) or a number, the Sersic index"""
    if isinstance(kind, str): return LS.stars(kind, z["Ms"], z["Rh"])
    k = (round(kind, 6), z["Rh"]); MEM.setdefault(k, sersic(*k)); nu, m = MEM[k]; return nu, (lambda q: z["Ms"] * m(q))
def charge(z, mst, r, body, a0):
    mb = mst(r); old = (LS.A0, H["A0"]); LS.A0 = H["A0"] = a0
    try:
        g = G * mb / (r * r * a0); D = fw.rest(g * a0, a0, LS.D0, LS.EPS) / a0 - g; mc = np.maximum.accumulate(D * a0 * r * r / G)
        if body == "F": return mc
        if body == "H": j, _ = H["edge"](mb, mc, r, 200, 3 if z["classical"] else 6); mc = mc.copy(); mc[j:] = mc[j]; return mc
        e1 = LS.D0 / (1 - LS.D0); ok = g >= e1 - (LS.D0 + LS.EPS * e1)                                # L: LSS1's letter
        if not ok.any(): return np.zeros_like(r)
        j = int(np.flatnonzero(ok)[-1]); return np.where(np.arange(len(r)) <= j, mc, mc[j])
    finally: LS.A0, H["A0"] = old
def virial(nu, pull, Rh):
    """spread of the whole body along any line of sight: 1/3 of the mean of r x pull, whatever the directions of the speeds"""
    r = np.geomspace(1e-5 * Rh, 1e3 * Rh, 20000); n = nu(r); return math.sqrt(LS.trap(n * pull(r) * r ** 3, r) / LS.trap(n * r * r, r) / 3)
def speed(z, kind, body="H", a0=A0, vir=False):
    Rh = z["Rh"]; r = np.geomspace(1e-5 * Rh, 3e4 * Rh, 30000); nu, mst = layout(z, kind); mc = charge(z, mst, r, body, a0); pull = lambda q: G * (mst(q) + np.interp(q, r, mc)) / (q * q)
    return virial(nu, pull, Rh) if vir else LS.spread(nu, pull, Rh)
def word(g, n): return "THE WEIGHT COMES OUT" if abs(g) <= .10 and n <= 3 else "TOO LIGHT" if g > 0 else "TOO HEAVY"


Z0 = fw.o.satellites(); N_ = {z["name"]: num(T[z["name"]]["n_sersic"]) for z in Z0}; NE = {z["name"]: num(T[z["name"]]["n_sersic_em"]) for z in Z0}; have = [k for k in N_ if N_[k] == N_[k]]; med = float(np.median([N_[k] for k in have]))
def bodies(radius="round", ml=1., fac=1.):
    out = []
    for z in Z0:
        x = T[z["name"]]; q = num(x["rhalf_sph_physical"]) / 1e3; out.append(dict(z, Rh=q if radius == "round" and q == q else z["Rh"], Ms=z["Ms"] * ml, sig=z["sig"] * fac, esig=z["esig"] * fac))
    return out
def shape(z, miss="med", shift=0.):
    k = z["name"]
    if k not in have: return "plum" if miss == "plum" else med
    return max(.3, N_[k] + shift * NE[k])
def row(label, Z, kinds, body="H", a0=A0, low=False, vir=False, show=True):
    S = [speed(z, k, body, a0, vir) for z, k in zip(Z, kinds)]; g, n, off, lg = fw.grade(Z, S, low); w = word(g, n)
    if show: P("  %-66s G %+.3f (measured over predicted %.2f), %d of %d off: %s" % (label, g, 10 ** g, n, len(Z), w))
    return g, n, off, lg, S, w


P("SSP1: %d satellites, alt a0 %.2f%s" % (len(Z0), A0, "   SABOTAGE: " + SAB if SAB else "")); P("  measured index for %d: %s ; the other %d get the median %.2f" % (len(have), ", ".join("%s %.2f" % (k, N_[k]) for k in have), len(Z0) - len(have), med))
P("  round-equivalent over long-axis radius: median %.3f" % np.median([b["Rh"] / z["Rh"] for b, z in zip(bodies(), Z0)]))
P("known answers")
a = row("", Z0, ["hern"] * 26, show=False); check("1 Hernquist stars, long axis: G %+.4f, %d off (HKR1 +0.1075, 4)" % a[:2], abs(a[0] - .1075) < .002 and a[1] == 4)
a = row("", Z0, ["plum"] * 26, show=False); check("1 Plummer stars, long axis: G %+.4f, %d off (HKR1 +0.054, 3)" % a[:2], abs(a[0] - .054) < .002 and a[1] == 3)
q = np.geomspace(.01, 6, 60); nu, m = sersic(1., 1.); b1 = gammaincinv(2, .5); y = nu(q) / (k0(b1 * q) * b1 / math.pi) ; check("2 n = 1 against K0: largest departure %.1e" % np.max(np.abs(y - 1)), np.max(np.abs(y - 1)) < 1e-4)
nu, m = sersic(.5, 1.); bh = gammaincinv(1., .5); y = nu(q[q < 3]) / (math.sqrt(bh / math.pi) * np.exp(-bh * q[q < 3] ** 2)); check("2 n = 0.5 against a Gaussian: largest departure %.1e" % np.max(np.abs(y - 1)), np.max(np.abs(y - 1)) < 1e-4)
def inside(n):
    nu, m = sersic(n, 1.); r = np.geomspace(1e-5, 1e3, 40000); d = nu(r) * r * r; w = np.where(r <= 1, 1., 1 - np.sqrt(np.maximum(1 - 1 / r ** 2, 0))); return LS.trap(d * w, r) / LS.trap(d, r)
hv = [inside(n) for n in sorted(set([med] + [N_[k] for k in have]))]; check("2 half of the projected light inside the radius, all n used: %.4f to %.4f" % (min(hv), max(hv)), max(abs(x - .5) for x in hv) < 1e-3)
nu, m = sersic(.5, 1.); s = LS.spread(nu, lambda r: r, 1.); check("3 pull = r on a Gaussian body: spread %.5f, closed %.5f" % (s, 1 / math.sqrt(2 * bh)), abs(s * math.sqrt(2 * bh) - 1) < 1e-3)
if not all(OK): P("WORD: NOT EVALUABLE"); open(os.path.join(HERE, "ssp1.out" if not SAB else "ssp1_SAB_%s.out" % SAB), "w").write("\n".join(LOG) + "\n"); sys.exit(1)

Z = bodies(fac={"double": 2., "halve": .5}.get(SAB, 1.)); K = [shape(z) for z in Z]; P("\nthe vote: measured shapes, round-equivalent radius, history rule"); g, n, off, lg, S, W = row("body H", Z, K)
if SAB:
    P("SABOTAGE %s: %s (must be %s)" % (SAB, W, dict(double="TOO LIGHT", halve="TOO HEAVY")[SAB])); open(os.path.join(HERE, "ssp1_SAB_%s.out" % SAB), "w").write("\n".join(LOG) + "\n"); sys.exit()
for i in np.argsort([z["Rh"] for z in Z]): P("     %-17s n %.2f%s  radius %5.0f pc (long axis %4.0f)  measured %5.1f +- %-4.1f  rule %5.2f  off %+5.1f%s" % (Z[i]["name"], K[i], " " if Z[i]["name"] in have else "*", 1e3 * Z[i]["Rh"], 1e3 * Z0[i]["Rh"], Z[i]["sig"], Z[i]["esig"], S[i], off[i], "  classical" if Z[i]["classical"] else ""))
P("     * no measured shape in the table")
P("\nrows that can add FRAGILE"); fr = []
for lab, a in (("long-axis radius", lambda: row("long-axis radius", bodies("long"), K)), ("nine without a shape: Plummer", lambda: row("the nine without a measured shape with Plummer stars", Z, [shape(z, "plum") for z in Z])),
               ("1 Msun per unit of light", lambda: row("stars 1 solar mass per unit of light", bodies(ml=.5), K)), ("3 Msun per unit of light", lambda: row("stars 3 solar masses per unit of light", bodies(ml=1.5), K)),
               ("every n one error down", lambda: row("every n one error down", Z, [shape(z, shift=-1) for z in Z])), ("every n one error up", lambda: row("every n one error up", Z, [shape(z, shift=1) for z in Z])),
               ("spreads lower by one error", lambda: row("measured spreads lower by one error", Z, K, low=True)), ("virial theorem", lambda: row("spread of the whole body by the virial theorem", Z, K, vir=True))):
    w = a()[5]; fr += [lab] * (w != W)
P("\nshown, no vote"); cl = np.array([bool(z["classical"]) for z in Z])
P("  the vote's row apart: nine classical G %+.3f, %d off; seventeen faint G %+.3f, %d off" % (np.median(lg[cl]), (np.abs(off[cl]) >= 3).sum(), np.median(lg[~cl]), (np.abs(off[~cl]) >= 3).sum()))
row("body F, no edge", Z, K, "F"); row("body L, the letter of LTF1's rules", Z, K, "L")
row("rules' Hernquist stars, round-equivalent radius (HKR1's row, radius put right)", Z, ["hern"] * 26); row("Plummer stars, round-equivalent radius", Z, ["plum"] * 26)
for f in ("alt", "canonical"):
    a0 = fw.o.A0[f]; row("FWT1's own body (Plummer, no edge), long axis, %s" % f, Z0, ["plum"] * 26, "F", a0); row("FWT1's own body, round-equivalent radius, %s" % f, Z, ["plum"] * 26, "F", a0); 
row("canonical: measured shapes, round-equivalent radius, history rule", Z, K, "H", fw.o.A0["canonical"])
P("\nWORD: %s%s" % (W, ", FRAGILE (%s)" % "; ".join(fr) if fr else "")); P("checks: %d of %d pass" % (sum(OK), len(OK))); P("SSP1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(HERE, "ssp1.out"), "w").write("\n".join(LOG) + "\n")
