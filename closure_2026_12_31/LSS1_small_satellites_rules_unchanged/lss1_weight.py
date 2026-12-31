"""LSS1, question 1 (FROZEN_CRITERIA.md section 2): the weight that the rules of LTF1 give the 26 satellites at rest.
Bodies: L, the letter of section 5 of the rules; S, the same supply (13.07 times the stars) laid out by the page's formula;
F, supply without end (FWT1's body, on record). FWT1's program and SDR1's list are read only. Nothing is fitted.

python3 -B lss1_weight.py              -> lss1_weight.out, lss1_weight.json
python3 -B lss1_weight.py double       -> lss1_weight_SAB_double.out    (measured spreads doubled)
python3 -B lss1_weight.py halve        -> lss1_weight_SAB_halve.out
python3 -B lss1_weight.py d0x10        -> lss1_weight_SAB_d0x10.out     (threshold ten times larger, body F)
LSS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, importlib.util; sys.dont_write_bytecode = True
import numpy as np
ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME))
FW = ROOT + "/closure_2026_12_24/FWT1_threshold_weighs_faint_satellites"; SEC = ROOT + "/closure_2026_12_29/LTF1_the_final_check/second.py"
sys.path.insert(0, FW); import fwt1_weight as fw
G, A0, D0, EPS = 4.30197e-6, 3490.54, 0.0740741, 0.003; E1 = D0 / (1 - D0); EDGE = E1 - (D0 + EPS * E1); SUPPLY = (D0 + EPS * E1) / EDGE
LOG, OK = [], []


def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))
def trap(y, x): return float(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(x)))


def stars(kind, Ms, Rh):
    """star density (any scale) and mass inside r. hern: the rules' Hernquist sphere, a = Rh/1.8153, cut at 60 a. plum: FWT1's Plummer ball, a = Rh"""
    if kind == "hern":
        a = Rh / 1.8153; top = (60 / 61) ** 2; return (lambda r: np.where(r <= 60 * a, 1 / (r * (r + a) ** 3), 0.)), (lambda r: Ms * np.minimum((r / (r + a)) ** 2 / top, 1.))
    return (lambda r: (1 + (r / Rh) ** 2) ** -2.5), (lambda r: Ms * r ** 3 / (r * r + Rh * Rh) ** 1.5)


def whole(b, d0=D0):
    """E from E - D = b with D = max(d0, E/(1+E)) + eps E: FWT1's closed form, both branches"""
    return fw.rest(b * A0, A0, d0, EPS) / A0


def cold(body, kind, Ms, Rh, r, d0=D0):
    """cold mass inside r for the three bodies, and the radius where the charge ends (inf if it does not)"""
    ms = stars(kind, Ms, Rh)[1](r); g = G * ms / (r * r * A0); D = whole(g, d0) - g; mc = np.maximum.accumulate(D * A0 * r * r / G)
    if body == "F": return mc, math.inf
    if body == "S":
        cap = SUPPLY * Ms; i = int(np.searchsorted(mc, cap)); return np.minimum(mc, cap), (float(r[i]) if i < len(r) else math.inf)
    e1 = d0 / (1 - d0); edge = e1 - (d0 + EPS * e1); ok = g >= edge                       # L: out to where the stars' pull falls to E1 - D(E1)
    if not ok.any(): return np.zeros_like(r), 0.
    j = int(np.flatnonzero(ok)[-1]); re = float(r[j]); return np.where(r <= re, mc, mc[j]), re


def spread(nu, pull, Rh):
    """spread along the line of sight inside the projected half-light radius, speeds equal in all directions (FWT1's sum, any star density)"""
    r = np.geomspace(1e-4 * Rh, 1e3 * Rh, 6000); n = nu(r); f = n * pull(r); seg = .5 * (f[1:] + f[:-1]) * np.diff(r); ns = np.r_[np.cumsum(seg[::-1])[::-1], 0]
    w = np.where(r <= Rh, 1., 1 - np.sqrt(np.maximum(1 - (Rh / r) ** 2, 0))); return math.sqrt(trap(ns * w * r * r, r) / trap(n * w * r * r, r))


def body(z, which, kind="hern", d0=D0):
    Ms, Rh = z["Ms"], z["Rh"]; r = np.geomspace(1e-5 * Rh, 3e3 * Rh, 20000); nu, mst = stars(kind, Ms, Rh); mc, end = cold(which, kind, Ms, Rh, r, d0)
    s = spread(nu, lambda q: G * (mst(q) + np.interp(q, r, mc)) / (q * q), Rh); q = 4 / 3 * Rh
    return dict(sig=s, end=end, cold43=float(np.interp(q, r, mc)), stars43=float(mst(np.array([q]))[0]), cold=float(mc[-1]) if math.isfinite(end) else math.inf)


def word(g, n): return "THE RECIPE GIVES THE WEIGHT" if abs(g) <= .10 and n <= 3 else "TOO LIGHT" if g > 0 else "TOO HEAVY"


def main(sab=""):
    Z = fw.o.satellites(); P("LSS1, question 1: %d satellites, alt (a0 %.2f), edge pull %.6f a0, supply of the page's galaxies %.2f times the stars%s" % (len(Z), A0, EDGE, SUPPLY, "   SABOTAGE: " + sab if sab else ""))
    if sab == "double": Z = [dict(z, sig=2 * z["sig"], esig=2 * z["esig"]) for z in Z]
    if sab == "halve": Z = [dict(z, sig=.5 * z["sig"], esig=.5 * z["esig"]) for z in Z]
    d0F = 10 * D0 if sab == "d0x10" else D0
    P("known answers")
    old = json.load(open(FW + "/fwt1_weight.json"))["alt"]; a0 = fw.o.A0["alt"]; sF = [fw.model(z, "alt") for z in fw.o.satellites()]; gF = fw.grade(fw.o.satellites(), sF)
    check("1 FWT1's program as stored: its body through its own functions gives G %+.4f, %d off; stored %+.4f, %d" % (gF[0], gF[1], old["G"], old["N3"]), abs(gF[0] - old["G"]) < 1e-9 and gF[1] == old["N3"])
    mine = [body(z, "F", "plum")["sig"] for z in fw.o.satellites()]; gm = fw.grade(fw.o.satellites(), mine)
    check("2 body F with Plummer stars through this driver: G %+.4f, %d off (FWT1 %+.4f, %d; its a0 %.2f, here %.2f)" % (gm[0], gm[1], old["G"], old["N3"], a0, A0), abs(gm[0] - old["G"]) < .005 and gm[1] == old["N3"])
    sp = importlib.util.spec_from_file_location("second_read", SEC); S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S); x, v, m, Re = S.galaxy("3e10", 1000, np.random.default_rng(1))
    r = np.geomspace(1e-5 * 3, 3e3 * 3, 20000); mc, end = cold("L", "hern", 3e10, 3., r); check("3 galaxy 3e10 of the rules: cold mass %.5e here, %.5e in LTF1's second program; edge %.1f kpc" % (mc[-1], m[-1] * 1000, end), abs(mc[-1] / (m[-1] * 1000) - 1) < 1e-3)
    R = {b: [body(z, b, d0=d0F if b == "F" else D0) for z in Z] for b in "LSF"}; Gd = {b: fw.grade(Z, [q["sig"] for q in R[b]]) for b in "LSF"}
    P("\n  %-17s %5s %-12s | %-27s | %-17s | %-7s | %s" % ("name", "pc", "measured", "L: spread, errors off, edge/Rh", "cold/stars in 4/3Rh", "S", "F"))
    vote = []
    for i in np.argsort([z["Rh"] for z in Z]):
        z, l = Z[i], R["L"][i]; v = l["end"] >= .5 * z["Rh"] and l["cold43"] >= l["stars43"]; vote += [z["name"]] * v
        P("  %-17s %5.0f %5.1f +- %-4.1f | %5.2f %+6.1f   %5.2f          | %8.2f          | %5.2f   | %5.2f%s%s" % (z["name"], 1e3 * z["Rh"], z["sig"], z["esig"], l["sig"], Gd["L"][2][i], l["end"] / z["Rh"], l["cold43"] / l["stars43"], R["S"][i]["sig"], R["F"][i]["sig"], "  classical" if z["classical"] else "", "  VOTES IN QUESTION 2" if v else ""))
    none = sum(q["end"] == 0 for q in R["L"]); P("\n  no cold charge at all by the letter: %d of %d" % (none, len(Z)))
    OUT = dict(sabotage=sab, votes_q2=vote, none=none)
    for b, nm in (("L", "the letter"), ("S", "the same supply"), ("F", "supply without end")):
        g, n, off, lo = Gd[b]; w = word(g, n); P("  body %s, %s: G %+.3f (measured over predicted %.2f), %d of %d off by 3 errors or more: %s" % (b, nm, g, 10 ** g, n, len(Z), w)); OUT[b] = dict(G=g, N3=n, word=w)
    gp = fw.grade(Z, [body(z, "F", "plum", d0F)["sig"] for z in Z]); wp = word(gp[0], gp[1]); OUT["F_plummer"] = dict(G=gp[0], N3=gp[1], word=wp)
    P("  body F with Plummer stars (FWT1's own body): G %+.3f, %d off: %s" % (gp[0], gp[1], wp))
    if sab: check("sabotage %s: FWT1's own body, which has the weight when nothing is altered, now reads %s" % (sab, wp), wp == dict(double="TOO LIGHT", halve="TOO HEAVY").get(sab, wp) and wp != "THE RECIPE GIVES THE WEIGHT")
    else: check("4 FWT1's own body has the weight when nothing is altered: %s" % wp, wp == "THE RECIPE GIVES THE WEIGHT")
    cl = np.array([bool(z["classical"]) for z in Z]); fr = []
    for nm, kw, low in (("stars a Plummer ball", "plum", False), ("speeds lower by one error", "hern", True)):
        g, n, *_ = fw.grade(Z, [body(z, "L", kw)["sig"] for z in Z], low); w = word(g, n); fr += [nm] * (w != OUT["L"]["word"]); P("    row %-27s body L: G %+.3f, %2d off: %s%s" % (nm, g, n, w, "  <- TURNS" if w != OUT["L"]["word"] else ""))
    for nm, k in (("the classical nine", cl), ("the faint seventeen", ~cl)): P("    row %-27s body L: G %+.3f, %2d of %d off | S: %+.3f | F: %+.3f" % (nm, np.median(Gd["L"][3][k]), (np.abs(Gd["L"][2][k]) >= 3).sum(), k.sum(), np.median(Gd["S"][3][k]), np.median(Gd["F"][3][k])))
    OUT["fragile"] = fr; P("\n  WORD OF QUESTION 1 (body L): %s%s" % (OUT["L"]["word"], ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
    P("  votes in question 2 (%d): %s" % (len(vote), ", ".join(vote)))
    P("\nchecks: %d of %d pass" % (sum(OK), len(OK))); P("LSS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    n = "lss1_weight" + ("_SAB_" + sab if sab else ""); open("%s/%s.out" % (ME, n), "w").write("\n".join(LOG) + "\n")
    if not sab: json.dump(OUT, open(ME + "/lss1_weight.json", "w"), indent=0)
    return 0 if all(OK) else 1


if __name__ == "__main__": sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else ""))
