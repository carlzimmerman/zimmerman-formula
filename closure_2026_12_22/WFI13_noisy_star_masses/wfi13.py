"""WFI13: WFI10's joint fit with noisier star masses in the simulation. python3 -W ignore -B wfi13.py check | real  (WFI10_STORE, WFI7_STORE, WFI7_CAT: outside git)
kappa = 1/2, 5.41 and L* are FITTED; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, time; HERE13 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE13), "WFI10_one_halo_for_all"))
from wfi10_fit import *; import time; NS = (0., .1, .2, .3); k0 = list(K).index(0.); f = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); DR = lambda nm, s: (1, 2) if nm == "desi" else ((1, 2) if s == 0 else (1,)); LINE = chi2.isf(.05, 5)
def bx(nm, s):
    """the box at noise s; for DESI its numbers are set beside the untouched box, WFI5's yardstick (the slip in WFI10's row)"""
    B = boxes(nm, s, DR(nm, s))
    if nm == "desi": B["N"] = B["N"].copy(); B["fix"] = B["N"][k0, -1] / boxes(nm, 0., (1, 2))["N"][k0, -1]
    return B
def sp(nm, B, cut="all", sky=None):
    v = speeds(nm, B, cut, sky)
    if nm == "desi" and sky is None: wn = 1 / E5.reshape(3, 3) ** 2; wn /= wn.sum(0); v["M"] = v["M"] - (np.log(B["fix"]).reshape(3, 3) * wn).sum(0)
    return v
def star(x):
    """least noise at which chi-square falls to the line, straight between the points; inf if not reached"""
    for i, c in enumerate(x):
        if c <= LINE: return 0. if i == 0 else NS[i - 1] + (x[i - 1] - LINE) / (x[i - 1] - c) * (NS[i] - NS[i - 1])
    return np.inf
word13 = lambda s: "NOISY STAR MASSES EXPLAIN IT" if s <= .15 else "ONLY WITH MORE NOISE THAN MEASURED" if s <= .30 else "NOISE DOES NOT EXPLAIN IT"
if __name__ == "__main__":
    np.seterr(all="ignore"); OUT = []; mode = sys.argv[1]; T0 = time.time()
    def P_(s): print(s, flush=True); OUT.append(s)
    SM_ = {s: Sim(*([f"2720_{s}"] if s else [])) for s in NS}; sky = Sky("kids"); LI = {s: light(sky, SM_[s]) for s in NS}
    if mode == "check":
        Z = np.load(os.path.join(ST, "box_desi_0.2_3.npz")); mk = dict(y=Z["Y"][0][k0, -1], n=Z["N"][k0, -1]); X = []
        for s in NS:       # the sky of this check: light, speeds and numbers of a box with 0.2 dex of noise. Light at noise s: a(0.2 as sky over s) = a_s of the real sky / a_0.2 of the real sky
            B = boxes("desi", s); B0 = boxes("desi", 0.); lp = dict(LI[s], a=LI[s]["a"] / LI[.2]["a"]); J = Joint(lp, speeds("desi", B, sky=mk)); b = J.best(); X.append(b[0]); P_(f"box with 0.2 dex as the sky, fitted with {s:g}: chi-square {b[0]:.1f} for 5 (chance {chi2.sf(b[0], 5):.2g}); D {f(b[1])}, orphans kept {b[2]:.2f}")
        P_(f"s* {star(X):.2f}; {'PASS' if chi2.sf(X[2], 5) > .05 else 'FAIL'}: chance at 0.2 above 0.05; " + ("the test feels 0.2 dex" if chi2.sf(X[0], 5) < .05 else "the test CANNOT feel 0.2 dex: its misfit without noise is allowed too"))
    else:
        L95 = {s: light(sky, SM_[s], rings=slice(2, IN)) for s in NS}; new = Sky("new"); LN = {s: light(new, SM_[s]) for s in NS}; rows = dict([("as graded", (LI, "all", {})), ("light without 60 to 95 kpc", (L95, "all", {})), ("light from DECADE", (LN, "all", {})), ("speeds within 1000 km/s", (LI, "slow", {})), ("speeds inside 150 kpc", (LI, "inner", {})), ("speeds beyond 150 kpc", (LI, "outer", {})), ("common errors halved", (LI, "all", dict(half=.5)))]); S = {}
        P_("light over the simulation's, KiDS, by noise: " + " | ".join(f"{s:g}: {f(LI[s]['a'])}" for s in NS)); P_("the same, DECADE: " + " | ".join(f"{s:g}: {f(LN[s]['a'])}" for s in NS)); BB = {(nm, s): bx(nm, s) for nm in ("desi", "fresh") for s in NS}
        for nm in ("desi", "fresh"):
            for s in NS: v = sp(nm, BB[nm, s]); P_(f"[{nm}] noise {s:g}: pull of the sky over the box's {f(np.exp(v['P'][k0, -1]))}, companions of the sky over the box's {f(np.exp(v['M'][k0, -1]))}")
        for r, (l, cut, kw) in rows.items():
            for nm in ("desi", "fresh"):
                X = []
                for s in NS:
                    J = Joint(l[s], sp(nm, BB[nm, s], cut), **kw); b = J.best(); X.append(b[0])
                    if r == "as graded": c = J.chi(b[1], b[2], parts=True); z = J.chi(np.zeros(3), 1.); m, e, n, *_ = J.slip(); P_(f"[{nm}] noise {s:g}: chi-square {b[0]:.1f} for 5 (chance {chi2.sf(b[0], 5):.2g}); D {f(b[1])}, orphans kept {b[2]:.2f}; parts " + " ".join(f"{k} {x:.1f}" for k, x in c.items()) + f"; no shift, all orphans: {z:.1f} for 9 (chance {chi2.sf(z, 9):.2g}); light over what matter feels {m:.2f} +- {e:.2f}")
                S[r, nm] = star(X)
                if r != "as graded": P_(f"[{nm}] {r}: chi-square by noise {f(X, 1)}")
            s = max(S[r, "desi"], S[r, "fresh"]); S[r] = word13(s); P_(f"{r}: s* DESI {S[r, 'desi']:.2f}, fresh {S[r, 'fresh']:.2f}: {S[r]}")
        ch = [r for r in rows if S[r] != S["as graded"]]; P_(f"WORD: {S['as graded']}{' [FRAGILE: ' + ', '.join(ch) + ']' if ch else ', no row of 6 changes it'}")
        for nm in ("desi", "fresh"):       # the law on stars alone and with seen gas, by noise
            sk = np.load(os.path.join(ST, f"sky_{nm}.npz"))
            for s in NS:
                B = BB[nm, s]; vv = 1 / (jv(sk["j_all"]) + jv(B["j"])).reshape(3, 3); vv /= vv.sum(0)
                for fi, ft in enumerate(FT):
                    t = 2 * (sk["y_all"] - B["law"][fi]).reshape(len(NL), len(Q), 3, 3); t = (t * vv).sum(2)
                    if np.isfinite(t).all(): P_(f"[{nm}] noise {s:g}, law on {ft}: star masses needed from speeds, all orphans " + " ".join(f"{np.exp(np.interp(0, -t[:, -1, i], np.log(NL))):.1f}" for i in range(3)))
    print(f"{time.time() - T0:.0f} s"); open(os.path.join(HERE13, f"wfi13_{mode}.out"), "w").write("\n".join(OUT) + "\n")
