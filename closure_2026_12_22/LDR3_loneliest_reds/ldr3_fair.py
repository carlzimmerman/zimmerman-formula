#!/usr/bin/env python3
"""LDR3 the word against fairer halos (post hoc for B, C, D; the rule of the final look). The halo line of the simulation is made less steep by 'cut' and gets its own slope error 'sh' and level error 'sl', as halo_line_check/REPORT.md advises from thirteen published halo relations; or it is replaced by the line of one published relation. The law keeps its line, level range and the common slope error 0.20. python3 -B ldr3_fair.py [names] -> ldr3_fair.out (BCD) or ldr3_fair_<names>.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
import sys; from ldr3_judge import *; from scipy.stats import norm
SRC = {"UniverseMachine": (1.88, 1.61, .82), "Simba masses": (2.22, 1.85, .71), "Wang+21": (2.19, 1.85, .78), "Zu & Mandelbaum 16": (1.97, 1.61, .75), "Mandelbaum+06": (1.85, 1.25, .51), "Rodriguez-Puebla+15": (1.78, 1.37, .59), "More+11": (1.45, 1.23, .90), "Velander+14": (1.44, 1.03, .67), "Mandelbaum+16": (1.40, 1.17, .63), "Dutton+10": (1.32, 1.04, .75), "Bilicki+21": (1.18, .94, .80), "Wojtak & Mamon 13": (1.18, 1.07, 1.11), "Zhang+22": (.85, .54, .52)}
def fair(y, C, f, cut=.4, sh=.4, sl=.2, no=("0", "0.1"), line=None):
    """line: (b at 0 dex, b at 0.1 dex, level) of a source, used as shifts from UniverseMachine's"""
    nm = sorted(y); v = np.concatenate([y[n] for n in nm]); N = len(v); K = np.zeros((N, N)); ub, ua = np.tile([0., 1.], len(nm)), np.tile([1., 0.], len(nm))
    for i, n in enumerate(nm): K[2 * i:2 * i + 2, 2 * i:2 * i + 2] = C[n]
    Kl = np.linalg.inv(K + SB ** 2 * np.outer(ub, ub)); L = np.linspace(LO, HI, 97); cl = [float((v - l * ua) @ Kl @ (v - l * ua)) for l in L]; a = min(cl); best = None
    for n_ in no:
        m, Q = np.zeros(N), K + (SB ** 2 + sh ** 2) * np.outer(ub, ub) + sl ** 2 * np.outer(ua, ua)
        for i, n in enumerate(nm): h, c = simline("D" if n == "E" else n, f, n_); h = h + (np.array([np.log(line[2] / SRC["UniverseMachine"][2]), line[int(n_ != "0")] - SRC["UniverseMachine"][int(n_ != "0")]]) if line else np.array([0., -cut])); m[2 * i:2 * i + 2] = h; Q[2 * i:2 * i + 2, 2 * i:2 * i + 2] += c
        b = float((v - m) @ np.linalg.solve(Q, v - m)); best = (b, n_) if best is None or b < best[0] else best
    d = best[0] - a; pl, ph = float(chi2.sf(a, N - 1)), float(chi2.sf(best[0], N)); return dict(word="NEITHER" if pl < .01 and ph < .01 else "ONE CURVE OF THE LAW" if d >= 9 and pl > .01 else "ORDINARY HALOS' LINE" if d <= -9 and ph > .01 else "CANNOT TELL", D=d, law=a, halo=best[0], noise=best[1], level=float(np.exp(L[int(np.argmin(cl))])), pl=pl, ph=ph)
def data(names, f):
    K = json.load(open(os.path.join(T3, "ka.json"))); K["E"] = (np.array(K["D"]) / 4.3).tolist(); y, C = {}, {}; inf = []
    for n in names:
        q = np.array(json.load(open(os.path.join(T3, f"line_real_{n}.json")))[f]); B = np.cov(q[1:].T); y[n] = q[0]; C[n] = np.array(K[n]) * max(1., B[1, 1] / np.array(K[n])[1, 1]) if n in K else B * 1.05
    return y, C
if __name__ == "__main__":
    nm = sys.argv[1] if len(sys.argv) > 1 else "BCD"; O = []; P = lambda s: (print(s), O.append(s)); P(__doc__.split("python3")[0]); S = lambda l, j: P(f"  {l:48s} {j['word']:22s} D {j['D']:+6.1f}  law {j['law']:5.1f} (p {j['pl']:.3f}) at {j['level']:.2f}, halos {j['halo']:5.1f} (p {j['ph']:.4f}, {j['noise']} dex)")
    for f in FT:
        y, C = data(nm, f); P(f"[{f}] samples {'+'.join(nm)}"); S("frozen rule", fair(y, C, f, 0., 0., SA)); S("fairer halos: 0.4 less steep, errors 0.40 and 0.20", fair(y, C, f)); S("   the same, slope error 0.20", fair(y, C, f, sh=.2)); S("   0.4 less steep, no error of its own", fair(y, C, f, sh=0.))
        for s, l in SRC.items(): S("halos of " + s, fair(y, C, f, sh=0., sl=SA, line=l))
    open(os.path.join(H3, "ldr3_fair.out" if nm == "BCD" else f"ldr3_fair_{nm}.out"), "w").write("\n".join(O) + "\n")
