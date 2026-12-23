"""RFS1, promised attack 2: could the outside pull of a MOND-like law hide a clock? The straight rule of streams ties pull to speed: pull = 1.5 x 0.3^0.45 x H0 x speed. Three ways to let that pull act on a disc whose edge sits at X a0, for the law g^2 / (a0 + g) = g_N:
 (1) full solutions for discs (Chae and Milgrom 2022): the two pulls of ordinary matter go together as arrows at right angles, in quadrature;
 (2) those two added straight on (KMP3W's upper estimate);
 (3) the one-line rule along a single line (Famaey and McGaugh 2012), where the disc sits with its whole face along the outside pull: the most it could ever be, and not what full solutions give.
b made by the pull = change of log speed / S, on x. -> rfs1_after_pull.out"""
from rfs1_lib import *; Q = sets(); a0 = 1.2e-10 * 3.0857e19 / 1e6; nu = lambda q: .5 + np.sqrt(.25 + 1 / q); mu = lambda g: g / (1 + g)
v = np.concatenate([np.sqrt((q.v ** 2).sum(1)) for q in Q]); x = v ** 2 / W0 ** 2; e = 1.5 * .3 ** .45 * .07 * v / a0; S_ = np.concatenate([np.abs(q.S) for q in Q]); say(f"outside pull over a0, tenths 1 / 5 / 9: " + " / ".join(f"{t:.4f}" for t in np.quantile(e, [.1, .5, .9])), f"; middle S {np.median(S_):.3f}")
def one_line(X, e): 
    gN = X * mu(X); lo, hi = np.zeros_like(e), np.full_like(e, X * 1.5); f = lambda g: g * mu(g + e) + e * (mu(g + e) - mu(e)) - gN
    for _ in range(60): m = (lo + hi) / 2; s = f(m) > 0; hi = np.where(s, m, hi); lo = np.where(s, lo, m)
    return .5 * np.log10((lo + hi) / 2 / X)
for X in (.05, .1, .2, .5):
    gn, ge = X * X / (1 + X), e * e / (1 + e); r = [.5 * np.log10(nu(np.hypot(gn, ge)) / nu(gn)), .5 * np.log10(nu(gn + ge) / nu(gn)), one_line(X, e)]; say(f"disc edge at {X:.2f} a0: b made by the pull  (1) {np.polyfit(x, r[0], 1)[0] / np.median(S_):+.5f}  (2) {np.polyfit(x, r[1], 1)[0] / np.median(S_):+.5f}  (3) {np.polyfit(x, r[2], 1)[0] / np.median(S_):+.5f}")
gb = np.concatenate([q.P.d.mb.values for q in Q]); V = np.concatenate([10 ** q.P.lv for q in Q]); rad = np.concatenate([np.clip(10 ** (.5 * q.d.lmhi.values - 3.293 + .5 * 0) * 1.0, 1, 200) for q in Q]) / 2; Xd = V ** 2 / rad / a0; say("pull inside the discs where the hydrogen ends (half of the usual size at that hydrogen mass), over a0, tenths 1 / 5 / 9: " + " / ".join(f"{t:.2f}" for t in np.quantile(Xd, [.1, .5, .9]))); save("rfs1_after_pull.out")
