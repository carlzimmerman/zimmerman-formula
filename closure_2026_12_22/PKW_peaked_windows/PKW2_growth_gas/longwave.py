#!/usr/bin/env python3
"""PKW2 part 1b: what many small clumps do to a long wave under the peaked law. Lognormal clumps (size 0.5 Mpc, comoving) of rms contrast S whose number follows a long wave of 10 per cent; the extra pull along
the long wave over the ordinary pull of the wave (cold included), and its two parts: W_b (changing the even matter at a fixed lump) and W_p (changing the lump). -> longwave.out"""
from mesh import *
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def parts(M, db, a, a0, m):
    T = TAB(m); o = [np.zeros_like(db), np.zeros_like(db)]
    for i, sg in enumerate(M.sig):
        f, nn, ix, kh = M.level(sg); fac = f ** -3; v = sg * sg; E = np.exp(-v * kh / 2) * fac; q3 = v / 3 * kh; b = M.ifft(db[ix] * E, nn); p = M.ifft(db[ix] * E * q3, nn); L_.peak(fp(b), fp(p), I6(b.size), D_(CU * sg / a ** 2 / a0), m, 0, D_(SC), D_(T.L0), D_(T.DL), T.NT, dp(T.S), dp(T.S1)); w = (.5 if i in (0, len(M.sig) - 1) else 1) * M.dlr * 2 * v * E / fac ** 2; o[0][ix] += w * M.fft(b); o[1][ix] += w * q3 * M.fft(p)
    return [-.75 * Ob / a * x for x in o]
n, box = 128, 40.; M = Mesh(n, box, .2); x = np.arange(n) / n * 2 * math.pi
P("PKW2 long wave made of clumps: extra over ordinary pull along the wave (from even matter / from lumps), m = 3 and 4; wave k = 0.16, 0.31, 0.63, 1.26 per Mpc")
for z in (3, 0):
    for S in (0, .1, .3, 1, 3):
        a = 1 / (1 + z); D = {}
        for mm, f in ((3, "canonical"), (3, "alt"), (4, "canonical"), (4, "alt")): D[mm, f] = []
        for nw in (1, 2, 4, 8):
            acc = {q: np.zeros(3) for q in D}; tot = 0
            for seed in (1, 2):
                rng = np.random.default_rng(seed); g = M.ifft(M.fft(rng.standard_normal((n,) * 3).astype(np.float32)) * np.exp(-M.k2 * .5 ** 2 / 2)); s2 = math.log(1 + S * S); g = np.exp(math.sqrt(s2) * g / g.std() - s2 / 2).astype(np.float32); W_ = (.1 * np.cos(nw * x))[:, None, None].astype(np.float32); kp, km = M.fft(g * (1 + W_)), M.fft(g * (1 - W_)); pn = M.newton(kp - km, a)[nw, 0, 0].real; tot += pn
                for q in D: A, B = parts(M, kp, a, FOOT[q[1]], q[0]), parts(M, km, a, FOOT[q[1]], q[0]); acc[q] += [(A[0] - B[0])[nw, 0, 0].real + (A[1] - B[1])[nw, 0, 0].real, (A[0] - B[0])[nw, 0, 0].real, (A[1] - B[1])[nw, 0, 0].real]
            for q in D: D[q].append(acc[q] / tot)
        for q in D: P(f"[{q[1]:9s}] m = {q[0]} z {z} clumps of rms {S:<3}: " + "  ".join(f"{v[0]:+.4f} ({v[1]:+.4f} / {v[2]:+.4f})" for v in D[q]))
open(os.path.join(HERE, "longwave.out"), "w").write("\n".join(OUT) + "\n")
