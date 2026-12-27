"""SMD3, after the fact, no word: how much heavier would all stars have to be for the lag to go? The robust line with every disc's stars made heavier, less the bias of made-up skies with the law true; and the middle miss of star-rich and gas-rich discs then.
nice python3 -W ignore -B smd3_stars.py K|A canonical|alt [skies]      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import sys; sys.dont_write_bytecode = True; ARG = sys.argv[1:]; sys.argv = sys.argv[:1]
import smd3 as T; S, np, L10 = T.S, T.np, T.L10
w, f = ARG[:2]; M = int(ARG[2]) if len(ARG) > 2 else 40; E = T.sample(w, T.new(), T.first()); rng = np.random.default_rng(6)
for d in (0., .1, .2, .3, .4):
    F = dict(E, v2_stars=E["v2_stars"] * 10 ** d, x=E["x"] - d, log_ms=E["log_ms"] + d, log_m=L10(10 ** (E["log_ms"] + d) + 10 ** E["log_mg"])); y = L10(np.maximum(F["V"], 1.)) - S.base(F, f); b = S.fit(F, y, np.maximum(F["V"], 5.), f)[0]
    z = np.array([S.fit(*S.sky(F, f, 0., rng), f)[0] for _ in range(M)]); r, p = E["x"] < -.4, E["x"] > .3
    print("%s %-9s stars x %.2f: slope %+.3f +- %.3f; middle miss, star-rich %+.3f (%d), gas-rich %+.3f (%d)" % (w, f, 10 ** d, b - z.mean(), z.std() * S.PAD, np.median(y[r]), r.sum(), np.median(y[p]), p.sum()), flush=True)
