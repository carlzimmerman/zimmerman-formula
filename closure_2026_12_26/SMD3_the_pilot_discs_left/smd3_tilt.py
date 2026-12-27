"""SMD3, after the fact, no word: does the lag live on the tilts? The robust line with a term in log sin(tilt) added, and with a bend in mass as well; made-up skies with the law true give the bias and the error.
nice python3 -W ignore -B smd3_tilt.py Q2|N|K|A canonical|alt [skies]      Q2: SMD2's 93 alone.      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import sys; sys.dont_write_bytecode = True; ARG = sys.argv[1:]; sys.argv = sys.argv[:1]
import smd3 as T; S, np, L10 = T.S, T.np, T.L10
def fit3(D, y, v, tilt, sq):
    ci = .4343 * np.minimum(np.radians(D["ei"]) / np.tan(np.radians(D["inc"])), .35); fs = 1 / (1 + 10 ** D["x"]); s2 = .05 ** 2 + ci ** 2 + (.4343 * np.minimum(D["eV"] / v, .4)) ** 2 + (.5 * .4343 * D["eD"]) ** 2 + (.25 * fs * D["e_ms"]) ** 2
    g = np.array([S.GROUP[s] for s in D["set"]]); m = D["log_m"] - 9.8; t = L10(np.sin(np.radians(D["inc"]))); A = np.stack([(g == k).astype(float) for k in np.unique(g)] + ([t - t.mean()] if tilt else []) + ([m * m] if sq else []) + [m, D["x"] - .4], 1); w0 = 1 / s2; w = w0.copy()
    for _ in range(30): c = np.linalg.lstsq(A * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]; u = (y - A @ c) * np.sqrt(w0); w = w0 / np.maximum(1, abs(u) / 1.5)
    return c[-1], c[len(np.unique(g))] if tilt else 0.
w, f = ARG[:2]; M = int(ARG[2]) if len(ARG) > 2 else 200; N, D = T.new(), T.first(); rng = np.random.default_rng(4); E = T.sample("K" if w == "Q2" else w, N, D)
if w == "Q2": E = S.cut(E, E["set"] != "N")
y = L10(np.maximum(E["V"], 1.)) - S.base(E, f); R = lambda a: np.argsort(np.argsort(a)); p = np.polyval(np.polyfit(E["log_m"], E["x"], 1), E["log_m"])
print("%-2s %-9s n %3d  rank of tilt with miss %+.2f, with gas share at like mass %+.2f" % (w, f, len(y), np.corrcoef(R(y), R(E["inc"]))[0, 1], np.corrcoef(R(E["x"] - p), R(E["inc"]))[0, 1]))
for tilt, sq in ((0, 0), (1, 0), (1, 1)):
    b, q = fit3(E, y, np.maximum(E["V"], 5.), tilt, sq); z = np.array([fit3(*S.sky(E, f, 0., rng, .06), tilt, sq) for _ in range(M)]); e = z[:, 0].std() * S.PAD
    print("     %-28s slope %+.3f +- %.3f, %+.1f errors from the law%s" % (("tilt" if tilt else "as read") + (" and bend with mass" if sq else ""), b - z[:, 0].mean(), e, (b - z[:, 0].mean()) / e, "; with log sin tilt %+.2f +- %.2f" % (q - z[:, 1].mean(), z[:, 1].std() * S.PAD) if tilt else ""), flush=True)
