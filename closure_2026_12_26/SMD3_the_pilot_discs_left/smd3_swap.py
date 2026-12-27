"""SMD3, after the fact, no word: the bend and tilt checks once more, with the second writer's star masses for the new discs in place of the first's.
nice python3 -W ignore -B smd3_swap.py N|K|A canonical|alt [skies]      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import sys; sys.dont_write_bytecode = True; ARG = sys.argv[1:]; sys.argv = sys.argv[:1]
import os, csv, smd3 as T; S, np, L10 = T.S, T.np, T.L10
def fit4(D, y, v, sq, own, tilt):
    ci = .4343 * np.minimum(np.radians(D["ei"]) / np.tan(np.radians(D["inc"])), .35); fs = 1 / (1 + 10 ** D["x"]); s2 = .05 ** 2 + ci ** 2 + (.4343 * np.minimum(D["eV"] / v, .4)) ** 2 + (.5 * .4343 * D["eD"]) ** 2 + (.25 * fs * D["e_ms"]) ** 2
    g = np.array([99 if own and s == "N" else S.GROUP[s] for s in D["set"]]); m = D["log_m"] - 9.8; t = L10(np.sin(np.radians(D["inc"]))); A = np.stack([(g == k).astype(float) for k in np.unique(g)] + ([t - t.mean()] if tilt else []) + ([m * m] if sq else []) + [m, D["x"] - .4], 1); w0 = 1 / s2; w = w0.copy()
    for _ in range(30): c = np.linalg.lstsq(A * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]; u = (y - A @ c) * np.sqrt(w0); w = w0 / np.maximum(1, abs(u) / 1.5)
    return c[-1]
w, f = ARG[:2]; M = int(ARG[2]) if len(ARG) > 2 else 150; B = {r["name"]: float(r["log_ms"]) for r in csv.DictReader(open(os.path.join(T.H, "second_program", "smd3b_discs.csv")))}
N = T.new(); d = np.array([B[n] for n in N["name"]]) - N["log_ms"]; N = dict(N, v2_stars=N["v2_stars"] * 10 ** d, x=N["x"] - d, log_ms=N["log_ms"] + d, log_m=L10(10 ** (N["log_ms"] + d) + 10 ** N["log_mg"])); E = T.sample(w, N, T.first()); rng = np.random.default_rng(8); y = L10(np.maximum(E["V"], 1.)) - S.base(E, f)
for t, a in (("as read", (0, 0, 0)), ("bend with mass", (1, 0, 0)), ("bend, new discs' own level", (1, 1, 0)), ("tilt", (0, 0, 1))):
    if w == "N" and a[1]: continue
    b = fit4(E, y, np.maximum(E["V"], 5.), *a); z = np.array([fit4(*S.sky(E, f, 0., rng, .06), *a) for _ in range(M)]); e = z.std() * S.PAD; print("%-2s %-9s n %3d  %-28s slope %+.3f +- %.3f, %+.1f errors from the law" % (w, f, len(y), t, b - z.mean(), e, (b - z.mean()) / e), flush=True)
