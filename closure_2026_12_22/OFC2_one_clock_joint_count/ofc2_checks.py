"""OFC2 checks (a), (b) and the reproductions, before the count. No real C, H or P on this footing's scale is printed. python3 -B ofc2_checks.py -> ofc2_checks.out
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
from ofc2_core import *; Q = []; BAD = 0
def P(s): print(s, flush=True); Q.append(s)
def ck(ok, s):
    global BAD; P(("PASS " if ok else "FAIL ")+s); BAD += not ok
mus = np.array([.5, 1, 2, 3.5, 5, 6.3, 10]); one = np.ones(len(mus)); C = load(); Z = np.load(HERE+"/ofc2_model/map.npz")
for f, u10, u11 in (("canonical", 3.52, 1.98), ("alt", 3.35, 1.89)):
    P(f"== {f}"); a = np.full(len(mus), A0[f]); l = left_over(1e11, a, one, P_of(mus)); y = YUK(mus, DIST[:, None]); ck(abs(l-y).max() < .1, f"(a) n = 1, push left over at 75, 150, 275, 425 kpc against (1 + mu d) exp(-mu d), mu 0.5 to 10: largest difference {abs(l-y).max():.3f}")
    for m, u in ((1e10, u10), (1e11, u11)): e = float(extra_pull(m, np.array([A0[f]]), np.ones(1), P_of(np.array([u])), np.array([1.]))[0, 0]); ck(abs(e-.1) < .003, f"(a) n = 1, extra pull at R_3 of a {m:.0e} Msun galaxy at mu {u}: {100*e:.2f} per cent, CLF2 has 10")
    n_ = Z[f"raw|{f}|n"]; Pr = Z[f"raw|{f}|P"]; e = Z[f"raw|{f}|e"]; lo = Z[f"raw|{f}|l"]; ok = all(np.all(np.diff(q[n_ == n]) <= 1e-3) for q in e for n in NS if n != 1) and all(np.all(np.diff(q[n_ == n]) >= -1e-3) for q in (lo.mean(0), lo[2:].mean(0)) for n in NS if n != 1); ck(ok, "extra pull falls and push left over rises with P for every n")
    P("     mu of the equal n = 1 clock, by (extra pull at R_3/2 | push left over), where P = 5e6 (km/s)^2: "+"; ".join(f"n {n:g}: {np.interp(5e6, PG, Z[f'{f}|{n}|half']):.2f} | {np.interp(5e6, PG, Z[f'{f}|{n}|four']):.2f}" for n in NS))
    for n in NS: N = np.load(f"{HERE}/ofc2_model/null_{f}_{n:g}.npz"); ck(np.nanmax(N["clean"]) < .03, f"planted standing clusters, n {n:g}: A at the asked P without errors, largest {np.nanmax(N['clean']):.4f}; usable {int(N['ok'].sum())} of 144; offset {np.nanmin(N['node_off']):.2f} to {np.nanmax(N['node_off']):.2f}, spread {np.nanmin(N['node_sd']):.2f} to {np.nanmax(N['node_sd']):.2f} per cluster; clusters without any: {int((~N['ok'].any(1)).sum())}")
J = json.load(open(os.path.join(UP, "WGH1_weighed_pairs", "wgh1_score_main.json"))); w = 0
for f, (m, S, B) in pairs_counts().items():
    for t, x in enumerate(m[:6]): s = np.sqrt(np.nanmin(S[t], 1)); r = J[f"{f}|{x:g}"]; w = max(w, abs(s[0]-r["pub"]), abs(s[1:].mean()-r["mean"]))
ck(w < .02, f"row P without the subtraction gives WGH1's published scores back at 0 to 3.5 per Mpc: largest difference {w:.4f}")
H, T = curves_table(), pairs_table()
for f in FT:
    a0 = A0[f]; N = np.load(f"{HERE}/ofc2_model/null_{f}_1.npz"); M, e, q = plant(C, a0, 1., np.array([P_of(4.)]), cold_target(C, a0)); A = []
    for i, k in enumerate(NAMES): d = dict(C[k], M=M[i, 0]); A.append(np.concatenate([A_grid(d, a0, 1.)[0], A_grid(d, a0, 1., draws(d, np.random.default_rng([SEED, 77, i]), 40))[0]], 1))
    A = np.array(A); m = (A-N["off"][0][:, :, None]).mean(0); er = np.sqrt((N["sd"][0]**2).sum(0)/144+.04); c = np.maximum(m/er[:, None], 0)**2; mu = mu_of(PG); h = np.maximum(read(H[f], mu)-read(H[f], 4.), 0); p = np.maximum(read(T[f], mu)-read(T[f], 4.), 0); x = np.sqrt((c+(h+p)[:, None]).min(0))
    ck(word(x[1]) == "WINDOW" and word(x[0]) == "WINDOW", f"(b) {f}: a made-up world with one clock, mu 4, true in every place: X without errors {x[0]:.2f}, first draw {x[1]:.2f}; 40 draws: largest {x[1:].max():.2f}, WINDOW in {(x[1:] < 3).sum()}")
P(f"checks failed: {BAD}"); P(END); open(HERE+"/ofc2_checks.out", "w").write("\n".join(Q)+"\n"); sys.exit(BAD > 0)
