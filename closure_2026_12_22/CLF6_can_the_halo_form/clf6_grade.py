"""CLF6 stage 2: words from the stored runs (FROZEN_CRITERIA.md sections 5, 6; ADDENDUM_A1, A2). python3 -B clf6_grade.py [folder] | test"""
from clf6_grid import *
L = []; P = lambda s="": (L.append(s), print(s)); FT = tuple(A0); fm = lambda q: " ".join(f"{x:+.2f}" for x in q)
def score(z, M, foot, edge):
    """D and swing at the eight radii of a cell; lp are log pulls on the grid at 101 moments"""
    R = radii(M, edge); lp = np.array([np.interp(np.log(R), np.log(z["rf"]), q) for q in z["lp"].astype(float)]); lw = np.log10(A0[foot] * law(G * M * body(1, R / hdisc(M)) / R ** 2 / A0[foot])); return R, np.log10(np.mean(10 ** lp, 0)) - lw, lp.max(0) - lp.min(0)
settles = lambda D_, sw: bool(np.max(np.abs(D_)) <= 0.10 and np.max(sw) <= 0.10)
def cold(z, M, foot, R):
    """k_kin from the shells alone at the radii R, in a0"""
    e = z["e"]; c = np.sqrt(e[1:] * e[:-1]); K = z["K"]; n = np.maximum(K[0], 1e-9); rho = n / np.diff(e ** 3); sr2 = np.maximum(K[2] / n - (K[1] / n) ** 2, 1e-9); st2 = K[3] / n; y = np.log(rho * sr2); x = np.log(c); sh = z["Z"][0] / np.maximum(z["Z"][1], 1e-30); out = []
    for r in R:
        w = np.abs(x - math.log(r)) < 0.35; w &= K[0] > 0; N = K[0][w].sum() / 101
        if w.sum() < 4: out.append([np.nan] * 8 + [0, 1]); continue
        X = x[w] - math.log(r); wt = np.sqrt(K[0][w]); p = np.polyfit(X, y[w], 2, w=wt)[1]; p1 = np.polyfit(X, y[w], 1, w=wt)[0]; f = lambda q: float(np.polyval(np.polyfit(X, q[w], 1, w=wt), 0)); s2, t2 = f(sr2), max(f(st2), 0.0); s2 = s2 if s2 > 0 else np.nan; b = 1 - t2 / s2; k = -s2 / r * (p + 2 * b) / A0[foot]; k1 = -s2 / r * (p1 + 2 * b) / A0[foot]; gb = G * M * float(body(1, r / hdisc(M))) / r ** 2 / A0[foot]
        i = np.argmin(np.abs(x - math.log(r))); share = float(sh[max(i - 1, 0):i + 2].max()); Dp = math.log10((k + law(gb - k)) / law(gb)) if k <= gb and k + law(gb - k) > 0 else np.nan; out.append([k / gb, k1 / gb, b, p, math.sqrt(s2), math.sqrt(max(t2, 0)), f(K[1] / n), Dp, N, share])
    return np.array(out)
def general(z, M, foot, R, kg):
    """D28: k_kin/g_b, k_force/g_b, a0 e/g_b and D by the general rule; kg = k_kin/g_b from cold()"""
    x = np.log(np.sqrt(z["e"][1:] * z["e"][:-1])); n = z["K"][0]; out = []
    for r, q in zip(R, kg):
        w = (np.abs(x - math.log(r)) < 0.35) & (n > 0)
        if w.sum() < 4: out.append([np.nan] * 3); continue
        gb0 = G * M * float(body(1, r / hdisc(M))) / r ** 2 / A0[foot]; f = lambda y: float(np.polyval(np.polyfit(x[w] - math.log(r), y[w], 2, w=np.sqrt(n[w])), 0)); u, X, e, gb = (f(z["F"][i] / np.maximum(n, 1e-9)) for i in range(4)); k = q * gb0; a = gb - k - e; out.append([(gb + X - u) / gb0, e / gb0, math.log10((k + law(a)) / law(gb0)) if a >= 0 and k + law(a) > 0 else np.nan])
    return np.array(out)
def main(D_in):
    Z = {k: dict(np.load(os.path.join(D_in, k + ".npz"))) for k in jobs() if os.path.exists(os.path.join(D_in, k + ".npz"))}; J = jobs(); P(f"{len(Z)} of {len(J)} runs"); miss = [k for k in J if k not in Z]
    if miss: P("MISSING: " + ", ".join(miss))
    key = lambda r, M, f, m: f"{r}_{M:.0e}_{f}_{m:g}"; T = {}
    def cell(r, M, f, m):
        k = key(r, M, f, m)
        if k not in Z: return None
        z = Z[k]; R, D_, sw = score(z, M, f, float(z["edge"])); T[k] = (D_, sw); return settles(D_, sw)
    for f in FT:
        P(f"\n=== {f}"); W = {}
        for r in ["main", "power2"] + list(ROWS)[1:] + list(JR):
            P(f"--- {r}")
            for m in MU0:
                for M in MS:
                    s = cell(r, M, f, m)
                    if s is None: continue
                    D_, sw = T[key(r, M, f, m)]; W[r, m, M] = s; P(f"mu_0 {m:4g} M_b {M:.0e} D {fm(D_)}  swing {sw.max():.2f}  {'SETTLES' if s else 'misses'}{'' if s or np.max(np.abs(D_)) > 0.1 else ' (by the swing alone)'}")
        full = lambda r: all((r, m, M) in W for m in MU0 for M in MS); forms = lambda r: any(all(W[r, m, M] for M in MS) for m in MU0); no = lambda r: all(sum(not W[r, m, M] for M in MS) >= 2 for m in MU0)
        if full("main"):
            rows = list(ROWS); word = "FORMS" if forms("main") else "NOT EVALUABLE YET (rows missing)" if not all(full(r) for r in rows) else "DOES NOT FORM" if all(no(r) for r in rows) else "MIXED"; P(f"WORD {f}: {word}" + ("" if word != "MIXED" else "; rows that stop DOES NOT FORM: " + ", ".join(r for r in rows if not no(r))))
        if full("power2"): P(f"WORD OF ADDENDUM A1 {f}, second history: {'FORMS' if forms('power2') else 'DOES NOT FORM' if no('power2') else 'MIXED'}")
        a, b = [], []
        for m in MU0:
            for M in MS:
                k = key("main", M, f, m)
                if k in Z and f"none_{M:.0e}" in Z: D0 = score(Z[f"none_{M:.0e}"], M, f, float(Z[k]["edge"]))[1]; a.append(np.mean(np.abs(T[k][0]))); b.append(np.mean(np.abs(D0))); P(f"mu_0 {m:4g} M_b {M:.0e}: mean |D| with the term {a[-1]:.3f}, without a clock {b[-1]:.3f} (its D {fm(D0)})")
        if len(a) == 6: P(f"{f}: {'THE TERM HELPS' if np.mean(a) <= 0.5 * np.mean(b) else 'THE TERM DOES NOT HELP'} (mean |D| {np.mean(a):.3f} against {np.mean(b):.3f})")
        for M in MS:
            k = f"one_{M:.0e}_{f}"
            if k in Z: R, D_, sw = score(Z[k], M, f, R3(M)); P(f"one stiffness M_b {M:.0e} (to 0.9 R_3): D {fm(D_)}  swing {sw.max():.2f}")
        P("--- the bill: friction inside the edge")
        for m in MU0:
            for M in MS:
                best = None
                for t in TAUS:
                    if cell(f"tau{t:g}", M, f, m) is None: continue
                    k = key(f"tau{t:g}", M, f, m); D_, sw = T[k]; o = Z[k]["out"]; vf2 = math.sqrt(G * M * A0[f]); P(f"mu_0 {m:4g} M_b {M:.0e} tau {t:4g} Gyr: D {fm(D_)} swing {sw.max():.2f} {'SETTLES' if settles(D_, sw) else 'misses'}; energy taken {o[1]/max(o[5],1e-9)/vf2:.2f} flat speed^2 per unit of charge that came in ({o[5]/M:.1f} M_b), {o[1]/max(o[4],1e-9):.2f} of its infall energy")
                    if settles(D_, sw): best = t
                if any(key(f"tau{t:g}", M, f, m) in Z for t in TAUS): P(f"     longest tau that settles: {best if best else 'none of the five'}")
        P("--- the cold rule (A2): k/g_b, b, slope of rho s_r^2, s_r over the flat speed, predicted and found D"); diff = []
        for r in ["main"] + [q for q in ("j0.02", "j0.05", "j0.1", "j0.2", "j0.3")]:
            for m in MU0:
                for M in MS:
                    k = key(r, M, f, m)
                    if k not in Z: continue
                    R = radii(M, float(Z[k]["edge"])); c = cold(Z[k], M, f, R); vf = (G * M * A0[f]) ** 0.25; use = (c[:, 9] < 0.01) & (c[:, 8] >= 20); P(f"{r} mu_0 {m:g} M_b {M:.0e}: " + "; ".join(f"{R[i]:.0f} kpc: {c[i,0]:.2f}{' ABOVE g_b' if c[i,0] > 1 else ''}, {c[i,2]:.2f}, {c[i,3]:.1f}, {c[i,4]/vf:.2f}, {c[i,7]:+.2f}/{T[k][0][i]:+.2f}{'' if use[i] else ' (not used: ' + ('stiff %.2f' % c[i,9] if c[i,9] >= 0.01 else 'few shells') + ')'}" for i in range(8)))
                    g = general(Z[k], M, f, R, c[:, 0]); P("     D found / simple / general | k_kin/g_b, k_force/g_b | a0 e/g_b: " + "; ".join(f"{T[k][0][i]:+.2f} / {c[i,7]:+.2f} / {g[i,2]:+.2f} | {c[i,0]:.2f}, {g[i,0]:.2f} | {g[i,1]:+.2f}" for i in range(8)))
                    if r == "main": diff += [abs(c[i, 7] - T[k][0][i]) if np.isfinite(c[i, 7]) else 9.0 for i in range(8) if use[i]]
        if diff and full("main"): d = np.array(diff); P(f"{f}: {'THE COLD RULE HOLDS' if np.median(d) <= 0.05 and np.mean(d <= 0.10) >= 0.9 else 'THE COLD RULE DOES NOT HOLD'} ({len(d)} radii; median difference {np.median(d):.3f}, within 0.10 at {100*np.mean(d<=0.10):.0f} per cent)")
        P("--- how radial must the infall be (A2 section 3)")
        for m in MU0:
            for M in MS[1:]:
                g = [(j, *T[key(f"j{j:g}", M, f, m)]) for j in (0.02, 0.05, 0.1, 0.2, 0.3) if key(f"j{j:g}", M, f, m) in T]
                if g: P(f"mu_0 {m:g} M_b {M:.0e}: largest j that settles {max([q[0] for q in g if settles(*q[1:])], default='none')}; with |D| at most 0.10 whatever the swing {max([q[0] for q in g if np.max(np.abs(q[1])) <= 0.10], default='none')}; largest |D| at j " + ", ".join(f"{q[0]:g}: {np.max(np.abs(q[1])):.2f}" for q in g))
def test():
    """planted pulls and planted shells with known answers"""
    M, f = 2e10, "canonical"; rf = np.geomspace(1, 400, 400); lw = np.log10(A0[f] * law(G * M * body(1, rf / hdisc(M)) / rf ** 2 / A0[f])); t = np.linspace(0, 6.28, 101)[:, None]; ok = True
    for nm, lp, want in (("the law itself", lw + 0 * t, True), ("0.09 dex low", lw - 0.09 + 0 * t, True), ("0.11 dex low", lw - 0.11 + 0 * t, False), ("right on average, swinging by 0.12", lw + 0.06 * np.sin(t), False)): R, D_, sw = score(dict(rf=rf, lp=lp), M, f, 60.0); g = settles(D_, sw); ok &= g == want; P(f"{'PASS' if g == want else 'FAIL'} {nm}: D {D_[0]:+.3f} to {D_[-1]:+.3f}, swing {sw.max():.3f} -> {'settles' if g else 'misses'}")
    # shells: rho as r^-2.5, s_r 60 km/s, s_t 30 km/s everywhere: k = s_r^2/r (2.5 - 1.5)
    rng = np.random.default_rng(6); e = np.geomspace(4.08, 90, 41); r = (rng.random(400000) * (150 ** 0.5 - 1) + 1) ** 2; v = 60 * rng.standard_normal(len(r)); q = 30 ** 2 * (rng.standard_normal(len(r)) ** 2 + rng.standard_normal(len(r)) ** 2) / 2; K = np.array([np.histogram(r, e, weights=w)[0] for w in (np.ones(len(r)), v, v * v, q)]); R = radii(M, 60.0); c = cold(dict(e=e, K=K, Z=np.array([np.zeros(40), np.ones(40)])), M, f, R); k = c[:, 0] * G * M * body(1, R / hdisc(M)) / R ** 2; w = float(np.max(np.abs(k / (3600 / R) - 1))); ok &= w < 0.08; P(f"{'PASS' if w < 0.08 else 'FAIL'} planted shells: k comes back within {100*w:.1f} per cent (line 8); b {np.round(c[:,2].mean(),3)} (0.75)")
    # the rule against a direct solution of the balance
    x = 0.0
    for u in (0.02, 0.3, 3.0):
        for X in (0.5 * u / (1 + u), u / (1 + u), 1.1 * u / (1 + u)):
            gb = 1.4 * max(u - X, 0) + 0.1 * u; k = gb + X - u; e = u / (1 + u) - X; x = max(x, abs((k + law(gb - k - e)) / (gb + X) - 1))
    ok &= x < 1e-9; P(f"{'PASS' if x < 1e-9 else 'FAIL'} general rule g = k + L(g_b - k - a0 e) gives back g_b + a0 X: {x:.1e}"); x = 0.0
    for gb in (0.01, 0.1, 1.0):
        for kk in (0.0, 0.3, 0.9):
            a, b = 0.0, 1 - 1e-12
            for _ in range(80): c_ = (a + b) / 2; a, b = (c_, b) if gb * (1 - kk) > c_ * c_ / (1 - c_) else (a, c_)
            x = max(x, abs((gb + a) / (kk * gb + law(gb * (1 - kk))) - 1))
    ok &= x < 1e-6; P(f"{'PASS' if x < 1e-6 else 'FAIL'} g = k + L(g_b - k) against the balance solved by halving: {x:.1e}"); P("ALL PASS" if ok else "FAIL"); return ok
if __name__ == "__main__":
    if sys.argv[1:] == ["test"]: ok = test(); open(os.path.join(HERE, "clf6_grade_test.out"), "w").write("\n".join(L) + "\n"); sys.exit(not ok)
    main(sys.argv[1] if len(sys.argv) > 1 else OUT)
    if len(sys.argv) == 1: P("\nCLF6; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open(os.path.join(HERE, "clf6_grade.out"), "w").write("\n".join(L) + "\n")
