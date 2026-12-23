"""Step 3: the real numbers, both footings.
Note: the first run handed the shift-and-share fit its three columns in the wrong order (all values ran to their bounds, no answer).
The order is now the one tested in s_mix.py. The method itself was not changed. q was not touched."""
from s_lib import *
from s_mix import parts, fit, join
d, z = load(); Y = split(d, z["y"]); C = split(d, z["cube"]); L = split(d, z["lone"]); A = {s: np.ones(len(Y[s]), bool) for s in SETS}
save = {}
for foot in A0:
    O = build(d, foot); B = build(d, foot, size_terms); print("==", foot)
    for nm, o, I in (("q", O, A), ("q_lone", O, L), ("q_bare", B, A), ("q_bare LONE", B, L), ("q of the not LONE (after the fact)", O, {s: ~L[s] for s in SETS})):
        r = measure(o, Y, I, C); print(show(nm, r)); save[foot+" "+nm] = r
        if nm == "q": print("   errors, cubes / shuffles:", {k: (round(r[k]["cube"], 4), round(r[k]["shuf"], 4)) for k in ["joined"]+SETS}, " chi2 between sets %.2f of 2" % sum(((r[s]["q"]-r["joined"]["q"])/r[s]["err"])**2 for s in SETS))
    # second route: one plain weighted regression, everything in one matrix, by QR-type least squares
    t = []
    for s in SETS:
        o = O[s]; w = o.S/o.sp; X = np.column_stack([Y[s], np.ones(len(w)), o.T/o.S[:, None], np.eye(o.g.max()+1)[o.g]/w[:, None]])
        X = X*w[:, None]; n = np.sqrt((X*X).sum(0)); t.append(np.linalg.lstsq(X/n, o.u, rcond=1e-10)[0][0]/n[0])
    print("   second route q:", np.round(t, 5), " first route:", np.round([O[s].slope(Y[s]) for s in SETS], 5))
    for nm, I in (("all", A), ("LONE", L)):
        R = []
        for s in SETS:
            tt, yr, zz = parts(O[s], Y[s], I[s]); R.append(fit(zz, tt, yr, C[s][I[s]]))
        a, ea = join(R, "a", "ea"); b, eb = join(R, "share", "eshare")
        print(f"   {nm}: SHIFT {a:+.3f} +- {ea:.3f}; SHARE of slow discs per unit y {b:+.3f} +- {eb:.3f}; per set shift {[round(r['a'],3) for r in R]} share {[round(r['share'],3) for r in R]} +- {[round(r['eshare'],3) for r in R]}, mean share {[round(r['mean_share'],3) for r in R]}, offset {[round(r['off'],1) for r in R]}")
json.dump(save, open(HERE/"s_main.json", "w"), indent=1, default=float)
