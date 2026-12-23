"""TNG1, after the reading, no vote: do centres whose core jumps to another clump between the two outputs drive t? The question comes from the blind program's list of open choices. python3 -W ignore -B tng1_jumps.py -> tng1_jumps.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from tng1_mend import *
if __name__ == "__main__":
    U = Z.um()
    for k in ("z02", "z03"):
        S, nh, V, I = gasm(k); F = gasm(k, how="first")[0]
        for c in "PAF":
            q = kind(S, c); r = np.sqrt(3 * S["cc"][q]); P(f"{k} class {c}: way of the centre's core against its listed velocity over V200, percentiles 50 75 90 95 99 99.9: " + f2(np.percentile(r, [50, 75, 90, 95, 99, 99.9])) + f"; share above 0.5: {(r > .5).mean():.3f}, above 1: {(r > 1).mean():.4f}")
            for cut in (1., .7, .5):
                T = {n: x[np.sqrt(3 * S["cc"]) < cut] for n, x in S.items()}; r_ = solve(T, U, c); P(f"      centres above {cut:g} left out: t {r_['t']:.2f} +- {r_['err']:.2f}, common factor {math.exp(r_['K']):.3f}, chi-square {r_['chi2']:.1f}, s " + f2(np.exp(r_["y"])))
        T = {n: x[np.sqrt(3 * F["cc"]) < 1] for n, x in F.items()}; r_ = solve(T, U, "P"); P(f"   {k} class P, centres looked for among centres only and none above 1: t {r_['t']:.2f} +- {r_['err']:.2f}, chi-square {r_['chi2']:.1f}, s " + f2(np.exp(r_["y"])))
    P("TNG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/tng1_jumps.out", "w").write("\n".join(LG) + "\n")
