"""WBM27 step 3: mass ratios of the companions seen apart, WBM23's law fitted in each step of separation, checks, rows, word.
argv: known | read        -> _external_data/wbm27/fits.json
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; ARG = sys.argv[1]; sys.argv[1] = "none"
from wbm27_pairs import *
import json
sys.path[:0] = [str(H.parent / "WBM23_how_heavy_are_the_hidden_stars"), str(H.parents[1] / "closure_2026_12_25" / "WBM20_companion_census")]
import wbm23_law as LW
import wbm20_hide as HD
OLD, PIC = .35, .59; H = Path(__file__).resolve().parent


def data(shiftm=0., dgmax=DGMAX):
    T, MG, star, a, b, th, s = find(); M2 = T["phot_g_mean_mag"][b].astype(float) + 5 * np.log10(T["parallax"][a] / 100); m1 = HD.mass(MG[a]); m2 = HD.mass(M2) * (1 + shiftm); q = np.minimum(m2 / m1, 1.); lo = np.maximum.reduce([np.full(len(a), .1), .08 / m1, HD.mass(MG[a] + dgmax) / m1]); return dict(m1=m1, q=q, lo=lo, th=th, s=s, d=1e3 / T["parallax"][a], wd=white(M2, T["bp_rp"][b].astype(float)), dG=M2 - MG[a], c2=T["bp_rp"][b].astype(float), M2=M2)


def fit(D, k):
    k = k & (D["q"] >= D["lo"]) & (D["lo"] < .85); f = LW.fit(D["q"][k], D["lo"][k]); w = f["w"]; S = np.array([[LW.above(g, t, .5, .1) for t in LW.TT] for g in LW.GG]); m = (w * S).sum(); e = np.sqrt((w * (S - m) ** 2).sum()); b = LW.bins(D["q"][k], D["lo"][k], f["g"], f["t"]); return dict(n=int(k.sum()), g=float(f["g"]), t=float(f["t"]), gm=float(f["mean"][0]), ge=float(f["sd"][0]), S=float(m), e=float(e), seen=b[0].tolist(), law=np.round(b[1], 1).tolist(), chance=float(b[3]), lo=float(np.median(D["lo"][k])))


def show(t, f): print("%-52s %4d | g %+.2f (%+.2f +- %.2f) t %.2f | S %.3f +- %.3f | q 0.1-0.3-0.5-0.7-0.9-1 seen %s law %s chance %.3f" % (t, f["n"], f["g"], f["gm"], f["ge"], f["t"], f["S"], f["e"], f["seen"], f["law"], f["chance"]), flush=True); return f


if __name__ == "__main__":
    rng = np.random.default_rng(27); D = data(); mid = (D["m1"] >= .4) & (D["m1"] <= 1.0); in_ = lambda a, b: (D["s"] >= a) & (D["s"] < b)
    if ARG == "known":
        k = mid & in_(25, 100) & (D["lo"] < .85); lo = D["lo"][k]; print("stars' limits from the real sample (no mass ratio used): n", k.sum(), "middle", np.median(lo).round(3))
        for g, t in ((-.9, .03), (-.4, .03), (.1, .01)):
            R = []
            for _ in range(60): f = LW.fit(LW.draw(g, t, lo, rng), lo); w = f["w"]; R.append((f["g"], sum(w[i, j] * LW.above(x, y, .5, .1) for i, x in enumerate(LW.GG) for j, y in enumerate(LW.TT) if w[i, j] > 1e-6)))
            R = np.array(R); print("planted g %+.1f t %.2f: best g %+.2f +- %.2f, S %.3f +- %.3f, true %.3f" % (g, t, R[:, 0].mean(), R[:, 0].std(), R[:, 1].mean(), R[:, 1].std(), LW.above(g, t, .5, .1)))
    if ARG == "read":
        O = {}; print("stars of 0.4 to 1.0 suns, by separation"); main = O["25-100"] = show("25 to 100 au", fit(D, mid & in_(25, 100)))
        for a, b in ((100, 500), (25, 50), (50, 100), (100, 200), (200, 500), (500, 1000)): O["%d-%d" % (a, b)] = show("%d to %d au" % (a, b), fit(D, mid & in_(a, b)))
        z = mid & in_(25, 100); up, dn, d5 = data(.1), data(-.1), data(0., 5.); E = {"2 arcsec or more": fit(D, z & (D["th"] >= 2)), "without white-dwarf colours": fit(D, z & ~D["wd"]), "less than 5 mag fainter": fit(d5, z & (D["dG"] < 5)), "companions 10 % heavier": fit(up, z), "companions 10 % lighter": fit(dn, z)}; print("rows, 25 to 100 au"); [show("  " + k, v) for k, v in E.items()]
        F = {"all masses": fit(D, in_(25, 100)), "0.2 to 0.4 suns": fit(D, (D["m1"] >= .2) & (D["m1"] < .4) & in_(25, 100)), "50 to 100 au only": O["50-100"]}; [show("  " + k, v) for k, v in F.items()]
        S = [main["S"]] + [v["S"] for v in E.values()]; sy = (max(S) - min(S)) / 2; e = np.hypot(main["e"], sy); n, f = fit(D, mid & in_(100, 500) & (D["d"] < 40)), fit(D, mid & in_(100, 500) & (D["d"] >= 40)); k3 = (n["S"] - f["S"]) / np.hypot(n["e"], f["e"]); show("K3 100 to 500 au, under 40 pc", n); show("K3 100 to 500 au, beyond", f)

        def word(S, e): a, b = abs(S - OLD) / e, abs(S - PIC) / e; return "AS THE OLD LAW" if a < 2 and b >= 3 else "HEAVY, AS WBM23 SAID" if b < 2 and a >= 3 else "BETWEEN" if a >= 3 and b >= 3 and OLD < S < PIC else "CANNOT TELL"
        w = word(main["S"], e); R = {k: word(v["S"], np.hypot(v["e"], sy)) for k, v in {**E, **F}.items()}; dif = (main["S"] - O["100-500"]["S"]) / np.hypot(main["e"], O["100-500"]["e"])
        print("S = %.3f +- %.3f (fit %.3f, rows %.3f): %.1f errors from the old law, %.1f from WBM23's one law | K2 chance %.3f %s | K3 %.1f errors %s" % (main["S"], e, main["e"], sy, (main["S"] - OLD) / e, (main["S"] - PIC) / e, main["chance"], "pass" if main["chance"] > .01 else "FAIL", k3, "pass" if abs(k3) < 2.5 else "FAIL")); print("run with separation: S(25 to 100) - S(100 to 500) = %+.3f, %.1f errors" % (main["S"] - O["100-500"]["S"], dif)); print("WORD:", w if abs(k3) < 2.5 else "CANNOT TELL (K3)", "| rows with another word:", {k: v for k, v in R.items() if v != w} or "none")
        json.dump(dict(steps=O, rows={**E, **F}, S=main["S"], err=float(e)), open(OUT / "fits.json", "w"), indent=1); np.savez(OUT / "pairs.npz", **D)
