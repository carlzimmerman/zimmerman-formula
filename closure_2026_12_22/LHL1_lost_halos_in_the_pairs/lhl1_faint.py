"""LHL1, after the fact, no vote: do the two sources disagree about the same kind of galaxy? Source C reads faint companions (log star mass 9.95 to 10.6) round centrals of 10.6 to 11.7. Source S's own fit, and the steady crowd of addendum A1, for exactly that kind.
  python3 -W ignore -B lhl1_faint.py   -> lhl1_faint.out, .json
Written after the blind program's own after-the-fact rows had shown t near 0.3 for satellites below 10.6. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import lhl1_simba as Z; from lhl1_simba import *; import lhl1_steady as Y
KIND = {"faint": (9.95, 10.6, 10.6, 11.7), "faint, all centrals": (9.95, 10.6, 10.6, 99.), "heavy, more than 0.5 below": None, "P": None}
def kind(T, c, lo=.08, hi=1.):
    k = (T["d"] > 40) & (T["x"] >= lo) & (T["x"] < hi)
    if c == "P": return k & (T["ls"] >= 10.6) & (np.abs(T["ls"] - T["lh"]) <= .5)
    if c.startswith("heavy"): return k & (T["ls"] >= 10.6) & (np.abs(T["ls"] - T["lh"]) > .5)
    a = KIND[c]; return k & (T["ls"] >= a[0]) & (T["ls"] < a[1]) & (T["lh"] >= a[2]) & (T["lh"] < a[3])
if __name__ == "__main__":
    U = um(); r_ = 10 ** U["lM"] * U["xv"] / (U["M2"] * U["x"]); U["w2"] = U["vv"] * r_; U["A"] = U["w2"] / U["u2"]; S, _, _ = simba(); S["w2"] = S["vv"]; S["A"] = S["vv"] / S["u2"]; vr = Y.simba_vr(S); C = json.load(open(HERE + "/lhl1_sky_real.json")); out = {}; L_ = 147.058824 * UH
    for c in KIND:
        cl = lambda T, c_: kind(T, c); Z.cls = cl; globals()["cls"] = cl
        for q in ("main", "one"):
            r = Z.solve(S, U, c, q); keep = lambda s: None; rng = np.random.default_rng(5); o = np.linspace(0, UBOX, 4)[:3]; kp = ~U["orp"] | (rng.random(len(U["d"])) < QS[q](U["d"])); u2 = U["u2"] * np.where(U["orp"], (1 + .6 * fac(U)) ** 2, 1.); tt = []
            for i in range(27):
                a = np.array([o[i % 3], o[i // 3 % 3], o[i // 9]]); X = (U["P"] - a) % UBOX; k = kp & (X < L_).all(1); R = dict(P=X[k] / L_ * 3, d=U["d"][k], x=U["x"][k], u2=u2[k], ls=U["ls"][k], lh=U["lh"][k]); ks = kind(R, c); tt.append(fit(data(R, ks)[0], model(U, kind(U, c), q), berr(R, ks))[0])
            e = max(math.hypot(r["eS"], r["eU"]), float(np.std(tt, ddof=1))); cc = C[f"desi|{q}"]; z = (r["t"] - cc["t"]) / math.hypot(e, cc["err"]); out[f"{c}|{q}"] = dict(t=r["t"], err=e, planted=float(np.mean(tt)), against_C=z); P(f"{c}, q {q}: Simba t {r['t']:.2f} +- {e:.2f} (planted 0.60 comes back as {np.mean(tt):.2f}; numbers {r['n'].astype(int).tolist()}; common factor {math.exp(r['K']):.3f}; chi-square {r['chi2']:.1f}); less source C ({cc['t']:.2f} +- {cc['err']:.2f}): {z:+.1f} joint errors")
        kb = kind(S, c); ks, ku = kind(S, c, 0., 1.2), kind(U, c, 0., 1.2); b0 = 1 - (3 * S["w2"][kb] - vr[kb]).sum() / (2 * vr[kb].sum()); e = berr(S, kb); wq = np.where(U["orp"], QS["main"](U["d"]), 1.); U2 = dict(U, u2=U["w2"]); y = .5 * np.log(Y.crowd(U["x"][ku], U["A"][ku], U["w2"][ku], wq[ku], b0)); t = fit(y, model(U2, kind(U, c), "main"), e)[0]; sj = Y.crowd(S["x"][ks], S["A"][ks], S["w2"][ks], np.ones(ks.sum()), b0); ms = .5 * np.log(Y.means(S, ks, "w2", np.ones(ks.sum())) / sj); tm = fit(y + ms, model(U2, kind(U, c), "main"), e)[0]; out[f"{c}|crowd"] = dict(t=float(t), with_miss=float(tm)); P(f"   steady crowd, q main: t {t:.2f}, with Simba's own miss taken over {tm:.2f} (beta {b0:.2f}; measured over equation in Simba " + f2(np.exp(ms), 2) + ")")
    json.dump(out, open(HERE + "/lhl1_faint.json", "w"), indent=0); P("LHL1, after the fact, no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/lhl1_faint.out", "w").write("\n".join(LG) + "\n")
