"""WOG1, after the fact (no word): do FASHI and ALFALFA agree; both together; two causes at once; halo recipes shaken. python3 -W ignore -B wog1_after.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wog1_run import *; import wog1 as W
J = json.load(open(os.path.join(HERE, "wog1_word.json"))); F = json.load(open(os.path.join(HERE, "wog1_forecast.json")))
for ft in P.A0:
    A, B = J["FASHI|" + ft], J["ALFALFA|" + ft]; a, b, ca, cb = (np.array(q) for q in (A["b"], B["b"], A["ch"], B["ch"])); d = a - b; e = np.hypot(ca, cb); I = np.diag(1 / e ** 2); m = (I @ d).sum() / I.sum(); say("%s: FASHI less ALFALFA " % ft + " ".join("%+.3f(%.3f)" % q for q in zip(d, e)) + "; one shift for all %+.3f, chi2 about it %.1f for 5" % (m, ((d - m) ** 2 / e ** 2).sum()))
    wa, wb = ca ** -2, cb ** -2; b2 = (a * wa + b * wb) / (wa + wb); Sa, Sb = np.array(A["C"]) - np.diag(ca ** 2), np.array(B["C"]) - np.diag(cb ** 2); extra = np.diag(np.maximum(((d - m) ** 2 - e ** 2), 0) / 4); C = np.diag(1 / (wa + wb)) + .5 * (Sa + Sb) + extra; o = dict(b=b2, C=C); O = {}
    fb = F["ALFALFA|canonical"] if ft == "canonical" else None; fa = F["FASHI|" + ft]; al = F["FASHI|canonical"]
    for k in fa: O[k] = dict(beta=((np.array(fa[k]["beta"]) * wa + (np.array(F["ALFALFA|canonical"][k]["beta"]) + np.array(fa[k]["beta"]) - np.array(al[k]["beta"])) * wb) / (wa + wb)).tolist())
    say("  both skies together, their gap beyond chance taken as error: " + " ".join("%+.3f(%.3f)" % q for q in zip(b2, np.sqrt(np.diag(C))))); showr(rivals(o, O))
    B_ = {k: np.array(v["beta"]) for k, v in fa.items()}; e0 = B_["e law, gas counts fully"]; g = np.array([0, .25, .5, .75, 1.]); Ka = np.array([e0] + [B_[k] for k in B_ if k[:2] == "a "]) - e0; I = np.linalg.inv(np.array(A["C"]) + np.eye(6) * .003 ** 2); I2 = np.linalg.inv(C + np.eye(6) * .003 ** 2)
    for n in ("d calm charge, supply with stars", "c halos by star mass, lensing", "c halos by star mass, Moster", "c halos by ordinary mass"):
        for lab, y, Q_, G_ in (("FASHI", a, I, B_[n]), ("both", b2, I2, np.array(O[n]["beta"]))):
            c = [float((y - G_ - np.array([np.interp(k, g, Ka[:, j]) for j in range(6)])) @ Q_ @ (y - G_ - np.array([np.interp(k, g, Ka[:, j]) for j in range(6)]))) for k in np.linspace(0, 1, 101)]; i = int(np.argmin(c)); say("     %s: %s with star masses wrong by k = %.2f: chi2 %.1f for 5 (%.1f errors)" % (lab, n, i / 100, c[i], sig(c[i], 5)))
t = widths(); K = steps(t); f = fore(t, P.A0["canonical"]); base = D.fore; a = np.array(J["FASHI|canonical"]["b"]); C = np.array(J["FASHI|canonical"]["C"]) + np.eye(6) * .003 ** 2
def shaken(m, dm=0., dc=0., tilt=0.):
    def g(T, model, a0): return base(T, model, a0, dm=dm, dc=dc)
    o = []
    for s in range(3): D.fore = g; v = speeds(t, m, "canonical", np.random.default_rng(100 + s)); D.fore = base; o.append([beta(t, v - f, k) for k in K])
    return np.mean(o, 0)
say("halo recipes shaken, FASHI canonical")
for m in ("moster", "lensing", "behroozi"):
    for lab, kw in (("as it is", {}), ("halo mass +0.15", dict(dm=.15)), ("halo mass -0.15", dict(dm=-.15)), ("denser by 0.1", dict(dc=.1)), ("less dense by 0.1", dict(dc=-.1))): b = shaken(m, **kw); d = a - b; c = float(d @ np.linalg.inv(C) @ d); say("   %-9s %-18s " % (m, lab) + " ".join("%+.3f" % q for q in b) + "  chi2 %.1f for 6 (%.1f errors)" % (c, sig(c, 6)))
say(END); open(os.path.join(HERE, "wog1_after.out"), "w").write("\n".join(LG) + "\n")
