"""WGH2, after the reading, for information: at which joined weight would a word turn, with today's joined error and with half of it? python3 -W ignore -B wgh2_turn.py -> wgh2_turn.out"""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); a_ = sys.argv; sys.argv = ["x", "turn"]; s = open(HERE + "/wgh2_words.py").read(); g = {"__file__": HERE + "/wgh2_words.py", "__name__": "part"}; exec(compile(s.split('if mode == "known":')[0], "wgh2_words", "exec"), g); globals().update({k: g[k] for k in ("P", "Q", "json", "np", "FT", "soft", "stiff")})
AL, ER = json.load(open(HERE + "/wgh2_words.json"))["main"]["weight"]; G = np.arange(.60, 1.6001, .02); P(f"joined weight {AL:.3f} +- {ER:.3f}")
for lab, er in (("today's error", ER), ("half of it", ER / 2)):
    S, T = [soft(x, er) for x in G], [stiff(x, er) for x in G]
    for f in FT:
        a, h, b = np.array([q[f][0] for q in S]), np.array([q[f][3] for q in S]), np.array([q[f] for q in T]); up = lambda v, c: next((x for x, y, z in zip(G[1:], v[:-1], v[1:]) if y >= c > z), None); t3, t5, w5, h5 = up(a, 3), up(a, 5), up(b, 5), up(h, 5); q = lambda t: "never up to 1.60" if t is None else f"above {t - .01:.2f} ({(t - .01 - AL) / er:+.1f} errors from the measured weight)"
        P(f"{lab} ({er:.3f}), {f}: soft where held OPEN AGAIN {q(t3)}; with clusters below 5 {q(h5)}; one stiffness at 2 per Mpc loses its floor {q(w5)}; soft where held shut (5 or more) " + ("at no weight from 0.60 up" if a.max() < 5 else f"below {G[a >= 5].max():.2f}") + f"; score at 0.88 {np.interp(.88, G, a):.2f}")
P("WGH2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/wgh2_turn.out", "w").write("\n".join(Q) + "\n")
