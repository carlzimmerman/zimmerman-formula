"""CAR1, after the fact: with every trait in the fit, what is left of gas share, what each rival would leave there, and which traits take it. python3 -W ignore -B car1_after.py widths N | comp N
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from car1_lib import *; import car1 as R1, car1_plant_lib as PL, dsc1 as D1; LG = []; c, N = sys.argv[1], int(sys.argv[2]); q = [k for k in range(len(CAND)) if CAND[k] != "area"]; IX = {k: CAND.index(k) for k in CAND}
def P(s=""): print(s, flush=True); LG.append(s)
def halo(ms, mg, model):
    r = 1.10 * 10 ** (.506 * (mg - HE) - 3.293) / 2; return D1.fore(dict(r=r, Ms=10 ** ms, Mg=10 ** mg, st=1.12 * G * 10 ** ms / r, gs=1.28 * G * 10 ** mg / r), model, None)
SETS = [("alone", []), ("size", ["size"]), ("colour", ["colour"]), ("size, colour", ["size", "colour"]), ("size, colour, tilt", ["size", "colour", "tilt"]), ("size, colour, profile", ["size", "colour", "profile"]), ("size, colour, profile, tilt", ["size", "colour", "profile", "tilt"]), ("those and distance", ["size", "colour", "profile", "tilt", "dist"]), ("all but distance", [k for k in CAND[1:] if k not in ("area", "dist")]), ("all", [k for k in CAND[1:] if k != "area"])]
if c == "comp": SETS = [("alone", []), ("crowd", ["crowd"])] + [("crowd, " + a, ["crowd", a]) for a in ("size", "colour", "area", "profile", "sersic", "dist")] + [("crowd, size, colour", ["crowd", "size", "colour"]), ("all", [k for k in CAND[1:] if k != "area"])]
TRUTH = [("law, nothing planted", "law", None), ("law + gas share", "law", "gas"), ("law + colour", "law", "colour"), ("halos by star mass, lensing", "lensing", None), ("halos by star mass, Moster", "moster", None), ("halos by star mass, Behroozi", "behroozi", None), ("law, red stars heavier by 0.1 dex per usual step of colour", "law", "stars")]
rg = np.random.default_rng(9); s = R1.Widths() if c == "widths" else R1.Speeds(); gs = s.sd["gas"]; e = {}
for lab, k in SETS:
    j = [0] + [IX[a] for a in k]; b, ch, f = s.err(j, 25); P("%-10s gas share beside %-30s %+.3f +- %.3f (chance %.3f) | %s" % (c, lab, b[0] / gs, f[0] / gs, ch[0] / gs, " ".join("%s %+.4f" % (a, v) for a, v in zip(k, b[1:]))))
P("the same reading on made-up skies, %d each: slope on gas share alone | beside size and colour | beside all; then every trait's slope with all in" % N); U0 = s.V; S = shrink(R1._d()["U"] if c == "widths" else s.c.U)[1]; rt = PL.root(S); f0 = law(U0[:, 0], U0[:, 1]) if c == "widths" else None
for lab, mod, pl in TRUTH:
    o = []
    for _ in range(N):
        U = U0 + rg.normal(size=U0.shape) @ rt.T; mt, zt, _ = cands(U, sd=s.sd); ms = U[:, 0] + (.1 * zt["colour"] if pl == "stars" else 0); add = {"gas": -.02 * zt["gas"], "colour": .02 * zt["colour"]}.get(pl, 0)
        if c == "widths": y = (law(ms, U[:, 1]) if mod == "law" else halo(ms, U[:, 1], mod)) + add + .062 * rg.standard_t(4, len(ms)) - f0; g = lambda j: s.co(j, y=y)
        else:
            v0 = (s.c.s0(ms, U[:, 1], model=mod)[s.c.R >= 30.] * 10 ** (add + .10 * rg.normal(size=len(ms)))[s.i]); n = len(s.i); W = s.c.W; bg = rg.random(n) < .17; v = np.where(bg, rg.uniform(-W, W, n), rg.normal(size=n) * np.sqrt(v0 ** 2 + EV ** 2)); v = np.where(abs(v) < W, v, rg.uniform(-W, W, n)); p0 = fit_c(v, s.s0, s.X, s.ce, W, it=25); g = lambda j: fit_c(v, s.s0, np.c_[s.X, s.Z[:, j]], s.ce, W, th=np.r_[p0[0], np.zeros(len(j))], f=p0[1], it=25)[0][-len(j):]
        A = g(q); o.append(np.r_[g([0])[0] / gs, g([0, IX["size"], IX["colour"]])[0] / gs, A[0] / gs, A])
    m, d = np.mean(o, 0), np.std(o, 0); P("%-58s %+.3f | %+.3f | %+.3f (scatter %.3f) | %s" % (lab, m[0], m[1], m[2], d[2], " ".join("%s %+.4f" % (CAND[k], v) for k, v in zip(q, m[3:]))))
P(END); open(os.path.join(HERE, "car1_after_%s.out" % c), "w").write("\n".join(LG) + "\n")
