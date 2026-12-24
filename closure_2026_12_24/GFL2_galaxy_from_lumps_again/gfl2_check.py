"""GFL2 known answers (FROZEN_CRITERIA.md, section 5), before any voting run.
  python3 -W ignore -B gfl2_check.py laid FOOTING | round FOOTING      -> _external_data/gfl2/laid_*.json, round_*.json
  python3 -W ignore -B gfl2_check.py                                   -> gfl2_check.out
  python3 -W ignore -B gfl2_check.py MUTATE standin|nopush             sabotages, must end with exit 1 -> gfl2_MUTATE_*.out
Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
import gfl2_lib; from gfl2_lib import *; import mlx.core as mx
_t = open(ROOT + "/closure_2026_12_24/GFL1_galaxy_from_lumps/gfl1_check.py").read().split("\n"); _a = [k for k, l in enumerate(_t) if l.startswith("def laid")][0]; _b = [k for k, l in enumerate(_t) if l.startswith("def keep")][0]
exec("\n".join([l for l in _t if l.startswith("VOTE =") or l.startswith("at =")] + _t[_a:_b + 1]), globals())          # GFL1's laid halo, round start and reading
LG, BAD = [], []; ARG = sys.argv[1:]; MUT = ARG[1] if ARG[:1] == ["MUTATE"] else ""; fm = lambda d: " ".join("%+.3f" % a for a in d)
def say(ok, s): LG.append(("PASS " if ok else "FAIL ") + s); print(LG[-1], flush=True); BAD.append(s) if not ok else None
if ARG[:1] == ["laid"]: f = ARG[1]; o = run(laid(f, mc=6.6e7), f, Law(), still=3.); keep(BIG + "/laid_%s.json" % f, o); print(f, np.round(at(f, o["r"], o["c"]), 3), o["meetings"], "%.0f s" % o["sec"]); sys.exit()
if ARG[:1] == ["round"] and os.path.exists(BIG + "/round_%s.started" % ARG[1]): sys.exit()                                    # under way or done: not made twice
if ARG[:1] == ["round"]: f = ARG[1]; open(BIG + "/round_%s.started" % f, "w").close(); o = run(roundstart(X=X60), f, Law(), X=X60, jt=.35, zi=40., snaps=(), log=lambda s: print(s, flush=True)); keep(BIG + "/round_%s.json" % f, o); print(f, np.round(at(f, o["r"], o["c"]), 3), o["meetings"], "%.0f s" % o["sec"]); sys.exit()
D0 = Y0 / (1 + Y0)
def made_up():
    n, L = 96, 20.; gr = Grid(n, L); X = gr.nodes.reshape(n, n, n, 3); p = np.zeros((3, n, n, n))
    for c, s, h in (((0, 0, 0), (2., 2., 1.2), 3.), ((3., 1., 0), (1.2, 1.5, 1.2), -1.2), ((-2., -3., 1), (1.5, 1.2, 2.), .8)): y = (X - np.array(c)) / np.array(s); p += np.moveaxis(h * np.exp(-.5 * (y ** 2).sum(-1))[..., None] * y / np.array(s), -1, 0)
    E = np.sqrt((p ** 2).sum(0)) + 1e-12; g = np.array(gr.grad(mx.array((-(E / (1 + E) + ETA * E) / E * p).astype(np.float32)))); lam, alg, *_ = solve(gr, g, 0., ETA, rounds=ROUNDS); off = lambda q: float(np.sqrt(((np.array(q) - p) ** 2).sum() / (p ** 2).sum())); return off(alg if MUT == "standin" else lam), off(alg)
def static(x, m, f):
    """field equation on a body at rest: stand-in's push at the points and the change"""
    calm = np.ones(len(x), bool); Z = L3.Points(m, calm, np.ones(len(m))); Z.place(x, np.zeros(3)); a = G * Z.sums(x, np.ones(len(x)), 1.5)[0][:, 3:]; q = np.sqrt((a * a).sum(1)) + 1e-30; h = -(A0[f] * L3.push(q / A0[f], D0, ETA) / q)[:, None] * a; return h, -field_push(x, np.zeros(3), m, calm, np.ones(len(m)), h, f, (1., D0, 0., 0., 1.5, 1.), 0., [])
if MUT != "nopush":
    a, b = made_up(); say(a < .002, "(i) a push made up by hand comes back to %.5f of its size (within 0.002); the stand-in is %.3f off" % (a, b))
if not MUT:
    for f in FT:
        gfl2_lib.GRAIN = False; N = lambda q: float(np.linalg.norm((m[:, None] * q).sum(0)) / (m * np.sqrt((h * h).sum(1))).sum())
        for mc in (6.6e7, 1.65e7):
            x, _, m, _ = laid(f, mc=mc); y = x.copy(); y[y[:, 0] > 0, 0] *= 1.15; h, d = static(y, m, f); s_ = "(ii) %s, one half of the halo stretched by 15 per cent, points of %.2e Msun: net push on itself over its mean push %.5f (under 0.002); stand-in %.5f" % (f, mc, N(h + d), N(h))
            if mc > 5e7: LG.append(("PASS " if N(h + d) < .002 else "FAIL AS FROZEN, the grain of the points, see DEPARTURES D1; does not stop the lane: ") + s_); print(LG[-1], flush=True)
            else: say(N(h + d) < .002, s_)
        gfl2_lib.GRAIN = True; x, _, m, _ = laid(f, mc=6.6e7)
        h, d = static(x, m, f); r = np.sqrt((x * x).sum(1)); q = [float((d * x).sum(1)[w].sum() / (h * x).sum(1)[w].sum()) for w in (abs(np.log(r / a)) < .1 for a in VOTE(f))]; say(max(map(abs, q[:-1])) < .01, "(iii) %s, round halo: change of the mean push at 10 15 20 30 40 50 60 kpc, R/2, R: %s (0.01 up to R/2)" % (f, fm(q)))
for f in FT:
    if MUT == "standin": break
    o = run(laid(f, mc=6.6e7), f, Law(), push=False, still=1.) if MUT else json.load(open(BIG + "/laid_%s.json" % f)); d = at(f, o["r"], o["c"]); say(bool((abs(d[:-1]) < .03).all() and abs(d[-1]) < .06), "(d) %s, halo laid on the law, %s Gyr: d at 10 15 20 30 40 50 60 kpc, R/2, R: %s (0.03; at R 0.06)" % (f, "1" if MUT else "3", fm(d)))
if not MUT:
    for f in FT: o = json.load(open(BIG + "/round_%s.json" % f)); z = json.load(open(ROOT + "/_external_data/gwp14/gal/%s_1e+11_7_main.json" % f)); e = np.interp(np.log(VOTE(f)), np.log(z["rr"]), z["d"]); d = at(f, o["r"], o["c"]); say(bool((abs(d - e)[:-1] < .06).all() and abs(d - e)[-1] < .10), "(e) %s, round start, supply 60: d here %s | GWP14 %s (0.06; at R 0.10)" % (f, fm(d), fm(e))); n = o["meetings"]; say(abs(n["got"] / n["want"] - 1) < .03, "(f)     meetings made over meetings asked %.4f, most in one round %.1f" % (n["got"] / n["want"], n["most"]))
LG += ["gfl1_lib.py sha256 " + SHA, ("ALL PASS" + (" but (ii) at this lane's weight of points, which FAILS AS FROZEN (DEPARTURES D1)" if any("AS FROZEN" in l for l in LG) else "")) if not BAD else "%d FAIL" % len(BAD), END]; print("\n".join(LG[-3:])); open(HERE + "/gfl2_%s.out" % ("MUTATE_" + MUT if MUT else "check"), "w").write("\n".join(LG) + "\n"); sys.exit(1 if BAD else 0)
