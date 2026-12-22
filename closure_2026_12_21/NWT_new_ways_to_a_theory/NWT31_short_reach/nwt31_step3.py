#!/usr/bin/env python3
"""NWT31 step 3 (only because word one is PARTLY with one failed row): growth with the yielding rule, the least range the law then needs, and which power of the expansion rate a range would need.
Growth recipe = NWT26's nwt26.py, exec'd read-only up to its controls. -> nwt31_step3.out. Information only; footings never pooled."""
from nwt31_rank import *
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
src = open(os.path.join(UP, "NWT26_shrinking_reach", "nwt26.py")).read(); n = {"__file__": os.path.join(CACHE, "x.py"), "__name__": "x"}; a_, sys.argv = sys.argv, ["x"]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:src.index('P("\\n== 0. Controls")')], "nwt26", "exec"), n)
sys.argv = a_; fb, Om, En = n["fb"], n["Om"], n["En"]; STD = {}
def growth(a0, kM, rule, xi=0.0, p=2, fac=1.0):
    """NWT26's two fluids; rule 'sum' = law + cold (its own), 'yield' = baryons feel max(law's extra, cold's pull). Returns matter and gas over standard"""
    N = 1400; h = -math.log(1e-3) / N; t = math.log(1e-3) + 0.5 * h * np.arange(2 * N + 1); A_ = np.exp(t); E2_ = [float(n["E2"](x)) for x in A_]; om = [Om / x ** 3 / e for x, e in zip(A_, E2_)]
    def rk(rhs):                                                               # fixed fourth-order steps in ln a, 1400 of them: the larger-of rule has a kink that stalls an adaptive solver
        y = np.array([1., 0., 1., 0.]); Y = [y]                            # NWT26's start: cold 1, gas 0
        for i in range(N): j = 2 * i; k1 = rhs(j, y); k2 = rhs(j + 1, y + h / 2 * k1); k3 = rhs(j + 1, y + h / 2 * k2); k4 = rhs(j + 2, y + h * k3); y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); Y.append(y)
        return np.array(Y)
    def r0(j, y): g = 1.5 * om[j] * ((1 - fb) * y[0] + fb * y[1]); f = 2 - 1.5 * om[j]; return np.array([y[2], y[3], g - f * y[2], g - f * y[3]])
    if "s" not in STD: Y0 = rk(r0); STD["s"] = [np.interp(t, t[::2], Y0[:, i]) for i in (0, 1)]
    Sc, Sb = STD["s"]; d0 = (1 - fb) * Sc[-1] + fb * Sb[-1]; Wm = n["Wm"]
    def rhs(j, y):
        a = A_[j]; e2 = E2_[j]; o = om[j]; f = 2 - 1.5 * o; D = ((1 - fb) * Sc[j] + fb * Sb[j]) / d0; yy = max(fac * fb * n["GR"] * D / a ** 2 * max(y[1] / max(Sb[j], 1e-30), 1e-3) / a0, 1e-9); kp = kM / a
        ex = 1.5 * o * fb * y[1] * kp ** 2 / (kp ** 2 / float(Wm(yy)) + 4.5 * xi * n["hc"] ** 2 * e2 ** (p / 2)); cold, own = 1.5 * o * (1 - fb) * y[0], 1.5 * o * fb * y[1]
        return np.array([y[2], y[3], cold + own - f * y[2], own + (cold + ex if rule == "sum" else max(cold, ex)) - f * y[3]])
    Y = rk(rhs); o = {}
    for z in (0, 2, 2.2, 3, 4.2): u = -math.log(1 + z); q = [np.interp(u, t[::2], Y[:, i]) for i in (0, 1)]; b = [np.interp(u, t, S_) for S_ in (Sc, Sb)]; o[z] = (((1 - fb) * q[0] + fb * q[1]) / ((1 - fb) * b[0] + fb * b[1]) - 1, q[1] / b[1] - 1)
    return o
big = lambda a0, rule, **k: (max(growth(a0, kk, rule, **k)[z][0] for kk in (0.05, 0.2) for z in (0, 2)), max(growth(a0, 3.0, rule, **k)[z][1] for z in (2.2, 3, 4.2)))
P("NWT31 step 3. Growth over the standard cold component, largest over k 0.05 and 0.2 per Mpc at z 2 and today (line 2 per cent, lambda's own 0.71 of it not included), and gas at k 3, z 2.2 to 4.2 (line 5)")
for f in FEET:
    a0 = A0[f]; r = float(n["grow"](a0, 0.2, 1e4, 4)["z0"][0]) - 1; q = growth(a0, 0.2, "sum", xi=1e4, p=4)[0][0]; P(f"[{f}] control: this integrator with NWT26's own rule and xi 1e4, n 4: {100 * q:.3f} against its {100 * r:.3f} per cent")
    for rule in ("sum", "yield"): g = big(a0, rule); P(f"[{f}] no range, {'law + cold' if rule == 'sum' else 'law yields to cold'}: matter +{100 * g[0]:.1f}, gas +{100 * g[1]:.0f} per cent; web field x 1/3 and x 3: " + ", ".join(f"+{100 * big(a0, rule, fac=x)[0]:.1f}" for x in (1 / 3, 3)))
P("\nThe law yields to cold and also has its own range L (decay, z 0.3 and today alike): rows at s 1, cf 1 against L")
for f in FEET:
    for L in (50, 100, 200, 300, 500, 1000, 2000, 1e7):
        for v in ("main", "ext"):
            S = dict(arm="M", ruler="kpc", val=float(L), s=1.0, cf=1.0, **VAR[v]); k = kids(S, f); g = grade(S, f); P(f"[{f}] {v:4s} L {L:<8g} G10a {g10a(S, f):.4f} KRR {k[0]:.0f} raw {k[1]:.1f} Li {li(S, f)[0]:.1f} (30.6) X-COP {xcop(S, f):+.3f} groups {groups_fast(S, f):+.3f} MW {g['word']}")
P("\nLeast power for which a range of L today keeps growth under 2 - 0.71 per cent and gas under 5 (n[expansion rate] = 2, 4, 6, 8, 10, 12), yielding rule; 0 = no shrinking needed")
for f in FEET:
    for L in (20, 50, 100, 200, 500, 1000):
        xi = (3.0856775814913673e22 / (L * 3.0856775814913673e19) / n["hc"]) ** 2 / 4.5; o = {}
        for p in (0, 2, 4, 6, 8, 10, 12):
            g = {r: big(A0[f], r, xi=xi, p=p) for r in ("sum", "yield")}
            for r in g:
                if r not in o and g[r][0] <= .0129 and g[r][1] <= .05: o[r] = p
            if p == 0: g0 = g
            if len(o) == 2: break
        P(f"[{f}] L {L} kpc today (xi {xi:.1e}): fixed length gives matter / gas +{100 * g0['sum'][0]:.2f} / {100 * g0['sum'][1]:.1f} (law + cold), +{100 * g0['yield'][0]:.2f} / {100 * g0['yield'][1]:.1f} (yield); least power {o.get('sum', '> 12')} / {o.get('yield', '> 12')}")
open(os.path.join(HERE, "nwt31_step3.out"), "w").write("\n".join(OUT) + "\n")
