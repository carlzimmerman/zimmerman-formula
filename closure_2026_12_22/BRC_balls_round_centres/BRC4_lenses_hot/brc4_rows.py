#!/usr/bin/env python3
"""BRC4 question 1: controls, then KRR, Li et al., X-COP and groups at sigma 0.05, terms added and larger-only, every reading of CANDIDATES.md; the steps from the quick look to the frozen energy; where T2 acts in hot systems (question 5, but for G13a).
nice -n 10 python3 -W ignore -B brc4_rows.py [MUTATE] -> brc4_rows[_MUTATE].out, .json   MUTATE: a0 times 2, the law-alone control must fail, exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from brc4_grade import *
import blw6_lib as B6
P = Out("brc4_rows"); RES = {}
P(f"BRC4 rows{' MUTATE (a0 times 2)' if MUT else ''}. Lines: KRR 73.68, Li et al. 30.58, X-COP |mean| 0.05 dex, groups at R2500 FOLLOW. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\n\n== 1. Controls")
KN = dict(canonical=(127.03, 74.0), alt=(95.08, 58.7))
for f in FEET: t = table(f, Opt(sig=0, X1=0), nohalo=True); a, b, c = krr(t, f), krr33(t, f), li(t); P.check(f"law_alone {f}", abs(a / KN[f][0] - 1) < .03 and abs(c / KN[f][1] - 1) < .03 and abs(a - b) < .05, f"KRR {a:.1f}, through nwt33_lib {b:.1f} (record {KN[f][0]}); Li {c:.1f} ({KN[f][1]})")
if MUT: P.end()
def rec(x, ob, co, z):
    """the halo alone with BLW6's own shells and answer, to give its stored numbers back"""
    R2 = co.e[-1]; sh = (np.sqrt(np.maximum(co.e[1:] * co.e[:-1], 0)), np.diff(np.r_[0., co.C[1:]])); rg = np.geomspace(.01, 1, 14) * sh[0][-1]; ci = lambda s, q: np.interp(np.log(q), np.log(s[0]), np.cumsum(s[1]) - s[1] / 2); c0, b0 = ci(sh, rg), ob.inside(rg); s2 = B6.answered(sh, rg, B6.answer(b0 + c0, c0)); return ob.inside(x) + ci(s2, x)
import brc4_grade as GG
T = np.array([rec(RL, Matter(10 ** lg), halo(m200(10 ** lg), .3, 91), .3) / 10 ** lg for lg in LGG]); keep = GG.system
def old_sys(x, ob, co, z, f, o, **k): M = rec(x, ob, co, z); return (M, co, None) if k.get("more") else M
GG.system = old_sys; hal = GG.make_halo; GG.make_halo = lambda M, z, *a, **k: (halo(M, z, 91), float(par(M, z)[1])); xo, go = xcop("canonical", None), groups("canonical", None); GG.system = keep; GG.make_halo = hal
P.check("halos_alone, BLW6's shells", abs(krr(T, "canonical") / 433.2 - 1) < .01 and abs(li(T) / 101.7 - 1) < .02 and abs(xo - .022) < .003 and abs(go[0] + .111) < .003, f"KRR {krr(T, 'canonical'):.1f} (433.2), Li {li(T):.1f} (101.7), X-COP {xo:+.3f} (+0.022), groups {go[0]:+.3f} +- {go[1]:.3f} (-0.111 +- 0.055)")
t0 = table("canonical", None); x0, g0 = xcop("canonical", None), groups("canonical", None); RES["halos"] = dict(krr=krr(t0, "canonical"), li=li(t0), li_env=li(t0, True), xcop=x0, groups=g0)
P(f"The same halos with the answer worked out at shell edges (used from here on): KRR {krr(t0, 'canonical'):.1f}, Li {li(t0):.1f}, X-COP {x0:+.3f}, groups {g0[0]:+.3f} +- {g0[1]:.3f} {g0[2]}. BLW6's answered() moves each shell half a step inward in mass, so its halos are about 3 per cent light; DEPARTURES.md D1")
P("\n== 2. From the quick look to the frozen energy, one change after the other (sigma 0.05)")
st = [("quick look's simplifications, my code", Opt(mean="today", push=False, solved=False, larger=True, ballD=True)), ("+ D from the real blurred profile", Opt(mean="today", push=False, solved=False, larger=True)), ("+ physical mean at the lens (z 0.3)", Opt(push=False, solved=False, larger=True)), ("+ D's push, H and H2 solved", Opt(larger=True)), ("+ terms added: the frozen energy", Opt())]
for f in FEET:
    for n, o in st: t = table(f, o); v = krr(t, f), li(t); RES[f"step|{f}|{n}"] = v; P(f"[{f}] {n:42s} KRR {v[0]:6.1f} | Li {v[1]:5.1f}{ok(v[1], 'li')}")
def quick(f):
    """the quick look again: BLW6's shells and answer, no push, H and H2 not solved, larger of the two, D of a point holding the ball's mass, today's mean"""
    o = Opt(mean="today", push=False, solved=False, larger=True, ballD=True); T = []
    for lg in LGG:
        Mb = 10 ** lg; h = halo(m200(Mb), .3, 91); sh = (np.sqrt(np.maximum(h.e[1:] * h.e[:-1], 0)), np.diff(np.r_[0., h.C[1:]])); ci = lambda s, q: np.interp(np.log(q), np.log(s[0]), np.cumsum(s[1]) - s[1] / 2, left=0); rg = np.geomspace(.01, 1, 14) * sh[0][-1]; co = lambda s: Matter(0., s[0], np.cumsum(s[1]) - s[1] / 2)
        c = ci(sh, rg); far = extra(rg, Matter(Mb), co(sh), .3, f, o)["t2"] * rg ** 2 / GK; s2 = B6.answered(sh, rg, B6.answer(Mb + c + far, c)); O = extra(RL, Matter(Mb), co(s2), .3, f, o); T.append((Mb + ci(s2, RL) + on_light(O, o) * RL ** 2 / GK) / Mb)
    return np.array(T)
for f, k, l in (("canonical", 133.4, 22.9), ("alt", 119.2, 28.9)): t = quick(f); a, b = krr(t, f), li(t); P.check(f"quick look comes back {f}", abs(a / k - 1) < .04 and abs(b / l - 1) < .06, f"with BLW6's shells as well: KRR {a:.1f} ({k}), Li {b:.1f} ({l})")
P("\n== 3. Rows at sigma 0.05. The first line of each footing decides")
RD = [("frozen energy (decides)", Opt(), {}), ("only the larger of the two", Opt(larger=True), {}), ("mean inside rho_s", Opt(inrho=True), {}), ("today's mean", Opt(mean="today"), {}), ("K2 of any sign", Opt(signed=True), {}), ("T2 not in the halo's answer", Opt(), dict(far_in_answer=False)), ("T2 alone", Opt(t1=False), {}), ("T1 alone", Opt(sig=0), {}), ("no law, same halos", None, {}), ("T2 lets go at X = 10 (ADDED AFTER THE FREEZE)", Opt(X2=10), {})]
for f in FEET:
    for n, o, k in RD:
        t = table(f, o, **k); v = dict(krr=krr(t, f), li=li(t, full=True)[0], level=li(t, full=True)[1], li_env=li(t, True), xcop=xcop(f, o, **k), groups=groups(f, o, **k), groups500=groups(f, o, r25=False, **k) if n in ('frozen energy (decides)', 'no law, same halos') else None); RES[f"row|{f}|{n}"] = v
        P(f"[{f}] {n:28s} KRR {v['krr']:6.1f}{ok(v['krr'], 'krr')} | Li {v['li']:5.1f}{ok(v['li'], 'li')} (level {v['level']:.2f}) | X-COP {v['xcop']:+.3f}{ok(abs(v['xcop']), 'xcop')} | groups R2500 {v['groups'][0]:+.3f} +- {v['groups'][1]:.3f} {v['groups'][2]}" + (f"; R500 {v['groups500'][0]:+.3f} {v['groups500'][2]}" if v['groups500'] else ''))
P("\n== 4. Where T2 acts at sigma 0.05: extra pull of T2 with its push over the whole pull, per cent, at R2500, R500, R200, 1.5, 2, 3 and 5 R200 (halo cut at R200); D2 there; N of all matter over a0")
for f in FEET:
    for M, z, n in ((1e12, .3, "galaxy"), (1e13, .3, "small group"), (6e13, .03, "group"), (3e14, .07, "cluster"), (1e15, .07, "big cluster")):
        co, R2 = halo(M, z), float(par(M, z)[1]); cc = par(M, z)[0]; xx = np.geomspace(.05, 1, 400); d = 200 * B6.mn(xx * cc) / B6.mn(cc) / xx ** 3; fr = [float(np.interp(-q, -d, xx)) for q in (2500, 500)] + [1, 1.5, 2, 3, 5]; x = np.array(fr) * R2; g = (gas(.13 * M * .8, .65 * R2, 1.2) if M > 5e13 else Matter(.08 * M if M > 5e12 else .03 * M)); m, c, O = system(x, g, co, z, f, Opt(), more=True); N_ = GK * (g.inside(x) + c.inside(x)) / x ** 2; s = 100 * (O["t2"] + O["p2"]) / (GK * m / x ** 2); RES[f"where|{f}|{n}"] = [s.tolist(), O["D2"].tolist(), (N_ / A0[f]).tolist()]
        P(f"[{f}] {n:12s} {M:.0e}: {np.round(s, 1).tolist()} | D2 {np.round(O['D2'], 2).tolist()} | N/a0 {np.round(N_ / A0[f], 3).tolist()}")
P.end(RES)
