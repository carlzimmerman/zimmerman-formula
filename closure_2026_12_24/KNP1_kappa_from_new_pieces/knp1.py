"""KNP1, the runs of attempts A, B, C and I (FROZEN_CRITERIA.md section 4). GWP14's grading functions are called, not copied; no line is moved.
  python3 -W ignore -B knp1.py screen|full|rows|window N A|B|C|I ...  [canonical alt]     python3 -W ignore -B knp1.py grade -> knp1_grade.out / .json
Runs lie in _external_data/knp1; ordinary halos are GWP14's. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor, as_completed
from knp1_lib import *; import gwp14 as M; HERE = os.path.dirname(os.path.abspath(__file__)); LG = []; OLD3, EE, RE, KD, GR, MG, FEW, SMALL = M.OLD3, M.EE, M.RE, M.KD, M.GR, M.MG, M.FEW, M.SMALL; Q.RH.update({6e11: 14., 1e12: 17.})
def P_(s=""): print(s, flush=True); LG.append(s)
ROW = {"": {}, "seed": dict(seed=2), "fine": dict(bins=2., half=1), "slow": dict(wb=800.), "fast": dict(wb=1000.), "x23": dict(area=2 / 3), "x32": dict(area=1.5), "x12": dict(area=.5), "x2": dict(area=2.)}
NAME = dict(seed="another seed", fine="places, nodes and steps half as wide", slow="w_b 800 km/s", fast="w_b 1000 km/s", x23="area times 2/3", x32="area times 3/2", x12="area times 1/2", x2="area times 2"); RR = lambda v: ("seed", "fine", "slow", "fast") + (("x23", "x32") if v in "AC" else ())
def opts(r, f): v, _, w = r.partition("-"); o = {**LAWS[v](f), **ROW[w]}; h = o.pop("half", 0); o["k"] *= o.pop("area", 1.); return o, h
def path(a): return (BIG14 if a[-1] in ("ordinary", "main") else BIG) + ("/cl/" if a[0] == "c" else "/gal/") + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"
M.path = path; ld = M.ld
def job(a):
    p = path(a); t = time.time()
    if os.path.exists(p): return a, 0.
    kind, f, x, i, r = a; o, half = opts(r, f); z = galaxy(f, x, i, **({"nodes": 2.5} if half else {}), **o) if kind == "g" else cluster(x, f, i, **({"nodes": 1.5} if half else {}), **o)
    z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return a, time.time() - t
c_ = lambda f, r, kinds, E: [("c", f, k, e, r) for e in E for k in kinds]; g_ = lambda f, r, MM, H: [("g", f, m, i, r) for m in MM for i in H]
small = lambda f, r: g_(f, r, (3e11,), FEW) + g_(f, r, (1e9,), SMALL) + c_(f, r, GR, RE) + c_(f, r, KD, OLD3)
def jobs(md, v, f):
    if v == "I": return c_(f, "I", GR, RE) + c_(f, "I", KD, OLD3)
    if md == "screen": return small(f, v)
    if md == "full": return g_(f, v, (3e11, 1e11, 1e10, 1e9), range(12)) + c_(f, v, KD + GR, EE)
    return [a for w in (RR(v) if md == "rows" else ("x12", "x2")) for a in small(f, v + "-" + w)]
have = lambda J: all(os.path.exists(path(a)) for a in J)
def screen(f, r):
    w, gm, q, n = M.look(f, r, OLD3, RE, FEW, (3e11,)); q[1e9] = {i: ld("g", f, 1e9, i, r) for i in SMALL}; n[1e9] = (sum(a["on"] for a in q[1e9].values()), 0, 4); return w, gm, q, n
F_ = lambda v: " ".join("%+5.1f" % x for x in v)
def tell_(f, r, z):
    w, gm, q, n = z; v = M.word(w, gm, n); at = lambda m, j: np.median([a["d"][j] for a in q[m].values()])
    return v, "3e11: %d of 4, 1e9: %d of 4, at R %+.3f and %+.3f; C at 100 | 300 kpc, histories %s: %s | %s; groups %s: %s" % (n[3e11][0], n[1e9][0], at(3e11, -1), at(1e9, -1), " ".join("%g" % e for e in OLD3), F_([w[1][e, 100.][0] for e in OLD3]), F_([w[1][e, 300.][0] for e in OLD3]), ", ".join("%+.2f to %+.2f" % (min(a), max(a)) for a in gm), M.say(v))
if __name__ == "__main__":
    md = sys.argv[1]; FO = [f for f in FT if f in sys.argv[2:]] or list(FT); VV = [v for v in "ABCI" if v in sys.argv[2:]] or list("ABCI")
    if md != "grade":
        assert "ALL PASS" in open(HERE + "/knp1_check.out").read() and "exit 1" in open(HERE + "/knp1_MUTATE.out").read()
        J = [a for z in zip(*[sum((jobs(md, v, f) for v in VV), []) for f in FO]) for a in z if not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]):
                n += 1; a, s = z.result(); o = ld(*a); print("%3d of %d, %5.0f s | %-34s %4.0f s  %s" % (n, len(J), time.time() - t, " ".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]), s, ("on " if o["on"] else "OFF") + " worst %+.3f at %.0f of %.0f kpc, free %.3f" % (o["worst"], o["at"], o["R"], o["free"][-1]) if a[0] == "g" else "K/law at 100, 200, 300, 500 kpc " + " ".join("%.2f" % o["q"][j] for j in (1, 3, 4, 5))), flush=True)
        print("done"); sys.exit()
    OUT = {}
    for f in FT:
        P_("\n%s: a0 %.4e m/s^2, area 4 pi G/a0 = %.1f cm^2/g" % (f, A0_SI[f], AREA[f])); z = screen(f, "main"); P_("  GWP14's own runs on the screen: " + tell_(f, "main", z)[1])
        for v in "ABC":
            if not have(jobs("screen", v, f)): P_("  %s: screen not run" % v); continue
            z = screen(f, v); s, tx = tell_(f, v, z); OUT[f + " " + v] = dict(screen=s[0], why=s[1]); P_("  %s, screen: %s" % (v, tx))
            if s[0] == "FAILS": P_("  %s: CLOSED at the screen" % v); continue
            if not have(jobs("full", v, f)): P_("  %s: full set not run" % v); continue
            co = M.fits(f, "ordinary", EE); w, gm, q, n = M.look(f, v); u = M.word(w, gm, n); far = M.like(w[1], co[1]); OUT[f + " " + v].update(word=u[0], whyfull=u[1], gal={"%.0e" % m: n[m] for m in MG}, C={"%g %g" % k: x[0] for k, x in w[1].items()}, groups=gm)
            P_("  %s, FULL SET: galaxies on the law, of 12: %s; worst miss %s dex, middle miss at R %s" % (v, "; ".join("%.0e %d" % (m, n[m][0]) for m in MG), " ".join("%+.3f" % max((a["worst"] for a in q[m].values()), key=abs) for m in MG), " ".join("%+.3f" % np.median([a["d"][-1] for a in q[m].values()]) for m in MG)))
            P_("     off the law: %s" % ("; ".join("%.0e history %d %+.3f at %.0f of %.0f kpc" % (m, i, a["worst"], a["at"], a["R"]) for m in MG for i, a in q[m].items() if not a["on"]) or "none")); P_("     charge broken free inside R, largest of the twelve: %s" % " ".join("%.3f" % max(a["free"][-1] for a in q[m].values()) for m in MG))
            P_("     clusters %s, C in errors at histories %s:" % (w[0], " ".join("%g" % e for e in EE)))
            for r in (50., 100., 200., 300., 500., 1000.): P_("       %4.0f kpc %s | ordinary halos %s" % (r, F_([w[1][e, r][0] for e in EE]), F_([co[1][e, r][0] for e in EE])))
            P_("     against ordinary halos: %s" % ("no worse at any history" if not far else "worse: " + "; ".join(far))); P_("     groups: %s" % "; ".join("%g: %+.2f to %+.2f %s" % (e, min(a), max(a), "agree" if M.agree(a) else "miss") for e, a in zip(EE, gm)))
            P_("  %s: GWP14's word: %s" % (v, M.say(u))); b0 = M.core(s); fr = []
            for x in RR(v) + (("x12", "x2") if v == "A" else ()):
                r = v + "-" + x
                if not have(small(f, r)): P_("     row %-38s not run" % NAME[x]); continue
                s2, tx = tell_(f, r, screen(f, r)); turn = M.core(s2) != b0; fr += [NAME[x]] * (turn and x in RR(v)); OUT[f + " " + r] = dict(word=s2[0], why=s2[1]); P_("     %s %-38s %s: %s" % ("row" if x in RR(v) else "window", NAME[x], tx, "TURNS IT" if turn else "stands"))
            hold = {"FAILS": "CLOSED", "ALL BUT ONE": "BY A HAIR"}.get(u[0], "HOLDS"); OUT[f + " " + v].update(final=hold, fragile=fr); P_("  ATTEMPT %s, %s: %s%s, one program" % (v, f, hold, ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
        if have(jobs("", "I", f)):
            w, gm, _, _ = M.look(f, "I", OLD3, RE, (), ()); g = [M.agree(a) for a in gm]; good = w[0] == "FITS" and g[0] and any(g[1:]); OUT[f + " I"] = dict(clusters=w[0], groups=gm, ok=bool(good)); P_("  I, w_b %.0f km/s: clusters %s, C at 100 | 300 kpc %s | %s; groups %s: %s" % (LAWS["I"](f)["wb"], w[0], F_([w[1][e, 100.][0] for e in OLD3]), F_([w[1][e, 300.][0] for e in OLD3]), ", ".join("%+.2f to %+.2f" % (min(a), max(a)) for a in gm), "holds here" if good else "CLOSED"))
    P_("\n" + END); open(HERE + "/knp1_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/knp1_grade.json", "w"), indent=0, default=float)
