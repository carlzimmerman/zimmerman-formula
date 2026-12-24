"""KNP1 addendum B, second stage: groups and clusters for B* (q = 1: S; 0.45: T; 0.30: U), graded with GWP14's word through knp1.py.
  python3 -W ignore -B knp1_set.py run N S [T U] [canonical alt] | full N S | rows N S | grade
Galaxies of the first stage are taken over from knp1_add.py's runs. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys, shutil, os; ARG = sys.argv[1:]; import knp1_lib as K
for v, q in (("S", 1.), ("T", .45), ("U", .30)): K.LAWS[v] = lambda f, q=q: dict(k=500 * q, graze=q, wb=900., afol=1., bfol=1.)
import knp1 as N1; from knp1 import *; OLDN = dict(S="q100", T="q45", U="q30"); N1.NAME.update(k23="rate times 2/3", k32="rate times 3/2"); N1.ROW.update(k23=dict(area=2 / 3), k32=dict(area=1.5)); N1.RR = lambda v: ("seed", "fine", "slow", "fast", "k23", "k32")
def take(v):
    for f in FT:
        for m, H in ((3e11, FEW), (1e9, SMALL)):
            for i in H:
                a, b = N1.BIG + "/add/gal/%s_%.0e_%d_%s.json" % (f, m, i, OLDN[v]), path(("g", f, m, i, v))
                if os.path.exists(a) and not os.path.exists(b): shutil.copy(a, b)
[take(v) for v in OLDN]
def todo(md, v, f):
    if md == "run": return c_(f, v, GR, RE) + c_(f, v, KD, OLD3)
    if md == "full": return g_(f, v, (3e11, 1e11, 1e10, 1e9), range(12)) + c_(f, v, KD + GR, EE)
    return [a for w in N1.RR(v) for a in small(f, v + "-" + w)]
if __name__ == "__main__":
    md = ARG[0]; VV = [v for v in "STU" if v in ARG[1:]] or ["S"]; FO = [f for f in FT if f in ARG[1:]] or list(FT)
    if md != "grade":
        J = [a for v in VV for z in zip(*[todo(md, v, f) for f in FO]) for a in z if not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(ARG[1])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]):
                n += 1; a, s = z.result(); o = ld(*a); print("%3d of %d, %5.0f s | %-34s %4.0f s  %s" % (n, len(J), time.time() - t, " ".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]), s, ("on " if o["on"] else "OFF") + " worst %+.3f at %.0f of %.0f kpc" % (o["worst"], o["at"], o["R"]) if a[0] == "g" else "K/law at 100, 200, 300, 500 kpc " + " ".join("%.2f" % o["q"][j] for j in (1, 3, 4, 5))), flush=True)
        print("done"); sys.exit()
    OUT = {}
    for f in FT:
        P_("\n%s" % f); z = screen(f, "main"); P_("  GWP14's own runs on this set: " + tell_(f, "main", z)[1])
        for v in "STU":
            q = K.LAWS[v](f)["graze"]
            if not have(small(f, v)): P_("  B*, q = %g: not all run" % q); continue
            z = screen(f, v); s, tx = tell_(f, v, z); OUT[f + " " + v] = dict(screen=s[0], why=s[1]); P_("  B*, q = %g: %s" % (q, tx))
            if have(todo("full", v, f)):
                co = M.fits(f, "ordinary", EE); w, gm, qq, n = M.look(f, v); u = M.word(w, gm, n); far = M.like(w[1], co[1]); OUT[f + " " + v].update(word=u[0], whyfull=u[1], gal={"%.0e" % m: n[m] for m in MG})
                P_("     FULL SET: on the law, of 12: %s; worst miss %s; middle miss at R %s" % ("; ".join("%.0e %d" % (m, n[m][0]) for m in MG), " ".join("%+.3f" % max((a["worst"] for a in qq[m].values()), key=abs) for m in MG), " ".join("%+.3f" % np.median([a["d"][-1] for a in qq[m].values()]) for m in MG)))
                P_("     off the law: %s" % ("; ".join("%.0e history %d %+.3f at %.0f of %.0f kpc" % (m, i, a["worst"], a["at"], a["R"]) for m in MG for i, a in qq[m].items() if not a["on"]) or "none"))
                P_("     clusters %s, C in errors at histories %s:" % (w[0], " ".join("%g" % e for e in EE)))
                for r in (50., 100., 200., 300., 500., 1000.): P_("       %4.0f kpc %s | ordinary halos %s" % (r, F_([w[1][e, r][0] for e in EE]), F_([co[1][e, r][0] for e in EE])))
                P_("     against ordinary halos: %s" % ("no worse at any history" if not far else "worse: " + "; ".join(far))); P_("     groups: %s" % "; ".join("%g: %+.2f to %+.2f %s" % (e, min(a), max(a), "agree" if M.agree(a) else "miss") for e, a in zip(EE, gm))); P_("     GWP14's word: %s" % M.say(u))
            for x in N1.RR(v):
                r = v + "-" + x
                if have(small(f, r)): s2, tx = tell_(f, r, screen(f, r)); turn = M.core(s2) != M.core(s); OUT[f + " " + r] = dict(word=s2[0], why=s2[1], turns=turn); P_("     row %-38s %s: %s" % (N1.NAME[x], tx, "TURNS IT" if turn else "stands"))
    P_("\n" + END); open(HERE + "/knp1_set.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/knp1_set.json", "w"), indent=0, default=float)
