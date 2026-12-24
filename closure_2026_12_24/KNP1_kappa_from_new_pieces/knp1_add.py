"""KNP1 addendum A: a0(t) = a0 (H/H0)^p, the threshold's flux as on record.  python3 -W ignore -B knp1_add.py check | run N first|half|more | grade
This lane's galaxy program with the switch AFOL read as the power p. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time, ctypes as C; from concurrent.futures import ProcessPoolExecutor, as_completed
import knp1_lib as K; from knp1_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); AD = K.BIG + "/add"; [os.makedirs(AD + x, exist_ok=True) for x in ("", "/gal")]
def chg(name, s):
    s = K.change(name, s); s = rep(s, "if (AFOL < .5) return push_0(D, D0, eps, dE); double e = EAH;", "if (AFOL == 0) return push_0(D, D0, eps, dE); double e = AFOL == 1 ? EAH : pow(EAH, AFOL);"); return s
o1, o2 = P.change, P.BIG; P.change, P.BIG = chg, AD; GP = P.build("gwp_galaxy.c", "galp.dylib", []); P.change, P.BIG = o1, o2
GP.slow.argtypes, GP.slow.restype = P4.NEW[1].slow.argtypes, C.c_long; GP.sg_now.restype = C.POINTER(C.c_double); K.proto(GP); GP.push_of.argtypes, GP.push_of.restype = [C.c_double] * 3 + [C.POINTER(C.c_double)], C.c_double
K.NEWK = (K.NEWK[0], GP)
ROW = dict(p1=dict(afol=1.), rate=dict(bfol=1.), p05=dict(afol=.5), p075=dict(afol=.75), p025=dict(afol=.25), q100=dict(afol=1., bfol=1., k=500., graze=1.), q45=dict(afol=1., bfol=1., k=225., graze=.45), q30=dict(afol=1., bfol=1., k=150., graze=.30), h30=dict(afol=1., k=150., graze=.30)); NM = dict(p1="a0 as H", rate="a0 fixed, rate as 1/H", p05="a0 as H^(1/2)", p075="a0 as H^(3/4)", p025="a0 as H^(1/4)", q100="B*, q = 1", q45="B*, q = 0.45", q30="B*, q = 0.30", h30="a0 as H, rate fixed, q = 0.30")
import gwp14 as M; FT, FEW, SMALL = M.FT, M.FEW, M.SMALL; Q.RH.update({6e11: 14., 1e12: 17.})
path = lambda a: AD + "/gal/%s_%.0e_%d_%s.json" % a
def job(a):
    f, m, i, r = a; t = time.time(); o = dict(dict(k=75., graze=.15, wb=900.), **ROW[r])
    if not os.path.exists(path(a)):
        K.use((K.NEWK[0], GP)); z = P.galaxy(f, m, i, equal=1, **o); z["sec"] = time.time() - t; json.dump(z, open(path(a) + ".tmp", "w")); os.replace(path(a) + ".tmp", path(a))
    return a, time.time() - t
def jobs(md): return [(f, m, i, r) for r in dict(first=("p1", "rate"), half=("p05",), up=("p075",), down=("p025",), B=("q100", "q45", "q30"), last=("h30",))[md] for k in range(4) for f in FT for m, H in ((3e11, FEW), (1e9, SMALL)) for i in H[k:k + 1] if not (r == "rate" and m == 1e9)]
if __name__ == "__main__":
    md = sys.argv[1]
    if md == "check":
        rng = np.random.default_rng(3); n = 0; worst = {0.: 0., .5: 0., 1.: 0.}; eps = .003; dE = C.c_double()
        put(GP, DNOW=D0N, MUTA=0.)
        from scipy.optimize import brentq
        for p in worst:
            put(GP, AFOL=p)
            for _ in range(3000):
                e = float(np.exp(rng.uniform(0, 3))); q = e ** p; D = float(np.exp(rng.uniform(np.log(1e-3), np.log(3 * q)))); thr = D0N * e / q; x = D / q; h = lambda E: max(thr, E / (1 + E)) + eps * E - x
                want = 0. if x <= thr else q * brentq(h, 0, 1e9, xtol=1e-15, rtol=1e-15, maxiter=500); got = GP.push_of(D, D0N * e, eps, C.byref(dE)); worst[p] = max(worst[p], abs(got - want) / max(want, 1e-6)); n += 1
        pass
        ok = all(v < 1e-9 for v in worst.values()); s = "%s push with a0(t) = a0 e^p, %d random fluxes and epochs, against the formula solved apart, worst: %s" % ("PASS" if ok else "FAIL", n, ", ".join("p = %g: %.1e" % kv for kv in worst.items())); print(s); open(HERE + "/knp1_add_check.out", "w").write(s + "\n"); sys.exit(not ok)
    if md == "gas":
        import knp1_check as KC; K.LAWS["Bq1"] = lambda f: dict(k=500., graze=1., wb=900., afol=1., bfol=1.); a, b = KC.gas("Bq1"), KC.gas("Bq1", e=2.); ok = abs(a[0] - 1) < .03 and abs(b[0] / a[0] / .5 - 1) < .03 and max(a[1], b[1]) < 1e-6
        s = "%s gas at rest, B* at q = 1: meetings against the textbook number %.4f today, at twice the expansion %.4f of that (0.5); motion lost over warmth gained off by %.1e" % ("PASS" if ok else "FAIL", a[0], b[0] / a[0], max(a[1], b[1])); print(s); open(HERE + "/knp1_add_gas.out", "w").write(s + "\n"); sys.exit(not ok)
    if md == "run":
        assert open(HERE + "/knp1_add_check.out").read().startswith("PASS"); FO = [f for f in FT if f in sys.argv] or list(FT); J = [a for x in sys.argv[3:] if x not in FT for a in jobs(x) if a[0] in FO and not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]):
                a, s = z.result(); n += 1; o = json.load(open(path(a))); print("%3d of %d, %5.0f s | %-34s %4.0f s  %s worst %+.3f at %.0f of %.0f kpc" % (n, len(J), time.time() - t, "%s %.0e %d %s" % a, s, "on " if o["on"] else "OFF", o["worst"], o["at"], o["R"]), flush=True)
        print("done"); sys.exit()
    if md == "grade":
        L = []; OUT = {}
        for f in FT:
            L.append("\n%s" % f); w = {}
            for r in ("p1", "rate", "p05", "p075", "p025", "q100", "q45", "q30", "h30"):
                T_ = []; ok = True; seen = False
                for m, H in ((3e11, FEW), (1e9, SMALL)):
                    z = [json.load(open(path((f, m, i, r)))) for i in H if os.path.exists(path((f, m, i, r)))]
                    if z: seen = True; k = sum(a["on"] for a in z); ok = None if ok is None else ok and k >= 3; T_.append("%.0e: %d of %d on the law, at R %s, worst %s" % (m, k, len(z), " ".join("%+.3f" % a["d"][-1] for a in z), " ".join("%+.3f" % a["worst"] for a in z))); ok = ok if len(z) == 4 else None
                if seen: w[r] = ok; L.append("  %-24s %s | %s" % (NM[r], {True: "HOLDS", False: "FAILS", None: "not all run"}[ok], " | ".join(T_)))
            word = "not all run" if None in (w.get("p1"), w.get("p05")) else "a0 MAY FOLLOW H" if w["p1"] else "a0 MAY FALL, BUT SLOWER THAN H" if w["p05"] else "a0 MUST STAND STILL"; OUT[f] = dict(rows=w, word=word); L.append("  word, one program: " + word)
        L.append("\n" + END); print("\n".join(L)); open(HERE + "/knp1_add_grade.out", "w").write("\n".join(L) + "\n"); json.dump(OUT, open(HERE + "/knp1_add_grade.json", "w"), indent=0)
