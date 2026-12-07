"""BMX1 D1 (post result): the woken mode read from the Hessian. Departure: BMX1_DEPARTURE_D1_POST_RESULT.md.
MUTATE=1: c1 = 0 (the lifted direction must not exist)."""
import itertools, json, os, sys
__file__ = os.path.abspath(__file__)
src = open(os.path.join(os.path.dirname(__file__), "bmx1.py")).read().split("# ---------------- H1: TT sector")[0]
exec(compile(src, "bmx1", "exec"))   # controls C1-C4 rerun here; definitions reused unchanged

res = {"mutate": MUTATE}
unk = Ah + Aq


def hess(L):
    return sp.Matrix([[sp.diff(L, a_, b_) / 2 for b_ in unk] for a_ in unk])


def shift(xi, twin_too):
    v = []
    for part in (0, 1):
        for (i, j) in names:
            if part == 1 and not twin_too:
                v.append(0)
            else:
                v.append(kvec[i] * xi[j] + kvec[j] * xi[i])
    return sp.Matrix(v)


E = lambda n: [1 if i == n else 0 for i in range(4)]
common = [shift(E(n), True) for n in range(4)]
twin3 = [shift(E(n), False) for n in range(3)]
v3 = shift(E(3), False)
allok = True
for nm in ("Milgrom main (alpha,beta)=(-1,1)", "footnote 20 (1,1)"):
    alv, bev = {"Milgrom main (alpha,beta)=(-1,1)": (-1, 1), "footnote 20 (1,1)": (1, 1)}[nm]
    for xv in (sp.Integer(100), sp.Integer(1), sp.Rational(1, 100), sp.Rational(1, 10**4)):
        c0v, gsv, c1v = point(alv, bev, xv)
        if MUTATE:
            c1v = 0
        for dn, (kxv, kzv) in dirs.items():
            sub = {gs: gsv, kx: kxv, kz: kzv}
            H = hess(lagr(alv, bev, c0v, c1v).subs(sub))
            H0 = hess(lagr(alv, bev, c0v, 0).subs(sub))
            rec = {"rank_c1": [H.subs(w, wv).rank() for wv in (sp.Rational(1, 3), sp.Rational(7, 2))],
                   "rank_c1_zero": [H0.subs(w, wv).rank() for wv in (sp.Rational(1, 3), sp.Rational(7, 2))]}
            nulls = [n_.subs(sub) for n_ in common + twin3]
            exact7 = all(sp.simplify(H * n_) == sp.zeros(20, 1) for n_ in nulls)
            vv = v3.subs(sub)
            rec["seven_exact_null_vectors"] = exact7
            rec["v_null_at_c1_zero"] = sp.simplify(H0 * vv) == sp.zeros(20, 1)
            rec["v_lifted_at_c1"] = sp.simplify(H * vv) != sp.zeros(20, 1)
            rec["vHv"] = str(sp.factor((vv.T * H * vv)[0]))
            # reduced determinant: drop 7 (resp. 8) coordinates where the null vectors are independent
            N7 = sp.Matrix.hstack(*nulls).subs(w, sp.Rational(1, 3))
            N8 = sp.Matrix.hstack(*(nulls + [vv])).subs(w, sp.Rational(1, 3))
            pick = lambda N, m: next(c for c in itertools.combinations(range(20), m) if N.extract(list(c), list(range(m))).det() != 0)
            d7, d8 = pick(N7, 7), pick(N8, 8)
            keep13 = [i for i in range(20) if i not in d7]
            keep12 = [i for i in range(20) if i not in d8]
            det13 = sp.factor(H.extract(keep13, keep13).det())
            det12_0 = sp.factor(H0.extract(keep12, keep12).det())
            rec["det13_c1"] = str(det13)
            rec["det12_c1_zero"] = str(det12_0)
            ratio = sp.factor(det13 / det12_0) if det12_0 != 0 else None
            rec["ratio"] = str(ratio)
            # woken-mode factor: the ratio's w-dependence
            if ratio is not None and ratio != 0:
                pw = sp.Poly(sp.numer(sp.together(ratio)), w)
                dn_ = sp.Poly(sp.denom(sp.together(ratio)), w)
                mono = len(pw.terms()) == 1 and dn_.degree() == 0
                rec["ratio_is_c1_times_monomial_in_w"] = bool(mono)
                rec["n"] = pw.degree() if mono else None
            words = []
            if rec["rank_c1"] == [13, 13] and rec["rank_c1_zero"] == [12, 12] and exact7 and rec["v_null_at_c1_zero"] and rec["v_lifted_at_c1"]:
                words.append("WOKEN MODE IS THE BROKEN SHIFT ALONG g*")
            if rec.get("ratio_is_c1_times_monomial_in_w"):
                words.append(f"WOKEN MODE HAS NO PROPAGATING FREQUENCY, ONLY w^{rec['n']} = 0")
                if rec["n"] == 4:
                    words.append("HIGHER-DERIVATIVE (OSTROGRADSKY)")
            if not words:
                words.append("NO WORD")
            rec["words"] = words
            res[f"{nm} | x={xv} | {dn}"] = rec
print(json.dumps(res, indent=1, default=str))
