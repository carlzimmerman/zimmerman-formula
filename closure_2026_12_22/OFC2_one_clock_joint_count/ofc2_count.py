"""OFC2 step 3: the joint count. python3 -B ofc2_count.py [--sabotage] -> ofc2_count.out/.json or ofc2_sabotage.out/.json (exit 1)
Rules FROZEN_CRITERIA.md sections 3 to 5, DEPARTURES.md. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
from ofc2_core import *; from scipy.stats import chi2, norm; SAB = "--sabotage" in sys.argv; NAME = "ofc2_sabotage" if SAB else "ofc2_count"; Q = []; RES = {}
def P(s=""): print(s, flush=True); Q.append(s)
CD = load(); Z = np.load(HERE+"/ofc2_model/map.npz"); assert np.allclose(Z["PG"], PG); H0, T0, RAW = curves_table(), pairs_table(), pairs_counts(); LAB = ("C", "H", "P"); no19 = [i for i, k in enumerate(NAMES) if k != "A2319"]; ALL = list(range(12))
def errs(S, k):
    """chance of a sum of k squared scores this large, two-sided errors of a bell curve"""
    return float(norm.isf(chi2.sf(S, k)/2))
def best(parts): s = sum(parts); j = int(np.argmin(s)); return math.sqrt(s[j]), j
P("OFC2 "+("SABOTAGE: the cold mass of every real cluster replaced by the standing clock of mu 3" if SAB else "REAL COUNT")+"; footings apart, never pooled; mu in per Mpc, P in (km/s)^2")
for f in FT:
    a0 = A0[f]; R = RES[f] = {}; P(f"\n================ {f} ================"); CC = CD; N1 = (1.0,) if SAB else NS; V = {}
    if SAB: M, e, q = plant(CD, a0, 1., np.array([P_of(3.)]), cold_target(CD, a0)); CC = {k: dict(CD[k], M=M[i, 0]) for i, k in enumerate(NAMES)}; P("planted edges, kpc: "+" ".join(f"{x:.0f}" for x in e[:, 0]))
    def three(n, common=.2, outer=0, low=False, keep=ALL, hk="half", pk="four", hd=1., pd=1.):
        """the three parts on PG"""
        k = (n, outer, low)
        if k not in V: V[k] = [np.array(x)[:, :, 0] for x in zip(*[A_grid(CC[c], a0, n, (), outer, low) for c in NAMES])]
        N = np.load(f"{HERE}/ofc2_model/null_{f}_{n:g}.npz"); m = (V[k][0]-N["off"][outer])[keep].mean(0); er = np.sqrt((N["sd"][outer][keep]**2).sum(0)/len(keep)**2+common**2); return np.maximum(m/er, 0)**2, read(H0[f], Z[f"{f}|{n}|{hk}"])/hd, read(T0[f], Z[f"{f}|{n}|{pk}"])/pd
    X = {}
    P("  n |     X | best P    | mu if n = 1, or equal mu (curves, pairs) | C     H     P (squared errors) | mean A, offset, error | edges R of the clusters, kpc (middle, range) | X without C, H, P")
    for n in N1:
        t = three(n); x, j = best(t); A, E = V[n, 0, False]; N = np.load(f"{HERE}/ofc2_model/null_{f}_{n:g}.npz"); lo = [best([u for i, u in enumerate(t) if i != q]) for q in range(3)]; mh, mp = float(Z[f"{f}|{n}|half"][j]), float(Z[f"{f}|{n}|four"][j])
        X[n] = x; er = math.sqrt((N["sd"][0][:, j]**2).sum()/144+.04); R[f"{n:g}"] = dict(X=x, P=float(PG[j]), mu_curves=mh, mu_pairs=mp, parts={k: float(u[j]) for k, u in zip(LAB, t)}, left_out={k: dict(X=v, P=float(PG[i])) for k, (v, i) in zip(LAB, lo)}, A={k: float(A[i, j]) for i, k in enumerate(NAMES)}, edge={k: float(E[i, j]) for i, k in enumerate(NAMES)}, meanA=float(A[:, j].mean()), offset=float(N["off"][0][:, j].mean()), err=er)
        P(f"{n:5g} | {x:5.2f} | {PG[j]:.3e} | "+(f"mu {mh:.2f}".ljust(40) if n == 1 else f"{mh:.2f}, {mp:.2f}".ljust(40))+f" | {t[0][j]:5.2f} {t[1][j]:5.2f} {t[2][j]:5.2f}             | {A[:, j].mean():.2f}, {N['off'][0][:, j].mean():.2f}, {er:.2f}       | {np.median(E[:, j]):.0f}, {E[:, j].min():.0f} to {E[:, j].max():.0f}"+f"   | "+", ".join(f"{v:.2f}" for v, _ in lo)+("   P AT THE END OF THE GRID" if j in (0, len(PG)-1) else ""))
    if SAB: RES[f] = dict(X1=X[1.0]); RR = json.load(open(HERE+"/ofc2_count.json"))[f]["1"]["X"]; RES[f]["real"] = RR; P(f"X(1) {X[1.0]:.2f} against {RR:.2f} with the real clusters: "+("lowered by at least 1" if RR-X[1.0] >= 1 else "NOT LOWERED BY 1")); continue
    fam = lambda D: 'SHUT' if min(D.values()) >= 5 else 'WINDOW' if min(D.values()) < 3 else 'CANNOT TELL'
    kn = min(X, key=X.get); w1, w2 = word(X[1.0]), fam(X); P(f"WORD {f}: form B's clock (n = 1) {w1}, X {X[1.0]:.2f}; the family {w2}, kindest n {kn:g} with X {X[kn]:.2f}")
    P("Beside the word, asked for before the count, no vote: the sum of the three squared scores as a chi-square, in errors (two-sided)")
    for n in X: S = X[n]**2; e2, e3 = errs(S, 2), errs(S, 3); R[f"{n:g}"].update(sum=S, errors_2dof=e2, errors_3dof=e3); P(f"  n {n:g}: sum {S:.2f}; two degrees of freedom (three data sets, one shared number) {e2:.2f}; three {e3:.2f}")
    P("n = 1 along mu:   mu | C     H     P     | root of the sum"); t = three(1.0); R["profile"] = []
    for m in (1.98, 2.28, 2.58, 3, 3.5, 4.2, 5, 6.3, 8, 10): j = int(np.argmin(abs(PG-P_of(m)))); v = [float(u[j]) for u in t]; R["profile"].append([m]+v); P(f"              {m:7.2f} | {v[0]:5.2f} {v[1]:6.2f} {v[2]:5.2f} | {math.sqrt(sum(v)):.2f}")
    P("A at the best P, n = 1: "+"; ".join(f"{k} {v:.2f} at {R['1']['edge'][k]:.0f}" for k, v in R["1"]["A"].items()))
    P("ROWS: X at every n; the two words"); ch = {"n = 1": [], "family": []}; R["rows"] = {}
    for lab, kw in (("common cluster error 0.3", dict(common=.3)), ("core mass 20 per cent lower", dict(low=True)), ("without A2319", dict(keep=no19)), ("R200 in place of R500 in A", dict(outer=1)), ("pairs' squared count over 1.56", dict(pd=1.56)), ("curves' squared count over 1.56", dict(hd=1.56)), ("extra pull matched at R_3", dict(hk="edge")), ("push matched at 200 to 500 kpc only", dict(pk="outer"))):
        D = {n: best(three(n, **kw))[0] for n in NS}; a, b = word(D[1.0]), fam(D); ch["n = 1"] += [lab]*(a != w1); ch["family"] += [lab]*(b != w2); R["rows"][lab] = dict(X={f"{n:g}": v for n, v in D.items()}, n1=a, family=b); P(f"  {lab:38s} "+" ".join(f"{n:g}: {v:.2f}" for n, v in D.items())+f" | n = 1 {a}{' CHANGES' if a != w1 else ''} | family {b}{' CHANGES' if b != w2 else ''}")
    R.update(word_n1=w1, word_family=w2, kindest=kn, changes=ch); P(f"FRAGILE {f}: n = 1 "+(", ".join(ch['n = 1']) or "none")+"; family "+(", ".join(ch['family']) or "none"))
    P("What the pairs show without any push, squared count per voting row (published draw; mean of twelve others): "); mg, S, B = RAW[f]; P("  "+"; ".join(f"{r} {B[0, i]:.2f}, {B[1:, i].mean():.2f}" for i, r in enumerate(ROWS)))
    P("  mu | before the subtraction | after it (errors, not squared)"); b4 = pairs_table(False)[f][1]
    for i, m in enumerate(mg): P(f"  {m:5g} | {math.sqrt(b4[i]):.2f} | {math.sqrt(T0[f][1][i]):.2f}")
    R["pairs"] = dict(mu=mg.tolist(), before=b4.tolist(), after=T0[f][1].tolist(), no_push_published=B[0].tolist(), no_push_others=B[1:].mean(0).tolist()); R["curves"] = dict(mu=H0[f][0].tolist(), count=H0[f][1].tolist())
P("\nTermination line: OFC2; "+END+"; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open(f"{HERE}/{NAME}.out", "w").write("\n".join(Q)+"\n"); json.dump(RES, open(f"{HERE}/{NAME}.json", "w"), indent=1); sys.exit(1 if SAB else 0)
