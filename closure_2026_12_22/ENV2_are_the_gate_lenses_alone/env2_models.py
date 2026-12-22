#!/usr/bin/env python3
"""ENV2 steps 5b and 8, section 6: four theories against ALL lenses with a real redshift and against NONE SEEN. Models from the record, read only: form B and the law through the gate's harness as a matrix (NWT14, NWT31R), counted lumps and the larger of law and lump from NWT31R's step3lib (soft edge, its best settings).
  env2_models.py power  -> which theories can fail on ALL with these errors, on simulated data (no split; run before the real split)
  second word "weighted": lenses weighted for what DESI misses (DEPARTURES D17)
  env2_models.py grade  -> the words (after env2_count.py)
Lens term: the lenses' own masses at the real distance. Neighbours: form B and law, the gate's counted neighbours and hosts, for NONE SEEN times (simulation none seen / simulation all), ring by ring; lumps, NWT31R's surroundings and hosts treated the same way (row: this lane's own mock, each sample its own term).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import io, contextlib
from env2_stack import *
import env2_sim as SIM
from scipy.stats import chi2 as X2
MODE = sys.argv[1]; IPW = sys.argv[2:3] == ["weighted"]; _a = sys.argv; sys.argv = sys.argv[:1]; sys.path[:0] = [os.path.join(NW, "NWT31R_blind_review"), os.path.join(NW, "NWT14_inverse_profile")]
with contextlib.redirect_stdout(io.StringIO()): import step3lib as L, nwt14_response as N14
sys.argv = _a; P = Out("env2_models_" + MODE + ("_weighted" if IPW else "")); P(__doc__.split("\n")[0]); K = L.K; Z = K.Z; FEET = L.FEET; LINE = 73.68; IX = np.array([b * NR + i for b in range(4) for i in range(NR) if RC[i] >= .08]); LGL = np.arange(8.4, 12.21, .05); st = lambda F, lg: np.diff(F(10 ** float(lg), K.RG), prepend=0.); RES = {}
def formB(f):
    memo = {}
    def F(Mb, r):
        k = (round(np.log10(Mb), 5), len(r))
        if k not in memo: memo[k] = N14.M3_BASE(f, Mb, .3, 3, "R6cX")(np.asarray(r) / 1e3)
        return memo[k]
    return F
SET = {"no law": (1.1, .67), "canonical": (1., .8), "alt": (1., .8)}      # NWT31R's best with simulated surroundings
TH = {}
for q, f in enumerate(FEET):
    law_ = lambda Mb, r, f=f: L.law(Mb, r, f); B = formB(f); mx = L.fun("max", f, "soft", "none", *SET[f], sel="kids"); bc = L.fun("bc", f, "soft", "none", *SET[f], sel="kids"); b0 = L.fun("bc", f, "soft", "none", *SET["no law"], sel="kids"); TH["form B", f] = (B, "gate", q); TH["law alone", f] = (law_, "gate", q); TH["lumps, no law", f] = (b0, "rec", q); TH["larger of law and lump", f] = (mx, "rec", q); TH["lumps (row: own mock)", f] = (b0, "sim", q); TH["larger (row: own mock)", f] = (mx, "sim", q); TH["_bc", f] = (bc, None, q)
A, NBR = {}, {}
for (t, f), (F, kind, q) in TH.items():
    A[t, f] = np.array([Z["L15"] @ st(F, lg) for lg in LGL]) if t[0] != "_" else None
    if kind == "gate": _, Nn, Ho, pt = K.parts(q, F); NBR[t, f] = (Nn + Ho + pt).reshape(4, NR); c = K.chi2(sum(K.parts(q, F))); ref = {"form B": (199.1118, 195.8267), "law alone": (127.03, 95.08)}[t][q]; P.check(f"known grade {t} {f}", abs(c - ref) < .1, f"{c:.2f}, record {ref}")
    if t.startswith("larger"): NBR[t, f] = (L.nbf(F) - L.nbf(TH["_bc", f][0])).reshape(4, NR); P(f"   record's setting {t} {f}: {L.krr('max', f, 'soft', 'mock', *SET[f]):.1f} (173 / 192)")
    if t.startswith("lumps"): NBR[t, f] = np.zeros((4, NR)); P(f"   record's setting {t}: {L.krr('bc', f, 'soft', 'mock', *SET['no law']):.1f} (176)")
for (t, f), v in TH.items():
    if v[1] == "rec": NBR[t, f] = NBR[t, f] + L.SKI["mock"].reshape(4, NR) + K.parts(v[2], v[0])[2].reshape(4, NR)      # NWT31R's surroundings and hosts, unedited
T = {c: SIM.term(c)[0] for c in ("all", "none")}; sm = lambda y: np.array([np.convolve(np.r_[v[0], v, v[-1]], [.25, .5, .25], "valid") for v in y]); RAT = sm(T["none"]) / np.where(sm(T["all"]) > .05, sm(T["all"]), np.nan)
for b in range(4): m = np.nanmean(RAT[b][RIX["middle"]]); RAT[b] = np.clip(np.where(np.isfinite(RAT[b]), RAT[b], m), 0, 1.5)
P("neighbour term of the simulation, none seen over all: " + "; ".join(f"bin {b + 1} " + " ".join(f"{RAT[b][i]:.2f}" for i in (8, 10, 12, 14)) for b in range(4)) + " at 0.41, 0.75, 1.4, 2.6 Mpc")
D = setup(ipw=IPW); p = pool(); early = np.nan_to_num(p["ur"][D["row"]], nan=0) > 2; lw = D["W"][:, 6:].sum(1); fg = lambda m: np.log10(1 + 10 ** (-.69 * m + 6.63)); m = D["m"]; MASS = {"gate's masses": m + fg(m) + .095 + .15 * early, "NWT32R's masses": m + fg(m) + .15 * early, "NWT32R's, no early-type addition": m + fg(m)}
def vec(t, f, mass, w, none):
    F, kind, q = TH[t, f]; o = np.zeros((4, NR)); lg = MASS[mass]
    for b in range(4): k = D["b"] == b; h = np.histogram(np.clip(lg[k], LGL[0], LGL[-1] - .001), np.r_[LGL - .025, LGL[-1] + .025], weights=(w * lw)[k])[0]; o[b] = h @ A[t, f] / h.sum()
    r = RAT if none else 1.; o = o + NBR[t, f] * r + ((T["none"] if none else T["all"]) if kind == "sim" else 0.); return o.reshape(60)
cp = np.sqrt(np.diag(Z["COV"])); COR = Z["COV"] / np.outer(cp, cp); SKY = json.load(open(os.path.join(HERE, "env2_controls.json")))["sky"]; MC = 1 + np.average(Q32.MB, weights=[1, 1, 1, 1, 1])
def data(w): q = sums(D, w); y, e = prof(q); return y.reshape(60) / MC, e.reshape(60) * max(SKY, 1.) / MC
def chi(y, e, v): C = (COR * np.outer(e, e))[np.ix_(IX, IX)]; r = (y - v)[IX]; return float(r @ np.linalg.solve(C, r))
one = D["q"]; names = [t for t in TH if t[0][0] != "_"]
if MODE == "power":
    y, e = data(one); V = np.load(os.path.join(W, "V8all_prof.npz")); d0, e0 = V["d"].reshape(60) / MC, V["e"].reshape(60); g = np.clip(1 - np.median((e0 / e)[IX]) ** 2, .05, 1); C = np.linalg.cholesky((COR * np.outer(e, e))[np.ix_(IX, IX)] * g); rng = np.random.default_rng(21); can = {}
    P(f"\nPOWER of section 6, before the split. Simulated data: the whole list's own profile (all lenses, photometric distances) plus noise so that the total noise is that of ALL with a real redshift. Errors: counted noise times {max(SKY, 1.):.3f}, the published correlation. Line {LINE} on 48. A theory CAN fail if at least half of 1000 draws are over the line.")
    for ms in MASS:
        for t in names:
            v = vec(*t, ms, one, False); x = []
            for i in range(1000): yy = np.zeros(60); yy[IX] = d0[IX] + C @ rng.normal(size=48); x.append(chi(yy, e, v))
            x = np.array(x); RES["|".join((ms,) + t)] = [np.median(x), np.mean(x > LINE)]; P(f"   {ms:34s} {t[0]:24s} {t[1]:9s} median chi2 {np.median(x):6.1f}, over the line in {np.mean(x > LINE):.2f}  {'CAN FAIL' if np.mean(x > LINE) >= .5 else 'no power'}")
    P("section 6 " + ("is run" if any(v[1] >= .5 for k, v in RES.items() if k.startswith("gate")) else "is NOT EVALUABLE")); P.save(RES); sys.exit(1 if P.bad else 0)
F = load("flags"); fl = F["flag"][D["row"], 0]; al = np.ones(len(fl), bool); wn, wa = match(D, ~fl, al); ya, ea = data(wa); yn, en = data(wn); rng = np.random.default_rng(31); R200 = []
for i in range(200): s = rng.permutation(fl); w1, w2 = match(D, ~s, al); R200.append((data(w1), data(w2), w1, w2))
P(f"\nALL {int((wa > 0).sum()):,} lenses, NONE SEEN {int((wn > 0).sum()):,}; errors: counted noise times {max(SKY, 1.):.3f}, published correlation; line {LINE}")
for ms in MASS:
    P(f"\n{ms}");
    for t in names:
        va, vn = vec(*t, ms, wa, False), vec(*t, ms, wn, True); ca, cn = chi(ya, ea, va), chi(yn, en, vn); f = np.array([chi(*q[1], va) - chi(*q[0], va) for q in R200]); lim = np.percentile(f, 95); w = "NO POWER" if ca <= LINE else "STILL FAILS" if cn > LINE else "THE LIST WAS THE TROUBLE" if ca - cn > lim else "CANNOT TELL"
        RES["|".join((ms,) + t)] = dict(all=ca, none=cn, fall95=lim, word=w); P(f"   {t[0]:24s} {t[1]:9s} chi2 ALL {ca:6.1f} (p {X2.sf(ca, 48):.2g}), NONE SEEN {cn:6.1f} (p {X2.sf(cn, 48):.2g}), fall {ca - cn:+6.1f}, chance splits 95 per cent {lim:+6.1f}: {w}")
P.save(RES); sys.exit(1 if P.bad else 0)
