"""RGS1 fits. python3 -B rgs1_fit.py build <lane> <foot> (forecasts, right sizes -> scratch) ; mock <lane> <foot> <part> <parts> ; real <lane> <foot> ; mutate <lane> <foot>. Rules FROZEN_CRITERIA.md. mock never prints the unflipped data against a forecast. real refuses a case whose mocks are missing or did not come back. Footings never pooled."""
from rgs1_lib import *; import time
mode, lane, foot = sys.argv[1:4]; t0 = time.time(); FC = f"{SC}/fc_{lane}_{foot}.npz"; TAGS = {"syn14x": dict(sz=0.8), "syn14m": dict(ms=2.0), "syn14p": dict(pl=0.7)}
L = Lane(foot, **TAGS.get(lane, {})); np = L.np
TEST = os.environ.get("RGS1_TEST")                                      # dry run: signs of the measured shapes drawn at random, output to scratch
if TEST: _r = np.random.default_rng(int(TEST)); L.w, L.wi = ((x - np.nanmedian(x)) * _r.choice([-1, 1], L.n) for x in (L.w, L.wi))
if mode == "build":
    C = L.syn14(False, shares=(THIN[int(lane[-1])],), n_=(8,)) if lane[:-1] == "syn14t" else L.syn15h(False, kinds=(((0.5, "rigid"), (0.5, "live"), (1.0, "live"))[int(lane[-1])],)) if lane[:-1] == "syn15h" else L.syn14(False, n_=(0,), ln2=True) if lane == "syn14far" else L.syn14(False) if lane.startswith("syn14") else getattr(L, LANES[lane])(False); o = {}
    for i, (c, rows) in enumerate(C.items()):
        for h, F, s, D, k in rows: o[f"{i}|{h}|F"], o[f"{i}|{h}|s"], o[f"{i}|{h}|D"], o[f"{i}|{h}|k"] = F, s, D.astype(np.float32), k
    np.savez(FC, names=np.array(list(C)), **o); print(f"{lane} {foot}: {len(C)} cases [{time.time()-t0:.0f} s]"); sys.exit(0)
Z = np.load(FC); NM = [str(x) for x in Z["names"]]; hs = lambda i: [h for h in HS if f"{i}|{h}|F" in Z.files]; get = lambda i, h: [Z[f"{i}|{h}|{x}"] for x in "FsDk"]
if mode == "mock":
    p, K = int(sys.argv[4]), int(sys.argv[5]); O = open(f"{SC}/mock_{lane}_{foot}_{p}.txt", "w"); c0 = np.median(L.w); IX = np.arange(L.n)
    for i in range(p, len(NM), K):
        h = 0.2; F, s, D, k = get(i, h); rng = np.random.default_rng([31, i]); tx = []; ok = True; rat = 1.0
        for At in (0.0, 0.55, 1.0):
            R = np.array([L.quick(F, s, k, (L.w - c0) * rng.choice([-1, 1], L.n) + At * D[IX, rng.integers(0, D.shape[1], L.n)])[:2] for _ in range(100)]); mA, sA, er = R[:, 0].mean(), R[:, 0].std(ddof=1), np.median(R[:, 1]); ok &= abs(mA - At) < max(er, 3 * sA / 10, 0.05); r = sA / er; rat = max(rat, r if r > 1.2 else 1.0); tx.append(f"{At:g} back as {mA:+.3f}, scatter {sA:.4f}, stated {er:.4f} ({r:.2f})")
        print(f"{'PASS' if ok else 'FAIL'}|{NM[i]}|{rat:.3f}|" + "; ".join(tx), file=O, flush=True)
    sys.exit(0)
import glob
MK = {l.split("|")[1]: l.rstrip("\n").split("|") for f in glob.glob(f"{SC}/mock_{lane if lane not in ('syn14x', 'syn14m', 'syn14p') else 'syn14'}_{foot}_*.txt") for l in open(f)}
FS = float(re.search(r"FACTOR ([0-9.]+)", open(SDA + "/sda1_scatter2.out").read()).group(1)); F14 = float(re.search(r"FACTOR ([0-9.]+)", open(HERE + "/rgs1_scatter.out").read()).group(1)); LAM = FS if lane in ("syn15", "clf1b", "clf1d") else F14 if lane.startswith("syn14") else min(FS, F14); LOW = 0.55 * LAM
O = open(f"{SC + '/test' if TEST else HERE}/rgs1_{lane}_{mode}_{foot}.out", "w")
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
RANK = ["SEEN", "NOT DECIDED", "NO POWER", "STRAINED", "RULED OUT"]
def wd(A, E, T): return "SEEN" if A / E >= 5 and T <= A <= 1.8 else "NO POWER" if T / E < 3 else "RULED OUT" if (T - A) / E >= 5 else "STRAINED" if (T - A) / E >= 3 else "NOT DECIDED"
P(f"RGS1 {lane}, {mode}, {foot}; right disc sizes. Least allowed value 0.55, and {LOW:.3f} with chance errors (factor {LAM}). In every case the kindest of the sizes counts, for each of the two values by itself. {len(NM)} cases")
P("case | A | error | size | 0.55 / error | (0.55 - A) / error | word || with chance errors: A | error | size | value / error | distance | word || strongest 1 per cent out, i band: words | discs kept, with a forecast | mock")
c0 = np.median(L.w)
if mode == "mutate": rg = np.random.default_rng(6); i0 = 0 if lane != "syn14" else NM.index("n 8 slope 0.5 live"); D = get(i0, 0.2)[2]; PL = D[np.arange(L.n), rg.integers(0, D.shape[1], L.n)]; w0 = L.w + PL; P(f"MUTATE: the bend of size 1 of case '{NM[i0]}' (middle size) added to the measured shapes")
W = {}
for i, c in enumerate(NM):
    m = MK.get(c); tag = "no mock" if m is None else m[0]; infl = float(m[2]) if m else 1.0
    if mode == "real" and (m is None or m[0] != "PASS"): W[c] = ("CLOSED", "CLOSED"); P(f"{c} | CLOSED: {'no mock' if m is None else 'planted bends did not come back: ' + m[3]}"); continue
    rng = np.random.default_rng([14, i]); R = []
    for h in hs(i):
        F, s, D, k = get(i, h); A, er, ef, _, _ = L.fit(F, s, k, 1000, rng, w=w0 if mode == "mutate" else None); R.append((A, max(er, ef) * infl, h, int(k.sum()), int((k & (F != 0)).sum()), er))
    o = []
    for T in (0.55, LOW): A, E, h, *_ = r = min(R, key=lambda t: (T - t[0]) / t[1]); o.append((A, E, h, T / E, (T - A) / E, wd(A, E, T), r))
    x = ""
    if mode == "real" and not lane.startswith("syn14t"):
        h = o[1][2]; F, s, D, k = get(i, h); f_ = np.abs(F); nz = k & (F != 0); k1 = k & (f_ < np.percentile(f_[nz], 99)); v = []
        for kk, w_, e_ in ((k1, None, None), (k & L.oki, L.wi, L.ei)): A, er, ef, _, _ = L.fit(F, s, kk, 400, rng, w=w_, e=e_); E = max(er, ef) * infl; v.append(f"{A:+.3f} +- {E:.3f}: {wd(A, E, 0.55)} ({(0.55-A)/E:.1f}), {wd(A, E, LOW)} ({(LOW-A)/E:.1f})")
        x = "; ".join(v)
    W[c] = (o[0][5], o[1][5]); P(f"{c} | " + " || ".join(f"{a[0]:+.4f} | {a[1]:.4f} | {a[2]} | {a[3]:.1f} | {a[4]:.1f} | {a[5]}" for a in o) + f" || {x} | {o[1][6][3]}, {o[1][6][4]} | {tag} {infl:.2f}")
if lane in ("syn14", "syn14x", "syn14m", "syn14p") or (mode == "mutate" and lane == "syn15"):
    for j, nm in ((0, "0.55"), (1, "chance errors counted")):
        q = [W[c][j] for c in NM]; q1 = [W[c][j] for c in NM if "live2" not in c]; ws = min(q, key=lambda z: RANK.index(z) if z in RANK else -1); P(f"WORD {foot} {lane} | {nm}: {ws}" + (f"; without the second program's live halo {min(q1, key=lambda z: RANK.index(z) if z in RANK else -1)}" if lane != "syn15" else ""))
    if mode == "mutate": old = [l for l in open(f"{SC + '/test' if TEST else HERE}/rgs1_{lane}_real_{foot}.out")] ; r0 = [tuple(p.split(" | ")[5 + (q == 0)].strip() for q, p in enumerate(l.split(" || ")[:2])) for l in old if l.split(" | ")[0] in NM and "CLOSED" not in l]; ch = [W[c] != r for c, r in zip(NM, r0)]; P(f"MUTATE: {sum(ch)} of {len(ch)} words change; " + ("changed, exit 1" if any(ch) else "NOT CHANGED: the test is blind")); sys.exit(1 if any(ch) else 0)
if lane == "syn14" and mode == "real":
    P("SPLITS (slope 0.5, n 8, the kindest live halo of the two; size 0.3; information)"); rng = np.random.default_rng(8); i = min((NM.index(c) for c in ("n 8 slope 0.5 live", "n 8 slope 0.5 live2")), key=lambda i: 0 if NM[i].endswith("2") else 1); F, s, D, k = get(i, 0.3); f_ = np.abs(F)
    for t, k2 in (("alone", L.cnt == 1), ("pairs to 4", (L.cnt > 1) & (L.cnt < 5)), ("groups of 5 or more", L.cnt >= 5), ("no close neighbour on the sky", ~L.close), ("strongest 10 per cent out", f_ < np.percentile(f_[k], 90))): A, er, ef, _, _ = L.fit(F, s, k & k2, 400, rng); E = max(er, ef); P(f"   {t}: A {A:+.3f} +- {E:.3f}; from 0.55 {(0.55-A)/E:.1f}, from {LOW:.2f} {(LOW-A)/E:.1f}")
    hh = np.where(k)[0]; R = []
    for _ in range(40): pm = np.arange(L.n); pm[hh] = rng.permutation(hh); R.append(L.fit(F[pm], s[pm], k)[:2])
    R = np.array(R); P(("PASS" if abs(R[:, 0].mean()) < R[:, 0].std() else "FAIL") + f" forecasts handed to the wrong disc, 40 times: A {R[:,0].mean():+.4f}, scatter {R[:,0].std():.4f}, stated {np.median(R[:,1]):.4f}")
P(f"[{time.time()-t0:.0f} s]")
