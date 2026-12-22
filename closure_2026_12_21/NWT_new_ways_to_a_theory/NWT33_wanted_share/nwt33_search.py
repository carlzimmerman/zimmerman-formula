#!/usr/bin/env python3
"""NWT33 part B: one never-falling curve (three numbers) and a puff, against six rows at once, with the law and without it.
    nice -n 10 python3 -B nwt33_search.py run I N       jobs I, I+N, ... of 8 (footing x law on/off x variable) -> cache/search_*.json; add MUTATE to grade observed cluster and group masses x 0.6
    nice -n 10 python3 -B nwt33_search.py run I N fair  the same with the hot systems' lumps at their fair share of gas (information)
    nice -n 10 python3 -B nwt33_search.py again I N     adds the second pass (with its fine scan) to jobs run before it was written
Every setting tried is counted. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, itertools, time, numpy as np
import nwt33_emu as E, nwt33_lib as L
JOBS = [(f, l, v) for v in ("v", "M") for f in L.FEET for l in (True, False)]; BS = (0.0, 0.1, 0.2); X0 = np.geomspace(100, 3000, 16); NS = (1, 2, 4, 8, 16, 32); AF = np.linspace(.1, 1, 10); AG = np.linspace(0, .9, 10); PF = E.PUFF; SUB = [c for k in range(1, 7) for c in itertools.combinations(range(6), k)]
_mg = np.linspace(8, 17, 4000); _vg = np.log(L.vesc(10 ** _mg, "disc")); m_of_v = lambda v: 10 ** np.interp(math.log(v), _vg, _mg)          # lump mass with escape speed v at z 0
_memo = {}
def lnx(M, kind, var):
    k = (id(M), var)
    if M.size > 5000:
        if k not in _memo: _memo[k] = (M, np.log(L.vesc(M, kind) if var == "v" else M).astype(np.float32))
        return _memo[k][1]
    return np.log(L.vesc(M, kind) if var == "v" else M)
def share(fam, var, a, lx0, n):
    def sh(M, kind): u = 1 / (1 + np.exp(np.clip(n * (lx0 - lnx(np.asarray(M, float), kind, var)), -80, 80))); return a * u if fam == "F" else a + (1 - a) * u
    return sh
class Job:
    def __init__(s, f, law, var, mult=1.0, cnt=None):
        SH = E.Shear("fair" if cnt else "basis"); s.F = {b: E.Fast(f, law, SH, b, mult, cnt) for b in BS}; s.var = var; s.N = 0; s.best = {b: {} for b in BS}; s.met = {b: {} for b in BS}; s.cap = {}; s.nmax = 200.0; s.f, s.law = f, law
        for b in BS[1:]: s.F[b].mwt = s.F[0.0].mwt
    def ev(s, fam, p, a, lx0, n):
        """six excesses for each b"""
        s.N += 1; sh = share(fam, s.var, a, lx0, n); o = s.F[0.0](sh, p); R = {0.0: o}
        for b in BS[1:]:
            F = s.F[b]; x = float(np.log10(F.xo / (F.xb + sh(F.XM, "cluster") * F.xl[p])).mean()); gm, ge, go = F.groups(sh(F.GMs, "group"), p, True); ex = list(o["ex"]); v = list(o["v"]); v[2], v[3] = x, gm; ex[2] = max(0, abs(x) / .05 - 1); ex[3] = 0.0 if go else max(1e-3, (abs(gm) - max(.10, 2 * ge)) / .10); R[b] = dict(v=v, ex=ex, n=sum(e > 0 for e in ex), sum=sum(ex))
        rec = (fam, p, float(a), float(lx0), float(n))
        nv = n * (1 if s.var == "v" else 3); o = R[0.0]; k = (o["n"], o["sum"])
        for c in (2, 4, 8, 16, 32):                             # best setting no steeper than n = c, bias 0 (n of escape speed; a third of it in mass)
            if nv <= c * (1 + 1e-9) and (c not in s.cap or k < (s.cap[c]["n"], s.cap[c]["sum"])): s.cap[c] = dict(n=o["n"], sum=o["sum"], rec=rec, v=o["v"], failed=[E.ROWS[i] for i, e in enumerate(o["ex"]) if e > 0])
        for b, o in R.items():
            m = sum(1 << i for i, e in enumerate(o["ex"]) if e == 0); k = (o["n"], o["sum"]); s.met[b].setdefault(m, (o["sum"], rec, o["v"], o["ex"]))
            if o["sum"] < s.met[b][m][0]: s.met[b][m] = (o["sum"], rec, o["v"], o["ex"])
        return R
    def polish(s, b, rec, key, steps=(.1, .2, .35), halv=5):
        fam, p, a, lx, n = rec; ln = math.log(n); lxs = 1.0 if s.var == "v" else 3.0; bv = key(s.ev(fam, p, a, lx, n)[b]); st = [steps[0], steps[1] * lxs, steps[2]]
        for _ in range(halv):
            go = True; guard = 0
            while go and guard < 8:
                go = False; guard += 1
                for i in range(3):
                    for sg in (1, -1):
                        q = [a, lx, ln]; q[i] += sg * st[i]; q[0] = min(max(q[0], 0.0 if fam == "G" else 1e-3), 1.0 if fam == "F" else .999); q[2] = min(max(q[2], math.log(.1)), math.log(s.nmax))
                        if q == [a, lx, ln]: continue
                        v = key(s.ev(fam, p, q[0], q[1], math.exp(q[2]))[b])
                        if v < bv: bv = v; a, lx, ln = q; go = True
            st = [x / 2 for x in st]
        return bv, (fam, p, a, lx, math.exp(ln))
    def unmet(s, b): bad = [S for S in SUB if not any(all(q >> i & 1 for i in S) for q in s.met[b])]; return [S for S in bad if not any(set(c) < set(S) for c in bad)]
    def dense(s, b, keep=24):
        """fine scan on the three cluster-scale rows only (X-COP, groups, G13a; cheap): the nearest settings, at most 3 per family, puff and steepness, go to the full rows as seeds"""
        F = s.F[b]; lx = lambda M, k: np.log(L.vesc(M, k)) if s.var == "v" else np.log(M); xX, xG = lx(F.XM, "cluster"), lx(F.GMs, "group"); hz = []; C = {}
        for h in E.HH: B = F.SH.B[s.f, h]; i = B["T"] == 2; hz.append((lx(10 ** B["lM"][i], "cluster_shear"), B["v"][s.law][i], {p: (a[i], c[i]) for p, (a, c) in B["a"].items()}, B["vC"][i].sum(), B["key"][2]))
        X = np.linspace(math.log(300), math.log(9000), 45) if s.var == "v" else np.linspace(math.log(m_of_v(300)), math.log(m_of_v(9000)), 45)
        for fam, A in (("G", np.linspace(0, .95, 20)), ("F", np.linspace(.05, 1, 20))):
            for p in PF:
                for n in (1, 2, 3, 4, 6, 8, 16, 32):
                    m = n if s.var == "v" else n / 3; c = C.setdefault((fam, p, n), [])
                    for a in A:
                        for x0 in X:
                            u = lambda x: 1 / (1 + np.exp(np.clip(m * (x0 - x), -80, 80))); sh = (lambda x: a * u(x)) if fam == "F" else (lambda x: a + (1 - a) * u(x)); s.N += 1
                            y = max(0, abs(np.log10(F.xo / (F.xb + sh(xX) * F.xl[p])).mean()) / .05 - 1); z = 0.0
                            for x, v0, q, vC, k in hz: t = sh(x); z = max(z, abs((k["meas"] * F.mult - (v0 + q[p][0] * t + q[p][1] * t * t).sum() / vC) / (k["s"] * F.mult)) / 2 - 1)
                            e = y + z
                            if len(c) == 3 and e >= c[2][0]: continue
                            gm, ge, go = F.groups(sh(xG), p, True); e += 0 if go else max(1e-3, (abs(gm) - max(.1, 2 * ge)) / .1); c.append((e, (fam, p, float(a), float(x0), float(m)))); c.sort(key=lambda q: q[0]); del c[3:]
        al = sorted((q for c in C.values() for q in c), key=lambda q: q[0]); zero = [q for q in al if q[0] == 0]; return [q[1] for q in al[:keep]] + [q[1] for q in zero[keep:]], [q[1] for q in al if q[0] < al[min(len(al) - 1, 60)][0] + .3]
    def second(s, clash, C=None, rounds=3):
        """second pass, after everything found so far is on the table: each smallest unmet set is searched again from the 30 nearest settings of the grid (12 at b above 0) and from the best settings of every combination of rows; repeated until nothing changes"""
        ky = lambda o: (o["n"], round(o["sum"], 6)); s.seeds = []
        for b in BS:
            A1, A2 = s.dense(b); s.seeds += A2 if b == 0 else []; q = sorted((ky(s.ev(*r)[b]), r) for r in A1)
            for _, r in q[:12]: s.polish(b, r, ky, (.05, .1, .5), 6)
            for _ in range(rounds):
                bad = s.unmet(b); new = {}
                for S in bad:
                    k2 = lambda o: sum(o["ex"][i] for i in S); al = [(sum(q[3][i] for i in S), q[1]) for q in s.met[b].values()] + ([(k2(R[b]), rec) for L_ in C.values() for rec, R in L_] if C else []); al.sort(key=lambda q: q[0]); m = sum(1 << i for i in S); val = []
                    for _, rec in al[:30 if b == 0 else 12]:
                        val.append(s.polish(b, rec, k2, (.05, .1, .5), 6))
                        if any(q & m == m for q in s.met[b]): break
                    r = min(val, key=lambda q: q[0]); new["%g|%s" % (b, "+".join(E.ROWS[i] for i in S))] = dict(left=r[0], at=r[1])
                if s.unmet(b) == bad: break
            for k in [k for k in clash if k.startswith("%g|" % b)]: del clash[k]
            clash.update({k: v for k, v in new.items() if k.split("|")[1] in ["+".join(E.ROWS[i] for i in S) for S in s.unmet(b)]}); print("  second pass, b", b, [k for k in clash if k.startswith("%g|" % b)], s.N, flush=True)
            key = lambda o: (o["n"], round(o["sum"], 6))
            for q in sorted(s.met[b].values(), key=lambda q: (sum(e > 0 for e in q[3]), q[0]))[:4]: s.polish(b, q[1], key, (.05, .1, .5), 6)
        key = lambda o: (o["n"], round(o["sum"], 6)); w = 1 if s.var == "v" else 3
        for c in (2, 4, 8, 16, 32):
            al = sorted(((key(R[0.0]), rec) for L_ in C.values() for rec, R in L_ if rec[4] * w <= c * (1 + 1e-9)), key=lambda q: q[0]) if C else []; s.nmax = c / w; seeds = []
            for q in al:
                if sum(x[1][:2] == q[1][:2] for x in seeds) < 3: seeds.append(q)
                if len(seeds) == 15: break
            for _, rec in seeds + sorted((key(s.ev(*r)[0.0]), r) for r in s.seeds if r[4] * w <= c * (1 + 1e-9))[:10]: s.polish(0.0, rec, key, (.05, .1, .3), 6)
        s.nmax = 200.0
    def run(s):
        C = {}; t0 = time.time()
        for fam, A in (("F", AF), ("G", AG)):
            for p in PF: C[fam, p] = [((fam, p, float(a), math.log(x if s.var == "v" else m_of_v(x)), n / (1 if s.var == "v" else 3)), s.ev(fam, p, a, math.log(x if s.var == "v" else m_of_v(x)), n / (1 if s.var == "v" else 3))) for a in A for x in X0 for n in NS]
        s.Ncoarse = s.N; s.F[0.0].save(); key = lambda o: (o["n"], round(o["sum"], 6)); top = {b: [] for b in BS}; print(s.f, s.law, s.var, "coarse", s.N, f"{time.time() - t0:.0f} s", flush=True)
        for b in BS:
            for k, L_ in C.items():
                for rec, R in sorted(L_, key=lambda q: key(q[1][b]))[:10 if b == 0 else 3]: top[b].append(s.polish(b, rec, key))
        clash = {}
        for b in BS:                                          # which sets of rows does no tried setting meet? each such set gets its own search before it is called a clash
            bad = []
            for S in SUB:
                if any(set(c) <= set(S) for c in bad): continue
                m = sum(1 << i for i in S); hit = lambda: any(q & m == m for q in s.met[b])
                if not hit():
                    k2 = lambda o: sum(o["ex"][i] for i in S); al = sorted(((k2(R[b]), rec) for L_ in C.values() for rec, R in L_), key=lambda q: q[0]); seeds = []
                    for q in al:
                        if sum(x[1][:2] == q[1][:2] for x in seeds) < 2: seeds.append(q)
                        if len(seeds) >= (12 if b == 0 else 6): break
                    val = []
                    for _, rec in seeds:
                        val.append(s.polish(b, rec, k2))
                        if hit(): break
                    if not hit(): bad.append(S); r = min(val, key=lambda q: q[0]); clash["%g|%s" % (b, "+".join(E.ROWS[i] for i in S))] = dict(left=r[0], at=r[1])
            print("  b", b, "clash", [[E.ROWS[i] for i in c] for c in bad], s.N, f"{time.time() - t0:.0f} s", flush=True)
        s.second(clash, C); return s.pack(clash, s.N, s.Ncoarse, time.time() - t0)
    def pack(s, clash, N, Nc, sec=0.0):
        bn = {}
        for b in BS:
            for m, q in s.met[b].items():
                k = 6 - bin(m).count("1"); K = f"{b:g}|{k}"
                if K not in bn or q[0] < bn[K]["sum"]: bn[K] = dict(sum=q[0], rec=q[1], v=q[2], ex=q[3], failed=[E.ROWS[i] for i in range(6) if q[3][i] > 0])
        masks = {f"{b:g}": {"+".join(E.ROWS[i] for i in range(6) if not m >> i & 1) or "none": dict(sum=q[0], rec=q[1], v=q[2]) for m, q in s.met[b].items() if bin(m).count("1") >= 4} for b in BS}
        return dict(foot=s.f, law=s.law, var=s.var, settings=N, coarse=Nc, best_by_n=bn, clash=clash, failed_sets=masks, no_steeper=s.cap, seconds=sec)
def again(f, law, v):
    """the first jobs were started before the second pass existed: rebuild their grid and add it"""
    o = os.path.join(L.HERE, "cache", f"search_{f}_{'law' if law else 'nolaw'}_{v}.json"); r = json.load(open(o)); J = Job(f, law, v); m0 = m_of_v
    for b in BS:
        for q in list(r["best_by_n"].values()) + [z for t in r["failed_sets"].values() for z in t.values()] + [dict(rec=c["at"]) for c in r["clash"].values()]: J.ev(*q["rec"])
    C = {}
    for fam, A in (("F", AF), ("G", AG)):
        for p in PF: C[fam, p] = [((fam, p, float(a), math.log(x if v == "v" else m0(x)), n / (1 if v == "v" else 3)), J.ev(fam, p, a, math.log(x if v == "v" else m0(x)), n / (1 if v == "v" else 3))) for a in A for x in X0 for n in NS]
    J.F[0.0].save(); N1 = J.N; clash = {}; J.second(clash, C); return J.pack(clash, r["settings"] + J.N - N1, r["coarse"])
if __name__ == "__main__":
    if sys.argv[1] == "again":
        for f, l, v in JOBS[int(sys.argv[2])::int(sys.argv[3])]:
            o = os.path.join(L.HERE, "cache", f"search_{f}_{'law' if l else 'nolaw'}_{v}.json"); d = o.replace(".json", "_first.json")
            if os.path.exists(d): continue
            r = again(f, l, v); os.rename(o, d); json.dump(r, open(o, "w"), default=float); b = r["best_by_n"]; k = min(q for q in b if q.startswith("0|")); print(f, l, v, k, b[k]["failed"], np.round(b[k]["v"], 4), b[k]["rec"], [q for q in r["clash"] if q.startswith("0|")], r["settings"], flush=True)
        sys.exit(0)
    I, N = int(sys.argv[2]), int(sys.argv[3]); mut = "MUTATE" in sys.argv; fair = "fair" in sys.argv; tag = "_mutate" if mut else "_fair" if fair else ""
    for f, l, v in JOBS[I::N]:
        if (mut or fair) and v == "M" or mut and not l: continue                  # the word is read with the law on, in escape speed
        o = os.path.join(L.HERE, "cache", f"search_{f}_{'law' if l else 'nolaw'}_{v}{tag}.json")
        if os.path.exists(o): continue
        r = Job(f, l, v, .6 if mut else 1.0, json.load(open(os.path.join(L.HERE, "cache", "fair_count.json"))) if fair else None).run(); json.dump(r, open(o, "w"), default=float); b = r["best_by_n"]; k = min(q for q in b if q.startswith("0|")); print(f, l, v, tag, k, b[k]["failed"], np.round(b[k]["v"], 4), b[k]["rec"], r["settings"], flush=True)
