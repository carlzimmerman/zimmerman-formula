"""CLS1 test B library: LCL1's clusters that grow out of lumps, under the one set of rules (FROZEN_CRITERIA.md 0d1c74c1dd, sections 2 and 3B). Each halo has its own push; settled charge does not break; two halos touch only where both move.
TCL3's, TCL4's, LGR1's, LGR2's and LCL1's files are imported and never written. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time, inspect; sys.dont_write_bytecode = True
import numpy as np, mlx.core as mx
from scipy.spatial import cKDTree
mx.set_cache_limit(2 ** 30)       # freed blocks kept for reuse, 1 GB at most; without it they grew to 47 GB (DEPARTURES.md D9)
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); BIG = ROOT + "/_external_data/cls1"; RUNS = BIG + "/b"; os.makedirs(RUNS, exist_ok=True)
sys.path.insert(0, ROOT + "/closure_2026_12_24/LCL1_lumpy_cluster_that_pays"); import lcl1_lib as LL
U, O1, L3, Q4, T4, G, F, FT, KD, RAD, A0, STARTS, CELL = (getattr(LL, k) for k in "U O1 L3 Q4 T4 G F FT KD RAD A0 STARTS CELL".split())
END = "CLS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
_OWN = mx.fast.metal_kernel(name="cls1_own", input_names=["t", "s", "sc", "se", "kt", "ks", "p"], output_names=["out"], source=L3._h + "int k0 = kt[i]; for (uint j = j0; j < j1; j++) {" + L3._g.replace("c += d*(w*sc[j]);", "c += (ks[j] == k0) ? d*(w*sc[j]) : float3(0.0f);") + "}" + L3._o)
assert "ks[j]" in L3._g.replace("c += d*(w*sc[j]);", "c += (ks[j] == k0) ? 1 : 0;")
_FAST = mx.fast.metal_kernel(name="cls1_fast", input_names=["t", "s", "b", "kt", "p"], output_names=["out"], source="""
    uint i = thread_position_in_grid.x, li = thread_position_in_threadgroup.x, n = s_shape[0]; const device float4* S = (const device float4*)s; const device float4* Q = (const device float4*)t; const device float4* B = (const device float4*)b;
    threadgroup float4 L[512]; threadgroup float4 M[512]; float3 xi = Q[i].xyz; float h = 0.5f*p[0], ei = h*Q[i].w; int k0 = kt[i]; float3 a = 0.0f, c = 0.0f;
    for (uint j0 = 0; j0 < n; j0 += 512) {
        threadgroup_barrier(mem_flags::mem_threadgroup);
        for (uint q = li; q < 512; q += 128) { uint j = j0 + q; L[q] = j < n ? S[j] : float4(0.0f); M[q] = j < n ? B[j] : float4(0.0f); }
        threadgroup_barrier(mem_flags::mem_threadgroup); float3 a_ = 0.0f, c_ = 0.0f;
        for (uint q = 0; q < 512; q++) { float4 P = L[q], m = M[q]; float3 d = P.xyz - xi; float u = fast::rsqrt(dot(d,d) + ei + h*m.y), w = u*u*u; a_ += d*(w*P.w); c_ += d*(as_type<int>(m.z) == k0 ? w*m.x : 0.0f); }
        a += a_; c += c_; }
    out[6*i] = a.x; out[6*i+1] = a.y; out[6*i+2] = a.z; out[6*i+3] = c.x; out[6*i+4] = c.y; out[6*i+5] = c.z;""")       # the same sum, sources read in blocks of 512 by 128 targets together (DEPARTURES.md D5)
class Law(U.Law):
    """kind: whose push a calm charge has (0: none). settled: it has come to rest in that halo and is not torn loose. rest: it is slower against that halo's middle than line times the round speed. joins: reading J. onepush: the law on record's push (sabotage and known answer)"""
    def __init__(s, foot="canonical", line=1 / 6, joins=False, onepush=False, hold=True, apart=True, meanfix=0., D0fix=0., **k):
        super().__init__(**k); s.a0, s.line, s.joins, s.onepush, s.hold, s.apart, s.meanfix, s.D0fix = A0[foot], line, joins, onepush, hold, apart, meanfix, D0fix; s.kind = s.settled = s.rest = s.ks = None; s.next = 1; s.fast = True; s.bg = float(onepush); s.cx = s.cv = np.zeros((1, 3)); s.Mo = np.zeros(1); s.fof = np.zeros(1, bool)
        s.n.update(kept=0, strange=0, torn=0, settledN=0, joined=0, halos=0, subs=0, secs=0.)
    # ---- the push
    def up(s): s.ks = mx.array(s.kind.astype(np.int32))
    def born(s, n):
        if s.kind is None: s.kind, s.settled, s.rest = np.zeros(n, np.int64), np.zeros(n, bool), np.zeros(n, bool); s.up()
    def sums(s, Z, i, xt, et2, e):
        """total pull and the pull of the calm charge of one's own halo, times 1/G"""
        s.born(len(Z.b))
        if s.onepush: return Z.sums(xt, et2, e)[0]
        nt = len(xt); kt = np.where(s.kind[i] > 0, s.kind[i], -1).astype(np.int32); p = L3.f1([e * e, 1.]); A = []
        if nt == 0: return np.zeros((0, 6))
        if nt < 16: m = 16 - nt; xt = np.concatenate([xt, np.repeat(xt[-1:], m, 0)]); et2 = np.r_[et2, np.repeat(et2[-1:], m)]; kt = np.r_[kt, np.repeat(kt[-1:], m)]
        if nt > 2000 and s.fast:
            if getattr(Z, "own", None) is not s.ks: b = np.zeros((len(Z.b), 4), np.float32); b[:, 0] = np.array(Z.sc); b[:, 1] = np.array(Z.se); b[:, 2] = np.frombuffer(s.kind.astype(np.int32).tobytes(), np.float32); Z.b4 = mx.array(b); Z.own = s.ks
            for k, e_ in L3.chunks(nt):
                j = np.r_[np.arange(k, e_), np.full(-(e_ - k) % 128, e_ - 1)]; o = _FAST(inputs=[mx.array(L3.f4(xt[j], et2[j])), Z.s, Z.b4, mx.array(kt[j]), p], grid=(len(j), 1, 1), threadgroup=(128, 1, 1), output_shapes=[(len(j), 6)], output_dtypes=[mx.float32]); mx.eval(o); A.append(np.array(o[0]).astype(np.float64)[:e_ - k])
            return np.concatenate(A)
        for k, e_ in L3.chunks(len(xt)):
            n = e_ - k; K = max(1, min(64, 8192 // n)); o = _OWN(inputs=[mx.array(L3.f4(xt[k:e_], et2[k:e_])), Z.s, Z.sc, Z.se, mx.array(kt[k:e_]), s.ks, p], grid=(n, K, 1), threadgroup=(16, 1, 1), output_shapes=[(n, K, 6)], output_dtypes=[mx.float32]); mx.eval(o); A.append(np.array(o[0]).astype(np.float64).sum(1))
        return np.concatenate(A)[:nt]
    def bodies(s, x, k): return U.bodies(x[k], CELL) if s.onepush else np.unique(s.kind[k], return_inverse=True)[1].ravel()
    def keep(s, k):
        """ordinary points have joined the heavy body and are gone from the list"""
        if s.kind is not None: s.kind, s.settled, s.rest = s.kind[k], s.settled[k], s.rest[k]; s.up()
    # ---- whose is it, once a common step
    halos = LL.Law.halos
    def names(s, gi, calm, nh):
        """a halo's name is the one most of its calm charge bears; claimed by two halos, it stays where more bears it, the other gets the next best or a new one"""
        i = np.flatnonzero((gi >= 0) & calm & (s.kind > 0)); hid = np.zeros(nh, np.int64)
        if len(i):
            u, c = np.unique(np.c_[gi[i], s.kind[i]], axis=0, return_counts=True); used = set()
            for q in np.argsort(-c, kind="stable"):
                h, k = u[q]
                if hid[h] == 0 and k not in used: hid[h] = k; used.add(k)
        new = np.flatnonzero(hid == 0); hid[new] = s.next + np.arange(len(new)); s.next += len(new); return hid
    def belong(s, x, v, mt, calm, cold, one, hp, body, mean, pm):
        if s.onepush and not s.hold: return
        t0 = time.time(); mean = s.meanfix or mean; n = len(x); s.born(n); s.kind[~calm] = 0; s.settled[~calm] = False
        ks = np.flatnonzero(one); g, T, ll, nh = s.halos(x[ks], mean, pm); gi = np.full(n, -1); gi[ks] = g; hid = s.names(gi, calm, nh); z = s.next + 1
        for a in ("cx", "cv"): b = np.zeros((z, 3)); b[:len(getattr(s, a))] = getattr(s, a); setattr(s, a, b)
        b = np.zeros(z); b[:len(s.Mo)] = s.Mo; s.Mo = b; s.fof = np.zeros(z, bool); s.fof[hid] = True; strange = s.settled & (gi >= 0) & (s.kind != np.r_[hid, 0][gi])
        if nh:
            q = np.flatnonzero((gi >= 0) & ~strange); T2 = cKDTree(x[q]); d, nb = T2.query(x[q], min(33, len(q)), workers=3); o = np.lexsort((d[:, -1], gi[q])); f = o[np.r_[True, np.diff(gi[q][o]) > 0]]; h = hid[gi[q][f]]; s.cx[h] = x[q[f]]; s.cv[h] = v[q][nb[f]].mean(1)
            od = np.flatnonzero(~cold); M = np.zeros(nh)
            if len(od): D, j = T.query(x[od], distance_upper_bound=ll, workers=3); k_ = np.isfinite(D); h = g[j[k_]]; M = np.bincount(h[h >= 0], mt[od[k_]][h >= 0], minlength=nh)
            if body is not None and body.M > 0:
                D, j = T.query(body.x, distance_upper_bound=max(ll, 200.))
                if np.isfinite(D) and g[j] >= 0: M[g[j]] += body.M
            s.Mo[hid] = M
        # small halos inside great ones: known by their own settled charge alone
        c = np.bincount(s.kind[s.settled], minlength=z); sub = (c > 0) & ~s.fof; sub[0] = False; gone = sub & (c < 8); k_ = s.settled & gone[s.kind]; s.settled[k_] = False; s.kind[k_] = 0; sub &= ~gone; p = np.flatnonzero(s.settled & sub[s.kind])
        if len(p): y = np.c_[x[p], s.kind[p] * 1e7]; d, nb = cKDTree(y).query(y, 8, workers=3); o = np.lexsort((d[:, -1], s.kind[p])); f = o[np.r_[True, np.diff(s.kind[p][o]) > 0]]; h = s.kind[p[f]]; s.cx[h] = x[p[f]]; s.cv[h] = v[p][nb[f]].mean(1)
        V2 = s.line ** 2 * np.sqrt(G * s.a0 * s.Mo)                                              # (km/s)^2: slower than this against one's middle is at rest
        push = (hp ** 2).sum(1) > 0; i = np.flatnonzero((gi >= 0) & calm & one & push); w2 = ((v[i] - s.cv[hid[gi[i]]]) ** 2).sum(1); slow = w2 < V2[hid[gi[i]]]
        a = i[slow & ~s.settled[i] & (s.kind[i] == hid[gi[i]])]; s.settled[a] = True; s.n["settledN"] += len(a)
        if s.joins: a = i[slow & s.settled[i] & (s.kind[i] != hid[gi[i]])]; s.kind[a] = hid[gi[a]]; s.n["joined"] += len(a)
        # torn loose: faster than escape from what one's halo holds inside one's distance
        p = np.flatnonzero(s.settled)
        if len(p):
            k_ = s.kind[p]; r = np.maximum(np.sqrt(((x[p] - s.cx[k_]) ** 2).sum(1)), 20.); w2 = ((v[p] - s.cv[k_]) ** 2).sum(1); inside = np.zeros(len(p)); big = s.fof[k_]
            def within(ka, ra, ma, kb, rb):
                """mass of kind kb inside rb, from the bits (ka, ra, ma)"""
                o = np.lexsort((ra, ka)); K_, R_, C_ = ka[o], ra[o], np.r_[0., np.cumsum(ma[o])]; y = K_ * 1e6 + np.minimum(R_, 9e5); return C_[np.searchsorted(y, kb * 1e6 + np.minimum(rb, 9e5), "right")] - C_[np.searchsorted(K_, kb, "left")]
            e = np.flatnonzero((gi >= 0) & cold); ka = hid[gi[e]]; inside[big] = within(ka, np.sqrt(((x[e] - s.cx[ka]) ** 2).sum(1)), mt[e] * (1 + 1 / F), k_[big], r[big])
            c = np.bincount(k_, minlength=z); inside[~big] = within(k_, r, mt[p] + s.Mo[k_] / np.maximum(c[k_], 1), k_[~big], r[~big]); t = w2 > 2 * G * inside / r; s.settled[p[t]] = False; s.n["torn"] += int(t.sum())
        # loose charge: to the halo that pulls it hardest, where that pull is over D0 a0; else to none
        act = np.flatnonzero(s.fof | (np.bincount(s.kind[s.settled], minlength=z) > 0)); act = act[act > 0]; m_ = np.where(calm, mt, 0.); N = np.bincount(s.kind, m_, minlength=z)
        if nh: N[hid] = np.maximum(N[hid], np.bincount(gi[(gi >= 0) & ~strange], m_[(gi >= 0) & ~strange], minlength=nh))
        D0 = s.D0fix or .08 / 1.08 * L3.Hof((L3.RCOLD / mean) ** (1 / 3)) / L3.H0; l = np.flatnonzero(calm & ~s.settled); s.kind[l] = 0; act = act[N[act] > 0]
        if len(act) and len(l):
            R = np.sqrt(G * N[act] / (D0 * s.a0)); cx, Rm, Nm = mx.array(s.cx[act].astype(np.float32)), L3.f1(R), L3.f1(N[act] / 1e10)
            for q in range(0, len(l), 20000):
                y = mx.array(x[l[q:q + 20000]].astype(np.float32)); d = mx.sqrt(mx.maximum(((y[:, None, :] - cx[None]) ** 2).sum(-1), 100.)); pl = mx.where(d < Rm[None], Nm[None] / (d * Rm[None]), 0.); j = np.array(mx.argmax(pl, 1)); w = np.array(mx.max(pl, 1)); s.kind[l[q:q + 20000]] = np.where(w > 0, act[j], 0)
        p = np.flatnonzero(s.settled); s.rest[:] = False; s.rest[p] = ((v[p] - s.cv[s.kind[p]]) ** 2).sum(1) < V2[s.kind[p]]; s.up(); s.n["halos"] = nh; s.n["subs"] = int(sub.sum()); s.n["secs"] += time.time() - t0
    # ---- meetings
    def once(s, x, v, calm, at, P, nb, depth):
        """LGR2's round of meetings. Settled charge at rest does not break; two halos touch only where both move"""
        if not s.hold and not s.apart: return super().once(x, v, calm, at, P, nb, depth)
        s.born(len(x)); n = s.n; n["odds"] += float(P.sum()); n["most"] = max(n["most"], float(P.max())); u = s.g.random(len(at)); k = np.flatnonzero(u < P); n["drew"] += len(k); i = at[k]; j = nb[k, s.g.integers(0, nb.shape[1], len(k))]
        ok = calm[i] & ~(calm[j] & (s.g.random(len(k)) < .5)); i, j = i[ok], j[ok]; broken = []
        while len(i):
            o = s.g.permutation(len(i)); i, j = i[o], j[o]; w = np.arange(len(i)); a = np.full(len(x), len(i)); np.minimum.at(a, i, w); np.minimum.at(a, j, w); now = (a[i] == w) & (a[j] == w); I, J = i[now], j[now]; i, j = i[~now], j[~now]; h = calm[I]; I, J = I[h], J[h]
            if not len(I): continue
            d = v[I] - v[J]; w = np.sqrt((d * d).sum(1)); hard = w >= s.wb; p0 = v[I] + v[J]; both = ~hard & calm[J]; soft = both & ((s.kind[I] == s.kind[J]) | (~s.rest[I] & ~s.rest[J])) if s.apart else both; n["passed"] += int((~hard & ~both).sum()); n["strange"] += int((both & ~soft).sum())
            if soft.any(): A, B = I[soft], J[soft]; g = .5 * s.q * d[soft]; v[A] -= g; v[B] += g; n["soft"] += len(A); n["warm"] += float((w[soft] ** 2).sum()) * s.q * (2 - s.q) / 4
            if hard.any():
                e = np.r_[I[hard], J[hard]]; e = e[calm[e]]; stay = s.rest[e] & s.hold; n["kept"] += int(stay.sum()); e = e[~stay]; n["broke"] += int((~(s.rest[I[hard]] & s.hold) | (calm[J[hard]] & ~(s.rest[J[hard]] & s.hold))).sum()); calm[e] = False; s.settled[e] = False; s.kind[e] = 0; broken.append(e)
            n["dp"] = max(n["dp"], float(np.abs(v[I] + v[J] - p0).max()))
        out = np.concatenate(broken) if broken else np.zeros(0, int)
        if len(out): s.up()
        return out
OWN = [("        else: A = Z.sums(xi - c0, e2, e)[0]\n", "        else: A = law.sums(Z, i, xi - c0, e2, e) if law else Z.sums(xi - c0, e2, e)[0]\n"), ("ge = G * A[ci, 3:] + G * bc * xi[ci]", "ge = G * A[ci, 3:] + law.bg * G * bc * xi[ci]"), ("g_ = bodies(x[k_])", "g_ = law.bodies(x, k_)"),
    ("x, v, mt, cold, ef = x[k], v[k], m.copy(), cold[k], ef[k]\n", "x, v, mt, cold, ef = x[k], v[k], m.copy(), cold[k], ef[k]; hp, corr, done = hp[k], corr[k], done[k]\n")]   # the last: boxes at rest only
def make(rad=RAD):
    s = inspect.getsource(L3.run)
    for a, b in O1.CHANGES + U.MEND + LL.MORE + OWN: assert s.count(a) == 1, (a, s.count(a)); s = s.replace(a, b)
    ns = dict(vars(L3)); ns.update(RAD=rad, Meetings=O1.Meetings, ray=O1.ray, __name__="cls1_run"); exec(compile(s, "cls1_run", "exec"), ns); return ns["run"]
run3 = make()
def run(S, kind, foot, law, eps=10., **kw): return run3(S, kind, foot, tau=0, pushon=True, eps=eps, law=law, **kw)
# ---------------------------------------------------------------- runs, LCL1's go() on this law and these folders
TAGS = dict(N={}, J=dict(joins=True), N_draw=dict(seed=2)); path = lambda k, f, s, tag: "%s/%s_%s_s%d_%s" % (RUNS, k, f, s, tag)
def go(k, f, s, tag):
    p = path(k, f, s, tag) + ".json"
    if os.path.exists(p): return json.load(open(p))
    for w in range(5):
        if w and not os.path.exists("%s_fine%d.npz" % (p[:-5], w)): raise SystemExit("no fine part")
        q = T4.finepart(k, s, 0) if w == 0 else np.load("%s_fine%d.npz" % (p[:-5], w))["q"]; S, ib = Q4.start(k, s, q); print("%s, fine part %d: %d places" % (os.path.basename(p)[:-5], w, S[4]["places"]), flush=True); L = Law(foot=f, **TAGS[tag]); o = run(S, k, f, L, log=lambda z: print(z + "; halos %d, inside others %d, settled %d, kept from breaking %d, broke %d, belong %.0f s" % (L.n["halos"], L.n["subs"], L.settled.sum(), L.n["kept"], L.n["broke"], L.n["secs"]), flush=True)); c = T4.core(o)
        if c["heavy"] < .02: break
        print("  heavy share %.3f, line 0.02: does not count" % c["heavy"], flush=True); xc = o["_x"][o["_c"]]; q2 = q.copy().ravel(); q2[ib[((xc - np.array(c["place"])) ** 2).sum(1) < 9e6]] = True; q2 = q2.reshape(q.shape)
        for ax in range(3): q2 = q2 | np.roll(q2, 1, ax) | np.roll(q2, -1, ax)
        np.savez_compressed("%s_fine%d.npz" % (p[:-5], w + 1), q=q2)
    else: raise SystemExit("no clean core in five tries: " + p)
    xc, mc_ = o["_x"][o["_c"]], o["_m"][o["_c"]]; W = L3.within(xc, xc, mc_, 100.); j = int(W.argmax())
    np.savez_compressed(p[:-5] + "_end.npz", x=o["_x"].astype(np.float32), v=o["_v"].astype(np.float32), m=o["_m"].astype(np.float32), cold=o["_c"], calm=o["_calm"], kind=L.kind, settled=L.settled, rest=L.rest, body=np.r_[o["_b"][0], o["_b"][1], o["_b"][2]])
    z = {a: b for a, b in o.items() if a[0] != "_"}; z.update(seed=s, tag=tag, law=TAGS[tag], wide=w, core=c, start=S[4], heaviest=[float(W[j]), float(np.linalg.norm(xc[j] - o["_b"][0]))]); json.dump(z, open(p + ".part", "w"), default=float); os.replace(p + ".part", p); return z
