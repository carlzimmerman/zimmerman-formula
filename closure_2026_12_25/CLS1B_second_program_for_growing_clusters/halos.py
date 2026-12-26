"""CLS1B: LGR1B's and LGR2B's program with CLS1's set of rules in it: each halo its own push. See FROZEN_CRITERIA.md, section 3. Units: kpc, Gyr, 1e12 Msun."""
import os, sys, time, subprocess, importlib.util, ctypes as C
sys.dont_write_bytecode = True
ME = os.path.dirname(os.path.abspath(__file__)); RP = os.path.join(ME, '..', '..')
sys.path.insert(0, os.path.join(RP, 'closure_2026_12_24', 'LGR2B_blind_groups_under_the_final_law'))
import law, lib                                      # law.py puts LGR1B's folder on the path and sets one thread
from law import *
from scipy.spatial import cKDTree as KD
mx.set_cache_limit(2 ** 30)
DATA = os.path.join(RP, '_external_data', 'cls1b')
SO3 = os.path.join(DATA, 'pairs.so'); CS3 = os.path.join(ME, 'pairs.c')
if not os.path.exists(SO3) or os.path.getmtime(SO3) < os.path.getmtime(CS3): _t = SO3 + str(os.getpid()); subprocess.check_call(['/usr/bin/clang', '-O2', '-shared', '-o', _t, CS3]); os.replace(_t, SO3)
CP = C.CDLL(SO3); ptr = lambda a, t: a.ctypes.data_as(C.POINTER(t)); Dd = C.c_double

HEAD = "uint i = thread_position_in_grid.x; const device float4* X=(const device float4*)xm; float3 p = float3(T[4*i],T[4*i+1],T[4*i+2]); float e = T[4*i+3];"
OWN = mx.fast.metal_kernel(name='cls1b_own', input_names=['T', 'R', 'xm', 's'], output_names=['o'], source=HEAD + """
float3 b = 0; for (int j=R[2*i];j<R[2*i+1];j++){ float4 q=X[j]; float3 d=q.xyz-p; float k=rsqrt(dot(d,d)+e+s[j]); b+=q.w*k*k*k*d; }
o[3*i]=b.x;o[3*i+1]=b.y;o[3*i+2]=b.z;""")
WHO = mx.fast.metal_kernel(name='cls1b_who', input_names=['T', 'E', 'xm', 's', 'nn'], output_names=['w'], source=HEAD + """
float best = 0; int who = -1; int j = 0; for (int h=0;h<nn[0];h++){ float3 b = 0; int f = E[h];
 for (;j<f;j++){ float4 q=X[j]; float3 d=q.xyz-p; float k=rsqrt(dot(d,d)+e+s[j]); b+=q.w*k*k*k*d; } float g = dot(b,b); if (g>best){best=g;who=h;} }
w[i]=who;""")
def f32(a): return mx.array(np.ascontiguousarray(a, dtype=np.float32))
def own_send(xt, et, tid, x, m, eps, sid, c, chunk=16384):
    """pull on each target of the sources with its own mark: sent to the chip; own_get waits for it"""
    out = np.zeros((len(xt), 3)); o = np.argsort(sid, kind='stable'); S = sid[o]; lo, hi = np.searchsorted(S, tid, 'left'), np.searchsorted(S, tid, 'right'); t = np.argsort(tid, kind='stable'); t = t[hi[t] > lo[t]]
    if not len(t): return out, []
    X = f32(np.c_[x[o] - c, m[o]]); E = f32(.5 * eps[o] ** 2); T = np.c_[xt - c, .5 * np.broadcast_to(et, len(xt)) ** 2]; A = []
    for i in range(0, len(t), chunk):
        q = t[i:i + chunk]; a = OWN(inputs=[f32(T[q]), mx.array(np.c_[lo[q], hi[q]].astype(np.int32)), X, E], grid=(len(q), 1, 1), threadgroup=(min(64, len(q)), 1, 1), output_shapes=[(len(q), 3)], output_dtypes=[mx.float32])[0]; mx.async_eval(a); A.append((q, a))
    return out, A
def own_get(z):
    for q, a in z[1]: z[0][q] = G * np.array(a).astype(float)
    return z[0]
def own_pull(*a): return own_get(own_send(*a))
def grav_send(xt, et, x, m, eps, c):
    """LGR1B's pull of all sources, its own kernel, sent and not waited for"""
    X = f32(np.c_[x - c, m]); S = f32(np.c_[.5 * eps ** 2, 0 * m]); n = mx.array([len(x)], dtype=mx.int32); T = np.c_[xt - c, .5 * np.broadcast_to(et, len(xt)) ** 2].astype(np.float32); A = []
    for i in range(0, len(T), 8192): t = T[i:i + 8192]; o = lib.KER(inputs=[mx.array(t), X, S, n], grid=(len(t), 1, 1), threadgroup=(min(64, len(t)), 1, 1), output_shapes=[(len(t), 6)], output_dtypes=[mx.float32])[0]; mx.async_eval(o); A.append(o)
    return A
def grav_get(A): return G * np.concatenate([np.array(o)[:, :3] for o in A]).astype(float)
def hardest(xt, et, x, m, eps, sid, c, chunk=8192):
    """mark of the halo that pulls each target hardest, 0 if there is none"""
    if not len(sid) or not len(xt): return np.zeros(len(xt), np.int32)
    o = np.argsort(sid, kind='stable'); ids, n = np.unique(sid[o], return_counts=True); E = mx.array(np.cumsum(n).astype(np.int32)); X = f32(np.c_[x[o] - c, m[o]]); s = f32(.5 * eps[o] ** 2); T = np.c_[xt - c, .5 * np.broadcast_to(et, len(xt)) ** 2]; nn = mx.array([len(ids)], dtype=mx.int32); A = []
    for i in range(0, len(T), chunk):
        q = T[i:i + chunk]; a = WHO(inputs=[f32(q), E, X, s, nn], grid=(len(q), 1, 1), threadgroup=(min(64, len(q)), 1, 1), output_shapes=[(len(q),)], output_dtypes=[mx.int32])[0]; mx.async_eval(a); A.append(a)
    w = np.concatenate([np.array(a) for a in A]); return np.where(w >= 0, ids[np.maximum(w, 0)], 0).astype(np.int32)
def fof(x, link):
    p = np.zeros(len(x), np.int32); x = np.ascontiguousarray(x, dtype=float); CP.fof(len(x), ptr(x, Dd), Dd(link), ptr(p, C.c_int)); return p

class Halos(Final):
    """mode 'own': CLS1's set; 'one': LGR2B's law through the same sums. reading 'N' or 'J'. link: spacing of the places x 0.2, spread with the universe"""
    def __init__(s, *a, mode='own', reading='N', link=None, off=True, every=2, nmin=20, **kw):
        nc = a[3]; s.mode, s.reading, s.link0, s.off, s.every, s.nmin = mode, reading, link, off, every, nmin
        s.own = np.zeros(nc, np.int32) if mode == 'own' else np.ones(nc, np.int32); s.sett = np.zeros(nc, bool); s.was = np.zeros(nc, np.int32); s.hM = np.zeros(2); s.hlead = np.zeros(2, bool); s.hcore = np.full((2, 32), -1); s.hmid = np.zeros((2, 3)); s.nh = 1
        s.shr = np.ones(2) if mode == 'one' else np.zeros(2); s.kap = np.zeros((2, 3)); s.great = 1 if mode == 'one' else 0; s.ex = np.zeros(4); s.look = 0; s.tl = np.zeros(4); s.fresh = set(); s.info = {}
        super().__init__(*a, **kw)
    # ----- sizes of the arrays that go by mark
    def grown(s, n):
        k = n + 1 - len(s.hM)
        if k > 0: k = max(k, 256); s.hM = np.r_[s.hM, np.zeros(k)]; s.hlead = np.r_[s.hlead, np.zeros(k, bool)]; s.hcore = np.r_[s.hcore, np.full((k, 32), -1)]; s.hmid = np.r_[s.hmid, np.zeros((k, 3))]; s.shr = np.r_[s.shr, np.zeros(k)]; s.kap = np.r_[s.kap, np.zeros((k, 3))]
    def new(s): s.nh += 1; s.grown(s.nh); return s.nh
    def vline(s): return (G * s.a0 * s.hM) ** .25 / 6
    def midv(s, ids):
        c = s.hcore[ids]; w = (c >= 0)[..., None]; return (s.v[np.maximum(c, 0)] * w).sum(1) / np.maximum(w.sum(1), 1)
    def moving(s, i):
        """is it faster against the middle of its own halo than a sixth of that halo's round speed; charge without a halo moves"""
        h = s.own[i]; o = np.ones(len(i), bool); q = np.where(h > 0)[0]
        if len(q): u, k = np.unique(h[q], return_inverse=True); d = s.v[i[q]] - s.midv(u)[k]; o[q] = (d * d).sum(1) > s.vline()[h[q]] ** 2
        return o
    # ----- the push
    def Pown(s, g, x, h): g = g + (s.meanc() * s.shr[h])[:, None] * x; q = np.sqrt((g * g).sum(1)) + 1e-30; return (s.a0 * Epush(q / s.a0, s.D0()) / q)[:, None] * g
    def ownsend(s, i): n = s.nc; e = s.eps0 * s.fac() * s.es; q = np.where((s.calm > 0) & (s.own > 0))[0]; return own_send(s.x[i], e[i], s.own[i], s.x[q], s.m[q], e[q], s.own[q], s.cen)
    def pushon(s, i, sent=None):
        """the push on the calm points i; if i are all calm points, what a halo does to itself is measured anew"""
        h = s.own[i]; g = own_get(sent or s.ownsend(i)); p = -s.Pown(g, s.x[i], h); p[h == 0] = 0
        if s.usemesh and s.great: j = np.where(h == s.great)[0]; p[j] += s.mesh.at(s.x[i[j]], s.cen, 'c')
        if s.off and s.mode == 'own':
            z = np.sqrt((p * p).sum(1))
            if len(i) == int(s.calm.sum()):
                L = len(s.hM); m = s.m[i]; W = np.bincount(h, m * z, L); s.kap = np.stack([np.bincount(h, m * p[:, k], L) for k in range(3)], 1) / (W + 1e-300)[:, None]; s.kap[0] = 0
            p -= z[:, None] * s.kap[h]
        return p
    def acc(s, i):
        x = s.x[i]; e = s.eps0 * s.fac(); A = grav_send(x, e * s.es[i], s.x, s.m, e * s.es, s.cen); p = np.zeros_like(x)
        if s.a0: q = np.where(i < s.nc)[0]; q = q[s.calm[i[q]] > 0]; w = s.ownsend(i[q])
        a = grav_get(A)
        if s.a0: p[q] = s.pushon(i[q], w)
        pec = a.copy()
        if s.xb is not None: f = s.fbody(x); a += f; pec += f
        if s.cosmo: a += OL * H0 ** 2 * x; pec += 4 * np.pi * G / 3 * RHO * (1 + s.z()) ** 3 * x
        return a, p, np.sqrt(((pec + p) ** 2).sum(1))
    def domesh(s):
        if s.a0 is None: return
        if s.mode == 'own':
            if s.look % s.every == 0: s.halos(); s.look += 1; s.solve(); i = np.where(s.calm > 0)[0]; s.p[:s.nc] = 0; s.p[i] = s.pushon(i); return
            s.look += 1
        s.solve()
    def solve(s):
        if not (s.usemesh and s.great): return
        q = (s.calm > 0) & (s.own == s.great); R = .95 * (3 * s.Mball / (4 * np.pi * RHO)) ** (1 / 3) / (1 + s.z()) if s.cosmo else None
        if q.sum() < 100: s.great = 0; return
        s.mesh.solve(s.x[:s.nc][q], s.m[:s.nc][q], s.cen, s.a0, s.D0(), s.meanc() * s.shr[s.great], R, 6. * s.fac())
    # ----- halos, their middles, their marks
    def halos(s):
        T0 = time.time(); n = s.nc; X, V, M = s.x[:n], s.v[:n], s.m[:n]; cal = s.calm > 0; s.sett &= cal; s.own[~cal] = 0
        if not hasattr(s, 'p') or len(s.p) != len(s.x): s.p = np.zeros_like(s.x)
        lt = np.where(~s.heavy[:n] & ~s.far[:n])[0]; link = s.link0 / (1 + s.z()); r, nb = np.unique(fof(X[lt], link), return_inverse=True); c = np.bincount(nb); k = np.full(len(c), -1); big = np.where(c >= s.nmin)[0]; k[big] = np.arange(len(big)); grp = np.full(n, -1); grp[lt] = k[nb]; ng = len(big); s.grp = grp
        # too small to have a middle: loose again
        def drop_small(lead):
            c = np.bincount(s.own[s.sett], minlength=len(s.hM)); bad = (c > 0) & (c < 5) & ~lead; q = s.sett & bad[s.own]; s.sett[q] = False
        L = len(s.hM); home = np.full(L, -1); nset = np.bincount(s.own[s.sett], minlength=L)
        for by in (np.where(s.sett, s.own, 0), np.where(cal & ~s.sett, s.own, 0), np.where(cal, 0, s.was)):      # settled charge; for a halo that has none, loose; for one that has neither, what broke in it
            sel = (by > 0) & (grp >= 0) & (home[by] < 0); u, c = np.unique(by[sel].astype(np.int64) * max(ng, 1) + grp[sel], return_counts=True); o = np.argsort(c, kind='stable'); home[u[o] // max(ng, 1)] = u[o] % max(ng, 1)
        lead = np.zeros(ng, np.int64); w = np.where(home >= 0)[0]; o = w[np.lexsort((nset[w], s.hM[w]))]; lead[home[o]] = o         # the last one written has the most ordinary mass
        fresh = np.where(lead == 0)[0]
        for g in fresh: lead[g] = s.new()
        L = len(s.hM); isl = np.zeros(L, bool); isl[lead] = True; s.hlead = isl; drop_small(isl); f0 = np.zeros(ng, bool); f0[fresh] = True
        q = np.where((grp >= 0) & cal & ~s.sett)[0]; q = q[f0[grp[q]]]; s.own[q] = lead[grp[q]]
        # ordinary mass
        T = KD(X[lt]) if ng else None
        if ng:
            xo, mo = s.x[n:], s.m[n:]; d, j = T.query(xo, distance_upper_bound=link, workers=2); ok = np.isfinite(d); go = np.full(len(xo), -1); go[ok] = grp[lt[j[ok]]]; Mg = np.bincount(go[go >= 0], mo[go >= 0], ng); one = mo.min() if len(mo) else 1e-6; gb = -1
            if s.xb is not None:
                d, j = T.query(s.xb, distance_upper_bound=link); gb = grp[lt[j]] if np.isfinite(d) else -1
                if gb >= 0: Mg[gb] += s.mb
            # middles: a known halo's from its own charge, a new or small one's from all in it that is not another's
            s.middles(lt, np.where(s.sett, s.own, np.where(cal, 0, s.was)), isl, lead, grp)
            mc = np.bincount(grp[grp >= 0], M[grp >= 0], ng); ins = np.zeros(ng, bool)
            if s.xb is not None: ins = ((s.hmid[lead] - s.xb) ** 2).sum(1) < s.Rb() ** 2; ins[gb] &= gb < 0
            had = s.hM[lead] > 0; s.hM[lead] = np.where(ins, np.where(had, s.hM[lead], np.maximum(Mg, mc / 5.41)), np.maximum(Mg, one)); s.great = int(lead[gb]) if gb >= 0 else 0
        else: s.great = 0
        if not ng: s.middles(lt, np.where(s.sett, s.own, np.where(cal, 0, s.was)), isl, lead, grp)
        # at rest in the leading halo
        if ng:
            vm = np.zeros((L, 3)); vm[lead] = s.midv(lead); q = np.where((grp >= 0) & cal)[0]; h = lead[grp[q]]; ok = ~s.sett[q] | ((s.own[q] != h) & ((s.reading == 'J') | f0[grp[q]])); q, h = q[ok], h[ok]; d = V[q] - vm[h]; ok = (d * d).sum(1) < s.vline()[h] ** 2; q, h = q[ok], h[ok]
            if len(q):
                j = np.where(cal & (s.own > 0))[0]; e = s.eps0 * s.fac() * s.es; s.shares(); gg = own_pull(X[q], e[q], h, X[j], M[j], e[j], s.own[j], s.cen); ok = (s.Pown(gg, X[q], h) ** 2).sum(1) > 0; q, h = q[ok], h[ok]; s.own[q] = h; s.sett[q] = True
        # faster than escape: loose again
        i = np.where(s.sett)[0]
        if len(i):
            h = s.own[i]; mine = np.where(s.sett, s.own, np.where(cal, 0, s.was)); al = np.zeros(L, bool); al[h] = True; j = np.where(al[mine] & ~isl[mine])[0]; key, xx, mm = [mine[j]], [X[j]], [M[j]]
            if ng: a = grp >= 0; b = go >= 0; key += [lead[grp[a]], lead[go[b]]]; xx += [X[a], xo[b]]; mm += [M[a], mo[b]]
            key, xx, mm = np.concatenate(key), np.concatenate(xx), np.concatenate(mm); r = np.sqrt(((xx - s.hmid[key]) ** 2).sum(1)); o = np.lexsort((r, key)); key, r, cm = key[o], r[o], np.cumsum(mm[o]); u, f, c = np.unique(key, return_index=True, return_counts=True); base = np.r_[0, cm][f]
            pos = np.zeros(L, np.int64); pos[u] = np.arange(len(u)); k = pos[h]; ri = np.sqrt(((X[i] - s.hmid[h]) ** 2).sum(1)); core = r[f + np.minimum(32, np.maximum(c // 2, 1)) - 1]; ri = np.maximum(ri, core[k]) * (1 + 1e-12)
            span = 2 * r.max() + 1; j = np.searchsorted(k_of(key, u) * span + r, k * span + ri, 'right'); Mi = np.r_[0, cm][j] - base[k]
            if s.xb is not None and s.great: w = h == s.great; Mi[w] += s.mb * s.B['f'](np.minimum(ri[w] * 2000 / s.Rb(), 2000))
            um, kk = np.unique(h, return_inverse=True); d = V[i] - s.midv(um)[kk]; esc = (d * d).sum(1) > 2 * G * Mi / ri; s.sett[i[esc]] = False
        else: esc = np.zeros(0, bool)
        drop_small(isl); alive = np.zeros(L, bool); alive[lead] = True; alive[np.unique(s.own[s.sett])] = True; alive[0] = False; T1 = time.time()
        # loose charge goes to the halo that pulls it hardest
        s.own[cal & ~s.sett & ~alive[s.own]] = 0; j = np.where(cal & (s.own > 0))[0]; q = np.where(cal & ~s.sett)[0]; e = s.eps0 * s.fac() * s.es; s.own[q] = hardest(X[q], e[q], X[j], M[j], e[j], s.own[j], s.cen); s.shares(); s.tl += [T1 - T0, time.time() - T1, 1, 0]
        s.info = dict(led=ng, inside=int((alive & ~isl).sum()), settled=float(s.sett.sum() / max(cal.sum(), 1)), new=len(fresh), escaped=int(esc.sum()))
    def middles(s, lt, mine, isl, lead, grp):
        X = s.x[:s.nc]; al = np.zeros(len(s.hM), bool); al[np.unique(s.own[s.sett])] = True; al[lead] = True; al[0] = False; i = lt[al[mine[lt]]]; i = i[np.argsort(mine[i], kind='stable')]; u, f = np.unique(mine[i], return_index=True); done = np.zeros(len(s.hM), bool)
        for h, a, b in zip(u, f, np.r_[f[1:], len(i)]):
            if isl[h] and b - a < 33: continue
            j = i[a:b]; k = min(32, len(j) - 1); d, w = KD(X[j]).query(X[j], k + 1, workers=2 if len(j) > 5000 else 1); z = d[:, k].argmin(); s.hcore[h] = -1; s.hcore[h, :k] = j[w[z, 1:]]; s.hmid[h] = X[j[z]]; done[h] = True
        q = np.where(grp >= 0)[0]; h = lead[grp[q]] if len(q) else q; ok = ~(al[mine[q]] & (mine[q] != h)); q, h = q[ok], h[ok]
        if len(q):
            j = np.where(~done[h])[0]
            if len(j): d, w = KD(X[q]).query(X[q[j]], min(33, len(q)), workers=2); o = np.lexsort((d[:, -1], h[j])); g, f = np.unique(h[j][o], return_index=True); f = o[f]; s.hcore[g] = -1; s.hcore[g, :w.shape[1] - 1] = q[w[f, 1:]]; s.hmid[g] = X[q[j[f]]]
    def shares(s): c = s.calm > 0; s.shr = np.bincount(s.own[c], s.m[:s.nc][c], len(s.hM)) / s.m[:s.nc].sum(); s.shr[0] = 0
    # ----- meetings: LGR2B's draw, the set's rules
    def collide(s, I, J):
        if not len(I): return
        Hz = H(s.z()) if s.cosmo and s.still else 0.; I, J = I.astype(np.int32), J.astype(np.int32); c0 = s.calm.copy(); s.kind = np.zeros(len(I), np.int32); xc, vc = np.ascontiguousarray(s.x[:s.nc]), np.array(s.v[:s.nc], order='C'); mov = np.ones(s.nc, np.uint8)
        if s.mode == 'own': u = np.unique(np.r_[I, J]); mov[u] = s.moving(u)
        CP.meet(len(I), ptr(I, C.c_int), ptr(J, C.c_int), ptr(xc, Dd), ptr(vc, Dd), ptr(s.calm, C.c_ubyte), ptr(mov, C.c_ubyte), ptr(s.own, C.c_int), Dd(Hz), Dd(s.wb), Dd(s.q), int(s.mode == 'one'), ptr(s.led, Dd), ptr(s.ex, Dd), ptr(s.kind, C.c_int))
        s.v[:s.nc] = vc; g = np.where(c0 != s.calm)[0]; s.p[g] = 0
        if len(g): s.brk.append(np.c_[np.full(len(g), s.t), np.sqrt(((s.x[g] - s.cen) ** 2).sum(1)), s.sett[g], s.hM[s.own[g]]]); s.sett[g] = False; s.was[g] = s.own[g]; s.own[g] = 0 if s.mode == 'own' else 1
def k_of(key, u): return np.searchsorted(u, key).astype(float)

# ---------- bodies and starts
UT = np.array([20, 30, 50, 70, 100, 150, 200, 300, 400, 500, 600, 700, 1000, 1200, 2000.])
TAB = dict(X=(.06, UT, [.276, .462, .799, 1.158, 1.812, 3.242, 5.152, 10.11, 16.42, 23.87, 32.04, 40.81, 68.18, 86.41, 144.0]), C=(.35, np.r_[UT[:11], 2000.], [.260, .509, 1.140, 1.940, 3.407, 6.154, 9.361, 18.09, 28.86, 41.31, 55.42, 184.7]))
def cluster(kind):
    """TCL2's mean body; between the points of its table a power law, inside 20 kpc the innermost one"""
    z, u, y = TAB[kind]; y = np.array(y); lu, ly = np.log(u), np.log(y / y[-1]); sl = (ly[1] - ly[0]) / (lu[1] - lu[0]); lib.ZOBS = z
    return dict(st=1, Mt=y[-1], kind=kind, z=z, f=lambda r: np.exp(np.where(np.asarray(r) < 20, ly[0] + sl * (np.log(np.maximum(r, 1e-6)) - lu[0]), np.interp(np.log(np.maximum(r, 1e-6)), lu, ly))))
_sp = importlib.util.spec_from_file_location('tcl4b_lib', os.path.join(RP, 'closure_2026_12_22', 'TCL4B_blind_lumpy_again', 'lib.py')); TB = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(TB); densest = TB.densest
for q in law.TH_: os.environ[q] = '2'
RD = np.array([50, 100, 150, 200, 300, 500, 1000.]); RF = np.geomspace(10, 4000, 60); RA = np.r_[RD, RF]
END = 'CLS1B; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'
