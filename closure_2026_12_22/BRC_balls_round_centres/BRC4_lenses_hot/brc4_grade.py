"""BRC4 graders: the record's, read only (nwt33_lib: KRR, X-COP, groups; NWT31R's step3lib: Li et al., soft edge, simulated surroundings, scatter), with BRC4's own round systems put in. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from brc4_lib import *
import io, contextlib, json
_a = list(sys.argv); sys.argv = sys.argv[:1]; sys.path[:0] = [os.path.join(NWT, "NWT33_wanted_share"), os.path.join(NWT, "NWT31R_blind_review")]
with contextlib.redirect_stdout(io.StringIO()): import nwt33_lib as N, step3lib as L
sys.argv = _a
LINE = dict(krr=73.68, li=30.58, xcop=.05, g13a=2.); LGG = np.arange(8.4, 12.61, .15); RL = np.r_[np.geomspace(1.5, 3000, 56), np.geomspace(3600, 40000, 12)]
# ---- halo set-ups: cold mass inside r before the halo answers
def make_halo(M, z, edge="cut", cf=1., n=200):
    """(Matter, R200). cut: BLW6's counted halo, ends at R200; long: the same profile on to 4 R200; soft: step3lib's soft edge, on to 8 R200"""
    R2 = float(par(M, z)[1])
    if edge == "cut" and cf == 1.: return halo(M, z, n), R2
    top = dict(cut=1., long=4., soft=8.)[edge]; e = np.r_[np.geomspace(1e-3 * R2, R2, n), R2 * np.geomspace(1, top, n // 2)[1:] if top > 1 else []]
    return Matter(0., e, L.soft(M, e, z, 1., cf)[0] if edge == "soft" else L.lump(M, e, z, 1., cf, top)), R2
GN, GW = L.GN, L.GW
def eff(Mb, r, foot, o, z=.3, edge="cut", cf=1., s=1., scat=False, env=None, envf=1., nohalo=False, **kw):
    """effective mass inside r of a lens galaxy (a point of Mb) with its halo; s: factor on halo mass M200; env: None, "li3", "kids3" = simulated surroundings (excess over the mean) put inside the balls, times envf"""
    if nohalo: return system(r, Matter(Mb), NONE, z, foot, o)
    T = 0.; lg = math.log10(Mb); sg = L.SG(lg) if scat else 0.
    for x, w in (zip(GN, GW) if scat else ((0., 1.),)):
        M = float(m200(Mb)) * s * 10 ** (sg * x); co, R2 = make_halo(M, z, edge, cf); ob = Matter(Mb)
        if env:
            e = np.geomspace(.3 * R2, 4e4, 80); E = envf * L.env3("kids" if env == "kids3" else "li", L.star(lg), e); ob = Matter(Mb, e, E / (1 + X5)); co = co.plus(Matter(0., e, E * X5 / (1 + X5)))
        T = T + w * system(r, ob, co, z, foot, o, R2=R2, **kw)
    return T
def table(foot, o, **k): return np.array([eff(10 ** lg, RL, foot, o, **k) / 10 ** lg for lg in LGG])
def F_of(t):
    """enclosed mass (Mb, r) from a table, straight in log mass and log r (as BLW6)"""
    lR = np.log(RL)
    def F(Mb, r): x = np.clip((np.log10(Mb) - LGG[0]) / .15, 0, len(LGG) - 1.0001); i = int(x); g = x - i; return Mb * np.interp(np.log(np.maximum(r, 1e-6)), lR, t[i] * (1 - g) + t[i + 1] * g)
    return F
def krr_vec(t, f, env=False, t0=None, t_lens=None, dlg=0.):
    """KRR's model vector. env: simulated surroundings in place of the counted neighbours, which keep what the law adds to them (t against t0, the same halos without law); t_lens: the lens term's own table (surroundings inside the balls; then the neighbours add nothing)"""
    q = FEET.index(f); F = F_of(t); Lz, Nn, Ho, P = L.K.parts(q, F_of(t_lens) if t_lens is not None else F, dlg=dlg, funh=F, funn=F)
    if t_lens is not None: return Lz + Ho
    if env: return Lz + Ho + L.SKI["mock"] + (L.nbf(F, dlg) - L.nbf(F_of(t0), dlg) if t0 is not None else 0.)
    return Lz + Nn + Ho + P
def krr(t, f, full=False, **k): m = krr_vec(t, f, **k); return (L.K.chi2(m), m) if full else L.K.chi2(m)
def krr33(t, f): F = F_of(t); r = np.maximum(N.RG, 1e-9) * 1e3; return N.krr(N.lens_vec(np.array([F(M, r) - N.lawM(M, r, A0_[f]) for M in N.LMB]), f, True))          # the same row through nwt33_lib, as BLW6 and PKW5 read it
def li(t, env=False, dlg=0., full=False): a, b = L.L.parts(F_of(t), dlg=dlg); m = a + b + (L.SLI["mock"] if env else 0.); return (L.L.chi2(m), L.L.level(m)[0], m) if full else L.L.chi2(m)
# ---- hot systems
def gas(M, R, sl): x = np.geomspace(.01, 1.6, 121) * R; return Matter(0., x, M * (x / R) ** sl)
def hot_halo(M, z, edge, cf, s): return make_halo(float(M) * s, z, edge, cf)
def xcop(f, o, edge="cut", cf=1., s=1., R=1., more=False, **k):
    v, w = [], []
    for p in N.XC:
        q = N.XS[p["name"]]; co, R2 = hot_halo(N.lump_hot(q["g5"]), q["z"], edge, cf, s); g = gas(p["M_b"], p["r_kpc"], 1.2); M, c, O = system(np.array([p["r_kpc"]]) * R, g, co, q["z"], f, o, R2=R2, more=True, **k); v.append(math.log10(p["M_obs"] / float(M[0]))); w.append(float((O["t2"] + O["p2"])[0] / (GK * M[0] / (p["r_kpc"] * R) ** 2)) if O else 0.)
    return (np.array(v), np.array(w)) if more else float(np.mean(v))
def groups(f, o, edge="cut", cf=1., s=1., r25=True, **k):
    memo = {}
    def one(q, st_):
        if (q["name"], st_) not in memo:
            st = st_ * N.T27.kvm(q["M5"]) * (1 if r25 else 1); sl = math.log(q["g5"] / q["g25"]) / math.log(q["R5"] / q["R25"]); g = gas(q["g5"], q["R5"], sl); g.p = st; co, R2 = hot_halo(N.lump_hot(q["g5"]), q["z"], edge, cf, s); memo[q["name"], st_] = float(system(np.array([q["R25"] if r25 else q["R5"]]), g, co, q["z"], f, o, R2=R2, **k)[0])
        return memo[q["name"], st_]
    B, w = N.T27.gline(lambda s=.75, low=0.: {q["name"]: math.log10((q["M25"] if r25 else q["M5"]) * (1 - low) / one(q, s)) for q in N.GRP}); return B["s 0.75"][0], B["s 0.75"][1], w
class Out:
    def __init__(s, name): s.n, s.o, s.bad = name, [], []
    def __call__(s, t=""): print(t, flush=True); s.o.append(str(t))
    def check(s, n, ok, m):
        s(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
        if not ok: s.bad.append(n)
    def end(s, res=None):
        s(f"\nchecks failed: {s.bad}"); t = "_MUTATE" if MUT else ""; open(os.path.join(HERE, s.n + t + ".out"), "w").write("\n".join(s.o) + "\n")
        if res is not None: json.dump(res, open(os.path.join(HERE, s.n + t + ".json"), "w"), indent=0, default=float)
        sys.exit(1 if s.bad else 0)
ok = lambda v, k: " ok" if v <= LINE[k] else ""
