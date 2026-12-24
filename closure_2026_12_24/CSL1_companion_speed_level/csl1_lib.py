"""CSL1 library: how a true level of the companions' speeds comes out of CGS1's reading, on simulated skies.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
ME = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(ME), "CGS1_companions_by_gas_share"))
from cgs1 import *
import cgs1_simba as SB
STORE = os.path.join(E_, "csl1"); KER = kernel(); END2 = "CSL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
RB = np.array([30., 80, 115, 150, 190, 230, 265, 300]); MBB = np.arange(9.7, 11.31, .2)
step_of = lambda mb: np.clip(((mb - 9.7) / .4).astype(int), 0, 3)
def jeans(V2, g=2.2, rmax=1000.):
    """square of the one-way speed spread at 3-D radius RR, for companions spread as r^-g, orbits alike in all directions"""
    d = math.log(RR[1] / RR[0]); w = np.where(RR < rmax, RR ** -g, 0); s = np.cumsum((V2 * w * d)[:, ::-1], 1)[:, ::-1]; return s * RR ** g
def at(T, h, r): u = np.log(np.maximum(r, RR[0]) / RR[0]) / math.log(RR[1] / RR[0]); j = np.clip(u.astype(int), 0, len(RR) - 2); f = np.clip(u - j, 0, 1); return (1 - f) * T[h, j] + f * T[h, j + 1]
def sim(name, seed=5):
    """a simulated box: places in physical kpc, speeds, stars, hydrogen (drawn from the sky's own middle gas share where the file has none), halo"""
    if name == "Simba": z = SB.load(); return dict(pos=np.mod(z["pos"] * SB.A, SB.BOX * SB.A), vel=z["vel"].astype(float), ms=z["ms"], mg=z["hi"] + HE, gas=z["hi"] > 9.2, cen=z["cen"] == 1, m200=z["m200"], halo=z["halo"], L=SB.BOX * SB.A, Hz=SB.Hz)
    if name == "EAGLE":
        d = np.load(os.path.join(E_, "tng1", "RefL0100N1504_26.npy")); h, a = .6777, 1 / 1.1827; L = 67770. / h * a; g = lambda n: d[n].astype(float); rg = np.random.default_rng(seed); ms = L10(np.maximum(g("Subhalo_MassType_Star") * 1e10 / h, 1)); mg = ms + MID_OF(ms) + .25 * rg.normal(size=len(ms)); return dict(pos=np.mod(np.stack([g("Subhalo_CentreOfPotential_" + c) for c in "xyz"], 1) / h * a, L), vel=np.stack([g("Subhalo_Velocity_" + c) for c in "xyz"], 1), ms=ms, mg=mg, gas=np.ones(len(ms), bool), cen=d["Subhalo_SubGroupNumber"] == 0, m200=L10(np.maximum(g("FoF_Group_M_Crit200") * 1e10 / h, 1)), halo=d["Subhalo_GroupNumber"], L=L, Hz=67.77 * math.sqrt(.307 / a ** 3 + .693) / 1e3)
    f = dict(TNG300="TNG300-1_99", TNG100="TNG100-1_99")[name]; d = np.load(os.path.join(E_, "tng1", f + ".npy")); d = d[d["Subhalo_Flag"]]; h = .6774; L = dict(TNG300=205000., TNG100=75000.)[name] / h; g = lambda n: d[n].astype(float)
    ms = L10(np.maximum(g("Subhalo_MassInRadType_stars") * 1e10 / h, 1)); rg = np.random.default_rng(seed); mg = ms + MID_OF(ms) + .25 * rg.normal(size=len(ms))
    return dict(pos=np.mod(np.stack([g("Subhalo_Pos_" + c) for c in "xyz"], 1) / h, L), vel=np.stack([g("Subhalo_Vel_" + c) for c in "xyz"], 1), ms=ms, mg=mg, gas=np.ones(len(ms), bool), cen=d["Subhalo_id"] == d["Group_FirstSub"], m200=L10(np.maximum(g("Group_M_Crit200") * 1e10 / h, 1)), halo=d["Subhalo_GrNr"], L=L, Hz=67.74 / 1e3)
def view(z, axes=(0, 1, 2), limit=8.8, iso=500., small=.5, thin=1., seed=1):
    """hosts and companions seen along the box's axes; every pair out to 3,000 km/s so that planted speeds may move in or out of the window"""
    rg = np.random.default_rng(seed); pos, vel, ms, mg, L = (z[k] for k in ("pos", "vel", "ms", "mg", "L")); mb = L10(10 ** ms + 10 ** mg); hs = z["gas"] & (mb >= 9.7) & (mb < 11.3) & (rg.random(len(ms)) < thin); h = np.flatnonzero(hs); keep = np.flatnonzero(ms > min(limit, 8.8)); o = []
    for a in axes:
        b = [k for k in range(3) if k != a]; t = cKDTree(pos[keep][:, b], boxsize=L); nb = t.query_ball_point(pos[h][:, b], max(iso, 300.)); c = np.array([len(q) for q in nb]); i = np.repeat(np.arange(len(h)), c); j = keep[np.concatenate([np.array(q, int) for q in nb])]; k = j != h[i]; i, j = i[k], j[k]
        w = lambda d: d - L * np.round(d / L); da = w(pos[j, a] - pos[h[i], a]); dv = vel[j, a] - vel[h[i], a] + z["Hz"] * da; k = abs(dv) < 3000; i, j, da, dv = i[k], j[k], da[k], dv[k]; d = w(pos[j][:, b] - pos[h[i]][:, b]); Rp = np.hypot(*d.T); big = (abs(dv) < 1000) & (ms[j] > mb[h[i]] - small) & (Rp < iso); lone = np.ones(len(h), bool); lone[i[big]] = False
        c = lone[i] & (Rp >= 30) & (Rp < 300) & (ms[j] > limit); o.append((h[i[c]], j[c], Rp[c], dv[c], np.sqrt(Rp[c] ** 2 + da[c] ** 2)))
    hh, j, R, dv, r3 = (np.concatenate([q[k] for q in o]) for k in range(5)); u, i = np.unique(hh, return_inverse=True); ms_, mg_ = ms[u], mg[u]; M = 10 ** ms_ + 10 ** mg_; V = dict(u=u, i=i, j=j, R=R, dv=dv, r3=r3, ms=ms_, mg=mg_, mb=L10(M), cen=z["cen"][u], same=z["halo"][j] == z["halo"][u[i]], m200=z["m200"][u])
    V["real"] = nfw(10 ** np.clip(V["m200"], 9, 15.5)) + G * M[:, None] / RR; V["r200"] = (10 ** V["m200"] * 3 / (800 * math.pi * recipes()["RHOC"])) ** (1 / 3); V["law"] = v2("law", ms_, mg_); V["s0"] = sigma(V["law"], i, R, KER); return V
BOUND = dict(near=lambda V: V["r3"] < 600, halo=lambda V: V["same"], r200=lambda V: V["r3"] < V["r200"][V["i"]])
def planted(V, model=None, f=1., bound="halo", jeansy=True, rest=0., sat=True):
    """the pairs' speeds when the bound companions of central hosts obey 'model' (V^2 table, None: the simulation's own) times f. rest: how much of the change (in log) strangers within 2 Mpc share"""
    i = V["i"]; b = BOUND[bound](V) & V["cen"][i]
    if model is None: q = np.full(len(i), float(f))
    else: T = lambda x: jeans(x) if jeansy else x; q = f * np.sqrt(at(T(model), i, np.minimum(V["r3"], 900)) / at(T(V["real"]), i, np.minimum(V["r3"], 900)))
    g = np.where(b, q, np.where((V["r3"] < 2000) & V["cen"][i], q ** rest, 1.)); return V["dv"] * g, b
def weights(V, k, target):
    """companions weighed to the sky's own numbers by host mass (0.2 dex) and distance from the host"""
    a = np.clip(np.digitize(V["mb"][V["i"]], MBB) - 1, 0, 7); c = np.clip(np.digitize(V["R"], RB) - 1, 0, 6); n = np.zeros((8, 7)); np.add.at(n, (a[k], c[k]), 1); return (target / np.maximum(n, 1))[a, c] * k.sum() / target.sum()
def readlevel(V, dv, target, ev=25., noise=25., seed=3, sat=True, boot=0):
    """log10 of read speed over the law's own in the four mass steps, by CGS1's fit"""
    rg = np.random.default_rng(seed); dv = dv + noise * rg.normal(size=len(dv)); k = (abs(dv) < 1000) & (np.ones(len(dv), bool) if sat else V["cen"][V["i"]]); w = weights(V, k, target); st = step_of(V["mb"][V["i"]]); ring = np.digitize(V["R"], RINGS); o = []
    for n in range(4): q = k & (st == n); o.append(fitx(dv[q], V["s0"][q], np.ones((q.sum(), 1)), ring[q], 1000., w=w[q], ev=ev)[0] if q.sum() > 150 else np.nan)
    if not boot: return np.array(o)
    B = []
    for _ in range(boot): h = np.bincount(rg.integers(0, len(V["u"]), len(V["u"])), minlength=len(V["u"]))[V["i"]] + 1e-9; B.append([fitx(dv[q], V["s0"][q], np.ones((q.sum(), 1)), ring[q], 1000., w=(w * h)[q], ev=ev)[0] if q.sum() > 150 else np.nan for q in (k & (st == n) for n in range(4))])
    return np.array(o), np.std(B, 0)
def target_of(s): a = np.clip(np.digitize(s.mb, MBB) - 1, 0, 7); c = np.clip(np.digitize(s.R, RB) - 1, 0, 6); n = np.zeros((8, 7)); np.add.at(n, (a, c), 1); return n
