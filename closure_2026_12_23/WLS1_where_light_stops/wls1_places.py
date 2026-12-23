"""WLS1, after the reading: the light round empty places that pass the same rule for alone as the lenses. Each lens lends its redshift, star mass and brightness to places 0.4 to 1.2 degrees away on usable sky with DESI targets about; a place is kept if it passes
 none | sight (no target of unknown redshift brighter than the lens within 300 kpc) | near (no measured galaxy with twice the lens's stars within 0.5 Mpc and 1500 km/s) | both (the full rule).
python3 -W ignore -B wls1_places.py kids|dec_ <rule> <part> <parts>. Prints counts only"""
import os, sys; from wls1_lib import *; sk, rule, p, n = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); T0 = time.time(); NPL = 24; LENS = sys.argv[5] if len(sys.argv) > 5 else "lone"      # lone: the frozen lenses; part1: alone by measured galaxies only
s = open(os.path.join(H, "..", "LSP1_light_against_spin", "lsp1_sums.py")).read(); a = s.index("if sk == \"kids\":"); b = s.index("def points():"); d = pd.read_pickle(SW + "/all.pkl"); I = np.flatnonzero((d[sk] & (d.lone if LENS == "lone" else np.load(SW + "/part1.npy"))).values)[p::n]; d = d.iloc[I]; z = d.z.values; ra, de = d.ra.values, d.de.values; SKY_ = {}; ns = dict(globals(), S=S, ra=ra); exec(s[a:b], ns); G, good, ra = ns["G"], ns["good"], ns["ra"]; LB = SH.ctypes.CDLL(os.path.join(W0.STORE, "wfi7_loop.so")); g = np.random.default_rng([21, p, sk == "kids", len(rule)])
c = W0.cat(); ms = (c["fl"] == 0) | (c["fl"] == -1); sp = np.flatnonzero(ms & (c["z"] > .02) & (c["z"] < .32)); un = np.flatnonzero(~ms); TA, TS, TU = (cKDTree(uv(c["ra"][k], c["de"][k])) for k in (np.arange(len(ms)), sp, un)); DA = DC(z) / (1 + z)
def pairs(T, u, r): v = T.query_ball_point(u, r); return np.repeat(np.arange(len(v)), [len(q) for q in v]), np.concatenate([np.array(q, int) for q in v]) if len(v) else np.zeros(0, int)
def passes(r, e, t):
    """which places of lenses t pass"""
    u = uv(r, e); ok = TA.query_ball_point(u, np.radians(.25), return_length=True) >= 20
    if rule in ("sight", "both"): i, j = pairs(TU, u, .3 / DA[t]); bad = c["ap"][un[j]] <= d.ap.values[t][i]; ok[i[bad]] = False
    if rule in ("near", "both"): i, j = pairs(TS, u, .5 / DA[t]); k = sp[j]; bad = (np.abs(C * (c["z"][k] - z[t][i]) / (1 + z[t][i])) < 1500) & (c["lm"][k] - d.lm.values[t][i] > .3); ok[i[bad]] = False
    return ok
R = 0.; tried = kept = miss = 0
for q in range(NPL):
    r, e, t = np.zeros(len(z)), np.zeros(len(z)), np.arange(len(z))
    for w in range(60):
        x, f = np.sqrt(g.uniform(.4 ** 2, 1.2 ** 2, len(t))), g.uniform(0, 2 * np.pi, len(t)); e[t] = de[t] + x * np.sin(f); r[t] = ra[t] + x * np.cos(f) / np.cos(np.radians(e[t])); o = good(r[t], e[t]); o[o] = passes(r[t[o]], e[t[o]], t[o]) if o.any() else o[o]; tried += len(t); kept += o.sum(); t = t[~o]
        if not len(t): break
    miss += len(t); e[t] = de[t] + 90. if len(t) else e[t]; R = R + np.array([SH.run(LB, y, r, e, z, .2) for y in G])
np.savez(os.path.join(SW, f"places_{rule}_{sk}_{p}_{n}{'' if LENS == 'lone' else '_part1'}.npz"), R=R, I=I); print(sk, rule, p, len(I), "lenses; places kept", round(kept / tried, 3), "not found", miss, round(time.time() - T0), "s", flush=True)
