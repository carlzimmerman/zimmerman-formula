"""OLR1 step 1: for each lens of a lane, empty places 0.4 to 1.2 degrees away on the sky that lane counted as usable, with at least 20 DESI targets within 0.25 degrees; a place is kept if it passes the lane's own rule on targets of unknown redshift with the lens's redshift and brightness (sight), or without any rule (none).
Then the lane's own loop sums the light round them. Prints counts only. python3 -W ignore -B olr1_places.py clf5|kwh2|lgl1 sight|none -> _external_data/olr1/places_<lane>_<rule>.npz (outside git), olr1_places_<lane>_<rule>.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled. Cold dark energy, never a particle."""
import os, sys, time; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
ME = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(ME)); EXT = os.path.join(REPO, "_external_data"); UP = os.path.join(REPO, "closure_2026_12_22"); OUTD = os.path.join(EXT, "olr1"); lane, rule = sys.argv[1:3]; sys.argv = ["x"]; T0 = time.time(); OUT = []
os.environ["WFI7_CAT"] = os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"); os.environ["WFI7_STORE"] = os.path.join(EXT, "kwh2" if lane == "kwh2" else "wfi7"); os.environ.setdefault("MGP1_SCRATCH", os.path.join(EXT, "ktp1", "sc")); os.environ.setdefault("WGH1_TREE", os.path.join(EXT, "kwh1", "tree", "closure_2026_12_22", "MGP1_many_galaxy_pairs"))
import numpy as np, ctypes; from scipy.spatial import cKDTree; from astropy.io import fits
def say(s): print(s, flush=True); OUT.append(s)
uv = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
# ---- the lane's lenses, its loop and its sky
if lane == "kwh2":
    sys.path[:0] = [os.path.join(UP, "WFI7_equal_mass_by_light"), os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock")]; import wfi7_shear as WS, wfi7_new as WN; from clf5_lib import ED, NR; WS.ED = WN.ED = ED; WS.NR = WN.NR = NR; WS.NT = 4; LIB = WS.lib(); L = np.load(os.path.join(EXT, "kwh2", "lenses.npz")); x, nf = WN.sources(float(open(os.path.join(EXT, "wfi7", "sign.txt")).read())); _, F, D0, A = WN.sky(x); say(f"{nf} blocks, {x.shape[1]:,} sources, usable sky {A:,.0f} square degrees"); Gs = WN.split(x); del x; ra, de, z, h = L["ra"], L["de"], L["z"], L["h"]; n = len(z); NP, SHAPE = 40, (2, 4, n, 5, NR)
    def good(r, d): i, j = np.floor((WN.con(r) - WN.R0) / .02).astype(int), np.floor((d - D0) / .02).astype(int); g = (i >= 0) & (i < F.shape[0]) & (j >= 0) & (j < F.shape[1]); o = np.zeros(len(r), bool); o[g] = F[i[g], j[g]]; return o
    loop = lambda r, d: {"": WN.allbins(LIB, Gs, WN.con(r), d, z)}
else:
    sys.path[:0] = [os.path.join(UP, "FSK1_crowding_on_fresh_sky")]; from fsk1_shear import run, legacy, DC, KG2SUN, W as WF; import fsk1_shear
    L = np.load(os.path.join(EXT, lane, "lenses.npz")); G_ = legacy(); LB = {k: ctypes.CDLL(os.path.join(WF, f"loop_{k}.so")) for k in ("0.2", "0.3")}
    if lane == "clf5": ra, de, z, h, NP = L["ra"], L["de"], L["z"], L["h"], 40
    else: m = L["lone"] & L["red"]; ra, de, z, h, NP = L["ra"][m], L["dec"][m], L["z"][m], L["h"][m], 60
    ED = fsk1_shear.ED; NR = len(ED) - 1; n = len(z); ch = DC(z); sky = np.load(os.path.join(WF, "sky.npz")); H = sky["FRESH"] | sky["OLD"]; U = np.unpackbits(sky["U"])[:np.prod(sky["Ushape"])].reshape(sky["Ushape"]).astype(bool); R0, D0, CC, cc = (float(sky[k]) for k in ("R0", "D0", "C", "c")); SETS = 2 if lane == "clf5" else 12; SHAPE = (SETS, n, 5, NR)
    def good(r, d): i, j = np.floor((r - R0) / CC).astype(int), np.floor((d - D0) / CC).astype(int); g = (i >= 0) & (i < H.shape[0]) & (j >= 0) & (j < H.shape[1]); o = np.zeros(len(r), bool); o[g] = H[i[g], j[g]] & U[((r[g] - R0) / cc).astype(int), ((d[g] - D0) / cc).astype(int)]; return o
    unit = np.r_[KG2SUN, KG2SUN, 1, 1, 1][:, None]; loop = lambda r, d: {k: run(B, G_, r, d, z, ch) * unit for k, B in LB.items()}
# ---- the catalogue the lens rule saw
c = np.load(os.path.join(EXT, "rbs1", "cat.npz")); ap, ms = c["ap"], c["meas"]; D = fits.open(os.path.join(EXT, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; ua = uv(np.array(D["RA"], float), np.array(D["DEC"], float)); al = ap[h]; un = np.flatnonzero(~ms & (ap <= al.max() + 1)); TA, TU = cKDTree(ua), cKDTree(ua[un])
_z = np.linspace(0, 1.2, 6001); _E = np.sqrt(.3 * (1 + _z) ** 3 + .7); DA = np.interp(z, _z, np.r_[0, np.cumsum(.5 * (1 / _E[1:] + 1 / _E[:-1]) * np.diff(_z))]) * 299792.458 / 70 / (1 + z)
def clear(u, t):
    """no target of unknown redshift down to one magnitude fainter than lens t within 300 kpc on the sky"""
    v = TU.query_ball_point(u, .3 / DA[t], workers=4); m = np.array([len(q) for q in v]); i = np.repeat(np.arange(len(t)), m); ok = np.ones(len(t), bool)
    if m.sum(): j = un[np.concatenate([np.array(q, int) for q in v])]; ok[i[ap[j] <= al[t[i]] + 1]] = False
    return ok
own = clear(ua[h], np.arange(n)); say(f"{lane}: {n:,} lenses; {own.mean():.4f} of them pass this copy of the rule at their own place")
rng = np.random.default_rng([2026, 1223, {"clf5": 1, "kwh2": 2, "lgl1": 3}[lane], rule == "sight"]); R, R3 = np.zeros(SHAPE), np.zeros(SHAPE) if lane != "kwh2" else None; tried = kept = miss = 0; short = np.zeros(n, bool); PL = np.zeros((NP, n, 2), "f4")
for q in range(NP):
    r, d, t = np.zeros(n), np.zeros(n), np.arange(n)
    for _ in range(800):
        a, f = np.sqrt(rng.uniform(.4 ** 2, 1.2 ** 2, len(t))), rng.uniform(0, 2 * np.pi, len(t)); d[t] = de[t] + a * np.sin(f); r[t] = ra[t] + a * np.cos(f) / np.cos(np.radians(d[t])); o = good(r[t], d[t]); k = t[o]
        if len(k):
            u = uv(r[k], d[k]); g = TA.query_ball_point(u, np.radians(.25), return_length=True, workers=4) >= 20
            if rule == "sight" and g.any(): g[g] = clear(u[g], k[g])
            o[o] = g
        tried += len(t); kept += o.sum(); t = t[~o]
        if not len(t): break
    miss += len(t); short[t] = True; d[t] = 89.; PL[q] = np.c_[r, d]; x = loop(r, d)      # a place not found is put where there are no sources: it adds nothing
    if lane == "kwh2": R[q % 2] += x[""]
    else: R[q % SHAPE[0]] += x["0.2"]; R3[q % SHAPE[0]] += x["0.3"]
    if q in (0, NP // 2): print(f"  place {q + 1} of {NP}, {time.time() - T0:.0f} s", flush=True)
say(f"rule {rule}: {NP} places per lens; {kept / tried:.3f} of tries kept (sky and rule); places not found {miss:,} of {NP * n:,}, lenses short of a place {short.sum():,} ({short.mean():.4f}); {time.time() - T0:.0f} s"); say("(d) " + ("PASS" if short.mean() <= .005 else "FAIL"))
np.savez(os.path.join(OUTD, f"places_{lane}_{rule}.npz"), R=R, PL=PL, **({} if R3 is None else dict(R3=R3))); say("OLR1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(ME, f"olr1_places_{lane}_{rule}.out"), "w").write("\n".join(OUT) + "\n")
