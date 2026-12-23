"""OLR1 step 4: the lanes on WFI7's wide lens lists (WFI7, WFI16, WFI17, WFI21), whose rule for lone galaxies is WFI2's: no DESI target of unknown redshift brighter than the lens within 300 kpc on the sky.
python3 -W ignore -B olr1_wide.py sums kids|new sight|none <part> <parts>  -> _external_data/olr1/wide/<sky>_<rule>_<part>.npz: sums round 60 empty places per lens (0.4 to 1.2 degrees off, on the sky the lane used, 20 DESI targets within 0.25 degrees)
... read -> olr1_wide_read.out: light and cross shear round the places by class, colour and ring; shift.npz = light (sight), and less light (none), which is what the lanes' random points missed
... stores -> copies of the lanes' stores (links) with the sums round those places in place of the old random ones, the lenses' sums untouched; and unchanged ones for check (a)
... rival -> with WFI7_STORE = one of those: the shape to 1 Mpc by WFI7's own program
Needs WFI7_STORE = WFI21's store, WFI7_CAT (_external_data/wfi21/env.sh). DECADE's sums use WFI21's distances. Information only; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled. Cold dark energy, never a particle."""
import os, sys, time; ME = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(ME)); sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "WFI21_decade_light_own_distances")); mode = sys.argv[1]; ARG = sys.argv[2:]; T0 = time.time()
from wfi21_lib import *; from scipy.spatial import cKDTree
OUTD = os.path.join(EXT, "olr1", "wide"); NPL = 60; OUT = []; CLN = ("light", "middle", "heavy")
def say(s): print(s, flush=True); OUT.append(s)
def shut(name): say("OLR1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(ME, name), "w").write("\n".join(OUT) + "\n")
if mode == "sums":
    nm, rule, part, parts = ARG[0], ARG[1], int(ARG[2]), int(ARG[3]); Z = np.load(os.path.join(STORE, f"lens_{nm}.npz")); ra, de, z = Z["ra"], Z["de"], Z["z"]; n = len(z); LB = SH.ctypes.CDLL(os.path.join(STORE, "wfi7_loop.so")); SH.NT = 1
    c = cat(); ms = (c["fl"] == 0) | (c["fl"] == -1); un = np.flatnonzero(~ms); ua = uv(c["ra"], c["de"]); TA, TU = cKDTree(ua), cKDTree(ua[un]); ap = c["ap"]; al = ap[Z["k"]]; DAz = DC(z) / (1 + z); assert np.abs(c["z"][Z["k"]] - z).max() < 1e-6
    if nm == "kids":
        S = np.load(os.path.join(EXT, "fsk1", "sky.npz")); m = S["FRESH"] | S["OLD"]; U = np.unpackbits(S["U"])[:np.prod(S["Ushape"])].reshape(S["Ushape"]).astype(bool); R0, D0, c_ = float(S["R0"]), float(S["D0"]), float(S["c"]); G = SH.kids()
        def good(r, d): i, j = np.floor((r - R0) / SH.CELL).astype(int), np.floor((d - D0) / SH.CELL).astype(int); g = (i >= 0) & (i < m.shape[0]) & (j >= 0) & (j < m.shape[1]); o = np.zeros(len(r), bool); o[g] = m[i[g], j[g]] & U[((r[g] - R0) / c_).astype(int), ((d[g] - D0) / c_).astype(int)]; return o
        loop = lambda r, d: SH.run(LB, G, r, d, z)
    else:
        M, F, D0, A = mask(); Gs = grids()
        def good(r, d): i, j = np.floor((N.con(r) - N.R0) / .02).astype(int), np.floor((d - D0) / .02).astype(int); g = (i >= 0) & (i < F.shape[0]) & (j >= 0) & (j < F.shape[1]); o = np.zeros(len(r), bool); o[g] = F[i[g], j[g]]; return o
        loop = lambda r, d: join(N.allbins(LB, Gs, N.con(r), d, z), z, ra)
    def clear(u, t):
        v = TU.query_ball_point(u, .3 / DAz[t], workers=2); k = np.array([len(q) for q in v]); i = np.repeat(np.arange(len(t)), k); ok = np.ones(len(t), bool)
        if k.sum(): j = un[np.concatenate([np.array(q, int) for q in v])]; ok[i[ap[j] <= al[t[i]]]] = False
        return ok
    own = clear(ua[Z["k"]], np.arange(n)); say(f"{nm}: {n:,} lenses; {own.mean():.4f} pass this copy of the rule at their own place"); rng = np.random.default_rng([2026, 1224, nm == "new", rule == "sight", part]); R = np.zeros((n, 5, NR)); short = np.zeros(n, bool); tried = kept = 0; rr = np.zeros((2, n, 5, NR))
    for q in range(part, NPL, parts):
        r, d, t = np.zeros(n), np.zeros(n), np.arange(n)
        for _ in range(800):
            a, f = np.sqrt(rng.uniform(.16, 1.44, len(t))), rng.uniform(0, 2 * np.pi, len(t)); d[t] = de[t] + a * np.sin(f); r[t] = (ra[t] + a * np.cos(f) / np.cos(np.radians(d[t]))) % 360; o = good(r[t], d[t]); k = t[o]
            if len(k):
                u = uv(r[k], d[k]); g = TA.query_ball_point(u, np.radians(.25), return_length=True, workers=2) >= 20
                if rule == "sight" and g.any(): g[g] = clear(u[g], k[g])
                o[o] = g
            tried += len(t); kept += o.sum(); t = t[~o]
            if not len(t): break
        short[t] = True; d[t] = 89.; rr[(q // parts) % 2] += loop(r, d)[:, :5]
    np.savez(os.path.join(OUTD, f"{nm}_{rule}_{part}.npz"), R=rr, short=short); print(f"{nm} {rule} part {part} of {parts}: {kept / tried:.3f} of tries kept, lenses short of a place {short.sum()} ({short.mean():.4f}); {time.time() - T0:.0f} s", flush=True)
if mode == "read":
    sys.argv = ["x", "x", "x"]; import wfi7_grade as G7, glob; D = {}; bad = 0
    for nm in ("kids", "new"):
        s = G7.Sky(nm); L = {}
        for rule in ("sight", "none"):
            f = [np.load(p) for p in sorted(glob.glob(os.path.join(OUTD, f"{nm}_{rule}_*.npz")))]; R = sum(x["R"] for x in f); sh = np.any([x["short"] for x in f], 0); say(f"{nm} {rule}: {len(f)} parts, lenses short of a place {sh.sum()} ({sh.mean():.4f}) -> (d) {'PASS' if sh.mean() <= .005 else 'FAIL'}"); R = R.sum(0)
            for i in range(NC):
                for col in ("all", "red", "blue"):
                    k = np.flatnonzero((s.kl == i) & (True if col == "all" else s.red == (col == "red"))); W = R[k, 2]; e = lambda q, w: (w @ (R[k, q] * s.c[k, None])) / (w @ W); one = np.ones(len(k)); J = np.array([(s.pt[k] != p).astype(float) for p in range(20)]); v = [e(q, one) for q in (0, 1)]; er = [np.sqrt(19 / 20 * ((a - a.mean(0)) ** 2).sum(0)) for a in (np.array([e(q, w) for w in J]) for q in (0, 1))]; old = (s.R[k, 0] * s.c[k, None]).sum(0) / s.R[k, 2].sum(0); L[rule, i, col] = v[0], er[0], old, v[1], er[1]
                    if col == "all": say(f"  {nm} {rule} {CLN[i]:6s}: light {' '.join(f'{a:+.2f}+-{b:.2f}' for a, b in zip(v[0], er[0]))}; old random points {' '.join(f'{a:+.2f}' for a in old)}; cross chi-square {((v[1] / er[1]) ** 2).sum():.1f} for {NR}")
        x = np.concatenate([(L["none", i, "all"][0] - L["none", i, "all"][2]) / np.maximum(L["none", i, "all"][1], 1e-9) for i in range(NC)]); say(f"  {nm}, plain places less the old random points, over the places' own error: largest {np.abs(x).max():.1f} of {len(x)} rings")
        D[nm] = np.array([[L["sight", i, col][0] - L["none", i, col][0] for col in ("all", "red", "blue")] for i in range(NC)]); D[nm + "_l"] = np.array([[L["sight", i, col][0] for col in ("all", "red", "blue")] for i in range(NC)]); D[nm + "_e"] = np.array([L["sight", i, "all"][1] for i in range(NC)])
        for i in range(NC): say(f"  {nm} {CLN[i]:6s}: light the old way of taking off random points missed: " + " ".join(f"{a:+.2f}" for a in D[nm][i, 0]) + " Msun/pc^2 by ring to 1 Mpc")
    np.savez(os.path.join(OUTD, "shift.npz"), **D); shut("olr1_wide_read.out")
if mode == "stores":
    D = np.load(os.path.join(OUTD, "shift.npz")); import glob
    for lane in ("wfi7", "wfi21"):
        src = os.path.join(EXT, "wfi7") if lane == "wfi7" else os.path.join(EXT, "wfi21", "store")
        for how in ("old", "new"):
            dst = os.path.join(OUTD, f"st_{lane}_{how}"); os.makedirs(os.path.join(dst, "out"), exist_ok=True)
            for f in os.listdir(src):
                p, q = os.path.join(src, f), os.path.join(dst, f)
                if os.path.isdir(p) or f.startswith(("part_", "bins_")) or (how == "new" and f.startswith("sums_")): continue
                if not os.path.lexists(q): os.symlink(os.path.realpath(p), q)
        for nm in ("kids", "new"):
            Z = np.load(os.path.join(src, f"lens_{nm}.npz")); F = dict(np.load(os.path.join(src, f"sums_{nm}.npz"))); V = np.load(os.path.join(EXT, "lvm1", "light.npz")) if nm == "kids" else np.load(os.path.join(src, "cal_new.npz")); c = np.interp(Z["z"], V["GR"], V["cal"])
            if nm == "kids" or lane == "wfi21": F["R2"] = sum(np.load(p)["R"] for p in sorted(glob.glob(os.path.join(OUTD, f"{nm}_sight_*.npz")))); how = "the sums round the places that pass the rule stand in for the old ones"      # same lenses: exact
            else: F["R2"] = F["R2"].copy(); F["R2"][:, :, 0] = D[nm + "_l"][Z["kl"], np.where(Z["red"], 1, 2)][None] * F["R2"][:, :, 2] / c[None, :, None]; how = "WFI7's shorter list on DECADE: the light of the places by class and colour (from WFI21's list) in place of the old random light"
            np.savez(os.path.join(OUTD, f"st_{lane}_new", f"sums_{nm}.npz"), **F); print(lane, nm, how, round(time.time() - T0), "s", flush=True)
if mode == "rival":                # WFI7's and WFI21's shape to 1 Mpc, their program as it stands, written into the store's own folder
    sys.argv = ["wfi7_rival.py", "x", "x"]; assert "olr1" in WORK; load("wfi7_rival.py", stop="# 3. DECADE's near")
