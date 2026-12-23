"""CNL1 blind, step 2: pairs round the lone hosts of UniverseMachine, seen at the sky's redshifts and depths. Hosts: sim_2720 (WFI7's lone rule, three lines of sight). Companions: own abundance matching.
Each simulated host takes the redshift of a sky host of its class and star mass (one of the 40 nearest), three draws; the depth L(z), the measured share 0.804 and the split into arms follow.
python3 -W ignore -B blind_simpairs.py -> _external_data/cnl1/blind/sim_<class>.npz, blind_simpairs.out"""
from blind_lib import *; import wfi7_lib as w
DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')])
OUT = []
def P(s): print(s, flush=True); OUT.append(s)
BOX, SA = 250., .842842; KP = 1e3 * SA / .7; VH = 100 * np.sqrt(.307 / SA ** 3 + .693) * SA; MEAS, NDR, AREA = .804, 3, 2720.; rng = np.random.default_rng(20261222)
q = os.path.join(TMP, "um8.npz")
if not os.path.exists(q):
    d = np.memmap(os.path.join(EXT, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), DT, "r"); L = []
    for i in range(0, len(d), 1000000): x = np.array(d[i:i + 1000000]); x = x[((x['flags'] & 16) == 0) & (x['obs_sm'] > 3e7)]; L.append(x[["id", "upid", "pos", "obs_sm", "m"]].copy())
    x = np.concatenate(L); np.savez(q, id=x["id"], upid=x["upid"], pos=x["pos"], sm=x["obs_sm"], m=x["m"] / .7)
g = dict(np.load(q)); x = np.log10(g["sm"].astype(float)); P(f"simulated galaxies above log star mass 7.5: {len(x):,}; satellites {(g['upid'] != -1).mean():.3f}")
# ---- star masses: rank in the box against DESI's number per volume (1/Vmax over z 0.03 to 0.17, measured galaxies / 0.804)
c = w.cat(); Z = np.load(os.path.join(TMP, "pairs.npz")); p = Z["p"]; ms = ((c["fl"] == 0) | (c["fl"] == -1)) & (c["z"] > .03) & (c["z"] < .17); lm, z = c["lm"][ms], c["z"][ms]; zg = np.linspace(.03, .17, 400); zmax = np.interp(lm - .15, depth(p, zg), zg, left=0.); k = z < zmax; vol = lambda a: 4 * np.pi / 3 * dc(a) ** 3 * AREA / 41252.96; wt = 1 / (vol(zmax[k]) - vol(.03)) / MEAS
e = np.arange(8., 12.01, .05); H = np.histogram(lm[k], e, weights=wt)[0]; cum = np.cumsum(H[::-1])[::-1] * (BOX / .7) ** 3; a = np.sort(x)[::-1]; ok = cum > 3; xs = np.interp(cum[ok], np.arange(1, len(a) + 1), a); es = e[:-1][ok]
def scale(y): return np.where(y > xs[-1], es[-1] + y - xs[-1], np.interp(y, xs, es, left=-9.))
ld = scale(x); P("simulated star mass that stands for DESI's: " + " ".join(f"{b:.1f}->{v:.2f}" for b, v in list(zip(es, xs))[::6]))
R0 = np.load(os.path.join(EXT, "wfi7", "um.pkl"), allow_pickle=True)[0]["id"]; S = np.load(os.path.join(EXT, "wfi7", "sim_2720.npz")); o = np.argsort(g["id"]); pos = g["pos"].astype(float)
hall = np.load(os.path.join(EXT, "cnl1", "hosts_all.npz")); hz, hl = hall["z"], hall["lm"]; kz = (hz > .03) & (hz < .17); hz, hl = hz[kz], hl[kz]
for cl in (2, 1):
    lo, hi = CLASS[cl]; kk = (hl >= lo) & (hl < hi); so = np.argsort(hl[kk]); sl, sz = hl[kk][so], hz[kk][so]; acc = {n: [] for n in ("i", "R", "v", "r3", "lm", "bound", "meas")}; ho = {n: [] for n in ("lm", "z", "lim", "far", "M", "sat", "row", "ax")}; base = 0
    for ax in range(3):
        key = f"{cl - 0}{ax}"; ids = R0[S[key + "_id"]]; row = o[np.searchsorted(g["id"], ids, sorter=o)]; assert (g["id"][row] == ids).all(); hlm = S[key + "_lm"]; 
        if ax == 0: P(f"class {cl}: hosts' star mass by this matching less WFI7's: {np.median(ld[row] - hlm):+.3f}")
        oo = [t for t in range(3) if t != ax]; X = pos[:, oo] % BOX; s = pos[:, ax]; vv = pos[:, 3 + ax]; use = np.flatnonzero(ld > 7.6); T = cKDTree(X[use], boxsize=BOX)
        nb = T.query_ball_point(X[row], .5e3 / KP, workers=1); n = np.array([len(t) for t in nb]); I = np.repeat(np.arange(len(n)), n); J = use[np.concatenate([np.array(t, int) for t in nb])]
        dl = s[J] - s[row][I]; dl -= BOX * np.round(dl / BOX); V = dl * VH + vv[J] - vv[row][I]; dx = X[J] - X[row][I]; dx -= BOX * np.round(dx / BOX); R = np.sqrt((dx ** 2).sum(1)) * KP; f = (np.abs(V) < 7600) & (R > 30) & (J != row[I]) & (ld[J] <= hlm[I] - .15); I, J, V, R, dl = I[f], J[f], V[f], R[f], dl[f]; r3 = np.hypot(R, dl * KP); bound = g["upid"][J] == ids[I]
        for t in range(NDR):
            j0 = np.clip(np.searchsorted(sl, hlm) + rng.integers(-20, 21, len(hlm)), 0, len(sl) - 1); zz = sz[j0]; lim = depth(p, zz); f = ld[J] > lim[I] - .35; me = rng.random(len(x)) < MEAS
            for nm, y in dict(i=I[f] + base, R=R[f], v=V[f], r3=r3[f], lm=ld[J[f]], bound=bound[f], meas=me[J[f]]).items(): acc[nm].append(y)
            for nm, y in dict(lm=hlm, z=zz, lim=lim, far=(zz > .16) | (lim > hlm - 1), M=S[key + "_M"], sat=S[key + "_sat"], row=row, ax=np.full(len(row), ax)).items(): ho[nm].append(y)
            base += len(row)
    A = {n: np.concatenate(y) for n, y in acc.items()}; Ho = {n: np.concatenate(y) for n, y in ho.items()}; cnt = A["meas"] & (A["lm"] > Ho["lim"][A["i"]]) & (A["R"] < 300) & (np.abs(A["v"]) < 1000); N = np.bincount(A["i"][cnt], minlength=base); r = rung(N); k0 = (r > 0) | Ho["far"]
    P(f"class {cl}: simulated hosts (draws counted) {base:,}; by rung " + " ".join(f"{RUNG[a]}: {((r == a) & k0).sum()} (z {np.median(Ho['z'][(r == a) & k0]):.3f}, log halo mass {np.log10(Ho['M'][(r == a) & k0].mean()):.2f}, satellites {Ho['sat'][(r == a) & k0].mean():.2f})" for a in range(NR)))
    np.savez(os.path.join(TMP, f"sim_{cl}.npz"), N=N, cnt=cnt, **{"p_" + n: y for n, y in A.items()}, **{"h_" + n: y for n, y in Ho.items()})
open(os.path.join(HERE, "blind_simpairs.out"), "w").write("\n".join(OUT) + "\n")
