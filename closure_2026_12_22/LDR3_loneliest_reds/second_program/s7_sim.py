"""Step 7: the simulated universe (UniverseMachine DR1, Bolshoi-Planck, z 0.186) chosen and measured as the real samples are.
usage: s7_sim.py reduce | dens | make variant
variant: n0, n1, n2 (0, 0.1, 0.2 dex extra noise), true (no noise at all: the simulation's own true star mass),
 vp0, vp2 (galaxies ranked by peak halo speed with 0 or 0.2 dex scatter, red ones drawn by star mass alone: another rule for stars and quenching),
 mixcol (its star masses, but red ones drawn at random at the same star mass), area3000, area3833
Star masses go to DESI's scale by equal number per volume (area 2,650 square degrees)."""
from sample import *
from scipy.spatial import cKDTree
import time
DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')])
SA, HH, BOX = .842842, .678, 250.
HZ = 100*HH*np.sqrt(.307/SA**3 + .693)      # km/s/Mpc
VOL = (BOX/HH)**3
MEAS = .804


def reduce():
    d = np.memmap(F_UM, DT, "r")
    o = []
    for i in range(0, len(d), 1000000):
        x = d[i:i + 1000000]
        x = np.array(x[((x["obs_sm"] > 10**8.) | (x["vmp"] > 100)) & ((x["flags"] & 16) == 0)])
        o.append(np.c_[x["pos"], np.log10(np.maximum(x["obs_sm"], 1.)), np.log10(np.maximum(x["sm"], 1.)), np.log10(np.maximum(x["obs_sfr"], 1e-9)), x["upid"] >= 0, x["lvmp"], np.log10(x["m"]/HH), x["r"]/HH*SA].astype("f4"))
    o = np.concatenate(o)
    np.save(os.path.join(CACHE, "um.npy"), o)
    print("kept", len(o), "of", len(d))


def dens():
    """DESI: galaxies per comoving Mpc^3 above a star mass, each mass inside the redshift to which it is complete"""
    P = Log("s7_dens")
    D = np.load(os.path.join(CACHE, "desi.npz"))
    q = np.load(os.path.join(CACHE, "depth.npz"))
    z, lm, meas = D["z"], D["lm"], D["meas"]
    # own look at the area: spots of 0.25 deg^2 holding at least one galaxy, and the density inside
    ra, de = D["ra"], D["de"]
    b = np.floor(de*2).astype(int)
    c = np.floor(ra*np.cos(np.radians((b + .5)/2))*2).astype(int)
    _, n = np.unique(b*100000 + c, return_counts=True)
    P("area check: spots of 0.25 sq deg with a galaxy %d (%.0f sq deg); all targets over the mean count of the fuller half: %.0f sq deg" % (len(n), len(n)*.25, len(ra)/np.median(n[n > np.median(n)*.5])*.25))
    t = np.r_[np.arange(8.6, 11.0, .1), np.arange(11.0, 12.05, .05)]
    zmax = np.array([max(min(np.interp(x, q["desi"][:, 1], q["zc"]), .16), .03) for x in t])
    nn = np.array([((z > .02) & (z < zm) & (lm > x) & meas).sum()/MEAS for x, zm in zip(t, zmax)])
    # the volume grows with mass: chain differential numbers
    v = 4*np.pi/3*(dcom(zmax)**3 - dcom(.02)**3)*2650./41252.96
    dn = np.array([((z > .02) & (z < zm) & (lm > a) & (lm <= b_) & meas).sum()/MEAS for a, b_, zm in zip(t[:-1], t[1:], zmax)])/v[:-1]
    top = nn[-1]/v[-1]
    cum = np.r_[np.cumsum(dn[::-1])[::-1] + top, top]
    for x in (8.6, 9.2, 9.6, 10., 10.4, 10.8, 11.2, 11.5, 11.8):
        i = np.abs(t - x).argmin()
        P("   above %.1f: %.3e per Mpc^3 (inside z %.3f)" % (t[i], cum[i], zmax[i]))
    np.savez(os.path.join(CACHE, "dens.npz"), t=t, n=cum)


def scale(s, area=2650.):
    """simulated number s (any ranking) -> DESI star mass"""
    q = np.load(os.path.join(CACHE, "dens.npz"))
    r = np.sort(s)[::-1]
    raw_ = np.interp(q["n"]*2650./area*VOL, np.arange(1, len(r) + 1), r)          # falls with n; t rises
    return np.where(s < raw_[0], q["t"][0] + (s - raw_[0]), np.where(s > raw_[-1], q["t"][-1] + (s - raw_[-1]), np.interp(s, raw_, q["t"])))


def make(var, iso=1.0, seed=11, name=None, only="BC"):
    P = Log("s7_" + (name or var))
    t0 = time.time()
    g = np.load(os.path.join(CACHE, "um.npy")).astype("f8")
    rng = np.random.default_rng(seed)
    obs, tru, sfr, vp = g[:, 6], g[:, 7], g[:, 8], g[:, 10]
    area = float(var[4:]) if var.startswith("area") else 2650.
    if var in ("n0", "mixcol") or var.startswith("area"):
        s = obs
    elif var == "true":
        s = tru
    elif var in ("n1", "n2"):
        s = obs + rng.normal(size=len(obs))*(.1 if var == "n1" else .2)
    elif var in ("vp0", "vp2"):
        s = scale(vp)
        if var == "vp2":          # 0.2 dex scatter in star mass at fixed peak speed, then ranked again
            s = s + rng.normal(size=len(s))*.2
    lm = scale(s, area)
    step = [np.median(lm[(np.abs(obs - x) < .05)] - x) for x in (10.0, 10.5, 11., 11.4)]
    red = sfr - obs < -11
    if var in ("vp0", "vp2", "mixcol"):             # colour drawn by star mass alone, with the share the simulation has at that star mass (its own masses on DESI's scale)
        l0 = scale(obs)
        e = np.arange(9., 12.3, .1)
        i0, i1 = np.digitize(l0, e), np.digitize(lm, e)
        sh = np.bincount(i0, red, len(e) + 1)/np.maximum(np.bincount(i0, minlength=len(e) + 1), 1)
        red = rng.random(len(lm)) < sh[i1]
    k = lm > (8.6 if only == "BC" else 7.9)
    g, lm, red = g[k], lm[k], red[k]
    P("%s: %d galaxies above 8.6 on DESI's scale; DESI less simulation at 10.0 10.5 11.0 11.4:" % (var, k.sum()), np.round(step, 2), "; red share at 10.4 10.8 11.2 11.6:", " ".join("%.2f" % red[np.abs(lm - x) < .1].mean() for x in (10.4, 10.8, 11.2, 11.6)))
    q = np.load(os.path.join(CACHE, "depth.npz"))
    pr = np.load(os.path.join(CACHE, "profile.npz"))
    out = {}
    for nm in only:
        sv = "sdss" if nm == "C" else "desi"
        hr = raw(sv)[0]
        rh = pick(nm, limit="p90", iso=iso)["hosts"]
        zr, mr = hr["z"][rh], hr["lm"][rh]
        o1 = np.argsort(mr)
        meas0 = MEAS if nm != "C" else .95
        td, cd = (pr["td"], pr["cd"]) if nm != "C" else (pr["ts"], pr["cs"])
        A = []
        off = 0
        for ax in range(3):
            o = [a for a in range(3) if a != ax]
            xy = np.mod(g[:, o], BOX)
            xz, vz = g[:, ax], g[:, 3 + ax]
            meas = rng.random(len(lm)) < meas0
            H = np.flatnonzero(red & (lm >= (10.3 if nm != "C" else 10.6)) & (lm < 11.8))
            # each simulated host takes the redshift of a real lone host among the 25 nearest in star mass
            j = np.clip(np.searchsorted(mr[o1], lm[H]) + rng.integers(-12, 13, len(H)), 0, len(mr) - 1)
            zt = zr[o1][j]
            da = dang(zt)
            lim = np.interp(zt, q["zc"], q[sv][:, 0]) + (0 if sv == "desi" else .08)
            T = cKDTree(xy, boxsize=BOX)
            Rmx = 1./SA*HH
            I, J = [], []
            for a in range(0, len(H), 4000):
                L = T.query_ball_point(xy[H[a:a + 4000]], Rmx)
                n = np.array([len(x) for x in L])
                i = np.repeat(np.arange(a, a + len(n)), n)
                j = np.concatenate([np.asarray(x, int) for x in L])
                dz = (xz[j] - xz[H[i]] + BOX/2) % BOX - BOX/2
                dv = vz[j] - vz[H[i]] + SA*HZ*dz/HH
                s_ = (j != H[i]) & (np.abs(dv) < 8000)
                I.append(i[s_])
                J.append(j[s_])
            I, J = np.concatenate(I), np.concatenate(J)
            d2 = (xy[J] - xy[H[I]] + BOX/2) % BOX - BOX/2
            R = np.hypot(d2[:, 0], d2[:, 1])*SA/HH*1e3
            dz = (xz[J] - xz[H[I]] + BOX/2) % BOX - BOX/2
            dv = vz[J] - vz[H[I]] + SA*HZ*dz/HH
            th = np.degrees(R/1e3/da[I])*3600
            c = cd[np.clip(np.searchsorted(td, th, "right") - 1, 0, len(cd) - 1)]
            ok = meas[J] & (rng.random(len(J)) < c)                      # close ones are measured less often
            dm = lm[J] - lm[H[I]]
            mx = np.full(len(H), -9.)
            w = ok & (np.abs(dv) < 1500) & (R > 3)
            np.maximum.at(mx, I[w], dm[w])
            lone = mx < -iso
            nz = .22*rng.normal(size=len(J))
            seen = ok & (lm[J] > lim[I] + nz)
            if nm in "DE":                                   # the new redshifts: up to 0.5 dex below the catalogue's limit, none above it
                seen = (lm[J] <= lim[I] + nz) & (lm[J] > lim[I] - .5 + nz)
            s_ = lone[I] & seen & (dm < -iso) & (R >= 30) & (R < 1000)
            A.append(np.c_[off + I[s_], R[s_], dv[s_], lm[H[I[s_]]], lm[J[s_]], zt[I[s_]]])
            out.setdefault("hosts_" + nm, []).append(np.c_[off + np.flatnonzero(lone), lm[H[lone]], zt[lone], g[H[lone], 11], g[H[lone], 9], H[lone]])
            off += len(H)
        A = np.concatenate(A)
        hh = np.concatenate(out["hosts_" + nm])
        out["pairs_" + nm], out["hosts_" + nm] = A, hh
        # weight of a simulated host: real number of lone hosts at its star mass over the simulated number
        e = np.arange(10.2, 11.85, .1)
        rat = np.histogram(mr, e)[0]/np.maximum(np.histogram(hh[:, 1], e)[0], 1)
        out["e_" + nm], out["rat_" + nm] = e, rat
        P("  %s: lone red hosts %d (by 0.3 dex from 10.3:" % (nm, len(hh)), np.histogram(hh[:, 1], [10.3, 10.6, 10.9, 11.2, 11.5, 11.8])[0].tolist(), "), satellites among them %.3f; pairs 30-300 kpc within 2000 km/s %d; real over simulated host numbers" % (hh[:, 4].mean(), ((A[:, 1] < 300) & (np.abs(A[:, 2]) < 2000)).sum()), np.round(rat, 2).tolist(), "median log halo mass at 10.75 11.0 11.2 11.4 11.65:", " ".join("%.2f" % np.median(hh[np.abs(hh[:, 1] - x) < .1, 3]) for x in (10.75, 11., 11.2, 11.4, 11.65)), "%.0f s" % (time.time() - t0))
    np.savez(os.path.join(CACHE, "sim_%s.npz" % (name or var)), **out)


if __name__ == "__main__":
    if sys.argv[1] == "reduce":
        reduce()
    elif sys.argv[1] == "dens":
        dens()
    else:
        v = sys.argv[2]
        if v[0] in "DE":                                     # samples D and E: Dn0, En0, Dn1, Ds0a ...
            make("n" + v[2], 1., 11 if v[1] == "n" else 100 + ord(v[3]), v, v[0])
        elif v == "iso7":
            make("n0", .7, name="iso7")
        elif v == "iso7n1":
            make("n1", .7, name="iso7n1")
        elif v[:2] in ("s0", "s1", "s2"):           # other draws of the noise and of what was measured: s0a, s1a ...
            make("n" + v[1], 1., 100 + ord(v[2]), v)
        else:
            make(v)
