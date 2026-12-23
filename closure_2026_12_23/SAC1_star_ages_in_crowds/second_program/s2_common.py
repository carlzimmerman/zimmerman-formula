"""SAC1 second program: paths, matching, cleaning, marks left over. No crowding is used here."""
import glob, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
EXT = os.path.join(ROOT, "_external_data"); OUT = os.path.join(EXT, "sac1b")
MARKS = ["dn", "hd", "rz", "rw"]

def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)]

def discs():
    g = pd.read_csv(f"{EXT}/sac1/given.csv")
    a = pd.read_csv(f"{EXT}/dtf1_desi_tf/sga.csv", usecols=["ra", "dec", "z_mag_sb26"]).iloc[g.k.values]
    assert np.abs(a.dec.values - g.dec.values).max() < 0.01
    z = np.where(a.z_mag_sb26.values > 0, a.z_mag_sb26.values, np.nan)
    g["rz"] = g.r0.values - (z - 1.211*g.ebv.values)
    f = np.where(g.w1 > 0, g.w1, np.nan)
    g["rw"] = g.r0.values - (22.5 - 2.5*np.log10(f) - 0.184*g.ebv.values)
    s = pd.concat([pd.read_csv(p, comment="#") for p in sorted(glob.glob(f"{EXT}/gsp2/sdss_ra*.csv"))], ignore_index=True)
    G, X = unit(g.ra.values, g.dec.values), unit(s.ra.values, s.dec.values)
    near = cKDTree(X).query_ball_point(G, 2*np.sin(np.radians(3/3600)/2))
    pick = np.full(len(g), -1); cz = 299792.458*s.z.values
    for i, n in enumerate(near):
        n = [j for j in n if abs(cz[j]-g.cz.values[i]) < 500]
        if n: pick[i] = min(n, key=lambda j: ((X[j]-G[i])**2).sum())
    ok = pick >= 0
    for c, o in [("dn", "d4000_n"), ("dne", "d4000_n_err"), ("hd", "lick_hd_a"), ("hde", "lick_hd_a_err"), ("sn", "sn_median")]:
        g[c] = np.where(ok, s[o].values[pick], np.nan)
    good = (g.dn.between(.8, 2.5) & (g.dne > 0) & (g.dne <= .05) & (g.hde > 0) & (g.hde < 3) & (g.sn >= 5)
            & np.isfinite(g.rz) & np.isfinite(g.rw))
    print("matched", ok.sum(), "kept with all four marks", good.sum())
    d = g[good].reset_index(drop=True)
    L = np.log10(d.D.values); L = L - L.mean(); c = d.gr.values - d.gr.mean()
    A = np.c_[np.ones(len(d)), c, c**2, c**3, L, L**2]
    for m in MARKS:                      # left over, a few passes, pulled in to 5 spreads
        v = d[m].values.copy(); keep = np.ones(len(d), bool)
        for _ in range(4):
            with np.errstate(all="ignore"): b = np.linalg.lstsq(A[keep], v[keep], rcond=None)[0]; r = v - A@b
            sp = 1.4826*np.median(np.abs(r[keep]-np.median(r[keep]))); keep = np.abs(r) < 5*sp
        d["l_"+m] = np.clip(r, -5*sp, 5*sp)
        print(f"  {m}: spread left over (robust) {sp:.4f}  plain {d['l_'+m].std():.4f}  pulled in {np.sum(~keep)}")
    return d

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    d = discs(); d.to_pickle(f"{OUT}/discs.pkl")
    print("median errors dn, hd, sn:", d.dne.median(), d.hde.median(), d.sn.median())
    print("lms, D medians", d.lms.median(), d.D.median(), "groups", d.like.nunique())
    print(d.groupby("set").size().to_dict()); print(d[["l_"+m for m in MARKS]].corr().round(2).to_string())
    print("gr pct", np.percentile(d.gr, [1, 16, 50, 84, 99]).round(3))
