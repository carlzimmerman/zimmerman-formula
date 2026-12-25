"""OCL3: star clusters again, with Gaia DR4 motions (catalogue CCATS 26.1, zenodo 25562149; _external_data/ocl3). Tools of OCL1 (gravity, bulk motion, star-by-star fit) are used unchanged; new here: the data, the match to the old masses, doubles seen over 66 months.
load(motions=False) never opens a motion or a line-of-sight speed: made-up clusters and counts use only that."""
import os, sys, json, numpy as np, pyarrow.parquet as pq
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path.insert(0, os.path.join(HERE, "..", "OCL1_do_star_clusters_follow_the_galaxy_law"))
import ocl1_lib as L1
from ocl1_lib import table, spread, across, like, marg, best, Many, shape, doubles, tables, A0, K, WIN
BIG = os.path.join(ROOT, "_external_data", "ocl3"); PLO = 5 * 66 / 34          # shortest period (years) that still looks steady: 5 for 34 months, longer in step
FIT = dict(D=1400., m1=1.1, plo=PLO); OTHER = dict(D=1400., seed=77, share=.5, med=4.8, wid=2.3, steep=4., m1=.9, plo=PLO)
norm = lambda s: str(s).strip().replace(" ", "_").lower()
def load(motions=False):
    """clusters matched to Hunt and Reffert 2024 (mass, tidal radius, half-star radius from there); their usable stars"""
    c = pq.read_table(os.path.join(BIG, "clusters.parquet"), columns=["name", "id", "type", "ra", "dec", "l", "b", "distance_50", "split_cluster", "merged_cluster", "n_stars"]).to_pandas(); T = table(); ix = {norm(n): i for i, n in enumerate(T["Name"])}
    c["o"] = [ix.get(norm(n), -1) for n in c.name]; n0 = len(c); c = c[(c.o >= 0) & (c.type == "o") & ~c.split_cluster & ~c.merged_cluster].copy(); o = c.o.values
    for a, b in (("M", "MassJ"), ("R", "r50Jpc"), ("RJ", "rJpc"), ("NJ", "NJ"), ("age", "logAge50"), ("Dold", "dist50"), ("gl", "GLON"), ("gb", "GLAT")): c[a] = T[b][o]
    c["old"] = T["Type"][o]; dl = (c.l - c.gl + 180) % 360 - 180; sep = np.radians(np.hypot(dl * np.cos(np.radians(c.b)), c.b - c.gb)) * c.distance_50
    c = c[(c.old == "o") & (c.M > 0) & (c.R > 0) & (c.RJ > 0) & (sep < c.RJ) & (abs(np.log(c.distance_50 / c.Dold)) < .2)].copy(); seen = set(np.unique(np.load(os.path.join(ROOT, "_external_data", "ocl1", "members.npz"))["c"]).astype(int)); c["seen"] = c.o.isin(seen)
    cols = ["source_id", "id", "ra", "dec", "probability", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "ruwe", "phot_g_mean_mag", "astrometry_origin", "unreliable_astrometry"] + (["pmra", "pmdec"] if motions else [])
    m = pq.read_table(os.path.join(BIG, "members.parquet"), columns=cols, filters=[("id", "in", [int(i) for i in c.id])]).to_pandas(); m = m.merge(c[["id", "ra", "dec", "distance_50", "RJ"]].rename(columns=dict(ra="ra0", dec="dec0")), on="id")
    r = lambda x: np.radians(x); cs = np.sin(r(m.dec)) * np.sin(r(m.dec0)) + np.cos(r(m.dec)) * np.cos(r(m.dec0)) * np.cos(r(m.ra - m.ra0)); m["rho"] = np.arccos(np.clip(cs, -1, 1)) * m.distance_50; m["e"] = K * m.distance_50 / 1e3 * np.hypot(m.pmra_error, m.pmdec_error) / 2 ** .5
    return c.reset_index(drop=True), m
def pick(c, m, emax=.15, need=20, ruwe=1.4, dmax=2000., prob=0., more=None):
    k = (m.rho < m.RJ) & (m.astrometry_origin == "all_source_astrometry") & (m.unreliable_astrometry == False) & (m.ruwe < ruwe) & (m.e < emax) & (m.distance_50 < dmax) & (m.probability >= prob)
    if more is not None: k &= more
    s = m[k]; n = s.groupby("id").size(); return s[s.id.isin(n[n >= need].index)], c[c.id.isin(n[n >= need].index)].reset_index(drop=True)
