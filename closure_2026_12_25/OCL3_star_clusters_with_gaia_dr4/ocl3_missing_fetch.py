"""OCL3 check: Gaia DR4 stars around 150 fresh small clusters, ESA's public archive, anonymous, two connections. Prints counts only. No line-of-sight speed is asked for."""
import sys, time, urllib.parse, urllib.request; from concurrent.futures import ThreadPoolExecutor; from ocl3_lib import *
OD = os.path.join(BIG, "missing"); os.makedirs(OD, exist_ok=True); URL = "https://gea.esac.esa.int/tap-server/tap/sync"
def sample():
    c, m = load(motions=True); s, U = pick(c, m); U = U[~U.seen & (U.NJ <= 250)]; U = U.sample(150, random_state=11).sort_values("id"); return U, s[s.id.isin(U.id)]
if __name__ == "__main__":
    U, s = sample(); G = dict(tuple(s.groupby("id"))); p = pq.read_table(os.path.join(BIG, "clusters.parquet"), columns=["id", "parallax"]).to_pandas().set_index("id").parallax
    def one(r):
        f = os.path.join(OD, f"{r.id}.csv")
        if os.path.exists(f): return "had"
        q = G[r.id]; a, d, w = q.pmra.median(), q.pmdec.median(), 5.2 / (K * r.distance_50 / 1e3); rad = np.degrees(2.5 * r.RJ / r.distance_50)
        Q = f"SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,ruwe,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE CONTAINS(POINT(ra,dec),CIRCLE({r.ra:.6f},{r.dec:.6f},{rad:.5f}))=1 AND phot_g_mean_mag<{q.phot_g_mean_mag.max():.3f} AND ruwe<1.4 AND pmra BETWEEN {a - w:.4f} AND {a + w:.4f} AND pmdec BETWEEN {d - w:.4f} AND {d + w:.4f} AND ABS(parallax-({p[r.id]:.5f}))<3*SQRT(parallax_error*parallax_error+0.0009)"
        for k in range(3):
            try:
                b = urllib.request.urlopen(URL, urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q)).encode(), timeout=50).read()
                if not b.startswith(b"source_id"): raise ValueError(b[:200])
                open(f + ".part", "wb").write(b); os.replace(f + ".part", f); return "ok"
            except Exception as e: err = repr(e)[:160] + (e.read()[:300].decode(errors="replace") if hasattr(e, "read") else ""); time.sleep(3)
        return "failed " + err
    n = int(sys.argv[1]); t = time.time(); R = [r for r in U.itertuples() if not os.path.exists(os.path.join(OD, f"{r.id}.csv"))][:n]
    with ThreadPoolExecutor(2) as ex: o = list(ex.map(one, R))
    print("asked", len(R), "ok", o.count("ok"), "had in all", len([f for f in os.listdir(OD) if f.endswith(".csv")]), "of 150;", f"{time.time() - t:.0f} s", [x for x in o if x.startswith("failed")][:2])
