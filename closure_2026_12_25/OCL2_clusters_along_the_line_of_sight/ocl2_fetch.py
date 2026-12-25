"""OCL2: Gaia DR4 line-of-sight speeds of cluster stars (inside the tidal radius, G below 16) from ESA's public archive. Anonymous, read only, two connections.
Prints counts only, never a speed. Star numbers are kept as text (19 digits do not survive as floats). python3 -B ocl2_fetch.py [batches to do]"""
import sys, os, glob, csv, io, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); OUT = os.path.join(ROOT, "_external_data", "ocl2", "raw"); os.makedirs(OUT, exist_ok=True); URL = "https://gea.esac.esa.int/tap-server/tap/sync"; NB = 400
ids = set()
for f in glob.glob(os.path.join(ROOT, "real_research/data/opencluster_hr24/members/*.tsv")):
    L = [l.rstrip("\n") for l in open(f) if not l.startswith("#") and l.strip()]; h = L[0].split("\t"); i, j, g = h.index("GaiaDR3"), h.index("inrj"), h.index("Gmag")
    for l in L[3:]:
        x = l.split("\t")
        if x[j].strip() == "1" and x[g].strip() and float(x[g]) < 16: s = x[i].strip(); assert s.isdigit() and len(s) > 10; ids.add(s)
ids = sorted(ids); B = [ids[k:k + NB] for k in range(0, len(ids), NB)]; print("stars asked for", len(ids), "batches", len(B))
COL = "n.dr3_source_id,n.source_id,n.angular_distance,n.magnitude_difference,g.radial_velocity,g.radial_velocity_error,g.radial_velocity_origin,g.rv_nb_transits,g.rv_expected_sig_to_noise,g.rv_renormalised_gof,g.rv_single_outlier_probability,g.rv_assumed_sb2,g.has_systemic_rv,g.rv_invalid_reason,g.grvs_mag,g.ruwe"
def one(k):
    f = os.path.join(OUT, f"b{k:03d}.csv")
    if os.path.exists(f): return "had"
    q = f"SELECT {COL} FROM gaiadr4.dr3_neighbourhood AS n JOIN gaiadr4.gaia_source AS g ON g.source_id = n.source_id WHERE n.dr3_source_id IN ({','.join(B[k])})"; d = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC="5000", QUERY=q)).encode()
    for t in range(3):
        try:
            r = urllib.request.urlopen(urllib.request.Request(URL, d, {"User-Agent": "research reader"}), timeout=100).read().decode()
            if r.startswith("dr3_source_id"): open(f + ".part", "w").write(r); os.rename(f + ".part", f); time.sleep(.5); return "got"
            err = r[:300]
        except Exception as e: err = str(e)[:200]
        time.sleep(5 * (t + 1))
    return "NO ANSWER " + err
todo = [k for k in range(len(B)) if not os.path.exists(os.path.join(OUT, f"b{k:03d}.csv"))]; todo = todo[:int(sys.argv[1])] if len(sys.argv) > 1 else todo; t0 = time.time()
with ThreadPoolExecutor(2) as p: R = list(p.map(one, todo))
bad = [x for x in R if x.startswith("NO")]; print("batches got", R.count("got"), "failed", len(bad), bad[:2], f"{time.time() - t0:.0f} s")
n = rv = 0; seen = set()
for f in glob.glob(os.path.join(OUT, "b*.csv")):
    for r in csv.DictReader(open(f)): n += 1; rv += r["radial_velocity"] not in ("", "null"); seen.add(r["dr3_source_id"])
print("rows", n, "different DR3 stars", len(seen), "rows with a DR4 speed", rv, "size on disk %.1f MB" % (sum(os.path.getsize(f) for f in glob.glob(os.path.join(OUT, "*.csv"))) / 1e6))
