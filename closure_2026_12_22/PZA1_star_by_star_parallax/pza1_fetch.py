"""PZA1: Gaia DR4 parallax and tentative_parallax_bias of the registered pairs' stars. Anonymous. Usage: python3 pza1_fetch.py OUTFILE"""
import csv, os, sys, io, time, urllib.parse, urllib.request
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, "..", "..", "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv")
ids = sorted({r[k] for r in csv.DictReader(open(R)) for k in ("source_id1", "source_id2")}); got = {}
for i in range(0, len(ids), 1500):
    q = "SELECT source_id, parallax, tentative_parallax_bias FROM gaiadr4.gaia_source WHERE source_id IN (" + ",".join(ids[i:i + 1500]) + ")"
    for t in range(4):
        try:
            d = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)).encode()
            tx = urllib.request.urlopen(urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/sync", d, {"User-Agent": "catalogue-check"}), timeout=120).read().decode(); rows = list(csv.reader(io.StringIO(tx))); assert rows[0][0].lower() == "source_id"; break
        except Exception as e: print("retry", i, str(e)[:120], flush=True); time.sleep(5)
    else: sys.exit("query failed")
    got.update({r[0]: r[1:] for r in rows[1:]})
with open(sys.argv[1], "w") as f:
    f.write("source_id,parallax,tentative_parallax_bias\n"); [f.write(f"{k},{got[k][0]},{got[k][1]}\n") for k in ids if k in got]
print(len(ids), "stars asked,", len(got), "returned,", sum(v[1] != "" for v in got.values()), "with a correction")
