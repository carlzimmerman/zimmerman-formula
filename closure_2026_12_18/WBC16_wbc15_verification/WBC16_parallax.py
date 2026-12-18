"""WBC16 check 0: parallax (FROZEN_CRITERIA.md). Host parallax from the NSS acceleration host table,
companion parallax from Gaia DR4 gaia_source.  Usage: python3 WBC16_parallax.py WBC16_targets.csv HOSTS.csv OUT.csv"""
import io, sys
import numpy as np, pandas as pd, requests

T = pd.read_csv(sys.argv[1], dtype={"third_sid": str, "sid_A": str})
H = pd.read_csv(sys.argv[2], dtype={"source_id": str}).drop_duplicates("source_id").set_index("source_id")
q = "SELECT source_id, parallax, parallax_error FROM gaiadr4.gaia_source WHERE source_id IN (%s)" % ",".join(T.third_sid)
r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300)
r.raise_for_status()
g = pd.read_csv(io.StringIO(r.text), dtype={"source_id": str}).set_index("source_id")
O = pd.DataFrame(dict(third_sid=T.third_sid, plx_C=g.parallax.reindex(T.third_sid).values, err_C=g.parallax_error.reindex(T.third_sid).values,
                      plx_host=H.parallax.reindex(T.sid_A).values, err_host=H.parallax_error.reindex(T.sid_A).values))
O["z_plx"] = (O.plx_C - O.plx_host).abs() / np.sqrt(O.err_C ** 2 + O.err_host ** 2 + 0.05 ** 2)
c = [("host_snr", O.plx_host / O.err_host >= 10), ("host_plx", O.plx_host >= 4.5), ("comp_snr", O.plx_C / O.err_C >= 5), ("disagree", O.z_plx < 3)]
O["PASS"] = np.logical_and.reduce([v.fillna(False).values for _, v in c])
O["fail"] = [";".join(n for n, v in c if not bool(v.iloc[i]) if True) for i in range(len(O))]
O.to_csv(sys.argv[3], index=False)
print(f"{len(O)} checked, {int(O.PASS.sum())} pass")
