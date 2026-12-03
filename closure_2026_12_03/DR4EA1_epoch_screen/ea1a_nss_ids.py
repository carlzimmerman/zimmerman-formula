"""DR4EA1 phase A: ids of the positive controls P1 and P2 (draft section 2.1) from ESA's bulk NSS tables.

P1 = every source_id in nss_acceleration_astro (NssAccelerationAstro, all 1,788 files).
P2 = source_ids in nss_two_body_orbit (NssTwoBodyOrbit, all 1,788 files) whose solution_type is an astrometric orbit
     (rule fixed before reading, DEPARTURES.md D-EA1-02: the name starts with "Orbital" or "AstroSpectro", or contains
     "Astrometric") and period < 5 yr (1826.2125 d).

Transport: DR4BLK1's reader (m1_reader.py, imported read-only) with its connection cap set to ONE (DR4CS1 goes first in
the shared 8-connection limit); anonymous range GETs under /Gaia/gdr4/ only; columns source_id, solution_type (+ period)
only; per-file results cached so a run resumes; bytes counted into the lane's transfer ledger. Every distinct
solution_type seen is printed with its count (information).

    nice -n 10 python3 -B ea1a_nss_ids.py
"""
import sys
sys.dont_write_bytecode = True
import json, os, threading, time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "closure_2026_12_02" / "DR4BLK1_bulk_transport"))
import m1_reader as R                                    # noqa: E402

R.MAX_CONN = 1
DATA = REPO / "real_research" / "data" / "widebinaries" / "dr4ea1"
CACHE = DATA / "nss_cache"
LIST = REPO / "closure_2026_12_03" / "DR4EA1_epoch_astrometry_companion_screen_DRAFT" / "fetched"
PRODUCTS = {
    "Non-single_stars/NssAccelerationAstro": ["source_id", "solution_type"],
    "Non-single_stars/NssTwoBodyOrbit": ["source_id", "solution_type", "period"],
}
P_MAX_D = 5 * 365.2425


def is_astrometric(st):
    return st.startswith("Orbital") or st.startswith("AstroSpectro") or ("Astrometric" in st)


def ledger_add(nbytes, what):
    p = DATA / "transfer_ledger.json"
    L = json.loads(p.read_text()) if p.exists() else {"bulk_bytes": 0, "datalink_bytes": 0, "events": []}
    L["bulk_bytes"] += int(nbytes)
    L["events"].append({"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "what": what, "bytes": int(nbytes)})
    tmp = p.with_suffix(".tmp"); tmp.write_text(json.dumps(L, indent=1)); os.replace(tmp, p)


def main():
    import pyarrow.parquet as pq
    CACHE.mkdir(parents=True, exist_ok=True)
    log = open(DATA / "nss_ids.log", "a")
    def P(s):
        line = time.strftime("%H:%M:%S ") + s
        print(line); log.write(line + "\n"); log.flush()
    net = R.Net(log=P)
    net.sem = threading.BoundedSemaphore(1)
    F = R.Footers(net, CACHE)
    out = {}
    for prod, cols in PRODUCTS.items():
        name = prod.split("/")[-1]
        sizes = R.parse_sizes((LIST / f"cdn.gea.esac.esa.int__Gaia__gdr4__Non-single_stars__{name}___data_file_sizes.txt").read_bytes())
        files = sorted(sizes)
        ids, sts, per = [], [], []
        t0, b0 = time.time(), net.bytes
        for k, rel in enumerate(files):
            cp = CACHE / name / (rel.replace("/", "__") + ".npz")
            if cp.exists():
                z = np.load(cp, allow_pickle=False)
            else:
                md, _, _ = F.get(prod, rel, sizes[rel])
                url = R.ROOT + prod + "/" + rel
                rf = R.RangeFile(net, url, sizes[rel], None)
                f = pq.ParquetFile(rf, metadata=md, pre_buffer=False, buffer_size=0)
                t = f.read(columns=cols)
                d = {"source_id": t["source_id"].to_numpy().astype(np.int64),
                     "solution_type": np.array(t["solution_type"].to_pylist(), dtype="U40")}
                if "period" in cols:
                    d["period"] = np.asarray(t["period"].to_numpy(zero_copy_only=False), dtype=np.float64)
                cp.parent.mkdir(parents=True, exist_ok=True)
                np.savez(str(cp)[:-4] + ".part.npz", **d); os.replace(str(cp)[:-4] + ".part.npz", cp)
                z = d
            ids.append(z["source_id"]); sts.append(z["solution_type"])
            if "period" in cols: per.append(z["period"])
            if (k + 1) % 100 == 0 or k + 1 == len(files):
                P(f"{name}: {k + 1}/{len(files)} files, {(net.bytes - b0) / 1e6:.1f} MB this run, {time.time() - t0:.0f} s")
        ledger_add(net.bytes - b0, f"bulk {name} columns {cols}")
        ids = np.concatenate(ids); sts = np.concatenate(sts)
        u, c = np.unique(sts, return_counts=True)
        P(f"{name}: rows {len(ids):,}; solution types " + json.dumps({str(a): int(b) for a, b in zip(u, c)}))
        if "period" in cols:
            per = np.concatenate(per)
            astro = np.array([is_astrometric(s) for s in sts])
            sel = astro & np.isfinite(per) & (per < P_MAX_D)
            out["p2"] = np.unique(ids[sel])
            out["p2_types"] = np.array(sorted(set(sts[astro].tolist())), dtype="U40")
            P(f"P2: astrometric types {out['p2_types'].tolist()}; rows astrometric {astro.sum():,}; with P < 5 yr {sel.sum():,}; "
              f"distinct ids {len(out['p2']):,}")
        else:
            out["p1"] = np.unique(ids)
            P(f"P1: distinct ids {len(out['p1']):,}")
    np.savez(DATA / "nss_p1p2.npz", **out)
    P(f"DONE nss_p1p2.npz; total bytes {net.bytes:,}; gets {net.ngets:,}")


if __name__ == "__main__":
    main()
