"""DR4EA1 phase A, A4: information columns for the 14,832 catalogue components (draft section 6 A4; frozen criteria S4).

spurious_signal (astro_n_obs, astro_circ_freq, astro_circ_freq_fap, astro_circ_scanangle_freq_offset,
astro_circ_scanangle_freq_fap, astro_scanangle_ampl35, astro_scanangle_sig35, astro_scanangle_red_chi2,
astro_scanangle_f2) and all_source_flags.has_epoch_astrometry, read page-selectively from ESA's bulk files with DR4BLK1's
reader (m1_reader.py, imported read-only) at ONE connection (DR4CS1 first in the shared 8-connection limit). A star's file
follows from its id (level-12 nested HEALPix = source_id >> 35; region code = base pixel + base-4 digits). Information only:
no statistic of the screen uses these columns; they are cross-tabulated with the flags after S5 (DEPARTURES D-EA1-03).
Bytes go to the lane's transfer ledger; the run stops if the ledger would pass 60 GB.

    nice -n 10 python3 -B ea1a_a4_info.py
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
CACHE = DATA / "a4_cache"
LIST = REPO / "closure_2026_12_03" / "DR4EA1_epoch_astrometry_companion_screen_DRAFT" / "fetched"
PRODUCTS = {
    "SpuriousSignal": ("SpuriousSignal", ["source_id", "astro_n_obs", "astro_circ_freq", "astro_circ_freq_fap",
                                          "astro_circ_scanangle_freq_offset", "astro_circ_scanangle_freq_fap",
                                          "astro_scanangle_ampl35", "astro_scanangle_sig35", "astro_scanangle_red_chi2",
                                          "astro_scanangle_f2"]),
    "All-source/AllSourceFlags": ("All-source__AllSourceFlags", ["source_id", "has_epoch_astrometry"]),
}
CAP = 60e9


def region_key(code):
    base = int(code[0], 16)
    L = len(code) - 1
    return L, base * 4 ** L + (int(code[1:], 4) if L else 0)


def ledger():
    p = DATA / "transfer_ledger.json"
    return json.loads(p.read_text()) if p.exists() else {"bulk_bytes": 0, "datalink_bytes": 0, "events": []}


def ledger_add(n, what):
    sys.path.insert(0, str(HERE)); import ea1a_core as C; sys.path.pop(0)
    C.ledger_update(DATA / "transfer_ledger.json", "bulk_bytes", n, what)


def main():
    import pyarrow as pa
    CACHE.mkdir(parents=True, exist_ok=True)
    log = open(DATA / "a4_info.log", "a")
    def P(s):
        line = time.strftime("%Y-%m-%dT%H:%M:%SZ ", time.gmtime()) + s
        print(line, flush=True); log.write(line + "\n"); log.flush()
    ids = np.sort(np.load(DATA / "samples_base.npz")["cat"])
    pix12 = ids >> 35
    net = R.Net(log=P); net.sem = threading.BoundedSemaphore(1)
    F = R.Footers(net, CACHE)
    out = {}
    for prod, (tag, cols) in PRODUCTS.items():
        sizes = R.parse_sizes((LIST / f"cdn.gea.esac.esa.int__Gaia__gdr4__{tag}___data_file_sizes.txt").read_bytes())
        bykey = {}
        for rel in sizes:
            code = rel.split("region=")[1].split("/")[0]
            bykey.setdefault(region_key(code), []).append(rel)
        files_of = {}
        for k, sid in enumerate(ids):
            for L in range(2, 7):
                key = (L, int(pix12[k]) >> (2 * (12 - L)))
                if key in bykey:
                    for rel in bykey[key]:
                        files_of.setdefault(rel, []).append(int(sid))
                    break
        P(f"{prod}: {len(ids):,} ids in {len(files_of)} files")
        parts, b0 = [], net.bytes
        for n_, (rel, want) in enumerate(sorted(files_of.items())):
            cp = CACHE / "rows" / tag / (rel.replace("/", "__") + ".parquet")
            if cp.exists():
                import pyarrow.parquet as pq
                parts.append(pq.read_table(cp)); continue
            L_ = ledger()
            if L_["bulk_bytes"] + L_["datalink_bytes"] + (net.bytes - b0) > CAP - 1e8:
                P("STOP: transfer cap"); break
            md, _, _ = F.get(prod, rel, sizes[rel])
            fb = F.path(prod, rel).read_bytes()
            st = R.stats_of(md, "source_id")
            ws = np.array(sorted(want), dtype=np.int64)
            rgs = R.select_row_groups(st, ws)
            t, _, _ = R.read_two_stage(net, R.ROOT + prod + "/" + rel, sizes[rel], md, fb, rgs, cols, "source_id", ws)
            if t is None:
                t = pa.table({c: pa.array([], pa.int64()) for c in ("source_id",)})
            else:
                t = t.drop_columns(["__rg", "__row"])
            cp.parent.mkdir(parents=True, exist_ok=True)
            import pyarrow.parquet as pq
            pq.write_table(t, str(cp) + ".part"); os.replace(str(cp) + ".part", cp)
            parts.append(t)
            if (n_ + 1) % 25 == 0:
                P(f"  {prod}: {n_ + 1}/{len(files_of)} files, {(net.bytes - b0) / 1e9:.2f} GB")
        ledger_add(net.bytes - b0, f"bulk {prod} A4 information columns, catalogue components")
        good = [p for p in parts if p.num_rows]
        tab = pa.concat_tables(good, promote_options="default") if good else None
        out[prod] = tab
        P(f"{prod}: rows {tab.num_rows if tab is not None else 0:,} of {len(ids):,} ids")
    res = {}
    ss = out.get("SpuriousSignal")
    if ss is not None:
        d = {c: np.asarray(ss[c].to_numpy(zero_copy_only=False)) for c in ss.column_names}
        np.savez(DATA / "a4_spurious_signal_cat.npz", **d)
        res["spurious_signal_rows"] = int(len(d["source_id"]))
    fl = out.get("All-source/AllSourceFlags")
    if fl is not None:
        sid = np.asarray(fl["source_id"].to_numpy()); h = np.asarray(fl["has_epoch_astrometry"].to_numpy(zero_copy_only=False))
        np.savez(DATA / "a4_flags_cat.npz", source_id=sid, has_epoch_astrometry=h)
        res["flags_rows"] = int(len(sid)); res["has_epoch_astrometry_false"] = [int(x) for x in sid[~h.astype(bool)]]
    res["bytes_this_run"] = int(net.bytes)
    (HERE / "a4_info_summary.json").write_text(json.dumps(res, indent=1))
    P(f"DONE A4; {net.bytes / 1e9:.2f} GB this run")
    return 0


if __name__ == "__main__":
    sys.exit(main())
