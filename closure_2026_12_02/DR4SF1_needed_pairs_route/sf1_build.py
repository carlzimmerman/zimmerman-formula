#!/usr/bin/env python3
"""DR4SF1 step 2: the frozen builder, unedited, run on the side folder's partial stage-F file.

The launcher changes two module values of the builder after import, REPO (so its extract folder is the side folder,
which holds links to the live stage files) and HERE (so its report goes to the side folder), and nothing else. On
DR4 the builder's one archive query (two correlation columns of gaia_source for the stars that reach the error cut)
would be answered from rows read out of ESA's bulk files (written, never run: the builder's own cut stage cannot run
on DR4, departure D2); on DR3 it is answered from the archive answers cached in the live folder (departure D1). No socket.
kappa = 1/2 FITTED; footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json, re, types
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep" / "catalog_builder"))
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep"))
sys.path.insert(0, str(REPO / "closure_2026_12_02" / "DR4BLK1_bulk_transport"))
import build_catalog as BC
import socket


class _NoNet(socket.socket):
    def connect(self, *a, **k): raise RuntimeError("network disabled")
    def connect_ex(self, *a, **k): raise RuntimeError("network disabled")


socket.socket = _NoNet
QRE = re.compile(r"SELECT source_id, parallax_pmra_corr, parallax_pmdec_corr FROM gaiadr4\.gaia_source WHERE source_id IN \((.*)\)$")
COLS = ["source_id", "parallax_pmra_corr", "parallax_pmdec_corr"]


def install_bulk_answer(parquet, log):
    import pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc
    import m1_query as Q
    t = pq.read_table(parquet, columns=COLS)
    assert pc.count_distinct(t["source_id"]).as_py() == t.num_rows, "duplicate source_id in the bulk rows"
    types_ = {f.name: str(f.type) for f in t.schema}
    assert types_ == {"source_id": "int64", "parallax_pmra_corr": "float", "parallax_pmdec_corr": "float"}, types_
    nulls = {c: t[c].null_count for c in COLS}

    def launch_job_async(q, *a, **k):
        m = QRE.match(q)
        if not m: raise ValueError(f"not the builder's correlation query: {q[:160]}")
        ids = [int(v) for v in m.group(1).split(",")]
        sel = t.filter(pc.is_in(t["source_id"], value_set=pa.array(ids, type=pa.int64())))
        log.append((len(ids), sel.num_rows))
        if sel.num_rows != len(set(ids)):
            raise RuntimeError(f"bulk rows hold {sel.num_rows} of {len(set(ids))} requested stars: stopping, nothing is filled in")
        res = Q.to_astropy(sel, COLS)
        return types.SimpleNamespace(get_results=lambda: res)

    fake = types.ModuleType("astroquery.gaia")
    fake.Gaia = types.SimpleNamespace(launch_job_async=launch_job_async)
    sys.modules["astroquery"] = types.ModuleType("astroquery"); sys.modules["astroquery.gaia"] = fake
    return nulls, t.num_rows


def install_dr3_answer(live, log):
    """DR3 (check E1 only, offline): the builder's correlation query is answered from the archive answers cached in
    the live DR3 folder by two earlier builder runs (their union; values required equal where both hold a star). A
    star in neither file gets 0.0 for both correlations and is logged: a stand-in, the same in every run of the check."""
    from astropy.table import Table
    zs = [np.load(live / f) for f in ("stage_G_corr.npz", "stage_G_corr_elbadry.npz") if (live / f).exists()]
    sid = np.concatenate([z["source_id"] for z in zs]); u, first = np.unique(sid, return_index=True)
    val = {}
    for c in COLS[1:]:
        v = np.concatenate([z[c] for z in zs])
        for z in zs:
            assert np.array_equal(v[first][np.searchsorted(u, z["source_id"])], z[c], equal_nan=True), "the cached answers disagree on a star"
        val[c] = v[first]
    q3 = re.compile(r"SELECT source_id, parallax_pmra_corr, parallax_pmdec_corr FROM gaiadr3\.gaia_source WHERE source_id IN \((.*)\)$")

    def launch_job_async(q, *a, **k):
        m = q3.match(q)
        if not m: raise ValueError(f"not the builder's correlation query: {q[:160]}")
        ids = np.array([int(v) for v in m.group(1).split(",")], dtype=np.int64)
        j = np.clip(np.searchsorted(u, ids), 0, len(u) - 1); have = u[j] == ids
        log.append(dict(asked=int(len(ids)), cached=int(have.sum()), stand_in_zero=[int(x) for x in ids[~have]]))
        res = Table({"source_id": ids, **{c: np.where(have, val[c][j], np.float32(0.0)).astype(np.float32) for c in COLS[1:]}})
        return types.SimpleNamespace(get_results=lambda: res)

    fake = types.ModuleType("astroquery.gaia")
    fake.Gaia = types.SimpleNamespace(launch_job_async=launch_job_async)
    sys.modules["astroquery"] = types.ModuleType("astroquery"); sys.modules["astroquery.gaia"] = fake


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", choices=("dr3", "dr4"), required=True)
    ap.add_argument("--side", required=True)
    ap.add_argument("--corr-parquet", default=None, help="DR4: the bulk gaia_source rows (source_id and the two correlations)")
    ap.add_argument("--reference-full-stage-f", action="store_true", help="E1 reference run: the side folder's stage-F file is a link to the live, complete one")
    a_ = ap.parse_args()
    live = REPO / "real_research" / "data" / "widebinaries" / f"{a_.release}_extract"
    side = Path(a_.side).resolve()
    ext = side / "real_research" / "data" / "widebinaries" / f"{a_.release}_extract"
    ext.mkdir(parents=True, exist_ok=True)
    assert ext.resolve() != live.resolve()
    if a_.reference_full_stage_f:
        if not (ext / "stage_F.npz").exists(): (ext / "stage_F.npz").symlink_to(live / "stage_F.npz")
    else:
        assert (ext / "stage_F.npz").exists() and not (ext / "stage_F.npz").is_symlink()
    links = ["stage_A.npz", "stage_B.npz", "stage_C.npz", "stage_D.npz", "stage_E.npz", "sigma18_hpx7.fits"]
    if a_.release == "dr3":
        links += ["AV_sfd98.npz"]
    for f in links:
        if not (ext / f).exists():
            (ext / f).symlink_to(live / f)
    qlog, nulls, nrows = [], None, None
    if a_.release == "dr3":
        assert not (ext / "stage_G_corr.npz").exists(), "a cached answer already exists in the side folder"
        install_dr3_answer(live, qlog)
    if a_.release == "dr4":
        assert a_.corr_parquet, "DR4 needs the bulk correlation rows"
        assert not (ext / "stage_G_corr.npz").exists(), "a cached answer already exists in the side folder"
        nulls, nrows = install_bulk_answer(a_.corr_parquet, qlog)
        print(f"bulk correlation rows: {nrows:,}; NULLs {nulls}", flush=True)
        assert not any(nulls.values()), "a NULL correlation among the bulk rows: stopping"
    rep = side / "report"; rep.mkdir(exist_ok=True)
    BC.REPO, BC.HERE = side, rep
    sys.argv = ["build_catalog.py", "--release", a_.release]
    BC.main()
    csv = ext / f"wide_binaries_{a_.release}.csv"
    rec = dict(lane="DR4SF1", release=a_.release, csv_sha256=hashlib.sha256(csv.read_bytes()).hexdigest(),
               csv_rows=sum(1 for _ in open(csv)) - 1, builder_sha256=hashlib.sha256(Path(BC.__file__).read_bytes()).hexdigest(),
               archive_queries_answered_from_bulk=qlog, bulk_corr_rows=nrows)
    if (live / f"wide_binaries_{a_.release}.csv").exists():
        rec["live_csv_sha256"] = hashlib.sha256((live / f"wide_binaries_{a_.release}.csv").read_bytes()).hexdigest()
        rec["csv_equal_to_live"] = rec["live_csv_sha256"] == rec["csv_sha256"]
    (ext / "sf1_build.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps(rec, indent=1))


if __name__ == "__main__":
    main()
