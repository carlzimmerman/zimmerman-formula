#!/usr/bin/env python3
"""DR4BLK1 M1 query layer: answers SPM1's own ADQL text (`SELECT t.a, t.b FROM table AS t WHERE t.key IN (...)`) from
rows read out of ESA's bulk files, in the shape astroquery hands SPM1 (an astropy Table, archive datatypes, NULL as a
masked value). It stands in for `astroquery.gaia.Gaia` only; SPM1's own code converts, caches, selects and writes.
Transport only. kappa = 1/2 FITTED; footings never pooled; not theory closed.
"""
import sys
sys.dont_write_bytecode = True
import re, types
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

QRE = re.compile(r"SELECT (.*) FROM (\S+) AS t WHERE t\.(\w+) IN \((.*)\)$")

NP = {pa.int64(): np.int64, pa.int32(): np.int32, pa.float32(): np.float32, pa.float64(): np.float64, pa.bool_(): np.bool_}


def to_astropy(t, cols):
    """pyarrow Table -> astropy Table: each column keeps its stored datatype; NULL -> masked (never 0 or a fill value)."""
    from astropy.table import Table, MaskedColumn
    out = Table()
    for c in cols:
        a = t[c].combine_chunks() if t.num_rows else pa.array([], type=t.schema.field(c).type)
        dt = NP[a.type]
        mask = np.asarray(a.is_null().to_numpy(zero_copy_only=False), dtype=bool)
        vals = np.asarray(a.fill_null(pa.scalar(0, type=a.type) if a.type != pa.bool_() else False).to_numpy(zero_copy_only=False), dtype=dt) \
            if a.null_count else np.asarray(a.to_numpy(zero_copy_only=False), dtype=dt)
        out[c] = MaskedColumn(vals, mask=mask, dtype=dt)
    return out


class BulkArchive:
    """tables: {archive table name: (pyarrow Table of bulk rows, key column)}. Every row whose key is in the query's
    IN list is returned (the archive's semantics), with the query's columns in the query's order."""
    def __init__(self, tables):
        self.tables = tables
        self.nq = 0
        self.log = []

    def launch_job(self, q, *a, **k):
        m = QRE.match(q)
        if not m: raise ValueError(f"query not of SPM1's form: {q[:200]}")
        cols = [c.strip() for c in m.group(1).split(",")]
        assert all(c.startswith("t.") for c in cols), cols
        cols = [c[2:] for c in cols]
        tab, key = m.group(2), m.group(3)
        ids = [int(v) for v in m.group(4).split(",")]
        if tab not in self.tables: raise KeyError(f"table {tab} not loaded from bulk files")
        t, tkey = self.tables[tab]
        if key != tkey: raise KeyError(f"{tab}: query key {key} but bulk rows were selected on {tkey}")
        missing = [c for c in cols if c not in t.column_names]
        if missing: raise KeyError(f"{tab}: columns {missing} not read from the bulk files")
        sel = t.filter(pc.is_in(t[key], value_set=pa.array(ids, type=pa.int64())))
        self.nq += 1; self.log.append((tab, len(ids), sel.num_rows))
        res = to_astropy(sel, cols)
        return types.SimpleNamespace(get_results=lambda: res)


def install(archive):
    """Put a stand-in `astroquery.gaia` module in sys.modules so SPM1's `from astroquery.gaia import Gaia` gets it."""
    fake = types.ModuleType("astroquery.gaia")
    fake.Gaia = types.SimpleNamespace(launch_job=archive.launch_job, ROW_LIMIT=50)
    sys.modules["astroquery"] = types.ModuleType("astroquery"); sys.modules["astroquery.gaia"] = fake
    return fake
