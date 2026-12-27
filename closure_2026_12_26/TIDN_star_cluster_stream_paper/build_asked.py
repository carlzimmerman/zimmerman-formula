#!/usr/bin/env python3
"""Builds TIDN_asked_2026.zip: what the made-up clusters ask of each real cluster, so that a reader can repeat the readings without computing the clusters anew (they are about 3 GB). python3 -B build_asked.py [folder for the zip; default: _external_data/tidn_squeeze]
Holds numbers per cluster only: the catalogue's running number of a cluster, asked slopes and shapes, their scatter. No star, no place, no motion. Unpack inside the first archive: the paths begin with _external_data/.
Too large for git: the file stays outside; its checksum and those of its files are written to archive_files/asked_sums.txt and build_asked.out, which are committed. Same data, same bytes.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import glob, hashlib, io, os, sys, zipfile, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.abspath(os.path.join(HERE, "..", "..", "_external_data")); Q = os.path.join(X, "tidn_squeeze"); ZIP = "TIDN_asked_2026.zip"; put = {}
SETS = [("tid1", os.path.join(X, "tid1"), ("ask_*.npz", "flow_[!r]*.npz")), ("tid2", os.path.join(X, "tid2"), ("ask_*.npz", "young_*.npz")), *[(d, os.path.join(X, d), ("ask_*.npz",)) for d in ("tid1_blind", "tid2_blind", "tid3_blind")],
        ("right_sign/tid1", os.path.join(Q, "mirror", "_external_data", "tid1"), ("ask_*.npz", "flow_[!r]*.npz")), ("right_sign/tid1_blind", os.path.join(Q, "mirror_second", "_external_data", "tid1_blind"), ("ask_*.npz",))]
KEYS = {"R", "id", "thin", "sun", "A", "H", "raw", "S", "cw", "cws", "n"}
for name, base, pats in SETS:
    f = sorted(q for p in pats for q in glob.glob(os.path.join(base, p))); s = 0
    for q in f:
        z = np.load(q, allow_pickle=False)
        if not set(z.files) <= KEYS or max(z[k].shape[0] if z[k].ndim else 0 for k in z.files) > 2400: sys.exit("REFUSED: " + q + " holds something else than numbers per cluster")
        b = open(q, "rb").read(); s += len(b); put[f"_external_data/{name}/{os.path.basename(q)}"] = b
    print(f"{name}: {len(f)} files, {s / 1e6:.1f} MB")
sums = "".join(f"{hashlib.sha256(b).hexdigest()}  {n}\n" for n, b in sorted(put.items())); f = io.BytesIO()
with zipfile.ZipFile(f, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for n, b in sorted(put.items()): i = zipfile.ZipInfo(n, (2026, 12, 27, 0, 0, 0)); i.external_attr = 0o644 << 16; i.compress_type = zipfile.ZIP_DEFLATED; z.writestr(i, b)
out = os.path.join(os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else Q, ZIP); open(out, "wb").write(f.getvalue()); open(os.path.join(HERE, "archive_files", "asked_sums.txt"), "w").write(sums)
o = f"{ZIP}: {len(put)} files, {len(f.getvalue())} bytes, sha256 {hashlib.sha256(f.getvalue()).hexdigest()}"; print(o); open(os.path.join(HERE, "build_asked.out"), "w").write(o + "\n")
