#!/usr/bin/env python3
"""DR4CS1 seal (criteria section 7; DEPARTURES D-CS1-02): split a builder catalogue CSV into a SEALED velocity file keyed by pair
(source_id1, source_id2) and an open non-velocity CSV, print both sha256 values and counts only (never a velocity).

Sealed: every column carrying a measured proper motion, relative velocity, radial velocity or vtilde of a pair component, found
by name: the builder's `v_perp_kms` (build_catalog.frozen_cuts table, the only velocity column of the 12-02 catalogue) and any
column whose name matches pmra* / pmdec* / pm1* / pm2* / pm_* / dpm* / drv* / radial_velocity* / rv* / vsky* / vtilde* / vt* / sig_vt* /
sigma_vt* / v_*  (the builder's sigma(vtilde) is computed from the measured motions, so it is sealed too).  Open: error and
correlation columns (*_error*, *_corr*) of those quantities, and the VET1 detector columns (rv_nb_transits, rv_renormalised_gof,
rv_chisq_pvalue), which section 7 lets anyone read.  --seal COL / --open COL override by name (printed).
  python3 -B cs1_seal.py --catalog BUILDER.csv --sealed-out SEALED.csv --open-out NONVEL.csv
  python3 -B cs1_seal.py --self-test        (on a copy of the 250 pc catalogue in a temporary directory; the release folder is
                                             never written)
kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, os, re, shutil, socket, tempfile


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4CS1 seal)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CAT250 = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv")
KEYS = ("source_id1", "source_id2")
SEAL_RE = re.compile(r"^(v_perp_kms|pmra|pmdec|pm1|pm2|pm_|dpm|drv|radial_velocity|rv|vsky|vtilde|vt|sig_vt|sigma_vt|v_)", re.I)
OPEN_RE = re.compile(r"(_error|_err\b|_corr)", re.I)
OPEN_EXACT = {"rv_nb_transits", "rv_renormalised_gof", "rv_chisq_pvalue", "rv_nb_transits1", "rv_nb_transits2",
              "rv_renormalised_gof1", "rv_renormalised_gof2", "rv_chisq_pvalue1", "rv_chisq_pvalue2"}
SEAL_ALWAYS = {"sigma_vt", "sig_vt", "sigma_vtilde", "vt_err", "vtilde_err"}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def classify(cols, seal_extra=(), open_extra=()):
    sealed, opened = [], []
    for c in cols:
        if c in KEYS:
            continue
        s = (c in SEAL_ALWAYS or c in seal_extra or (SEAL_RE.match(c) and not OPEN_RE.search(c) and c not in OPEN_EXACT))
        if c in open_extra:
            s = False
        (sealed if s else opened).append(c)
    return sealed, opened


def seal(catalog, sealed_out, open_out, seal_extra=(), open_extra=()):
    with open(catalog, newline="") as f:
        rd = csv.DictReader(f)
        cols = rd.fieldnames
        rows = list(rd)
    for k in KEYS:
        if k not in cols:
            raise SystemExit(f"catalogue has no {k} column; cannot key the sealed file")
    sealed, opened = classify(cols, seal_extra, open_extra)
    if "v_perp_kms" in cols and "v_perp_kms" not in sealed:
        raise SystemExit("refusing: v_perp_kms would stay open")
    keys = [(r["source_id1"], r["source_id2"]) for r in rows]
    if len(set(keys)) != len(keys):
        raise SystemExit("duplicate pair keys; cannot seal one to one")
    for path, cc in ((sealed_out, list(KEYS) + sealed), (open_out, list(KEYS) + opened)):
        with open(path, "w", newline="") as f:
            w = csv.writer(f); w.writerow(cc)
            for r in rows:
                w.writerow([r[c] for c in cc])
    print(f"[seal] {os.path.basename(catalog)}: {len(rows):,d} pairs; sealed columns {sealed}; open columns {opened}")
    print(f"[seal] SEALED file {os.path.basename(sealed_out)} sha256 {sha(sealed_out)}")
    print(f"[seal] open file   {os.path.basename(open_out)} sha256 {sha(open_out)}")
    return sealed, opened


def self_test():
    tmp = tempfile.mkdtemp(prefix="cs1_seal_test_")
    cp = os.path.join(tmp, "copy_of_250pc.csv")
    shutil.copyfile(CAT250, cp)
    h0 = sha(CAT250)
    sealed, opened = seal(cp, os.path.join(tmp, "sealed.csv"), os.path.join(tmp, "open.csv"))
    ok = sealed == ["v_perp_kms"] and "v_perp_kms" not in open(os.path.join(tmp, "open.csv")).readline()
    # the builder code's table: the only velocity-carrying key it writes is v_perp_kms (frozen_cuts)
    src = open(os.path.join(ROOT, "prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py")).read()
    tab = re.search(r'table = \{(.*?)\}', src, re.S).group(1)
    bcols = re.findall(r'"([A-Za-z_0-9]+)":', tab)
    bs, _ = classify(bcols)
    ok &= bs == ["v_perp_kms"]
    # a synthetic header with every pattern the DR4 builder might add
    syn = ["sep_kAU", "v_perp_kms", "pmra1", "pmdec2", "pmra_error1", "pmra_pmdec_corr1", "radial_velocity1", "radial_velocity_error2",
           "rv_nb_transits1", "rv_renormalised_gof2", "sigma_vt", "vtilde", "ruwe1", "d_pc", "R_chance", "dRV", "vsky"]
    ss, so = classify(syn)
    want = {"v_perp_kms", "pmra1", "pmdec2", "radial_velocity1", "sigma_vt", "vtilde", "vsky", "dRV"}
    ok &= set(ss) == want and "pmra_error1" in so and "rv_nb_transits1" in so and "ruwe1" in so
    # join round trip
    import csv as _c
    sr = {(r["source_id1"], r["source_id2"]): r for r in _c.DictReader(open(os.path.join(tmp, "sealed.csv")))}
    orows = list(_c.DictReader(open(os.path.join(tmp, "open.csv"))))
    full = list(_c.DictReader(open(cp)))
    ok &= all(sr[(o["source_id1"], o["source_id2"])]["v_perp_kms"] == f["v_perp_kms"] for o, f in zip(orows, full))
    ok &= sha(CAT250) == h0
    print(f"[seal self-test] builder table velocity columns {bs}; synthetic header sealed {sorted(ss)} (dRV: "
          f"{'sealed' if 'dRV' in ss else 'open'}); join round trip and release file unchanged -> {'PASS' if ok else 'FAIL'}  (temp dir removed)")
    shutil.rmtree(tmp)
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog"); ap.add_argument("--sealed-out"); ap.add_argument("--open-out")
    ap.add_argument("--seal", action="append", default=[]); ap.add_argument("--open", action="append", default=[])
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        sys.exit(self_test())
    if not (a.catalog and a.sealed_out and a.open_out):
        ap.error("need --catalog, --sealed-out, --open-out (or --self-test)")
    seal(a.catalog, a.sealed_out, a.open_out, set(a.seal), set(a.open))
