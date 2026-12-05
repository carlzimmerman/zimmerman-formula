#!/usr/bin/env python3
"""DR4RW1 velocity-free readers.

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing.

Every reader here returns named NON-velocity columns only. The star table is read column by column from the shell extract's
stage A (a superset of the 250 pc extract: identical rows for parallax > 3.5 mas). The pair samples U and V are read from
their CSV files by column index, and only the columns in PAIR_COLS are ever parsed; the CSV's other columns are skipped
unread. Candidate pairs come from stage D (star indices and angular separation only).
No pair relative motion, scaled motion or any quantity derived from one is formed or read anywhere in this lane.
"""
import sys
sys.dont_write_bytecode = True
import csv, os, signal, zlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
EXT_MAIN = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
EXT_SHELL = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")
NSS_DIR = os.path.join(EXT_MAIN, "nss_ids")
CAT = {"U": os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv"),
       "V": os.path.join(ROOT, "_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv")}
HCS = os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc")
TR1 = os.path.join(ROOT, "closure_2026_12_03/DR4TR1_hidden_triples_forward_model")
HDR = ("Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 "
       "FITTED; adopts nothing.")

STAR_COLS = ("source_id", "ra", "dec", "parallax", "parallax_error", "phot_g_mean_mag", "bp_rp", "ruwe",
             "ipd_frac_multi_peak", "l", "b")
PAIR_COLS = ("source_id1", "source_id2", "sep_kAU", "d_pc", "theta_arcsec", "ruwe_max", "M1_msun", "M2_msun", "in_registered")
ASTRO_TABLES = ("nss_two_body_orbit", "nss_two_body_orbit_supp", "nss_acceleration_astro", "nss_acceleration_astro_supp",
                "nss_multiple_orbits", "nss_multiple_orbits_supp", "nss_masses", "bh_two_body_orbit", "nss_vim_fl")
SPLIT_SALT = b"DR4RW1:"


def half(sid):
    """frozen split: crc32 of b'DR4RW1:' + decimal source_id; & 1. 0 = FIT half, 1 = VALIDATION half."""
    sid = np.atleast_1d(np.asarray(sid, np.int64))
    return np.array([zlib.crc32(SPLIT_SALT + str(int(v)).encode()) & 1 for v in sid], np.int8)


def load_stars(cols=STAR_COLS):
    bad = [c for c in cols if c not in STAR_COLS]
    if bad:
        raise ValueError(f"column(s) not allowed in this lane: {bad}")
    z = np.load(os.path.join(EXT_SHELL, "stage_A.npz"))
    out = {}
    for c in cols:
        a = z[c]
        if a.dtype == np.float64 and c not in ("ra", "dec", "parallax", "parallax_error", "l", "b"):
            a = a.astype(np.float32)
        out[c] = a
    return out


def load_pairs(tag):
    """sample U or V as the record defines it; only PAIR_COLS are parsed."""
    with open(CAT[tag]) as f:
        rd = csv.reader(f)
        hdr = next(rd)
        ix = [hdr.index(c) for c in PAIR_COLS]
        vals = [[] for _ in PAIR_COLS]
        for r in rd:
            for k, i in enumerate(ix):
                vals[k].append(r[i])
    out = {}
    for c, v in zip(PAIR_COLS, vals):
        if c.startswith("source_id"):
            out[c] = np.array(v, np.int64)
        elif c == "in_registered":
            out[c] = np.array([x in ("True", "1", "1.0", "true") for x in v])
        else:
            out[c] = np.array(v, float)
    return out


def load_candidates():
    z = np.load(os.path.join(EXT_SHELL, "stage_D.npz"))
    return np.asarray(z["a"], np.int64), np.asarray(z["b"], np.int64), np.asarray(z["th"], float)


def nss_ids():
    from astropy.io import fits
    out = {}
    for fn in sorted(os.listdir(NSS_DIR)):
        if fn.endswith("_ids.fits"):
            with fits.open(os.path.join(NSS_DIR, fn), memmap=False) as h:
                out[fn[:-9]] = np.unique(np.asarray(h[1].data["source_id"], np.int64))
    return out


def index_of(sorted_sid, order, ids):
    j = np.clip(np.searchsorted(sorted_sid, ids), 0, len(sorted_sid) - 1)
    ok = sorted_sid[j] == ids
    return order[j], ok


def ecl_lat(ra, dec):
    eps = np.radians(23.4393)
    r, d = np.radians(ra), np.radians(dec)
    return np.degrees(np.arcsin(np.clip(np.sin(d) * np.cos(eps) - np.cos(d) * np.sin(eps) * np.sin(r), -1, 1)))


def rss_gb():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9  # macOS reports bytes


def free_disk_gb():
    st = os.statvfs(ROOT)
    return st.f_bavail * st.f_frsize / 1e9


STOP = {"flag": False}


def install_sigterm():
    def h(signum, frame):
        STOP["flag"] = True
        print("[SIGTERM] stopping after the current part", flush=True)
    signal.signal(signal.SIGTERM, h)


def atomic_savez(path, **kw):
    tmp = path + ".tmp.npz"
    np.savez(tmp, **kw)
    os.replace(tmp, path)
