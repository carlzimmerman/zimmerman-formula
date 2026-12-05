#!/usr/bin/env python3
"""DR4TS3 library: DR4TS2's edge statistics with the eccentricity law of the mock orbits as a parameter.

- A light loader: one sample per process (pz1_scan.load_sample, read-only), no flat pool, no fa2_lib extras (AV, BP-RP), and
  the orbit pool of ONE eccentricity law built in chunks (bit for bit equal to DR4NZ1's thermal pool at alpha = 1 and to DR4EC1's
  orbit_pool_alpha otherwise; check K0).
- Skies: td1_lib.sky_cx through DR4TS2's seeds and family indices (ts2_lib, read-only import), the pool of the chosen law in
  place of the thermal one. At alpha = 1 every sky equals DR4TS2's saved sky bit for bit (check K1).
- Statistics: ts2_lib.Edge (E, K, the median shift) unchanged; D_E = E(U) - E(V).
POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math, os, signal, subprocess, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
PARTS = os.path.join(WORK, "parts")
TS2 = os.path.join(ROOT, "closure_2026_12_05", "DR4TS2_dynamical_signature_splits")
sys.path.insert(0, TS2)
import ts2_lib as X  # noqa: E402  (read-only)
sys.path.pop(0)
D, L, T, PZ, CM, wbp = X.D, X.L, X.T, X.PZ, X.CM, X.wbp
nz = PZ.nz
TAGS = X.TAGS
HDR = X.HDR
LAWS = {"thermal": 1.0, "central": 1.371, "low": 1.298, "high": 1.444}
LAW_ORDER = ("thermal", "central", "low", "high")
FAMS3 = {"REF": 32, "N": 24, "C": 24, "HI": 12, "LO": 12, "TP6c": 12, "TP6a": 12, "BLc": 24, "BLa": 12, "K10": 24}
FAM_ORDER = ("REF", "N", "C", "K10", "TP6c", "TP6a", "BLc", "BLa", "HI", "LO")
READ_B = ("TP6c", "TP6a", "BLc", "BLa")
POPS = ("N", "LO", "C", "HI")
STATS = ("E", "K", "DE")
CHUNK = 250_000


# ------------------------------------------------------------------ machine guards
def free_gb():
    st = os.statvfs(HERE)
    return st.f_bavail * st.f_frsize / 1e9


def mem_free_pct():
    out = subprocess.run(["memory_pressure"], capture_output=True, text=True, timeout=60).stdout.strip().splitlines()[-1]
    return int(out.split(":")[-1].strip().rstrip("%"))


def guard(stage):
    g = free_gb()
    if g < 154.0:
        raise SystemExit(f"[{stage}] free disk {g:.1f} GB < 154 GB: paused; tell the coordinator")
    while mem_free_pct() < 30:
        print(f"[{stage}] memory free below 30 %; waiting", flush=True)
        time.sleep(120)
    return g


def on_sigterm(*_):
    raise SystemExit("SIGTERM: exiting cleanly (finished parts are kept; a rerun resumes)")


def maxrss_gb():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9


# ------------------------------------------------------------------ orbit pool of one law, built in chunks
def pool_for(alpha, n=None, seed=None):
    """DR4EC1's orbit_pool_alpha (alpha = 1: DR4NZ1's orbit_pool) with identical random streams, geometry in chunks."""
    n = nz.NPOOL if n is None else n
    rng = np.random.default_rng(nz.SEED0 - 1 if seed is None else seed)
    u0 = rng.uniform(0, 1, n)
    e = np.sqrt(u0) if alpha == 1.0 else (u0 if alpha == 0.0 else u0 ** (1.0 / (1.0 + alpha)))
    del u0
    Ma = rng.uniform(0, 2 * np.pi, n)
    Om, w = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n)
    ci = rng.uniform(-1, 1, n)
    u = np.empty(n); v3x = np.empty(n); v3y = np.empty(n); ph = np.empty(n); zl = np.empty(n)
    for a in range(0, n, CHUNK):
        s = slice(a, min(n, a + CHUNK))
        ec, Mc = e[s], Ma[s]
        E = Mc.copy()
        for _ in range(60):
            E -= (E - ec * np.sin(E) - Mc) / (1 - ec * np.cos(E))
        b_ = np.sqrt(1 - ec ** 2)
        xo, yo = np.cos(E) - ec, b_ * np.sin(E)
        Ed = 1 / (1 - ec * np.cos(E))
        vxo, vyo = -np.sin(E) * Ed, b_ * np.cos(E) * Ed
        cic = ci[s]; si = np.sqrt(1 - cic ** 2)
        cO, sO, cw, sw = np.cos(Om[s]), np.sin(Om[s]), np.cos(w[s]), np.sin(w[s])
        P = np.stack([cO * cw - cic * sO * sw, sO * cw + cic * cO * sw, si * sw])
        Q = np.stack([-cO * sw - cic * sO * cw, -sO * sw + cic * cO * cw, si * cw])
        r3 = xo * P + yo * Q
        v3 = vxo * P + vyo * Q
        u[s] = np.hypot(r3[0], r3[1])
        v3x[s], v3y[s] = v3[0], v3[1]
        ph[s] = np.arctan2(r3[1], r3[0])
        zl[s] = r3[2]
    del e, Ma, Om, w, ci
    o = np.argsort(u)
    u = u[o]
    out = dict(u=u, vx=v3x[o] * np.sqrt(u), vy=v3y[o] * np.sqrt(u), phi=ph[o], zl=zl[o])
    del v3x, v3y, ph
    out["W"] = np.concatenate([[0.0], np.cumsum(u ** 0.6)])
    return out


# ------------------------------------------------------------------ one sample, light
def load_sample(t):
    cat, ext = (PZ.CAT_U, PZ.EXT_U) if t == "U" else (PZ.CAT_V, PZ.EXT_V)
    sm = PZ.load_sample(t, cat, ext)
    if t == "V":
        assert sm["sha"].startswith("f1e214a6aaa8221a")
    s0 = sm["c"]["sep_kAU"]
    sm["wide"] = (s0 >= 2.0) & (s0 < 30.0)
    return sm


_FLAT = {}


def flat_slot():
    """the flat pool's u and W only (DR4SX1's orbit_pool_x(ecc='flat') = alpha 0 with the same streams): base_draws draws from it,
    so its random stream must be consumed exactly as DR4TS2 did; the flat orbits themselves are never used here."""
    if not _FLAT:
        p = pool_for(0.0)
        _FLAT.update(u=p["u"], W=p["W"])
    return _FLAT


def gl_of(sm, pool, keep_data=False):
    """fa2_lib.transformed2 at a = 1, b = 0 (line for line), with the given orbit pool as the thermal slot."""
    rw = sm["raw"]
    o = PZ.observe(rw["p1"], rw["p2"], rw["dE"], rw["dN"], rw["th"], rw["g1"], rw["g2"])
    G_ = {k: sm[k] for k in ("star", "has_rv", "vr_meas", "L1", "L2")}
    c = dict(sm["c"])
    c.update(sep_kAU=o["sk"], M1_msun=o["M1"], M2_msun=o["M2"], d_pc=o["dist"])
    G_["c"] = c
    G_["n"] = len(o["sk"])
    G_["pool_thermal"], G_["pool_flat"] = pool, flat_slot()
    if keep_data:
        return o, G_
    del o
    return None, G_


def make_sky(GLs, t, fam, k):
    """DR4TS2's seeds and family index (ts2_lib.make_sky line for line), the law's pool in GLs."""
    return X.make_sky(GLs, t, fam, k)


def part_path(law, t, fam, k):
    return os.path.join(PARTS, f"{law}_{t}_{fam}_{k:03d}.npy")


def load_vt(law, t, fam):
    return np.stack([np.load(part_path(law, t, fam, k)).astype(float) for k in range(FAMS3[fam])])


def wide_mask(t):
    import csv
    cat = PZ.CAT_U if t == "U" else PZ.CAT_V
    s0 = np.array([float(r["sep_kAU"]) for r in csv.DictReader(open(cat))])
    return (s0 >= 2.0) & (s0 < 30.0)
