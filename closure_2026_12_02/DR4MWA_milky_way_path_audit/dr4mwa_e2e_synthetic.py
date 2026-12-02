#!/usr/bin/env python3
"""DR4MWA audit test (offline, synthetic, no network): the Milky Way DR4 path end to end on a fake archive.

Run from anywhere:  python3 -B dr4mwa_e2e_synthetic.py <WORK>
<WORK> must hold a scratch copy of the repo pieces (see AUDIT.md, "How the test was run"): spm1_fetch_pm.py,
sb1_curve_a2.py (+ sb1_dr3.json), smf1_build.py, mwb1_score.py, lfl1_score.py and the sealed files they hash-check,
laid out under <WORK>/repo as in the repository. Nothing in the repository is executed or written. Sockets are
disabled before anything is imported. The fake archive answers the fetch's own ADQL text from in-memory tables that
mimic ESA's DR4 types (long ids, double pm, float errors / correlation / angular_distance / magnitude_difference,
NULL as masked values). The synthetic stars are a toy rotating disc; every number here is a code-path number.
Not a DR4 number, not a score. kappa = 1/2 FITTED; footings never pooled.
"""
import socket, sys, os, re, json, types, subprocess, importlib.util
def _no_net(*a, **k): raise RuntimeError("network disabled in DR4MWA test")
class _NoNetSocket(socket.socket):
    def connect(self, *a, **k): _no_net()
    def connect_ex(self, *a, **k): _no_net()
socket.socket = _NoNetSocket; socket.create_connection = _no_net
import numpy as np
from astropy.table import Table, MaskedColumn
from astropy.io import fits
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential

W = os.path.abspath(sys.argv[1]); REPO = os.path.join(W, "repo")
rng = np.random.default_rng(7)
N = 3000
# ---- synthetic Ou-like catalogue (toy disc in Ou's frame)
R0, ZS, VS = 8.178, 0.0208, (5.1, 247.3, 7.8)
fr = Galactocentric(galcen_distance=R0 * u.kpc, z_sun=ZS * u.kpc, galcen_v_sun=CartesianDifferential(list(VS) * (u.km / u.s)))
Rg = rng.uniform(6.5, 26.0, N); ph = np.pi + np.radians(rng.uniform(-25, 25, N)); zg = rng.normal(0, 0.3, N)
vR = rng.normal(0, 30, N); vp = 230 - 1.0 * (Rg - 8) + rng.normal(0, 20, N); vz = rng.normal(0, 15, N)
x, y = Rg * np.cos(ph), Rg * np.sin(ph)
vx = vR * np.cos(ph) - (-vp) * np.sin(ph); vy = vR * np.sin(ph) + (-vp) * np.cos(ph)   # astropy: rotation has x*vy - y*vx < 0
gc = SkyCoord(x=x * u.kpc, y=y * u.kpc, z=zg * u.kpc, v_x=vx * u.km / u.s, v_y=vy * u.km / u.s, v_z=vz * u.km / u.s, frame=fr)
ic = gc.transform_to("icrs")
ra, dec, dist = ic.ra.deg, ic.dec.deg, ic.distance.to_value(u.kpc)
pmra, pmdec, rv = ic.pm_ra_cosdec.to_value(u.mas / u.yr), ic.pm_dec.to_value(u.mas / u.yr), ic.radial_velocity.to_value(u.km / u.s)
ids = (np.int64(4_000_000_000_000_000_000) + rng.choice(10**17, N, replace=False).astype(np.int64)) * 1  # 19-digit ids
assert all(float(i) != i or True for i in ids[:3])
nchg = int(sum(int(float(i)) != int(i) for i in ids))
cols = dict(GAIAEDR3_SOURCE_ID_x=ids, GAIAEDR3_PMRA=pmra.astype(">f4"), GAIAEDR3_PMDEC=pmdec.astype(">f4"),
            GAIAEDR3_PMRA_ERROR=np.full(N, 0.05, ">f4"), GAIAEDR3_PMDEC_ERROR=np.full(N, 0.05, ">f4"),
            pmra_pmdec_corr=np.full(N, 0.1, ">f4"), RA=ra, DEC=dec, ra_g3=ra, dec_g3=dec,
            GAIAEDR3_PHOT_G_MEAN_MAG=np.full(N, 14.0, ">f4"), RGC=Rg, spec_parallax=1 / dist,
            spec_parallax_err=0.05 / dist, VHELIO_AVG=rv, VERR=np.full(N, 0.1), ALPHA_M=np.zeros(N), vr=vR, vphi=-vp, vz=vz)
cat = os.path.join(W, "synthetic_ou.fits")
fits.BinTableHDU(Table(cols)).writeto(cat, overwrite=True)

# ---- fake DR4 tables. Cases by star index (documented in AUDIT.md):
CASE = {}
def put(name, idx): [CASE.setdefault(int(i), name) for i in idx]
put("A_gs_pm_null_as_ok", range(0, 10)); put("B_null_both", range(10, 15)); put("C_no_row", range(15, 20))
put("D_exact_tie", range(20, 25)); put("E_dist_tie_mag_break", range(25, 30)); put("F_gs_pm_zero", range(30, 35))
put("G_far_wrong_star", range(35, 40)); put("H_gs_corr_null", range(40, 45)); put("I_dup_zero_sep_same_mag", range(45, 50))
put("J_magdiff_null_single", range(50, 52))
xm, gs, als = [], {}, {}
def pmrow(i, noise=0.01, zero=False):
    if zero: return [0.0, float(pmdec[i]), 0.06, 0.06, 0.1]
    return [float(pmra[i] + rng.normal(0, noise)), float(pmdec[i] + rng.normal(0, noise)), 0.03, 0.03, 0.12]
NULL5 = [None] * 5
for i in range(N):
    s = int(ids[i]); c = CASE.get(i)
    if c == "C_no_row": continue
    if c in ("D_exact_tie", "I_dup_zero_sep_same_mag"):
        a, b = s + 1, s + 2
        xm += [(a, s, 0.0 if c.startswith("I") else 3.5, 0.02), (b, s, 0.0 if c.startswith("I") else 3.5, 0.02)]
        p = pmrow(i); gs[a] = p; gs[b] = p; continue
    if c == "E_dist_tie_mag_break":
        a, b = s + 1, s + 2; xm += [(a, s, 3.5, 0.30), (b, s, 3.5, -0.05)]; gs[a] = [9.9, 9.9, 0.03, 0.03, 0.1]; gs[b] = pmrow(i); continue
    if c == "G_far_wrong_star":
        a = s + 7; xm += [(a, s, 900.0, 1.8)]; gs[a] = [float(pmra[i]) + 6.0, float(pmdec[i]) - 6.0, 0.03, 0.03, 0.1]; continue
    xm.append((s, s, 1.0, None if c == "J_magdiff_null_single" else 0.02))
    if c == "A_gs_pm_null_as_ok": gs[s] = [None, None, 0.03, 0.03, None]; als[s] = pmrow(i, 0.02)
    elif c == "B_null_both": gs[s] = NULL5; als[s] = NULL5
    elif c == "F_gs_pm_zero": gs[s] = pmrow(i, zero=True)
    elif c == "H_gs_corr_null": p = pmrow(i); p[4] = None; gs[s] = p; als[s] = pmrow(i, 0.02)
    else: gs[s] = pmrow(i)

def mk(colvals, dtypes):
    t = Table()
    for (name, vals), dt in zip(colvals, dtypes):
        m = [v is None for v in vals]; arr = np.array([0 if v is None else v for v in vals], dtype=dt)
        t[name] = MaskedColumn(arr, mask=m)
    return t

NQ = {"n": 0, "tables": set()}
def launch_job(q):
    NQ["n"] += 1
    m = re.match(r"SELECT (.*) FROM (\S+) AS t WHERE t\.(\w+) IN \((.*)\)$", q); assert m, q
    cols = [c.strip()[2:] for c in m.group(1).split(",")]; tab, key = m.group(2), m.group(3)
    want = [int(v) for v in m.group(4).split(",")]; NQ["tables"].add(tab)
    if tab == "gaiadr4.dr3_neighbourhood":
        S = set(want); rows = [r for r in xm if r[1] in S]
        full = dict(source_id=[r[0] for r in rows], dr3_source_id=[r[1] for r in rows],
                    angular_distance=[r[2] for r in rows], magnitude_difference=[r[3] for r in rows])
        dts = dict(source_id=np.int64, dr3_source_id=np.int64, angular_distance=np.float32, magnitude_difference=np.float32)
    else:
        src = gs if tab == "gaiadr4.gaia_source" else als
        keep = [w for w in want if w in src]
        full = dict(source_id=keep, **{k: [src[w][j] for w in keep] for j, k in enumerate(("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr"))},
                    ra=[0.0] * len(keep), dec=[0.0] * len(keep), phot_g_mean_mag=[14.0] * len(keep))
        dts = dict(source_id=np.int64, pmra=np.float64, pmdec=np.float64, pmra_error=np.float32, pmdec_error=np.float32,
                   pmra_pmdec_corr=np.float32, ra=np.float64, dec=np.float64, phot_g_mean_mag=np.float32)
    t = mk([(c, full[c]) for c in cols], [dts[c] for c in cols])
    return types.SimpleNamespace(get_results=lambda: t)

fake = types.ModuleType("astroquery.gaia"); fake.Gaia = types.SimpleNamespace(launch_job=launch_job, ROW_LIMIT=50)
sys.modules["astroquery"] = types.ModuleType("astroquery"); sys.modules["astroquery.gaia"] = fake

spec = importlib.util.spec_from_file_location("spm1", os.path.join(REPO, "closure_2026_12_01/SPM1/spm1_fetch_pm.py"))
spm1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(spm1)
out = os.path.join(W, "fetch_out")
print(f"[test] synthetic ids changed by float64: {nchg} of {N}")
rc = spm1.main(["--catalog", cat, "--release", "dr4", "--out-dir", out, "--owner-go-recorded", "synthetic offline test"])
print(f"[test] spm1 exit {rc}; fake archive queries {NQ['n']}; tables {sorted(NQ['tables'])}")
rep = json.load(open(os.path.join(out, "spm1_dr4_report.json")))
import csv
rows = {int(r["source_id"]): r for r in csv.DictReader(open(os.path.join(out, "sb1_pm_dr4.csv")))}
for name in sorted(set(CASE.values())):
    idx = [i for i, c in CASE.items() if c == name]
    got = [rows.get(int(ids[i])) for i in idx]
    desc = "; ".join("dropped" if g is None else f"pmra {float(g['pmra']):+.3f} (DR3 {pmra[i]:+.3f}) table {g['pm_table']} dr4id {'same' if int(g['dr4_source_id']) == int(ids[i]) else 'other'} dist {g['ang_dist']} magdiff {g['mag_diff']}"
                    for i, g in list(zip(idx, got))[:2])
    print(f"[test] case {name}: written {sum(g is not None for g in got)}/{len(idx)}  e.g. {desc}")
print("[test] A2.6 counts:", json.dumps(rep["counts"]))
# ---- the curve on the file, in the scratch copy (writes sb1_dr4.* next to the scratch copy only)
sb = os.path.join(REPO, "closure_2026_11_25/SB1_self_built_dr4_curve")
p = subprocess.run([sys.executable, "-B", os.path.join(sb, "sb1_curve_a2.py"), "--catalog", cat, "--run", "dr4", "--pm",
                    os.path.join(out, "sb1_pm_dr4.csv")], capture_output=True, text=True)
print("[test] sb1_curve_a2 exit", p.returncode); print("\n".join("   " + l for l in p.stdout.splitlines()[:6])); print(p.stderr[-800:])
sbj = json.load(open(os.path.join(sb, "sb1_dr4.json")))
print(f"[test] sb1 bins {len(sbj['R'])}, R {sbj['R'][0]:.2f}..{sbj['R'][-1]:.2f}, n_disc {sbj['n_disc']}")
p = subprocess.run([sys.executable, "-B", os.path.join(REPO, "closure_2026_12_01/SMF1/smf1_build.py"), "--run", "dr4", "--input",
                    os.path.join(sb, "sb1_dr4.json"), "--out-dir", os.path.join(W, "smf1_out")], capture_output=True, text=True)
print("[test] smf1 exit", p.returncode, p.stdout.strip(), p.stderr[-500:])
mf = os.path.join(W, "smf1_out", "sb1_dr4_mwb1.json"); A = json.load(open(mf))
print(f"[test] measurement file: id {A['id']!r}, gaia_release {A['gaia_release']}, R0 {A['R0_kpc']}, max R {max(A['curve']['R']):.2f}, "
      f"all sigma finite {all(np.isfinite(A['curve']['sigma_stat']))}")
for scr in ("closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py", "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py"):
    p = subprocess.run([sys.executable, "-B", os.path.join(REPO, scr), "--score", mf], capture_output=True, text=True, cwd=W)
    print(f"[test] {os.path.basename(scr)} --score (synthetic, scratch copy) exit {p.returncode}")
    print("\n".join("   " + l[:300] for l in p.stdout.splitlines()[-6:])); print(p.stderr[-600:])
