"""EFH1 steps 1-2 (AMENDMENT_A1.md, origin 72910fbb1a): per-galaxy external fields from the record's 2M++ + MCXC
estimator, the same call for HUDs and SPARC, then G10c / G10a / G10b with the exact AQUAL + EFE table of step 0.

Read only: step 0's efh1.json (table and rows), the sibling gext_vectors_2026 estimator and its inputs, RAW10 samples
and table, RHC1 table, SRF2's PD1 capture (srf2_core.Data).  No network.  Adopts nothing; changes no gate word;
kappa = 1/2 and 5.41 FITTED; footings never pooled; readings A and B never pooled.

Usage: OMP_NUM_THREADS=1 nice -n 15 python3 -I -B efh1_grade.py [MUTATE] [full]  ->  efh1_grade[_fullmode][_MUTATE].out / .json
(D3: default estimator mode ks115, the gated primary that wrote gext_vectors.csv; "full" = the first run)
"""
import os, sys, csv, json, math, io, contextlib, resource
import numpy as np
from scipy.interpolate import RegularGridInterpolator

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
GXV = os.path.abspath(os.path.join(REPO, "..", "gext_vectors_2026"))
MUT = "MUTATE" in sys.argv[1:]
MODE = "full" if "full" in sys.argv[1:] else "ks115"      # D3: ks115 = the gated mode that wrote gext_vectors.csv
TAG = "efh1_grade" + ("_fullmode" if MODE == "full" else "") + ("_MUTATE" if MUT else "")
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)
CHK = {}
def check(k, ok, msg):
    CHK[k] = dict(ok=bool(ok), msg=msg); P(f"{k} {'PASS' if ok else 'FAIL'}  {msg}")

A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTS = ("canonical", "alt"); READS = ("A", "B")
A0_CHAE = 1.2e-10
def nu(y): y = np.maximum(np.asarray(y, float), 1e-300); return 0.5 + np.sqrt(0.25 + 1.0 / y)

# ------------------------------------------------------------------ step 0 table (exact AQUAL + EFE)
S0 = json.load(open(os.path.join(HERE, "efh1.json")))
YG = np.array(S0["table"]["y"]); XG = np.array(S0["table"]["x"]); LS = np.array(S0["table"]["logS"])
_I = RegularGridInterpolator((np.log10(YG), np.log10(XG)), LS, method="linear")
def logS(y, xe):
    """vectorised twin of efh1.logS: y clamped to the grid; x_e < grid min linear in x_e; x_e = 0 -> 0."""
    y = np.asarray(y, float); xe = np.broadcast_to(np.asarray(xe, float), y.shape)
    ly = np.clip(np.log10(np.where(np.isfinite(y) & (y > 0), y, YG[-1])), np.log10(YG[0]), np.log10(YG[-1]))
    lx = np.log10(np.clip(xe, XG[0], XG[-1]))
    v = _I(np.stack([ly, lx], -1))
    v = np.where(xe < XG[0], _I(np.stack([ly, np.full_like(ly, np.log10(XG[0]))], -1)) * xe / XG[0], v)
    return np.where(xe > 0, v, 0.0)
# twin check against step 0's scalar interpolant on its own rows
tw = []
for f in FOOTS:
    for r in S0["rows"][f]["S_HUD"][:20]:
        xn = r["xn10"]
        if isinstance(xn, (int, float)) and 0 < xn < XG[-1]:
            tw.append(abs((r["dl"] - float(logS(r["y"], xn).item())) - (-0.10)))
check("K-twin", max(tw) <= 2e-3, f"vectorised log S reproduces step 0's x_need rows: max |Delta - line| {max(tw):.1e} over {len(tw)} rows")

# ------------------------------------------------------------------ estimator (read only)
sys.path.insert(0, os.path.join(GXV, "src"))
with contextlib.redirect_stdout(io.StringIO()):
    from gext_estimator import GextEstimator  # noqa: E402
RAWD = os.path.join(GXV, "data", "raw")
with contextlib.redirect_stdout(io.StringIO()):
    EST = GextEstimator(os.path.join(RAWD, "2mpp_vizier.tsv"), os.path.join(RAWD, "mcxc.tsv"), gas=True,
                        ez_sqrt=False, c115_weight=False, catalog_mode=MODE)
P(f"estimator mode {MODE}: 2M++ sources {EST.n_gal}, MCXC clusters {EST.n_clu}")
def efield(ra, dec, D):
    mx = EST.eN_at(ra, dec, D, completeness=True, missing_baryons_x8=True)["eN"]
    no = EST.eN_at(ra, dec, D, completeness=False, missing_baryons_x8=False)["eN"]
    return float(mx), float(no)          # Chae unit 1.2e-10

def load_sparc_pos():
    rows = {}
    for ln in open(os.path.join(RAWD, "sparc_table1_vizier.tsv")):
        if ln.startswith("#") or not ln.strip(): continue
        p = ln.rstrip("\n").split("\t")
        if len(p) < 9: continue
        try: D = float(p[1]); ra = float(p[7]); dec = float(p[8])
        except ValueError: continue
        rows[p[0].strip()] = dict(D=D, ra=ra, dec=dec)
    return rows
SPOS = load_sparc_pos()
FIELD = {}
for nm, s in SPOS.items():
    FIELD[nm] = dict(kind="sparc", D=s["D"], e=efield(s["ra"], s["dec"], s["D"]))
# K-S: reproduce gext_vectors.csv
ks = []
for x in csv.DictReader(open(os.path.join(GXV, "data", "gext_vectors.csv"))):
    if x["name"] in FIELD: ks.append(abs(math.log10(FIELD[x["name"]]["e"][0]) - float(x["log_eN_maxclu"])))
check("K-S", len(ks) >= 150 and max(ks) <= 5.01e-6, f"(D4 tolerance: the CSV prints 5 decimals) SPARC maxclu log e vs gext_vectors.csv: max |diff| {max(ks):.1e} over {len(ks)} galaxies")

SAMP = {x["name"]: x for x in json.load(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "samples.json")))}
R10D = {x["name"]: float(x["D"]) for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_table.csv")))}
RHD = {x["name"]: float(x["D_Mpc"]) for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09", "RHC1_resolved_hud_kinematics", "rhc1_table.csv")))}
for nm, s in SAMP.items():
    if s["kind"] == "sparc": continue
    if nm in R10D: D = R10D[nm] * 70.0 / 73.0; src = "RAW10 D x 70/73"
    elif nm in RHD: D = RHD[nm]; src = "RHC1 D_Mpc (D2)"
    else: continue
    FIELD[nm] = dict(kind=s["kind"], D=D, Dsrc=src, e=efield(s["ra"], s["dec"], D))

def xe_of(nm, foot, read, var="maxclu", offset=0.0):
    if nm not in FIELD: return None
    e = FIELD[nm]["e"][0 if var == "maxclu" else 1] * 10 ** offset * A0_CHAE / A0[foot]
    if MUT: e *= 100.0
    return float(e if read == "A" else e * nu(e))

# field distributions, like for like
P("\nfield distributions (actual field x_e in footing a0; maxclu; median / p05 / p95)")
for foot in FOOTS:
    for read in READS:
        h = [xe_of(n, foot, read) for n, v in FIELD.items() if v["kind"] == "hud"]
        s = [xe_of(n, foot, read) for n, v in FIELD.items() if v["kind"] == "sparc"]
        P(f"[{foot} {read}] HUD n {len(h)}: {np.median(h):.4f} / {np.percentile(h, 5):.4f} / {np.percentile(h, 95):.4f};  "
          f"SPARC n {len(s)}: {np.median(s):.4f} / {np.percentile(s, 5):.4f} / {np.percentile(s, 95):.4f}")

# ------------------------------------------------------------------ G10c rows (step 0 rows, joined by name)
def base(nm): return nm.replace(" (RHC1)", "").replace(" (LAW2 row)", "").replace(" (RHC1 Gault cube)", "")
def g10c(foot, read, var="maxclu", offset=0.0, zero=False):
    out = {}
    for key in ("S_HUD", "S_RHC1", "S_114905"):
        d, miss = [], 0
        for r in S0["rows"][foot][key]:
            xe = 0.0 if zero else xe_of(base(r["name"]), foot, read, var, offset)
            if xe is None: miss += 1; continue
            d.append(r["dl"] - float(logS(r["y"], xe)))
        out[key] = dict(n=len(d), missing=miss, median=float(np.median(d)) if d else math.nan, rows=d)
    rng = np.random.default_rng(20261209); D = np.array(out["S_HUD"]["rows"])
    bm = np.median(D[rng.integers(0, D.size, (4000, D.size))], axis=1)
    out["S_HUD"]["ci95"] = [float(np.percentile(bm, 2.5)), float(np.percentile(bm, 97.5))]
    return out

# ------------------------------------------------------------------ G10a / G10b: SRF2's PD1 capture
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "SRF2_speed_free_symbolic_regression"))
with contextlib.redirect_stdout(io.StringIO()):
    import srf2_core as SC  # noqa: E402
    DD = SC.Data(mut=False)
CAT = SC.K.load_sparc_cat()
vfl = np.array([CAT[n]["Vflat"] for n in DD.names_sp]); good = np.array([CAT[n]["Q"] <= 2 and CAT[n]["inc"] >= 30 for n in DD.names_sp])
LO, HI = good & (vfl > 0) & (vfl < 100), good & (vfl > 150)
QX11_T = {"canonical": 0.170, "alt": 0.090}
def g10b_word(t, foot):   # AGE1's, verbatim logic
    fb = abs(QX11_T[foot]) <= 0.15; ok = abs(t) <= 0.15
    if fb: return "PASSES" if ok else "FAILS (worse than form B)"
    return "PASSES" if ok else ("FAILS (as form B)" if abs(t) <= abs(QX11_T[foot]) + 1e-12 else "FAILS (worse than form B)")
def pd1(foot, xes):
    new, wn, ups = [], [], []
    for i, g in enumerate(DD.P[foot]):
        xe = xes[i]
        sh = np.where(g["OK"] & g["valid"], -logS(g["y"], xe), 0.0) if xe > 0 else np.zeros_like(g["r0"])
        s2 = (g["W"] * sh ** 2).sum(0); cr = (2 * g["W"] * g["r0"] * sh).sum(0)
        with np.errstate(divide="ignore", invalid="ignore"):
            kn = int(np.argmin((g["E0"] + s2 + cr) / np.maximum(g["EN"], 1e-300)))
        new.append(g["E0"][kn] + s2[kn] + cr[kn]); wn.append(g["EN"][kn]); ups.append(DD.UPS[kn])
    u = np.array(ups, float)
    return float(np.sqrt(sum(new) / sum(wn))), float(np.median(u)), u
BASE = {}
for foot in FOOTS:
    rms0, um0, u0 = pd1(foot, np.zeros(len(DD.names_sp)))
    BASE[foot] = dict(rms=rms0, um=um0, t0=float(np.median(u0[LO]) - np.median(u0[HI])))
def g10ab(foot, read, var="maxclu", offset=0.0):
    xes, miss = [], 0
    for nm in DD.names_sp:
        x = xe_of(nm, foot, read, var, offset)
        if x is None: miss += 1; x = 0.0
        xes.append(x)
    rms, um, u = pd1(foot, np.array(xes))
    t = QX11_T[foot] + (float(np.median(u[LO]) - np.median(u[HI])) - BASE[foot]["t0"])
    w = "PASSES" if (rms <= 0.066 and 0.5 <= um <= 0.8) else "FAILS"
    return dict(rms=rms, um=um, word=w, t=t, g10b=g10b_word(t, foot), no_position=miss,
                g10d_dU_dex=float(math.log10(um / BASE[foot]["um"])))

# ------------------------------------------------------------------ K0
for foot, rec_h, rec_a in (("canonical", -0.507, 0.05627), ("alt", -0.545, 0.05583)):
    z = g10c(foot, "A", zero=True)["S_HUD"]["median"]
    check(f"K0 {foot}", abs(z - rec_h) <= 0.001 and abs(BASE[foot]["rms"] - rec_a) <= 5e-4 and 0.5 <= BASE[foot]["um"] <= 0.8,
          f"x_e = 0: HUD median {z:+.4f} (record {rec_h}); PD1 rms {BASE[foot]['rms']:.5f} (record {rec_a}), median U {BASE[foot]['um']:.2f}")

# ------------------------------------------------------------------ grades and words
RES = {}
P("\n| footing | reading | HUD median [95 %] | shift | RHC1 median | AGC 114905 rows | G10a rms / median U | G10a | G10b t | G10b | G10d dU dex | word |")
P("|---|---|---|---|---|---|---|---|---|---|---|---|")
for foot in FOOTS:
    h0 = g10c(foot, "A", zero=True)["S_HUD"]["median"]
    for read in READS:
        c = g10c(foot, read); a = g10ab(foot, read)
        hm = c["S_HUD"]["median"]; sh = hm - h0
        reach = hm >= -0.10
        word = ("EFE CLOSES G10c" if (reach and a["word"] == "PASSES") else
                (f"MOVES ({sh:+.3f} dex)" if (sh >= 0.10 and a["word"] == "PASSES") else "NO"))
        RES[f"{foot}/{read}"] = dict(g10c={k: {kk: vv for kk, vv in v.items() if kk != "rows"} for k, v in c.items()},
                                     agc114905=c["S_114905"]["rows"], g10ab=a, shift=sh, word=word)
        P(f"| {foot} | {read} | {hm:+.3f} [{c['S_HUD']['ci95'][0]:+.3f}, {c['S_HUD']['ci95'][1]:+.3f}] | {sh:+.3f} | "
          f"{c['S_RHC1']['median']:+.3f} | {', '.join(f'{x:+.3f}' for x in c['S_114905']['rows'])} | {a['rms']:.4f} / {a['um']:.2f} | "
          f"{a['word']} | {a['t']:+.3f} | {a['g10b']} | {a['g10d_dU_dex']:+.3f} | **{word}** |")
P("(FRIDA: no positions on disk -> NOT GRADED here.)")

P("\nsweeps (information; HUD median, shift, G10a)")
SW = {}
for foot in FOOTS:
    h0 = g10c(foot, "A", zero=True)["S_HUD"]["median"]
    for read in READS:
        for var, off in (("maxclu", 0.1), ("noclu", 0.0)):
            c = g10c(foot, read, var, off); a = g10ab(foot, read, var, off)
            SW[f"{foot}/{read}/{var}/{off}"] = dict(hud=c["S_HUD"]["median"], g10a=a)
            P(f"[{foot} {read} {var}{' +0.1 dex' if off else ''}] HUD {c['S_HUD']['median']:+.3f} (shift {c['S_HUD']['median'] - h0:+.3f}); "
              f"G10a {a['word']} rms {a['rms']:.4f} U {a['um']:.2f}; G10b t {a['t']:+.3f}")

if MUT:
    for foot in FOOTS:
        h0 = g10c(foot, "A", zero=True)["S_HUD"]["median"]; hA = g10c(foot, "A")["S_HUD"]["median"]
        check(f"MUTATE {foot}", hA - h0 > 0.3, f"fields x 100, reading A: HUD median {h0:+.3f} -> {hA:+.3f}")

# per-HUD field and its x_need (step 0), for the record
PER = []
for f in FOOTS:
    for r in S0["rows"][f]["S_HUD"]:
        nm = r["name"]; PER.append(dict(foot=f, name=nm, x_A=xe_of(nm, f, "A"), x_B=xe_of(nm, f, "B"), xn10=r["xn10"], dl=r["dl"]))
for f in FOOTS:
    pr = [p for p in PER if p["foot"] == f]
    for read in READS:
        k = "x_A" if read == "A" else "x_B"
        rat = [ (p["xn10"] if isinstance(p["xn10"], (int, float)) else math.inf) / p[k] for p in pr if p[k]]
        P(f"[{f} {read}] per HUD x_need(-0.10) / own field: median {np.median(rat):.3g}; HUDs whose own field reaches: "
          f"{sum(1 for x in rat if x <= 1)} of {len(rat)}")

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
P(f"\npeak RSS {rss:.2f} GB")
json.dump(dict(results=RES, sweeps=SW, base=BASE, checks=CHK, fields={k: v for k, v in FIELD.items()}, per_hud=PER, peak_rss_gb=rss),
          open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=lambda o: str(o) if isinstance(o, float) and not math.isfinite(o) else float(o))
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
