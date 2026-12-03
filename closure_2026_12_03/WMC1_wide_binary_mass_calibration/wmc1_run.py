# WMC1 run (criteria FROZEN_CRITERIA.md, commit 68bcc13d89). POST HOC, information only. Read-only on every input.
# kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
import sys, csv, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(ROOT, "prep_2026", "gaia_dr4_prep"))
sys.path.insert(0, os.path.join(ROOT, "dr4_push_2026_11_05", "DP8_release_path_wiring"))
import wide_binary_pipeline as wbp
import dp8_sepbins as dp8

MUTANT = os.environ.get("WMC1_MUTANT", "")          # "sign" -> r -> 1/r on the data (mutant M1)
REL = os.path.join(ROOT, "dr4_push_2026_11_05", "DP3_release_day", "release_2026_12_02")
G = 6.674e-11; MS = 1.989e30; AU = 1.496e11
FOOT = {"canonical": 9.36e-11, "alt": 1.13e-10}
EDGES = [2, 3, 5, 7, 10, 15, 20, 30]; VTCAP = 6.0; B = 400

# ---------- data ----------
rows = list(csv.DictReader(open(os.path.join(REL, "wide_binaries_dr4.csv"))))
f = lambda k: np.array([float(r[k]) for r in rows])
s = f("sep_kAU"); vp = f("v_perp_kms"); M1 = f("M1_msun"); M2 = f("M2_msun"); d = f("d_pc")
id1 = np.array([int(r["source_id1"]) for r in rows]); id2 = np.array([int(r["source_id2"]) for r in rows])
Mt = M1 + M2
vt = vp * 1e3 / np.sqrt(G * Mt * MS / (s * 1e3 * AU))
z = np.load(os.path.join(REL, "stage_A_nss0.npz"))
sid = z["source_id"]; o = np.argsort(sid); sids = sid[o]; gm = z["phot_g_mean_mag"][o]
def gmag(ids):
    i = np.searchsorted(sids, ids); i = np.minimum(i, len(sids) - 1)
    assert np.all(sids[i] == ids), "unmatched source_id"
    return gm[i]
MG1 = gmag(id1) + 5 - 5 * np.log10(d); MG2 = gmag(id2) + 5 - 5 * np.log10(d)
chk = max(np.max(np.abs(wbp.mass_of_MG(MG1) / M1 - 1)), np.max(np.abs(wbp.mass_of_MG(MG2) / M2 - 1)))

# ---------- model (DP8 registered population, unchanged) ----------
pop, ms, mvt = dp8.model_population(); mM = pop["M_obs"]

# ---------- BMS1 r(M_G) ----------
bj = json.load(open(os.path.join(ROOT, "closure_2026_12_02", "BMS1_binary_mass_scale_and_veto", "partA_dr4.json")))
def table(key):
    bb = [b for b in bj[key]["bins"] if b.get("mu") is not None and b.get("sigma_mu") is not None]
    return (np.array([b["MG_mean"] for b in bb]), np.array([b["mu"] for b in bb]), np.array([b["sigma_mu"] for b in bb]),
            [(b["lo"], b["hi"]) for b in bb])
def r_of(MG, xs, mus): return np.exp(np.interp(MG, xs, mus))   # flat beyond the end bins

# ---------- statistic ----------
def rb_bins(vtd, dsel, msel, u, mu, edges, boot=True, seed=11, idx=None):
    rng = np.random.default_rng(seed); out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        a = dsel & (u >= lo) & (u < hi) & (vtd < VTCAP); bm = msel & (mu >= lo) & (mu < hi) & (mvt < VTCAP)
        if a.sum() < 30: out.append(None); continue
        v = vtd[a]; m0 = np.median(mvt[bm]); r = np.median(v) / m0 - 1
        e = np.median(v[rng.integers(0, len(v), (B, len(v)))], axis=1).std(ddof=1) / m0 if boot else np.nan
        out.append((r, e, a.sum()))
    return out
def combine(A, Bh, W=None):
    num = den = 0.0; nlo = nb = 0; ws = []
    for k, (a, b) in enumerate(zip(A, Bh)):
        if a is None or b is None: ws.append(None); continue
        w = 1 / (a[1] ** 2 + b[1] ** 2) if W is None else W[k]
        if w is None: continue
        ws.append(w); num += w * (a[0] - b[0]); den += w; nb += 1; nlo += a[0] > b[0]
    return num / den, den ** -0.5 if W is None else np.nan, nlo, nb, ws
def D_stat(vtd, Md, msel_all=None, mode="s", a0=None, boot=True, W=None, dsel_all=None):
    c = np.median(Md)
    dall = np.ones(len(vtd), bool) if dsel_all is None else dsel_all
    if mode == "s": u, mu, ed = s, ms, EDGES
    else:
        rM = lambda M: np.sqrt(G * M * MS / a0) / (AU * 1e3); u = s / rM(Md); mu = ms / rM(mM); ed = [e / rM(c) for e in EDGES]
    lo = rb_bins(vtd, dall & (Md < c), mM < c, u, mu, ed, boot); hi = rb_bins(vtd, dall & (Md >= c), mM >= c, u, mu, ed, boot)
    return combine(lo, hi, W), c
def corrected(xs, mus, sign=1.0, keep=None):
    r1 = r_of(MG1, xs, mus) ** sign; r2 = r_of(MG2, xs, mus) ** sign
    Mc = M1 * r1 + M2 * r2
    return vt * np.sqrt(Mt / Mc), Mc

lines = []; P = lambda x: (print(x), lines.append(x))
P(f"WMC1 run. mutant={MUTANT or 'none'}. N data {len(s)}, model {len(ms)}. mass_of_MG(M_G) vs catalogue max rel diff {chk:.1e}")
P(f"data M_G: faint star M_G > 9 in {np.mean(np.maximum(MG1, MG2) > 9):.1%} of pairs; median star M_G {np.median(np.r_[MG1, MG2]):.2f}")
xs, mus, sig, bins = table("primary_per_component")
P("BMS1 primary r(M_G) nodes: " + ", ".join(f"{x:.2f}:{m:+.3f}+-{e:.3f}" for x, m, e in zip(xs, mus, sig)))
sign = -1.0 if MUTANT == "sign" else 1.0

(Db, eb, nlb, nbb, Wb), cb = D_stat(vt, Mt)
vtc, Mc = corrected(xs, mus, sign)
(Da, ea_boot, nla, nba, Wa), ca = D_stat(vtc, Mc)
P(f"K1 D_before = {Db:+.4f} +- {eb:.4f} (lo>hi {nlb}/{nbb}), split at {cb:.4f}; AST1 +0.061 -> {'PASS' if abs(Db-0.061)<=0.003 else 'FAIL'}")
P(f"D_after (central) = {Da:+.4f} +- {ea_boot:.4f} boot (lo>hi {nla}/{nba}), split at {ca:.4f}")
# calibration draws
rng = np.random.default_rng(20261203); Dd = []
for k in range(200):
    mk = mus + sig * rng.standard_normal(len(mus)); v2, M2c = corrected(xs, mk, sign)
    Dd.append(D_stat(v2, M2c, boot=False, W=Wa)[0][0])
Dd = np.array(Dd); scal = Dd.std(ddof=1)
# paired bootstrap of R
rngp = np.random.default_rng(7); Rp = []
for k in range(200):
    i = rngp.integers(0, len(s), len(s)); sel = np.bincount(i, minlength=len(s)) > 0
    # weighted-by-multiplicity is approximated by the unique-set resample (median-based statistic)
    Rp.append(D_stat(vt, Mt, boot=False, W=Wb, dsel_all=sel)[0][0] - D_stat(vtc, Mc, boot=False, W=Wa, dsel_all=sel)[0][0])
spair = np.std(Rp, ddof=1)
sR = max(scal, spair); sa = np.hypot(ea_boot, scal); R = Db - Da
P(f"sigma_cal {scal:.4f}, paired-bootstrap sigma_R {spair:.4f} -> sigma_R {sR:.4f}; sigma_after {sa:.4f}")
P(f"R = D_before - D_after = {R:+.4f} +- {sR:.4f} ({R/sR:+.1f} sigma); D_after/sigma_after = {Da/sa:+.2f}")
if R >= 2 * sR: word = "EXPLAINED" if abs(Da) < 2 * sa else "PARTLY EXPLAINED"
else: word = "NOT EXPLAINED" + (" (MADE WORSE)" if (Da - Db) >= 2 * sR else "")
P(f"WORD (both footings, fixed s; a0 does not enter): {word}")

# secondary: fixed s / r_M, per footing
for fn, a0 in FOOT.items():
    (x0, e0, *_), _ = D_stat(vt, Mt, mode="x", a0=a0); (x1, e1, *_), _ = D_stat(vtc, Mc, mode="x", a0=a0)
    P(f"[{fn}] fixed s/r_M: D_before {x0:+.4f} +- {e0:.4f}, D_after {x1:+.4f} +- {e1:.4f}")
# variants
keep = (MG1 <= 9) & (MG2 <= 9)
(v1b, e1b, *_), _ = D_stat(vt, Mt, dsel_all=keep); (v1a, e1a, *_), _ = D_stat(vtc, Mc, dsel_all=keep)
P(f"V1 (pairs with both M_G <= 9, N {keep.sum()}): D_before {v1b:+.4f} +- {e1b:.4f}, D_after {v1a:+.4f} +- {e1a:.4f}")
xs2, mus2, _, _ = table("secondary_system_light"); v2c, M2c = corrected(xs2, mus2, sign)
(v2a, e2a, *_), _ = D_stat(v2c, M2c)
P(f"V2 (system-light r(M_G)): D_after {v2a:+.4f} +- {e2a:.4f}")
allm = np.ones(len(ms), bool); alld = np.ones(len(s), bool)
def overall(vtd):
    A = rb_bins(vtd, alld, allm, s, ms, EDGES); w = np.array([1 / a[1] ** 2 for a in A if a]); r = np.array([a[0] for a in A if a])
    return (w * r).sum() / w.sum(), w.sum() ** -0.5
o0 = overall(vt); o1 = overall(vtc)
P(f"V3 overall weighted mean r_b: before {o0[0]:+.4f} +- {o0[1]:.4f}, after {o1[0]:+.4f} +- {o1[1]:.4f}")
json.dump(dict(mutant=MUTANT, D_before=Db, sD_before=eb, D_after=Da, sD_after_boot=ea_boot, sigma_cal=scal, sigma_pair=spair,
               R=R, sigma_R=sR, word=word, V1=[v1b, v1a], V2=v2a, V3=[o0, o1]),
          open(os.path.join(HERE, f"wmc1_results{'_MUT_'+MUTANT if MUTANT else ''}.json"), "w"), indent=1, default=float)
P("kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory.")
