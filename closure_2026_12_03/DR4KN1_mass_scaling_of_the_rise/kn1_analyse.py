#!/usr/bin/env python3
"""DR4KN1 analysis (FROZEN_CRITERIA.md sections 3-8; criteria a8fa3e3cb7): cell excess on the mass-class x separation grid,
the three descriptions and the free exponent p (path 1), the templates' exponents in this estimator, power, words and twins.
POST HOC, information only; changes no registered word.
  caffeinate -i nice -n 17 python3 -I -B kn1_analyse.py <catalogue U> <catalogue V> <scratch dir> [nproc]
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
No line here says data confirm, support, rule out or close anything."""
import sys, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import csv, hashlib, json, time  # noqa: E402
import multiprocessing as mp  # noqa: E402
import numpy as np  # noqa: E402
import kn1_common as K  # noqa: E402

SHA = {"U": "d33195d271bf28f6f961354b84cd1ad9417072f034d06aba1b6818313d07a199",
       "V": "f1e214a6aaa8221a1621f4629e2184fb207a02c422473bdb0d4349fa330060a3"}
NPAIRS = {"U": 23524, "V": 27418}
G_SI, MSUN, KAU = 6.674e-11, 1.989e30, 1.496e14       # the pipeline's constants (wide_binary_pipeline.py, ingest_csv)
SAMPLES = ("U", "V")
FOOTS = ("canonical", "alt")
TEMPLATES = ["H0tw", "TP6_canonical", "TP6_alt", "H2_canonical", "H2_alt", "COMP", "CC", "CHI"]
OWN = {"TP6_canonical": "ACCELERATION", "TP6_alt": "ACCELERATION", "H2_canonical": "ACCELERATION", "H2_alt": "ACCELERATION",
       "COMP": "ORBITAL SPEED", "CC": "ORBITAL SPEED", "CHI": "ORBITAL SPEED"}
CAL_K, POW_K = range(0, 20), range(20, 40)
RUWE_CLEAN = 1.0127
SEED_BOOT = 20261273
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s); print(s, flush=True)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def load_data(sample, cat):
    assert sha256(cat) == SHA[sample], f"{sample}: sha256 differs from the committed record"
    rows = list(csv.DictReader(open(cat)))
    assert len(rows) == NPAIRS[sample]
    f = lambda k: np.array([float(r[k]) for r in rows])
    s, v, M1, M2, d = f("sep_kAU"), f("v_perp_kms"), f("M1_msun"), f("M2_msun"), f("d_pc")
    M = M1 + M2
    vt = v * 1e3 / np.sqrt(G_SI * M * MSUN / (s * KAU))
    return dict(s=s, vt=vt, M=M, ruwe=f("ruwe_max"))


def load_sky(path):
    z = np.load(path)
    return dict(s=z["sk"].astype(float), vt=z["vt"].astype(float), M=z["Mt"].astype(float))


GLB = {}


def prep(sample, scr):
    cells = K.used_cells(sample)
    cls = cells // K.NB
    d = os.path.join(scr, f"skies_{sample}")
    refs = [load_sky(os.path.join(d, f"ref_H0_{k:03d}.npz")) for k in range(64)]
    meds = np.array([K.cell_stats(r["s"], r["vt"], r["M"], cells)[0] for r in refs])
    R = meds.mean(0)
    sig = (meds / R).std(0, ddof=1) * np.sqrt(1 + 1 / 64)
    GLB[sample] = dict(cells=cells, cls=cls, R=R, sig=sig, refs=refs, d=d)


def excess(sample, X, sel=None, mutate=False):
    g = GLB[sample]
    vt = X["vt"]
    if mutate:
        cid = K.cell_id(X["s"], X["M"])
        vt = np.where(cid == K.MUT_CELL, vt * K.MUT_FAC, vt)
    med, n, lm, ls = K.cell_stats(X["s"], vt, X["M"], g["cells"], sel)
    return med / g["R"] - 1.0, n, lm, ls


def fit_set(sample, X, mutate=False):
    g = GLB[sample]
    E, n, lm, ls = excess(sample, X, mutate=mutate)
    ok = np.isfinite(E) & (n > 0)
    r = K.pscan(E[ok], g["sig"][ok], lm[ok], ls[ok], g["cls"][ok])
    out = {k: v for k, v in r.items() if k != "prof"}
    out["prof"] = r["prof"]
    if mutate:
        bf = K.profile(E[ok], g["sig"][ok], lm[ok], ls[ok], g["cls"][ok], r["p"], full=True)
        j = int(np.flatnonzero(g["cells"][ok] == K.MUT_CELL)[0])
        out["mut_resid"] = float(bf["resid"][j]); out["mut_E"] = float(E[ok][j]); out["mut_z"] = float(E[ok][j] / g["sig"][ok][j])
    return out


def job(arg):
    sample, name, k, mutate = arg
    X = load_sky(os.path.join(GLB[sample]["d"], f"tpl_{name}_{k:03d}.npz"))
    r = fit_set(sample, X, mutate)
    return (sample, name, k, mutate), r


def main():
    catU, catV, scr = sys.argv[1], sys.argv[2], sys.argv[3]
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 5
    t0 = time.time()
    P("DR4KN1 analysis (criteria a8fa3e3cb7). POST HOC, information only. " + K.HDR)
    DATA = {"U": load_data("U", catU), "V": load_data("V", catV)}
    P("  samples: U and V sha256 verified against the committed records (V is DR4UX1's scratch copy, not rebuilt)")
    for S in SAMPLES:
        prep(S, scr)
    RES = dict(criteria="a8fa3e3cb7", pgrid=K.PGRID.tolist())

    # ------------------------------------------------------------ data
    P("\n[1] data cell excess E = median(vtilde) / mean of 64 Newton skies' medians - 1 (sigma from the skies; bootstrap sigma beside)")
    brng = np.random.default_rng(SEED_BOOT)
    RES["data"] = {}
    for S in SAMPLES:
        g = GLB[S]; X = DATA[S]
        E, n, lm, ls = excess(S, X)
        # bootstrap per cell (information)
        cid = K.cell_id(X["s"], X["M"]); okv = X["vt"] < K.VTCAP
        bsd = np.zeros(len(g["cells"]))
        for i, c in enumerate(g["cells"]):
            v = X["vt"][(cid == c) & okv]
            bm = np.median(v[brng.integers(0, len(v), (300, len(v)))], axis=1)
            bsd[i] = np.std(bm / g["R"][i], ddof=1)
        P(f"  sample {S}: {len(g['cells'])} cells")
        P("    class  " + " ".join(f"{K.SBINS[j]:>5.2f}" for j in range(K.NB)) + "   (bin lower edge, kAU)")
        tab = np.full((K.NK, K.NB), np.nan); tsg = np.full((K.NK, K.NB), np.nan)
        for i, c in enumerate(g["cells"]):
            tab[c // K.NB, c % K.NB] = E[i]; tsg[c // K.NB, c % K.NB] = g["sig"][i]
        for kk in range(K.NK):
            P(f"    K{kk + 1} E   " + " ".join(f"{x:+.3f}" if np.isfinite(x) else "   -  " for x in tab[kk]))
            P(f"    K{kk + 1} sig " + " ".join(f"{x:.3f} " if np.isfinite(x) else "   -  " for x in tsg[kk]))
        P(f"    bootstrap / sky sigma: median ratio {np.median(bsd / g['sig']):.3f} (range {np.min(bsd / g['sig']):.2f}-{np.max(bsd / g['sig']):.2f})")
        r = K.pscan(E, g["sig"], lm, ls, g["cls"])
        bf = {nm: K.profile(E, g["sig"], lm, ls, g["cls"], p, full=True) for nm, p in (("acc", 0.5), ("spd", 1.0), ("sep", 0.0), ("free", r["p"]))}
        RES["data"][S] = dict(E=E.tolist(), sig=g["sig"].tolist(), boot_sig=bsd.tolist(), n=n.tolist(), lm=lm.tolist(), ls=ls.tolist(),
                              cells=g["cells"].tolist(), fit={k: v for k, v in r.items() if k != "prof"}, prof=r["prof"].tolist(),
                              best={nm: dict(chi2=b["chi2"], z0=b["z0"], A=b["A"], off=b["off"]) for nm, b in bf.items()})
        dof = len(E) - 7
        P(f"    chi2 (dof {dof} at fixed p): ACCELERATION (p 1/2) {r['chi2_acc']:.2f}; ORBITAL SPEED (p 1) {r['chi2_spd']:.2f}; "
          f"SEPARATION ONLY (p 0) {r['chi2_sep']:.2f}; free p minimum {r['chi2_min']:.2f}")
        P(f"    p-hat {r['p']:+.2f} +- {r['sig']:.2f} (chi2 <= min + 1: {r['left']:+.2f} to {r['right']:+.2f}{', OPEN' if r['open'] else ''})")
        for nm, b in bf.items():
            P(f"      best {nm}: A {b['A']:+.4f}, z0 {b['z0']:+.2f}, offsets " + " ".join(f"{b['off'][c]:+.3f}" for c in sorted(b['off'])))
    dU, dV = RES["data"]["U"]["fit"], RES["data"]["V"]["fit"]
    cmb = K.combine(dU, dV)
    jprof = np.array(RES["data"]["U"]["prof"]) + np.array(RES["data"]["V"]["prof"])
    jj = int(np.argmin(jprof))
    sumc = {k: dU[k] + dV[k] for k in ("chi2_acc", "chi2_spd", "chi2_sep")}
    RES["data_comb"] = dict(p=cmb["p"], sig=cmb["sig"], joint_p=float(K.PGRID[jj]), sums=sumc)
    P(f"\n  U + V: chi2 ACCELERATION {sumc['chi2_acc']:.2f}, ORBITAL SPEED {sumc['chi2_spd']:.2f}, SEPARATION ONLY {sumc['chi2_sep']:.2f}; "
      f"speed - accel {sumc['chi2_spd'] - sumc['chi2_acc']:+.2f}, sep - accel {sumc['chi2_sep'] - sumc['chi2_acc']:+.2f}")
    P(f"  combined p (inverse variance) {cmb['p']:+.3f} +- {cmb['sig']:.3f}; joint-profile minimum p {K.PGRID[jj]:+.2f} (information)")

    # clean third (information)
    P("\n[1b] cleanest RUWE third (ruwe_max <= 1.0127), information; references = the same pair indices in the 64 skies")
    RES["clean"] = {}
    for S in SAMPLES:
        g = GLB[S]; X = DATA[S]; sel = X["ruwe"] <= RUWE_CLEAN
        meds = np.array([K.cell_stats(r["s"], r["vt"], r["M"], g["cells"], sel)[0] for r in g["refs"]])
        Rc = np.nanmean(meds, 0); sc = np.nanstd(meds / Rc, 0, ddof=1) * np.sqrt(1 + 1 / 64)
        med, n, lm, ls = K.cell_stats(X["s"], X["vt"], X["M"], g["cells"], sel)
        ok = n >= 15
        r = K.pscan(med[ok] / Rc[ok] - 1, sc[ok], lm[ok], ls[ok], g["cls"][ok])
        RES["clean"][S] = {k: v for k, v in r.items() if k != "prof"} | dict(ncells=int(ok.sum()))
        P(f"  {S}: {ok.sum()} cells; chi2 acc {r['chi2_acc']:.2f} / speed {r['chi2_spd']:.2f} / sep {r['chi2_sep']:.2f}; p-hat {r['p']:+.2f} +- {r['sig']:.2f}{' OPEN' if r['open'] else ''}")

    # ------------------------------------------------------------ templates and twins
    jobs = [(S, nm, k, False) for S in SAMPLES for nm in TEMPLATES for k in range(40)]
    jobs += [(S, "H0tw", k, True) for S in SAMPLES for k in POW_K]
    FITS = {}
    with mp.get_context("fork").Pool(nproc) as Pl:
        for i, (key, r) in enumerate(Pl.imap_unordered(job, jobs, chunksize=4)):
            r.pop("prof", None)
            FITS[key] = r
            if (i + 1) % 160 == 0:
                print(f"  fits {i + 1}/{len(jobs)} ({time.time() - t0:.0f} s)", flush=True)

    def comb_k(nm, k, mut=False):
        return K.combine(FITS[("U", nm, k, mut)], FITS[("V", nm, k, mut)])

    P("\n[2] template exponents in this estimator (calibration skies 0-19; p = median over sky pairs of the combined p; SEM = 1.2533 SD / sqrt(20))")
    TPL = {}
    for nm in TEMPLATES:
        pc = np.array([comb_k(nm, k)["p"] for k in CAL_K]); sc = np.array([comb_k(nm, k)["sig"] for k in CAL_K])
        pu = np.array([FITS[("U", nm, k, False)]["p"] for k in CAL_K]); pv = np.array([FITS[("V", nm, k, False)]["p"] for k in CAL_K])
        dchi = np.array([FITS[(S, nm, k, False)]["chi2_spd"] - FITS[(S, nm, k, False)]["chi2_acc"] for S in SAMPLES for k in CAL_K]).reshape(2, -1).sum(0)
        dsep = np.array([FITS[(S, nm, k, False)]["chi2_sep"] - FITS[(S, nm, k, False)]["chi2_acc"] for S in SAMPLES for k in CAL_K]).reshape(2, -1).sum(0)
        nopen = sum(FITS[(S, nm, k, False)]["open"] for S in SAMPLES for k in CAL_K)
        TPL[nm] = dict(p=float(np.median(pc)), sem=float(1.2533 * np.std(pc, ddof=1) / np.sqrt(len(pc))), sd=float(np.std(pc, ddof=1)),
                       mean_sig=float(np.median(sc)), pU=float(np.median(pu)), pV=float(np.median(pv)),
                       dchi_spd_acc=float(np.mean(dchi)), dchi_sep_acc=float(np.mean(dsep)), n_open=int(nopen))
        t = TPL[nm]
        P(f"  {nm:14s} p {t['p']:+.3f} +- {t['sem']:.3f} (SD {t['sd']:.3f}; median per-sky sigma {t['mean_sig']:.3f}); U {t['pU']:+.2f}, V {t['pV']:+.2f}; "
          f"mean chi2(speed) - chi2(accel) {t['dchi_spd_acc']:+.2f}, chi2(sep) - chi2(accel) {t['dchi_sep_acc']:+.2f}; open intervals {nopen}/40")
    RES["templates"] = TPL

    P("\n[3] power (power skies 20-39, U sky k with V sky k), assignment against p_L,f = p(TP6_f) and p_C = p(CC)")
    POW = {}
    pC, sC = TPL["CC"]["p"], TPL["CC"]["sem"]
    for f in FOOTS:
        pL, sL = TPL[f"TP6_{f}"]["p"], TPL[f"TP6_{f}"]["sem"]
        sep = abs(pL - pC) / np.hypot(sL, sC)
        P(f"  footing {f}: p_L {pL:+.3f} +- {sL:.3f}, p_C {pC:+.3f} +- {sC:.3f}; separation {sep:.1f} SEM-combined")
        POW[f] = dict(pL=pL, semL=sL, pC=pC, semC=sC, sep=float(sep), rows={})
        for nm in TEMPLATES:
            row = {}
            for far in (3.0, 2.0):
                lab = [K.assign(comb_k(nm, k)["p"], comb_k(nm, k)["sig"], pL, sL, pC, sC, far)[0] for k in POW_K]
                row[str(int(far))] = dict(acc=lab.count("ACCELERATION") / 20, spd=lab.count("ORBITAL SPEED") / 20)
            POW[f]["rows"][nm] = row
            P(f"    {nm:14s} at 3 sigma: ACCELERATION {row['3']['acc']:.2f}, ORBITAL SPEED {row['3']['spd']:.2f};  at 2 sigma: "
              f"{row['2']['acc']:.2f} / {row['2']['spd']:.2f}" + (f"   (own: {OWN[nm]})" if nm in OWN else ""))
    RES["power"] = POW

    P("\n[4] twins")
    TW = {}
    for f in FOOTS:
        rL = POW[f]["rows"][f"H2_{f}"]["3"]["acc"]
        rC = POW[f]["rows"]["CHI"]["3"]["spd"]
        rN = 1 - POW[f]["rows"]["H0tw"]["3"]["acc"] - POW[f]["rows"]["H0tw"]["3"]["spd"]
        TW[f] = dict(TW_L=dict(rate=rL, ok=rL >= 0.5), TW_C=dict(rate=rC, ok=rC >= 0.5), TW_N=dict(rate=rN, ok=rN >= 0.9))
    mx = {}
    for S in SAMPLES:
        res = np.array([FITS[(S, "H0tw", k, True)]["mut_resid"] for k in POW_K])
        zz = np.array([FITS[(S, "H0tw", k, True)]["mut_z"] for k in POW_K])
        mx[S] = dict(rate=float(np.mean(res >= 3)), mean_resid=float(np.mean(res)), mean_z=float(np.mean(zz)))
    for f in FOOTS:
        TW[f]["TW_X"] = dict(rate_U=mx["U"]["rate"], rate_V=mx["V"]["rate"], ok=bool(mx["U"]["rate"] >= 0.8 and mx["V"]["rate"] >= 0.8))
        for nm in ("TW_L", "TW_C", "TW_N"):
            P(f"  {f:9s} {nm}: rate {TW[f][nm]['rate']:.2f} -> {'PASS' if TW[f][nm]['ok'] else 'FAIL'}")
        P(f"  {f:9s} TW_X: caught U {mx['U']['rate']:.2f} (mean residual {mx['U']['mean_resid']:+.2f}, E/sigma {mx['U']['mean_z']:+.2f}), "
          f"V {mx['V']['rate']:.2f} (mean residual {mx['V']['mean_resid']:+.2f}, E/sigma {mx['V']['mean_z']:+.2f}) -> {'PASS' if TW[f]['TW_X']['ok'] else 'FAIL'}")
    RES["twins"] = TW

    P("\n[5] words (per footing)")
    WORDS = {}
    for f in FOOTS:
        pw = POW[f]
        recL = pw["rows"][f"TP6_{f}"]["3"]["acc"]; recC = pw["rows"]["CC"]["3"]["spd"]
        lab, dL, dC = K.assign(cmb["p"], cmb["sig"], pw["pL"], pw["semL"], pw["pC"], pw["semC"], 3.0)
        if recL < 0.5 and recC < 0.5:
            frozen = "NO POWER"
        elif lab == "ACCELERATION":
            frozen = "EXCESS SCALES WITH ACCELERATION"
        elif lab == "ORBITAL SPEED":
            frozen = "EXCESS SCALES WITH ORBITAL SPEED"
        else:
            frozen = "UNDECIDED"
        tw = TW[f]
        failed = [nm for nm in ("TW_N", "TW_X") if not tw[nm]["ok"]]
        failed_pow = [nm for nm in ("TW_L", "TW_C") if not tw[nm]["ok"]]
        if frozen != "NO POWER":
            failed += failed_pow
        word = frozen if not failed else "NO WORD (twin failed)"
        WORDS[f] = dict(word=word, frozen=frozen, recL=recL, recC=recC, dL=float(dL), dC=float(dC), twins_failed=failed,
                        power_twins_failed=failed_pow)
        P(f"  {f:9s}: {word}" + (f" (frozen rule reads {frozen}; failed {failed})" if failed else "") +
          f"; rec_L {recL:.2f}, rec_C {recC:.2f}; data d_L {dL:.2f}, d_C {dC:.2f}" + (f"; power twins failing {failed_pow}" if failed_pow else ""))
    RES["words"] = WORDS
    RES["elapsed_s"] = round(time.time() - t0)
    P(f"\nDone ({RES['elapsed_s']} s). " + K.HDR)
    json.dump(RES, open(os.path.join(HERE, "kn1_result.json"), "w"), indent=1)
    open(os.path.join(HERE, "kn1_result.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
